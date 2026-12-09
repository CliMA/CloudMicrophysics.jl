using Test

import ForwardDiff as FD
import LinearAlgebra as LA
import Random
import StaticArrays as SA

import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.ThermodynamicsInterface as TDI

# Tests of the option `substep_solver = ExponentialSubstep()` of the 1-moment
# substep: the solution in time of the donor-based linearization, the decay
# matched to a vapor transfer, and the vapor and latent-heating limiters, which
# use that the solution is linear in the sources and the initial species.

"1-moment parameters with the exponential substep and the bound `max_rate` [K/s] of the latent-heating limiter"
function params_1m_exponential(FT; max_rate = nothing, options...)
    override = Dict{String, Any}()
    isnothing(max_rate) ||
        (override["microphysics_max_latent_heating_rate"] = Dict("value" => max_rate, "type" => "float"))
    toml_dict = CP.create_toml_dict(FT; override_file = override)
    return CMP.Microphysics1MParams(toml_dict; substep_solver = CMP.ExponentialSubstep(), options...)
end

"Random 1-moment state: density, temperature, total water and species, with a third of the species absent"
function random_state_1m(rng, FT, tps)
    ρ = FT(0.3 + rand(rng))
    T = FT(225 + 75 * rand(rng))
    q = BMT.Condensates1M{FT}(ntuple(_ -> rand(rng) < 0.3 ? 0 : 10.0^(-7 + 4 * rand(rng)), 4)...)
    relative_humidity = FT(0.5 + 0.7 * rand(rng))
    q_tot = relative_humidity * TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ) + sum(q)
    return (; ρ, T, q, q_tot)
end

"Donor-based linearization and terms of the 1-moment processes at a state, for the exponential substep"
function linearization_1m(mp, tps, (; ρ, T, q, q_tot), Δt)
    q_min = TDI.TD.Parameters.q_min(tps)
    terms = BMT._microphysics_source_terms(BMT.Microphysics1Moment(), mp, tps, ρ, T, zero(T), q_tot, q...)
    return (BMT.donor_linearization(terms, q, q_min, Δt, CMP.ExponentialSubstep()), terms)
end

function test_exponential_substep_1m(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    q_min = TDI.TD.Parameters.q_min(tps)
    mp = params_1m_exponential(FT)
    sm = BMT.Microphysics1Moment()
    # all four species at 265 K and liquid saturation
    ρ, T = FT(0.9), FT(265)
    q = BMT.Condensates1M{FT}(8e-4, 2e-4, 3e-4, 5e-4)
    mixed = (; ρ, T, q, q_tot = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ) + sum(q))

    @testset "the option ($FT)" begin
        @test CMP.Microphysics1MParams(FT).processes.substep_solver isa CMP.BackwardEulerSubstep
        @test mp.processes.substep_solver isa CMP.ExponentialSubstep
        @test CMP.Microphysics1MOptions().substep_solver isa CMP.BackwardEulerSubstep
    end

    @testset "decay matched to a vapor transfer ($FT)" begin
        Δt = FT(40)
        for q_pool in FT[1e-6, 1e-3], fraction in FT[1e-6, 1e-3, 0.3, 0.9, 0.999]
            Δq = -fraction * q_pool
            (s, D) = BMT._transfer_coefficients(Δq, q_pool, q_min, Δt, one(FT), CMP.ExponentialSubstep())
            (s_be, D_be) = BMT._transfer_coefficients(Δq, q_pool, q_min, Δt)
            @test s == 0 && s_be == 0
            # the decay acting alone removes |Δq|: exponentially, and in a backward Euler step
            @test q_pool * -expm1(-D * Δt) ≈ -Δq rtol = 8 * eps(FT)
            @test q_pool * D_be * Δt / (1 + D_be * Δt) ≈ -Δq rtol = 8 * eps(FT)
            @test D ≈ log1p(D_be * Δt) / Δt
            @test D <= D_be
        end
        # a pool removed entirely decays at the rate that leaves `q_min`, and a source has no decay
        (_, D) = BMT._transfer_coefficients(FT(-1e-3), FT(1e-3), q_min, Δt, one(FT), CMP.ExponentialSubstep())
        @test isfinite(D) && FT(1e-3) * exp(-D * Δt) <= 2 * q_min
        @test BMT._transfer_coefficients(FT(1e-4), FT(1e-3), q_min, Δt, one(FT), CMP.ExponentialSubstep()) ==
              (FT(1e-4) / Δt, FT(0))
        # the factor of the latent-heating limiter scales the decay
        (_, D_half) = BMT._transfer_coefficients(FT(-1e-4), FT(1e-3), q_min, Δt, FT(0.5), CMP.ExponentialSubstep())
        (_, D_full) = BMT._transfer_coefficients(FT(-1e-4), FT(1e-3), q_min, Δt, one(FT), CMP.ExponentialSubstep())
        @test D_half == D_full / 2
    end

    @testset "exponential_solve ($FT)" begin
        for Δt in FT[1, 60, 600]
            (lin, _) = linearization_1m(mp, tps, mixed, Δt)
            M = SA.SMatrix(lin.M)
            e = SA.SVector(lin.e)
            propagator = BMT.ExponentialPropagator(lin, Δt)
            (q_new, q_mean) = @inferred BMT.exponential_solve(propagator, q, lin.e)
            @test q_new isa BMT.Condensates1M{FT} && q_mean isa BMT.Condensates1M{FT}
            @test all(>=(0), q_new) && all(>=(0), q_mean)
            # the species change by Δt (M q_mean + e): the rates D q_mean sum to the change
            scale = max(maximum(q), Δt * maximum(abs, M) * maximum(q_mean))
            @test isapprox(q_new - q, Δt * (M * q_mean + e); atol = 32 * eps(FT) * scale)
            # linear in the initial species and in the sources
            (r_new, r_mean) = BMT.exponential_solve(propagator, zero(q), lin.e)
            (h_new, h_mean) = BMT.exponential_solve(propagator, q, zero(lin.e))
            @test q_new ≈ r_new + h_new && q_mean ≈ r_mean + h_mean
            (a_new, _) = BMT.exponential_solve(propagator, q, FT(0.3) * lin.e)
            @test a_new ≈ h_new + FT(0.3) * r_new

            # The cloud species are those of the matrix exponential of the system with the source
            # as a constant third variable. The precipitation species are those of the exponential
            # of the full system up to the timing of the transfer from the cloud species within
            # the substep, which is second order in Δt times the decay of the precipitation.
            A = zeros(Float64, 5, 5)
            A[1:4, 1:4] .= Δt .* M
            A[1:4, 5] .= Δt .* e
            q_exact = (exp(A) * [q..., 1])[1:4]
            @test q_new[1:2] ≈ q_exact[1:2] rtol = max(64 * eps(FT), 1e-12)  # the reference is a Padé approximant
            change = maximum(abs, q_exact .- q)
            @test maximum(abs, q_new .- q_exact) <= 0.01 * change  # measured 2e-3 at Δt = 600 s
        end
        # without cloud species, the precipitation species are those of the matrix exponential
        rain_and_snow = (; ρ = FT(1.1), T = FT(275), q = BMT.Condensates1M{FT}(0, 0, 1e-4, 1e-3), q_tot = FT(5e-3))
        Δt = FT(300)
        (lin, _) = linearization_1m(mp, tps, rain_and_snow, Δt)
        A = zeros(Float64, 5, 5)
        A[1:4, 1:4] .= Δt .* lin.M
        A[1:4, 5] .= Δt .* lin.e
        (q_new, _) = BMT.exponential_solve(BMT.ExponentialPropagator(lin, Δt), rain_and_snow.q, lin.e)
        @test q_new ≈ (exp(A) * [rain_and_snow.q..., 1])[1:4] rtol = max(64 * eps(FT), 1e-12)
        @test lin[:q_rai, :q_sno] > 0  # snow melts into rain: a transfer within the precipitation pair
    end

    @testset "exponential_solve_within_phase ($FT)" begin
        Δt = FT(120)
        (lin, _) = linearization_1m(mp, tps, mixed, Δt)
        (q_0, q_0_mean) = @inferred BMT.exponential_solve_within_phase(lin, q, Δt)
        @test all(>=(0), q_0) && all(>=(0), q_0_mean)
        # no exchange with the vapor and no change of phase: no heating
        @test sum(q_0) ≈ sum(q)
        @test q_0.q_lcl + q_0.q_rai ≈ q.q_lcl + q.q_rai
        @test q_0.q_icl + q_0.q_sno ≈ q.q_icl + q.q_sno
        @test abs(BMT._latent_heating(q_0 - q, tps)) <= 64 * eps(FT) * T
        # cloud liquid decays by autoconversion and accretion, cloud ice by autoconversion and
        # accretion by snow
        D_lcl, D_icl = lin[:q_rai, :q_lcl], lin[:q_sno, :q_icl]
        @test D_lcl > 0 && D_icl > 0
        @test q_0.q_lcl ≈ q.q_lcl * exp(-D_lcl * Δt)
        @test q_0.q_icl ≈ q.q_icl * exp(-D_icl * Δt)
    end

    @testset "linearized_step_1m: budgets and bounds over random states ($FT)" begin
        rng = Random.MersenneTwister(5)
        n_heating_limited, n_vapor_limited, n_at_bound = 0, 0, 0
        L_over_c_p = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        for joint in (true, false), _ in 1:1500
            vapor_relaxation = joint ? CMP.JointVaporRelaxation() : CMP.PerProcessVaporRelaxation()
            mp_k = params_1m_exponential(FT; vapor_relaxation)
            state = random_state_1m(rng, FT, tps)
            Δt = FT(10.0^(-2 + 5 * rand(rng)))
            step = BMT.linearized_step_1m(mp_k, tps, state.ρ, state.T, zero(FT), state.q_tot, state.q, Δt)
            (; dq_dt, rates, α_cap, f_lim, g_uniform) = step
            q_new = state.q + dq_dt * Δt
            scale = max(maximum(state.q), maximum(abs, dq_dt) * Δt)
            @test all(isfinite, dq_dt) && all(isfinite, values(rates))
            @test 0 <= α_cap <= 1 && 0 < f_lim <= 1 && 0 <= g_uniform <= 1
            # the rates of the processes sum to the tendencies
            terms = BMT._microphysics_source_terms(sm, mp_k, tps, state.ρ, state.T, zero(FT), state.q_tot, state.q...)
            rate_terms = map((t, r) -> rate_term(t, r), terms, rates)
            @test isapprox(
                BMT.species_tendency(rate_terms, typeof(state.q)) * Δt,
                dq_dt * Δt;
                atol = 64 * eps(FT) * scale,
            )
            # non-negative species and vapor
            @test all(>=(-8 * eps(FT) * scale), q_new)
            @test state.q_tot - sum(q_new) >= -8 * eps(FT) * state.q_tot
            # The heating is within the bound, to the rounding of the species in the heating: the
            # limited heating is a difference of species, each rounded to eps of the largest one.
            ΔT = BMT._latent_heating(dq_dt, tps) * Δt
            ΔT_max = mp_k.max_latent_heating_rate * Δt
            rounding = 16 * eps(FT) * scale * L_over_c_p
            @test abs(ΔT) <= ΔT_max * (1 + 16 * eps(FT)) + rounding
            n_heating_limited += f_lim < 1
            n_vapor_limited += α_cap < 1
            n_at_bound += (f_lim < 1) & isapprox(abs(ΔT), ΔT_max; rtol = FT(1e-3), atol = rounding)
        end
        # the states exercise both limiters, and the heating limiter ends at its bound
        @test n_heating_limited > 100 && n_vapor_limited > 10 && n_at_bound > 100
    end

    @testset "latent-heating limiter scales the phase changes ($FT)" begin
        # Condensation onset at 5% supersaturation: the unlimited substep condenses the excess.
        # With the bound, every term that changes phase has `f_lim` times its unlimited rate.
        ρ, T, Δt = FT(1), FT(285), FT(20)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q0 = BMT.Condensates1M{FT}(2e-4, 0, 1e-4, 0)
        q_tot = FT(1.05) * q_sat + sum(q0)
        unlimited =
            BMT.linearized_step_1m(params_1m_exponential(FT; max_rate = Inf), tps, ρ, T, zero(FT), q_tot, q0, Δt)
        mp_lim = params_1m_exponential(FT; max_rate = 0.01)
        limited = BMT.linearized_step_1m(mp_lim, tps, ρ, T, zero(FT), q_tot, q0, Δt)
        @test unlimited.f_lim == 1 && unlimited.α_cap == 1
        @test limited.α_cap == 1 && limited.g_uniform == 1
        ΔT_unlimited = BMT._latent_heating(unlimited.dq_dt, tps) * Δt
        @test limited.f_lim ≈ FT(0.01) * Δt / ΔT_unlimited
        @test BMT._latent_heating(limited.dq_dt, tps) * Δt ≈ FT(0.01) * Δt
        @test limited.rates.S_phase_change_vap_lcl ≈ limited.f_lim * unlimited.rates.S_phase_change_vap_lcl
        @test limited.rates.S_phase_change_vap_rai ≈ limited.f_lim * unlimited.rates.S_phase_change_vap_rai
        # autoconversion and accretion stay within the liquid phase: they act on the cloud liquid
        # of the limited substep, between their rates without and with the condensation
        no_phase_change =
            BMT.linearized_step_1m(params_1m_exponential(FT; max_rate = 1e-12), tps, ρ, T, zero(FT), q_tot, q0, Δt)
        for name in (:S_acnv_lcl_rai, :S_accr_lcl_rai)
            @test no_phase_change.rates[name] <= limited.rates[name] <= unlimited.rates[name]
            @test limited.rates[name] ≈
                  limited.f_lim * unlimited.rates[name] + (1 - limited.f_lim) * no_phase_change.rates[name] rtol =
                FT(1e-4)
        end
        @test no_phase_change.f_lim < FT(1e-6)
    end

    @testset "a pool emptied by evaporation and refilled within the substep ($FT)" begin
        # Subsaturated air with 3 g/kg of cloud liquid and a trace of rain. The joint relaxation
        # evaporates the trace entirely, and its matched decay is fast. Autoconversion and accretion
        # add rain within the substep; the bound on the vapor sinks keeps the fast decay from
        # evaporating it past saturation.
        ρ, T = FT(1), FT(285)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        for Δt in FT[600, 2000]
            excesses = map(FT[1e-9, 0]) do q_rai
                q0 = BMT.Condensates1M{FT}(3e-3, 0, q_rai, 0)
                q_tot = FT(0.87) * q_sat + sum(q0)
                substep = BMT._substep_1m(mp, tps, ρ, T, zero(FT), q_tot, q0, Δt)
                # the rain loses to the vapor at most its initial mass
                @test -substep.increments.S_phase_change_vap_rai <= q_rai * (1 + 8 * eps(FT))
                excess₀ = q_tot - sum(q0) - q_sat
                q_sat₁ = TDI.saturation_vapor_specific_content_over_liquid(tps, substep.T, ρ)
                (q_tot - sum(substep.q) - q_sat₁) / excess₀
            end
            # the vapor ends between its initial deficit and saturation, with and without the trace
            @test all(e -> 0 <= e <= 1, excesses)
            @test excesses[1] ≈ excesses[2] rtol = FT(1e-3)
        end
        # a pool that only decays loses to the vapor what its decay removes from it
        (lin, terms) = linearization_1m(mp, tps, mixed, FT(120))
        q_min = TDI.TD.Parameters.q_min(tps)
        lin_decay = BMT.LinearizedTendency{typeof(q), typeof(lin.M), typeof(lin.e)}(lin.M, zero(lin.e))
        (_, q_mean) = BMT.exponential_solve(BMT.ExponentialPropagator(lin_decay, FT(120)), q, lin_decay.e)
        (fraction, excess) = BMT._vapor_sink_bound(lin_decay, terms, q, q_mean, q_min, FT(120))
        @test all(==(1), fraction) && all(iszero, excess)
        # a pool that gains mass within the substep loses the mass of its decay acting on the pool
        refilled = 3 * q_mean
        (fraction, excess) = BMT._vapor_sink_bound(lin_decay, terms, q, refilled, q_min, FT(120))
        D_vap = -vec(sum(lin.M; dims = 1))
        for k in 1:4
            D_vap[k] > 64 * eps(FT) * maximum(abs, lin.M) || continue
            @test fraction[k] < 1 && excess[k] > 0
            @test fraction[k] * D_vap[k] * refilled[k] * 120 ≈ -q[k] * expm1(-D_vap[k] * 120) rtol = FT(1e-4)
        end
    end

    @testset "agrees with the backward Euler substep for short substeps ($FT)" begin
        # both solvers tend to the rates of the processes as Δt → 0
        mp_be = CMP.Microphysics1MParams(FT)
        for Δt in FT[1e-2, 1e-1]
            args = (tps, mixed.ρ, mixed.T, zero(FT), mixed.q_tot, mixed.q, Δt)
            dq_exp = BMT.linearized_step_1m(mp, args...).dq_dt
            dq_be = BMT.linearized_step_1m(mp_be, args...).dq_dt
            @test isapprox(dq_exp, dq_be; rtol = 20 * Δt * maximum(abs, linearization_1m(mp, tps, mixed, Δt)[1].M))
        end
    end

    @testset "bulk_microphysics_tendencies: inference, allocations, ForwardDiff ($FT)" begin
        args = (mixed.ρ, mixed.T, zero(FT), mixed.q_tot, mixed.q..., FT(120), 2)
        for mode in (BMT.LinearizedAverage(), BMT.LinearizedAverageVerbose())
            tendencies = @inferred BMT.bulk_microphysics_tendencies(mode, sm, mp, tps, args...)
            @test all(x -> x isa FT && isfinite(x), values(tendencies))
            @test allocated_after_warmup(BMT.bulk_microphysics_tendencies, (mode, sm, mp, tps, args...)) == 0
        end
        # Derivatives with respect to the temperature and to each species against central
        # differences, 3% below liquid saturation: at saturation, the rates per unit excess of the
        # vapor exchanges switch, and the tendencies have a kink.
        q_tot = mixed.q_tot - FT(0.03) * (mixed.q_tot - sum(mixed.q))
        tendency_vector(x) = collect(
            values(
                BMT.bulk_microphysics_tendencies(
                    BMT.LinearizedAverage(), sm, mp, tps, mixed.ρ, x[1], zero(FT), q_tot, x[2], x[3], x[4], x[5],
                    FT(120), 2,
                ),
            ),
        )
        x0 = SA.SVector(mixed.T, mixed.q...)
        jacobian = FD.jacobian(tendency_vector, x0)
        @test all(isfinite, jacobian)
        if FT === Float64
            for k in 1:5
                h = 1e-6 * x0[k]
                difference =
                    (
                        tendency_vector(Base.setindex(x0, x0[k] + h, k)) .-
                        tendency_vector(Base.setindex(x0, x0[k] - h, k))
                    ) ./ 2h
                @test isapprox(jacobian[:, k], difference; rtol = 1e-5, atol = 1e-6 * maximum(abs, difference))
            end
        end
    end
end

@noinline splat_call(f::F, args::T) where {F, T <: Tuple} = f(args...)
function allocated_after_warmup(f::F, args::T) where {F, T <: Tuple}
    splat_call(f, args)
    return @allocated splat_call(f, args)
end

# term of the type of `t` with the rate `r`, for `species_tendency`
rate_term(::BMT.Transfer{Donor, Receiver}, r) where {Donor, Receiver} = BMT.Transfer(Donor => Receiver, r)
rate_term(::Union{BMT.VaporExchange{C}, BMT.VaporRelaxation{C}, BMT.JointVaporTransfer{C}}, r) where {C} =
    BMT.VaporExchange(C, r)

@testset "1M exponential substep" begin
    for FT in (Float64, Float32)
        test_exponential_substep_1m(FT)
    end
end
nothing
