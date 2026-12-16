using Test

import ForwardDiff as FD
import Random
import StaticArrays as SA

import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.ThermodynamicsInterface as TDI

const TD = TDI.TD

# Tests of the 1-moment cell step `coupled_step_1m`: the microphysics of one
# cell with sedimentation as an inflow rate and a decay rate per species, under
# a thermodynamic constraint. The step is compared with its limit without
# sedimentation (the exponential substep) and with a reference of many steps,
# and the budgets and bounds are checked over random cells.

const CELL_CONSTRAINTS = (BMT.FixedDensityEnergy(), BMT.FixedPressureEnthalpy())

"1-moment parameters, optionally with the bound `max_rate` [K/s] of the latent-heating limiter"
function params_1m_cell(FT; max_rate = nothing, options...)
    override = Dict{String, Any}()
    isnothing(max_rate) ||
        (override["microphysics_max_latent_heating_rate"] = Dict("value" => max_rate, "type" => "float"))
    return CMP.Microphysics1MParams(CP.create_toml_dict(FT; override_file = override); options...)
end

"Saturation specific content over liquid at the temperature `T` and the density `ρ`"
q_sat_liq(tps, T, ρ) = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

"""
    cell_steps(constraint, mp, tps, cell, Δt, n)

Take `n` steps of `coupled_step_1m` of width `Δt / n` from `cell = (; ρ, T, q_tot, q, S_in,
D_sed)`: the temperature changes by `ΔT`, and the total water by the inflow minus the outflow
of each step. Returns `(; q, q_out, T, q_tot)` with the outflow summed over the steps.
"""
function cell_steps(constraint, mp, tps, (; ρ, T, q_tot, q, S_in, D_sed), Δt, n)
    Δt_sub = oftype(T, Δt) / n
    q_out = zero(q)
    for _ in 1:n
        step = BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(T), q_tot, q, S_in, D_sed, Δt_sub)
        q = step.q_new
        q_out += step.q_out
        T += step.ΔT
        q_tot += sum(S_in) * Δt_sub - sum(step.q_out)
    end
    return (; q, q_out, T, q_tot)
end

# term of the type of `t` with the rate `r`, for `species_tendency`
cell_rate_term(::BMT.Transfer{Donor, Receiver}, r) where {Donor, Receiver} = BMT.Transfer(Donor => Receiver, r)
cell_rate_term(::Union{BMT.VaporExchange{C}, BMT.VaporRelaxation{C}, BMT.JointVaporTransfer{C}}, r) where {C} =
    BMT.VaporExchange(C, r)

@noinline cell_splat_call(f::F, args::T) where {F, T <: Tuple} = f(args...)
function cell_allocated_after_warmup(f::F, args::T) where {F, T <: Tuple}
    cell_splat_call(f, args)
    return @allocated cell_splat_call(f, args)
end

function test_cell_step(FT)
    tps = TD.Parameters.ThermodynamicsParameters(FT)
    Q = BMT.Condensates1M{FT}
    mp = params_1m_cell(FT)
    sm = BMT.Microphysics1Moment()
    T_freeze = TDI.T_freeze(tps)
    L_over_c = TD.Parameters.LH_s0(tps) / TD.Parameters.cv_d(tps)

    @testset "without sedimentation: the exponential substep ($FT)" begin
        rng = Random.MersenneTwister(8)
        mp_exp = params_1m_cell(FT; substep_solver = CMP.ExponentialSubstep())
        for _ in 1:300
            ρ, T = FT(0.3 + rand(rng)), FT(225 + 75 * rand(rng))
            q = Q(ntuple(_ -> rand(rng) < 0.3 ? 0 : 10.0^(-7 + 4 * rand(rng)), 4)...)
            q_tot = FT(0.5 + 0.7 * rand(rng)) * q_sat_liq(tps, T, ρ) + sum(q)
            Δt = FT(10.0^(3 * rand(rng)))
            box = BMT.linearized_step_1m(mp_exp, tps, ρ, T, zero(FT), q_tot, q, Δt)
            cell = BMT.coupled_step_1m(
                BMT.SubstepThermodynamics(),
                mp,
                tps,
                ρ,
                T,
                zero(FT),
                q_tot,
                q,
                zero(q),
                zero(q),
                Δt,
            )
            scale = max(maximum(q), maximum(abs, box.dq_dt) * Δt)
            # the uniform scale of the substep is 1 for the exponential solver up to rounding
            @test isapprox(cell.q_new, q + box.dq_dt * Δt; atol = 64 * eps(FT) * scale)
            @test all(iszero, cell.q_out)
            @test cell.ΔT ≈ BMT._latent_heating(box.dq_dt, tps) * Δt atol = 64 * eps(FT) * scale * L_over_c
            # The two calls compile to different instruction sequences, and the factor of the vapor limiter is a
            # ratio of differences of the species: over 20,000 such states, it differs by at most 28 eps (Float32).
            @test cell.f_melt == 1 && isapprox(cell.α_cap, box.α_cap; atol = 256 * eps(FT))
        end
    end

    @testset "budgets and bounds over random cells ($FT)" begin
        rng = Random.MersenneTwister(6)
        n_limited, n_arrested = 0, 0
        below_floor, above_saturation = Float64[], Float64[]
        q_sat_ice(T, ρ) = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        for constraint in CELL_CONSTRAINTS, joint in (true, false), _ in 1:800
            vapor_relaxation = joint ? CMP.JointVaporRelaxation() : CMP.PerProcessVaporRelaxation()
            mp_k = params_1m_cell(FT; vapor_relaxation)
            ρ, T = FT(0.3 + rand(rng)), FT(225 + 75 * rand(rng))
            q = Q(ntuple(_ -> rand(rng) < 0.3 ? 0 : 10.0^(-7 + 4 * rand(rng)), 4)...)
            q_vap = FT(0.5 + 0.7 * rand(rng)) * q_sat_liq(tps, T, ρ)
            Δt = FT(10.0^(3 * rand(rng)))
            S_in = Q(ntuple(_ -> rand(rng) < 0.5 ? 0 : 10.0^(-9 + 4 * rand(rng)), 4)...)
            D_sed = Q(ntuple(_ -> rand(rng) < 0.3 ? 0 : 10.0^(-5 + 4 * rand(rng)), 4)...)
            step =
                @inferred BMT.coupled_step_1m(constraint, mp_k, tps, ρ, T, zero(FT), q_vap + sum(q), q, S_in, D_sed, Δt)
            (; q_new, q_out, ΔT, rates, α_cap, f_lim, f_melt) = step
            supply = q + S_in * Δt
            scale = maximum(supply) + q_vap
            @test all(isfinite, q_new) && all(isfinite, q_out) && isfinite(ΔT) && all(isfinite, values(rates))
            @test 0 <= α_cap <= 1 && 0 <= f_lim <= 1 && 0 <= f_melt <= 1
            # non-negative species and outflow, which is part of the supply and of the gain from the vapor
            @test all(>=(-8 * eps(FT) * scale), q_new) && all(>=(0), q_out)
            @test sum(q_new) + sum(q_out) <= (sum(supply) + q_vap) * (1 + 16 * eps(FT))
            # mass budget: the species change by the inflow, the outflow and the rates of the processes
            Δq_mp = q_new - q - S_in * Δt + q_out
            state = BMT._source_state(mp_k, tps, ρ, T, zero(FT), q_vap + sum(q), q...)
            terms = BMT._foldl_source_terms(merge, (;), mp_k, tps, state, BMT._vapor_source_terms(mp_k, tps, state))
            rate_terms = map((t, r) -> cell_rate_term(t, r), terms, rates)
            @test isapprox(BMT.species_tendency(rate_terms, Q) * Δt, Δq_mp; atol = 64 * eps(FT) * scale)
            # vapor closure: the vapor stays non-negative
            @test q_vap - sum(Δq_mp) >= -16 * eps(FT) * scale
            # the temperature change is that of the microphysical change, within the bound
            heating = BMT.PhaseChangeHeating(constraint, tps, T, q_vap + sum(q), q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
            rounding = 64 * eps(FT) * scale * L_over_c
            @test ΔT ≈ BMT.phase_change_ΔT(heating, Δq_mp) atol = rounding
            @test abs(ΔT) <= mp_k.max_latent_heating_rate * Δt * (1 + 16 * eps(FT)) + rounding
            # Melting does not take a cell that starts above freezing below it: it cools the cell by
            # at most its excess over freezing, and a cell that the other phase changes warm ends
            # above freezing (the factor 1e-3 is the change of the heat capacity with the melt)
            melted =
                (
                    rates.S_melt_icl_lcl + rates.S_melt_sno_rai + rates.S_accr_melt_lcl_sno +
                    rates.S_accr_melt_icl_rai + rates.S_accr_melt_rai_sno
                ) * Δt
            cooling = BMT._fusion_cooling(heating, melted)
            θ = max(T - T_freeze, 0)
            @test cooling <= θ * (1 + FT(1e-3)) + rounding
            (T >= T_freeze) & (ΔT + cooling >= 0) && @test T + ΔT >= T_freeze - FT(1e-3) * θ - rounding
            # Vapor after the step against the lower saturation at the temperature after the step, and
            # against liquid saturation, for the joint coupling at fixed density. Cells with cloud ice
            # above freezing and cells that warm or cool by 2 K or more are left out: the joint
            # relaxation and the vapor limiter hold the saturation linear in the temperature change.
            warm_ice = (T > T_freeze) & (q.q_icl + S_in.q_icl > 0)
            if joint && constraint isa BMT.FixedDensityEnergy && abs(ΔT) < 2 && !warm_ice
                T_new, q_vap_new = T + ΔT, q_vap - sum(Δq_mp)
                q_sat_new = q_sat_liq(tps, T_new, ρ)
                floor = min(q_vap, q_sat_new, T_new < T_freeze ? q_sat_ice(T_new, ρ) : q_sat_new)
                push!(below_floor, max(floor - q_vap_new, 0) / q_sat_new)
                push!(above_saturation, max(q_vap_new - max(q_vap, q_sat_new), 0) / q_sat_new)
            end
            n_limited += f_lim < 1
            n_arrested += f_melt < 1
        end
        # the cells exercise the factor of the phase changes (625 cells) and the melt bound (42 cells)
        @test n_limited > 100 && n_arrested > 20
        # Measured over 165,332 such cells, as fractions of the liquid saturation: the vapor ends below
        # the lower saturation by at most 0.155 (0.010 in 99% of the cells), and above liquid
        # saturation by at most 0.017 (0.005 in all cells but one, in which 5.8 g/kg of cloud liquid
        # sediment into air at 75% relative humidity). For the 558 such cells of this test, the
        # three numbers are 0.014, 0.009 and 0.
        @test length(below_floor) > 300
        @test maximum(below_floor) < 0.1 && sort(below_floor)[round(Int, 0.99 * end)] < 0.02
        @test maximum(above_saturation) < 0.01
    end

    @testset "positivity and water conservation under dry/heavy-shaft stress ($FT)" begin
        rng = Random.MersenneTwister(19)
        for constraint in CELL_CONSTRAINTS, joint in (true, false)
            vapor_relaxation = joint ? CMP.JointVaporRelaxation() : CMP.PerProcessVaporRelaxation()
            mp_k = params_1m_cell(FT; vapor_relaxation)
            for i in 1:400
                ρ = FT(0.2 + 1.1 * rand(rng))
                T = FT(205 + 100 * rand(rng))
                q = Q(ntuple(_ -> rand(rng) < 0.25 ? zero(FT) : FT(10.0^(-7 + 5 * rand(rng))), 4)...)
                q_sat = q_sat_liq(tps, T, ρ)
                # Stress dry cells (`q_vap == 0` or `q_vap << sum(q)`), saturated, and strongly supersaturated cells.
                regime = mod(i, 4)
                q_vap = if regime == 0
                    zero(FT)
                elseif regime == 1
                    FT(10.0^(-12 + 4 * rand(rng)))
                elseif regime == 2
                    FT(rand(rng)) * q_sat
                else
                    FT(1 + 2 * rand(rng)) * q_sat
                end
                Δt = FT(10.0^(3 * rand(rng)))
                S_in = Q(ntuple(_ -> rand(rng) < 0.3 ? zero(FT) : FT(10.0^(-8 + 5 * rand(rng))), 4)...)
                D_sed = Q(ntuple(_ -> rand(rng) < 0.25 ? zero(FT) : FT(10.0^(-4 + 5 * rand(rng))), 4)...)
                q_tot_in = q_vap + sum(q)
                step =
                    @inferred BMT.coupled_step_1m(constraint, mp_k, tps, ρ, T, zero(FT), q_tot_in, q, S_in, D_sed, Δt)
                (; q_new, q_out) = step
                @test all(isfinite, q_new) && all(isfinite, q_out)
                @test all(>=(zero(FT)), q_new) && all(>=(zero(FT)), q_out)
                q_vap_start = max(q_tot_in - sum(q), zero(FT))
                inflow = S_in * Δt
                scale = max(sum(q) + sum(inflow) + q_vap_start, floatmin(FT))
                tol = 16 * eps(FT) * scale
                Δq_mp = q_new - q - inflow + q_out
                q_vap_new = q_vap_start - sum(Δq_mp)
                @test q_vap_new >= -tol
                @test isapprox(
                    q_vap_new + sum(q_new) + sum(q_out),
                    q_vap_start + sum(q) + sum(inflow);
                    atol = tol,
                )
            end
        end
    end

    @testset "rain entering an empty subsaturated cell ($FT)" begin
        # A cell without condensate at 70% relative humidity, and rain falling in from above. The
        # rain evaporates in the step in which it arrives, at most to saturation.
        ρ, T = FT(1.1), FT(288)
        q_sat = q_sat_liq(tps, T, ρ)
        q_vap = FT(0.7) * q_sat
        for constraint in CELL_CONSTRAINTS, Δt in FT[10, 60, 600], S_rain in FT[1e-8, 1e-6, 1e-4],
            D in FT[0, 2e-3, 0.1]

            S_in, D_sed = Q(0, 0, S_rain, 0), Q(0, 0, D, 0)
            step = BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_vap, zero(Q), S_in, D_sed, Δt)
            evaporated = S_rain * Δt - step.q_new.q_rai - step.q_out.q_rai
            @test evaporated > 0
            # the evaporated mass is a difference of the inflow and the rain left: 1e-3 covers its
            # rounding in Float32 for the weakest evaporation of these cells
            @test step.rates.S_phase_change_vap_rai * Δt ≈ -evaporated rtol = FT(1e-3)
            @test step.ΔT < 0
            # The vapor stays at or below saturation at the temperature after the step (at fixed
            # density; with a strong inflow, the evaporation takes the vapor to saturation).
            # Measured 2.4% of the initial deficit above saturation at most, for the inflow of
            # 60 g/kg over 600 s without fall-out: the relaxation has the heat capacity of the air
            # with the mean rain content of the step (30 g/kg), and the temperature change that of
            # the start of the step. The other cells end below saturation.
            excess = q_vap + evaporated - q_sat_liq(tps, T + step.ΔT, ρ)
            constraint isa BMT.FixedDensityEnergy && @test excess <= FT(0.03) * (q_sat - q_vap)
            @test q_vap + evaporated <= q_sat
        end
        # a column of two cells: the rain that leaves the upper cell enters the lower, empty cell
        # within the step and evaporates there
        constraint, Δt = BMT.FixedDensityEnergy(), FT(120)
        D_sed = Q(0, 0, 5e-3, 0)
        upper = BMT.coupled_step_1m(
            constraint,
            mp,
            tps,
            ρ,
            T,
            zero(FT),
            q_sat + FT(1e-3),
            Q(0, 0, 1e-3, 0),
            zero(Q),
            D_sed,
            Δt,
        )
        @test upper.q_out.q_rai > FT(2e-4)
        lower = BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_vap, zero(Q), upper.q_out / Δt, D_sed, Δt)
        @test lower.rates.S_phase_change_vap_rai < 0
        @test 0 < lower.q_new.q_rai + lower.q_out.q_rai < upper.q_out.q_rai
    end

    @testset "decay matched to a transfer under sedimentation ($FT)" begin
        q_min = TD.Parameters.q_min(tps)
        solver = CMP.ExponentialSubstep()
        Δt = FT(60)
        # mass that the decay number `x` removes from the start content `q` and the inflow `I`
        # when acting alone with the sedimentation `z`
        removed(x, z, q, I) = x * BMT._residence_mean(z + x, q, I)
        lowest = FT(Inf)
        for z in FT[0, 0.03, 1, 4, 40, 4000], (q, I) in ((FT(1e-3), FT(0)), (FT(1e-3), FT(4e-2)), (FT(0), FT(1e-3))),
            u in FT[1e-4, 0.1, 0.3, 0.9, 1]

            total = q + I
            Δq = -u * total
            pool = BMT.SedimentingPool(total, BMT._residence_mean(z, q, I))
            (s, D) = BMT._transfer_coefficients(Δq, pool, q_min, Δt, one(FT), solver)
            @test s == 0 && D > 0
            # in a box that holds the pool, the decay is that of the substep, to rounding
            z == 0 && I == 0 &&
                @test D ≈ BMT._transfer_coefficients(Δq, total, q_min, Δt, one(FT), solver)[2] rtol = 4 * eps(FT)
            # the decay removes at most the transfer (to the rounding of the mean of the species)
            ratio = removed(D * Δt, z, q, I) / -Δq
            @test ratio <= 1 + 8 * eps(FT)
            lowest = min(lowest, ratio)
            u <= FT(0.3) && @test ratio > FT(0.87)  # measured 0.876 at least
        end
        @test FT(0.77) < lowest < FT(0.8)  # measured 0.775: sedimentation of 40 per step, 0.9 of the pool
        # a source has no decay, and an empty pool a finite one
        pool = BMT.SedimentingPool(FT(1e-3), FT(2e-4))
        @test BMT._transfer_coefficients(FT(1e-4), pool, q_min, Δt, one(FT), solver) == (FT(1e-4) / Δt, FT(0))
        @test BMT._transfer_coefficients(FT(0), pool, q_min, Δt, one(FT), solver) == (FT(0), FT(0))
        @test BMT._transfer_coefficients(FT(0), BMT.SedimentingPool(FT(0), FT(0)), q_min, Δt, one(FT), solver) ==
              (FT(0), FT(0))
    end

    @testset "steady rain shaft ($FT)" begin
        # A cell of a steady rain shaft in air at 50% relative humidity: rain falls through the
        # cell at the rate `D` (10 m/s through 150 m), and its content `q_ss` is steady under the
        # fall-out, the evaporation at the rate `rate` of the scheme, and the inflow
        # `q_ss D + rate`. The rain passes through the cell in 15 s: the steps are up to 40 times
        # as long. Over the step, the cell evaporates `rate Δt` where this is small against the
        # saturation deficit of the cell. `x` is their ratio, with the latent cooling `Γ`.
        ρ, T, D = FT(1), FT(283), FT(10) / FT(150)
        q_sat = q_sat_liq(tps, T, ρ)
        q_vap = q_sat / 2
        for coupling in (CMP.JointVaporRelaxation(), CMP.PerProcessVaporRelaxation()),
            constraint in CELL_CONSTRAINTS, q_ss in FT[1e-5, 1e-3]

            mp_shaft = params_1m_cell(FT; vapor_relaxation = coupling)
            q = Q(0, 0, q_ss, 0)
            rate =
                -BMT.bulk_microphysics_tendencies(
                    BMT.InstantaneousVerbose(), sm, mp_shaft, tps, ρ, T, zero(FT), q_vap + q_ss, q...,
                ).dq_rai_dt
            S_in, D_sed = Q(0, 0, q_ss * D + rate, 0), Q(0, 0, D, 0)
            Γ = BMT._saturation_state(constraint, tps, ρ, T, q_vap + q_ss, q..., (; ρ, T)).Γₗ
            for Δt in FT[1, 10, 60, 300, 600]
                step = BMT.coupled_step_1m(constraint, mp_shaft, tps, ρ, T, zero(FT), q_vap + q_ss, q, S_in, D_sed, Δt)
                evaporated = -sum(step.q_new - q - S_in * Δt + step.q_out)
                x = Γ * rate * Δt / (q_sat - q_vap)
                # measured: within 4.2% (joint) and 7.3% (per process) for the light shaft, whose
                # largest `x` is 0.08, and within 1% for `x < 0.1` of the heavy shaft (steps up to 10 s)
                x < FT(0.1) && @test evaporated ≈ rate * Δt rtol = FT(0.09)
                if coupling isa CMP.JointVaporRelaxation
                    # The joint relaxation evaporates the rain at its rate per unit of the vapor
                    # deficit, and the evaporation fills the deficit: `rate Δt φ₁(-x)`, which for the
                    # heavy shaft is 0.53 `rate Δt` at 600 s (`x = 1.5`). Measured within 4.2%.
                    @test evaporated ≈ rate * Δt * -expm1(-x) / x rtol = FT(0.06)
                    constraint isa BMT.FixedDensityEnergy &&
                        @test q_vap + evaporated < q_sat_liq(tps, T + step.ΔT, ρ)
                else
                    # The rain evaporation of the scheme has no feedback of the vapor: the cell
                    # evaporates `rate Δt` for all `x`, and the heavy shaft ends above saturation at
                    # 600 s. Measured within 7.3%.
                    @test evaporated ≈ rate * Δt rtol = FT(0.09)
                end
            end
        end
    end

    @testset "melt ends at freezing ($FT)" begin
        # Snow of 1 g/kg and rain in air saturated over liquid, which exchanges little vapor: the
        # melting cools the cell to freezing and ends there.
        ρ = FT(1.1)
        for constraint in CELL_CONSTRAINTS, θ in FT[0, 0.05, 0.5, 3], Δt in FT[10, 120, 600]
            T = T_freeze + θ
            q = Q(0, 0, 1e-4, 1e-3)
            q_tot = q_sat_liq(tps, T, ρ) + sum(q)
            step = BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), Δt)
            heating = BMT.PhaseChangeHeating(constraint, tps, T, q_tot, q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
            melted = (step.rates.S_melt_sno_rai + step.rates.S_accr_melt_rai_sno) * Δt
            @test (melted > 0) == (θ > 0)
            @test melted <= BMT._melt_mass(heating, θ) * (1 + FT(1e-3)) + eps(FT) * q.q_sno
            # 2e-3 θ: the change of the heat capacity with the melt in the temperature change
            @test T + step.ΔT >= T_freeze - FT(2e-3) * θ - 64 * eps(FT) * T
        end
        # with evaporation into air at 70% relative humidity, the melting ends when the melting and
        # the evaporation have cooled the cell to freezing; the evaporation continues
        T = T_freeze + FT(0.5)
        q = Q(0, 0, 5e-4, 1e-3)
        q_tot = FT(0.7) * q_sat_liq(tps, T, ρ) + sum(q)
        for constraint in CELL_CONSTRAINTS
            step = BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), FT(600))
            heating = BMT.PhaseChangeHeating(constraint, tps, T, q_tot, q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
            melted = (step.rates.S_melt_sno_rai + step.rates.S_accr_melt_rai_sno) * FT(600)
            @test 0 < step.f_melt < 1
            @test 0 < melted < BMT._melt_mass(heating, FT(0.5))
            @test T + step.ΔT < T_freeze  # by the evaporation after the melting has ended
        end
    end

    @testset "subnormal condensates ($FT)" begin
        ρ, T, Δt = FT(0.085174), FT(198.246), FT(60)
        q_lcl_sub = FT === Float32 ? 4.9f-44 : nextfloat(0.0) * 35
        q_rai_sub = FT === Float32 ? 1.758f-40 : floatmin(FT) / 67
        q = Q(q_lcl_sub, FT(2.2e-10), q_rai_sub, FT(1.148e-10))
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        for constraint in CELL_CONSTRAINTS, q_tot in (FT(2.794e-6), q_si + sum(q))
            step = BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), Δt)
            @test all(isfinite, step.q_new) && all(>=(0), step.q_new)
            @test all(isfinite, step.q_out) && all(>=(0), step.q_out)
            @test isfinite(step.ΔT) && all(isfinite, values(step.rates))
        end
    end

    @testset "inference, allocations, ForwardDiff ($FT)" begin
        ρ, T, Δt = FT(0.9), FT(265), FT(120)
        q = Q(8e-4, 2e-4, 3e-4, 5e-4)
        q_tot = FT(0.97) * q_sat_liq(tps, T, ρ) + sum(q)
        S_in, D_sed = Q(0, 0, 2e-6, 1e-6), Q(1e-4, 1e-4, 5e-3, 2e-3)
        for constraint in CELL_CONSTRAINTS
            args = (constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, D_sed, Δt)
            step = @inferred BMT.coupled_step_1m(args...)
            @test (@inferred BMT.coupled_step(BMT.Microphysics1Moment(), args...)) === step
            @test step.q_new isa Q && step.q_out isa Q && step.ΔT isa FT
            @test cell_allocated_after_warmup(BMT.coupled_step_1m, args) == 0
            @test cell_allocated_after_warmup(BMT.coupled_step, (BMT.Microphysics1Moment(), args...)) == 0
            # negative inputs are treated as zero
            clamped = BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, -S_in, -D_sed, Δt)
            @test clamped == BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), Δt)
            # arguments of different number types: the outputs have the float type of the state for
            # a step width of another float type, and single arguments can be `ForwardDiff.Dual`s
            mixed = @inferred BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, D_sed, 120.0)
            @test mixed.q_new isa Q && mixed.ΔT isa FT && mixed.q_new ≈ step.q_new
            h = FT === Float64 ? 1e-6 : 1.0f-2
            single_argument = (
                (x -> BMT.coupled_step_1m(constraint, mp, tps, ρ, x, zero(FT), q_tot, q, S_in, D_sed, Δt).ΔT, T),
                (x -> BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, D_sed, x).ΔT, Δt),
                (x -> BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), x, q, S_in, D_sed, Δt).ΔT, q_tot),
                (
                    x -> BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, x * S_in, D_sed, Δt).ΔT,
                    one(FT),
                ),
                (
                    x -> BMT.coupled_step_1m(constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, x * D_sed, Δt).ΔT,
                    one(FT),
                ),
            )
            for (g, x) in single_argument
                derivative = FD.derivative(g, x)
                @test isfinite(derivative)
                difference = (g(x * (1 + h)) - g(x * (1 - h))) / (2 * h * x)
                @test derivative ≈ difference rtol = (FT === Float64 ? 1e-5 : 0.2) atol = 1e-6 * abs(difference)
            end
            # derivatives of the end state and of the temperature change with respect to the
            # temperature, the species and the inflow of rain, against central differences
            f(x) = begin
                step = BMT.coupled_step_1m(
                    constraint, mp, tps, ρ, x[1], zero(FT), q_tot, BMT.Condensates1M(x[2], x[3], x[4], x[5]),
                    BMT.Condensates1M(zero(x[6]), zero(x[6]), x[6], oftype(x[6], 1e-6)), D_sed, Δt,
                )
                vcat(step.q_new, step.q_out, SA.SVector(step.ΔT))
            end
            x0 = SA.SVector(T, q..., FT(2e-6))
            jacobian = FD.jacobian(f, x0)
            @test all(isfinite, jacobian)
            if FT === Float64
                for k in 1:6
                    h = 1e-6 * x0[k]
                    difference = (f(Base.setindex(x0, x0[k] + h, k)) - f(Base.setindex(x0, x0[k] - h, k))) / 2h
                    @test isapprox(jacobian[:, k], difference; rtol = 1e-5, atol = 1e-6 * maximum(abs, difference))
                end
            end
            # derivatives with respect to the species and the inflow of a cell without condensate and inflow, below
            # and above freezing
            for T_empty in (FT(265), FT(285))
                q_tot_empty = FT(0.8) * q_sat_liq(tps, T_empty, ρ)
                empty(x) = begin
                    q_x = BMT.Condensates1M(x[1], x[2], x[3], x[4])
                    S_in_x = BMT.Condensates1M(x[5], x[6], x[7], x[8])
                    step = BMT.coupled_step_1m(
                        constraint,
                        mp,
                        tps,
                        ρ,
                        T_empty,
                        zero(FT),
                        q_tot_empty,
                        q_x,
                        S_in_x,
                        D_sed,
                        Δt,
                    )
                    vcat(step.q_new, step.q_out, SA.SVector(step.ΔT))
                end
                @test all(isfinite, FD.jacobian(empty, zero(SA.SVector{8, FT})))
            end
            # derivatives where trace ice and snow melt completely without reaching freezing (`f_melt == 1`, `removed == 1`)
            T_warm = FT(285)
            q_warm = Q(0, 1e-6, 1e-4, 1e-6)
            q_tot_warm = FT(0.95) * q_sat_liq(tps, T_warm, ρ) + sum(q_warm)
            warm_melt(x) = begin
                step_w = BMT.coupled_step_1m(
                    constraint, mp, tps, ρ, x[1], zero(FT), q_tot_warm,
                    BMT.Condensates1M(x[2], x[3], x[4], x[5]), S_in, D_sed, FT(600),
                )
                vcat(step_w.q_new, step_w.q_out, SA.SVector(step_w.ΔT))
            end
            @test BMT.coupled_step_1m(
                constraint, mp, tps, ρ, T_warm, zero(FT), q_tot_warm, q_warm, S_in, D_sed, FT(600),
            ).f_melt == one(FT)
            @test all(isfinite, FD.jacobian(warm_melt, SA.SVector(T_warm, q_warm...)))
        end
    end
end

#####
##### Accuracy against a reference of many steps
#####

# Cells of the accuracy test: the states of the box test of the substep
# (`bulk_step_accuracy_tests.jl`) with three settings of the sedimentation, and
# melting snow just above freezing with and without evaporation.
function accuracy_cells(FT, tps)
    Q = BMT.Condensates1M{FT}
    q_sat_ice(T, ρ) = TDI.saturation_vapor_specific_content_over_ice(tps, FT(T), FT(ρ))
    state(ρ, T, q_vap, q) = (; ρ = FT(ρ), T = FT(T), q = Q(q...), q_tot = FT(q_vap + sum(q)))
    states = (
        state(1.0, 288, q_sat_liq(tps, FT(288), FT(1.0)), (1e-3, 0, 2e-4, 0)),
        state(1.1, 290, 0.7 * q_sat_liq(tps, FT(290), FT(1.1)), (0, 0, 5e-4, 0)),
        state(1.0, 285, 1.02 * q_sat_liq(tps, FT(285), FT(1.0)), (0, 0, 0, 0)),
        state(0.8, 258, q_sat_liq(tps, FT(258), FT(0.8)), (5e-4, 1e-4, 0, 2e-4)),
        state(1.1, 275, 0.9 * q_sat_liq(tps, FT(275), FT(1.1)), (0, 0, 1e-4, 1e-3)),
        state(0.5, 240, 1.05 * q_sat_ice(240, 0.5), (0, 2e-4, 0, 1e-4)),
        state(0.9, 265, q_sat_liq(tps, FT(265), FT(0.9)), (8e-4, 2e-4, 3e-4, 5e-4)),
        # melting snow 0.5 K above freezing: saturated, and at 70% relative humidity
        state(1.1, 273.65, q_sat_liq(tps, FT(273.65), FT(1.1)), (0, 0, 1e-4, 1e-3)),
        state(1.1, 273.65, 0.7 * q_sat_liq(tps, FT(273.65), FT(1.1)), (0, 0, 1e-4, 1e-3)),
    )
    sedimentation = (
        (; S_in = Q(0, 0, 0, 0), D_sed = Q(0, 0, 0, 0)),                    # box
        (; S_in = Q(0, 0, 1e-6, 5e-7), D_sed = Q(1e-5, 1e-4, 4e-3, 1e-3)),  # inflow and fall-out of a deep cell
        (; S_in = Q(0, 0, 0, 0), D_sed = Q(1e-4, 1e-3, 4e-2, 1e-2)),        # fall-out of a shallow cell
    )
    return [merge(s, sed) for s in states for sed in sedimentation]
end

const CELL_SCAN_SIZE = 200

"""
    scan_cells(FT, tps)

`CELL_SCAN_SIZE` cells with their step widths, spread over densities of 0.3 to 1.3 kg/m³,
temperatures of 235 to 300 K, relative humidities of 50% to 110%, species of 1e-7 to 1e-3
kg/kg (each absent in 30% of the cells), sedimentation decays of rain and snow of 1e-4 to
4e-2 1/s (those of the cloud a hundredth of them), inflows of rain and snow of 1e-8 to 1e-6
kg/kg/s (each absent in half of the cells), and steps of 10 to 600 s. The coordinate `k` of
the cell `n` is the fractional part of `n √pₖ` with the prime `pₖ`, which is the same number
in every Julia version.
"""
function scan_cells(FT, tps)
    Q = BMT.Condensates1M{FT}
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    log_uniform(u, lo, hi) = lo * (hi / lo)^u
    # log-uniform between `lo` and `hi` for the fraction `1 - absent` of the cells, zero for the others
    present(u, absent, lo, hi) = u < absent ? 0.0 : log_uniform((u - absent) / (1 - absent), lo, hi)
    return map(1:CELL_SCAN_SIZE) do n
        u = map(p -> mod(n * sqrt(p), 1), primes)
        ρ, T = FT(0.3 + u[1]), FT(235 + 65 * u[2])
        q = Q(map(x -> present(x, 0.3, 1e-7, 1e-3), u[4:7])...)
        q_tot = FT(0.5 + 0.6 * u[3]) * q_sat_liq(tps, T, ρ) + sum(q)
        D_rai, D_sno = log_uniform(u[9], 1e-4, 4e-2), log_uniform(u[10], 1e-4, 4e-2)
        D_sed = Q(D_rai / 100, D_sno / 100, D_rai, D_sno)
        S_in = Q(0, 0, present(u[11], 0.5, 1e-8, 1e-6), present(u[12], 0.5, 1e-8, 1e-6))
        (; ρ, T, q, q_tot, S_in, D_sed, Δt = log_uniform(u[8], 10.0, 600.0))
    end
end

const CELL_STEP_WIDTHS = (10, 60, 300)  # Δt [s]
const CELL_STEPS = (1, 2, 4)
const CELL_N_REF = 4000

"""
    cell_step_error(result, reference, q₀)

Largest error of the species and of the outflow of `result` against `reference`, relative to
the largest change of a species and the largest outflow of the reference.
"""
function cell_step_error(result, reference, q₀)
    scale = max(maximum(abs, reference.q - q₀), maximum(reference.q_out), 1e-9)
    return max(maximum(abs, result.q - reference.q), maximum(abs, result.q_out - reference.q_out)) / scale
end

# step widths of a cell: its own, or those of `CELL_STEP_WIDTHS`
cell_step_widths(cell) = hasproperty(cell, :Δt) ? (cell.Δt,) : CELL_STEP_WIDTHS

"""
    cell_step_errors(FT, constraint, cells = accuracy_cells)

Errors of `n in CELL_STEPS` steps of the cell step against `CELL_N_REF` steps for the cells
`cells(FT, tps)`, one row per cell and step width and one column per `n`, and the error of
the reference with half as many steps.
"""
function cell_step_errors(FT, constraint, make_cells = accuracy_cells)
    tps = TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics1MParams(FT)
    tps64 = TD.Parameters.ThermodynamicsParameters(Float64)
    mp64 = CMP.Microphysics1MParams(Float64)
    cells = make_cells(FT, tps)
    cells64 = make_cells(Float64, tps64)
    n_widths = length(cell_step_widths(first(cells)))
    errors = zeros(length(cells) * n_widths, length(CELL_STEPS))
    reference_errors = zeros(size(errors, 1))
    for (i, cell) in enumerate(cells), (j, Δt) in enumerate(cell_step_widths(cells64[i]))
        row = (i - 1) * n_widths + j
        reference = cell_steps(constraint, mp64, tps64, cells64[i], Δt, CELL_N_REF)
        half = cell_steps(constraint, mp64, tps64, cells64[i], Δt, CELL_N_REF ÷ 2)
        reference_errors[row] = cell_step_error(half, reference, cells64[i].q)
        for (col, n) in enumerate(CELL_STEPS)
            result = cell_steps(constraint, mp, tps, cell, Δt, n)
            errors[row, col] =
                cell_step_error((; q = Float64.(result.q), q_out = Float64.(result.q_out)), reference, cells64[i].q)
        end
    end
    return (; errors, reference_errors)
end

cell_mean(x) = sum(x) / length(x)
cell_median(x) = (y = sort(x); n = length(y); isodd(n) ? y[(n + 1) ÷ 2] : (y[n ÷ 2] + y[n ÷ 2 + 1]) / 2)
cell_statistics(errors) =
    (;
        median = map(cell_median, eachcol(errors)),
        mean = map(cell_mean, eachcol(errors)),
        max = map(maximum, eachcol(errors)),
    )

# Statistics of the error over the 27 cells and 3 step widths, per number of
# steps n = 1, 2, 4, measured with this file in `Float64` for the default
# `Microphysics1MParams` (ClimaParams 1.3.14). The test allows 10% above them.
# The largest errors are those of the snow that melts at 70% relative humidity
# 0.5 K above freezing: the evaporation cools the cell below freezing within a
# step of 60 s or 300 s, where the collected rain freezes, and one step holds the
# rates of its start.
const CELL_ERRORS = (;
    FixedDensityEnergy = (;
        median = (0.0537, 0.0181, 0.00854),
        mean = (0.101, 0.0328, 0.0164),
        max = (0.919, 0.226, 0.0897),
    ),
    FixedPressureEnthalpy = (;
        median = (0.0328, 0.0176, 0.00866),
        mean = (0.0885, 0.0290, 0.0142),
        max = (0.855, 0.171, 0.0895),
    ),
)

# The same statistics over the `CELL_SCAN_SIZE` cells of `scan_cells`, each with
# its own step width of 10 to 600 s. The errors above 1 are those of two kinds
# of cells. In subsaturated cells with precipitation and a little cloud
# condensate, the joint relaxation lets the cloud condensate relax the vapor
# beyond its pool (`_joint_vapor_transfers`), and one step evaporates a fraction
# of the precipitation that the reference evaporates. In cold supersaturated
# cells without cloud ice, the deposition of one step goes to the cloud ice,
# most of which the reference converts to snow within the step.
const CELL_SCAN_ERRORS = (;
    FixedDensityEnergy = (;
        median = (0.144, 0.0447, 0.0189),
        mean = (0.244, 0.112, 0.0578),
        max = (3.19, 2.33, 0.999),
    ),
    FixedPressureEnthalpy = (;
        median = (0.128, 0.0440, 0.0187),
        mean = (0.244, 0.112, 0.0548),
        max = (3.39, 2.16, 0.978),
    ),
)

function test_cell_step_accuracy()
    cases = (
        # cells, pinned statistics, bound on the error of the reference
        (accuracy_cells, CELL_ERRORS, 1e-3),      # measured 1.0e-4
        (scan_cells, CELL_SCAN_ERRORS, 3e-3),     # measured 7.1e-4
    )
    @testset "accuracy against a reference of many steps" begin
        for constraint in CELL_CONSTRAINTS, (cells, pinned, reference_bound) in cases
            name = nameof(typeof(constraint))
            @testset "$name, $cells" begin
                (; errors, reference_errors) = cell_step_errors(Float64, constraint, cells)
                @test maximum(reference_errors) < reference_bound
                stats = cell_statistics(errors)
                for statistic in stats
                    @test issorted(statistic; rev = true)
                end
                for key in keys(stats), col in eachindex(CELL_STEPS)
                    @test stats[key][col] <= 1.1 * pinned[name][key][col]
                end
                stats32 = cell_statistics(cell_step_errors(Float32, constraint, cells).errors)
                for key in keys(stats32), col in eachindex(CELL_STEPS)
                    @test stats32[key][col] <= 1.1 * pinned[name][key][col]
                end
            end
        end
    end
end

@testset "1M cell step" begin
    for FT in (Float64, Float32)
        test_cell_step(FT)
    end
    test_cell_step_accuracy()
end
nothing
