using Test

import ForwardDiff as FD
import Random
import StaticArrays as SA

import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.MicrophysicsNonEq as CMNonEq
import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.ThermodynamicsInterface.TD as TD

# Tests of the 1-moment cell step `coupled_step(::Microphysics1Moment, ...)`:
# the microphysics of one cell with sedimentation as an inflow rate and a decay
# rate per species, under a thermodynamic constraint. The step is checked
# without sedimentation, against a reference of many steps, and for budgets and
# bounds over random cells.

const CELL_CONSTRAINTS = (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy())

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

Take `n` steps of `coupled_step` of width `Δt / n` from `cell = (; ρ, T, q_tot, q, S_in,
D_sed)`: the temperature changes by `ΔT`, and the total water by the inflow minus the outflow
of each step. Returns `(; q, q_out, T, q_tot)` with the outflow summed over the steps.
"""
function cell_steps(constraint, mp, tps, (; ρ, T, q_tot, q, S_in, D_sed), Δt, n)
    sm = MS.Microphysics1Moment()
    Δt_sub = oftype(T, Δt) / n
    q_out = zero(q)
    for _ in 1:n
        step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(T), q_tot, q, S_in, D_sed, Δt_sub)
        q = step.q_new
        q_out += step.q_out
        T += step.ΔT
        q_tot += sum(S_in) * Δt_sub - sum(step.q_out)
    end
    return (; q, q_out, T, q_tot)
end

# contribution of a process term with realized rate `r` [kg/kg/s] to each species in `Q`
function rate_species_contribution(::MS.Transfer{Donor, Receiver}, r, ::Type{Q}) where {Donor, Receiver, Q}
    dq = Base.setindex(zero(Q), -r, Donor)
    return Base.setindex(dq, dq[Receiver] + r, Receiver)
end
rate_species_contribution(
    ::Union{MS.VaporExchange{C}, MS.VaporRelaxation{C}, MS.JointVaporTransfer{C}}, r, ::Type{Q},
) where {C, Q} = Base.setindex(zero(Q), r, C)
sum_process_rates(terms, rates, ::Type{Q}) where {Q} =
    sum(map((t, r) -> rate_species_contribution(t, r, Q), values(terms), values(rates)))

@noinline cell_splat_call(f::F, args::T) where {F, T <: Tuple} = f(args...)
function cell_allocated_after_warmup(f::F, args::T) where {F, T <: Tuple}
    cell_splat_call(f, args)
    return @allocated cell_splat_call(f, args)
end

# Physically consistent random 1M cell state: liquid species and liquid inflows only at
# `T >= T_hom`, cloud ice only at `T <= T_freeze`, snow up to the melting layer
# (`T <= T_freeze + 6 K`), and sedimentation decays `v_term / Δz` from the scheme's
# terminal velocities over a grid cell depth `Δz` (or zero in 25% of cells).
function random_physical_cell_1m(
    rng, ::Type{FT}, mp, tps, stokes_vel, small_ice_vel;
    T_lo = 225.0, T_hi = 300.0, q_hi = 1e-3, S_precip_hi = 1e-5, Δz_lo = 30.0, Δz_hi = 1000.0, p_absent = 0.3,
) where {FT}
    Q = MS.Condensates1M{FT}
    T_freeze = TDI.T_freeze(tps)
    T_hom = CMP.process_params(mp, CMP.CloudLiquidFormation()).T_hom
    log_u(lo, hi) = FT(lo * (hi / lo)^rand(rng))
    draw(allow, p_zero, lo, hi) = (!allow || rand(rng) < p_zero) ? zero(FT) : log_u(lo, hi)

    ρ = FT(0.3 + rand(rng))
    # Sample the 0..+1.5 °C melting layer explicitly in 15% of draws so partial snow-melt arrest is well covered
    T = rand(rng) < 0.15 ? T_freeze + FT(1.5 * rand(rng)) : FT(T_lo + (T_hi - T_lo) * rand(rng))
    allow_liq = T >= T_hom
    allow_icl = T <= T_freeze
    allow_sno = T <= T_freeze + FT(6)

    q = Q(
        draw(allow_liq, p_absent, 1e-7, q_hi),
        draw(allow_icl, p_absent, 1e-7, q_hi),
        draw(allow_liq, p_absent, 1e-7, q_hi),
        draw(allow_sno, p_absent, 1e-7, q_hi),
    )
    Δt = FT(10.0^(3 * rand(rng)))
    S_in = Q(
        draw(allow_liq, 0.7, 1e-11, 1e-8),
        draw(allow_icl, 0.7, 1e-11, 1e-8),
        draw(allow_liq, 0.5, 1e-9, S_precip_hi),
        draw(allow_sno, 0.5, 1e-9, S_precip_hi),
    )
    D_sed = if rand(rng) < 0.25
        zero(Q)
    else
        Δz = log_u(Δz_lo, Δz_hi)
        q_fall = max.(q, S_in * Δt, FT(1e-5))
        v_lcl = CMNonEq.terminal_velocity(mp.cloud.liquid, stokes_vel, ρ, q_fall.q_lcl)
        v_icl = CMNonEq.terminal_velocity(mp.cloud.ice, small_ice_vel, ρ, q_fall.q_icl)
        v_rai = CM1.terminal_velocity(mp.precip.rain, mp.terminal_velocity.rain, ρ, q_fall.q_rai)
        v_sno = CM1.terminal_velocity(mp.precip.snow, mp.terminal_velocity.snow, ρ, q_fall.q_sno)
        Q(v_lcl, v_icl, v_rai, v_sno) / Δz
    end
    return (; ρ, T, q, S_in, D_sed, Δt)
end

function test_cell_step(FT)
    tps = TD.Parameters.ThermodynamicsParameters(FT)
    Q = MS.Condensates1M{FT}
    mp = params_1m_cell(FT)
    stokes_vel = CMP.StokesRegimeVelType(FT)
    small_ice_vel = CMP.Chen2022VelType(FT).small_ice
    sm = MS.Microphysics1Moment()
    T_freeze = TDI.T_freeze(tps)
    L_over_c = TD.Parameters.LH_s0(tps) / TD.Parameters.cv_d(tps)

    @testset "budgets and bounds over random cells ($FT)" begin
        rng = Random.MersenneTwister(6)
        n_limited, n_vapor_limited, n_arrested = 0, 0, 0
        below_floor, above_saturation = Float64[], Float64[]
        q_sat_ice(T, ρ) = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        for constraint in CELL_CONSTRAINTS, _ in 1:1200
            (; ρ, T, q, S_in, D_sed, Δt) = random_physical_cell_1m(rng, FT, mp, tps, stokes_vel, small_ice_vel)
            T_hom = CMP.process_params(mp, CMP.CloudLiquidFormation()).T_hom
            q_sat_ref = T < T_hom ? q_sat_ice(T, ρ) : q_sat_liq(tps, T, ρ)
            q_vap = FT(0.5 + 0.7 * rand(rng)) * q_sat_ref
            step =
                @inferred MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_vap + sum(q), q, S_in, D_sed, Δt)
            (; q_new, q_out, ΔT, rates, limiters) = step
            (; α_cap, f_lim, f_melt) = limiters
            supply = q + S_in * Δt
            scale = maximum(supply) + q_vap
            @test all(isfinite, q_new) && all(isfinite, q_out)
            @test isfinite(ΔT) && all(isfinite, values(rates))
            @test 0 <= α_cap <= 1 && 0 <= f_lim <= 1 && 0 <= f_melt <= 1
            # non-negative species and outflow, which is part of the supply and of the gain from the vapor
            @test all(>=(-8 * eps(FT) * scale), q_new) && all(>=(0), q_out)
            @test sum(q_new) + sum(q_out) <= (sum(supply) + q_vap) * (1 + 16 * eps(FT))
            # mass budget: the species change by the inflow, the outflow and the rates of the processes
            Δq_mp = q_new - q - S_in * Δt + q_out
            state = MS._source_state(mp, tps, ρ, T, zero(FT), q_vap + sum(q), q...)
            terms = MS._foldl_source_terms(merge, (;), mp, tps, state, MS._vapor_source_terms(mp, tps, state))
            @test isapprox(sum_process_rates(terms, rates, Q) * Δt, Δq_mp; atol = 64 * eps(FT) * scale)
            # vapor closure: the vapor stays non-negative
            @test q_vap - sum(Δq_mp) >= -16 * eps(FT) * scale
            # the temperature change is that of the microphysical change, within the bound
            heating = MS.PhaseChangeHeating(constraint, tps, T, q_vap + sum(q), q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
            rounding = 64 * eps(FT) * scale * L_over_c
            @test ΔT ≈ MS.phase_change_ΔT(heating, Δq_mp) atol = rounding
            @test abs(ΔT) <= mp.max_latent_heating_rate * Δt * (1 + 16 * eps(FT)) + rounding
            # Melting does not take a cell that starts above freezing below it: it cools the cell by
            # at most its excess over freezing, and a cell that the other phase changes warm ends
            # above freezing (the factor 1e-3 is the change of the heat capacity with the melt)
            melted =
                (
                    rates.S_melt_icl_lcl + rates.S_melt_sno_rai + rates.S_accr_melt_lcl_sno +
                    rates.S_accr_melt_icl_rai + rates.S_accr_melt_rai_sno
                ) * Δt
            cooling = MS._fusion_cooling(heating, melted)
            θ = max(T - T_freeze, 0)
            @test cooling <= θ * (1 + FT(1e-3)) + rounding
            (T >= T_freeze) & (ΔT + cooling >= 0) && @test T + ΔT >= T_freeze - FT(1e-3) * θ - rounding
            # Vapor after the step against the lower saturation at the temperature after the step, and
            # against liquid saturation, at fixed density. Cells that warm or cool by 2 K or more are
            # left out: the joint relaxation and the vapor limiter hold the saturation linear in ΔT.
            if constraint isa MS.FixedDensityEnergy && abs(ΔT) < 2
                T_new, q_vap_new = T + ΔT, q_vap - sum(Δq_mp)
                q_sat_new = q_sat_liq(tps, T_new, ρ)
                floor = min(q_vap, q_sat_new, T_new < T_freeze ? q_sat_ice(T_new, ρ) : q_sat_new)
                push!(below_floor, max(floor - q_vap_new, 0) / q_sat_new)
                push!(above_saturation, max(q_vap_new - max(q_vap, q_sat_new), 0) / q_sat_new)
            end
            n_limited += f_lim < 1
            n_vapor_limited += α_cap < 1
            n_arrested += f_melt < 1
        end
        @test n_limited > 100 && n_vapor_limited > 100 && n_arrested > 20
        @test length(below_floor) > 300
        # measured: at most 0.0108, and 0.0046 for the 99% quantile
        @test maximum(below_floor) < 0.02 && sort(below_floor)[round(Int, 0.99 * end)] < 0.006
        @test maximum(above_saturation) < 0.01
    end

    @testset "positivity and water conservation under dry/heavy-shaft stress ($FT)" begin
        rng = Random.MersenneTwister(19)
        for constraint in CELL_CONSTRAINTS
            for i in 1:400
                (; ρ, T, q, S_in, D_sed, Δt) = random_physical_cell_1m(
                    rng, FT, mp, tps, stokes_vel, small_ice_vel;
                    T_lo = 215.0, T_hi = 305.0, q_hi = 1e-2, S_precip_hi = 1e-3,
                    Δz_lo = 15.0, Δz_hi = 500.0, p_absent = 0.25,
                )
                q_sat = T < T_freeze ? TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ) : q_sat_liq(tps, T, ρ)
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
                q_tot_in = q_vap + sum(q)
                step =
                    @inferred MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot_in, q, S_in, D_sed, Δt)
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

    @testset "corrupted transport inputs guard ($FT)" begin
        # Numerical advection in a host model can occasionally deliver negative tracers,
        # `q_tot < sum(q)`, ice advected into warm air, or supercooled liquid below `T_hom`.
        bad_cases = (
            (FT(1.1), FT(300), FT(1e-4), Q(0, 1e-3, 0, 1e-3), Q(0, 1e-5, 0, 1e-5), Q(1e-2, 1e-3, 1e-4, 1e-4)),
            (FT(0.4), FT(210), FT(1e-5), Q(2e-3, 0, 2e-3, 0), Q(1e-5, 0, 1e-4, 0), Q(1e-3, 0, 5e-2, 0)),
            (FT(1.0), FT(280), FT(-1e-4), Q(-1e-5, -1e-5, 1e-3, 0), Q(-1e-6, 0, -1e-6, 0), Q(-1e-3, 0, 1e-2, 0)),
        )
        for constraint in CELL_CONSTRAINTS, (ρ_b, T_b, q_tot_b, q_b, S_b, D_b) in bad_cases
            step =
                @inferred MS.coupled_step(sm, constraint, mp, tps, ρ_b, T_b, zero(FT), q_tot_b, q_b, S_b, D_b, FT(60))
            @test all(isfinite, step.q_new) && all(>=(zero(FT)), step.q_new)
            @test all(isfinite, step.q_out) && all(>=(zero(FT)), step.q_out)
            @test isfinite(step.ΔT) && all(isfinite, values(step.rates))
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
            step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_vap, zero(Q), S_in, D_sed, Δt)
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
            constraint isa MS.FixedDensityEnergy && @test excess <= FT(0.03) * (q_sat - q_vap)
            @test q_vap + evaporated <= q_sat
        end
        # a column of two cells: the rain that leaves the upper cell enters the lower, empty cell
        # within the step and evaporates there
        constraint, Δt = MS.FixedDensityEnergy(), FT(120)
        D_sed = Q(0, 0, 5e-3, 0)
        upper = MS.coupled_step(
            sm, constraint, mp, tps, ρ, T, zero(FT), q_sat + FT(1e-3), Q(0, 0, 1e-3, 0), zero(Q), D_sed, Δt,
        )
        @test upper.q_out.q_rai > FT(2e-4)
        lower = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_vap, zero(Q), upper.q_out / Δt, D_sed, Δt)
        @test lower.rates.S_phase_change_vap_rai < 0
        @test 0 < lower.q_new.q_rai + lower.q_out.q_rai < upper.q_out.q_rai
    end

    @testset "decay matched to a transfer under sedimentation ($FT)" begin
        Δt = FT(60)
        # mass that the decay number `x` removes from the start content `q` and the inflow `I`
        # when acting alone with the sedimentation `z`
        removed(x, z, q, I) = x * MS._residence_mean(z + x, q, I)
        lowest = FT(Inf)
        for z in FT[0, 0.03, 1, 4, 40, 4000], (q, I) in ((FT(1e-3), FT(0)), (FT(1e-3), FT(4e-2)), (FT(0), FT(1e-3))),
            u in FT[1e-4, 0.1, 0.3, 0.9, 1]

            total = q + I
            Δq = -u * total
            pool = MS.SedimentingPool(total, MS._residence_mean(z, q, I))
            D = MS._matched_decay(Δq, pool, Δt)
            @test D > 0
            # without sedimentation, the decay leaves the fraction `1 - u` of the pool, and at least `eps` of it
            z == 0 && I == 0 && @test D * Δt ≈ -log1p(-min(u, 1 - eps(FT))) rtol = 4 * eps(FT)
            # the decay removes at most the transfer (to the rounding of the mean of the species)
            ratio = removed(D * Δt, z, q, I) / -Δq
            @test ratio <= 1 + 8 * eps(FT)
            lowest = min(lowest, ratio)
            u <= FT(0.3) && @test ratio > FT(0.87)  # measured 0.876 at least
        end
        @test FT(0.77) < lowest < FT(0.8)  # measured 0.775: sedimentation of 40 per step, 0.9 of the pool
        # a source has no decay, and neither has an empty pool, also with a largest decay
        pool = MS.SedimentingPool(FT(1e-3), FT(2e-4))
        empty_pool = MS.SedimentingPool(FT(0), FT(0))
        for D_max in (FT(0), FT(0.1))
            decay(Δq, pool) = MS._bounded_decay(MS.JointVaporTransfer(:q_rai, FT(Δq), D_max), pool, Δt)
            @test decay(1e-4, pool) == decay(0, pool) == decay(0, empty_pool) == 0
        end
        # the partials of a `ForwardDiff.Dual` do not make a transfer out of an empty pool
        dual(value, partial) = FD.Dual(FT(value), FT(partial))
        dual_transfer = MS.JointVaporTransfer(:q_lcl, dual(-0.0, -1), dual(0.1, 0))
        @test MS._bounded_decay(dual_transfer, MS.SedimentingPool(dual(0, 0), dual(0, 0)), Δt) == 0
        # a cloud that decays at the largest decay takes it exactly, also where it leaves less than a rounding unit
        for q in FT[3e-4, 1e-15], x in FT[1e-3, 0.5, 6, 14, 16, 30, 40, 300]
            cloud = MS._decaying_cloud(q, x)
            transfer = MS.JointVaporTransfer(:q_lcl, -MS._mass_lost_to_vapor(cloud), x / Δt)
            @test MS._bounded_decay(transfer, MS.SedimentingPool(q, q), Δt) == x / Δt
        end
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
        for constraint in CELL_CONSTRAINTS, q_ss in FT[1e-5, 1e-3]
            q = Q(0, 0, q_ss, 0)
            micro = (; q_tot = q_vap + q_ss, q_lcl = zero(FT), q_icl = zero(FT), q_rai = q_ss, q_sno = zero(FT))
            rate =
                -CM1.conv_q_rai_to_q_vap(
                    mp.processes.rain_condensation_evaporation, mp, tps, micro, (; ρ, T, w = zero(FT)),
                )
            S_in, D_sed = Q(0, 0, q_ss * D + rate, 0), Q(0, 0, D, 0)
            Γ = MS._saturation_state(constraint, tps, ρ, T, q_vap + q_ss, q..., (; ρ, T)).Γₗ
            for Δt in FT[1, 10, 60, 300, 600]
                step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_vap + q_ss, q, S_in, D_sed, Δt)
                evaporated = -sum(step.q_new - q - S_in * Δt + step.q_out)
                x = Γ * rate * Δt / (q_sat - q_vap)
                x < FT(0.1) && @test evaporated ≈ rate * Δt rtol = FT(0.09)
                # The joint relaxation evaporates the rain at its rate per unit of the vapor
                # deficit, and the evaporation fills the deficit: `rate Δt φ₁(-x)`, which for the
                # heavy shaft is 0.53 `rate Δt` at 600 s (`x = 1.5`). Measured within 4.2%.
                @test evaporated ≈ rate * Δt * -expm1(-x) / x rtol = FT(0.06)
                constraint isa MS.FixedDensityEnergy &&
                    @test q_vap + evaporated < q_sat_liq(tps, T + step.ΔT, ρ)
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
            step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), Δt)
            heating = MS.PhaseChangeHeating(constraint, tps, T, q_tot, q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
            melted = (step.rates.S_melt_sno_rai + step.rates.S_accr_melt_rai_sno) * Δt
            @test (melted > 0) == (θ > 0)
            @test melted <= MS._melt_mass(heating, θ) * (1 + FT(1e-3)) + eps(FT) * q.q_sno
            # 2e-3 θ: the change of the heat capacity with the melt in the temperature change
            @test T + step.ΔT >= T_freeze - FT(2e-3) * θ - 64 * eps(FT) * T
        end
        # with evaporation into air at 70% relative humidity, the melting ends when the melting and
        # the evaporation have cooled the cell to freezing; the evaporation continues
        T = T_freeze + FT(0.5)
        q = Q(0, 0, 5e-4, 1e-3)
        q_tot = FT(0.7) * q_sat_liq(tps, T, ρ) + sum(q)
        for constraint in CELL_CONSTRAINTS
            step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), FT(600))
            heating = MS.PhaseChangeHeating(constraint, tps, T, q_tot, q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
            melted = (step.rates.S_melt_sno_rai + step.rates.S_accr_melt_rai_sno) * FT(600)
            @test 0 < step.limiters.f_melt < 1
            @test 0 < melted < MS._melt_mass(heating, FT(0.5))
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
            step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), Δt)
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
            args = (sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, D_sed, Δt)
            step = @inferred MS.coupled_step(args...)
            @test step.q_new isa Q && step.q_out isa Q && step.ΔT isa FT
            @test cell_allocated_after_warmup(MS.coupled_step, args) == 0
            # negative inputs are treated as zero
            clamped = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, -S_in, -D_sed, Δt)
            @test clamped == MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, zero(q), zero(q), Δt)
            @test all(iszero, clamped.q_out)
            # arguments of different number types: the outputs have the float type of the state for
            # a step width of another float type, and single arguments can be `ForwardDiff.Dual`s
            mixed = @inferred MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, D_sed, 120.0)
            @test mixed.q_new isa Q && mixed.ΔT isa FT && mixed.q_new ≈ step.q_new
            h = FT === Float64 ? 1e-6 : 1.0f-2
            single_argument = (
                (x -> MS.coupled_step(sm, constraint, mp, tps, ρ, x, zero(FT), q_tot, q, S_in, D_sed, Δt).ΔT, T),
                (x -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, D_sed, x).ΔT, Δt),
                (x -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), x, q, S_in, D_sed, Δt).ΔT, q_tot),
                (
                    x -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, x * S_in, D_sed, Δt).ΔT,
                    one(FT),
                ),
                (
                    x -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, q, S_in, x * D_sed, Δt).ΔT,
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
                step = MS.coupled_step(
                    sm, constraint, mp, tps, ρ, x[1], zero(FT), q_tot, MS.Condensates1M(x[2], x[3], x[4], x[5]),
                    MS.Condensates1M(zero(x[6]), zero(x[6]), x[6], oftype(x[6], 1e-6)), D_sed, Δt,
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
                    q_x = MS.Condensates1M(x[1], x[2], x[3], x[4])
                    S_in_x = MS.Condensates1M(x[5], x[6], x[7], x[8])
                    step = MS.coupled_step(
                        sm, constraint, mp, tps, ρ, T_empty, zero(FT), q_tot_empty, q_x, S_in_x, D_sed, Δt,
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
                step_w = MS.coupled_step(
                    sm, constraint, mp, tps, ρ, x[1], zero(FT), q_tot_warm,
                    MS.Condensates1M(x[2], x[3], x[4], x[5]), S_in, D_sed, FT(600),
                )
                vcat(step_w.q_new, step_w.q_out, SA.SVector(step_w.ΔT))
            end
            @test MS.coupled_step(
                sm, constraint, mp, tps, ρ, T_warm, zero(FT), q_tot_warm, q_warm, S_in, D_sed, FT(600),
            ).limiters.f_melt == one(FT)
            @test all(isfinite, FD.jacobian(warm_melt, SA.SVector(T_warm, q_warm...)))
        end
    end

    @testset "non-default Microphysics1MOptions variants and w-dependent Kessler ($FT)" begin
        constraint = MS.FixedDensityEnergy()
        q_sat_ice(T, ρ) = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        function check_step_invariants(mp_v, ρ_v, T_v, w_v, q_tot_v, q_v, S_v = zero(Q), D_v = zero(Q), Δt_v = FT(60))
            args = (sm, constraint, mp_v, tps, ρ_v, T_v, w_v, q_tot_v, q_v, S_v, D_v, Δt_v)
            step = @inferred MS.coupled_step(args...)
            @test cell_allocated_after_warmup(MS.coupled_step, args) == 0
            @test all(isfinite, step.q_new) && all(>=(zero(FT)), step.q_new)
            @test all(isfinite, step.q_out) && all(>=(zero(FT)), step.q_out)
            @test isfinite(step.ΔT) && all(isfinite, values(step.rates))
            Δq_mp = step.q_new - q_v - S_v * Δt_v + step.q_out
            st = MS._source_state(mp_v, tps, ρ_v, T_v, w_v, q_tot_v, q_v...)
            tms = MS._foldl_source_terms(merge, (;), mp_v, tps, st, MS._vapor_source_terms(mp_v, tps, st))
            scale = max(sum(q_v) + sum(S_v) * Δt_v + q_tot_v, floatmin(FT))
            @test isapprox(sum_process_rates(tms, step.rates, Q) * Δt_v, Δq_mp; atol = 64 * eps(FT) * scale)
            return step
        end

        # 1. Rain autoconversion and liquid-rain accretion variants
        ρ_w, T_w = FT(1.1), FT(285)
        q_w = Q(1.2e-3, 0, 1e-4, 0)
        q_tot_w = q_sat_liq(tps, T_w, ρ_w) + sum(q_w)
        mp_nd = CMP.Microphysics1MParams(FT; rain_autoconversion = CMP.PrescribedNd())
        mp_kk = CMP.Microphysics1MParams(
            FT;
            rain_autoconversion = CMP.KK2000Autoconversion(),
            cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
        )
        mp_no_warm = CMP.Microphysics1MParams(
            FT;
            rain_autoconversion = nothing,
            cloud_liquid_rain_accretion = nothing,
        )
        s_def = check_step_invariants(mp, ρ_w, T_w, zero(FT), q_tot_w, q_w)
        s_nd = check_step_invariants(mp_nd, ρ_w, T_w, zero(FT), q_tot_w, q_w)
        s_kk = check_step_invariants(mp_kk, ρ_w, T_w, zero(FT), q_tot_w, q_w)
        s_no_warm = check_step_invariants(mp_no_warm, ρ_w, T_w, zero(FT), q_tot_w, q_w)
        @test s_nd.rates.S_acnv_lcl_rai > 0 && s_nd.rates.S_acnv_lcl_rai != s_def.rates.S_acnv_lcl_rai
        @test s_kk.rates.S_acnv_lcl_rai > 0 && s_kk.rates.S_accr_lcl_rai != s_def.rates.S_accr_lcl_rai
        @test s_no_warm.rates.S_acnv_lcl_rai == 0 && s_no_warm.rates.S_accr_lcl_rai == 0

        # 2. Vertical-velocity-dependent Kessler1M (`w != 0`)
        mp_vd = CMP.Microphysics1MParams(
            CP.create_toml_dict(
                FT;
                override_file = Dict(
                    "rain_autoconversion_timescale_stratiform_scale" => Dict("value" => 10.0, "type" => "float"),
                    "cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale" =>
                        Dict("value" => 2.0, "type" => "float"),
                ),
            ),
        )
        q_vd = Q(8e-4, 0, 0, 0)
        q_tot_vd = q_sat_liq(tps, T_w, ρ_w) + sum(q_vd)
        s_down = check_step_invariants(mp_vd, ρ_w, T_w, FT(-2), q_tot_vd, q_vd)
        s_rest = check_step_invariants(mp_vd, ρ_w, T_w, zero(FT), q_tot_vd, q_vd)
        s_up1 = check_step_invariants(mp_vd, ρ_w, T_w, FT(1.5), q_tot_vd, q_vd)
        s_up5 = check_step_invariants(mp_vd, ρ_w, T_w, FT(6), q_tot_vd, q_vd)
        @test s_down.q_new == s_rest.q_new && s_down.rates.S_acnv_lcl_rai == s_rest.rates.S_acnv_lcl_rai
        @test s_rest.rates.S_acnv_lcl_rai < s_up1.rates.S_acnv_lcl_rai < s_up5.rates.S_acnv_lcl_rai
        @test s_rest.q_new.q_rai < s_up1.q_new.q_rai < s_up5.q_new.q_rai

        # 3. Snow autoconversion and snow vapor-exchange options
        ρ_c, T_c = FT(0.8), FT(258)
        q_clear_sno = Q(0, 0, 0, 5e-4)
        q_cloud_sno = Q(1e-4, 2e-4, 0, 5e-4)
        q_tot_sup_clr = FT(1.15) * q_sat_ice(T_c, ρ_c) + sum(q_clear_sno)
        q_tot_sup_cld = FT(1.15) * q_sat_ice(T_c, ρ_c) + sum(q_cloud_sno)
        q_tot_sub_clr = FT(0.75) * q_sat_ice(T_c, ρ_c) + sum(q_clear_sno)

        mp_sno_ss = CMP.Microphysics1MParams(FT; snow_autoconversion = CMP.WithSupersaturation())
        mp_sno_off = CMP.Microphysics1MParams(FT; snow_autoconversion = nothing)
        @test check_step_invariants(mp_sno_ss, ρ_c, T_c, zero(FT), q_tot_sup_cld, q_cloud_sno).rates.S_acnv_icl_sno > 0
        @test check_step_invariants(mp_sno_off, ρ_c, T_c, zero(FT), q_tot_sup_cld, q_cloud_sno).rates.S_acnv_icl_sno ==
              0

        mp_sub_only = CMP.Microphysics1MParams(FT; snow_deposition_sublimation = CMP.SublimationOnly())
        mp_dep_nocld =
            CMP.Microphysics1MParams(FT; snow_deposition_sublimation = CMP.DepositionWithoutCloudCondensate())
        @test check_step_invariants(
            mp_sub_only, ρ_c, T_c, zero(FT), q_tot_sup_clr, q_clear_sno,
        ).rates.S_phase_change_vap_sno == 0
        @test check_step_invariants(
            mp_sub_only, ρ_c, T_c, zero(FT), q_tot_sub_clr, q_clear_sno,
        ).rates.S_phase_change_vap_sno < 0
        @test check_step_invariants(
            mp_dep_nocld, ρ_c, T_c, zero(FT), q_tot_sup_clr, q_clear_sno,
        ).rates.S_phase_change_vap_sno > 0
        @test check_step_invariants(
            mp_dep_nocld, ρ_c, T_c, zero(FT), q_tot_sup_cld, q_cloud_sno,
        ).rates.S_phase_change_vap_sno == 0
        q_ice_sno = Q(0, 1e-4, 0, 5e-4)
        @test check_step_invariants(
            mp_dep_nocld, ρ_c, T_c, zero(FT), FT(0.75) * q_sat_ice(T_c, ρ_c) + sum(q_ice_sno), q_ice_sno,
        ).rates.S_phase_change_vap_sno < 0

        # 4. Cloud ice formation options (including TemperatureDependentIceNumber deposition gates)
        for opt_ice in (CMP.PrescribedIceNumber(), CMP.TemperatureDependent(), nothing)
            mp_ice = CMP.Microphysics1MParams(FT; cloud_ice_formation = opt_ice)
            s_ice = check_step_invariants(mp_ice, ρ_c, T_c, zero(FT), q_tot_sup_cld, q_cloud_sno)
            if isnothing(opt_ice)
                @test s_ice.rates.S_phase_change_vap_icl == 0
            else
                @test s_ice.rates.S_phase_change_vap_icl > 0
            end
        end
        mp_tdin = CMP.Microphysics1MParams(
            CP.create_toml_dict(
                FT;
                override_file = Dict(
                    "temperature_cloud_ice_deposition_max" => Dict("value" => 268.15, "type" => "float"),
                    "temperature_cloud_ice_vapor_nucleation" => Dict("value" => 248.15, "type" => "float"),
                ),
            );
            cloud_ice_formation = CMP.TemperatureDependentIceNumber(),
            cloud_liquid_freezing = nothing,
        )
        # T = 270 K > T_dep_max: deposition blocked even with liquid present
        q_ice_liq = Q(2e-4, 2e-5, 0, 0)
        @test check_step_invariants(
            mp_tdin, ρ_c, FT(270), zero(FT), FT(1.1) * q_sat_ice(FT(270), ρ_c) + sum(q_ice_liq), q_ice_liq,
        ).rates.S_phase_change_vap_icl == 0
        # T = 258 K in (T_vap_nuc, T_dep_max): blocked without liquid, active with liquid, active below T_vap_nuc
        q_ice_only = Q(0, 2e-5, 0, 0)
        @test check_step_invariants(
            mp_tdin, ρ_c, FT(258), zero(FT), FT(1.15) * q_sat_ice(FT(258), ρ_c) + sum(q_ice_only), q_ice_only,
        ).rates.S_phase_change_vap_icl == 0
        @test check_step_invariants(
            mp_tdin, ρ_c, FT(258), zero(FT), FT(1.02) * q_sat_liq(tps, FT(258), ρ_c) + sum(q_ice_liq), q_ice_liq,
        ).rates.S_phase_change_vap_icl > 0
        @test check_step_invariants(
            mp_tdin, ρ_c, FT(240), zero(FT), FT(1.15) * q_sat_ice(FT(240), ρ_c) + sum(q_ice_only), q_ice_only,
        ).rates.S_phase_change_vap_icl > 0

        # Below the homogeneous freezing temperature, no cloud liquid condenses from supersaturated air.
        @test check_step_invariants(
            mp, ρ_c, FT(228), zero(FT), FT(1.2) * q_sat_liq(tps, FT(228), ρ_c), zero(Q), zero(Q), zero(Q), FT(5),
        ).rates.S_phase_change_vap_lcl == 0

        # 5. All four vapor exchanges disabled (`!_has_vapor_exchange`): condensed water is conserved
        mp_no_vap = CMP.Microphysics1MParams(
            FT;
            cloud_liquid_formation = nothing,
            cloud_ice_formation = nothing,
            rain_condensation_evaporation = nothing,
            snow_deposition_sublimation = nothing,
        )
        @test !MS._has_vapor_exchange(mp_no_vap.processes)
        q_mix = Q(6e-4, 3e-4, 2e-4, 4e-4)
        S_mix, D_mix = Q(0, 0, 2e-6, 1e-6), Q(1e-4, 2e-4, 4e-3, 1e-3)
        s_nv = check_step_invariants(mp_no_vap, ρ_c, T_c, zero(FT), FT(2e-3) + sum(q_mix), q_mix, S_mix, D_mix, FT(120))
        @test s_nv.rates.S_phase_change_vap_lcl == 0 && s_nv.rates.S_phase_change_vap_icl == 0
        @test s_nv.rates.S_phase_change_vap_rai == 0 && s_nv.rates.S_phase_change_vap_sno == 0
        @test s_nv.limiters.α_cap == one(FT)
        @test sum(s_nv.q_new) + sum(s_nv.q_out) ≈ sum(q_mix) + sum(S_mix) * FT(120) rtol = 16 * eps(FT)

        # 6. Freezing, melting, and individual accretion options disabled
        mp_hom = CMP.Microphysics1MParams(FT; cloud_liquid_freezing = CMP.Homogeneous())
        mp_het = CMP.Microphysics1MParams(FT; cloud_liquid_freezing = CMP.Heterogeneous())
        q_frz = Q(5e-4, 0, 0, 0)
        @test check_step_invariants(
            mp_hom, ρ_c, FT(255), zero(FT), q_sat_liq(tps, FT(255), ρ_c) + sum(q_frz), q_frz,
        ).rates.S_freeze_lcl_icl == 0
        @test check_step_invariants(
            mp_hom, ρ_c, FT(225), zero(FT), q_sat_ice(FT(225), ρ_c) + sum(q_frz), q_frz,
        ).rates.S_freeze_lcl_icl > 0
        @test check_step_invariants(
            mp_het, ρ_c, FT(255), zero(FT), q_sat_liq(tps, FT(255), ρ_c) + sum(q_frz), q_frz,
        ).rates.S_freeze_lcl_icl > 0

        mp_min = CMP.Microphysics1MParams(
            FT;
            cloud_ice_melt = nothing,
            snow_melt = nothing,
            cloud_liquid_freezing = nothing,
            cloud_liquid_snow_accretion = nothing,
            cloud_ice_rain_accretion = nothing,
            cloud_ice_snow_accretion = nothing,
            rain_snow_accretion = nothing,
        )
        s_min = check_step_invariants(mp_min, FT(1.0), T_freeze + FT(3), zero(FT), FT(1e-2), q_mix)
        @test s_min.rates.S_melt_icl_lcl == 0 && s_min.rates.S_melt_sno_rai == 0 && s_min.rates.S_freeze_lcl_icl == 0
        @test s_min.rates.S_accr_lcl_sno_cold == 0 && s_min.rates.S_accr_lcl_sno_warm == 0
        @test s_min.rates.S_accr_melt_lcl_sno == 0 && s_min.rates.S_accr_icl_rai == 0
        @test s_min.rates.S_accr_melt_icl_rai == 0 && s_min.rates.S_accr_freeze_icl_rai == 0
        @test s_min.rates.S_accr_icl_sno == 0 && s_min.rates.S_accr_rai_sno_cold == 0
        @test s_min.rates.S_accr_melt_rai_sno == 0
    end

    @testset "1M collision branches, f_liq ramp, and structural M_cp == 0 ($FT)" begin
        ρ = FT(1.0)
        q_all = Q(5e-4, 3e-4, 4e-4, 6e-4)
        T_snow = mp.temperature_rain_collision_snow
        @test T_snow < T_freeze
        T_cold = T_snow - FT(5)
        T_mid = (T_snow + T_freeze) / 2
        T_warm = T_freeze + FT(4)
        (c_idx, p_idx) = MS._cloud_and_precip_indices(Q)

        function raw_terms_and_lin(T_val)
            q_tot_val = q_sat_liq(tps, T_val, ρ) + sum(q_all)
            st = MS._source_state(mp, tps, ρ, T_val, zero(FT), q_tot_val, q_all...)
            vap_rates = MS._vapor_source_terms(mp, tps, st)
            (vap, _) = MS._vapor_terms(
                mp.processes, vap_rates, MS.FixedDensityEnergy(), tps, ρ, T_val, q_tot_val, q_all, FT(10),
                st.thermo,
                q_all,
            )
            tms = MS._foldl_source_terms(merge, (;), mp, tps, st, vap)
            lin = MS.donor_linearization(tms, MS.LinearizationPools(q_all, q_all, zero(Q)), FT(10))
            return (tms, lin, q_tot_val)
        end

        (t_cold, lin_cold, q_tot_cold) = raw_terms_and_lin(T_cold)
        (t_mid, lin_mid, _) = raw_terms_and_lin(T_mid)
        (t_frz, lin_frz, _) = raw_terms_and_lin(T_freeze)
        (t_warm, lin_warm, q_tot_warm) = raw_terms_and_lin(T_warm)

        # Structural invariant required by `ExponentialPropagator`: no process transfers mass from
        # precipitation (`:q_rai`, `:q_sno`) back to cloud (`:q_lcl`, `:q_icl`), so `M_cp == 0`.
        for lin in (lin_cold, lin_mid, lin_frz, lin_warm)
            @test all(iszero, lin.M[c_idx, p_idx])
        end

        # Cold (`T <= T_snow`, `f_liq == 0`, `is_warm == false`)
        @test t_cold.S_accr_lcl_sno_cold.S > 0 && t_cold.S_accr_lcl_sno_warm.S == 0 && t_cold.S_accr_melt_lcl_sno.S == 0
        @test t_cold.S_accr_icl_rai.S > 0 && t_cold.S_accr_melt_icl_rai.S == 0
        @test t_cold.S_accr_freeze_icl_rai.S > 0 && t_cold.S_accr_rai_sno_cold.S > 0 &&
              t_cold.S_accr_melt_rai_sno.S == 0

        # Ramp midpoint (`T = (T_snow + T_freeze) / 2`, `f_liq == 1/2`): rain freezing in ice/snow collisions halves
        @test t_mid.S_accr_lcl_sno_cold.S > 0 && t_mid.S_accr_lcl_sno_warm.S == 0
        @test t_mid.S_accr_freeze_icl_rai.S ≈ t_cold.S_accr_freeze_icl_rai.S / 2 rtol = 16 * eps(FT)
        @test t_mid.S_accr_rai_sno_cold.S ≈ t_cold.S_accr_rai_sno_cold.S / 2 rtol = 16 * eps(FT)

        # At freezing (`T == T_freeze`, `f_liq == 1`, `is_warm == true`): warm branches selected, zero thermal melt
        @test t_frz.S_accr_lcl_sno_warm.S > 0 && t_frz.S_accr_lcl_sno_cold.S == 0 && t_frz.S_accr_melt_lcl_sno.S == 0
        @test t_frz.S_accr_melt_icl_rai.S > 0 && t_frz.S_accr_icl_rai.S == 0
        @test t_frz.S_accr_freeze_icl_rai.S == 0 && t_frz.S_accr_rai_sno_cold.S == 0 && t_frz.S_accr_melt_rai_sno.S == 0

        # Above freezing (`T > T_freeze`): warm branches plus thermal collision melt active
        @test t_warm.S_accr_lcl_sno_warm.S > 0 && t_warm.S_accr_lcl_sno_cold.S == 0 && t_warm.S_accr_melt_lcl_sno.S > 0
        @test t_warm.S_accr_melt_icl_rai.S > 0 && t_warm.S_accr_icl_rai.S == 0
        @test t_warm.S_accr_freeze_icl_rai.S == 0 && t_warm.S_accr_rai_sno_cold.S == 0 &&
              t_warm.S_accr_melt_rai_sno.S > 0

        # Realized `coupled_step` rates reflect the same warm vs cold branch selection
        step_cold = MS.coupled_step(
            sm, MS.FixedDensityEnergy(), mp, tps, ρ, T_cold, zero(FT), q_tot_cold, q_all, zero(Q), zero(Q), FT(10),
        )
        @test step_cold.rates.S_accr_lcl_sno_cold > 0 && step_cold.rates.S_accr_lcl_sno_warm == 0
        @test step_cold.rates.S_accr_icl_rai > 0 && step_cold.rates.S_accr_melt_icl_rai == 0
        @test step_cold.rates.S_accr_freeze_icl_rai > 0 && step_cold.rates.S_accr_rai_sno_cold > 0
        @test step_cold.rates.S_accr_melt_lcl_sno == 0 && step_cold.rates.S_accr_melt_rai_sno == 0

        step_warm = MS.coupled_step(
            sm, MS.FixedDensityEnergy(), mp, tps, ρ, T_warm, zero(FT), q_tot_warm, q_all, zero(Q), zero(Q), FT(10),
        )
        @test step_warm.rates.S_accr_lcl_sno_warm > 0 && step_warm.rates.S_accr_lcl_sno_cold == 0
        @test step_warm.rates.S_accr_melt_icl_rai > 0 && step_warm.rates.S_accr_icl_rai == 0
        @test step_warm.rates.S_accr_freeze_icl_rai == 0 && step_warm.rates.S_accr_rai_sno_cold == 0
        @test step_warm.rates.S_accr_melt_lcl_sno > 0 && step_warm.rates.S_accr_melt_rai_sno > 0
    end
end

#####
##### Accuracy against a reference of many steps
#####

# Cells of the accuracy test: nine canonical thermodynamic states with three
# settings of the sedimentation, including melting snow just above freezing
# with and without evaporation.
function accuracy_cells(FT, tps)
    Q = MS.Condensates1M{FT}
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
    Q = MS.Condensates1M{FT}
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

# Statistics of the error over the 27 cells and 3 step widths, per number of steps n = 1, 2, 4,
# measured with this file in `Float64` for the default `Microphysics1MParams` (ClimaParams 1.3.16).
# The test allows 10% above them.
# The largest errors are those of the snow that melts at 70% relative humidity 0.5 K above freezing:
# the evaporation cools the cell below freezing within a step of 60 s or 300 s,
# where the collected rain freezes, and one step holds the rates of its start.
const CELL_ERRORS = (;
    FixedDensityEnergy = (;
        median = (0.0537, 0.0181, 0.00854),
        mean = (0.101, 0.0328, 0.0144),
        max = (0.919, 0.226, 0.0897),
    ),
    FixedPressureEnthalpy = (;
        median = (0.0328, 0.0176, 0.00815),
        mean = (0.0886, 0.0290, 0.0123),
        max = (0.855, 0.171, 0.0895),
    ),
)

# The same statistics over the `CELL_SCAN_SIZE` cells of `scan_cells`,
# each with its own step width of 10 to 600 s.
# The errors above 1 are those of two kinds of cells:
# - Snow that falls into a subsaturated cell above freezing melts,
#   and its melt water does not evaporate within the step in which it forms.
# - In cold supersaturated cells with little cloud ice, the deposition of one step goes to the cloud ice,
#   most of which the reference converts to snow within the step.
const CELL_SCAN_ERRORS = (;
    FixedDensityEnergy = (;
        median = (0.0794, 0.0261, 0.0127),
        mean = (0.172, 0.0621, 0.0289),
        max = (1.69, 0.694, 0.382),
    ),
    FixedPressureEnthalpy = (;
        median = (0.0744, 0.0262, 0.0130),
        mean = (0.170, 0.0615, 0.0279),
        max = (1.69, 0.693, 0.382),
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

function test_cell_step_thin_pools(FT)
    tps = TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics1MParams(FT)
    (Q, sm, constraint) = (MS.Condensates1M{FT}, MS.Microphysics1Moment(), MS.FixedDensityEnergy())
    (ρ, Δt) = (FT(1), FT(60))
    q_sat_liq(T) = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
    q_sat_ice(T) = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
    step(k, T, q_vap, q) = MS.coupled_step(
        sm,
        constraint,
        mp,
        tps,
        ρ,
        T,
        zero(FT),
        q_vap + q,
        Base.setindex(zero(Q), q, k),
        zero(Q),
        zero(Q),
        Δt,
    )
    @testset "thin pools in dry air ($FT)" begin
        # cloud liquid and cloud ice lose the same fraction per step at any content
        for (k, T, q_sat) in ((1, FT(283), q_sat_liq), (2, FT(253), q_sat_ice))
            kept(q) = step(k, T, q_sat(T) / 2, q).q_new[k] / q
            reference = kept(FT(1e-15))
            @test reference < 1
            for q in FT.((1e-20, 1e-25, 1e-30))
                @test kept(q) ≈ reference rtol = FT === Float64 ? 1e-9 : 1e-4
            end
        end
        # rain, snow and melting snow lose mass in dry air, at every content where their rates act
        # (in Float32, the rates of rain and snow are zero below cbrt(floatmin))
        for (k, T, q_sat) in ((3, FT(283), q_sat_liq), (4, FT(253), q_sat_ice), (4, FT(276), q_sat_liq))
            for q in FT.((1e-6, 1e-12, 1e-20, 1e-30))
                r = step(k, T, q_sat(T) / 2, q)
                @test all(isfinite, r.q_new) && isfinite(r.ΔT) && all(>=(0), r.q_new)
                @test sum(r.q_new) <= q
                (FT === Float64 || q > cbrt(floatmin(FT))) && @test r.q_new[k] < q
            end
        end
        # the Jacobian of a cell with an empty or a subnormal cloud in dry air is finite
        for q in (zero(FT), floatmin(FT) / 2^20, floatmin(FT))
            cell(y) = (
                r = MS.coupled_step(sm, constraint, mp, tps, ρ, FT(283), zero(FT), q_sat_liq(FT(283)) / 2 + q,
                    MS.Condensates1M(y[1], y[2], y[3], y[4]), zero(Q), zero(Q), Δt); vcat(r.q_new, SA.SVector(r.ΔT)))
            @test all(isfinite, FD.jacobian(cell, SA.SVector(q, zero(FT), zero(FT), zero(FT))))
        end
    end
end

# A cloud in subsaturated air evaporates or sublimates in one long step as in many short ones:
# alone, beside precipitation, where it enters the cell, and where liquid and ice evaporate together.
function test_cell_step_subsaturated_cloud(FT)
    tps = TD.Parameters.ThermodynamicsParameters(FT)
    Q = MS.Condensates1M{FT}
    # One step holds the rate of the snow autoconversion, which these cells leave out.
    mp = params_1m_cell(FT; snow_autoconversion = nothing)
    q_sat_ice(tps, T, ρ) = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
    warm = (; ρ = FT(1.04), T = FT(285), q_sat = q_sat_liq)
    cold = (; ρ = FT(0.7), T = FT(253), q_sat = q_sat_ice)
    cells = (
        # state, species and inflow
        (warm, Q(1e-4, 0, 0, 0), zero(Q)),
        (warm, Q(3e-4, 0, 0, 0), zero(Q)),
        (warm, Q(1e-3, 0, 0, 0), zero(Q)),
        (warm, Q(3e-4, 0, 2e-4, 0), zero(Q)),
        (warm, Q(0, 0, 2e-4, 0), Q(1e-6, 0, 0, 0)),
        (cold, Q(0, 3e-4, 0, 0), zero(Q)),
        (cold, Q(0, 1e-4, 0, 2e-4), zero(Q)),
    )
    @testset "cloud evaporation in subsaturated air ($FT)" begin
        for constraint in CELL_CONSTRAINTS
            for ((; ρ, T, q_sat), q, S_in) in cells, RH in FT[0.5, 0.8, 0.9, 0.95], Δt in FT[30, 120]
                cell = (; ρ, T, q_tot = RH * q_sat(tps, T, ρ) + sum(q), q, S_in, D_sed = zero(Q))
                (one, many) = map(n -> cell_steps(constraint, mp, tps, cell, Δt, n).q, (1, 300))
                # measured: at most 0.067 of the mass for 30 s, and 0.050 for 120 s
                @test maximum(abs, one - many) < FT(Δt == 30 ? 0.08 : 0.06) * sum(q + S_in * Δt)
            end
            # Only the second check, with the vapor from the cloud ice, finds that the cloud liquid decays.
            (ρ, T, q) = (FT(0.914), FT(294), Q(1.3e-4, 2e-5, 7e-4, 0))
            cell = (; ρ, T, q_tot = FT(0.877) * q_sat_liq(tps, T, ρ) + sum(q), q, S_in = zero(Q), D_sed = zero(Q))
            (one, many) = map(n -> cell_steps(constraint, mp, tps, cell, FT(620), n), (1, 1000))
            @test one.T ≈ many.T atol = 0.05  # measured: 0.015 K, of a cooling of 1.1 to 1.3 K
        end
    end
end

# Derivatives through the branches of a cloud whose content limits its loss, and of cloud ice that forms from zero content
function test_cell_step_cloud_derivatives()
    tps = TD.Parameters.ThermodynamicsParameters(Float64)
    mp = params_1m_cell(Float64)
    Q = MS.Condensates1M{Float64}
    (sm, constraint, ρ, Δt) = (MS.Microphysics1Moment(), MS.FixedDensityEnergy(), 1.0, 120.0)
    cells = (
        # temperature, relative humidity over liquid, species
        (285.0, 0.8, Q(1e-4, 0, 2e-4, 0)),     # cloud liquid beside rain
        (253.0, 0.5, Q(5e-5, 1e-4, 0, 2e-4)),  # cloud liquid and cloud ice beside snow
        (248.0, 0.75, Q(3e-4, 0, 0, 0)),       # cloud ice that forms
    )
    @testset "derivatives of evaporating clouds against central differences" begin
        for (T, RH, q) in cells
            function f(x)
                q_x = MS.Condensates1M(x[2], x[3], x[4], x[5])
                step = MS.coupled_step(sm, constraint, mp, tps, ρ, x[1], 0.0, x[6], q_x, zero(Q), zero(Q), Δt)
                return vcat(step.q_new, SA.SVector(step.ΔT))
            end
            x₀ = SA.SVector(T, q..., RH * q_sat_liq(tps, T, ρ) + sum(q))
            jacobian = FD.jacobian(f, x₀)
            @test all(isfinite, jacobian)
            for k in findall(>(0), x₀)
                h = 1e-6 * x₀[k]
                difference = (f(Base.setindex(x₀, x₀[k] + h, k)) - f(Base.setindex(x₀, x₀[k] - h, k))) / 2h
                @test jacobian[:, k] ≈ difference rtol = 1e-5
            end
        end
    end
end

# A cloud that decays at 1/τ over many τ leaves less than a rounding unit of its content.
# Melting competes with this decay, so the step depends on the number type if rounding limits the decay.
function test_cell_step_number_types()
    @testset "one long step in Float32 and in Float64" begin
        for constraint in CELL_CONSTRAINTS, Δt in (120, 300, 600)
            (single, double) = map((Float32, Float64)) do FT
                tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
                ρ, T = FT(1), FT(285)
                q = MS.Condensates1M{FT}(0, 5e-4, 0, 0)
                cell =
                    (; ρ, T, q_tot = FT(0.7) * q_sat_liq(tps, T, ρ) + q.q_icl, q, S_in = zero(q), D_sed = zero(q))
                cell_steps(constraint, params_1m_cell(FT), tps, cell, FT(Δt), 1).q
            end
            @test all(abs.(single .- double) .< 1e-9)  # measured: at most 3.2e-11
        end
    end
end

@testset "1M cell step" begin
    for FT in (Float64, Float32)
        test_cell_step(FT)
        test_cell_step_thin_pools(FT)
        test_cell_step_subsaturated_cloud(FT)
    end
    test_cell_step_cloud_derivatives()
    test_cell_step_number_types()
    test_cell_step_accuracy()
end
nothing
