using Test

import ForwardDiff as FD
import Random
import StaticArrays as SA

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.MicrophysicsNonEq as CMNonEq
import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.ThermodynamicsInterface as TDI

# Tests of the 2-moment warm rain cell step `coupled_step(::Microphysics2Moment, ...)`:
# cloud liquid and rain of one cell with sedimentation as an inflow rate and a
# decay rate per mass and number, under a thermodynamic constraint. The step is
# checked without sedimentation, against the time integration of the continuous
# 2-moment warm-rain rates with one pass and with two, and for budgets and
# bounds over random cells.

const CELL_2M_CONSTRAINTS = (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy())

"Saturation specific content over liquid at the temperature `T` and the density `ρ`"
q_sat_liq_2m(tps, T, ρ) = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

"Instantaneous 2-moment warm-rain tendencies `(; dq_lcl_dt, dn_lcl_dt, dq_rai_dt, dn_rai_dt)` for ODE reference integration"
function warm_rain_ode_tendencies_2m(mp, tps, ρ, T, q_tot, x::MS.WarmRain2M)
    r = MS._warm_rain_rates_2m(mp.warm_rain, tps, T, q_tot, x.q_lcl, x.q_rai, ρ, x.n_lcl, x.n_rai)
    micro = (; q_tot, x.q_lcl, q_icl = zero(T), x.q_rai, q_sno = zero(T))
    dq_cond_dt = CMNonEq.conv_q_vap_to_q_lcl(mp.warm_rain.condevap, tps, micro, (; ρ, T))
    dq_lcl_dt = dq_cond_dt + r.acnv.dq_lcl_dt + r.accr.dq_lcl_dt
    dq_rai_dt = r.evap.∂ₜq_rai + r.acnv.dq_rai_dt + r.accr.dq_rai_dt
    # cloud evaporation removes droplets at the mean mass of the state
    dn_cond_dt = ifelse((dq_cond_dt < 0) & (x.q_lcl > 0), x.n_lcl / x.q_lcl * dq_cond_dt, zero(T))
    dn_lcl_dt = r.acnv.dN_lcl_dt / ρ + r.∂ₜN_lcl_sc / ρ + r.accr.dN_lcl_dt / ρ + dn_cond_dt
    dn_rai_dt =
        r.evap.∂ₜρn_rai / ρ + r.acnv.dN_rai_dt / ρ + r.∂ₜN_rai_sc / ρ + r.∂ₜN_rai_br / ρ
    return (; dq_lcl_dt, dn_lcl_dt, dq_rai_dt, dn_rai_dt)
end

"""
    cell_steps_2m(constraint, mp, tps, cell, Δt, n, passes = 1)

Take `n` steps of `coupled_step` of width `Δt / n` with `passes` passes each from `cell =
(; ρ, T, q_tot, x, S_in, D_sed)`: the temperature changes by `ΔT`, and the total water by the
inflow minus the outflow of the masses of each step. Returns `(; x, x_out, T, q_tot)` with the
outflow summed over the steps.
"""
function cell_steps_2m(constraint, mp, tps, (; ρ, T, q_tot, x, S_in, D_sed), Δt, n, passes = 1)
    sm = MS.Microphysics2Moment()
    Δt_sub = oftype(T, Δt) / n
    x_out = zero(x)
    for _ in 1:n
        step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt_sub, passes)
        q_tot += (S_in.q_lcl + S_in.q_rai) * Δt_sub - step.x_out.q_lcl - step.x_out.q_rai
        x = step.x_new
        x_out += step.x_out
        T += step.ΔT
    end
    return (; x, x_out, T, q_tot)
end

"Mass that the microphysics of `step` from `x` with the inflow `S_in` moves to the vapor over `Δt` [kg/kg]"
function evaporated_2m(step, x, S_in, Δt)
    change = step.x_new - x - S_in * Δt + step.x_out
    return -(change.q_lcl + change.q_rai)
end

@noinline cell_2m_splat_call(f::F, args::T) where {F, T <: Tuple} = f(args...)
function cell_2m_allocated_after_warmup(f::F, args::T) where {F, T <: Tuple}
    cell_2m_splat_call(f, args)
    return @allocated cell_2m_splat_call(f, args)
end

# Physically consistent random 2M warm-rain cell: number is zero whenever mass is zero and
# pairs with a valid mean particle mass within `[x_min, x_max]` when mass is positive; rain
# inflow pairs mass and number consistently (while cloud number inflow also allows zero-mass
# CCN activation); and sedimentation decays come from the 2-moment number and mass terminal
# velocities over a grid depth `Δz` (`0 <= D_n <= D_q`, with cloud falling slower than rain).
function random_cell_2m(
    rng, ::Type{FT}, tps, sb, stokes_vel, sb_vel;
    q_lcl_hi = 1e-3, q_rai_hi = 1e-3, S_rai_hi = 1e-5, Δz_lo = 30.0, Δz_hi = 1000.0, p_absent = 0.3,
) where {FT}
    X = MS.WarmRain2M{FT}
    log_u(lo, hi) = FT(lo * (hi / lo)^rand(rng))
    function draw_qn(p_zero, q_lo, q_hi, x_min, x_max; n_lo = zero(FT), n_hi = FT(Inf))
        rand(rng) < p_zero && return (zero(FT), zero(FT))
        q = log_u(q_lo, q_hi)
        x_lo = max(x_min, q / n_hi)
        x_hi = max(x_lo, min(x_max, q / max(n_lo, floatmin(FT))))
        return (q, q / log_u(x_lo, x_hi))
    end

    ρ = FT(0.6 + 0.6 * rand(rng))
    T = FT(273 + 27 * rand(rng))
    (; xc_min, xc_max) = sb.pdf_c
    (; xr_min, xr_max) = sb.pdf_r
    (q_lcl, n_lcl) = draw_qn(p_absent, 1e-6, q_lcl_hi, xc_min, xc_max; n_lo = FT(5e6), n_hi = FT(1e9))
    (q_rai, n_rai) = draw_qn(p_absent, 1e-7, q_rai_hi, xr_min, xr_max; n_lo = FT(1e1), n_hi = FT(5e5))
    x = X(q_lcl, n_lcl, q_rai, n_rai)
    Δt = FT(10.0^(3 * rand(rng)))

    # Cloud inflow: 50% none, 25% CCN activation (number source only), 25% cloud sedimentation inflow
    u_c = rand(rng)
    (S_q_lcl, S_n_lcl) = if u_c < 0.5
        (zero(FT), zero(FT))
    elseif u_c < 0.75
        (zero(FT), log_u(1e2, 1e5))
    else
        draw_qn(0.0, 1e-11, 1e-8, xc_min, xc_max)
    end
    (S_q_rai, S_n_rai) = draw_qn(0.5, 1e-9, S_rai_hi, xr_min, xr_max)
    S_in = X(S_q_lcl, S_n_lcl, S_q_rai, S_n_rai)

    D_sed = if rand(rng) < 0.25
        zero(X)
    else
        Δz = log_u(Δz_lo, Δz_hi)
        x_eff = max.(x, S_in * Δt)
        q_c = x_eff.q_lcl > 0 ? x_eff.q_lcl : FT(1e-4)
        n_c = x_eff.q_lcl > 0 && x_eff.n_lcl > 0 ? x_eff.n_lcl : FT(1e8)
        q_r = x_eff.q_rai > 0 ? x_eff.q_rai : FT(1e-4)
        n_r = x_eff.q_rai > 0 && x_eff.n_rai > 0 ? x_eff.n_rai : FT(2e3)
        (v_nc, v_qc) = CM2.cloud_terminal_velocity(sb.pdf_c, stokes_vel, q_c, ρ, ρ * n_c)
        (v_nr, v_qr) = CM2.rain_terminal_velocity(sb, sb_vel, q_r, ρ, ρ * n_r)
        X(v_qc, v_nc, v_qr, v_nr) / Δz
    end
    q_vap = FT(0.6 + 0.5 * rand(rng)) * q_sat_liq_2m(tps, T, ρ)
    return (; ρ, T, q_vap, q_tot = q_vap + x.q_lcl + x.q_rai, x, S_in, D_sed, Δt)
end

@noinline function test_2m_random_budgets(::Type{FT}, tps, mp) where {FT}
    sb = mp.warm_rain.seifert_beheng
    stokes_vel = CMP.StokesRegimeVelType(FT)
    sb_vel = CMP.SB2006VelType(FT)
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    @testset "budgets and bounds over random cells ($FT)" begin
        rng = Random.MersenneTwister(22)
        n_evaporating, n_condensing = 0, 0
        overshoot = Float64[]
        for constraint in CELL_2M_CONSTRAINTS, passes in (1, 2), _ in 1:1500
            (; ρ, T, q_vap, q_tot, x, S_in, D_sed, Δt) = random_cell_2m(rng, FT, tps, sb, stokes_vel, sb_vel)
            step = @inferred MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt, passes)
            (; x_new, x_out, ΔT, rates, limiters, x_bound) = step
            (; f_lim) = limiters
            supply = x + S_in * Δt
            scale = max(supply.q_lcl, supply.q_rai) + q_vap
            @test all(isfinite, x_new) && all(isfinite, x_out)
            @test isfinite(ΔT) && all(isfinite, values(rates))
            @test 0 <= f_lim <= 1
            # non-negative masses, numbers and outflows
            @test all(>=(0), x_new) && all(>=(0), x_out)
            # mass budget: the masses change by the inflow, the outflow and the rates of the processes
            Δx_mp = x_new - x - S_in * Δt + x_out
            atol = 64 * eps(FT) * scale
            @test isapprox(Δx_mp.q_lcl, (rates.cond - rates.acnv - rates.accr) * Δt; atol)
            @test isapprox(Δx_mp.q_rai, (rates.acnv + rates.accr + rates.evap) * Δt; atol)
            @test rates.acnv >= 0 && rates.accr >= 0 && rates.evap <= 0
            # each sink is bounded by its pool, and the condensate gains at most the vapor
            @test -rates.cond * Δt <= supply.q_lcl * (1 + 16 * eps(FT))
            @test -rates.evap * Δt <= (supply.q_rai + (rates.acnv + rates.accr) * Δt) * (1 + 16 * eps(FT)) + atol
            Δq_cond = Δx_mp.q_lcl + Δx_mp.q_rai
            @test Δq_cond <= q_vap * (1 + 16 * eps(FT)) + atol
            # the temperature change is that of the change of the liquid under the constraint
            heating = MS.PhaseChangeHeating(constraint, tps, T, q_tot, x.q_lcl + x.q_rai, zero(FT))
            @test isapprox(ΔT, MS.phase_change_ΔT(heating, Δq_cond, zero(FT)); atol = 64 * eps(FT) * T)
            # numbers: the sinks are decays; these cells are within the bounds
            @test x_bound == zero(X)
            @test x_new.n_lcl + x_out.n_lcl <= supply.n_lcl * (1 + 16 * eps(FT))
            # At fixed density, evaporation does not take a subsaturated cell past saturation beyond the
            # linearization of the saturation in the temperature change of the step.
            n_evaporating += rates.evap < 0
            n_condensing += rates.cond > 0
            if constraint isa MS.FixedDensityEnergy && (rates.evap < 0 || rates.cond < 0)
                deficit = q_sat_liq_2m(tps, T, ρ) - q_vap
                excess = q_vap - Δq_cond - q_sat_liq_2m(tps, T + ΔT, ρ)
                deficit > 0 && push!(overshoot, excess / deficit)
            end
        end
        @test n_evaporating > 600 && n_condensing > 600
        # measured: at most 0.15% of the deficit at the start of the step (Float32; none in Float64)
        @test maximum(overshoot) < 0.02
    end
end

@noinline function test_2m_start_bounds(::Type{FT}, tps, mp) where {FT}
    (; pdf_c, pdf_r) = mp.warm_rain.seifert_beheng
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    step(constraint, x, RH, Δt; S_in = zero(X), passes = 1) =
        MS.coupled_step(sm, constraint, mp, tps, ρ, T, RH * q_sat + x.q_lcl + x.q_rai, x, S_in, zero(X), Δt, passes)
    ρ, T = FT(1), FT(283)
    q_sat = q_sat_liq_2m(tps, T, ρ)
    @testset "numbers at the start of the step ($FT)" for constraint in CELL_2M_CONSTRAINTS
        # Rain mass without number takes the number of the largest mean drop mass and evaporates in dry air.
        rain = step(constraint, X(0, 0, 1e-4, 0), FT(0.7), FT(60))
        @test rain.x_bound.n_rai ≈ FT(1e-4) / pdf_r.xr_max rtol = 8 * eps(FT)
        @test rain.rates.evap < 0 && rain.x_new.n_rai > 0
        bounds_r = (; x_min = pdf_r.xr_min, x_max = pdf_r.xr_max)
        rain_bounded = X(0, 0, 1e-4, CM2.number_bounded_by_mass_limits(bounds_r, FT(1e-4), FT(0)))
        @test rain.x_new == step(constraint, rain_bounded, FT(0.7), FT(60)).x_new
        # rain with a mean drop mass above and below its bounds
        for (x, n̄) in ((X(0, 0, 1e-3, 10), 1e-3 / pdf_r.xr_max), (X(0, 0, 1e-6, 1e6), 1e-6 / pdf_r.xr_min))
            bounded = step(constraint, x, FT(1), FT(60))
            @test isapprox(bounded.x_bound.n_rai, n̄ - x.n_rai; atol = 16 * eps(FT) * max(n̄, x.n_rai))
            x̄ = X(x.q_lcl, x.n_lcl, x.q_rai, CM2.number_bounded_by_mass_limits(bounds_r, x.q_rai, x.n_rai))
            @test bounded.x_new == step(constraint, x̄, FT(1), FT(60)).x_new
        end
        # Cloud mass without number takes the number of the largest mean droplet mass and forms rain.
        cloud = step(constraint, X(1e-3, 0, 0, 0), FT(1), FT(60))
        @test cloud.x_bound.n_lcl ≈ FT(1e-3) / pdf_c.xc_max rtol = 8 * eps(FT)
        @test cloud.rates.acnv > 0 && cloud.x_new.n_lcl > 0
        bounds_c = (; x_min = zero(pdf_c.xc_max), x_max = pdf_c.xc_max)
        cloud_bounded = X(1e-3, CM2.number_bounded_by_mass_limits(bounds_c, FT(1e-3), FT(0)), 0, 0)
        @test cloud.x_new == step(constraint, cloud_bounded, FT(1), FT(60)).x_new
        # Cloud droplets without mass are removed in dry air and kept in supersaturated air, where they condense.
        droplets = X(0, 1e8, 0, 0)
        @test step(constraint, droplets, FT(0.7), FT(10)).x_bound.n_lcl == -FT(1e8)
        @test step(constraint, droplets, FT(0.7), FT(10)).x_new.n_lcl == 0
        growing = step(constraint, droplets, FT(1.02), FT(10))
        @test growing.x_bound == zero(X)
        @test growing.rates.cond > 0
        @test growing.x_new.n_lcl ≈ FT(1e8) rtol = 1e-6
        # Activated droplets keep their number in the next step, in which they still have little mass.
        Δt = FT(1)
        activated = step(constraint, zero(X), FT(1.0001), Δt; S_in = X(0, 1e8 / Δt, 0, 0)).x_new
        @test activated.q_lcl / activated.n_lcl < pdf_c.xc_min
        next = step(constraint, activated, FT(1.0001), Δt)
        @test next.x_bound == zero(X)
        @test next.x_new.n_lcl ≈ activated.n_lcl rtol = 1e-6
        # Below saturation, they keep their number at the start of the step,
        # and evaporation removes them with their mass. See #880.
        for RH in (FT(0.9999), FT(0.9))
            drying = step(constraint, activated, RH, Δt)
            @test drying.x_bound == zero(X)
            # The content limits the evaporation at both humidities, so the cloud decays at the rate 1/τ.
            @test drying.rates.cond < 0
            @test drying.x_new.n_lcl ≈ activated.n_lcl * exp(-Δt / mp.warm_rain.condevap.τ_relax)
            @test drying.x_new.q_lcl / drying.x_new.n_lcl ≈ activated.q_lcl / activated.n_lcl rtol = 1e-3
        end
        # Too many raindrops are bounded also in supersaturated air.
        drops = X(0, 0, 1e-6, 1e6)
        moist_rain = step(constraint, drops, FT(1.02), FT(10))
        @test isapprox(moist_rain.x_bound.n_rai, FT(1e-6) / pdf_r.xr_min - drops.n_rai; rtol = 16 * eps(FT))
        # With two passes, the rain that evaporates in dry air, without and with the inflow and fall-out of a deep cell,
        # has the mass and the number of many small steps within a factor of 2.
        rain_cells = ((zero(X), zero(X)), (X(0, 0, 1e-6, 15), X(0, 0, 4e-3, 3e-3)))
        for (S_in, D_sed) in rain_cells, RH in (FT(0.5), FT(0.9)), Δt in (FT(60), FT(300))
            cell = (; ρ, T, q_tot = RH * q_sat + FT(1e-4), x = X(0, 0, 1e-4, 1e4), S_in, D_sed)
            one = cell_steps_2m(constraint, mp, tps, cell, Δt, 1, 2)
            many = cell_steps_2m(constraint, mp, tps, cell, Δt, 1000)
            @test 1 / 2 < one.x.q_rai / many.x.q_rai < 2
            @test 1 / 2 < one.x.n_rai / many.x.n_rai < 2
        end
        # Evaporation keeps the mean mass of a cloud, with rain that collects the cloud,
        # with an inflow of cloud at the same mean mass, and with sedimentation of the number at the rate of the mass.
        # A cloud that evaporates within the step to a residue of a few rounding units keeps at most such a residue
        # of its number.
        evaporating = (
            (X(1e-5, 1e8, 0, 0), zero(X), zero(X)),
            (X(2e-5, 2e8, 1e-3, 1e4), zero(X), zero(X)),
            (X(1e-6, 1e7, 0, 0), X(1e-9, 1e4, 0, 0), zero(X)),
            (X(1e-6, 1e7, 0, 0), X(1e-9, 1e4, 0, 0), X(1e-3, 1e-3, 0, 0)),
        )
        for (cloud, S_in, D_sed) in evaporating, RH in (FT(0.8), FT(0.999)), Δt in (FT(10), FT(300)), passes in (1, 2)
            q_tot = RH * q_sat + cloud.q_lcl + cloud.q_rai
            (; x_new) = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, cloud, S_in, D_sed, Δt, passes)
            q_pool = cloud.q_lcl + S_in.q_lcl * Δt
            n_pool = cloud.n_lcl + S_in.n_lcl * Δt
            @test x_new.q_lcl < q_pool
            if x_new.q_lcl > 8 * eps(FT) * q_pool
                @test x_new.q_lcl / x_new.n_lcl ≈ cloud.q_lcl / cloud.n_lcl rtol = 0.02
            else
                @test x_new.n_lcl <= 8 * eps(FT) * n_pool
            end
        end
    end
    # random cells with numbers outside the bounds: too small or too large by up to 10³, zero, or without mass
    bounds_c = (; x_min = zero(pdf_c.xc_max), x_max = pdf_c.xc_max)
    bounds_r = (; x_min = pdf_r.xr_min, x_max = pdf_r.xr_max)
    @testset "random cells outside the bounds ($FT)" begin
        rng = Random.MersenneTwister(23)
        perturb(q, n, mode) = (
            ifelse(mode == 4, zero(q), q),
            mode == 2 ? n * FT(10)^(6 * rand(rng) - 3) : ifelse(mode == 3, zero(n), n),
        )
        n_bounded = 0
        for constraint in CELL_2M_CONSTRAINTS, passes in (1, 2), _ in 1:500
            (; ρ, T, q_vap, x, S_in, D_sed, Δt) =
                random_cell_2m(
                    rng,
                    FT,
                    tps,
                    mp.warm_rain.seifert_beheng,
                    CMP.StokesRegimeVelType(FT),
                    CMP.SB2006VelType(FT),
                )
            (q_lcl, n_lcl) = perturb(x.q_lcl, x.n_lcl, rand(rng, 1:4))
            (q_rai, n_rai) = perturb(x.q_rai, x.n_rai, rand(rng, 1:4))
            x = X(q_lcl, n_lcl, q_rai, n_rai)
            q_tot = q_vap + x.q_lcl + x.q_rai
            (; x_new, x_out, rates, x_bound) =
                MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt, passes)
            @test all(isfinite, x_new) && all(>=(0), x_new) && all(>=(0), x_out)
            sat_excess = q_vap - q_sat_liq_2m(tps, T, ρ)
            n̄_lcl = CM2.number_bounded_by_mass_limits(bounds_c, x.q_lcl, x.n_lcl, sat_excess)
            n̄_rai = CM2.number_bounded_by_mass_limits(bounds_r, x.q_rai, x.n_rai)
            @test isapprox(x_bound.n_lcl, n̄_lcl - x.n_lcl; atol = 16 * eps(FT) * max(n̄_lcl, x.n_lcl))
            @test isapprox(x_bound.n_rai, n̄_rai - x.n_rai; atol = 16 * eps(FT) * max(n̄_rai, x.n_rai))
            n_bounded += (x_bound.n_lcl != 0) | (x_bound.n_rai != 0)
            # the masses change by the inflow, the outflow and the rates of the processes,
            # and the cloud droplets of the bounded state and of the inflow only decay
            Δx_mp = x_new - x - S_in * Δt + x_out
            atol = 64 * eps(FT) * (q_tot + x.q_lcl + x.q_rai + (S_in.q_lcl + S_in.q_rai) * Δt)
            @test isapprox(Δx_mp.q_lcl, (rates.cond - rates.acnv - rates.accr) * Δt; atol)
            @test isapprox(Δx_mp.q_rai, (rates.acnv + rates.accr + rates.evap) * Δt; atol)
            @test x_new.n_lcl + x_out.n_lcl <= (x.n_lcl + x_bound.n_lcl + S_in.n_lcl * Δt) * (1 + 16 * eps(FT))
        end
        @test n_bounded > 1000
    end

end

@noinline function test_2m_dry_heavy_stress(::Type{FT}, tps, mp) where {FT}
    sb = mp.warm_rain.seifert_beheng
    stokes_vel = CMP.StokesRegimeVelType(FT)
    sb_vel = CMP.SB2006VelType(FT)
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    @testset "positivity and water conservation under dry/heavy-shaft stress ($FT)" begin
        rng = Random.MersenneTwister(29)
        for constraint in CELL_2M_CONSTRAINTS, passes in (1, 2), i in 1:400
            (; ρ, T, x, S_in, D_sed, Δt) = random_cell_2m(
                rng, FT, tps, sb, stokes_vel, sb_vel;
                q_lcl_hi = 5e-3, q_rai_hi = 1e-2, S_rai_hi = 1e-3,
                Δz_lo = 15.0, Δz_hi = 500.0, p_absent = 0.25,
            )
            q_sat = q_sat_liq_2m(tps, T, ρ)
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
            q_tot_in = q_vap + x.q_lcl + x.q_rai
            step = @inferred MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot_in, x, S_in, D_sed, Δt, passes)
            (; x_new, x_out) = step
            @test all(isfinite, x_new) && all(isfinite, x_out)
            @test all(>=(zero(FT)), x_new) && all(>=(zero(FT)), x_out)
            q_vap_start = max(q_tot_in - (x.q_lcl + x.q_rai), zero(FT))
            q_in = (S_in.q_lcl + S_in.q_rai) * Δt
            q_start = x.q_lcl + x.q_rai
            q_end = x_new.q_lcl + x_new.q_rai
            q_out_sum = x_out.q_lcl + x_out.q_rai
            scale = max(q_start + q_in + q_vap_start, floatmin(FT))
            tol = 16 * eps(FT) * scale
            q_vap_new = q_vap_start - (q_end - q_start - q_in + q_out_sum)
            @test q_vap_new >= -tol
            @test isapprox(
                q_vap_new + q_end + q_out_sum,
                q_vap_start + q_start + q_in;
                atol = tol,
            )
        end
    end
    @testset "corrupted / mismatched transport inputs guard ($FT)" begin
        # Transport noise in a host model can decouple mass and number (`q == 0` with `n > 0`
        # or `q > 0` with `n == 0`), produce `q_tot < q_lcl + q_rai`, or pass negative tracers.
        bad_cases = (
            (FT(1e-3), X(0, 1e8, 0, 1e4), X(0, 0, 0, 1e2), X(1e-3, 1e-3, 1e-2, 1e-2)),
            (FT(1e-2), X(1e-3, 0, 1e-3, 0), X(1e-5, 0, 1e-4, 0), X(1e-4, 1e-2, 1e-3, 5e-2)),
            (FT(-1e-4), X(-1e-4, -1e6, 5e-4, 1e3), X(-1e-6, -10, -1e-6, -1), X(-1e-4, 0, 5e-3, 4e-3)),
        )
        for constraint in CELL_2M_CONSTRAINTS, passes in (1, 2), (q_tot_b, x_b, S_b, D_b) in bad_cases
            step = @inferred MS.coupled_step(
                sm,
                constraint,
                mp,
                tps,
                FT(1.0),
                FT(288),
                q_tot_b,
                x_b,
                S_b,
                D_b,
                FT(60),
                passes,
            )
            @test all(isfinite, step.x_new) && all(>=(zero(FT)), step.x_new)
            @test all(isfinite, step.x_out) && all(>=(zero(FT)), step.x_out)
            @test isfinite(step.ΔT) && all(isfinite, values(step.rates))
        end
    end
end

@noinline function test_2m_entering_rain(::Type{FT}, tps, mp) where {FT}
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    @testset "rain that enters a cell ($FT)" begin
        ρ, T, Δt = FT(1), FT(288), FT(120)
        q_sat = q_sat_liq_2m(tps, T, ρ)
        # drops of 6.5e-8 kg (0.5 mm in diameter) enter; the number falls more slowly than the mass
        S_in, D_sed = X(0, 0, 1e-6, 15), X(1e-5, 1e-5, 4e-3, 3e-3)
        analytic(S, D) = (S * Δt * MS.EI.phi1_neg(D * Δt), D * Δt * S * Δt * MS.EI.phi2_neg(D * Δt))
        for constraint in CELL_2M_CONSTRAINTS
            # into a cloud: the rain collects cloud liquid in the step in which it arrives
            cloud = X(1e-3, 1e8, 0, 0)
            step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_sat + cloud.q_lcl, cloud, S_in, D_sed, Δt)
            without = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_sat + cloud.q_lcl, cloud, zero(X), D_sed, Δt)
            @test without.rates.accr == 0
            @test step.rates.accr > 10 * step.rates.acnv > 0
            @test step.x_new.n_lcl < without.x_new.n_lcl
            # into subsaturated clear air: it evaporates in the step in which it arrives, and cools the cell
            dry = MS.coupled_step(sm, constraint, mp, tps, ρ, T, FT(0.7) * q_sat, zero(X), S_in, D_sed, Δt)
            (q_new, q_out) = analytic(S_in.q_rai, D_sed.q_rai)
            @test dry.rates.evap < 0 && dry.ΔT < 0
            @test dry.x_new.q_rai < q_new && dry.x_out.q_rai < q_out
            @test -dry.rates.evap * Δt <= S_in.q_rai * Δt
            # into saturated clear air: the masses are those of the sedimentation alone, and
            # self-collection lowers the number
            saturated = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_sat, zero(X), S_in, D_sed, Δt)
            @test saturated.x_new.q_rai ≈ q_new && saturated.x_out.q_rai ≈ q_out
            (n_new, n_out) = analytic(S_in.n_rai, D_sed.n_rai)
            @test FT(0.9) * n_new < saturated.x_new.n_rai <= n_new
            @test FT(0.9) * n_out < saturated.x_out.n_rai <= n_out
            @test abs(saturated.ΔT) <= 64 * eps(FT) * T && saturated.rates.evap == 0 && saturated.rates.accr == 0
        end
    end
end

@noinline function test_2m_steady_rain_shaft(::Type{FT}, tps, mp) where {FT}
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    @testset "steady rain shaft ($FT)" begin
        # A cell of a steady rain shaft in air at 50% relative humidity: rain falls through the
        # cell at the rate `D` (10 m/s through 150 m; the numbers at 3/4 of it), and its mass and
        # number are steady under the fall-out, the evaporation at the rates of the scheme, and
        # the inflow that balances them. Over a step, the cell evaporates `rate Δt φ₁(-x)`: the
        # joint relaxation evaporates the rain at its rate per unit of the vapor deficit, and the
        # evaporation fills the deficit, of which `x` is the part that `rate Δt` fills with the
        # latent cooling `Γ`.
        ρ, T, D = FT(1), FT(283), FT(10) / FT(150)
        q_sat = q_sat_liq_2m(tps, T, ρ)
        q_vap = q_sat / 2
        for constraint in CELL_2M_CONSTRAINTS, q_ss in FT[3e-5, 1e-3]
            n_ss = q_ss / FT(6.5e-8)
            x_ss = X(0, 0, q_ss, n_ss)
            tendencies = warm_rain_ode_tendencies_2m(mp, tps, ρ, T, q_vap + q_ss, x_ss)
            rate = -tendencies.dq_rai_dt
            D_sed = X(0, 0, D, 3 * D / 4)
            S_in = X(0, 0, q_ss * D + rate, n_ss * 3 * D / 4 - tendencies.dn_rai_dt)
            Γ =
                MS._saturation_state(constraint, tps, ρ, T, q_vap + q_ss, zero(FT), zero(FT), q_ss, zero(FT), (; ρ, T)).Γₗ
            for Δt in FT[1, 10, 60, 300, 600]
                x = Γ * rate * Δt / (q_sat - q_vap)
                relaxed = rate * Δt * -expm1(-x) / x
                step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_vap + q_ss, x_ss, S_in, D_sed, Δt)
                evaporated = evaporated_2m(step, x_ss, S_in, Δt)
                # The cell evaporates up to 1.2% more (measured), because the rates are evaluated at
                # the means of the masses and numbers under sedimentation alone,
                # which exceed the steady masses and numbers.
                @test FT(0.99) < evaporated / relaxed < FT(1.02)
                x < FT(0.1) && @test FT(0.98) < evaporated / (rate * Δt) < FT(1.01)
                # The second pass evaluates the rates at the means of the first pass, which include
                # the evaporation (measured: within 0.1% of `relaxed` for the light shaft and
                # up to 1.3% more for the heavy shaft).
                two = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_vap + q_ss, x_ss, S_in, D_sed, Δt, 2)
                evaporated_two = evaporated_2m(two, x_ss, S_in, Δt)
                @test FT(0.99) < evaporated_two / relaxed < FT(1.02)
                if constraint isa MS.FixedDensityEnergy
                    @test q_vap + evaporated < q_sat_liq_2m(tps, T + step.ΔT, ρ)
                    @test q_vap + evaporated_two < q_sat_liq_2m(tps, T + two.ΔT, ρ)
                end
            end
        end
    end
end

@noinline function test_2m_second_pass(::Type{FT}, tps, mp) where {FT}
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    @testset "second pass ($FT)" begin
        ρ, T = FT(1.1), FT(290)
        q_sat = q_sat_liq_2m(tps, T, ρ)
        S_in, D_sed = X(0, 0, 1e-6, 15), X(1e-5, 1e-5, 4e-3, 3e-3)
        for constraint in CELL_2M_CONSTRAINTS, Δt in FT[60, 300]
            # Rain in clear air at 70% relative humidity: the evaporated mass is that of many small steps
            # (measured: within 0.9%), and the second pass brings the number of drops closer to theirs.
            rain = X(0, 0, 5e-4, 8e3)
            cell = (; ρ, T, q_tot = FT(0.7) * q_sat + rain.q_rai, x = rain, S_in = zero(X), D_sed = zero(X))
            (one, two) = map(passes -> cell_steps_2m(constraint, mp, tps, cell, Δt, 1, passes).x, (1, 2))
            many = cell_steps_2m(constraint, mp, tps, cell, Δt, 1000).x
            @test rain.q_rai - one.q_rai ≈ rain.q_rai - many.q_rai rtol = FT(0.015)
            @test rain.q_rai - two.q_rai ≈ rain.q_rai - many.q_rai rtol = FT(0.015)
            @test abs(two.n_rai - many.n_rai) < abs(one.n_rai - many.n_rai)
            # Rain that enters saturated clear air: no mass process acts, and the passes give the
            # same masses. The second pass evaluates the self-collection and the breakup at the
            # numbers that they leave (measured: the numbers differ by up to 0.015%).
            one_pass = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_sat, zero(X), S_in, D_sed, Δt)
            two_pass = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_sat, zero(X), S_in, D_sed, Δt, 2)
            @test two_pass.x_new.q_rai == one_pass.x_new.q_rai && two_pass.x_out.q_rai == one_pass.x_out.q_rai
            @test isapprox(two_pass.x_new.n_rai, one_pass.x_new.n_rai; rtol = FT(1e-3))
            # A thin cloud in dry air evaporates completely, alone and beside rain that evaporates into the same air.
            for RH in FT[0.5, 0.8], q_rai in FT[0, 2e-4]
                x = X(2e-4, 1e8, q_rai, q_rai * FT(1.5e7))
                cell = (; ρ, T, q_tot = RH * q_sat + x.q_lcl + x.q_rai, x, S_in = zero(X), D_sed = zero(X))
                (one, two) = map(passes -> cell_steps_2m(constraint, mp, tps, cell, Δt, 1, passes).x, (1, 2))
                many = cell_steps_2m(constraint, mp, tps, cell, Δt, 1000).x
                for few in (one, two)
                    errors = abs.(few - many)
                    @test max(errors.q_lcl, errors.q_rai) < FT(0.02) * (x.q_lcl + x.q_rai)  # measured: at most 0.0101
                end
            end
        end
    end
end

@noinline function test_2m_numbers_follow_masses(::Type{FT}, tps, mp) where {FT}
    sb = mp.warm_rain.seifert_beheng
    X = MS.WarmRain2M{FT}
    FDE = MS.FixedDensityEnergy()
    sm = MS.Microphysics2Moment()
    @testset "numbers follow the masses ($FT)" begin
        ρ, T = FT(1), FT(290)
        q_sat = q_sat_liq_2m(tps, T, ρ)
        (x_min, x_max) = (sb.pdf_r.xr_min, sb.pdf_r.xr_max)
        # Light rain in dry air evaporates within a step of 600 s: the number goes with the mass.
        rain = X(0, 0, 1e-6, 100)
        step = MS.coupled_step(sm, FDE, mp, tps, ρ, T, FT(0.3) * q_sat + rain.q_rai, rain, zero(X), zero(X), FT(600))
        @test step.x_new.q_rai < FT(1e-3) * rain.q_rai
        @test step.x_new.n_rai < FT(1e-3) * rain.n_rai
        # Rain with too few drops to collide: evaporation keeps its mean drop mass.
        for constraint in CELL_2M_CONSTRAINTS, rh in FT[0.3, 0.7, 0.95], Δt in FT[10, 60, 600], passes in (1, 2)
            rain = X(0, 0, 1e-8, 1)
            step = MS.coupled_step(
                sm, constraint, mp, tps, ρ, T, rh * q_sat + rain.q_rai, rain, zero(X), zero(X), Δt, passes,
            )
            @test step.x_new.q_rai < rain.q_rai
            @test step.x_new.n_rai / rain.n_rai ≈ step.x_new.q_rai / rain.q_rai rtol = FT(1e-3)
        end
        # Rain of which a step leaves more than 1e-8 kg/kg: the mean drop mass stays within its limits.
        for rh in (FT(0.5), FT(0.8), FT(0.95)), Δt in FT[30, 120, 600], (S, D) in ((FT(0), FT(0)), (FT(15), FT(4e-3)))
            rain = X(0, 0, 3e-4, 5e3)
            S_in, D_sed = X(0, 0, S * FT(6.5e-8), S), X(0, 0, D, 3 * D / 4)
            step = MS.coupled_step(sm, FDE, mp, tps, ρ, T, rh * q_sat + rain.q_rai, rain, S_in, D_sed, Δt)
            @test step.rates.evap < 0
            step.x_new.q_rai > FT(1e-8) && @test x_min <= step.x_new.q_rai / step.x_new.n_rai <= x_max
        end
        # An activation rate of cloud droplets enters as an inflow of their number: it is a constant
        # source over the step, and the droplets take part in the collisions of the step.
        cloud = X(1e-3, 5e7, 0, 0)
        activation = X(0, 1e5, 0, 0)
        args = (sm, FDE, mp, tps, ρ, T, q_sat + cloud.q_lcl, cloud)
        step = MS.coupled_step(args..., activation, zero(X), FT(300))
        without = MS.coupled_step(args..., zero(X), zero(X), FT(300))
        @test without.x_new.n_lcl < step.x_new.n_lcl < without.x_new.n_lcl + activation.n_lcl * 300
        @test step.rates.acnv < without.rates.acnv
        # Activation into an empty supersaturated cell nucleates droplets while condensation forms mass;
        # into an empty subsaturated cell, the droplets stay without mass for the step,
        # and the bound at the start of the next step removes them.
        Δt_act = FT(120)
        act_sup = MS.coupled_step(sm, FDE, mp, tps, ρ, T, FT(1.03) * q_sat, zero(X), activation, zero(X), Δt_act)
        @test act_sup.x_new.q_lcl > 0 && act_sup.x_new.n_lcl > 0
        act_sub = MS.coupled_step(sm, FDE, mp, tps, ρ, T, FT(0.8) * q_sat, zero(X), activation, zero(X), Δt_act)
        @test act_sub.x_new.q_lcl == 0
        @test act_sub.x_new.n_lcl ≈ activation.n_lcl * Δt_act rtol = 16 * eps(FT)
        next = MS.coupled_step(sm, FDE, mp, tps, ρ, T, FT(0.8) * q_sat, act_sub.x_new, zero(X), zero(X), Δt_act)
        @test next.x_bound.n_lcl == -act_sub.x_new.n_lcl
        @test next.x_new.n_lcl == 0
    end
end

@noinline function test_2m_subnormals(::Type{FT}, tps, mp) where {FT}
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    @testset "subnormal condensates ($FT)" begin
        ρ, T, Δt = FT(1.0), FT(280), FT(60)
        q_lcl_sub = FT === Float32 ? 4.9f-44 : nextfloat(0.0) * 35
        q_rai_sub = FT === Float32 ? 1.758f-40 : floatmin(FT) / 67
        x = X(q_lcl_sub, one(FT), q_rai_sub, one(FT))
        q_tot = FT(5e-3) + x.q_lcl + x.q_rai
        for constraint in CELL_2M_CONSTRAINTS, passes in (1, 2)
            step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, zero(X), zero(X), Δt, passes)
            @test all(isfinite, step.x_new) && all(>=(0), step.x_new)
            @test all(isfinite, step.x_out) && all(>=(0), step.x_out)
            @test isfinite(step.ΔT) && all(isfinite, values(step.rates))
        end
    end
end

@noinline function test_2m_thin_cloud(::Type{FT}, tps, mp) where {FT}
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    @testset "thin cloud evaporates as a thick one ($FT)" begin
        ρ, T = FT(1), FT(283)
        q_sat = q_sat_liq_2m(tps, T, ρ)
        constraint = MS.FixedDensityEnergy()
        for Δt in FT.((1, 60))
            kept(q) = begin
                x = X(q, FT(1e8), 0, 0)
                step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_sat / 2 + q, x, zero(X), zero(X), Δt, 1)
                step.x_new.q_lcl / q
            end
            reference = kept(FT(1e-15))
            @test reference < 1
            @test kept(FT(1e-9)) ≈ reference rtol = 1e-4
            for q in FT.((1e-20, 1e-25, 1e-30))
                @test kept(q) ≈ reference rtol = FT === Float64 ? 1e-9 : 1e-4
            end
        end
        # the Jacobian of a cell with an empty or a subnormal cloud in dry air is finite
        for q in (zero(FT), floatmin(FT) / 2^20, floatmin(FT))
            cell(y) = vcat(
                MS.coupled_step(
                    sm,
                    constraint,
                    mp,
                    tps,
                    ρ,
                    T,
                    q_sat / 2 + q,
                    MS.WarmRain2M(y[1], y[2], y[3], y[4]),
                    zero(X),
                    zero(X),
                    FT(60),
                    1,
                ).x_new,
            )
            @test all(isfinite, FD.jacobian(cell, SA.SVector(q, FT(1e8), zero(FT), zero(FT))))
        end
        # many droplets with almost no mass in dry air, and droplets that arrive without mass
        for q in FT.(10.0 .^ (-38:0.5:-10)),
            n_lcl in FT[1e8, 1e12],
            S_q in FT[0, 1e-31, 1e-28],
            S_n in FT[0, 1e8],
            Δt in FT[60, 600]

            cell_new(y) = SA.SVector(
                MS.coupled_step(
                    sm, constraint, mp, tps, ρ, T, q_sat / 2 + y[1] + y[3], MS.WarmRain2M(y[1], y[2], y[3], y[4]),
                    X(S_q, S_n, 0, 0), zero(X), Δt, 2,
                ).x_new,
            )
            x_start = SA.SVector(q, n_lcl, zero(FT), FT(1e3))
            @test all(isfinite, FD.jacobian(cell_new, x_start))
            S_n == 0 && @test cell_new(x_start)[2] < n_lcl / 2  # evaporation leaves no droplets without mass
        end
    end
end

# Elementwise comparison of two 2M cell-step outputs within `rtol` (an out-of-line `@inferred`
# call and an inlined call can differ by 1-3 ULPs under FMA contraction on x86_64).
function steps_approx_2m(a, b; rtol = 8 * eps(eltype(a.x_new)))
    typeof(a) === typeof(b) || return false
    approx_el(u, v) = u == v || isapprox(u, v; rtol)
    return all(map(approx_el, a.x_new, b.x_new)) &&
           all(map(approx_el, a.x_out, b.x_out)) &&
           approx_el(a.ΔT, b.ΔT) &&
           all(map(approx_el, values(a.rates), values(b.rates))) &&
           all(map(approx_el, values(a.limiters), values(b.limiters)))
end

@noinline function _test_2m_inference_constraint(::Type{FT}, constraint, tps, mp) where {FT}
    X = MS.WarmRain2M{FT}
    sm = MS.Microphysics2Moment()
    ρ, T, Δt = FT(0.9), FT(285), FT(120)
    x = X(8e-4, 6e7, 3e-4, 4e3)
    q_tot = FT(0.97) * q_sat_liq_2m(tps, T, ρ) + x.q_lcl + x.q_rai
    S_in, D_sed = X(0, 1e3, 2e-6, 30), X(1e-4, 1e-4, 5e-3, 4e-3)
    args = (sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt)
    step = @inferred MS.coupled_step(args...)
    @test step.x_new isa X && step.x_out isa X && step.ΔT isa FT
    @test cell_2m_allocated_after_warmup(MS.coupled_step, args) == 0
    # passes: one by default, and a count of any integer type
    @test steps_approx_2m(MS.coupled_step(args..., 1), step)
    two = @inferred MS.coupled_step(args..., 2)
    @test two.x_new isa X && two.x_out isa X && two.ΔT isa FT
    @test two.x_new != step.x_new
    @test steps_approx_2m(MS.coupled_step(args..., Int32(2)), two)
    @test cell_2m_allocated_after_warmup(MS.coupled_step, (args..., 2)) == 0
    # negative inputs are treated as zero
    clamped = MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, -S_in, -D_sed, Δt)
    @test steps_approx_2m(clamped, MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, zero(x), zero(x), Δt))
    @test all(iszero, clamped.x_out)
    # the parameters with P3 ice give the step of their warm rain parameters
    mp_p3 = CMP.Microphysics2MParams(FT; with_ice = true)
    @test steps_approx_2m(MS.coupled_step(sm, constraint, mp_p3, tps, ρ, T, q_tot, x, S_in, D_sed, Δt), step)
    # arguments of different number types: the outputs have the float type of the state for
    # a step width of another float type, and single arguments can be `ForwardDiff.Dual`s
    mixed = @inferred MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, 120.0)
    @test mixed.x_new isa X && mixed.ΔT isa FT && mixed.x_new ≈ step.x_new
    h = FT === Float64 ? 1e-6 : 1.0f-2
    single_argument = (
        (y -> MS.coupled_step(sm, constraint, mp, tps, ρ, y, q_tot, x, S_in, D_sed, Δt).ΔT, T),
        (y -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, y).ΔT, Δt),
        (y -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, y, 2).ΔT, Δt),
        (y -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, y, x, S_in, D_sed, Δt).ΔT, q_tot),
        (
            y -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, y * S_in, D_sed, Δt).x_new.n_rai,
            one(FT),
        ),
        (
            y -> MS.coupled_step(sm, constraint, mp, tps, ρ, T, q_tot, x, S_in, y * D_sed, Δt).x_out.q_rai,
            one(FT),
        ),
    )
    for (g, y) in single_argument
        derivative = FD.derivative(g, y)
        @test isfinite(derivative)
        difference = (g(y * (1 + h)) - g(y * (1 - h))) / (2 * h * y)
        # The tolerance includes a part of the scale `g(y) / y` of the derivative: the temperature
        # change of two passes has a derivative with respect to the step width of 2e-5 of that scale,
        # whose central difference loses its digits to the rounding of `g`.
        atol = 1e-6 * abs(difference) + (FT === Float64 ? 1e-8 : 1e-3) * abs(g(y) / y)
        @test derivative ≈ difference rtol = (FT === Float64 ? 1e-5 : 0.2) atol = atol
    end
    # derivatives with respect to the masses, numbers and inflows of a cell without them
    q_tot_empty = FT(0.8) * q_sat_liq_2m(tps, T, ρ)
    for passes in (1, 2)
        empty(y) = begin
            step_e = MS.coupled_step(
                sm, constraint, mp, tps, ρ, T, q_tot_empty, MS.WarmRain2M(y[1], y[2], y[3], y[4]),
                MS.WarmRain2M(y[5], y[6], y[7], y[8]), D_sed, Δt, passes,
            )
            vcat(step_e.x_new, step_e.x_out, SA.SVector(step_e.ΔT))
        end
        @test all(isfinite, FD.jacobian(empty, zero(SA.SVector{8, FT})))
    end
end

@noinline function test_2m_inference_allocs_ad(::Type{FT}, tps, mp) where {FT}
    @testset "inference, allocations, ForwardDiff ($FT)" begin
        for constraint in CELL_2M_CONSTRAINTS
            _test_2m_inference_constraint(FT, constraint, tps, mp)
        end
    end
end

function test_cell_step_2m(::Type{FT}) where {FT}
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics2MParams(FT; with_ice = false)
    test_2m_random_budgets(FT, tps, mp)
    test_2m_start_bounds(FT, tps, mp)
    test_2m_dry_heavy_stress(FT, tps, mp)
    test_2m_entering_rain(FT, tps, mp)
    test_2m_steady_rain_shaft(FT, tps, mp)
    test_2m_second_pass(FT, tps, mp)
    test_2m_numbers_follow_masses(FT, tps, mp)
    test_2m_subnormals(FT, tps, mp)
    test_2m_thin_cloud(FT, tps, mp)
    test_2m_inference_allocs_ad(FT, tps, mp)
end

#####
##### Accuracy against the time integration of the continuous 2-moment warm-rain rates
#####

# Cells of the accuracy test: ten states with three settings of the sedimentation. The rain
# that enters has drops of 6.5e-8 kg (0.5 mm in diameter), and the numbers fall at 3/4 of the
# speed of the masses.
function accuracy_cells_2m(FT, tps)
    X = MS.WarmRain2M{FT}
    state(ρ, T, rh, x) =
        (; ρ = FT(ρ), T = FT(T), x = X(x...), q_tot = FT(rh * q_sat_liq_2m(tps, FT(T), FT(ρ)) + x[1] + x[3]))
    states = (
        state(1.0, 288, 1.0, (1e-3, 1e8, 0, 0)),          # cloud: rain enters and collects it
        state(1.0, 288, 1.0, (1e-3, 5e7, 2e-4, 3e3)),     # cloud with rain
        state(1.1, 290, 0.7, (0, 0, 0, 0)),               # clear air at 70%: rain enters and evaporates
        state(1.1, 290, 0.7, (0, 0, 5e-4, 8e3)),          # rain in clear air at 70%
        state(1.0, 285, 1.0, (0, 0, 0, 0)),               # empty saturated cell
        state(1.0, 285, 1.02, (5e-4, 1e8, 0, 0)),         # cloud in air supersaturated by 2%
        state(0.9, 280, 0.95, (3e-4, 8e7, 1e-4, 2e3)),    # cloud and rain in air at 95%
        state(1.0, 288, 0.5, (2e-4, 1e8, 0, 0)),          # cloud in air at 50%: evaporates within 60 s
        state(1.0, 288, 0.5, (2e-4, 1e8, 2e-4, 3e3)),     # cloud and rain in air at 50%
        state(1.0, 288, 0.8, (1e-5, 3e7, 5e-4, 8e3)),     # thin cloud and rain in air at 80%
    )
    sedimentation = (
        (; S_in = X(0, 0, 0, 0), D_sed = X(0, 0, 0, 0)),                  # box
        (; S_in = X(0, 0, 1e-6, 15), D_sed = X(1e-5, 1e-5, 4e-3, 3e-3)),  # inflow and fall-out of a deep cell
        (; S_in = X(0, 0, 4e-6, 60), D_sed = X(1e-4, 1e-4, 4e-2, 3e-2)),  # and of a shallow cell
    )
    return [merge(s, sed) for s in states for sed in sedimentation]
end

# time derivative of `(x..., q_vap, T, x_out...)`: the continuous 2-moment warm-rain tendencies,
# the inflow and the decay of the sedimentation, and the temperature change of the condensation
# under the constraint
function reference_tendency_2m(constraint, mp, tps, ρ, S_in::X, D_sed, u) where {X}
    x = max.(X(u[1], u[2], u[3], u[4]), 0)
    (q_vap, T) = (u[5], u[6])
    q_tot = q_vap + x.q_lcl + x.q_rai
    t = warm_rain_ode_tendencies_2m(mp, tps, ρ, T, q_tot, x)
    Δq = t.dq_lcl_dt + t.dq_rai_dt
    heating = MS.PhaseChangeHeating(constraint, tps, T, q_tot, x.q_lcl + x.q_rai, zero(T))
    out = D_sed .* x
    dx = S_in - out + X(t.dq_lcl_dt, t.dn_lcl_dt, t.dq_rai_dt, t.dn_rai_dt)
    return (dx..., -Δq, heating.L_vl * Δq / heating.c, out...)
end

"""
    reference_2m(constraint, mp, tps, cell, Δt, h)

The masses and numbers of `cell` after the time `Δt` and their outflow, `(; x, x_out)`: the
classical Runge-Kutta method with steps of about `h` [s] for the continuous 2-moment warm-rain
tendencies with the inflow and the decay of the sedimentation.
"""
function reference_2m(constraint, mp, tps, (; ρ, T, q_tot, x, S_in, D_sed), Δt, h = 0.05)
    n = ceil(Int, Δt / h)
    h = Δt / n
    f(u) = reference_tendency_2m(constraint, mp, tps, ρ, S_in, D_sed, u)
    u = (x..., q_tot - x.q_lcl - x.q_rai, T, zero(x)...)
    for _ in 1:n
        k1 = f(u)
        k2 = f(u .+ (h / 2) .* k1)
        k3 = f(u .+ (h / 2) .* k2)
        k4 = f(u .+ h .* k3)
        u = u .+ (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    return (; x = typeof(x)(u[1:4]...), x_out = typeof(x)(u[7:10]...))
end

"""
    cell_step_error_2m(result, reference, x₀)

Errors `(masses, numbers)` of `result` against `reference`. That of the masses is the largest
error of a mass and of its outflow relative to the largest change of a mass and the largest
outflow of the reference. That of the numbers is the larger of the errors of the two numbers,
each relative to the change and the outflow of its number in the reference (at least 1e4 per
kg for cloud droplets and 10 per kg for rain drops).
"""
function cell_step_error_2m(result, reference, x₀)
    masses = (:q_lcl, :q_rai)
    change(k) = abs(reference.x[k] - x₀[k])
    error(k) = max(abs(result.x[k] - reference.x[k]), abs(result.x_out[k] - reference.x_out[k]))
    scale = max(maximum(change, masses), maximum(k -> reference.x_out[k], masses), 1e-9)
    number_error(k, floor) = error(k) / max(change(k), reference.x_out[k], floor)
    return (maximum(error, masses) / scale, max(number_error(:n_lcl, 1e4), number_error(:n_rai, 1e1)))
end

const CELL_2M_STEP_WIDTHS = (30, 60, 300, 600)  # Δt [s]
const CELL_2M_STEPS = (1, 4)

"""
    references_2m(constraint)

The references of `reference_2m` for the cells of `accuracy_cells_2m` and the step widths
`CELL_2M_STEP_WIDTHS`, one row per cell and one column per step width.
"""
function references_2m(constraint)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(Float64)
    mp = CMP.Microphysics2MParams(Float64; with_ice = false)
    cells = accuracy_cells_2m(Float64, tps)
    return [reference_2m(constraint, mp, tps, cell, Float64(Δt)) for cell in cells, Δt in CELL_2M_STEP_WIDTHS]
end

"""
    cell_step_errors_2m(FT, constraint, references, passes = 1)

Errors of `n in CELL_2M_STEPS` steps of the cell step with `passes` passes against the
`references` of `references_2m(constraint)`: `(; masses, numbers)`, each with one row per cell
and step width and one column per `n`.
"""
function cell_step_errors_2m(FT, constraint, references, passes = 1)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics2MParams(FT; with_ice = false)
    cells = accuracy_cells_2m(FT, tps)
    cells64 = accuracy_cells_2m(Float64, TDI.TD.Parameters.ThermodynamicsParameters(Float64))
    n_widths = length(CELL_2M_STEP_WIDTHS)
    masses = zeros(length(cells) * n_widths, length(CELL_2M_STEPS))
    numbers = zero(masses)
    for (i, cell) in enumerate(cells), (j, Δt) in enumerate(CELL_2M_STEP_WIDTHS)
        row = (i - 1) * n_widths + j
        for (col, n) in enumerate(CELL_2M_STEPS)
            result = cell_steps_2m(constraint, mp, tps, cell, Δt, n, passes)
            result64 = (; x = Float64.(result.x), x_out = Float64.(result.x_out))
            (masses[row, col], numbers[row, col]) = cell_step_error_2m(result64, references[i, j], cells64[i].x)
        end
    end
    return (; masses, numbers)
end

cell_2m_median(x) = (y = sort(x); n = length(y); isodd(n) ? y[(n + 1) ÷ 2] : (y[n ÷ 2] + y[n ÷ 2 + 1]) / 2)
cell_2m_statistics(errors) = (;
    median = map(cell_2m_median, eachcol(errors)),
    mean = map(x -> sum(x) / length(x), eachcol(errors)),
    max = map(maximum, eachcol(errors)),
)

# Statistics of the errors over the 30 cells and 4 step widths,
# for n = 1 and n = 4 steps with one pass and with two,
# measured with this file for the default `Microphysics2MParams` (ClimaParams 1.3.16).
# Each statistic is the larger of `Float64` and `Float32`,
# whose median errors of the masses are up to 20% larger in `Float32`.
# The test allows 10% above them.
# The reference holds the density, also with `FixedPressureEnthalpy`, as the steps do.
# The largest errors of the masses are those of a cloud without rain in steps of 600 s
# without sedimentation, in which autoconversion forms rain of 2e-6 kg/kg in the reference.
# With one pass, rain in clear air at 70% relative humidity has errors of the masses of up to 0.04:
# evaporation keeps the mean drop mass, on which its rate per unit mass depends.
# The largest error of the numbers with one pass is that of the rain drops
# of a cloud with rain at saturation without sedimentation in a step of 600 s:
# in the reference, autoconversion raises their number from 3e3 to 4e4 1/kg within 300 s
# and self-collection lowers it to 2e4 1/kg, while one pass holds the rates of its start;
# with two passes, the error of this case is 1.08.
# The other large errors of the numbers, the largest with four steps, are those of the rain drops
# of a cloud with rain in air at 95% without sedimentation in a step of 300 s:
# the sources and sinks of the drops nearly cancel, so the reference changes their number
# from 2000 to 1954 1/kg only, and the error is relative to that change.
const CELL_2M_ERRORS = (
    (;
        FixedDensityEnergy = (;
            masses = (; median = (0.00456, 0.00065), mean = (0.0421, 0.0175), max = (0.854, 0.628)),
            numbers = (; median = (0.0217, 0.00414), mean = (0.219, 0.0493), max = (5.67, 0.82)),
        ),
        FixedPressureEnthalpy = (;
            masses = (; median = (0.00526, 0.000815), mean = (0.0447, 0.0178), max = (0.854, 0.628)),
            numbers = (; median = (0.0249, 0.00386), mean = (0.204, 0.0467), max = (5.67, 0.561)),
        ),
    ),
    (;
        FixedDensityEnergy = (;
            masses = (; median = (0.00311, 0.000353), mean = (0.0188, 0.00412), max = (0.676, 0.219)),
            numbers = (; median = (0.00773, 0.000998), mean = (0.0703, 0.0096), max = (1.4, 0.257)),
        ),
        FixedPressureEnthalpy = (;
            masses = (; median = (0.00331, 0.000597), mean = (0.0212, 0.0043), max = (0.676, 0.219)),
            numbers = (; median = (0.00786, 0.00116), mean = (0.063, 0.00868), max = (1.08, 0.16)),
        ),
    ),
)

function test_cell_step_2m_accuracy()
    tps = TDI.TD.Parameters.ThermodynamicsParameters(Float64)
    mp = CMP.Microphysics2MParams(Float64; with_ice = false)
    @testset "many steps approach the integration of the continuous rates" begin
        for constraint in CELL_2M_CONSTRAINTS, cell in accuracy_cells_2m(Float64, tps)
            reference = reference_2m(constraint, mp, tps, cell, 60.0)
            # the reference with steps of half the width (measured 3.0e-6)
            halved = reference_2m(constraint, mp, tps, cell, 60.0, 0.025)
            @test maximum(cell_step_error_2m(halved, reference, cell.x)) < 5e-6
            # 1000 steps of 0.06 s (measured 1.6e-3)
            many = cell_steps_2m(constraint, mp, tps, cell, 60.0, 1000)
            @test maximum(cell_step_error_2m(many, reference, cell.x)) < 2e-3
        end
    end
    @testset "accuracy of one step and of four steps" begin
        for constraint in CELL_2M_CONSTRAINTS
            name = nameof(typeof(constraint))
            references = references_2m(constraint)
            @testset "$name, passes = $passes" for (passes, pinned) in enumerate(CELL_2M_ERRORS)
                errors = cell_step_errors_2m(Float64, constraint, references, passes)
                errors32 = cell_step_errors_2m(Float32, constraint, references, passes)
                for field in keys(errors)
                    stats = cell_2m_statistics(errors[field])
                    stats32 = cell_2m_statistics(errors32[field])
                    for key in keys(stats)
                        @test issorted(stats[key]; rev = true)
                        for col in eachindex(CELL_2M_STEPS)
                            @test stats[key][col] <= 1.1 * pinned[name][field][key][col]
                            @test stats32[key][col] <= 1.1 * pinned[name][field][key][col]
                        end
                    end
                end
            end
        end
    end
end

@testset "2M cell step" begin
    for FT in (Float64, Float32)
        test_cell_step_2m(FT)
    end
    test_cell_step_2m_accuracy()
end
nothing
