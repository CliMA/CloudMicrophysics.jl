using Test

import Random

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.ThermodynamicsInterface as TDI

# Tests of the average 2-moment warm rain tendencies (`LinearizedAverage` with
# `Microphysics2Moment`). A host model adds them over a step: the tests take
# such steps, with the temperature updated by the latent heat, and check that a
# cloud near saturation approaches it monotonically for steps much longer than
# the relaxation timescale of 10 s.

"""
    host_steps_2m(tendencies, tps, state, Δt, n_steps, constraint = nothing)

Take `n_steps` steps of width `Δt` from `state = (; ρ, T, q_tot, q_lcl, n_lcl,
q_rai, n_rai)` as a host model does: the tendencies `tendencies(state, Δt)` are
added to the species, and the temperature changes by the latent heat of the
condensate: with `L_v(T) / c_pm` at fixed density without `constraint`, and at
fixed density and internal energy or at fixed pressure and enthalpy with a
`BMT.ThermodynamicConstraint`. Returns the states after each step.
"""
function host_steps_2m(tendencies, tps, state, Δt, n_steps, constraint = nothing)
    states = [state]
    for _ in 1:n_steps
        t = tendencies(state, Δt)
        Δq = (t.dq_lcl_dt + t.dq_rai_dt) * Δt
        T = state.T + host_ΔT_2m(constraint, tps, state, Δq)
        state = (;
            ρ = host_ρ_2m(constraint, tps, state, T, Δq),
            T,
            state.q_tot,
            q_lcl = state.q_lcl + t.dq_lcl_dt * Δt,
            n_lcl = state.n_lcl + t.dn_lcl_dt * Δt,
            q_rai = state.q_rai + t.dq_rai_dt * Δt,
            n_rai = state.n_rai + t.dn_rai_dt * Δt,
        )
        push!(states, state)
    end
    return states
end

host_ΔT_2m(::Nothing, tps, state, Δq) =
    TDI.Lᵥ(tps, state.T) / TDI.cpₘ(tps, state.q_tot, state.q_lcl + state.q_rai, zero(state.q_tot)) * Δq
function host_ΔT_2m(constraint, tps, state, Δq)
    heating =
        BMT.PhaseChangeHeating(constraint, tps, state.T, state.q_tot, state.q_lcl + state.q_rai, zero(state.q_tot))
    return BMT.phase_change_ΔT(heating, Δq, zero(Δq))
end

# density of the host after the condensation of `Δq` takes its temperature to `T`:
# fixed, or that of the pressure of `state` at fixed pressure
host_ρ_2m(constraint, tps, state, T, Δq) = state.ρ
function host_ρ_2m(::BMT.FixedPressureEnthalpy, tps, state, T, Δq)
    q_liq = state.q_lcl + state.q_rai
    p = TDI.TD.air_pressure(tps, state.T, state.ρ, state.q_tot, q_liq, zero(q_liq))
    return TDI.TD.air_density(tps, T, p, state.q_tot, q_liq + Δq, zero(q_liq))
end

"Vapor excess over liquid saturation of a state [kg/kg]"
saturation_excess(tps, (; ρ, T, q_tot, q_lcl, q_rai)) =
    q_tot - q_lcl - q_rai - TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

function test_average_2m_tendencies(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics2MParams(FT; with_ice = false)
    sb = mp.warm_rain.seifert_beheng
    sm = BMT.Microphysics2Moment()
    average(s, Δt, nsub = 1) = BMT.bulk_microphysics_tendencies(
        BMT.LinearizedAverage(), sm, mp, tps, s.ρ, s.T, s.q_tot, s.q_lcl, s.n_lcl, s.q_rai, s.n_rai, Δt, nsub,
    )
    instantaneous(s, Δt) =
        BMT.bulk_microphysics_tendencies(sm, mp, tps, s.ρ, s.T, s.q_tot, s.q_lcl, s.n_lcl, s.q_rai, s.n_rai)

    # A cloud of 0.5 g/kg with 100 droplets per mg of air, and a vapor excess of ±0.001 g/kg
    cloud(excess) = begin
        ρ, T, q_lcl = FT(1), FT(285), FT(5e-4)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        (; ρ, T, q_tot = q_sat + FT(excess) + q_lcl, q_lcl, n_lcl = FT(1e8), q_rai = FT(0), n_rai = FT(0))
    end
    # Resolution of the excess: that of the vapor content in the float type, and the curvature of
    # the saturation over the temperature change of the condensation (3e-5 of the excess here)
    excess_tolerance(s, excess = 0) = max(16 * eps(FT) * s.q_tot, FT(1e-4) * abs(excess))

    @testset "a cloud near saturation approaches it monotonically ($FT)" begin
        for excess in (1e-6, -1e-6), Δt in FT[1, 3, 10, 30, 60, 120, 360]
            state = cloud(excess)
            n_steps = max(2, round(Int, 720 / Δt))
            states = host_steps_2m(average, tps, state, Δt, n_steps)
            excesses = saturation_excess.(Ref(tps), states)
            tolerance = excess_tolerance(state, excess)
            # the excess keeps its sign and shrinks
            @test all(e -> sign(excess) * e >= -tolerance, excesses)
            @test all(diff(abs.(excesses)) .<= tolerance)
            # 720 s are 72 timescales: the excess has decayed to the resolution of the vapor content
            # and of the linearized saturation
            @test abs(excesses[end]) <= max(tolerance, FT(1e-3) * abs(excess))
            # after one step, the excess is that of the decay exp(-Δt/τ) of the linearized saturation
            τ = mp.warm_rain.condevap.τ_relax
            @test isapprox(excesses[2], excess * exp(-Δt / τ); atol = max(tolerance, FT(2e-3) * abs(excess)))
            # the condensate changes by a fraction of the excess, and the cloud stays
            @test all(s -> isapprox(s.q_lcl + s.q_rai, state.q_lcl; atol = abs(FT(excess))), states)
        end
    end

    @testset "approach to saturation under the constraint of the host ($FT)" begin
        for constraint in (BMT.FixedDensityEnergy(), BMT.FixedPressureEnthalpy())
            constrained(s, Δt, nsub = 1) = BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverage(), sm, mp, tps, s.ρ, s.T, s.q_tot, s.q_lcl, s.n_lcl, s.q_rai, s.n_rai, Δt,
                nsub, constraint,
            )
            τ = mp.warm_rain.condevap.τ_relax
            # Part of the excess that a step leaves beside the decay. At fixed pressure, the gas
            # constant of the moist air and with it the density change with the vapor content,
            # which the factor Γ leaves out: R_v / R_m q_sat / Γ of the excess, 0.6% at 285 K.
            residual = constraint isa BMT.FixedPressureEnthalpy ? FT(1e-2) : FT(2e-3)
            for excess in (1e-6, -1e-6, 1e-4, -1e-4), Δt in FT[10, 30, 120, 360, 600]
                state = cloud(excess)
                # The saturation is linearized over the temperature change of a step: its curvature
                # leaves 3e-5 of the excess per 1e-6 kg/kg of it (measured 2.6e-3 of an excess of 1e-4).
                tolerance = max(16 * eps(FT) * state.q_tot, FT(40) * abs(FT(excess))^2)
                states = host_steps_2m(constrained, tps, state, Δt, max(3, round(Int, 1200 / Δt)), constraint)
                excesses = saturation_excess.(Ref(tps), states)
                # the excess keeps its sign and shrinks
                @test all(e -> sign(excess) * e >= -tolerance, excesses)
                @test all(diff(abs.(excesses)) .<= tolerance)
                # after one step, it is that of the decay at the rate Γ / (τ Γ_rate)
                sat = BMT._saturation_state(
                    constraint, tps, state.ρ, state.T, state.q_tot, state.q_lcl, zero(FT), zero(FT), zero(FT),
                    (; state.ρ, state.T),
                )
                decay = exp(-Δt * sat.Γₗ / (τ * sat.Γₗ_rate))
                @test isapprox(excesses[2], excess * decay; atol = max(tolerance, residual * abs(FT(excess))))
                # With 4 substeps, the decay is that of the 4 substeps under the constraint. Each
                # substep rounds the vapor content (measured up to 24 eps q_tot in Float32).
                substepped = host_steps_2m((s, Δt) -> constrained(s, Δt, 4), tps, state, Δt, 1, constraint)
                @test isapprox(
                    saturation_excess(tps, substepped[2]), excess * decay;
                    atol = max(tolerance, 64 * eps(FT) * state.q_tot, residual * abs(FT(excess))),
                )
            end
        end
        # Without the constraint, the relaxation has the factor Γ of the rates (isobaric heat
        # capacity), and a host at fixed density and internal energy passes saturation in a
        # step of 30 s or more: by 10% to 25% of the excess (measured 14% at 30 s, and 20% at
        # 120 s to 600 s).
        default(s, Δt) = average(s, Δt)
        for Δt in FT[30, 120, 360, 600]
            states = host_steps_2m(default, tps, cloud(1e-6), Δt, 2, BMT.FixedDensityEnergy())
            @test FT(-0.25e-6) < saturation_excess(tps, states[2]) < FT(-0.1e-6)
        end
        # the method without the constraint is the one with `SubstepThermodynamics`
        state = cloud(1e-6)
        args = (state.ρ, state.T, state.q_tot, state.q_lcl, state.n_lcl, state.q_rai, state.n_rai)
        @test BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), sm, mp, tps, args..., FT(60), 2) ===
              BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), sm, mp, tps, args..., FT(60), 2, BMT.SubstepThermodynamics(),
        )
        t = @inferred BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), sm, mp, tps, args..., FT(60), 2, BMT.FixedDensityEnergy(),
        )
        @test all(x -> x isa FT, values(t))
    end

    @testset "the instantaneous tendencies pass saturation for long steps ($FT)" begin
        # the same steps with the instantaneous tendencies: stable at the timescale of 10 s, and
        # an oscillation of growing amplitude at 30 s
        excess = FT(1e-6)
        at_10 = saturation_excess.(Ref(tps), host_steps_2m(instantaneous, tps, cloud(excess), FT(10), 12))
        @test abs(at_10[end]) <= excess_tolerance(cloud(excess))
        at_30 = saturation_excess.(Ref(tps), host_steps_2m(instantaneous, tps, cloud(excess), FT(30), 12))
        @test at_30[2] < -excess
        @test abs(at_30[end]) > 100 * excess
    end

    @testset "mean particle masses stay within their limits ($FT)" begin
        (x_min, x_max) = (sb.pdf_c.xc_min, sb.pdf_c.xc_max)
        for excess in (1e-6, -1e-6), Δt in FT[1, 30, 360]
            states = host_steps_2m(average, tps, cloud(excess), Δt, max(2, round(Int, 720 / Δt)))
            @test all(s -> x_min <= s.q_lcl / s.n_lcl <= x_max, states)
            # Rain forms by autoconversion at the smallest mean mass of rain drops. Where it
            # evaporates, the number relaxes to the limit with the timescale of 100 s, and the mean
            # mass is below the limit by up to 4e-6 of it.
            (xr_min, xr_max) = (sb.pdf_r.xr_min, sb.pdf_r.xr_max)
            @test all(s -> s.q_rai == 0 || xr_min * (1 - FT(1e-4)) <= s.q_rai / s.n_rai <= xr_max, states[2:end])
        end
        # A number outside the limits relaxes toward them and does not pass the nearest limit:
        # droplets of 10 times the largest mean mass, and of a tenth of the smallest
        for (x₀, x_limit) in ((10 * x_max, x_max), (x_min / 10, x_min)), Δt in FT[10, 100, 1000]
            saturated = cloud(0)
            q_tot = saturated.q_tot - saturated.q_lcl + FT(1e-5)
            state = merge(saturated, (; q_tot, q_lcl = FT(1e-5), n_lcl = FT(1e-5) / x₀))
            t = average(state, Δt)
            n_new = state.n_lcl + t.dn_lcl_dt * Δt
            q_new = state.q_lcl + t.dq_lcl_dt * Δt
            n_limit = q_new / x_limit
            @test min(state.n_lcl, n_limit) * (1 - FT(1e-4)) <= n_new <= max(state.n_lcl, n_limit) * (1 + FT(1e-4))
            # autoconversion and self-collection also remove droplets above the largest mean mass
            x₀ > x_max || @test n_new ≈ n_limit + (state.n_lcl - n_limit) * exp(-Δt / sb.numadj.τ) rtol = FT(1e-3)
        end
    end

    @testset "budgets over random states ($FT)" begin
        rng = Random.MersenneTwister(4)
        for _ in 1:2000
            ρ = FT(0.5 + 0.7 * rand(rng))
            T = FT(265 + 35 * rand(rng))
            q_lcl = rand(rng) < 0.2 ? FT(0) : FT(10.0^(-6 + 3 * rand(rng)))
            q_rai = rand(rng) < 0.3 ? FT(0) : FT(10.0^(-7 + 4 * rand(rng)))
            n_lcl = q_lcl / FT(10.0^(-13 + 2 * rand(rng)))
            n_rai = q_rai / FT(10.0^(-9 + 3 * rand(rng)))
            q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
            state = (; ρ, T, q_tot = FT(0.6 + 0.5 * rand(rng)) * q_sat + q_lcl + q_rai, q_lcl, n_lcl, q_rai, n_rai)
            Δt = FT(10.0^(3 * rand(rng)))
            nsub = rand(rng, 1:3)
            t = average(state, Δt, nsub)
            @test all(isfinite, values(t))
            new = host_steps_2m((s, Δt) -> t, tps, state, Δt, 1)[2]
            scale = max(state.q_lcl, state.q_rai, state.q_tot * eps(FT))
            # non-negative masses, numbers and vapor
            @test new.q_lcl >= -8 * eps(FT) * scale && new.q_rai >= -8 * eps(FT) * scale
            @test new.n_lcl >= -8 * eps(FT) * state.n_lcl && new.n_rai >= -8 * eps(FT) * max(state.n_rai, new.n_rai)
            @test state.q_tot - new.q_lcl - new.q_rai >= -8 * eps(FT) * state.q_tot
            # The vapor does not pass saturation by more than the linearization of the saturation
            # in the temperature change of the step leaves (below 1% of the initial excess for
            # excesses up to 5% of the saturation content; up to 3% of it for larger ones)
            vapor_change = abs((new.q_lcl + new.q_rai) - (state.q_lcl + state.q_rai))
            excess₀, excess₁ = saturation_excess(tps, state), saturation_excess(tps, new)
            @test sign(excess₀) * excess₁ >= -max(FT(0.04) * abs(excess₀), 16 * eps(FT) * state.q_tot) ||
                  vapor_change <= 16 * eps(FT) * state.q_tot
        end
    end

    @testset "rain that forms within the step does not evaporate past saturation ($FT)" begin
        # Subsaturated air with cloud droplets above their largest mean mass, which autoconvert
        # within the step, and little rain, which the joint relaxation evaporates entirely. The
        # bound on the vapor sinks keeps the decay matched to that evaporation from also taking
        # the rain that forms within the step, which would leave the vapor above saturation.
        state = (;
            ρ = FT(1.078), T = FT(268.85), q_tot = FT(3.454e-3), q_lcl = FT(5.66e-4), n_lcl = FT(1.61e4),
            q_rai = FT(3.3e-6), n_rai = FT(1.38e5),
        )
        excess₀ = saturation_excess(tps, state)
        @test excess₀ < 0
        for Δt in FT[300, 2131], nsub in (1, 4)
            new = host_steps_2m((s, Δt) -> average(s, Δt, nsub), tps, state, Δt, 1)[2]
            # the vapor ends between its initial deficit and saturation, to the linearized saturation
            @test -FT(0.02) <= saturation_excess(tps, new) / excess₀ <= 1
        end
    end

    @testset "short steps recover the instantaneous tendencies ($FT)" begin
        ρ, T = FT(1.1), FT(283)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        state = (;
            ρ,
            T,
            q_tot = FT(0.97) * q_sat + FT(1.5e-3),
            q_lcl = FT(1e-3),
            n_lcl = FT(5e7),
            q_rai = FT(5e-4),
            n_rai = FT(2e4),
        )
        reference = instantaneous(state, FT(0))
        Δt = FT(1e-2)
        t = average(state, Δt)
        for name in (:dq_lcl_dt, :dq_rai_dt, :dn_lcl_dt, :dn_rai_dt)
            @test t[name] ≈ reference[name] rtol = FT(5e-3)
        end
        @test reference.dq_lcl_dt < 0 && reference.dq_rai_dt != 0
    end

    @testset "inference and substeps ($FT)" begin
        state = cloud(1e-6)
        args = (state.ρ, state.T, state.q_tot, state.q_lcl, state.n_lcl, state.q_rai, state.n_rai)
        t = @inferred BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), sm, mp, tps, args..., FT(60), 2)
        @test all(x -> x isa FT, values(t))
        @test keys(t) == keys(BMT.bulk_microphysics_tendencies(sm, mp, tps, args...))
        @test t.dq_ice_dt == 0 && t.dq_rim_dt == 0 && t.db_rim_dt == 0 && t.dn_lcl_activation_dt == 0
        # the outputs have the float type of the state for a step width of another float type
        mixed = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), sm, mp, tps, args..., 60.0, 2)
        @test all(x -> x isa FT, values(mixed)) && all(map(≈, values(mixed), values(t)))
        # one substep is the default
        @test BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), sm, mp, tps, args..., FT(60)) ===
              BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), sm, mp, tps, args..., FT(60), 1)
        # negative inputs are clamped to zero
        clamped = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), sm, mp, tps, state.ρ, state.T, state.q_tot, -state.q_lcl, state.n_lcl,
            FT(-1e-9),
            FT(0), FT(60),
        )
        @test all(isfinite, values(clamped)) && clamped.dq_rai_dt == 0
    end
end

@testset "2M average warm rain tendencies" begin
    for FT in (Float64, Float32)
        test_average_2m_tendencies(FT)
    end
end
nothing
