using Test

import Random

import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.ThermodynamicsInterface.TD as TD

# The temperature change of phase changes under the two thermodynamic
# constraints of a microphysics step, against Thermodynamics.jl at fixed
# density and internal energy and at fixed pressure and enthalpy.

"Saturation specific content over liquid at the temperature `T` and the density `ρ`"
saturation_content_liquid(tps, T, ρ) = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

function test_phase_change_thermodynamics(FT)
    tps = TD.Parameters.ThermodynamicsParameters(FT)
    rng = Random.MersenneTwister(2)
    # tolerance of a temperature change: its own rounding and that of the temperature
    tolerance(ΔT, T) = 64 * eps(FT) * (abs(ΔT) + T)

    @testset "temperature change against Thermodynamics.jl ($FT)" begin
        for _ in 1:300
            T = FT(230 + 70 * rand(rng))
            q_liq, q_ice = FT(3e-3 * rand(rng)), FT(3e-3 * rand(rng))
            q_tot = FT(5e-3 + 1e-2 * rand(rng)) + q_liq + q_ice
            # condensation or evaporation, deposition or sublimation, and freezing or melting
            Δq_liq = FT(-q_liq + (q_liq + 4e-3) * rand(rng))
            Δq_ice = FT(-q_ice + (q_ice + 4e-3) * rand(rng))
            # at fixed density and internal energy
            heating = MS.PhaseChangeHeating(MS.FixedDensityEnergy(), tps, T, q_tot, q_liq, q_ice)
            e_int = TD.internal_energy(tps, T, q_tot, q_liq, q_ice)
            T_new = TD.air_temperature(tps, TD.ρe(), e_int, q_tot, q_liq + Δq_liq, q_ice + Δq_ice)
            ΔT = @inferred MS.phase_change_ΔT(heating, Δq_liq, Δq_ice)
            @test isapprox(ΔT, T_new - T; atol = tolerance(ΔT, T))
            # at fixed pressure and enthalpy
            heating = MS.PhaseChangeHeating(MS.FixedPressureEnthalpy(), tps, T, q_tot, q_liq, q_ice)
            h = TD.enthalpy(tps, T, q_tot, q_liq, q_ice)
            T_new = TD.air_temperature(tps, TD.ph(), h, q_tot, q_liq + Δq_liq, q_ice + Δq_ice)
            ΔT = MS.phase_change_ΔT(heating, Δq_liq, Δq_ice)
            @test isapprox(ΔT, T_new - T; atol = tolerance(ΔT, T))
            # the species of a state enter by their phase
            Δq = MS.Condensates1M{FT}(Δq_liq / 4, Δq_ice / 3, 3 * Δq_liq / 4, 2 * Δq_ice / 3)
            @test MS.phase_change_ΔT(heating, Δq) ≈ ΔT atol = tolerance(ΔT, T)
        end
    end

    @testset "latent heats, heat capacities and dq_sat/dT of the constraints ($FT)" begin
        T, q_tot, q_liq, q_ice = FT(268), FT(6e-3), FT(1e-3), FT(5e-4)
        energy = MS.PhaseChangeHeating(MS.FixedDensityEnergy(), tps, T, q_tot, q_liq, q_ice)
        enthalpy = MS.PhaseChangeHeating(MS.FixedPressureEnthalpy(), tps, T, q_tot, q_liq, q_ice)
        R_v = TD.Parameters.R_v(tps)
        @test enthalpy.L_vl == TD.latent_heat_vapor(tps, T) && enthalpy.L_vi == TD.latent_heat_sublim(tps, T)
        @test enthalpy.c == TD.cp_m(tps, q_tot, q_liq, q_ice) && energy.c == TD.cv_m(tps, q_tot, q_liq, q_ice)
        # the latent heats of the internal energies are those of the enthalpies minus R_v T
        @test energy.L_vl ≈ enthalpy.L_vl - R_v * T
        @test energy.L_vi ≈ enthalpy.L_vi - R_v * T
        @test energy.L_vi - energy.L_vl ≈ TD.latent_heat_fusion(tps, T)
        # the melting of the mass m cools by L_f m / c to first order, and `_melt_mass` inverts it
        m = FT(1e-4)
        for heating in (energy, enthalpy)
            @test MS._fusion_cooling(heating, m) ≈ -MS.phase_change_ΔT(heating, m, -m) rtol = FT(1e-3)
            @test MS._melt_mass(heating, MS._fusion_cooling(heating, m)) ≈ m
        end
        # dq_sat/dT at fixed density and at fixed pressure against differences of the saturation
        ρ = FT(0.9)
        h = FT === Float64 ? 1e-3 : 0.5f0
        L_v = TD.latent_heat_vapor(tps, T)
        q_sat = saturation_content_liquid(tps, T, ρ)
        at_density = (saturation_content_liquid(tps, T + h, ρ) - saturation_content_liquid(tps, T - h, ρ)) / 2h
        @test MS._dq_sat_dT(MS.FixedDensityEnergy(), q_sat, L_v, R_v, T) ≈ at_density rtol = FT(2e-3)
        # at fixed pressure, the density changes as 1/T
        at_pressure =
            (
                saturation_content_liquid(tps, T + h, ρ * T / (T + h)) -
                saturation_content_liquid(tps, T - h, ρ * T / (T - h))
            ) / 2h
        @test MS._dq_sat_dT(MS.FixedPressureEnthalpy(), q_sat, L_v, R_v, T) ≈ at_pressure rtol = FT(2e-3)
        @test at_pressure > at_density
    end

    @testset "bound on the temperature change ($FT)" begin
        heating = MS.PhaseChangeHeating(MS.FixedDensityEnergy(), tps, FT(280), FT(1e-2), FT(1e-3), FT(0))
        for Δq in (MS.Condensates1M{FT}(2e-3, 0, 0, 0), MS.Condensates1M{FT}(-8e-4, 0, -1e-4, 0)),
            ΔT_max in FT[0.01, 0.3]

            f = @inferred MS._heating_factor(heating, Δq, ΔT_max)
            @test 0 < f < 1
            @test abs(MS.phase_change_ΔT(heating, f * Δq)) ≈ ΔT_max
        end
        Δq = MS.Condensates1M{FT}(1e-5, 0, 0, 0)
        @test MS._heating_factor(heating, Δq, FT(1)) == 1
        @test MS._heating_factor(heating, Δq, FT(Inf)) == 1
        @test MS._heating_factor(heating, zero(Δq), FT(0)) == 1
    end
end

@testset "Phase-change thermodynamics" begin
    for FT in (Float64, Float32)
        test_phase_change_thermodynamics(FT)
    end
end
nothing
