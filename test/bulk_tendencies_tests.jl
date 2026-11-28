using Test

import ClimaParams as CP

import CloudMicrophysics as CM
import CloudMicrophysics.Parameters as CMP

"""
    stiff_prescribed_ice_params(FT)

`Microphysics1MParams` with `PrescribedIceNumber` and a dense prescribed ice number (5e8 m⁻³),
the value the stiff vapor <-> ice relaxation tests below were written for. Pinned here so the
tests do not depend on the ClimaParams default (1e5 m⁻³ since ClimaParams 1.1.12).
"""
function stiff_prescribed_ice_params(
    FT;
    max_latent_heating_rate = Inf,
    N_0 = 5.0e8,
    τ_liq = nothing,
    joint = true,
    T_snow = 273.15,
)
    override = Dict(
        "cloud_ice_sedimentation_number_concentration" => Dict("value" => N_0, "type" => "float"),
        # the solver tests probe the relaxation itself; the latent-heating limiter has its own tests
        "microphysics_max_latent_heating_rate" => Dict("value" => max_latent_heating_rate, "type" => "float"),
        "temperature_rain_collision_snow" => Dict("value" => T_snow, "type" => "float"),
    )
    τ_liq === nothing || (override["condensation_evaporation_timescale"] = Dict("value" => τ_liq, "type" => "float"))
    td = CP.create_toml_dict(FT; override_file = override)
    vapor_relaxation = joint ? CMP.JointVaporRelaxation() : CMP.PerProcessVaporRelaxation()
    return CMP.Microphysics1MParams(td; cloud_ice_formation = CMP.PrescribedIceNumber(), vapor_relaxation)
end

"""
1-moment parameters with the latent-heating limiter disabled, for the solver tests that compare
against unlimited references; the limiter has its own tests.
"""
function params_1m_no_limiter(FT)
    override = Dict("microphysics_max_latent_heating_rate" => Dict("value" => Inf, "type" => "float"))
    return CMP.Microphysics1MParams(CP.create_toml_dict(FT; override_file = override))
end
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.MicrophysicsNonEq as CMNonEq
import CloudMicrophysics.ThermodynamicsInterface as TDI
import ForwardDiff as FD

# Helper to compute q_tot that enforces saturation (S=0) over liquid
# This disables condensation/evaporation to isolate microphysical processes
function get_saturated_q_tot(tps, T::FT, ρ::FT, q_lcl::FT, q_icl::FT, q_rai::FT, q_sno::FT) where {FT}
    q_vap_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
    return q_vap_sat + q_lcl + q_icl + q_rai + q_sno
end

###
### 0M tendencies and derivatives tests
###

function test_bulk_microphysics_0m_tendencies(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics0MParams(FT)

    T_freeze = TDI.T_freeze(tps)

    @testset "BulkMicrophysicsTendencies 0M - Precipitation removal" begin
        T = T_freeze + FT(10)
        q_lcl = FT(2e-3)  # Above threshold
        q_icl = FT(0)

        dq_tot_dt = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics0Moment(),
            mp, tps, T, q_lcl, q_icl,
        )

        # Should be negative (removing condensate)
        @test dq_tot_dt < FT(0)
    end

    @testset "BulkMicrophysicsTendencies 0M - Below threshold" begin
        T = T_freeze + FT(10)
        q_lcl = FT(1e-6)  # Below threshold
        q_icl = FT(0)

        dq_tot_dt = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics0Moment(),
            mp, tps, T, q_lcl, q_icl,
        )

        # No precipitation when below threshold
        @test dq_tot_dt == FT(0)
    end

    @testset "BulkMicrophysicsTendencies 0M - Type stability" begin
        T = T_freeze + FT(5)
        q_lcl = FT(1e-3)
        q_icl = FT(5e-4)

        dq_tot_dt = @inferred BMT.bulk_microphysics_tendencies(
            BMT.Microphysics0Moment(),
            mp, tps, T, q_lcl, q_icl,
        )
        @test dq_tot_dt isa FT
    end

    @testset "BulkMicrophysicsTendencies 0M - S_0 precipitation removal" begin
        ρ = FT(1.2)
        T = T_freeze + FT(10)
        q_lcl = FT(2e-3)
        q_icl = FT(0)
        q_vap_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        dq_tot_dt = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics0Moment(),
            mp, tps, T, q_lcl, q_icl, q_vap_sat,
        )

        # Should be negative (removing condensate above S_0 * q_vap_sat)
        @test dq_tot_dt < FT(0)
    end

    @testset "BulkMicrophysicsTendencies 0M - S_0 below threshold" begin
        ρ = FT(1.2)
        T = T_freeze + FT(10)
        q_vap_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        # Condensate below S_0 * q_vap_sat
        q_lcl = FT(1e-8)
        q_icl = FT(0)

        dq_tot_dt = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics0Moment(),
            mp, tps, T, q_lcl, q_icl, q_vap_sat,
        )

        @test dq_tot_dt == FT(0)
    end

    @testset "BulkMicrophysicsTendencies 0M - S_0 type stability" begin
        ρ = FT(1.2)
        T = T_freeze + FT(5)
        q_lcl = FT(1e-3)
        q_icl = FT(5e-4)
        q_vap_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        dq_tot_dt = @inferred BMT.bulk_microphysics_tendencies(
            BMT.Microphysics0Moment(),
            mp, tps, T, q_lcl, q_icl, q_vap_sat,
        )
        @test dq_tot_dt isa FT
    end
end

###
### 1M tendencies and derivatives tests
###

function test_bulk_microphysics_1m_tendencies(FT)

    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)

    # Use unified parameter container
    mp = CMP.Microphysics1MParams(FT)

    # Extract individual parameters for direct testing
    liquid = mp.cloud.liquid
    ice = mp.cloud.ice
    rain = mp.precip.rain
    snow = mp.precip.snow
    E_lcl_sno = mp.process_params.cloud_liquid_snow_accretion.e
    aps = mp.air_properties
    vel = mp.terminal_velocity

    T_freeze = TDI.T_freeze(tps)

    @testset "BulkMicrophysicsTendencies - Ice to snow conversion" begin
        # In cold conditions with cloud ice above autoconversion threshold:
        # - snow should increase (autoconversion + accretion from ice)
        ρ = FT(1.2)
        T = T_freeze - FT(20)  # cold

        q_lcl = FT(0)
        q_icl = FT(1e-3)  # above threshold
        q_rai = FT(0)
        q_sno = FT(1e-4)
        q_tot = FT(0.012)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Snow increases from ice autoconversion and accretion
        @test tendencies.dq_sno_dt > FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Snow melting" begin
        # In warm conditions with snow:
        # - snow should melt to rain
        ρ = FT(1.2)
        T = T_freeze + FT(5)  # above freezing

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(1e-3)
        q_tot = FT(0.010)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Snow decreases due to melting (and sublimation)
        @test tendencies.dq_sno_dt < FT(0)
        # Rain increases from melted snow
        @test tendencies.dq_rai_dt > FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Finiteness checks" begin
        # Regression test: keep results constant when code changes
        ρ = FT(1.2)
        T = T_freeze - FT(5)
        q_tot = FT(0.015)
        q_lcl = FT(5e-4)
        q_icl = FT(5e-4)
        q_rai = FT(5e-4)
        q_sno = FT(5e-4)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Test that all tendencies are finite and well-defined
        @test isfinite(tendencies.dq_lcl_dt)
        @test isfinite(tendencies.dq_icl_dt)
        @test isfinite(tendencies.dq_rai_dt)
        @test isfinite(tendencies.dq_sno_dt)
    end

    @testset "BulkMicrophysicsTendencies - Autoconversion component" begin
        # Verify that autoconversion contributes to rain tendency
        ρ = FT(1.2)
        T = T_freeze + FT(10)  # warm, no ice processes
        q_tot = FT(0.015)
        q_lcl = FT(2e-3)  # large cloud liquid, above autoconversion threshold
        q_icl = FT(0)
        q_rai = FT(0)  # no rain yet
        q_sno = FT(0)

        # Call fused function
        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Compute autoconversion separately using the same option-dispatched function
        micro_acnv = (; q_tot, q_lcl, q_icl, q_rai, q_sno)
        thermo_acnv = (; ρ, T, w = FT(0))
        S_acnv_lcl = CM1.conv_q_lcl_to_q_rai(mp.processes.rain_autoconversion, mp, tps, micro_acnv, thermo_acnv)

        # Rain tendency should be positive and include autoconversion
        @test tendencies.dq_rai_dt > FT(0)
        # Autoconversion should be a major component of rain formation
        # (in the absence of rain, there's no accretion, so it should be close)
        @test abs(tendencies.dq_rai_dt - S_acnv_lcl) / S_acnv_lcl < FT(0.1)
    end

    @testset "BulkMicrophysicsTendencies - Autoconversion component (PrescribedNd)" begin
        # Same check as above but using the variable-timescale 2M autoconversion option
        # (PrescribedNd), which uses the prescribed {τ,α,Nc}.
        mp_2m = CMP.Microphysics1MParams(FT;
            rain_autoconversion = CMP.PrescribedNd(),
        )

        ρ = FT(1.2)
        T = T_freeze + FT(10)  # warm, no ice processes
        q_tot = FT(0.015)
        q_lcl = FT(2e-3)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(0)

        tendencies_2m = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp_2m, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Compute autoconversion separately using the option-dispatched function
        micro_acnv = (; q_tot, q_lcl, q_icl, q_rai, q_sno)
        thermo_acnv = (; ρ, T, w = FT(0))
        S_acnv_2m = CM1.conv_q_lcl_to_q_rai(mp_2m.processes.rain_autoconversion, mp_2m, tps, micro_acnv, thermo_acnv)

        # Rain tendency should be positive and dominated by autoconversion
        @test tendencies_2m.dq_rai_dt > FT(0)
        @test abs(tendencies_2m.dq_rai_dt - S_acnv_2m) / S_acnv_2m < FT(0.1)
    end

    @testset "BulkMicrophysicsTendencies - KK2000 autoconversion and accretion" begin
        # Khairoutdinov and Kogan (2000) warm-rain collision rates with a prescribed droplet
        # number as 1-moment options. In a warm, liquid-saturated state (no condensation, no
        # rain evaporation, no ice) the instantaneous rain tendency is their sum.
        mp_kk = CMP.Microphysics1MParams(FT;
            rain_autoconversion = CMP.KK2000Autoconversion(),
            cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
        )
        ρ = FT(1.2)
        T = T_freeze + FT(10)
        q_lcl = FT(2e-3)
        q_icl = FT(0)
        q_rai = FT(2e-4)
        q_sno = FT(0)
        # total water includes the precipitation species (q_vap = q_tot - q_lcl - q_icl - q_rai - q_sno)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_tot = q_sat + q_lcl + q_icl + q_rai + q_sno
        micro = (; q_tot, q_lcl, q_icl, q_rai, q_sno)
        thermo = (; ρ, T, w = FT(0))
        S_acnv = CM1.conv_q_lcl_to_q_rai(mp_kk.processes.rain_autoconversion, mp_kk, tps, micro, thermo)
        S_accr = CM1.accretion(mp_kk.processes.cloud_liquid_rain_accretion, mp_kk, tps, micro, thermo)
        @test S_acnv > 0 && S_accr > 0

        tend = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp_kk, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )
        @test tend.dq_rai_dt ≈ S_acnv + S_accr rtol = FT(1e-3)
        @test tend.dq_lcl_dt ≈ -(S_acnv + S_accr) rtol = FT(1e-3)
    end

    @testset "BulkMicrophysicsTendencies - Subsaturated evaporation" begin
        # Test rain evaporation in subsaturated conditions
        ρ = FT(1.2)
        T = T_freeze + FT(15)  # warm
        # Use density-based saturation specific humidity
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(1e-3)  # rain present
        q_sno = FT(0)
        q_vap = FT(0.5) * q_sat  # subsaturated
        q_tot = q_vap + q_lcl + q_icl + q_rai + q_sno

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Rain should decrease due to evaporation
        @test tendencies.dq_rai_dt < FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Edge cases" begin
        # Test with very small values
        ρ = FT(1.2)
        T = T_freeze - FT(10)
        q_tot = FT(0.01)
        q_lcl = FT(1e-10)
        q_icl = FT(1e-10)
        q_rai = FT(1e-10)
        q_sno = FT(1e-10)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        @test isfinite(tendencies.dq_lcl_dt)
        @test isfinite(tendencies.dq_icl_dt)
        @test isfinite(tendencies.dq_rai_dt)
        @test isfinite(tendencies.dq_sno_dt)
    end

    @testset "BulkMicrophysicsTendencies - Cold riming (lcl + sno → sno)" begin
        # Cold conditions: cloud liquid accreting onto snow should form more snow (riming)
        ρ = FT(1.2)
        T = T_freeze - FT(10)  # well below freezing
        q_lcl = FT(5e-4)  # cloud liquid present
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(1e-3)  # snow present for accretion
        q_tot = FT(0.012)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Verify accretion is happening by checking snow growth
        # (cloud liquid tendency may be positive overall due to condensation)
        S_accr = CM1.accretion(liquid, snow, vel.snow, E_lcl_sno, q_lcl, q_sno, ρ)
        @test S_accr > FT(0)  # Accretion is occurring

        # Snow should increase (riming + deposition)
        @test tendencies.dq_sno_dt > FT(0)
        # No rain formation in cold conditions (approximately zero, allowing for numerical noise)
        @test abs(tendencies.dq_rai_dt) < FT(1e-6)
    end

    @testset "BulkMicrophysicsTendencies - Warm shedding (lcl + sno → rai + melt)" begin
        # Warm conditions: cloud liquid + snow → rain, plus additional snow melt
        ρ = FT(1.2)
        T = T_freeze + FT(5)  # above freezing
        q_lcl = FT(5e-4)  # cloud liquid present
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(1e-3)  # snow present
        q_tot = FT(0.015)  # close to saturation

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Verify accretion is happening
        S_accr = CM1.accretion(liquid, snow, vel.snow, E_lcl_sno, q_lcl, q_sno, ρ)
        @test S_accr > FT(0)  # Accretion is occurring

        # Rain should increase (from accretion + snow melt)
        @test tendencies.dq_rai_dt > FT(0)
        # Snow should decrease (melting + sublimation in subsaturated conditions)
        @test tendencies.dq_sno_dt < FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Cold rain-snow collision (rai + sno → sno)" begin
        # Cold conditions: rain + snow collisions should form snow
        ρ = FT(1.2)
        T = T_freeze - FT(5)  # below freezing
        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(5e-4)  # rain present
        q_sno = FT(5e-4)  # snow present
        q_tot = FT(0.012)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Rain should decrease (freezing onto snow)
        @test tendencies.dq_rai_dt < FT(0)
        # Snow should increase
        @test tendencies.dq_sno_dt > FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Warm rain-snow collision (sno + rai → rai)" begin
        # Warm conditions: snow + rain collisions should form rain
        ρ = FT(1.2)
        T = T_freeze + FT(3)  # just above freezing
        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(5e-4)  # rain present
        q_sno = FT(5e-4)  # snow present
        q_tot = FT(0.015)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Snow should decrease (melting from collision + thermal melt)
        @test tendencies.dq_sno_dt < FT(0)
        # Rain should increase
        @test tendencies.dq_rai_dt > FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Snow deposition (supersaturated, cold)" begin
        # Cold, supersaturated conditions: snow should grow by vapor deposition
        ρ = FT(1.2)
        T = T_freeze - FT(15)  # cold
        q_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(1e-4)  # small amount of snow
        q_vap = FT(1.2) * q_sat_ice  # supersaturated over ice
        q_tot = q_vap + q_lcl + q_icl + q_rai + q_sno

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Snow should increase from deposition (conv_q_sno_to_q_vap returns positive for S > 0)
        @test tendencies.dq_sno_dt > FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Ice deposition suppressed above freezing" begin
        # Above freezing: ice deposition should be suppressed even if supersaturated over ice
        ρ = FT(1.2)
        T = T_freeze + FT(2)  # slightly above freezing
        q_lcl = FT(0)
        q_icl = FT(1e-4)  # small ice present
        q_rai = FT(0)
        q_sno = FT(0)
        q_tot = FT(0.015)  # plenty of vapor

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Ice tendency should be negative or zero (sublimation, not deposition)
        # because deposition is suppressed above freezing
        @test tendencies.dq_icl_dt <= FT(0)
    end

    @testset "BulkMicrophysicsTendencies - Extreme conditions" begin
        # Test at extreme but physical atmospheric conditions

        # Very cold (cirrus cloud, ~10km altitude)
        ρ_cold = FT(0.4)
        T_cold = T_freeze - FT(53)  # Very cold
        q_tot_cold = FT(0.0005)
        q_icl_cold = FT(1e-5)
        q_sno_cold = FT(1e-5)

        tendencies_cold = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ_cold, T_cold, FT(0), q_tot_cold, FT(0), q_icl_cold, FT(0), q_sno_cold,
        )
        @test isfinite(tendencies_cold.dq_icl_dt)
        @test isfinite(tendencies_cold.dq_sno_dt)

        # Warm, dense (tropical boundary layer)
        ρ_warm = FT(1.15)
        T_warm = FT(303)  # 30°C
        q_tot_warm = FT(0.020)
        q_lcl_warm = FT(1e-3)
        q_rai_warm = FT(5e-4)

        tendencies_warm = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ_warm, T_warm, FT(0), q_tot_warm, q_lcl_warm, FT(0), q_rai_warm, FT(0),
        )
        @test isfinite(tendencies_warm.dq_lcl_dt)
        @test isfinite(tendencies_warm.dq_rai_dt)
        # No ice/snow tendencies in warm conditions without ice/snow
        @test tendencies_warm.dq_icl_dt == FT(0) || isfinite(tendencies_warm.dq_icl_dt)
        @test tendencies_warm.dq_sno_dt == FT(0)
    end

    #####
    ##### Quantitative Physics Tests (GPU safety and conservation)
    #####

    @testset "Type stability (@inferred) for GPU safety" begin
        # For GPU: ensure the compiler can infer the return type
        ρ = FT(1.2)
        T = T_freeze + FT(7)
        q_tot = FT(0.01)
        q_lcl = FT(1e-4)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(0)

        # @inferred will throw if return type cannot be inferred
        tendencies = @inferred BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )
        @test tendencies isa NamedTuple{(:dq_lcl_dt, :dq_icl_dt, :dq_rai_dt, :dq_sno_dt), NTuple{4, FT}}
    end

    @testset "Conservation: warm autoconversion at saturation" begin
        # At exact saturation (S=0), condensation is zero
        # Only lcl → rai processes should be active
        # Mass lost by cloud must equal mass gained by rain
        T = T_freeze + FT(17)  # Warm, no ice processes
        ρ = FT(1.0)
        q_lcl = FT(2e-3)  # Above autoconversion threshold
        q_rai = FT(5e-4)  # Rain present for accretion
        q_icl = FT(0)
        q_sno = FT(0)
        q_tot = get_saturated_q_tot(tps, T, ρ, q_lcl, q_icl, q_rai, q_sno)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Mass conservation: lcl + rai should sum to zero (autoconversion + accretion)
        # Using sqrt(eps) tolerance for floating-point associativity
        @test tendencies.dq_lcl_dt + tendencies.dq_rai_dt ≈ FT(0) atol = sqrt(eps(FT))
        # Cloud liquid should decrease
        @test tendencies.dq_lcl_dt < FT(0)
        # Rain should increase
        @test tendencies.dq_rai_dt > FT(0)
    end

    @testset "Conservation: pure snow melting at saturation" begin
        # For pure snow melting, we need ice saturation to disable sublimation
        # (snow equilibrates with ice saturation, not liquid)
        # Only sno → rai melting should be active
        T = T_freeze + FT(5)  # 5K above freezing
        ρ = FT(1.0)
        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(1e-3)
        # Use ice saturation to zero out snow sublimation
        q_vap_sat = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_tot = q_vap_sat + q_lcl + q_icl + q_rai + q_sno

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # Mass conservation: sno + rai should sum to approximately zero (pure melting)
        # Allow small tolerance for numerical precision
        @test tendencies.dq_sno_dt + tendencies.dq_rai_dt ≈ FT(0) atol = FT(1e-10)
        # Snow should decrease
        @test tendencies.dq_sno_dt < FT(0)
        # Rain should increase
        @test tendencies.dq_rai_dt > FT(0)
    end

    @testset "Physics: Warm Shedding Thermodynamics (α factor)" begin
        # Verify the accretion-induced snow melt follows the thermodynamic formula:
        # dq_sno_dt = -S_accr_melt - S_melt + S_subl
        # where S_accr_melt = S_accr * α, α = cv_l / L_f * (T - T_freeze)

        T = T_freeze + FT(5) # 5K above freezing
        ρ = FT(1.0)
        q_lcl = FT(1e-3)
        q_sno = FT(1e-3)
        q_tot = FT(0.015)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, FT(0), FT(0), q_sno,
        )

        # Calculate individual components
        S_accr = CM1.accretion(liquid, snow, vel.snow, E_lcl_sno, q_lcl, q_sno, ρ)
        micro_s = (; q_tot, q_lcl, q_icl = FT(0), q_rai = FT(0), q_sno)
        thermo_s = (; ρ, T)
        S_melt = CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, micro_s, thermo_s)
        S_subl = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, micro_s, thermo_s)

        # Calculate α
        T_frz = TDI.T_freeze(tps)
        cv_l = TDI.cv_l(tps)
        L_f = TDI.Lf(tps, T)
        α = cv_l / L_f * (T - T_frz)

        # Expected snow tendency: -S_accr*α - S_melt + S_subl
        expected_sno_dt = -S_accr * α - S_melt + S_subl

        # Test that the formula is exact
        @test tendencies.dq_sno_dt ≈ expected_sno_dt atol = 10 * eps(FT)

        # And verify α is in the expected range (physically sensible)
        # For 5K above freezing: α ≈ 0.06 (cv_l ≈ 4200 J/kg/K, L_f ≈ 334000 J/kg)
        @test α > FT(0)
        @test α < FT(0.1)
    end

    @testset "Sanity: no precipitation generation from nothing" begin
        # If all precipitation = 0, precipitation tendencies must be zero
        # regardless of vapor content
        # (cloud condensation can occur if q_vap > q_sat, but that's not precipitation)
        T = T_freeze + FT(7)
        ρ = FT(1.0)
        q_tot = FT(0.01)  # Some vapor available
        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(0)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # No precipitation can form without cloud condensate first
        @test tendencies.dq_rai_dt == FT(0)
        @test tendencies.dq_sno_dt == FT(0)
        # Cloud tendencies can be non-zero due to condensation/deposition
        @test !isnan(tendencies.dq_lcl_dt)
        @test !isnan(tendencies.dq_icl_dt)
    end

end

function test_linearized_bulk_microphysics_1m_tendencies(FT)

    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = params_1m_no_limiter(FT)
    T_freeze = TDI.T_freeze(tps)

    @testset "LinearizedAverage - stale call shape without w throws" begin
        mp_stale = CMP.Microphysics1MParams(FT)
        ρ = FT(1.2)
        T = FT(280)
        q_tot = FT(1e-3)
        q_lcl = FT(2e-4)
        Δt = FT(60)
        # pre-#770 argument order (no w): Δt would receive an Integer -> must not run with shifted arguments
        @test_throws MethodError BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(), mp_stale, tps,
            ρ, T, q_tot, q_lcl, FT(0), FT(0), FT(0), Δt, 3,
        )
    end

    @testset "donor_linearization (via _microphysics_source_terms) - Finiteness checks" begin
        ρ = FT(1.2)
        T = T_freeze - FT(5)
        q_tot = FT(0.015)
        q_lcl = FT(5e-4)
        q_icl = FT(5e-4)
        q_rai = FT(5e-4)
        q_sno = FT(5e-4)

        q_min = TDI.TD.Parameters.q_min(tps)

        src = BMT._microphysics_source_terms(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        lin = BMT.donor_linearization(src, BMT.Condensates1M(q_lcl, q_icl, q_rai, q_sno), q_min, FT(60))

        @test all(isfinite, lin.M)
        @test all(isfinite, lin.e)
    end

    @testset "donor_linearization (via _microphysics_source_terms) - Type stability (@inferred)" begin
        ρ = FT(1.2)
        T = T_freeze + FT(7)
        q_tot = FT(0.01)
        q_lcl = FT(1e-4)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(0)

        q_min = TDI.TD.Parameters.q_min(tps)

        src = @inferred BMT._microphysics_source_terms(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        lin = @inferred BMT.donor_linearization(src, BMT.Condensates1M(q_lcl, q_icl, q_rai, q_sno), q_min, FT(60))

        @test lin isa BMT.LinearizedTendency
    end

    @testset "donor_linearization (via _microphysics_source_terms) - Warm rain-only structure" begin
        # Warm rain-only case: only rain evaporation contributes, as a decay of rain
        ρ = FT(1.2)
        T = T_freeze + FT(15)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(1e-3)
        q_sno = FT(0)
        q_vap = FT(0.5) * q_sat
        q_tot = q_vap + q_rai

        q_min = TDI.TD.Parameters.q_min(tps)

        src = BMT._microphysics_source_terms(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        lin = BMT.donor_linearization(src, BMT.Condensates1M(q_lcl, q_icl, q_rai, q_sno), q_min, FT(60))

        @test lin[:q_rai, :q_rai] <= FT(0)
        lin[:q_rai, :q_rai] = 0
        @test all(iszero, lin.M)
        @test all(iszero, lin.e)
    end

    @testset "donor_linearization (via _microphysics_source_terms) - Warm pure snow melt structure" begin
        # Warm snow-only case: snow melts to rain
        ρ = FT(1.2)
        T = T_freeze + FT(5)

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(1e-3)
        q_vap_sat = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_tot = q_vap_sat + q_sno

        q_min = TDI.TD.Parameters.q_min(tps)

        src = BMT._microphysics_source_terms(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        lin = BMT.donor_linearization(src, BMT.Condensates1M(q_lcl, q_icl, q_rai, q_sno), q_min, FT(60))

        @test lin[:q_rai, :q_sno] > FT(0)
        @test lin[:q_sno, :q_sno] < FT(0)
        lin[:q_rai, :q_sno] = lin[:q_sno, :q_sno] = 0
        @test all(iszero, lin.M)
    end

    @testset "_relaxation_transfer limits" begin
        S, Δt = FT(2e-6), FT(60)
        # disabled process: τ = Inf with S = 0 gives exactly zero, not 0 ⋅ Inf
        @test BMT._relaxation_transfer(FT(0), FT(Inf), Δt) == FT(0)
        @test BMT._relaxation_transfer(S, FT(Inf), Δt) ≈ S * Δt rtol = FT(1e-5)
        # Δt ≪ τ: the instantaneous rate is recovered
        @test BMT._relaxation_transfer(S, FT(1e6), Δt) ≈ S * Δt rtol = FT(1e-4)
        # intermediate: exact exponential relaxation
        @test BMT._relaxation_transfer(S, FT(300), Δt) ≈ S * FT(300) * (1 - exp(FT(-0.2)))
        # Δt ≫ τ: saturates at the equilibrium amount S τ
        @test BMT._relaxation_transfer(S, FT(1), Δt) ≈ S * FT(1) rtol = FT(1e-6)
        # odd in S; type-stable
        @test BMT._relaxation_transfer(-S, FT(300), Δt) == -BMT._relaxation_transfer(S, FT(300), Δt)
        @test BMT._relaxation_transfer(S, FT(Inf), Δt) isa FT
    end

    @testset "LinearizedAverage - stiff sublimation with competing sinks: closes the deficit, q ≥ 0, no overshoot" begin
        # A 10 % subsaturated ice cloud, ice above the autoconversion threshold, snow present:
        # with N_0 = 5e8 m⁻³ the sublimation timescale is ~2 s against a 60 s substep. The
        # implicit sink must remove about the vapor deficit (not all the ice, as the plain
        # S/q decay does, which then overshoots to ~13 % supersaturation) while the other
        # sinks act, and the ice must stay non-negative.
        mp_presc = stiff_prescribed_ice_params(FT)
        Ls = TDI.TD.Parameters.LH_s0(tps)
        cp = TDI.TD.Parameters.cp_d(tps)
        Δt = FT(60)
        ρ = FT(0.7)
        T = FT(255)
        q_icl = FT(3e-4)
        q_sno = FT(2e-4)
        q_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_tot = FT(0.9) * q_sat_ice + q_icl + q_sno
        r = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            mp_presc, tps, ρ, T, FT(0), q_tot, FT(0), q_icl, FT(0), q_sno, Δt, 1,
        )
        q_icl_new = q_icl + r.dq_icl_dt * Δt
        q_sno_new = q_sno + r.dq_sno_dt * Δt
        T_new = T + Ls / cp * (r.dq_icl_dt + r.dq_sno_dt) * Δt
        q_v_new = q_tot - q_icl_new - q_sno_new - (r.dq_lcl_dt + r.dq_rai_dt) * Δt
        RHi_new = q_v_new / TDI.saturation_vapor_specific_content_over_ice(tps, T_new, ρ)
        @test all(isfinite, (q_icl_new, q_sno_new, T_new))
        @test q_icl_new >= FT(0)
        @test q_icl_new < q_icl
        @test RHi_new >= FT(0.9)
        # cloud-ice sublimation closes the deficit exactly; the small excess over
        # saturation comes from snow sublimation (constant-rate, pre-existing treatment).
        # A plain S/q decay of the cloud ice gives RHi_new ≈ 1.13 here.
        @test RHi_new <= FT(1.05)
        # deficit larger than the condensate: coefficients finite, ice non-negative
        q_tot2 = FT(0.4) * q_sat_ice + FT(5e-5)
        r2 = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            mp_presc, tps, ρ, T, FT(0), q_tot2, FT(0), FT(5e-5), FT(0), FT(0), Δt, 1,
        )
        @test isfinite(r2.dq_icl_dt)
        @test FT(5e-5) + r2.dq_icl_dt * Δt >= FT(0)
    end

    @testset "LinearizedAverage - TemperatureDependentIceNumber: slow deposition in mixed-phase conditions" begin
        # With N_ice(T) ~ 8e2 m⁻³ at -10 °C the deposition timescale is hours, so a
        # liquid-saturated supercooled cloud loses only a small fraction of its liquid per
        # step; with the constant N_0 = 5e8 m⁻³ the vapor excess over ice saturation is
        # deposited within the step and the liquid evaporates toward it (WBF glaciation).
        # The net cloud-ice tendency is not tested: with deposition this slow, the ice sinks
        # (autoconversion to snow) dominate it.
        opt = CMP.TemperatureDependentIceNumber()
        mp_fit = CMP.Microphysics1MParams(FT; cloud_ice_formation = opt)
        mp_presc = stiff_prescribed_ice_params(FT)
        @test mp_fit.process_params.cloud_ice_formation isa CMP.IceNumberTemperatureFit
        Δt = FT(180)
        ρ = FT(0.8)
        T = FT(263)
        q_lcl = FT(2e-4)
        q_icl = FT(1e-5)
        q_sat_liq = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_tot = q_sat_liq + q_lcl + q_icl   # liquid-saturated, hence supersaturated over ice
        micro = (; q_tot, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0))
        thermo = (; ρ, T)
        τ = CMNonEq.τ_vap_to_q_icl(opt, mp_fit, tps, micro, thermo)
        @test FT(3600) < τ < FT(48 * 3600)
        # instantaneous deposition rates
        S_dep = CMNonEq.conv_q_vap_to_q_icl(opt, mp_fit, tps, micro, thermo)
        S_dep_presc = CMNonEq.conv_q_vap_to_q_icl(CMP.PrescribedIceNumber(), mp_presc, tps, micro, thermo)
        @test S_dep > FT(0)
        @test S_dep * Δt < FT(0.05) * q_lcl      # a few percent of the liquid mass per step at most
        @test S_dep_presc > FT(100) * S_dep      # the constant N_0 deposits orders of magnitude faster
        # coupled substep solver: finite tendencies, liquid survives the step
        r = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            mp_fit, tps, ρ, T, FT(0), q_tot, q_lcl, q_icl, FT(0), FT(0), Δt, 3,
        )
        @test all(isfinite, (r.dq_lcl_dt, r.dq_icl_dt, r.dq_rai_dt, r.dq_sno_dt))
        q_lcl_new = q_lcl + r.dq_lcl_dt * Δt
        @test q_lcl_new > FT(0.9) * q_lcl
        # the same state with the default N_0 = 5e8 m⁻³ loses much more liquid in one step
        r_presc = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            mp_presc, tps, ρ, T, FT(0), q_tot, q_lcl, q_icl, FT(0), FT(0), Δt, 3,
        )
        q_lcl_new_presc = q_lcl + r_presc.dq_lcl_dt * Δt
        @test q_lcl_new_presc < q_lcl_new
        @test q_lcl - q_lcl_new_presc > FT(10) * max(q_lcl - q_lcl_new, FT(0))
    end

    @testset "LinearizedAverage - TemperatureDependentIceNumber: deposition temperature limits" begin
        # between T_vap_nuc and T_dep_max no cloud ice forms in ice-supersaturated air without cloud liquid
        limits = Dict(
            "temperature_cloud_ice_deposition_max" => Dict("value" => 268.15, "type" => "float"),
            "temperature_cloud_ice_vapor_nucleation" => Dict("value" => 248.15, "type" => "float"),
        )
        opt = CMP.TemperatureDependentIceNumber()
        mp_lim = CMP.Microphysics1MParams(CP.create_toml_dict(FT; override_file = limits); cloud_ice_formation = opt)
        mp_fit = CMP.Microphysics1MParams(FT; cloud_ice_formation = opt)
        ρ = FT(0.7)
        T = FT(260)
        q_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_sat_liq = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        dq_icl_dt(mp_, q_tot, q_lcl) = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            mp_, tps, ρ, T, FT(0), q_tot, q_lcl, FT(0), FT(0), FT(0), FT(180), 3,
        ).dq_icl_dt
        q_tot_dry = FT(1.05) * q_sat_ice
        @test dq_icl_dt(mp_lim, q_tot_dry, FT(0)) == FT(0)
        @test dq_icl_dt(mp_fit, q_tot_dry, FT(0)) > FT(0)
        q_lcl = FT(1e-4)
        @test dq_icl_dt(mp_lim, q_sat_liq + q_lcl, q_lcl) == dq_icl_dt(mp_fit, q_sat_liq + q_lcl, q_lcl)
        # above T_dep_max, liquid evaporating in ice-subsaturated air lifts the vapor past ice saturation
        # within the substep; without the limits cloud ice grows from it, with them it does not
        # (autoconversion to snow and liquid freezing off, so the vapor transfer is the cloud ice tendency)
        T_warm = FT(270)
        q_sat_ice_warm = TDI.saturation_vapor_specific_content_over_ice(tps, T_warm, ρ)
        q_icl = FT(1e-5)
        dq_icl_dt_warm(td) = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            CMP.Microphysics1MParams(
                td; cloud_ice_formation = opt, snow_autoconversion = nothing, cloud_liquid_freezing = nothing,
            ),
            tps, ρ, T_warm,
            FT(0),
            FT(0.99) * q_sat_ice_warm + q_lcl + q_icl, q_lcl, q_icl, FT(0), FT(0), FT(180), 1,
        ).dq_icl_dt
        @test dq_icl_dt_warm(CP.create_toml_dict(FT)) > FT(0)
        @test dq_icl_dt_warm(CP.create_toml_dict(FT; override_file = limits)) <= FT(0)
    end

    @testset "LinearizedAverage - stiff vapor↔ice relaxation (PrescribedIceNumber) does not cross saturation" begin
        # With the default N_0 = 5e8 m⁻³ the deposition/sublimation timescale is 1-7 s,
        # far below a 60 s substep. Using the time-averaged relaxation over the substep must
        # bring the parcel toward ice saturation without crossing it; treating the
        # instantaneous rate as a constant source produced a period-2
        # deposition/sublimation flip-flop with ±1 K temperature swings in supercooled clouds.
        mp_presc = stiff_prescribed_ice_params(FT)
        Lv = TDI.TD.Parameters.LH_v0(tps)
        Ls = TDI.TD.Parameters.LH_s0(tps)
        cp = TDI.TD.Parameters.cp_d(tps)
        Δt = FT(60)
        ρ = FT(0.79)
        cases = (
            (FT(265), FT(1.10), FT(0), FT(0)),        # deposition leg, no liquid
            (FT(265), FT(0.90), FT(0), FT(3e-4)),     # sublimation leg, plenty of ice
            (FT(250), FT(1.15), FT(2e-4), FT(1e-6)),  # mixed phase (liquid evaporates while ice grows)
        )
        for (T, RHi, q_lcl, q_icl) in cases
            q_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
            q_tot = RHi * q_sat_ice + q_lcl + q_icl
            τ = CMNonEq.τ_relax(mp_presc.cloud.ice, mp_presc.air_properties, q_icl, ρ)
            @test Δt / τ > FT(5)  # the regime under test is genuinely stiff
            r = BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
                mp_presc, tps, ρ, T, FT(0), q_tot, q_lcl, q_icl, FT(0), FT(0), Δt, 1,
            )
            q_lcl_new = q_lcl + r.dq_lcl_dt * Δt
            q_icl_new = q_icl + r.dq_icl_dt * Δt
            q_rai_new = r.dq_rai_dt * Δt
            q_sno_new = r.dq_sno_dt * Δt
            T_new = T + (Lv / cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls / cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
            q_v_new = q_tot - q_lcl_new - q_icl_new - q_rai_new - q_sno_new
            RHi_new = q_v_new / TDI.saturation_vapor_specific_content_over_ice(tps, T_new, ρ)
            @test all(isfinite, (q_lcl_new, q_icl_new, q_rai_new, q_sno_new, T_new))
            @test q_icl_new >= FT(0)
            @test q_lcl_new >= FT(0)
            # The parcel must approach ice saturation from its initial side and not
            # cross it (2% tolerance for the first-order Γ linearization of the
            # latent-heat feedback). Other processes (e.g. ice → snow autoconversion
            # in the sublimation leg) may legitimately stop it short of saturation.
            if RHi > 1
                @test RHi_new >= FT(0.97)  # one 60 s substep ends within 3 % of ice saturation (the saturation difference is held at its start value)
                q_lcl == 0 && @test RHi_new <= RHi
            else
                @test RHi_new <= FT(1.02)
                @test RHi_new >= RHi
            end
            # production substepping (3 substeps) converges onto ice saturation within 1 %
            r3 = BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
                mp_presc, tps, ρ, T, FT(0), q_tot, q_lcl, q_icl, FT(0), FT(0), Δt, 3,
            )
            T3 = T + (Lv / cp * (r3.dq_lcl_dt + r3.dq_rai_dt) + Ls / cp * (r3.dq_icl_dt + r3.dq_sno_dt)) * Δt
            q_v3 =
                q_tot - (q_lcl + r3.dq_lcl_dt * Δt) - (q_icl + r3.dq_icl_dt * Δt) - r3.dq_rai_dt * Δt -
                r3.dq_sno_dt * Δt
            @test isapprox(q_v3 / TDI.saturation_vapor_specific_content_over_ice(tps, T3, ρ), FT(1); atol = FT(0.01))
        end
    end

    @testset "_linearized_implicit_step - Finiteness checks" begin
        ρ = FT(1.2)
        T = T_freeze - FT(5)
        q_tot = FT(0.015)
        q_lcl = FT(5e-4)
        q_icl = FT(5e-4)
        q_rai = FT(5e-4)
        q_sno = FT(5e-4)
        Δt = FT(10)

        tendencies = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        @test isfinite(tendencies.dq_lcl_dt)
        @test isfinite(tendencies.dq_icl_dt)
        @test isfinite(tendencies.dq_rai_dt)
        @test isfinite(tendencies.dq_sno_dt)
    end

    @testset "_linearized_implicit_step - Type stability (@inferred)" begin
        ρ = FT(1.2)
        T = T_freeze + FT(7)
        q_tot = FT(0.01)
        q_lcl = FT(1e-4)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(0)
        Δt = FT(1)

        tendencies = @inferred BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        @test tendencies isa NamedTuple{(:dq_lcl_dt, :dq_icl_dt, :dq_rai_dt, :dq_sno_dt), NTuple{4, FT}}
    end

    @testset "_linearized_implicit_step - rain evaporation damping vs dt" begin
        ρ = FT(1.2)
        T = T_freeze + FT(15)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(1e-3)
        q_sno = FT(0)
        q_vap = FT(0.5) * q_sat
        q_tot = q_vap + q_rai

        dts = FT[1, 5, 10, 50, 100]
        rates = similar(dts)

        for i in eachindex(dts)
            tendencies = BMT._linearized_implicit_step(
                BMT.Microphysics1Moment(),
                mp, tps,
                ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, dts[i],
            )
            rates[i] = tendencies.dq_rai_dt
        end

        @test all(isfinite, rates)
        @test all(r -> r < 0, rates)
        @test all(abs(rates[i + 1]) <= abs(rates[i]) for i in 1:(length(rates) - 1))
    end

    @testset "_linearized_implicit_step - Matches solved linear system" begin
        ρ = FT(1.1)
        T = T_freeze + FT(4)
        q_lcl = FT(4e-4)
        q_icl = FT(2e-4)
        q_rai = FT(3e-4)
        q_sno = FT(6e-4)
        q_tot = FT(0.014)
        Δt = FT(7)

        q_min = TDI.TD.Parameters.q_min(tps)

        src = BMT._microphysics_source_terms(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        # the step enters the four vapor-driven phase changes through their joint transfers
        jv = BMT._joint_vapor_transfers(src, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt)
        terms = merge(
            src,
            (;
                S_phase_change_vap_lcl = BMT.JointVaporTransfer(:q_lcl, jv.Δq_lcl),
                S_phase_change_vap_icl = BMT.JointVaporTransfer(:q_icl, jv.Δq_icl),
                S_phase_change_vap_rai = BMT.JointVaporTransfer(:q_rai, jv.Δq_rai),
                S_phase_change_vap_sno = BMT.JointVaporTransfer(:q_sno, jv.Δq_sno),
            ),
        )
        lin = BMT.donor_linearization(terms, BMT.Condensates1M(q_lcl, q_icl, q_rai, q_sno), q_min, Δt)

        tendencies = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        invΔt = one(FT) / Δt

        q_lcl_new = q_lcl + Δt * tendencies.dq_lcl_dt
        q_icl_new = q_icl + Δt * tendencies.dq_icl_dt
        q_rai_new = q_rai + Δt * tendencies.dq_rai_dt
        q_sno_new = q_sno + Δt * tendencies.dq_sno_dt

        @test (q_lcl_new - q_lcl) * invΔt ≈
              lin[:q_lcl, :q_lcl] * q_lcl_new + lin[:q_lcl, :q_icl] * q_icl_new + lin[:q_lcl] atol = FT(100) * eps(FT)
        @test (q_icl_new - q_icl) * invΔt ≈ lin[:q_icl, :q_icl] * q_icl_new + lin[:q_icl] atol = FT(100) * eps(FT)
        @test (q_rai_new - q_rai) * invΔt ≈
              lin[:q_rai, :q_lcl] * q_lcl_new + lin[:q_rai, :q_icl] * q_icl_new + lin[:q_rai, :q_rai] * q_rai_new +
              lin[:q_rai, :q_sno] * q_sno_new atol = FT(100) * eps(FT)
        @test (q_sno_new - q_sno) * invΔt ≈
              lin[:q_sno, :q_lcl] * q_lcl_new + lin[:q_sno, :q_icl] * q_icl_new + lin[:q_sno, :q_rai] * q_rai_new +
              lin[:q_sno, :q_sno] * q_sno_new + lin[:q_sno] atol =
            FT(100) * eps(FT)
    end

    @testset "_linearized_implicit_step - Small Δt agrees with instantaneous tendency for rain evaporation" begin
        # In this simple case the model is essentially dq_rai/dt = M33 * q_rai,
        # so the averaged implicit tendency should approach the instantaneous one
        # as Δt -> 0.
        ρ = FT(1.2)
        T = T_freeze + FT(15)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(1e-3)
        q_sno = FT(0)
        q_vap = FT(0.5) * q_sat
        q_tot = q_vap + q_rai

        inst = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        avg = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, FT(1e-2),
        )

        @test avg.dq_lcl_dt ≈ inst.dq_lcl_dt atol = FT(1e-8)
        @test avg.dq_icl_dt ≈ inst.dq_icl_dt atol = FT(1e-8)
        @test avg.dq_sno_dt ≈ inst.dq_sno_dt atol = FT(1e-8)
        @test avg.dq_rai_dt ≈ inst.dq_rai_dt rtol = FT(1e-3)
    end

    @testset "LinearizedAverage small Δt agrees with Instantaneous (all species, warm)" begin
        # With all species active the linearized tendency should approach the
        # instantaneous one as Δt → 0.  This cross-checks the sum of the process
        # terms against their donor linearization.
        # Note: Δt must be small for linearization accuracy but not so small
        # that Float32 suffers catastrophic cancellation in (q_new - q_old)/Δt.
        ρ = FT(1.2)
        T = T_freeze + FT(5)  # warm regime
        q_lcl = FT(5e-4)
        q_icl = FT(2e-4)
        q_rai = FT(3e-4)
        q_sno = FT(3e-4)
        q_tot = FT(0.012)

        inst = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        lin = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, FT(1e-2),
        )

        @test lin.dq_lcl_dt ≈ inst.dq_lcl_dt rtol = FT(5e-2)
        @test lin.dq_icl_dt ≈ inst.dq_icl_dt rtol = FT(5e-2)
        @test lin.dq_rai_dt ≈ inst.dq_rai_dt rtol = FT(5e-2)
        @test lin.dq_sno_dt ≈ inst.dq_sno_dt rtol = FT(5e-2)
    end

    @testset "LinearizedAverage small Δt agrees with Instantaneous (all species, cold)" begin
        ρ = FT(1.2)
        T = T_freeze - FT(10)  # cold regime
        q_lcl = FT(3e-4)
        q_icl = FT(5e-4)
        q_rai = FT(2e-4)
        q_sno = FT(4e-4)
        q_tot = FT(0.012)

        inst = BMT.bulk_microphysics_tendencies(
            BMT.Instantaneous(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno,
        )

        lin = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(), BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, FT(1e-2),
        )

        @test lin.dq_lcl_dt ≈ inst.dq_lcl_dt rtol = FT(5e-2)
        @test lin.dq_icl_dt ≈ inst.dq_icl_dt rtol = FT(5e-2)
        @test lin.dq_rai_dt ≈ inst.dq_rai_dt rtol = FT(5e-2)
        @test lin.dq_sno_dt ≈ inst.dq_sno_dt rtol = FT(5e-2)
    end

    @testset "LinearizedAverageVerbose - process rates sum to the tendencies" begin
        ρ = FT(1.2)
        q_tot = FT(0.012)
        q = (FT(3e-4), FT(5e-4), FT(2e-4), FT(4e-4))
        with_rate(::BMT.Transfer{Donor, Receiver}, S) where {Donor, Receiver} = BMT.Transfer(Donor => Receiver, S)
        with_rate(::Union{BMT.VaporExchange{Condensate}, BMT.VaporRelaxation{Condensate}}, S) where {Condensate} =
            BMT.VaporExchange(Condensate, S)
        for T in (T_freeze - FT(10), T_freeze + FT(4))
            args = (BMT.Microphysics1Moment(), mp, tps, ρ, T, FT(0.5), q_tot, q...)
            avg = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), args..., FT(60), 3)
            verbose = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverageVerbose(), args..., FT(60), 3)
            inst = BMT.bulk_microphysics_tendencies(BMT.InstantaneousVerbose(), args...)
            @test all(k -> haskey(inst, k), keys(verbose))
            @test all(iszero, BMT.bulk_microphysics_tendencies(BMT.LinearizedAverageVerbose(), args..., FT(60), 0))
            atol = 10 * eps(FT) * maximum(abs, values(avg))
            @test all(map((a, v) -> isapprox(a, v; atol), avg, NamedTuple{keys(avg)}(verbose)))

            src = BMT._microphysics_source_terms(args...)
            terms = map(with_rate, src, NamedTuple{keys(src)}(verbose))
            Σ = BMT.species_tendency(terms, BMT.Condensates1M{FT})
            # each rate is rounded relative to its own magnitude, which can exceed the net tendencies
            @test Σ ≈ BMT.Condensates1M(values(avg)...) atol = 10 * eps(FT) * sum(t -> abs(t.S), terms)
        end
    end

    @testset "LinearizedAverageVerbose - process rates sum to the tendencies with an active latent-heating limiter" begin
        # The phase changes of the cloud liquid decay it much faster than its collisions with rain: below T_hom it
        # freezes, under a tight limiter (cold), and in warm subsaturated air the vapor relaxation removes all of
        # it within the substep, under the default limiter (warm).
        override = Dict("microphysics_max_latent_heating_rate" => Dict("value" => 1e-3, "type" => "float"))
        mp_tight = CMP.Microphysics1MParams(CP.create_toml_dict(FT; override_file = override))
        mp_default = CMP.Microphysics1MParams(FT)
        cold = (mp_tight, FT(0.5), FT(228), BMT.Condensates1M(FT(1e-3), FT(1e-5), FT(2e-4), FT(1e-5)), FT(0.9))
        warm = (mp_default, FT(1.1), FT(285), BMT.Condensates1M(FT(1e-3), FT(0), FT(2e-4), FT(0)), FT(0.3))
        with_rate(::BMT.Transfer{Donor, Receiver}, S) where {Donor, Receiver} = BMT.Transfer(Donor => Receiver, S)
        with_rate(::Union{BMT.VaporExchange{Condensate}, BMT.VaporRelaxation{Condensate}}, S) where {Condensate} =
            BMT.VaporExchange(Condensate, S)
        Δt = FT(60)
        for (mp_lim, ρ, T, q, rh) in (cold, warm)
            q_tot = rh * TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ) + sum(q)
            ps = BMT.precipitation_state(mp_lim, ρ, q.q_rai, q.q_sno)
            @test BMT.linearized_step_1m(mp_lim, tps, ρ, T, FT(0.5), q_tot, q, Δt, ps).f_lim < 1
            args = (BMT.Microphysics1Moment(), mp_lim, tps, ρ, T, FT(0.5), q_tot, q...)
            verbose = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverageVerbose(), args..., Δt, 1)
            dq_dt = BMT.Condensates1M(verbose.dq_lcl_dt, verbose.dq_icl_dt, verbose.dq_rai_dt, verbose.dq_sno_dt)
            src = BMT._microphysics_source_terms(args...)
            terms = map(with_rate, src, NamedTuple{keys(src)}(verbose))
            atol = 10 * eps(FT) * sum(t -> abs(t.S), terms)
            @test BMT.species_tendency(terms, BMT.Condensates1M{FT}) ≈ dq_dt atol = atol
            # the condensate gains what the vapor-driven terms take from the vapor
            @test sum(dq_dt) ≈ sum(t -> t isa BMT.VaporExchange ? t.S : zero(FT), terms) atol = atol
            @test all(>=(0), q + dq_dt * Δt)
        end
    end

    @testset "LinearizedAverageVerbose - without vapor-driven processes" begin
        mp_novap = CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing, cloud_ice_formation = nothing,
            rain_condensation_evaporation = nothing, snow_deposition_sublimation = nothing)
        @test isnothing(BMT._vapor_coupling(mp_novap.processes))
        vapor_rates =
            (:S_phase_change_vap_lcl, :S_phase_change_vap_icl, :S_phase_change_vap_rai, :S_phase_change_vap_sno)
        q = (FT(3e-4), FT(5e-4), FT(2e-4), FT(4e-4))
        for T in (T_freeze - FT(10), T_freeze + FT(4)), q_tot in (FT(2e-3), FT(0.012))
            args = (BMT.Microphysics1Moment(), mp_novap, tps, FT(1.2), T, FT(0.5), q_tot, q...)
            verbose = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverageVerbose(), args..., FT(60), 3)
            dq_dt = (verbose.dq_lcl_dt, verbose.dq_icl_dt, verbose.dq_rai_dt, verbose.dq_sno_dt)
            @test all(isfinite, values(verbose))
            @test all(r -> iszero(verbose[r]), vapor_rates)
            # the processes only move mass between the condensate species
            @test sum(dq_dt) ≈ 0 atol = 10 * eps(FT) * sum(q) / FT(60)
            @test any(!iszero, dq_dt)
            @test all(>=(0), q .+ dq_dt .* FT(60))
        end
    end

    @testset "_microphysics_source_terms - no transfer from a precipitation to a cloud species" begin
        precip_to_cloud(::BMT.Transfer{Donor, Receiver}) where {Donor, Receiver} =
            Donor in (:q_rai, :q_sno) && Receiver in (:q_lcl, :q_icl)
        precip_to_cloud(_) = false
        terms = BMT._microphysics_source_terms(
            BMT.Microphysics1Moment(), mp, tps, FT(1.2), T_freeze, FT(0.5), FT(0.012),
            FT(3e-4), FT(5e-4), FT(2e-4), FT(4e-4),
        )
        offending = filter(name -> precip_to_cloud(terms[name]), keys(terms))
        isempty(offending) || @error """
            The terms $offending transfer mass from a precipitation species to a cloud species.
            `backward_euler_solve` assumes that no process does and ignores these transfers.
            If they are intended, extend `backward_euler_solve` to solve the coupled 4×4 system.
            """
        @test isempty(offending)
    end

    @testset "SublimationOnly, DepositionWithoutCloudCondensate - no snow deposition over the substeps" begin
        # ice-subsaturated start with cloud liquid: the evaporating liquid drives the air above ice
        # saturation within the step
        td = CP.create_toml_dict(FT)
        ρ, T, w = FT(0.8), FT(258), FT(0)
        q_lcl, q_sno = FT(5e-4), FT(1e-3)
        q_tot = FT(0.95) * TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ) + q_lcl + q_sno
        function snow_tendency(snow_deposition_sublimation, vapor_relaxation)
            mp_snow = CMP.Microphysics1MParams(td; snow_deposition_sublimation, vapor_relaxation,
                cloud_ice_formation = CMP.TemperatureDependentIceNumber())
            tendencies = BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverageVerbose(), BMT.Microphysics1Moment(), mp_snow, tps,
                ρ, T, w, q_tot, q_lcl, FT(0), FT(0), q_sno, FT(120), 3,
            )
            return tendencies.S_phase_change_vap_sno
        end
        @test snow_tendency(CMP.DepositionAndSublimation(), CMP.JointVaporRelaxation()) > 0
        for snow_deposition_sublimation in (CMP.SublimationOnly(), CMP.DepositionWithoutCloudCondensate()),
            vapor_relaxation in (CMP.JointVaporRelaxation(), CMP.PerProcessVaporRelaxation())

            @test snow_tendency(snow_deposition_sublimation, vapor_relaxation) <= 0
        end
    end

    @testset "_microphysics_source_terms - freezing of collected rain and warm collision melting" begin
        params(T_snow) = CMP.Microphysics1MParams(
            CP.create_toml_dict(
                FT;
                override_file = Dict("temperature_rain_collision_snow" => Dict("value" => T_snow, "type" => "float")),
            ),
        )
        mp_step, mp_ramp, mp_above = params(273.15), params(253.15), params(283.15)
        ρ, w = FT(0.8), FT(0)
        micro = (; q_tot = FT(4e-3), q_lcl = FT(3e-4), q_icl = FT(5e-4), q_rai = FT(4e-4), q_sno = FT(6e-4))
        terms(mp, T) = BMT._microphysics_source_terms(BMT.Microphysics1Moment(), mp, tps, ρ, T, w, micro...)

        # Cloud ice collected by rain forms snow below freezing and melts into rain at and above freezing;
        # snow melts in rain collisions only by the heat of the collected rain (`S_accr_rai_sno_warm` is absent)
        cold, warm = terms(mp_step, T_freeze - FT(0.1)), terms(mp_step, T_freeze + FT(5))
        @test !haskey(cold, :S_accr_rai_sno_warm)
        @test cold.S_accr_icl_rai isa BMT.Transfer{:q_icl, :q_sno}
        @test cold.S_accr_melt_icl_rai isa BMT.Transfer{:q_icl, :q_rai}
        @test cold.S_accr_icl_rai.S > 0 && cold.S_accr_freeze_icl_rai.S > 0 && cold.S_accr_rai_sno_cold.S > 0
        @test cold.S_accr_melt_icl_rai.S == cold.S_accr_melt_rai_sno.S == 0
        (; S_melt) = CM1.accretion_snow_rain(
            mp_step.processes.rain_snow_accretion, mp_step, tps, micro, (; ρ, T = T_freeze + FT(5)),
        )
        @test warm.S_accr_melt_icl_rai.S > 0 && warm.S_accr_melt_rai_sno.S == S_melt > 0
        @test warm.S_accr_icl_rai.S == warm.S_accr_freeze_icl_rai.S == warm.S_accr_rai_sno_cold.S == 0

        # At freezing, rain-snow collision rates vanish from both sides (continuous at freezing with a ramp)
        at_freeze = terms(mp_ramp, T_freeze)
        @test at_freeze.S_accr_icl_rai.S == at_freeze.S_accr_freeze_icl_rai.S == 0
        @test at_freeze.S_accr_rai_sno_cold.S == at_freeze.S_accr_melt_rai_sno.S == 0
        @test at_freeze.S_accr_melt_icl_rai.S > 0

        # T_snow above freezing behaves like T_snow at freezing, and above freezing T_snow has no effect
        @test terms(mp_above, T_freeze - FT(5)) == terms(mp_step, T_freeze - FT(5))
        @test terms(mp_above, T_freeze + FT(5)) == terms(mp_ramp, T_freeze + FT(5)) == warm

        # Below freezing, a lower T_snow ramps only the freezing of collected rain (no ice or snow melts)
        for (T, f_liq) in ((FT(248), FT(0)), (FT(263.15), FT(0.5)), (FT(268.15), FT(0.75)))
            step, ramp = terms(mp_step, T), terms(mp_ramp, T)
            @test ramp.S_accr_icl_rai.S == step.S_accr_icl_rai.S > 0
            @test ramp.S_accr_melt_icl_rai.S == ramp.S_accr_melt_rai_sno.S == 0
            @test ramp.S_accr_freeze_icl_rai.S ≈ (1 - f_liq) * step.S_accr_freeze_icl_rai.S
            @test ramp.S_accr_rai_sno_cold.S ≈ (1 - f_liq) * step.S_accr_rai_sno_cold.S
        end

        # End-to-end above freezing (starting without snow): ice autoconversion is the only snow source
        T_warm = T_freeze + FT(5)
        q_sat_warm = TDI.saturation_vapor_specific_content_over_liquid(tps, T_warm, ρ)
        warm_init = (ρ, T_warm, w, FT(1.05) * q_sat_warm + FT(1.2e-3), FT(3e-4), FT(5e-4), FT(4e-4), FT(0))
        inst_def = BMT.bulk_microphysics_tendencies(
            BMT.InstantaneousVerbose(), BMT.Microphysics1Moment(), mp_ramp, tps, warm_init...,
        )
        @test inst_def.dq_sno_dt == inst_def.S_acnv_icl_sno > 0
        for snow_acnv in (CMP.WithSupersaturation(), nothing)
            mp_no_acnv = CMP.Microphysics1MParams(FT; snow_autoconversion = snow_acnv)
            inst = BMT.bulk_microphysics_tendencies(
                BMT.InstantaneousVerbose(), BMT.Microphysics1Moment(), mp_no_acnv, tps, warm_init...,
            )
            avg = BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverageVerbose(), BMT.Microphysics1Moment(), mp_no_acnv, tps, warm_init..., FT(60), 3,
            )
            @test inst.dq_sno_dt == 0
            @test avg.dq_sno_dt == 0
        end
        # With pre-existing snow above freezing, no rain, liquid, or vapor process produces snow
        warm_with_sno = (ρ, T_warm, w, FT(1.05) * q_sat_warm + FT(1.8e-3), FT(3e-4), FT(5e-4), FT(4e-4), FT(6e-4))
        for r in (
            BMT.bulk_microphysics_tendencies(
                BMT.InstantaneousVerbose(), BMT.Microphysics1Moment(), mp_ramp, tps, warm_with_sno...,
            ),
            BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverageVerbose(), BMT.Microphysics1Moment(), mp_ramp, tps, warm_with_sno..., FT(60), 3,
            ),
        )
            @test r.S_accr_lcl_sno_cold == r.S_accr_icl_rai == r.S_accr_freeze_icl_rai == r.S_accr_rai_sno_cold == 0
            @test r.S_phase_change_vap_sno <= 0
        end
    end

    @testset "bulk_microphysics_tendencies(LinearizedAverage()) - Finiteness checks" begin
        ρ = FT(1.2)
        T = T_freeze - FT(5)
        q_tot = FT(0.015)
        q_lcl = FT(5e-4)
        q_icl = FT(5e-4)
        q_rai = FT(5e-4)
        q_sno = FT(5e-4)
        Δt = FT(10)

        tendencies = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        @test isfinite(tendencies.dq_lcl_dt)
        @test isfinite(tendencies.dq_icl_dt)
        @test isfinite(tendencies.dq_rai_dt)
        @test isfinite(tendencies.dq_sno_dt)
    end

    @testset "bulk_microphysics_tendencies(LinearizedAverage()) - Type stability (@inferred)" begin
        ρ = FT(1.2)
        T = T_freeze + FT(7)
        q_tot = FT(0.01)
        q_lcl = FT(1e-4)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(0)
        Δt = FT(1)

        tendencies = @inferred BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        @test tendencies isa NamedTuple{(:dq_lcl_dt, :dq_icl_dt, :dq_rai_dt, :dq_sno_dt), NTuple{4, FT}}
    end

    @testset "bulk_microphysics_tendencies(LinearizedAverage()) - all zero inputs" begin
        ρ = FT(1.2)
        T = T_freeze + FT(5)
        q_tot = FT(0)
        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(0)
        Δt = FT(10)

        tendencies = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        @test tendencies.dq_lcl_dt == FT(0)
        @test tendencies.dq_icl_dt == FT(0)
        @test tendencies.dq_rai_dt == FT(0)
        @test tendencies.dq_sno_dt == FT(0)
    end

    @testset "bulk_microphysics_tendencies(LinearizedAverage()) - nsub=1 matches single-substep solver" begin
        ρ = FT(1.1)
        T = T_freeze + FT(4)
        q_lcl = FT(4e-4)
        q_icl = FT(2e-4)
        q_rai = FT(3e-4)
        q_sno = FT(6e-4)
        q_tot = FT(0.014)
        Δt = FT(7)

        single = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        substepped = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, 1,
        )

        @test substepped.dq_lcl_dt ≈ single.dq_lcl_dt atol = FT(100) * eps(FT)
        @test substepped.dq_icl_dt ≈ single.dq_icl_dt atol = FT(100) * eps(FT)
        @test substepped.dq_rai_dt ≈ single.dq_rai_dt atol = FT(100) * eps(FT)
        @test substepped.dq_sno_dt ≈ single.dq_sno_dt atol = FT(100) * eps(FT)
    end

    @testset "bulk_microphysics_tendencies(LinearizedAverage()) - Warm pure snow melt keeps expected signs" begin
        ρ = FT(1.0)
        T = T_freeze + FT(5)
        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(1e-3)
        q_vap_sat = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_tot = q_vap_sat + q_sno
        Δt = FT(10)

        tendencies = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )

        @test tendencies.dq_sno_dt < FT(0)
        @test tendencies.dq_rai_dt > FT(0)
        @test isfinite(tendencies.dq_sno_dt)
        @test isfinite(tendencies.dq_rai_dt)
    end

    @testset "bulk_microphysics_tendencies(LinearizedAverage()) - More substeps do not change simple rain-only case much" begin
        # In a simple rain-only case, rebuilding the operator should not change
        # the result much as nsub increases.
        ρ = FT(1.2)
        T = T_freeze + FT(15)
        q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        q_lcl = FT(0)
        q_icl = FT(0)
        q_rai = FT(1e-3)
        q_sno = FT(0)
        q_vap = FT(0.5) * q_sat
        q_tot = q_vap + q_rai
        Δt = FT(1)

        t1 = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, 1,
        )

        t10 = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, 10,
        )

        @test t10.dq_lcl_dt ≈ t1.dq_lcl_dt atol = FT(1e-10)
        @test t10.dq_icl_dt ≈ t1.dq_icl_dt atol = FT(1e-10)
        @test t10.dq_sno_dt ≈ t1.dq_sno_dt atol = FT(1e-10)
        @test t10.dq_rai_dt ≈ t1.dq_rai_dt rtol = FT(1e-2)
    end

    @testset "bulk_microphysics_tendencies(LinearizedAverage()) - Substepping remains finite near freezing" begin
        ρ = FT(1.2)
        T = T_freeze + FT(0.01)
        q_tot = FT(0.015)
        q_lcl = FT(1e-3)
        q_icl = FT(0)
        q_rai = FT(0)
        q_sno = FT(5e-4)
        Δt = FT(20)

        tendencies = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp, tps,
            ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, 20,
        )

        @test isfinite(tendencies.dq_lcl_dt)
        @test isfinite(tendencies.dq_icl_dt)
        @test isfinite(tendencies.dq_rai_dt)
        @test isfinite(tendencies.dq_sno_dt)
    end

    @testset "limiter decay totals and _donor_limiter_scale" begin
        Δt = FT(60)
        q, Dpc, Dcol, f = FT(1e-3), FT(0.05), FT(0.01), FT(0.3)
        s = BMT._donor_limiter_scale(f, Dpc, Dcol, Δt)
        realized(sc) = q * sc * Dpc * Δt / (1 + (Dcol + sc * Dpc) * Δt)
        @test realized(s) ≈ f * realized(one(FT)) rtol = FT(1e-5)
        @test BMT._donor_limiter_scale(one(FT), Dpc, Dcol, Δt) == one(FT)
        @test BMT._donor_limiter_scale(f, FT(0), Dcol, Δt) == f
        @test (@inferred BMT._donor_limiter_scale(f, Dpc, Dcol, Δt)) isa FT
        # phase classification of the terms: transfers between a liquid and an ice species change phase
        @test BMT._changes_phase(BMT.Transfer(:q_lcl => :q_icl, FT(1)))
        @test BMT._changes_phase(BMT.Transfer(:q_sno => :q_rai, FT(1)))
        @test !BMT._changes_phase(BMT.Transfer(:q_lcl => :q_rai, FT(1)))
        @test !BMT._changes_phase(BMT.Transfer(:q_icl => :q_sno, FT(1)))
        @test BMT._changes_phase(BMT.VaporExchange(:q_sno, FT(1))) &&
              BMT._changes_phase(BMT.VaporRelaxation(:q_lcl, FT(1), FT(1)))
        # per-donor totals: the melting layer below (snow 3 g/kg melting into rain) has only phase-change decays of snow
        qs = BMT.Condensates1M(FT(0), FT(0), FT(1e-3), FT(3e-3))
        src = BMT._microphysics_source_terms(
            BMT.Microphysics1Moment(), mp, tps, FT(1.1), T_freeze + FT(3), FT(0), FT(0.012), qs...,
        )
        (Dpc_tot, Dcol_tot) = @inferred BMT.limiter_decay_totals(src, qs, TDI.TD.Parameters.q_min(tps), Δt)
        @test Dpc_tot.q_sno > FT(0) && Dcol_tot.q_sno == FT(0)
        @test Dpc_tot.q_icl == FT(0) && Dcol_tot.q_lcl == FT(0)
        lin = BMT.donor_linearization(src, qs, TDI.TD.Parameters.q_min(tps), Δt)
        @test -lin[:q_sno, :q_sno] ≈ Dpc_tot.q_sno + Dcol_tot.q_sno rtol = FT(1e-6)
    end

    @testset "LinearizedAverage - latent heating limiter bounds every substep and conserves water" begin
        # Glaciating updraft state of the AMIP blow-up (PrescribedIceNumber, N_0 = 5e8); with the bound at
        # 0.005 K/s (0.2 K per 40 s substep) the
        # heating of each substep must not exceed the bound (up to the implicit-decay approximation),
        # all phase-change transfers scale together, and total water is unchanged. With the bound
        # disabled (Inf) the limiter factor is 1.
        mp_lim = stiff_prescribed_ice_params(FT; max_latent_heating_rate = 0.005)
        mp_off = stiff_prescribed_ice_params(FT)
        @test mp_lim.max_latent_heating_rate == FT(0.005)
        @test isinf(mp_off.max_latent_heating_rate)
        ρ = FT(0.6884);
        T = FT(266.55)
        q_tot = FT(8.129e-3);
        q_lcl = FT(6.102e-4);
        q_icl = FT(8.345e-4);
        q_rai = FT(1.408e-5);
        q_sno = FT(1.634e-3)
        Δts = FT(40)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δts
        r_lim = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(),
            mp_lim,
            tps,
            ρ,
            T,
            FT(0),
            q_tot,
            q_lcl,
            q_icl,
            q_rai,
            q_sno,
            Δts,
        )
        r_off = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(),
            mp_off,
            tps,
            ρ,
            T,
            FT(0),
            q_tot,
            q_lcl,
            q_icl,
            q_rai,
            q_sno,
            Δts,
        )
        @test heating(r_off) > FT(0.005) * Δts          # the limiter is needed for this state
        @test heating(r_lim) <= FT(0.005) * Δts * FT(1.05)
        @test heating(r_lim) > FT(0.5) * FT(0.005) * Δts # and it does not switch the processes off
        # the limiter factor itself
        args = (ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δts)
        f_lim = BMT._linearized_implicit_step_factors(BMT.Microphysics1Moment(), mp_lim, tps, args...).f_lim
        f_off = BMT._linearized_implicit_step_factors(BMT.Microphysics1Moment(), mp_off, tps, args...).f_lim
        @test FT(0) < f_lim < FT(1)
        @test f_off == FT(1)
        # the realized heating sits on the bound (both solves share the linearization; the scale factors are exact
        # for each donor alone, so the bound is met up to the coupling between donors)
        @test heating(r_lim) ≈ FT(0.005) * Δts rtol = FT(0.05)
        # gentle state: limiter inactive
        T_w = T_freeze + FT(10);
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T_w, FT(1.1))
        gentle = (FT(1.1), T_w, FT(0), q_sl * FT(1.001) + FT(1e-4), FT(1e-4), FT(0), FT(0), FT(0), Δts)
        @test BMT._linearized_implicit_step_factors(BMT.Microphysics1Moment(), mp_lim, tps, gentle...).f_lim == FT(1)
        # water conservation: the tendencies redistribute water among the species (vapor implied)
        for r in (r_lim, r_off)
            @test all(isfinite, (r.dq_lcl_dt, r.dq_icl_dt, r.dq_rai_dt, r.dq_sno_dt))
            @test q_lcl + r.dq_lcl_dt * Δts >= FT(0) && q_icl + r.dq_icl_dt * Δts >= FT(0)
            @test q_rai + r.dq_rai_dt * Δts >= FT(0) && q_sno + r.dq_sno_dt * Δts >= FT(0)
        end
    end

    @testset "LinearizedAverage - latent heating limiter in a melting layer (fusion-only cooling)" begin
        # 276 K, saturated, snow 3 g/kg and rain 1 g/kg: melting cools ~1 K in a 60 s substep. With the bound
        # 0.002 K/s the realized cooling must sit on the bound (-0.12 K), the melted water must still land in
        # rain, and the vapor check must stay inactive (no vapor sources).
        mp_lim = stiff_prescribed_ice_params(FT; max_latent_heating_rate = 0.002)
        mp_off = stiff_prescribed_ice_params(FT)
        ρ = FT(1);
        T = FT(276)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_lcl = FT(0);
        q_icl = FT(0);
        q_rai = FT(1e-3);
        q_sno = FT(3e-3)
        q_tot = q_sl + q_rai + q_sno
        Δt = FT(60)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
        args = (ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt)
        st_lim = BMT._linearized_implicit_step_factors(BMT.Microphysics1Moment(), mp_lim, tps, args...)
        st_off = BMT._linearized_implicit_step_factors(BMT.Microphysics1Moment(), mp_off, tps, args...)
        r_lim = st_lim.rates;
        r_off = st_off.rates
        @test heating(r_off) < -FT(0.5)                        # the bound is needed
        @test st_off.f_lim == FT(1) && st_off.α_cap == FT(1)
        @test FT(0) < st_lim.f_lim < FT(1)
        @test st_lim.α_cap == FT(1)
        @test heating(r_lim) ≈ -FT(0.002) * Δt rtol = FT(0.02)  # realized cooling on the bound
        @test r_lim.dq_sno_dt < FT(0) && r_lim.dq_rai_dt > FT(0)
        @test r_lim.dq_rai_dt ≈ -r_lim.dq_sno_dt rtol = FT(0.02)  # melted snow lands in rain
        @test q_sno + r_lim.dq_sno_dt * Δt >= FT(0)
    end

    @testset "LinearizedAverage - default limiter (2 K/min) is inactive for an ordinary updraft and leaves the glaciating regression unchanged" begin
        mp_def = stiff_prescribed_ice_params(FT; max_latent_heating_rate = 2 / 60)
        mp_off = stiff_prescribed_ice_params(FT)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        # warm updraft, 2 % supersaturated over liquid, one 60 s substep
        ρ = FT(1);
        T = FT(285)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_lcl = FT(3e-4);
        q_rai = FT(1e-4)
        q_tot = FT(1.02) * q_sl + q_lcl + q_rai
        Δt = FT(60)
        heating(r, Δt) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
        args = (ρ, T, FT(0), q_tot, q_lcl, FT(0), q_rai, FT(0), Δt)
        st = BMT._linearized_implicit_step_factors(BMT.Microphysics1Moment(), mp_def, tps, args...)
        @test st.f_lim == FT(1)
        r = st.rates
        ref = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp_def,
            tps,
            args...,
            60,
        )
        @test FT(0) < heating(r, Δt) < FT(2 / 60) * Δt
        @test heating(r, Δt) ≈ heating(ref, Δt) rtol = FT(0.02)
        T1 = T + heating(r, Δt)
        q_v = q_tot - (q_lcl + r.dq_lcl_dt * Δt) - (q_rai + r.dq_rai_dt * Δt)
        @test q_v ≈ TDI.saturation_vapor_specific_content_over_liquid(tps, T1, ρ) rtol = FT(2e-3)  # Γ-consistent
        @test r.dq_lcl_dt > FT(0) && r.dq_rai_dt > FT(0)       # cloud liquid condenses; rain grows by accretion (its 1M vapor exchange is evaporation only)
        # glaciating updraft of the regression test, production substepping (3 x 40 s): default == disabled
        ρg = FT(0.6884);
        Tg = FT(266.55)
        argsg = (ρg, Tg, FT(0), FT(8.129e-3), FT(6.102e-4), FT(8.345e-4), FT(1.408e-5), FT(1.634e-3), FT(120))
        r_def = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp_def,
            tps,
            argsg...,
            3,
        )
        r_off = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp_off,
            tps,
            argsg...,
            3,
        )
        # the first 40 s substep heats ~1.33 K = the bound, so the limiter clips it slightly (f ≈ 0.97) and
        # the deferred heat is realized in the second substep: the step total is unchanged to < 1e-3 K
        st1 = BMT._linearized_implicit_step_factors(BMT.Microphysics1Moment(), mp_def, tps, argsg[1:8]..., FT(40))
        @test FT(0.9) < st1.f_lim < FT(1)
        @test abs(heating(r_def, FT(120)) - heating(r_off, FT(120))) < FT(1e-3)
    end

    @testset "LinearizedAverage - negative condensate inputs are clamped; limiter parameter is validated" begin
        mp = stiff_prescribed_ice_params(FT)
        ρ = FT(0.8);
        T = FT(250)
        q_tot = FT(1.1) * TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        r_neg = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(), mp, tps, ρ, T, FT(0), q_tot, -FT(1e-6), -FT(1e-7), -FT(1e-8), -FT(1e-9),
            FT(60),
        )
        r_zero = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(), mp, tps, ρ, T, FT(0), q_tot, FT(0), FT(0), FT(0), FT(0), FT(60),
        )
        @test all(isfinite, values(r_neg))
        @test all(k -> r_neg[k] == r_zero[k], keys(r_zero))   # no spurious source or sink from a negative pool
        @test r_neg.dq_icl_dt > FT(0)                          # deposition onto (nucleating) ice proceeds
        for bad in (0.0, -1.0, NaN)
            @test_throws ArgumentError stiff_prescribed_ice_params(FT; max_latent_heating_rate = bad)
        end
        @test_throws ArgumentError CMP._validated_max_latent_heating_rate(FT(0))
        @test CMP._validated_max_latent_heating_rate(FT(Inf)) == FT(Inf)
    end

    @testset "LinearizedAverage - latent heating limiter holds when coupled pools refill a donor" begin
        # 270 K inside a rain collision ramp from 253.15 K, with cloud liquid, stiff cloud ice, rain and snow:
        # vapor deposits onto ice while cloud liquid evaporates and autoconverts/accretes into rain, which freezes
        # onto ice and snow. Because coupled transfers refill donor pools, the per-donor scaling alone can miss the
        # bound and the uniform fallback must enforce it.
        mp_lim = stiff_prescribed_ice_params(FT; max_latent_heating_rate = 0.002, T_snow = 253.15)
        ρ = FT(1);
        T = FT(270)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q = (FT(1e-4), FT(5e-4), FT(1e-4), FT(1e-3))
        q_tot = FT(1.03) * q_sl + sum(q)
        Δts = FT(40)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δts
        Tloc = T
        engaged = uniform = false
        for _ in 1:3
            st = BMT._linearized_implicit_step_factors(
                BMT.Microphysics1Moment(),
                mp_lim,
                tps,
                ρ,
                Tloc,
                FT(0),
                q_tot,
                q...,
                Δts,
            )
            r = st.rates
            @test abs(heating(r)) <= FT(0.002) * Δts * (one(FT) + FT(1e-3))
            engaged |= st.f_lim < one(FT)
            uniform |= st.g_uniform < one(FT)
            q = (
                q[1] + r.dq_lcl_dt * Δts,
                q[2] + r.dq_icl_dt * Δts,
                q[3] + r.dq_rai_dt * Δts,
                q[4] + r.dq_sno_dt * Δts,
            )
            @test all(>=(-eps(FT)), q)
            Tloc += heating(r)
        end
        @test engaged                                          # the bound was needed in at least one substep
        @test uniform                                          # and the per-donor scaling alone missed it
    end

    @testset "LinearizedAverage - vapor check floor follows the saturation curve for a large substep heating" begin
        # RH_ice 3 at 250 K with stiff ice: one 120 s substep heats ~3.8 K; the floor of the vapor check is
        # linear in ΔT, so the vapor ends a few % below the new ice saturation (≤ 6 %; the default 2 K/min
        # limiter keeps the substep heating, and hence this error, much smaller in production).
        mp = stiff_prescribed_ice_params(FT)
        ρ = FT(0.8);
        T = FT(250)
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_icl = FT(1e-4)
        q_tot = FT(3) * q_si + q_icl
        Δt = FT(120)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        st = BMT._linearized_implicit_step_factors(
            BMT.Microphysics1Moment(),
            mp,
            tps,
            ρ,
            T,
            FT(0),
            q_tot,
            FT(0),
            q_icl,
            FT(0),
            FT(0),
            Δt,
        )
        r = st.rates
        ΔT = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
        q_v = q_tot - (q_icl + r.dq_icl_dt * Δt) - (r.dq_lcl_dt + r.dq_rai_dt + r.dq_sno_dt) * Δt
        @test ΔT > FT(3)
        @test st.α_cap < one(FT)                               # the check is what stops the deposition
        q_si1 = TDI.saturation_vapor_specific_content_over_ice(tps, T + ΔT, ρ)
        @test FT(0.94) * q_si1 <= q_v <= q_si1 * (one(FT) + FT(1e-3))
    end

    @testset "LinearizedAverage - hard positivity of every tracer under stiff processes" begin
        # stiff processes on tiny pools from an almost dry or very moist atmosphere, huge substeps, both relaxation
        # options: condensate pools stay ≥ 0 (implicit decays) and the vapor stays ≥ 0 (uniform guard)
        for joint in (true, false), Δt in (FT(1), FT(120), FT(3600))
            mp = stiff_prescribed_ice_params(FT; joint)
            for (T, ρ, q) in (
                (FT(250), FT(0.8), (FT(1e-3), FT(1e-6), FT(0), FT(0))),        # liquid in ice-subsaturated dry air
                (FT(230), FT(0.5), (FT(3e-3), FT(1e-4), FT(1e-4), FT(1e-4))),  # homogeneous freezing + deposition
                (FT(274), FT(1.0), (FT(1e-4), FT(5e-4), FT(1e-4), FT(3e-3))),  # melting churn above freezing
            )
                for q_v in (FT(0), FT(1e-7), FT(3) * TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ))
                    q_tot = q_v + sum(q)
                    r = BMT._linearized_implicit_step(BMT.Microphysics1Moment(), mp, tps, ρ, T, FT(0), q_tot, q..., Δt)
                    q_new = q .+ (r.dq_lcl_dt, r.dq_icl_dt, r.dq_rai_dt, r.dq_sno_dt) .* Δt
                    @test all(isfinite, q_new)
                    @test all(>=(-eps(FT)), q_new)
                    @test q_tot - sum(q_new) >= -FT(4) * eps(FT) * q_tot     # vapor never negative
                end
            end
        end
    end

    @testset "_linearized_implicit_step_factors - Type stability (@inferred)" begin
        mp = stiff_prescribed_ice_params(FT)
        st = @inferred BMT._linearized_implicit_step_factors(
            BMT.Microphysics1Moment(), mp, tps, FT(0.8), FT(250), FT(0), FT(1e-3), FT(1e-4), FT(1e-5), FT(1e-5),
            FT(1e-5), FT(60),
        )
        @test st.α_cap isa FT && st.f_lim isa FT && st.g_uniform isa FT
        @test all(v -> v isa FT, values(st.rates))
    end

    @testset "joint relaxation helpers: decay transfer, averaged excess, coefficients" begin
        Δt = FT(60)
        # matched decay of a solved transfer removes exactly |Δq| when acting alone (backward Euler removes q D Δt / (1 + D Δt))
        q, Δq = FT(1e-3), FT(-4e-4)
        (s_src, D) = BMT._transfer_coefficients(Δq, q, FT(1e-12), Δt)
        @test s_src == FT(0)
        @test q * D * Δt / (1 + D * Δt) ≈ -Δq rtol = FT(1e-5)
        @test BMT._transfer_coefficients(-Δq, q, FT(1e-12), Δt) == (-Δq / Δt, FT(0))   # a source has no decay
        # exact time average of dδ/dt = A - δ/τ (MM15 C5)
        δ₀, A, τ = FT(1e-3), FT(-2e-6), FT(20)
        exact = A * τ + (δ₀ - A * τ) * (τ / Δt) * (1 - exp(-Δt / τ))
        @test BMT._averaged_excess(δ₀, A, one(FT) / τ, Δt) ≈ exact rtol = FT(1e-5)
        @test BMT._averaged_excess(δ₀, A, FT(0), Δt) == δ₀                # no active process
        @test BMT._averaged_excess(δ₀, FT(0), FT(1e6), Δt) ≈ δ₀ / (FT(1e6) * Δt) rtol = FT(1e-3)  # τ ≪ Δt: ~ δ₀ τ/Δt
        # relaxation coefficient: process-only 1/(τΓ); off when disabled (τ = Inf) or zeroed by a switch
        Γ = FT(1.5)
        tol = FT(1e-12)
        δ_s = FT(1e-4)
        @test BMT._relaxation_coefficient(δ_s / (FT(10) * Γ), FT(10), Γ, δ_s, tol) ≈ one(FT) / (FT(10) * Γ)
        @test BMT._relaxation_coefficient(-FT(1e-6), FT(10), Γ, -δ_s, tol) ≈ one(FT) / (FT(10) * Γ)   # sinks: same coefficient
        @test BMT._relaxation_coefficient(FT(0), FT(Inf), Γ, δ_s, tol) == FT(0)
        @test BMT._relaxation_coefficient(FT(0), FT(10), Γ, δ_s, tol) == FT(0)                     # switched off
        @test BMT._relaxation_coefficient(FT(0), FT(10), Γ, FT(0), tol) ≈ one(FT) / (FT(10) * Γ)   # no excess, still on
        @test BMT._relaxation_coefficient(FT(0), FT(Inf), Γ, FT(0), tol) == FT(0)                  # no excess, disabled
        @test isfinite(BMT._relaxation_coefficient(FT(1e-6), FT(0), Γ, δ_s, tol))
        # ratio coefficient: S/δ, zero for a vanishing excess or a rate of the wrong sign
        @test BMT._ratio_coefficient(FT(2e-6), FT(1e-4), tol) ≈ FT(0.02)
        @test BMT._ratio_coefficient(FT(-2e-6), -FT(1e-4), tol) ≈ FT(0.02)
        @test BMT._ratio_coefficient(FT(2e-6), FT(0), tol) == FT(0)
        @test BMT._ratio_coefficient(FT(2e-6), FT(1e-13), tol) == FT(0)                            # below the tolerance
        @test BMT._ratio_coefficient(FT(2e-6), -FT(1e-4), tol) == FT(0)
        # joint averaged excesses: single-process limits and the saturation difference between the phases
        Γₗ, Γᵢ, κ_il, κ_li = FT(1.5), FT(1.3), FT(1.6), FT(1.2)
        δₗ, Δs = FT(2e-4), FT(3e-4);
        δᵢ = δₗ + Δs
        c = FT(0.05)
        (δ̄ₗ, δ̄ᵢ) = BMT._joint_averaged_excesses(c, FT(0), FT(0), FT(0), Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)
        @test δ̄ₗ ≈ BMT._averaged_excess(δₗ, FT(0), Γₗ * c, Δt)          # liquid only: plain Γ-relaxation of δ_l
        @test δ̄ᵢ - δ̄ₗ ≈ Δs
        (δ̄ₗ, δ̄ᵢ) = BMT._joint_averaged_excesses(FT(0), FT(0), c, FT(0), Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)
        @test δ̄ᵢ ≈ BMT._averaged_excess(δᵢ, FT(0), Γᵢ * c, Δt)          # ice only
        @test δ̄ᵢ - δ̄ₗ ≈ Δs
        (δ̄ₗ, δ̄ᵢ) = BMT._joint_averaged_excesses(FT(0), FT(0), FT(0), FT(0), Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)
        @test δ̄ₗ == δₗ && δ̄ᵢ == δᵢ                                      # nothing active
        # averaged excess for a nearly inactive process with a tiny substep: the average is δ₀, not ~0
        @test BMT._averaged_excess(FT(1e-3), FT(0), FT(2e-7), FT(0.01)) ≈ FT(1e-3)
        # type stability of the helpers
        @test (@inferred BMT._averaged_excess(δ₀, A, one(FT) / τ, Δt)) isa FT
        @test (@inferred BMT._joint_averaged_excesses(c, FT(0), c, FT(0), Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)) isa
              Tuple{FT, FT}
    end

    @testset "LinearizedAverage - joint relaxation: glaciating updraft heats monotonically and matches the converged solution" begin
        # Updraft state of the 2010-04-14 build-331 blow-up column (26.5 N 94.1 E, 5.4 km), where
        # independent relaxations of the same vapor excess deposited ~2x the Γ-consistent amount
        # (+2.5 / -2.6 / +2.8 K per 40 s substep). Cloud liquid, cloud ice and snow all compete for
        # the excess over ice saturation (S_ice ≈ 1.5) with τ_ice ≈ 1 s (PrescribedIceNumber, N_0 = 5e8).
        mp = stiff_prescribed_ice_params(FT)
        ρ = FT(0.6884);
        T = FT(266.55)
        q_tot = FT(8.129e-3);
        q_lcl = FT(6.102e-4);
        q_icl = FT(8.345e-4);
        q_rai = FT(1.408e-5);
        q_sno = FT(1.634e-3)
        Δt = FT(120)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
        args = (ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt)
        r3 = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp,
            tps,
            args...,
            3,
        )
        r60 = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp,
            tps,
            args...,
            60,
        )
        ΔT3 = heating(r3);
        ΔT60 = heating(r60)
        @test ΔT60 > FT(0.5)                      # a genuinely glaciating, heating updraft
        @test abs(ΔT3 - ΔT60) < FT(0.02) * ΔT60   # 3 substeps within 2 % of the converged step heating (measured 0.3 %)
        @test ΔT3 < FT(2.2)                        # the old solver gave ~2.7 K here (~2x the consistent amount)
        # every substep deposits (no deposit / sublimate / deposit alternation)
        q = (q_lcl, q_icl, q_rai, q_sno);
        Tloc = T;
        Δts = Δt / 3
        for _ in 1:3
            rates =
                BMT._linearized_implicit_step(BMT.Microphysics1Moment(), mp, tps, ρ, Tloc, FT(0), q_tot, q..., Δts)
            dq_ice_phase = (rates.dq_icl_dt + rates.dq_sno_dt) * Δts
            # no deposit / sublimate / deposit alternation: any residual sublimation is < 1 % of the step's deposit
            @test dq_ice_phase > -FT(0.01) * (r3.dq_icl_dt + r3.dq_sno_dt) * Δt
            q = (
                q[1] + rates.dq_lcl_dt * Δts,
                q[2] + rates.dq_icl_dt * Δts,
                q[3] + rates.dq_rai_dt * Δts,
                q[4] + rates.dq_sno_dt * Δts,
            )
            Tloc += heating(rates) / 3
            @test all(>=(FT(0)), q)
        end
    end

    @testset "LinearizedAverage - joint relaxation: Wegener-Bergeron-Findeisen glaciation stays between the saturations" begin
        # Liquid-saturated mixed-phase cloud at -23 C with stiff ice deposition: liquid must
        # evaporate while ice deposits, the vapor must stay between ice and liquid saturation,
        # and the step must converge with the number of substeps.
        mp = stiff_prescribed_ice_params(FT)
        ρ = FT(0.8);
        T = T_freeze - FT(23)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_lcl = FT(3e-4);
        q_icl = FT(1e-5);
        q_rai = FT(0);
        q_sno = FT(0)
        q_tot = q_sl + q_lcl + q_icl
        Δt = FT(180)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        for nsub in (1, 3, 30)
            r = BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverage(),
                BMT.Microphysics1Moment(),
                mp,
                tps,
                ρ,
                T,
                FT(0),
                q_tot,
                q_lcl,
                q_icl,
                q_rai,
                q_sno,
                Δt,
                nsub,
            )
            q_lcl_new = q_lcl + r.dq_lcl_dt * Δt
            q_icl_new = q_icl + r.dq_icl_dt * Δt
            q_v_new = q_tot - q_lcl_new - q_icl_new - (q_rai + r.dq_rai_dt * Δt) - (q_sno + r.dq_sno_dt * Δt)
            T1 = T + (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
            q_si1 = TDI.saturation_vapor_specific_content_over_ice(tps, T1, ρ)
            @test r.dq_lcl_dt <= FT(0)                 # liquid evaporates (WBF)
            @test r.dq_icl_dt + r.dq_sno_dt > FT(0)    # ice/snow grow
            @test q_lcl_new >= FT(0)
            # the vapor ends between the two saturations for any number of substeps (the
            # Γ-consistent vapor check removes the deposition the exhausted liquid could not feed)
            @test q_si * FT(0.995) <= q_v_new <= q_sl + FT(1e-6)
            # and, once the pool is glaciated, on ice saturation at the updated temperature
            @test q_si1 * FT(0.995) <= q_v_new <= q_si1 * FT(1.01)
        end
        r3 = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp,
            tps,
            ρ,
            T,
            FT(0),
            q_tot,
            q_lcl,
            q_icl,
            q_rai,
            q_sno,
            Δt,
            3,
        )
        r30 = BMT.bulk_microphysics_tendencies(
            BMT.LinearizedAverage(),
            BMT.Microphysics1Moment(),
            mp,
            tps,
            ρ,
            T,
            FT(0),
            q_tot,
            q_lcl,
            q_icl,
            q_rai,
            q_sno,
            Δt,
            30,
        )
        frozen(r) = r.dq_icl_dt + r.dq_sno_dt
        @test abs(frozen(r3) - frozen(r30)) < FT(0.02) * abs(frozen(r30))   # measured 0.2-1 %
    end

    @testset "LinearizedAverage - pool exhausted within the substep: evaporating liquid feeds stiff deposition" begin
        # 250 K, RH_i 0.95 (RH_l 0.76): cloud liquid evaporates (τ 10 s) and freezes while the stiff ice
        # (PrescribedIceNumber, N_0 = 5e8) deposits the released vapor. The joint relaxation assumes the
        # liquid supply for the whole substep; when the pool runs out mid-substep the Γ-consistent vapor
        # check removes the deposition the missing supply would have fed, so the vapor stays between the
        # saturations, no species goes negative, and the step stays next to the converged one. The
        # coefficients are held at the start of the substep, so the slower, pool-bounded evaporation of
        # the depleting pool (which the finely substepped reference follows) is not seen within it: the
        # ice gain is a few % high, and the net heating, a small residual of the deposition heating and
        # the evaporation cooling, is compared with their size.
        mp = stiff_prescribed_ice_params(FT)
        ρ = FT(0.8);
        T = FT(250)
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_lcl = FT(5e-4);
        q_icl = FT(1e-5);
        q_rai = FT(0);
        q_sno = FT(0)
        q_tot = FT(0.95) * q_si + q_lcl + q_icl
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        for Δt in (FT(40), FT(60))
            heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
            ice_gain(r) = (r.dq_icl_dt + r.dq_sno_dt) * Δt
            args = (ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt)
            run(n) = BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverage(),
                BMT.Microphysics1Moment(),
                mp,
                tps,
                args...,
                n,
            )
            ref = run(600)
            @test heating(ref) > FT(0)      # deposition and freezing heat more than the evaporation cools
            for nsub in (1, 3)
                r = run(nsub)
                q_new = (
                    q_lcl + r.dq_lcl_dt * Δt,
                    q_icl + r.dq_icl_dt * Δt,
                    q_rai + r.dq_rai_dt * Δt,
                    q_sno + r.dq_sno_dt * Δt,
                )
                T1 = T + heating(r)
                q_v = q_tot - sum(q_new)
                q_si1 = TDI.saturation_vapor_specific_content_over_ice(tps, T1, ρ)
                q_sl1 = TDI.saturation_vapor_specific_content_over_liquid(tps, T1, ρ)
                @test all(>=(FT(0)), q_new)
                @test q_new[1] < FT(1e-8)                       # the liquid pool is consumed in both
                @test q_si1 * FT(0.995) <= q_v <= q_sl1         # never below ice saturation, never above liquid
                @test q_v <= q_si1 * FT(1.06)                   # at most a few % above it when the pool ran out mid-substep
                # the reference heating is +0.02..0.04 K; the single 40 s substep (pool exhausted mid-substep)
                # defers most of it to the next substep, so only an absolute bound holds there
                @test abs(heating(r) - heating(ref)) < FT(0.1)
                @test abs(ice_gain(r) - ice_gain(ref)) < FT(0.15) * ice_gain(ref)
                if nsub == 3
                    @test q_v ≈ q_si1 rtol = FT(2e-2)
                    # net heating (reference +0.02..0.04 K) within 2 % of the gross phase-change heating (~1.2 K each way);
                    # measured 1.4 % at 40 s, 0.2 % at 60 s
                    gross = (Lv_over_cp * abs(ref.dq_lcl_dt) + Ls_over_cp * abs(ref.dq_icl_dt + ref.dq_sno_dt)) * Δt
                    @test abs(heating(r) - heating(ref)) < FT(0.02) * gross
                end
            end
        end
        # one 60 s substep would over-deposit without the vapor check: the check engages, the limiter does not
        st = BMT._linearized_implicit_step_factors(
            BMT.Microphysics1Moment(),
            mp,
            tps,
            ρ,
            T,
            FT(0),
            q_tot,
            q_lcl,
            q_icl,
            q_rai,
            q_sno,
            FT(60),
        )
        @test FT(0) < st.α_cap < FT(1)
        @test st.f_lim == FT(1)
    end

    @testset "LinearizedAverage - joint relaxation with liquid as the primary phase (fast liquid, slow ice)" begin
        # τ_liq = 3 s with N_0 = 1e5 (τ_ice of hours): the liquid holds the vapor at liquid saturation while ice and
        # snow slowly deposit (WBF with the liquid in control). The vapor must stay on liquid saturation for any
        # number of substeps and the step converges from below (the ice growth coefficient is held at its
        # start-of-substep value while the ice grows).
        mp = stiff_prescribed_ice_params(FT; N_0 = 1e5, τ_liq = 3.0)
        ρ = FT(0.8);
        T = FT(250)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_lcl = FT(3e-4);
        q_icl = FT(1e-5);
        q_rai = FT(0);
        q_sno = FT(0)
        q_tot = q_sl + q_lcl + q_icl
        Δt = FT(180)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
        args = (ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt)
        run(n) =
            BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), BMT.Microphysics1Moment(), mp, tps, args..., n)
        rs = map(run, (1, 3, 60, 600))
        ΔTs = map(heating, rs)
        for r in rs
            q_new =
                (q_lcl + r.dq_lcl_dt * Δt, q_icl + r.dq_icl_dt * Δt, q_rai + r.dq_rai_dt * Δt, q_sno + r.dq_sno_dt * Δt)
            T1 = T + heating(r)
            q_v = q_tot - sum(q_new)
            q_sl1 = TDI.saturation_vapor_specific_content_over_liquid(tps, T1, ρ)
            q_si1 = TDI.saturation_vapor_specific_content_over_ice(tps, T1, ρ)
            @test r.dq_lcl_dt < FT(0)                          # liquid evaporates
            @test r.dq_icl_dt + r.dq_sno_dt > FT(0)            # ice and snow grow
            @test q_v ≈ q_sl1 rtol = FT(2e-3)                  # the liquid keeps the vapor on liquid saturation
            @test q_v > FT(1.2) * q_si1                        # and hence well above ice saturation
            @test all(>=(FT(0)), q_new)
        end
        @test ΔTs[1] < ΔTs[2] < ΔTs[3] <= ΔTs[4] * FT(1.001)  # converges from below
        @test abs(ΔTs[1] - ΔTs[4]) < FT(0.3) * ΔTs[4]
        @test abs(ΔTs[2] - ΔTs[4]) < FT(0.15) * ΔTs[4]
    end

    @testset "LinearizedAverage - stiff sinks of every phase (subsaturated over ice with liquid, ice and snow)" begin
        # 250 K, RH_i 0.9: liquid evaporates (and freezes) while ice and snow first sublimate and then take
        # up the vapor the liquid released. One 60 s substep must land on ice saturation next to the converged
        # step, and no pool may go negative. (The ice/snow split of the uptake differs from the converged one
        # within a single substep - pools are not tracked inside it - the vapor and heating do not.)
        mp = stiff_prescribed_ice_params(FT)
        ρ = FT(0.8);
        T = FT(250)
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_lcl = FT(2e-4);
        q_icl = FT(3e-4);
        q_rai = FT(0);
        q_sno = FT(2e-4)
        q_tot = FT(0.9) * q_si + q_lcl + q_icl + q_sno
        Δt = FT(60)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
        args = (ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt)
        run(n) =
            BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverage(),
                BMT.Microphysics1Moment(),
                mp,
                tps,
                args...,
                n,
            )
        r1 = run(1);
        ref = run(600)
        @test heating(ref) < FT(0)                             # net cooling: the liquid evaporates
        @test abs(heating(r1) - heating(ref)) < FT(0.05) * abs(heating(ref))
        q_new =
            (
                q_lcl + r1.dq_lcl_dt * Δt,
                q_icl + r1.dq_icl_dt * Δt,
                q_rai + r1.dq_rai_dt * Δt,
                q_sno + r1.dq_sno_dt * Δt,
            )
        T1 = T + heating(r1)
        q_v = q_tot - sum(q_new)
        @test all(>=(FT(0)), q_new)
        @test q_new[1] < FT(1e-8)                              # liquid gone
        @test r1.dq_icl_dt < FT(0) && r1.dq_sno_dt > FT(0)     # net cloud ice decreases (ice → snow conversion dominates), snow grows
        @test q_v ≈ TDI.saturation_vapor_specific_content_over_ice(tps, T1, ρ) rtol = FT(2e-2)
    end

    @testset "LinearizedAverage - exactly ice-saturated mixed-phase air: deposition is not switched off by round-off" begin
        # q_tot = q*_ice + Σq gives δ_i = 0 to the last bit; the excess must be computed with the same vapor
        # expression as the rate functions, otherwise a 1-ulp difference reads as 'rate zero at nonzero excess'
        # and disables the ice for the whole substep (the liquid then supplies vapor nobody takes up).
        mp = stiff_prescribed_ice_params(FT)
        ρ = FT(0.8);
        T = FT(260)
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        q_lcl = FT(1e-4);
        q_icl = FT(1e-4);
        q_rai = FT(0);
        q_sno = FT(1e-4)
        Δt = FT(120)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        heating(r) = (Lv_over_cp * (r.dq_lcl_dt + r.dq_rai_dt) + Ls_over_cp * (r.dq_icl_dt + r.dq_sno_dt)) * Δt
        step(q_tot) = BMT._linearized_implicit_step(
            BMT.Microphysics1Moment(), mp, tps, ρ, T, FT(0), q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
        )
        q_tot0 = q_si + q_lcl + q_icl + q_sno
        r0 = step(q_tot0);
        r1 = step(q_tot0 * (one(FT) + FT(1e-6)))
        @test heating(r0) > FT(0.005)                         # WBF: liquid evaporates, ice deposits, net heating
        @test abs(heating(r0) - heating(r1)) < FT(0.005)      # continuous in q_tot
        q_v =
            q_tot0 - (q_lcl + r0.dq_lcl_dt * Δt) - (q_icl + r0.dq_icl_dt * Δt) - (q_sno + r0.dq_sno_dt * Δt) -
            r0.dq_rai_dt * Δt
        @test q_v ≈ TDI.saturation_vapor_specific_content_over_ice(tps, T + heating(r0), ρ) rtol = FT(2e-2)
    end

    @testset "LinearizedAverage - per-process relaxation option (PerProcessVaporRelaxation)" begin
        # plumbing: an option of Microphysics1MOptions (a model configuration choice of the host), default joint
        td = CP.create_toml_dict(
            FT;
            override_file = Dict("microphysics_max_latent_heating_rate" => Dict("value" => Inf, "type" => "float")),
        )
        @test CMP.Microphysics1MParams(td).processes.vapor_relaxation isa CMP.JointVaporRelaxation
        @test CMP.Microphysics1MParams(td; vapor_relaxation = CMP.PerProcessVaporRelaxation()).processes.vapor_relaxation isa
              CMP.PerProcessVaporRelaxation
        mp_j = stiff_prescribed_ice_params(FT)
        mp_i = stiff_prescribed_ice_params(FT; joint = false)
        Lv_over_cp = TDI.TD.Parameters.LH_v0(tps) / TDI.TD.Parameters.cp_d(tps)
        Ls_over_cp = TDI.TD.Parameters.LH_s0(tps) / TDI.TD.Parameters.cp_d(tps)
        # a single active process: the joint relaxation reduces exactly to the per-process time average
        ρ = FT(1);
        T = FT(285)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        args = (ρ, T, FT(0), FT(1.02) * q_sl + FT(3e-4), FT(3e-4), FT(0), FT(0), FT(0), FT(60))
        r_j = BMT._linearized_implicit_step(BMT.Microphysics1Moment(), mp_j, tps, args...)
        r_i = BMT._linearized_implicit_step(BMT.Microphysics1Moment(), mp_i, tps, args...)
        @test r_i.dq_lcl_dt ≈ r_j.dq_lcl_dt rtol = FT(1e-5)
        @test r_i.dq_rai_dt ≈ r_j.dq_rai_dt rtol = FT(1e-4)
        # the per-process transfer helper itself
        S, τ, Δt = FT(2e-6), FT(300), FT(60)
        # several stiff processes on the same excess (glaciating updraft): the per-process branch alternates
        # deposit / sublimate / deposit between substeps, the joint branch deposits monotonically; both stay
        # finite and non-negative (the same vapor check, limiter and positivity guard act on both)
        ρ = FT(0.6884);
        T = FT(266.55)
        q_tot = FT(8.129e-3)
        q0 = (FT(6.102e-4), FT(8.345e-4), FT(1.408e-5), FT(1.634e-3))
        Δts = FT(40)
        for (mp, label) in ((mp_j, :joint), (mp_i, :independent))
            q = q0;
            Tloc = T;
            ΔTs = FT[]
            for _ in 1:3
                r = BMT._linearized_implicit_step(BMT.Microphysics1Moment(), mp, tps, ρ, Tloc, FT(0), q_tot, q..., Δts)
                dq = (r.dq_lcl_dt, r.dq_icl_dt, r.dq_rai_dt, r.dq_sno_dt) .* Δts
                q = q .+ dq
                @test all(isfinite, q) && all(>=(FT(0)), q)
                ΔT = Lv_over_cp * (dq[1] + dq[3]) + Ls_over_cp * (dq[2] + dq[4])
                push!(ΔTs, ΔT);
                Tloc += ΔT
            end
            if label == :joint
                # deposits, then stays on saturation: residual sublimation < 2 % of the first substep (was 33 % for
                # the per-process form), i.e. no alternation
                @test ΔTs[1] > FT(0.5) && all(>(-FT(0.02) * ΔTs[1]), ΔTs)
            else
                @test ΔTs[1] > FT(0) && ΔTs[2] < -FT(0.1) && ΔTs[3] > FT(0.1)   # the alternation the joint form removes
            end
        end
    end

end

@noinline _splat_call(f::F, args::T) where {F, T <: Tuple} = f(args...)
function _allocated_after_warmup(f::F, args::T) where {F, T <: Tuple}
    _splat_call(f, args)
    return @allocated _splat_call(f, args)
end

# Strip dead-instruction `nothing` placeholders (Julia 1.10) and `--code-coverage`
# markers before checking that `code_typed` constant-folded a method body.
_is_ir_noop(@nospecialize(stmt)) =
    stmt === nothing || (stmt isa Expr && stmt.head === :code_coverage_effect)
_effective_ir_stmts(ci) = filter(!_is_ir_noop, ci.code)

# Exact match on zeros (`atol = 0`, preserving sign of zero via `===`) while allowing
# a few ulps of FMA/inlining rounding between guarded and unguarded active call sites.
_same_or_few_ulps(nt::NamedTuple, ref::NamedTuple, ::Type{FT}) where {FT} =
    keys(nt) === keys(ref) &&
    all(((a, b),) -> (a === b) || isapprox(a, b; rtol = 16 * eps(FT), atol = 0), zip(values(nt), values(ref)))

function test_1m_zero_rate_predicates_and_early_exit(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    T_freeze = TDI.T_freeze(tps)
    ϵ = CM.Utilities.ϵ_numerics(FT)
    s = BMT.Microphysics1Moment()

    @testset "no_rates - compile-time constant folding and truth table" begin
        @test :no_rates in names(BMT)

        # Generic fallback returns `false` at compile time for other schemes or signatures
        mp0 = CMP.Microphysics0MParams(FT)
        mp2 = CMP.Microphysics2MParams(FT; with_ice = false)
        @test (@inferred BMT.no_rates(BMT.Microphysics0Moment(), mp0, tps, T_freeze, FT(0), FT(0))) === false
        @test (@inferred BMT.no_rates(BMT.Microphysics2Moment(), mp2, tps, T_freeze)) === false
        ci_fb = only(code_typed(BMT.no_rates, Tuple{BMT.Microphysics0Moment, typeof(mp0), typeof(tps), FT, FT, FT}))[1]
        @test _effective_ir_stmts(ci_fb) == Any[Core.ReturnNode(false)]

        # Any enabled cloud-formation process compiles `no_rates` to `return false`
        cloud_param_sets = (
            CMP.Microphysics1MParams(FT),
            CMP.Microphysics1MParams(FT; cloud_ice_formation = nothing),
            CMP.Microphysics1MParams(
                FT;
                cloud_liquid_formation = nothing,
                cloud_ice_formation = CMP.ConstantTimescale(),
            ),
            CMP.Microphysics1MParams(
                FT;
                cloud_liquid_formation = nothing,
                cloud_ice_formation = CMP.PrescribedIceNumber(),
            ),
            CMP.Microphysics1MParams(
                FT;
                cloud_liquid_formation = nothing,
                cloud_ice_formation = CMP.TemperatureDependent(),
            ),
            CMP.Microphysics1MParams(
                FT;
                cloud_liquid_formation = nothing,
                cloud_ice_formation = CMP.TemperatureDependentIceNumber(),
            ),
        )
        for m in cloud_param_sets
            @test (@inferred BMT.no_rates(s, m, tps, T_freeze, FT(0), FT(0), FT(0), FT(0))) === false
            @test (@inferred BMT.no_rates(s, m, tps, T_freeze, FT(0), FT(0), FT(0), FT(0), FT(0))) === false
            ci8 = only(code_typed(BMT.no_rates, Tuple{typeof(s), typeof(m), typeof(tps), FT, FT, FT, FT, FT}))[1]
            ci9 = only(code_typed(BMT.no_rates, Tuple{typeof(s), typeof(m), typeof(tps), FT, FT, FT, FT, FT, FT}))[1]
            @test _effective_ir_stmts(ci8) == Any[Core.ReturnNode(false)]
            @test _effective_ir_stmts(ci9) == Any[Core.ReturnNode(false)]
        end

        # Without cloud formation: species, temperature, `ϵ_precip`, and process-option truth table
        mp_precip = CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing, cloud_ice_formation = nothing)
        for T_hi in (T_freeze - FT(15), T_freeze, T_freeze + FT(15))
            @test (@inferred BMT.no_rates(s, mp_precip, tps, T_hi, FT(0), FT(0), FT(0), FT(0))) === true
            @test BMT.no_rates(s, mp_precip, tps, T_hi, -FT(1e-7), -FT(1e-7), ϵ, ϵ) === true
            @test BMT.no_rates(s, mp_precip, tps, T_hi, nextfloat(FT(0)), FT(0), FT(0), FT(0)) === false
            @test BMT.no_rates(s, mp_precip, tps, T_hi, FT(0), nextfloat(FT(0)), FT(0), FT(0)) === false
            @test BMT.no_rates(s, mp_precip, tps, T_hi, FT(0), FT(0), nextfloat(ϵ), FT(0)) === false
            @test BMT.no_rates(s, mp_precip, tps, T_hi, FT(0), FT(0), FT(0), nextfloat(ϵ)) === false
            # `ϵ_precip = 0` for subgrid precipitation placement
            @test (@inferred BMT.no_rates(s, mp_precip, tps, T_hi, FT(0), FT(0), FT(0), FT(0), FT(0))) === true
            @test BMT.no_rates(s, mp_precip, tps, T_hi, FT(0), FT(0), ϵ / 2, FT(0), FT(0)) === false
            @test BMT.no_rates(s, mp_precip, tps, T_hi, FT(0), FT(0), FT(0), ϵ / 2, FT(0)) === false
        end

        mp_no_revap = CMP.Microphysics1MParams(
            FT;
            cloud_liquid_formation = nothing,
            cloud_ice_formation = nothing,
            rain_condensation_evaporation = nothing,
        )
        @test BMT.no_rates(s, mp_no_revap, tps, T_freeze + FT(5), FT(0), FT(0), FT(1e-3), FT(0)) === true
        @test BMT.no_rates(s, mp_no_revap, tps, T_freeze - FT(5), FT(0), FT(0), FT(1e-3), FT(1e-3)) === false

        mp_no_svap = CMP.Microphysics1MParams(
            FT;
            cloud_liquid_formation = nothing,
            cloud_ice_formation = nothing,
            snow_deposition_sublimation = nothing,
        )
        @test BMT.no_rates(s, mp_no_svap, tps, T_freeze - FT(5), FT(0), FT(0), FT(0), FT(1e-3)) === true
        @test BMT.no_rates(s, mp_no_svap, tps, T_freeze, FT(0), FT(0), FT(0), FT(1e-3)) === true
        @test BMT.no_rates(s, mp_no_svap, tps, nextfloat(T_freeze), FT(0), FT(0), FT(0), FT(1e-3)) === false

        mp_no_svap_melt = CMP.Microphysics1MParams(
            FT;
            cloud_liquid_formation = nothing,
            cloud_ice_formation = nothing,
            snow_deposition_sublimation = nothing,
            snow_melt = nothing,
        )
        @test BMT.no_rates(s, mp_no_svap_melt, tps, T_freeze + FT(10), FT(0), FT(0), FT(0), FT(1e-3)) === true

        mp_no_precip_procs = CMP.Microphysics1MParams(
            FT;
            cloud_liquid_formation = nothing,
            cloud_ice_formation = nothing,
            rain_condensation_evaporation = nothing,
            snow_deposition_sublimation = nothing,
            rain_snow_accretion = nothing,
        )
        @test BMT.no_rates(s, mp_no_precip_procs, tps, T_freeze, FT(0), FT(0), FT(1e-3), FT(1e-3)) === true
        @test BMT.no_rates(s, mp_no_precip_procs, tps, nextfloat(T_freeze), FT(0), FT(0), FT(1e-3), FT(1e-3)) === false
    end

    @testset "early exit - soundness and bit-identity across states and options" begin
        limits = Dict(
            "temperature_cloud_ice_deposition_max" => Dict("value" => 268.15, "type" => "float"),
            "temperature_cloud_ice_vapor_nucleation" => Dict("value" => 248.15, "type" => "float"),
        )
        param_sets = (
            CMP.Microphysics1MParams(FT),
            CMP.Microphysics1MParams(
                FT;
                cloud_ice_formation = CMP.PrescribedIceNumber(),
                vapor_relaxation = CMP.PerProcessVaporRelaxation(),
            ),
            CMP.Microphysics1MParams(
                CP.create_toml_dict(FT; override_file = limits);
                cloud_ice_formation = CMP.TemperatureDependentIceNumber(),
            ),
            CMP.Microphysics1MParams(
                FT;
                cloud_ice_formation = CMP.TemperatureDependent(),
                rain_autoconversion = CMP.PrescribedNd(),
                snow_autoconversion = CMP.WithSupersaturation(),
                snow_deposition_sublimation = CMP.DepositionWithoutCloudCondensate(),
            ),
            CMP.Microphysics1MParams(
                FT;
                rain_autoconversion = CMP.KK2000Autoconversion(),
                cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
                snow_deposition_sublimation = CMP.SublimationOnly(),
            ),
            CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing, cloud_ice_formation = nothing),
            CMP.Microphysics1MParams(
                FT;
                cloud_liquid_formation = nothing,
                cloud_ice_formation = nothing,
                rain_condensation_evaporation = nothing,
                snow_deposition_sublimation = nothing,
            ),
        )

        ρ, w, Δt, nsub = FT(0.9), FT(0.5), FT(57), 3
        T_vals = (FT(225), FT(245), FT(260), T_freeze, T_freeze + FT(0.005), T_freeze + FT(8))
        cond_states = (
            (-FT(1e-7), -FT(1e-7), -FT(1e-7), -FT(1e-7)),
            (FT(0), FT(0), FT(0), FT(0)),
            (FT(0), FT(0), ϵ, ϵ),
            (FT(0), FT(0), nextfloat(ϵ), FT(0)),
            (FT(0), FT(0), FT(0), nextfloat(ϵ)),
            (nextfloat(FT(0)), FT(0), FT(0), FT(0)),
            (FT(0), nextfloat(FT(0)), FT(0), FT(0)),
            (FT(0), FT(0), FT(0), FT(2e-4)),
            (FT(2e-4), FT(0), FT(0), FT(0)),
            (FT(2e-4), FT(1e-4), FT(1e-4), FT(2e-4)),
        )

        n_no_rates = 0
        n_clear_sub = 0
        n_active = 0
        for mp_ in param_sets
            z_plain =
                BMT._zero_output_1m(BMT.Instantaneous(), mp_, tps, ρ, T_freeze, w, FT(0), FT(0), FT(0), FT(0), FT(0))
            z_inst_v = BMT._zero_output_1m(
                BMT.InstantaneousVerbose(),
                mp_,
                tps,
                ρ,
                T_freeze,
                w,
                FT(0),
                FT(0),
                FT(0),
                FT(0),
                FT(0),
            )
            z_lin_v = BMT._zero_output_1m(
                BMT.LinearizedAverageVerbose(),
                mp_,
                tps,
                ρ,
                T_freeze,
                w,
                FT(0),
                FT(0),
                FT(0),
                FT(0),
                FT(0),
            )
            for T in T_vals
                q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
                q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
                qv_vals = (
                    FT(0),
                    FT(0.8) * min(q_sl, q_si),
                    q_si,
                    nextfloat(q_si),
                    q_sl,
                    nextfloat(q_sl),
                    FT(1.1) * max(q_sl, q_si),
                )
                for (q_lcl, q_icl, q_rai, q_sno) in cond_states
                    q_cond = max(FT(0), q_lcl) + max(FT(0), q_icl) + max(FT(0), q_rai) + max(FT(0), q_sno)
                    q_max = max(FT(0), q_lcl, q_icl, q_rai, q_sno)
                    nr = BMT.no_rates(s, mp_, tps, T, q_lcl, q_icl, q_rai, q_sno)
                    for qv in qv_vals
                        q_tot = qv + q_cond
                        cs = BMT._clear_and_subsaturated_1m(mp_, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno)
                        args = (s, mp_, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
                        inst = BMT.bulk_microphysics_tendencies(BMT.Instantaneous(), args...)
                        inst_v = BMT.bulk_microphysics_tendencies(BMT.InstantaneousVerbose(), args...)
                        lin = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), args..., Δt, nsub)
                        lin_v = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverageVerbose(), args..., Δt, nsub)

                        # The methods that take the precipitation state give the same tendencies
                        ps = BMT.precipitation_state(mp_, ρ, q_rai, q_sno)
                        @test BMT.bulk_microphysics_tendencies(BMT.Instantaneous(), args..., ps) === inst
                        @test BMT.bulk_microphysics_tendencies(BMT.InstantaneousVerbose(), args..., ps) === inst_v
                        lin_ps = BMT.bulk_microphysics_tendencies(BMT.LinearizedAverage(), args..., Δt, nsub, ps)
                        lin_v_ps =
                            BMT.bulk_microphysics_tendencies(BMT.LinearizedAverageVerbose(), args..., Δt, nsub, ps)
                        @test lin_ps === lin && lin_v_ps === lin_v

                        ref_inst = BMT._instantaneous_1m(BMT.Instantaneous(), args..., ps)
                        ref_inst_v = BMT._instantaneous_1m(BMT.InstantaneousVerbose(), args..., ps)
                        lin_args = (mp_, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, nsub, nothing)
                        ref_lin = BMT._linearized_average_1m(BMT.LinearizedAverage(), lin_args...)
                        ref_lin_v = BMT._linearized_average_1m(BMT.LinearizedAverageVerbose(), lin_args...)

                        # Instantaneous modes agree with `_instantaneous_1m` everywhere
                        @test _same_or_few_ulps(inst, ref_inst, FT)
                        @test _same_or_few_ulps(inst_v, ref_inst_v, FT)

                        if nr || cs
                            nr ? (n_no_rates += 1) : (n_clear_sub += 1)
                            src = BMT._microphysics_source_terms(args...)
                            @test all(t -> iszero(t.S), values(src))
                            @test inst === z_plain && inst_v === z_inst_v
                            @test lin === z_plain
                            @test lin_v === z_lin_v
                            tol_round = 4 * eps(q_max) / Δt
                            @test all(v -> abs(v) <= tol_round, values(ref_lin))
                            @test all(v -> abs(v) <= tol_round, values(ref_lin_v))
                        else
                            n_active += 1
                            @test _same_or_few_ulps(lin, ref_lin, FT)
                            @test _same_or_few_ulps(lin_v, ref_lin_v, FT)
                        end
                    end
                end
            end
        end
        @test n_no_rates > 0 && n_clear_sub > 0 && n_active > 0
    end

    @testset "early exit - type stability, ForwardDiff Duals, and allocations" begin
        mp_def = CMP.Microphysics1MParams(FT)
        mp_nocloud = CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing, cloud_ice_formation = nothing)
        ρ, T, w, Δt = FT(1.1), T_freeze + FT(5), FT(0.2), FT(60)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

        d(x, ∂ = one(FT)) = FD.Dual{:bmt_1m_ad}(FT(x), FT(∂))
        DT = typeof(d(0))

        for mp_ in (mp_def, mp_nocloud),
            (q_tot, q_lcl, q_icl, q_rai, q_sno) in (
                (FT(0.5) * q_sl, FT(0), FT(0), FT(0), FT(0)),
                (FT(1.05) * q_sl + FT(5e-4), FT(2e-4), FT(1e-4), FT(1e-4), FT(1e-4)),
            )

            base = (ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
            for mode in (
                BMT.Instantaneous(),
                BMT.InstantaneousVerbose(),
                BMT.LinearizedAverage(),
                BMT.LinearizedAverageVerbose(),
            )
                tail = mode isa Union{BMT.Instantaneous, BMT.InstantaneousVerbose} ? () : (Δt, 2)
                r_ft = @inferred BMT.bulk_microphysics_tendencies(mode, s, mp_, tps, base..., tail...)
                @test all(v -> v isa FT, values(r_ft))

                # A Float64 `Δt` with Float32 (or Dual{..., Float32}) state must not promote tendencies to Float64
                if mode isa Union{BMT.LinearizedAverage, BMT.LinearizedAverageVerbose}
                    r_f64_dt = @inferred BMT.bulk_microphysics_tendencies(mode, s, mp_, tps, base..., Float64(Δt), 2)
                    @test typeof(r_f64_dt) === typeof(r_ft)
                    r_dual_f64_dt = @inferred BMT.bulk_microphysics_tendencies(
                        mode, s, mp_, tps, d(base[1]), base[2:end]..., Float64(Δt), 2,
                    )
                    @test all(v -> v isa DT, values(r_dual_f64_dt))
                end

                # All-Dual and mixed real/Dual argument combinations share one concrete return type
                r_all = @inferred BMT.bulk_microphysics_tendencies(mode, s, mp_, tps, map(d, base)..., tail...)
                @test all(v -> v isa DT, values(r_all))
                for idx in (1, 2, 3, 5) # ρ, T, w, q_lcl seeded individually; full slot sweep in return_type_tests.jl
                    mixed = ntuple(j -> j == idx ? d(base[j]) : base[j], length(base))
                    r_mix = @inferred BMT.bulk_microphysics_tendencies(mode, s, mp_, tps, mixed..., tail...)
                    @test typeof(r_mix) === typeof(r_all)
                end

                # Zero heap allocations after warmup (skipped under coverage or forced bounds checking)
                if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds != 1
                    allocs =
                        _allocated_after_warmup(BMT.bulk_microphysics_tendencies, (mode, s, mp_, tps, base..., tail...))
                    @test allocs == 0
                end
            end
        end

        if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds != 1
            @test _allocated_after_warmup(BMT.no_rates, (s, mp_nocloud, tps, T, FT(0), FT(0), FT(0), FT(0))) == 0
        end

        # Boundary right-derivatives: `Dual(0, +1)`, `Dual(q_sl, +1)`, and `Dual(T_freeze, +1)` take the active branch
        mp_pnd = CMP.Microphysics1MParams(
            FT;
            cloud_liquid_formation = nothing,
            cloud_ice_formation = nothing,
            rain_autoconversion = CMP.PrescribedNd(),
        )
        τ_acnv = CM1.rain_autoconversion_timescale(CMP.PrescribedNd(), mp_pnd)
        d_inst = FD.derivative(
            ql -> BMT.bulk_microphysics_tendencies(
                BMT.Instantaneous(), s, mp_pnd, tps, ρ, T, w, FT(0.5) * q_sl + ql, ql, FT(0), FT(0), FT(0),
            ).dq_rai_dt,
            FT(0),
        )
        @test d_inst ≈ inv(τ_acnv) rtol = 10 * eps(FT)

        dq_lcl_dqt_inst = FD.derivative(
            qt -> BMT.bulk_microphysics_tendencies(
                BMT.Instantaneous(), s, mp_def, tps, ρ, T, w, qt, FT(0), FT(0), FT(0), FT(0),
            ).dq_lcl_dt,
            q_sl,
        )
        @test dq_lcl_dqt_inst > FT(0)

        dq_lcl_dqt_lin = FD.derivative(
            qt -> BMT.bulk_microphysics_tendencies(
                BMT.LinearizedAverage(), s, mp_def, tps, ρ, T, w, qt, FT(0), FT(0), FT(0), FT(0), Δt, 2,
            ).dq_lcl_dt,
            q_sl,
        )
        @test dq_lcl_dqt_lin > FT(0)

        mp_sno_only = CMP.Microphysics1MParams(
            FT;
            cloud_liquid_formation = nothing,
            cloud_ice_formation = nothing,
            rain_condensation_evaporation = nothing,
            snow_deposition_sublimation = nothing,
        )
        dT_melt = FD.derivative(
            Tmp -> BMT.bulk_microphysics_tendencies(
                BMT.Instantaneous(), s, mp_sno_only, tps, ρ, Tmp, w, FT(1e-3), FT(0), FT(0), FT(0), FT(1e-4),
            ).dq_rai_dt,
            T_freeze,
        )
        @test dT_melt > FT(0)
    end
end

function test_1m_precipitation_state(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    T_freeze = TDI.T_freeze(tps)
    s = BMT.Microphysics1Moment()
    mp_amip = CMP.Microphysics1MParams(
        FT;
        cloud_ice_formation = CMP.TemperatureDependentIceNumber(),
        snow_deposition_sublimation = CMP.DepositionWithoutCloudCondensate(),
    )

    @testset "precipitation state - quantities" begin
        ρ, q_rai, q_sno = FT(1.1), FT(2e-4), FT(1e-4)
        ps = @inferred BMT.precipitation_state(mp_amip, ρ, q_rai, q_sno)
        @test keys(ps) === (
            :λ_inv_rai, :n0_rai, :v0_rai, :λ_inv_sno, :n0_sno, :v0_sno,
            :accr_pow_rai, :accr_pow_sno, :v_t_rai, :v_t_sno, :vent_rai, :vent_sno,
        )
        @test all(v -> v isa FT && isfinite(v) && v > 0, values(ps))
        @test ps.λ_inv_rai === CM1.lambda_inverse(mp_amip.precip.rain.pdf, mp_amip.precip.rain.mass, q_rai, ρ)
        @test ps.v_t_rai === CM1.terminal_velocity(mp_amip.precip.rain, mp_amip.terminal_velocity.rain, ρ, q_rai)
        @test ps.v_t_sno === CM1.terminal_velocity(mp_amip.precip.snow, mp_amip.terminal_velocity.snow, ρ, q_sno)
        # negative contents are clamped to zero, as in the tendencies
        @test BMT.precipitation_state(mp_amip, ρ, -FT(1e-7), -FT(1e-9)) ===
              BMT.precipitation_state(mp_amip, ρ, FT(0), FT(0))
        if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds != 1
            @test _allocated_after_warmup(BMT.precipitation_state, (mp_amip, ρ, q_rai, q_sno)) == 0
        end
    end

    @testset "precipitation state - shared by the states of a cell" begin
        # As at the nodes of a subgrid-scale quadrature: one air density, vertical velocity, rain and snow, and
        # states of temperature, total water and cloud condensate on both sides of freezing and of saturation
        param_sets = (
            mp_amip,
            CMP.Microphysics1MParams(FT),
            CMP.Microphysics1MParams(FT; vapor_relaxation = CMP.PerProcessVaporRelaxation()),
            CMP.Microphysics1MParams(
                FT;
                rain_autoconversion = CMP.KK2000Autoconversion(),
                cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
                snow_autoconversion = CMP.WithSupersaturation(),
            ),
            CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing, cloud_ice_formation = nothing),
        )
        ρ, w, Δt = FT(0.8), FT(0.4), FT(120)
        precip = ((FT(0), FT(0)), (FT(3e-4), FT(0)), (FT(0), FT(2e-4)), (FT(3e-4), FT(2e-4)), (-FT(1e-9), FT(5e-5)))
        nodes = (
            (T_freeze - FT(20), FT(0.9), FT(0), FT(1e-4)),
            (T_freeze - FT(3), FT(1.02), FT(2e-4), FT(5e-5)),
            (T_freeze + FT(0.5), FT(0.7), FT(1e-4), FT(1e-5)),
            (T_freeze + FT(10), FT(1.05), FT(5e-4), FT(0)),
            (T_freeze + FT(10), FT(0.5), FT(0), FT(0)),
        )
        for mp_ in param_sets, (q_rai, q_sno) in precip
            ps = BMT.precipitation_state(mp_, ρ, q_rai, q_sno)
            for (T, rh, q_lcl, q_icl) in nodes
                q_tot = rh * TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ) + q_lcl + q_icl
                args = (s, mp_, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
                for mode in (BMT.Instantaneous(), BMT.InstantaneousVerbose())
                    @test BMT.bulk_microphysics_tendencies(mode, args..., ps) ===
                          BMT.bulk_microphysics_tendencies(mode, args...)
                end
                for mode in (BMT.LinearizedAverage(), BMT.LinearizedAverageVerbose()), nsub in (1, 2, 3)
                    @test BMT.bulk_microphysics_tendencies(mode, args..., Δt, nsub, ps) ===
                          BMT.bulk_microphysics_tendencies(mode, args..., Δt, nsub)
                end
            end
        end
    end

    @testset "precipitation state - type stability and allocations" begin
        ρ, T, w, Δt = FT(1.1), T_freeze - FT(2), FT(0.2), FT(60)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        base = (ρ, T, w, FT(1.02) * q_sl + FT(5e-4), FT(2e-4), FT(1e-4), FT(1e-4), FT(1e-4))
        ps = BMT.precipitation_state(mp_amip, ρ, base[7], base[8])
        for mode in (
            BMT.Instantaneous(),
            BMT.InstantaneousVerbose(),
            BMT.LinearizedAverage(),
            BMT.LinearizedAverageVerbose(),
        )
            tail = mode isa Union{BMT.Instantaneous, BMT.InstantaneousVerbose} ? (ps,) : (Δt, 2, ps)
            r = @inferred BMT.bulk_microphysics_tendencies(mode, s, mp_amip, tps, base..., tail...)
            @test all(v -> v isa FT, values(r))
            if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds != 1
                @test _allocated_after_warmup(
                    BMT.bulk_microphysics_tendencies,
                    (mode, s, mp_amip, tps, base..., tail...),
                ) ==
                      0
            end
        end
    end
end

###
### 2M tendencies and derivatives tests
###

function test_bulk_microphysics_2m_tendencies(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics2MParams(FT; with_ice = false)

    T_freeze = TDI.T_freeze(tps)

    @testset "BulkMicrophysicsTendencies 2M - Autoconversion" begin
        ρ = FT(1.2)
        T = T_freeze + FT(10)
        q_lcl = FT(2e-3)  # Above threshold
        q_rai = FT(0)
        n_lcl = FT(1e8)
        n_rai = FT(0)
        q_tot = get_saturated_q_tot(tps, T, ρ, q_lcl, FT(0), q_rai, FT(0))

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp,
            tps,
            ρ,
            T,
            q_tot,
            q_lcl,
            n_lcl,
            q_rai,
            n_rai,
        )

        @test tendencies.dq_lcl_dt < FT(0)  # Cloud decreases
        @test tendencies.dq_rai_dt > FT(0)  # Rain increases
    end

    @testset "BulkMicrophysicsTendencies 2M - Condensation and Evaporation" begin
        ρ = FT(1.2)
        T = T_freeze + FT(10)
        q_lcl = FT(0)
        q_rai = FT(0)
        n_lcl = FT(1e8)
        n_rai = FT(0)

        # Test 1: Supersaturated (condensation)
        q_vap_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_tot_super = q_vap_sat * FT(1.05)

        tend_cond = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp, tps, ρ, T, q_tot_super, q_lcl, n_lcl, q_rai, n_rai,
        )
        @test tend_cond.dq_lcl_dt > FT(0)  # Cloud increases

        # Test 2: Subsaturated (evaporation)
        q_lcl = FT(1e-3)
        q_tot_sub = q_vap_sat * FT(0.8) + q_lcl

        tend_evap = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp, tps, ρ, T, q_tot_sub, q_lcl, n_lcl, q_rai, n_rai,
        )
        @test tend_evap.dq_lcl_dt < FT(0)  # Cloud decreases
    end

    @testset "BulkMicrophysicsTendencies 2M - Type stability" begin
        ρ = FT(1.2)
        T = T_freeze + FT(5)

        # Note: underlying CM2 functions have some Float32 type instability,
        # so we only test that the return is a NamedTuple with correct keys
        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp,
            tps,
            ρ,
            T,
            FT(0.01),   # q_tot
            FT(1e-3),   # q_lcl
            FT(1e8),    # n_lcl
            FT(1e-4),   # q_rai
            FT(1e4),    # n_rai
        )
        @test tendencies isa @NamedTuple{
            dq_lcl_dt::FT,
            dn_lcl_dt::FT,
            dq_rai_dt::FT,
            dn_rai_dt::FT,
            dq_ice_dt::FT,
            dq_rim_dt::FT,
            db_rim_dt::FT,
            dn_lcl_activation_dt::FT,
        }
        # Ice tendencies should be zero for 2M mode
        @test tendencies.dq_ice_dt == FT(0)
        @test tendencies.dq_rim_dt == FT(0)
        @test tendencies.db_rim_dt == FT(0)
        # Default NoActivation scheme yields zero activation tendency
        @test tendencies.dn_lcl_activation_dt == FT(0)
    end
end

###
### P3 tendencies tests
###

function test_bulk_microphysics_p3_tendencies(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics2MParams(FT; with_ice = true, is_limited = true)

    # Extract individual parameters for direct testing
    pdf_c = mp.ice.cloud_pdf
    pdf_r = mp.ice.rain_pdf
    T_freeze = TDI.T_freeze(tps)

    @testset "BulkMicrophysicsTendencies P3 - Warm rain processes" begin
        # Test that P3 includes 2M warm rain processes
        ρ = FT(1.2)
        T = T_freeze + FT(10)  # Above freezing
        q_lcl = FT(2e-3)  # Significant cloud liquid
        n_lcl = FT(1e8 / ρ)  # 100/mg
        q_rai = FT(0)
        n_rai = FT(0)
        q_ice = FT(0)  # No ice
        n_ice = FT(0)
        q_rim = FT(0)
        b_rim = FT(0)
        q_tot = get_saturated_q_tot(tps, T, ρ, q_lcl, q_ice + q_rim, q_rai, FT(0))

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp,
            tps,
            ρ,
            T,
            q_tot,
            q_lcl,
            n_lcl,
            q_rai,
            n_rai,
            q_ice,
            n_ice,
            q_rim,
            b_rim,
        )

        # Autoconversion from cloud to rain should occur
        @test tendencies.dq_lcl_dt < FT(0)  # Cloud decreases
        @test tendencies.dq_rai_dt > FT(0)  # Rain increases
        @test tendencies.dn_rai_dt > FT(0)  # Rain number increases
    end

    @testset "BulkMicrophysicsTendencies P3 - Ice melting" begin
        # Ice should melt above freezing
        ρ = FT(1.2)
        T = T_freeze + FT(5)  # Above freezing
        q_lcl = FT(0)
        n_lcl = FT(0)
        q_rai = FT(0)
        n_rai = FT(0)
        q_ice = FT(1e-4)  # Some ice
        n_ice = FT(2e5) / ρ  # Ice number per kg
        q_rim = FT(0.5e-4)  # Some rime
        b_rim = FT(1e-7)  # Rime volume
        q_tot = get_saturated_q_tot(tps, T, ρ, q_lcl, q_ice + q_rim, q_rai, FT(0))

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp,
            tps,
            ρ,
            T,
            q_tot,
            q_lcl,
            n_lcl,
            q_rai,
            n_rai,
            q_ice,
            n_ice,
            q_rim,
            b_rim,
        )

        # Ice should decrease due to melting
        @test tendencies.dq_ice_dt < FT(0)
        # Rain should increase from melted ice
        @test tendencies.dq_rai_dt > FT(0)
    end

    @testset "BulkMicrophysicsTendencies P3 - Liquid-ice collisions" begin
        # Ice collecting cloud liquid below freezing
        ρ = FT(1.2)
        T = T_freeze - FT(10)  # Below freezing
        q_lcl = FT(1e-3)  # Cloud liquid
        n_lcl = FT(1e8) / ρ
        q_rai = FT(1e-5)  # Some rain
        n_rai = FT(1e5) / ρ
        q_ice = FT(1e-4)
        n_ice = FT(2e5) / ρ
        q_rim = FT(0.5e-4)
        b_rim = FT(1e-7)
        q_tot = get_saturated_q_tot(tps, T, ρ, q_lcl, q_ice, q_rai, FT(0))

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp,
            tps,
            ρ,
            T,
            q_tot,
            q_lcl,
            n_lcl,
            q_rai,
            n_rai,
            q_ice,
            n_ice,
            q_rim,
            b_rim,
        )

        # Cloud liquid should decrease (collected by ice)
        @test tendencies.dq_lcl_dt < FT(0)
        # Ice should increase from riming
        @test tendencies.dq_ice_dt >= FT(0)
    end

    @testset "BulkMicrophysicsTendencies P3 - Return finiteness" begin
        ρ = FT(1.2)
        T = T_freeze - FT(5)
        q_tot = FT(0.015)
        q_lcl = FT(1e-3)
        n_lcl = FT(1e8) / ρ
        q_rai = FT(1e-4)
        n_rai = FT(1e5) / ρ
        q_ice = FT(1e-4)
        n_ice = FT(2e5) / ρ
        q_rim = FT(0.3e-4)
        b_rim = FT(5e-8)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(),
            mp,
            tps,
            ρ,
            T,
            q_tot,
            q_lcl,
            n_lcl,
            q_rai,
            n_rai,
            q_ice,
            n_ice,
            q_rim,
            b_rim,
        )

        @test isfinite(tendencies.dq_lcl_dt)
        @test isfinite(tendencies.dn_lcl_dt)
        @test isfinite(tendencies.dq_rai_dt)
        @test isfinite(tendencies.dn_rai_dt)
        @test isfinite(tendencies.dq_ice_dt)
        @test isfinite(tendencies.dq_rim_dt)
        @test isfinite(tendencies.db_rim_dt)
    end

    @testset "BulkMicrophysicsTendencies P3 - Type stability" begin
        ρ = FT(1.2)
        T = T_freeze - FT(5)
        q_tot = FT(0.015)
        q_lcl = FT(1e-3)
        n_lcl = FT(1e8) / ρ
        q_rai = FT(1e-4)
        n_rai = FT(1e5) / ρ
        q_ice = FT(1e-4)
        n_ice = FT(2e5) / ρ
        q_rim = FT(0.3e-4)
        b_rim = FT(5e-8)

        tendencies = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(), mp, tps, ρ, T, q_tot,
            q_lcl, n_lcl, q_rai, n_rai,
            q_ice, n_ice, q_rim, b_rim,
        )

        # Check that we get the expected NamedTuple type
        @test tendencies isa @NamedTuple{
            dq_lcl_dt::FT, dn_lcl_dt::FT, dq_rai_dt::FT, dn_rai_dt::FT,
            dq_ice_dt::FT, dn_ice_dt::FT, dq_rim_dt::FT, db_rim_dt::FT,
            dn_lcl_activation_dt::FT,
        }
    end
end

@testset "Bulk Microphysics Tendencies ($FT)" for FT in (Float64, Float32)
    test_bulk_microphysics_0m_tendencies(FT)
    test_bulk_microphysics_1m_tendencies(FT)
    test_linearized_bulk_microphysics_1m_tendencies(FT)
    test_1m_zero_rate_predicates_and_early_exit(FT)
    test_1m_precipitation_state(FT)
    test_bulk_microphysics_2m_tendencies(FT)
    test_bulk_microphysics_p3_tendencies(FT)
end

@testset "Bulk Microphysics Tendencies 2M - Float32 agrees with Float64 at small contents" begin
    params = Dict(
        FT => (
            tps = TDI.TD.Parameters.ThermodynamicsParameters(FT),
            warm = CMP.Microphysics2MParams(FT; with_ice = false),
            cold = CMP.Microphysics2MParams(FT; with_ice = true, is_limited = true),
        ) for FT in (Float32, Float64)
    )
    function tendencies(FT, q_lcl, q_rai, q_ice)
        (; tps, warm, cold) = params[FT]
        t_warm = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(), warm, tps,
            FT(1), FT(285), FT(q_lcl + q_rai + 0.008), FT(q_lcl), FT(1e8), FT(q_rai), FT(q_rai / 1e-9),
        )
        t_cold = BMT.bulk_microphysics_tendencies(
            BMT.Microphysics2Moment(), cold, tps,
            FT(1), FT(260), FT(q_lcl + q_ice + 0.0015), FT(q_lcl), FT(1e8), FT(0), FT(0),
            FT(q_ice), FT(q_ice / 1e-11), FT(0), FT(0), FT(log(1e5)),
        )
        return (; t_warm.dq_rai_dt, t_warm.dn_rai_dt, t_cold.dn_ice_dt)
    end
    for q_lcl in (1e-8, 1e-7, 1e-6), q_rai in (0, 1e-8, 1e-7), q_ice in (1e-9, 1e-8, 1e-7)
        t32, t64 = tendencies(Float32, q_lcl, q_rai, q_ice), tendencies(Float64, q_lcl, q_rai, q_ice)
        for k in keys(t64)
            @test t32[k] ≈ t64[k] rtol = 1e-4
        end
    end
end
nothing
