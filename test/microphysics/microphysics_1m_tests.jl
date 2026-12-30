import Test as TT

import ClimaParams as CP

import CloudMicrophysics as CM
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Common as CMC
import CloudMicrophysics.Microphysics1M as CM1

function test_microphysics1M(FT)

    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    aps = CMP.AirProperties(FT)

    rain = CMP.Rain(FT)
    snow = CMP.Snow(FT)
    ice = CMP.CloudIce(FT)
    liquid = CMP.CloudLiquid(FT)

    mp = CMP.Microphysics1MParams(FT)

    Ch2022 = CMP.Chen2022VelType(FT)
    blk1mvel = CMP.Blk1MVelType(FT)

    TT.@testset "Mask selected processes without rebuilding parameter data" begin
        mask = Val((:rain_autoconversion, :cloud_ice_formation))
        masked = TT.@inferred CMP.without_processes(mp, mask)
        TT.@test CMP.without_processes(masked, mask) === masked
        TT.@test CMP.without_processes(mp, Val(())) === mp
        TT.@test masked.terminal_velocity === mp.terminal_velocity
        TT.@test masked.max_latent_heating_rate === mp.max_latent_heating_rate
        for name in propertynames(mp.process_params)
            disabled = name in (:rain_autoconversion, :cloud_ice_formation)
            for group in (:processes, :process_params)
                original = getproperty(getproperty(mp, group), name)
                TT.@test getproperty(getproperty(masked, group), name) === (disabled ? nothing : original)
            end
        end
        TT.@test_throws ArgumentError CMP.without_processes(mp, Val((:unknown,)))
    end

    TT.@testset "1M_microphysics RainFallSpeed" begin
        # eq. 5d in [Grabowski1996](@cite)
        function terminal_velocity_empir(
            q_rai::FT,
            q_tot::FT,
            ρ::FT,
            ρ_air_ground::FT,
        ) where {FT <: Real}
            rr = q_rai / (1 - q_tot)
            vel =
                FT(14.34) * ρ_air_ground^FT(0.5) * ρ^-FT(0.3654) * rr^FT(0.1346)
            return vel
        end

        # some example values
        q_rain_range = range(FT(1e-8), stop = FT(5e-3), length = 10)
        ρ_air, q_tot, ρ_air_ground = FT(1.2), FT(20 * 1e-3), FT(1.22)

        for q_rai in q_rain_range
            TT.@test CM1.terminal_velocity(rain, blk1mvel.rain, ρ_air, q_rai) ≈
                     terminal_velocity_empir(q_rai, q_tot, ρ_air, ρ_air_ground) atol =
                0.2 * terminal_velocity_empir(q_rai, q_tot, ρ_air, ρ_air_ground)
        end
    end

    TT.@testset "1M_microphysics - Chen 2022 rain terminal velocity" begin
        #setup
        ρ = FT(1.2)
        q_rai = FT(5e-4)

        #action
        vt_rai = CM1.terminal_velocity(rain, Ch2022.rain, ρ, q_rai)
        v_bigger = CM1.terminal_velocity(rain, Ch2022.rain, ρ, q_rai * 2)

        #test
        TT.@test vt_rai ≈ 4.649821627948085 rtol = 1e-5
        TT.@test CM1.terminal_velocity(rain, Ch2022.rain, ρ, FT(0))[1] ≈ 0 atol =
            eps(FT)
        TT.@test CM1.terminal_velocity(rain, Ch2022.rain, ρ, FT(-1e-5)) == FT(0)
        TT.@test isfinite(CM1.terminal_velocity(rain, Ch2022.rain, FT(0), q_rai))
        TT.@test v_bigger > vt_rai
        # bounded by v_max at large q / low density
        vt_extreme = CM1.terminal_velocity(rain, Ch2022.rain, FT(0.1), FT(0.05))
        TT.@test 0 < vt_extreme < Ch2022.rain.v_max
    end

    TT.@testset "1M_microphysics - Chen 2022 snow terminal velocity" begin
        #setup
        ρ = FT(1.1)
        q_sno = FT(5e-4)

        #action
        vt_sno = CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, q_sno)
        v_bigger = CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, q_sno * 2)

        #test
        TT.@test vt_sno ≈ 0.8243877365905242 rtol = 3e-6
        TT.@test CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, FT(0)) ≈ 0 atol =
            eps(FT)
        TT.@test CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, FT(-1e-5)) == FT(0)
        TT.@test isfinite(CM1.terminal_velocity(snow, Ch2022.large_ice, FT(0), q_sno))
        TT.@test v_bigger > vt_sno
        # bounded by v_max at large q / low density
        vt_extreme = CM1.terminal_velocity(snow, Ch2022.large_ice, FT(0.1), FT(0.05))
        TT.@test 0 < vt_extreme < Ch2022.large_ice.v_max
    end

    TT.@testset "1M_microphysics - Chen 2022 snow terminal velocity with snow_shape" begin
        #setup
        ρ = FT(1.1)
        q_sno = FT(5e-4)

        # action - test both Oblate and Prolate shapes
        vt_oblate = CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, q_sno, CM1.Oblate())
        vt_prolate = CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, q_sno, CM1.Prolate())
        v_bigger_oblate = CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, q_sno * 2, CM1.Oblate())
        v_bigger_prolate = CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, q_sno * 2, CM1.Prolate())

        # test - regression values
        TT.@test vt_oblate > 0
        TT.@test vt_prolate > 0
        # zero input returns zero
        TT.@test CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, FT(0), CM1.Oblate()) ≈ 0 atol = eps(FT)
        TT.@test CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, FT(0), CM1.Prolate()) ≈ 0 atol = eps(FT)
        # monotonicity: more snow -> higher velocity
        TT.@test v_bigger_oblate > vt_oblate
        TT.@test v_bigger_prolate > vt_prolate
        # both shapes give reasonable velocities (within an order of magnitude of each other)
        TT.@test 0.1 < vt_oblate / vt_prolate < 10

        # reference values. `ϕ` is a function of diameter, so the mass-weighted
        # ⟨ϕ⟩ must use the diameter-based slope: checking here for consistency.
        # The values assume the bulk ice density in the spheroid relation.
        TT.@test vt_oblate ≈ FT(0.78374) rtol = 1e-4
        TT.@test vt_prolate ≈ FT(0.69161) rtol = 1e-4

        # bounded by v_max at large q / low density
        TT.@test 0 < CM1.terminal_velocity(snow, Ch2022.large_ice, FT(0.1), FT(0.05), CM1.Oblate()) <
                 Ch2022.large_ice.v_max
        TT.@test 0 < CM1.terminal_velocity(snow, Ch2022.large_ice, FT(0.1), FT(0.05), CM1.Prolate()) <
                 Ch2022.large_ice.v_max

        # with the bulk ice density in the spheroid relation, both shape
        # options must stay consistent with the prescribed-ϕ default
        vt_default = CM1.terminal_velocity(snow, Ch2022.large_ice, ρ, q_sno)
        TT.@test 0.8 < vt_oblate / vt_default < 1.25
        TT.@test 0.8 < vt_prolate / vt_default < 1.25
    end

    TT.@testset "1M_microphysics - 1M snow terminal velocity" begin
        # NaN check for edge case near zero
        TT.@test !isnan(CM1.terminal_velocity(snow, blk1mvel.snow, FT(0.2439843), FT(3.0f-45)))

        # zero input returns zero
        TT.@test CM1.terminal_velocity(snow, blk1mvel.snow, FT(1.2), FT(0)) ≈ 0 atol = eps(FT)

        # monotonicity: more snow -> higher velocity
        ρ = FT(1.2)
        q_sno = FT(5e-4)
        vt_sno = CM1.terminal_velocity(snow, blk1mvel.snow, ρ, q_sno)
        v_bigger = CM1.terminal_velocity(snow, blk1mvel.snow, ρ, q_sno * 2)
        TT.@test vt_sno > 0
        TT.@test v_bigger > vt_sno
    end

    TT.@testset "lambda_inverse" begin
        # Direct tests for the Marshall-Palmer rate parameter
        ρ = FT(1.2)

        # zero specific content returns minimum value (r0 * 1e-5)
        λ_inv_zero_rain = CM1.lambda_inverse(rain.pdf, rain.mass, FT(0), ρ)
        λ_inv_zero_snow = CM1.lambda_inverse(snow.pdf, snow.mass, FT(0), ρ)
        TT.@test λ_inv_zero_rain ≈ rain.mass.r0 * FT(1e-5)
        TT.@test λ_inv_zero_snow ≈ snow.mass.r0 * FT(1e-5)

        # λ⁻¹ increases with specific content (larger mean particle size)
        q_small = FT(1e-5)
        q_large = FT(1e-3)
        λ_inv_small = CM1.lambda_inverse(rain.pdf, rain.mass, q_small, ρ)
        λ_inv_large = CM1.lambda_inverse(rain.pdf, rain.mass, q_large, ρ)
        TT.@test λ_inv_large > λ_inv_small

        # λ⁻¹ for snow also increases with content
        λ_inv_snow_small = CM1.lambda_inverse(snow.pdf, snow.mass, q_small, ρ)
        λ_inv_snow_large = CM1.lambda_inverse(snow.pdf, snow.mass, q_large, ρ)
        TT.@test λ_inv_snow_large > λ_inv_snow_small

        # reasonable order of magnitude: λ⁻¹ ~ 100 μm to 1 mm for typical rain
        q_rai = FT(1e-4)
        λ_inv = CM1.lambda_inverse(rain.pdf, rain.mass, q_rai, ρ)
        TT.@test FT(1e-5) < λ_inv < FT(1e-2)  # 10 μm to 10 mm
    end

    TT.@testset "MixedPhaseEvaporation" begin
        # Test evaporation with non-zero snow content (previously untested)
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        T, p = T_freeze + FT(10), FT(90000)
        ϵ = TDI.Rd_over_Rv(tps)
        p_sat = TDI.saturation_vapor_pressure_over_liquid(tps, T)
        q_sat = ϵ * p_sat / (p + p_sat * (ϵ - 1))

        q_rai = FT(1e-4)
        q_sno = FT(1e-4)  # Non-zero snow in warm conditions
        q_tot = FT(15e-3)
        q_vap = FT(0.7) * q_sat  # subsaturated
        q_ice = FT(0)
        q_liq = q_tot - q_vap - q_ice - q_rai - q_sno
        R = TDI.Rₘ(tps, q_tot, q_liq + q_rai, q_ice + q_sno)
        ρ = p / R / T

        # Rain evaporates, rate should be negative
        micro = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
        thermo = (; ρ, T)
        evap_rate = CM1.conv_q_rai_to_q_vap(CMP.RainEvaporation(), mp, tps, micro, thermo)
        TT.@test evap_rate < 0
    end

    TT.@testset "MixedPhaseSublimation" begin
        # Test sublimation with non-zero rain content (previously untested)
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        T, p = T_freeze - FT(10), FT(90000)
        ϵ = TDI.Rd_over_Rv(tps)
        p_sat = TDI.saturation_vapor_pressure_over_ice(tps, T)
        q_sat = ϵ * p_sat / (p + p_sat * (ϵ - 1))

        q_sno = FT(1e-4)
        q_rai = FT(1e-4)  # Non-zero rain in cold conditions
        q_vap = FT(0.9) * q_sat  # slightly subsaturated over ice
        q_tot = q_vap + q_sno + q_rai
        q_ice = FT(0)
        q_liq = FT(0)
        R = TDI.Rₘ(tps, q_tot, q_liq + q_rai, q_ice + q_sno)
        ρ = p / R / T

        # Snow sublimation rate should be negative (losing mass)
        micro = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
        thermo = (; ρ, T)
        subl_rate = CM1.conv_q_sno_to_q_vap(CMP.SublimationOnly(), mp, tps, micro, thermo)
        TT.@test subl_rate < 0
    end

    # `Kessler1M` parameters with explicit quiescent ("slow") and convective ("fast") regime
    # values, so that the tests below do not depend on the ClimaParams defaults
    # (equal slow and fast values = classic velocity-independent Kessler scheme). The
    # stratiform ("slow") values are set via multiplicative scales on the convective
    # ("fast") values: τ_slow = τ_fast · τ_scale, q_slow = q_fast · q_scale.
    kessler_toml(FT; τ_fast, τ_scale, q_fast, q_scale) = CP.create_toml_dict(FT;
        override_file = Dict(
            "rain_autoconversion_timescale_stratiform_scale" =>
                Dict("value" => τ_scale, "type" => "float"),
            "rain_autoconversion_timescale" =>
                Dict("value" => τ_fast, "type" => "float"),
            "cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale" =>
                Dict("value" => q_scale, "type" => "float"),
            "cloud_liquid_water_specific_humidity_autoconversion_threshold" =>
                Dict("value" => q_fast, "type" => "float"),
        ),
    )
    classic_toml(FT) = kessler_toml(FT; τ_fast = 1000.0, τ_scale = 1.0, q_fast = 5e-4, q_scale = 1.0)
    regime_toml(FT) = kessler_toml(FT; τ_fast = 1000.0, τ_scale = 14.4, q_fast = 5e-4, q_scale = 2.0)

    TT.@testset "RainAutoconversion" begin
        opt = mp.processes.rain_autoconversion
        TT.@test opt isa CMP.Kessler1M
        # quiescent-air (w = 0) threshold and timescale of the default parameters
        q_lcl_threshold = CM1.rain_autoconversion_threshold(opt, mp, FT(0))
        τ_acnv_rai = CM1.rain_autoconversion_timescale(opt, mp, FT(0))
        TT.@test q_lcl_threshold == mp.process_params.rain_autoconversion.q_threshold_slow
        TT.@test τ_acnv_rai == mp.process_params.rain_autoconversion.τ_slow

        micro_s = (; q_tot = FT(1e-2), q_lcl = FT(0.5) * q_lcl_threshold,
            q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        micro_b = (; q_tot = FT(1e-2), q_lcl = FT(1.5) * q_lcl_threshold,
            q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        thermo = (; ρ = FT(1), T = FT(280), w = FT(0))

        # Below threshold → near zero (smooth logistic)
        TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp, tps, micro_s, thermo) ≈
                 FT(0.0) atol = 0.15 * q_lcl_threshold / τ_acnv_rai

        # Above threshold → ≈ 0.5 * q_threshold / τ (smooth logistic)
        TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp, tps, micro_b, thermo) ≈
                 FT(0.5) * q_lcl_threshold / τ_acnv_rai atol =
            FT(0.15) * q_lcl_threshold / τ_acnv_rai

        # classic Kessler: equal slow and fast values → independent of w
        mp_c = CMP.Microphysics1MParams(classic_toml(FT))
        (; τ_slow, τ_fast, q_threshold_slow, q_threshold_fast, k) = mp_c.process_params.rain_autoconversion
        TT.@test τ_slow == τ_fast == FT(1000)
        TT.@test q_threshold_slow == q_threshold_fast == FT(5e-4)
        q_lcl = FT(1.5e-3)
        micro = (; q_tot = FT(1e-2), q_lcl, q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        ref = CMC.logistic_function_integral(q_lcl, q_threshold_fast, k) / τ_fast
        for w in (FT(0), FT(0.5), FT(-2), FT(10))
            TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp_c, tps, micro, (; ρ = FT(1), T = FT(280), w)) == ref
            TT.@test CM1.rain_autoconversion_timescale(opt, mp_c, w) == τ_fast
            TT.@test CM1.rain_autoconversion_threshold(opt, mp_c, w) == q_threshold_fast
        end
    end

    TT.@testset "RainAutoconversion2M" begin
        # Variable-timescale autoconversion (PrescribedNd)
        mp_2m = CMP.Microphysics1MParams(FT;
            rain_autoconversion = CMP.PrescribedNd(),
        )
        thermo = (; ρ = FT(1), T = FT(280), w = FT(0))

        # Zero cloud liquid → zero rate
        micro_0 = (; q_tot = FT(0), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        TT.@test CM1.conv_q_lcl_to_q_rai(mp_2m.processes.rain_autoconversion, mp_2m, tps, micro_0, thermo) == FT(0)

        # Negative cloud liquid → zero rate (max(0, q_lcl))
        micro_neg = (; q_tot = FT(0), q_lcl = FT(-1e-4), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        TT.@test CM1.conv_q_lcl_to_q_rai(mp_2m.processes.rain_autoconversion, mp_2m, tps, micro_neg, thermo) == FT(0)

        # Positive cloud liquid → positive rate
        q_lcl = FT(2e-3)
        N_d = mp_2m.process_params.rain_autoconversion.Nc
        (; τ, α) = mp_2m.process_params.rain_autoconversion
        micro = (; q_tot = FT(1e-2), q_lcl, q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        rate = CM1.conv_q_lcl_to_q_rai(mp_2m.processes.rain_autoconversion, mp_2m, tps, micro, thermo)
        TT.@test rate > FT(0)
        # Rate should match the formula: q_lcl / (τ * (N_d / 1e8)^α)
        TT.@test rate ≈ q_lcl / (τ * (N_d / 100_000_000)^α)

        # Higher N_d → slower autoconversion (more droplets → longer timescale)
        # We test this via the formula directly: smaller N_d → larger rate
        q_lcl_test = FT(1e-3)
        N_d_low = FT(1e7)
        N_d_high = FT(1e9)
        rate_low_N = q_lcl_test / (τ * (N_d_low / 100_000_000)^α)
        rate_high_N = q_lcl_test / (τ * (N_d_high / 100_000_000)^α)
        TT.@test rate_low_N > rate_high_N

        # Regression: keep result constant when code changes
        # q_lcl = 2e-3, default PrescribedNd Nc ~1e8
        TT.@test rate ≈ FT(2e-6) rtol = 1e-3

    end

    TT.@testset "RainAutoconversionKK2000" begin
        # Khairoutdinov and Kogan (2000) autoconversion with a prescribed droplet number
        mp_kk = CMP.Microphysics1MParams(FT; rain_autoconversion = CMP.KK2000Autoconversion())
        opt = mp_kk.processes.rain_autoconversion
        thermo = (; ρ = FT(1.1), T = FT(285), w = FT(0))
        state(q) = (; q_tot = FT(1e-2), q_lcl = q, q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        # no or negative cloud liquid → zero rate
        TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp_kk, tps, state(FT(0)), thermo) == FT(0)
        TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp_kk, tps, state(FT(-1e-4)), thermo) == FT(0)
        # q_lcl = 1e-3, ρ = 1.1, Nc = 1e8: A q^a Nc^b ρ^c ≈ 1.2e-8 kg/kg/s
        TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp_kk, tps, state(FT(1e-3)), thermo) ≈ FT(1.2e-8) rtol = FT(0.02)
        # more droplets → slower autoconversion (b < 0)
        td_hi = CP.create_toml_dict(FT;
            override_file = Dict(
                "prescribed_cloud_droplet_number_concentration" => Dict("value" => 1e9, "type" => "float"),
            ),
        )
        mp_hi = CMP.Microphysics1MParams(td_hi; rain_autoconversion = CMP.KK2000Autoconversion())
        TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp_hi, tps, state(FT(1e-3)), thermo) <
                 CM1.conv_q_lcl_to_q_rai(opt, mp_kk, tps, state(FT(1e-3)), thermo)
        # the rate, with its coefficient folded at construction, agrees with the 2-moment kernel
        pp = mp_kk.process_params.rain_autoconversion
        TT.@test CM1.conv_q_lcl_to_q_rai(opt, mp_kk, tps, state(FT(1e-3)), thermo) ≈
                 CM.Microphysics2M.conv_q_lcl_to_q_rai(CMP.KK2000(FT), FT(1e-3), thermo.ρ, pp.Nc)
        # a non-positive prescribed droplet number is rejected at construction, for both options
        td_zero = CP.create_toml_dict(FT;
            override_file = Dict(
                "prescribed_cloud_droplet_number_concentration" => Dict("value" => 0, "type" => "float"),
            ),
        )
        TT.@test_throws ArgumentError CMP.Microphysics1MParams(
            td_zero;
            rain_autoconversion = CMP.KK2000Autoconversion(),
        )
        TT.@test_throws ArgumentError CMP.Microphysics1MParams(td_zero; rain_autoconversion = CMP.PrescribedNd())
        # no autoconversion threshold, and no state-independent timescale
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_kk, FT(0)) == FT(0)
        TT.@test_throws ArgumentError CM1.rain_autoconversion_timescale(opt, mp_kk, FT(0))
    end

    TT.@testset "AccretionKK2000" begin
        # Khairoutdinov and Kogan (2000) cloud liquid + rain accretion as a 1-moment option
        mp_kk = CMP.Microphysics1MParams(FT; cloud_liquid_rain_accretion = CMP.KK2000Accretion())
        opt = mp_kk.processes.cloud_liquid_rain_accretion
        thermo = (; ρ = FT(1.1), T = FT(285), w = FT(0))
        state(ql, qr) = (; q_tot = FT(1e-2), q_lcl = ql, q_icl = FT(0), q_rai = qr, q_sno = FT(0))
        # zero when either species is absent or negative
        TT.@test CM1.accretion(opt, mp_kk, tps, state(FT(0), FT(1e-4)), thermo) == FT(0)
        TT.@test CM1.accretion(opt, mp_kk, tps, state(FT(1e-3), FT(0)), thermo) == FT(0)
        TT.@test CM1.accretion(opt, mp_kk, tps, state(FT(1e-3), FT(-1e-4)), thermo) == FT(0)
        # q_lcl = 1e-3, q_rai = 1e-4, ρ = 1.1: A (q_lcl q_rai)^a (ρ / ρ_ref)^b ≈ 5.3e-7 kg/kg/s
        TT.@test CM1.accretion(opt, mp_kk, tps, state(FT(1e-3), FT(1e-4)), thermo) ≈ FT(5.3e-7) rtol = FT(0.02)
        # the same kernel as the 2-moment scheme
        TT.@test CM1.accretion(opt, mp_kk, tps, state(FT(1e-3), FT(1e-4)), thermo) ==
                 CM.Microphysics2M.accretion(CMP.KK2000(FT), FT(1e-3), FT(1e-4), thermo.ρ)
    end

    TT.@testset "OptionParamsMismatch" begin
        # passing an option inconsistent with how `mp` was built must fail
        # with an actionable error, not an obscure field-access failure
        mpS = CMP.Microphysics1MParams(FT; snow_autoconversion = CMP.WithSupersaturation())
        mpNd = CMP.Microphysics1MParams(FT; rain_autoconversion = CMP.PrescribedNd())
        mpHom = CMP.Microphysics1MParams(FT; cloud_liquid_freezing = CMP.Homogeneous())
        mpHet = CMP.Microphysics1MParams(FT; cloud_liquid_freezing = CMP.Heterogeneous())
        mpOff = CMP.Microphysics1MParams(FT;
            cloud_liquid_rain_accretion = nothing,
            cloud_liquid_snow_accretion = nothing,
            cloud_ice_rain_accretion = nothing,
            cloud_ice_snow_accretion = nothing,
            rain_snow_accretion = nothing,
        )
        micro = (; q_tot = FT(1e-2), q_lcl = FT(1e-3), q_icl = FT(1e-3), q_rai = FT(1e-4), q_sno = FT(1e-4))
        thermo = (; ρ = FT(1.2), T = FT(260), w = FT(0))
        TT.@test_throws ArgumentError CM1.conv_q_icl_to_q_sno(CMP.WithSupersaturation(), mp, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.conv_q_icl_to_q_sno(CMP.NoSupersaturation(), mpS, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_rai(CMP.PrescribedNd(), mp, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_rai(CMP.Kessler1M(), mpNd, tps, micro, thermo)
        # the diagnostic helpers check the option/parameter pairing too
        TT.@test_throws ArgumentError CM1.rain_autoconversion_timescale(CMP.Kessler1M(), mpNd, FT(0))
        TT.@test_throws ArgumentError CM1.rain_autoconversion_timescale(CMP.PrescribedNd(), mp, FT(0))
        TT.@test_throws ArgumentError CM1.rain_autoconversion_threshold(CMP.Kessler1M(), mpNd, FT(0))
        TT.@test_throws ArgumentError CM1.rain_autoconversion_threshold(CMP.PrescribedNd(), mp, FT(0))
        mpKK = CMP.Microphysics1MParams(FT; rain_autoconversion = CMP.KK2000Autoconversion())
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_rai(CMP.KK2000Autoconversion(), mp, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_rai(CMP.Kessler1M(), mpKK, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.rain_autoconversion_threshold(CMP.KK2000Autoconversion(), mp, FT(0))
        # cloud liquid + rain accretion has two variants, checked the same way
        mpKKaccr = CMP.Microphysics1MParams(FT; cloud_liquid_rain_accretion = CMP.KK2000Accretion())
        TT.@test_throws ArgumentError CM1.accretion(CMP.KK2000Accretion(), mp, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.accretion(CMP.CloudLiquidRainAccretion(), mpKKaccr, tps, micro, thermo)
        # freezing: the combined option needs both parameter sets, each
        # single option rejects the other's parameters (but accepts the
        # combined ones, see below)
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_icl(CMP.Homogeneous(), mpHet, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_icl(CMP.Heterogeneous(), mpHom, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_icl(
            CMP.HomogeneousAndHeterogeneous(),
            mpHom,
            tps,
            micro,
            thermo,
        )
        TT.@test_throws ArgumentError CM1.conv_q_lcl_to_q_icl(
            CMP.HomogeneousAndHeterogeneous(),
            mpHet,
            tps,
            micro,
            thermo,
        )
        # single-variant processes: disabled in `mp` but called with the option
        TT.@test_throws ArgumentError CM1.accretion(CMP.CloudLiquidRainAccretion(), mpOff, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.accretion(CMP.CloudLiquidSnowAccretion(), mpOff, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.accretion(CMP.CloudIceRainAccretion(), mpOff, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.accretion(CMP.CloudIceSnowAccretion(), mpOff, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.accretion_rain_sink(CMP.CloudIceRainAccretion(), mpOff, tps, micro, thermo)
        TT.@test_throws ArgumentError CM1.accretion_snow_rain(CMP.RainSnowAccretion(), mpOff, tps, micro, thermo)
        # matched combinations still work
        TT.@test CM1.conv_q_icl_to_q_sno(CMP.WithSupersaturation(), mpS, tps, micro, thermo) isa FT
        TT.@test CM1.conv_q_lcl_to_q_rai(CMP.PrescribedNd(), mpNd, tps, micro, thermo) isa FT
        TT.@test CM1.conv_q_lcl_to_q_rai(CMP.KK2000Autoconversion(), mpKK, tps, micro, thermo) isa FT
        TT.@test CM1.accretion(CMP.KK2000Accretion(), mpKKaccr, tps, micro, thermo) isa FT
        TT.@test CM1.conv_q_lcl_to_q_icl(CMP.Homogeneous(), mpHom, tps, micro, thermo) isa FT
        TT.@test CM1.conv_q_lcl_to_q_icl(CMP.Heterogeneous(), mpHet, tps, micro, thermo) isa FT
        TT.@test CM1.conv_q_lcl_to_q_icl(CMP.HomogeneousAndHeterogeneous(), mp, tps, micro, thermo) isa FT
        # a single freezing arm evaluated on the combined parameters
        TT.@test CM1.conv_q_lcl_to_q_icl(CMP.Homogeneous(), mp, tps, micro, thermo) isa FT
        TT.@test CM1.conv_q_lcl_to_q_icl(CMP.Heterogeneous(), mp, tps, micro, thermo) isa FT
        TT.@test CM1.accretion(CMP.CloudLiquidRainAccretion(), mp, tps, micro, thermo) isa FT
        TT.@test CM1.accretion_snow_rain(CMP.RainSnowAccretion(), mp, tps, micro, thermo).S_rai_sno isa FT
    end

    TT.@testset "NoSnowDepositionAboveFreezing" begin
        # strongly ice-supersaturated air just above freezing: deposition must
        # be suppressed (only sublimation or zero), while the same state below
        # freezing deposits
        micro = (; q_tot = FT(2e-2), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(1e-3))
        warm = (; ρ = FT(1.2), T = FT(274))
        cold = (; ρ = FT(1.2), T = FT(272))
        dep_warm = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, micro, warm)
        dep_cold = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, micro, cold)
        TT.@test dep_warm <= 0
        TT.@test dep_cold > 0
        # sublimation stays active above freezing
        dry = (; q_tot = FT(1e-4), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(1e-3))
        TT.@test CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, dry, warm) < 0
    end

    TT.@testset "DepositionWithoutCloudCondensate" begin
        # below freezing: deposition only where there is no cloud liquid or cloud ice, sublimation everywhere
        thermo = (; ρ = FT(1.2), T = FT(260))
        gated(micro) = CM1.conv_q_sno_to_q_vap(CMP.DepositionWithoutCloudCondensate(), mp, tps, micro, thermo)
        full(micro) = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, micro, thermo)
        clear = (; q_tot = FT(5e-3), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(1e-3))
        TT.@test gated(clear) == full(clear) > 0
        TT.@test gated((; clear..., q_icl = FT(1e-4))) == 0
        TT.@test gated((; clear..., q_lcl = FT(1e-4))) == 0
        dry_cloud = (; clear..., q_tot = FT(1.2e-3), q_icl = FT(1e-5))
        TT.@test gated(dry_cloud) == full(dry_cloud) < 0
    end

    TT.@testset "RainAutoconversionVelocityDependence" begin
        # Kessler1M with different quiescent and convective regime values
        mp_vd = CMP.Microphysics1MParams(regime_toml(FT))
        opt = mp_vd.processes.rain_autoconversion
        TT.@test opt isa CMP.Kessler1M
        TT.@test mp_vd.process_params.rain_autoconversion isa CMP.KesslerAcnv{FT}
        (; τ_slow, τ_fast, q_threshold_slow, q_threshold_fast, w_0, k) = mp_vd.process_params.rain_autoconversion
        TT.@test τ_slow > τ_fast > FT(0)
        TT.@test q_threshold_slow > q_threshold_fast > FT(0)
        th(w) = (; ρ = FT(1), T = FT(280), w = FT(w))
        mic(q) = (; q_tot = max(FT(1e-2), FT(q)), q_lcl = FT(q), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        rate(q, w) = CM1.conv_q_lcl_to_q_rai(opt, mp_vd, tps, mic(q), th(w))

        # zero cloud liquid → zero rate for any w
        TT.@test rate(0, 0) == FT(0)
        TT.@test rate(0, 5) == FT(0)
        # w = 0: quiescent timescale and threshold
        q_lcl = FT(1.5e-3)
        TT.@test rate(q_lcl, 0) ≈ CMC.logistic_function_integral(q_lcl, q_threshold_slow, k) / τ_slow rtol = FT(1e-10)
        # w ≫ w_0: convective timescale and threshold (quadratic blend: 1 % short at w = 10 w_0)
        TT.@test rate(q_lcl, 100 * w_0) ≈ CMC.logistic_function_integral(q_lcl, q_threshold_fast, k) / τ_fast rtol =
            FT(2e-3)
        # only ascent counts: descending air keeps the quiescent regime for any |w|
        TT.@test rate(q_lcl, -3) == rate(q_lcl, 0)
        TT.@test rate(q_lcl, -20) == rate(q_lcl, 0)
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_vd, -5 * w_0) == τ_slow
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_vd, -5 * w_0) == q_threshold_slow
        # increasing with ascent (shorter timescale and lower threshold)
        TT.@test rate(q_lcl, 0) < rate(q_lcl, w_0 / 2) < rate(q_lcl, w_0) < rate(q_lcl, 3 * w_0)
        # half-way blend at w = w_0
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_vd, w_0) ≈ (τ_slow + τ_fast) / 2 rtol = FT(1e-6)
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_vd, w_0) ≈ (q_threshold_slow + q_threshold_fast) / 2 rtol =
            FT(1e-6)
        # quadratic form: f(2 w_0) = 4/5
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_vd, 2 * w_0) ≈ τ_slow + (τ_fast - τ_slow) * FT(0.8) rtol =
            FT(1e-6)

        # switching one dependence off by equal regime values
        mp_thr_only = CMP.Microphysics1MParams(
            kessler_toml(FT;
                τ_fast = Float64(τ_fast), τ_scale = 1.0,
                q_fast = Float64(q_threshold_fast),
                q_scale = Float64(q_threshold_slow / q_threshold_fast),
            ),
        )
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_thr_only, FT(0)) ==
                 CM1.rain_autoconversion_timescale(opt, mp_thr_only, FT(5)) == τ_fast
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_thr_only, FT(5)) <
                 CM1.rain_autoconversion_threshold(opt, mp_thr_only, FT(0))
        mp_τ_only = CMP.Microphysics1MParams(
            kessler_toml(FT;
                τ_fast = Float64(τ_fast), τ_scale = Float64(τ_slow / τ_fast),
                q_fast = Float64(q_threshold_fast), q_scale = 1.0,
            ),
        )
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_τ_only, FT(0)) ==
                 CM1.rain_autoconversion_threshold(opt, mp_τ_only, FT(5)) == q_threshold_fast
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_τ_only, FT(5)) <
                 CM1.rain_autoconversion_timescale(opt, mp_τ_only, FT(0))

        # a non-positive velocity scale is rejected (f(w) would be NaN at w = 0)
        td_bad = CP.create_toml_dict(FT;
            override_file = Dict("rain_autoconversion_velocity_scale" => Dict("value" => 0.0, "type" => "float")),
        )
        TT.@test_throws ArgumentError CMP.Microphysics1MParams(td_bad)
        TT.@test_throws ArgumentError CMP.Microphysics1MParams(td_bad; rain_autoconversion = CMP.Kessler1M())
        # ... but not when the option does not use it
        TT.@test CMP.Microphysics1MParams(td_bad; rain_autoconversion = CMP.PrescribedNd()) isa
                 CMP.Microphysics1MParams
        TT.@test CMP.Microphysics1MParams(td_bad; rain_autoconversion = nothing) isa CMP.Microphysics1MParams
    end
    TT.@testset "rain_autoconversion_timescale" begin
        # Kessler1M with equal regime values: constant τ, independent of w
        mp_c = CMP.Microphysics1MParams(classic_toml(FT))
        τ_kessler = CM1.rain_autoconversion_timescale(mp_c.processes.rain_autoconversion, mp_c, FT(0))
        TT.@test τ_kessler == mp_c.process_params.rain_autoconversion.τ_fast
        TT.@test CM1.rain_autoconversion_timescale(mp_c.processes.rain_autoconversion, mp_c, FT(5)) == τ_kessler
        # PrescribedNd: τ * (Nc / 1e8)^α
        mp_nd = CMP.Microphysics1MParams(FT; rain_autoconversion = CMP.PrescribedNd())
        (; τ, α, Nc) = mp_nd.process_params.rain_autoconversion
        TT.@test CM1.rain_autoconversion_timescale(mp_nd.processes.rain_autoconversion, mp_nd, FT(0)) ≈
                 τ * (Nc / FT(1e8))^α
        # Kessler1M with different regime values: τ_slow at rest and in descent, τ_fast for
        # strong ascent, monotone in ascent
        mp_vd = CMP.Microphysics1MParams(regime_toml(FT))
        opt = mp_vd.processes.rain_autoconversion
        (; τ_slow, τ_fast, w_0) = mp_vd.process_params.rain_autoconversion
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_vd, FT(0)) == τ_slow
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_vd, FT(-3)) == τ_slow
        TT.@test CM1.rain_autoconversion_timescale(opt, mp_vd, 1000 * w_0) ≈ τ_fast rtol = FT(2e-4)
        TT.@test τ_slow > CM1.rain_autoconversion_timescale(opt, mp_vd, w_0 / 3) >
                 CM1.rain_autoconversion_timescale(opt, mp_vd, w_0) > τ_fast
        # Nothing (disabled): Inf
        mp_off = CMP.Microphysics1MParams(FT; rain_autoconversion = nothing)
        TT.@test CM1.rain_autoconversion_timescale(mp_off.processes.rain_autoconversion, mp_off, FT(0)) == FT(Inf)
    end

    TT.@testset "rain_autoconversion_threshold" begin
        # Kessler1M with equal regime values: constant q_threshold, independent of w
        mp_c = CMP.Microphysics1MParams(classic_toml(FT))
        q_thresh_kessler = CM1.rain_autoconversion_threshold(mp_c.processes.rain_autoconversion, mp_c, FT(0))
        TT.@test q_thresh_kessler == mp_c.process_params.rain_autoconversion.q_threshold_fast
        TT.@test CM1.rain_autoconversion_threshold(mp_c.processes.rain_autoconversion, mp_c, FT(5)) == q_thresh_kessler
        # PrescribedNd: no threshold (rate ∝ max(0, q_lcl)) → 0
        mp_nd = CMP.Microphysics1MParams(FT; rain_autoconversion = CMP.PrescribedNd())
        TT.@test CM1.rain_autoconversion_threshold(mp_nd.processes.rain_autoconversion, mp_nd, FT(0)) == FT(0)
        # Kessler1M with different regime values: q_slow at rest and in descent, q_fast for
        # strong ascent, monotone in ascent
        mp_vd = CMP.Microphysics1MParams(regime_toml(FT))
        opt = mp_vd.processes.rain_autoconversion
        (; q_threshold_slow, q_threshold_fast, w_0) = mp_vd.process_params.rain_autoconversion
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_vd, FT(0)) == q_threshold_slow
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_vd, FT(-3)) == q_threshold_slow
        TT.@test CM1.rain_autoconversion_threshold(opt, mp_vd, 1000 * w_0) ≈ q_threshold_fast rtol = FT(2e-4)
        TT.@test q_threshold_slow > CM1.rain_autoconversion_threshold(opt, mp_vd, w_0 / 3) >
                 CM1.rain_autoconversion_threshold(opt, mp_vd, w_0) > q_threshold_fast
        # Nothing (disabled): Inf
        mp_off = CMP.Microphysics1MParams(FT; rain_autoconversion = nothing)
        TT.@test CM1.rain_autoconversion_threshold(mp_off.processes.rain_autoconversion, mp_off, FT(0)) == FT(Inf)
    end
    TT.@testset "SnowAutoconversionNoSupersat" begin

        q_icl_threshold = mp.process_params.snow_autoconversion.q_threshold
        τ_acnv_sno = mp.process_params.snow_autoconversion.τ

        # Below threshold → rate near zero (uses logistic smoothing)
        q_icl_small = FT(0.5) * q_icl_threshold
        micro_s = (; q_tot = FT(5e-3), q_lcl = FT(0), q_icl = q_icl_small, q_rai = FT(0), q_sno = FT(0))
        thermo_s = (; ρ = FT(1), T = FT(250))
        TT.@test CM1.conv_q_icl_to_q_sno(
            mp.processes.snow_autoconversion, mp, tps, micro_s, thermo_s,
        ) ≈ FT(0.0) atol = FT(0.15) * q_icl_threshold / τ_acnv_sno

        # Above threshold → positive rate
        q_icl_big = FT(1.5) * q_icl_threshold
        micro_b = (; q_tot = FT(5e-3), q_lcl = FT(0), q_icl = q_icl_big, q_rai = FT(0), q_sno = FT(0))
        TT.@test CM1.conv_q_icl_to_q_sno(
            mp.processes.snow_autoconversion, mp, tps, micro_b, thermo_s,
        ) ≈ FT(0.5) * q_icl_threshold / τ_acnv_sno atol =
            FT(0.15) * q_icl_threshold / τ_acnv_sno

    end

    TT.@testset "SnowAutoconversion" begin

        ρ = FT(1.0)
        qᵣ = FT(1e-4)
        qₛ = FT(1e-4)
        T_freeze = TDI.TD.Parameters.T_freeze(tps)

        # Use mp with WithSupersaturation
        mp_ss = CMP.Microphysics1MParams(FT;
            snow_autoconversion = CMP.WithSupersaturation(),
        )

        # above freezing temperatures -> no snow
        qᵥ = FT(15e-3)
        qₗ = FT(2e-3)
        qᵢ = FT(1e-3)
        qₜ = qᵥ + qₗ + qᵢ + qᵣ + qₛ
        T = T_freeze + FT(2)
        micro = (; q_tot = qₜ, q_lcl = qₗ, q_icl = qᵢ, q_rai = qᵣ, q_sno = qₛ)
        thermo = (; ρ, T)
        TT.@test CM1.conv_q_icl_to_q_sno(mp_ss.processes.snow_autoconversion, mp_ss, tps, micro, thermo) ==
                 FT(0)

        # no cloud ice -> no snow
        qᵢ = FT(0)
        qₜ = qᵥ + qₗ + qᵢ + qᵣ + qₛ
        T = T_freeze - FT(30)
        micro = (; q_tot = qₜ, q_lcl = qₗ, q_icl = qᵢ, q_rai = qᵣ, q_sno = qₛ)
        thermo = (; ρ, T)
        TT.@test CM1.conv_q_icl_to_q_sno(mp_ss.processes.snow_autoconversion, mp_ss, tps, micro, thermo) ==
                 FT(0)

        # no supersaturation -> no snow
        T = T_freeze - FT(5)
        qᵢ = FT(3e-3)
        q_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        qₜ = q_sat_ice
        micro = (; q_tot = qₜ, q_lcl = qₗ, q_icl = qᵢ, q_rai = qᵣ, q_sno = qₛ)
        thermo = (; ρ, T)
        TT.@test CM1.conv_q_icl_to_q_sno(mp_ss.processes.snow_autoconversion, mp_ss, tps, micro, thermo) ≈ FT(0)

        # Regression test: keep result constant when code changes
        T = T_freeze - FT(10)
        qᵥ = FT(1.02) * TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        qₗ = FT(0)
        qᵢ = FT(0.03) * qᵥ
        qₜ = qᵥ + qₗ + qᵢ + qᵣ + qₛ
        ref = FT(2.5408135723057333e-9)
        micro = (; q_tot = qₜ, q_lcl = qₗ, q_icl = qᵢ, q_rai = qᵣ, q_sno = qₛ)
        thermo = (; ρ, T)
        TT.@test CM1.conv_q_icl_to_q_sno(mp_ss.processes.snow_autoconversion, mp_ss, tps, micro, thermo) ≈ ref
    end

    TT.@testset "RainLiquidAccretion" begin
        # Compare against eq. 5b in [Grabowski1996](@cite)
        function accretion_empir(
            q_rai::FT,
            q_liq::FT,
            q_tot::FT,
        ) where {FT <: Real}
            rr = q_rai / (FT(1) - q_tot)
            rl = q_liq / (FT(1) - q_tot)
            return FT(2.2) * rl * rr^FT(7 / 8)
        end

        # some example values
        q_rain_range = range(FT(1e-8), stop = FT(5e-3), length = 10)
        ρ_air, q_liq, q_tot = FT(1.2), FT(5e-4), FT(20e-3)

        E_lcl_rai = mp.process_params.cloud_liquid_rain_accretion.e
        for q_rai in q_rain_range
            if q_rai > eps(FT)
                TT.@test CM1.accretion(
                    liquid,
                    rain,
                    blk1mvel.rain,
                    E_lcl_rai,
                    q_liq,
                    q_rai,
                    ρ_air,
                ) ≈ accretion_empir(q_rai, q_liq, q_tot) atol =
                    (0.1 * accretion_empir(q_rai, q_liq, q_tot))
            else
                TT.@test CM1.accretion(
                    liquid,
                    rain,
                    blk1mvel.rain,
                    E_lcl_rai,
                    q_liq,
                    q_rai,
                    ρ_air,
                ) ≈ FT(0) atol = FT(0.2)
            end
        end
    end

    TT.@testset "Accretion" begin
        # Regression test: keep results constant when code changes

        # some example values
        ρ = FT(1.2)
        q_tot = FT(20e-3)
        q_ice = FT(5e-4)
        q_sno = FT(5e-4)
        q_liq = FT(5e-4)
        q_rai = FT(5e-4)

        E_lcl_rai = mp.process_params.cloud_liquid_rain_accretion.e
        E_lcl_sno = mp.process_params.cloud_liquid_snow_accretion.e
        E_icl_rai = mp.process_params.cloud_ice_rain_accretion.e
        E_icl_sno = mp.process_params.cloud_ice_snow_accretion.e
        E_rai_sno = mp.process_params.rain_snow_accretion.e
        coeff_disp = mp.process_params.rain_snow_accretion.coeff_disp

        TT.@test CM1.accretion(
            liquid,
            rain,
            blk1mvel.rain,
            E_lcl_rai,
            q_liq,
            q_rai,
            ρ,
        ) ≈ FT(1.4150106417043544e-6)
        TT.@test CM1.accretion(ice, snow, blk1mvel.snow, E_icl_sno, q_ice, q_sno, ρ) ≈
                 FT(2.453070979562392e-7)
        TT.@test CM1.accretion(
            liquid,
            snow,
            blk1mvel.snow,
            E_lcl_sno,
            q_liq,
            q_sno,
            ρ,
        ) ≈ FT(2.453070979562392e-7)
        TT.@test CM1.accretion(ice, rain, blk1mvel.rain, E_icl_rai, q_ice, q_rai, ρ) ≈
                 FT(1.768763302130443e-6)

        TT.@test CM1.accretion_rain_sink(
            rain,
            ice,
            blk1mvel.rain,
            E_icl_rai,
            q_ice,
            q_rai,
            ρ,
        ) ≈ FT(3.590060148920766e-5)

        TT.@test CM1.accretion_snow_rain(
            snow,
            rain,
            blk1mvel.snow,
            blk1mvel.rain,
            E_rai_sno,
            coeff_disp,
            q_sno,
            q_rai,
            ρ,
        ) ≈ FT(2.466313958248222e-4) # Includes velocity dispersion correction
        TT.@test CM1.accretion_snow_rain(
            rain,
            snow,
            blk1mvel.rain,
            blk1mvel.snow,
            E_rai_sno,
            coeff_disp,
            q_rai,
            q_sno,
            ρ,
        ) ≈ FT(6.830957197816771e-5) # Includes velocity dispersion correction
    end

    TT.@testset "AccretionOptionAPI" begin
        # Verify that the option-dispatched wrappers return the same values
        # as the internal low-level kernels (regression values from "Accretion" testset)
        ρ = FT(1.2)
        q_tot = FT(20e-3)
        q_liq = FT(5e-4)
        q_ice = FT(5e-4)
        q_sno = FT(5e-4)
        q_rai = FT(5e-4)
        T_freeze = TDI.T_freeze(tps)
        T_warm = T_freeze + FT(5)   # above freezing
        T_cold = T_freeze - FT(5)   # below freezing

        micro = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
        thermo_warm = (; ρ, T = T_warm)
        thermo_cold = (; ρ, T = T_cold)

        # CloudLiquidRainAccretion: scalar, matches internal kernel
        TT.@test CM1.accretion(mp.processes.cloud_liquid_rain_accretion, mp, tps, micro, thermo_warm) ≈
                 FT(1.4150106417043544e-6)

        # CloudIceRainAccretion: scalar, matches internal kernel
        TT.@test CM1.accretion(mp.processes.cloud_ice_rain_accretion, mp, tps, micro, thermo_cold) ≈
                 FT(1.768763302130443e-6)

        # CloudIceSnowAccretion: scalar, matches internal kernel
        TT.@test CM1.accretion(mp.processes.cloud_ice_snow_accretion, mp, tps, micro, thermo_cold) ≈
                 FT(2.453070979562392e-7)

        # CloudLiquidSnowAccretion: NamedTuple (; S_accr, S_melt)
        # S_accr matches the internal lcl×sno kernel; S_melt = α * S_accr (α > 0 warm)
        (; S_accr, S_melt) = CM1.accretion(mp.processes.cloud_liquid_snow_accretion, mp, tps, micro, thermo_warm)
        TT.@test S_accr ≈ FT(2.453070979562392e-7)
        TT.@test S_melt >= FT(0)      # α >= 0
        TT.@test S_melt <= S_accr     # melt ≤ S_accr (α ≤ 1 for reasonable ΔT)

        # Cold: melt should be zero (T < T_freeze → α = 0)
        let r = CM1.accretion(mp.processes.cloud_liquid_snow_accretion, mp, tps, micro, thermo_cold)
            TT.@test r.S_accr ≈ FT(2.453070979562392e-7)
            TT.@test r.S_melt == FT(0)
        end

        # RainSnowAccretion: NamedTuple (; S_rai_sno, S_melt)
        # S_rai_sno matches internal (sno, rai) call; S_melt > 0 above freezing
        let r = CM1.accretion_snow_rain(mp.processes.rain_snow_accretion, mp, tps, micro, thermo_warm)
            TT.@test r.S_rai_sno ≈ FT(2.466313958248222e-4)
            TT.@test r.S_melt > FT(0)
        end
        # Cold: S_melt = 0 (α = 0 below freezing)
        let r = CM1.accretion_snow_rain(mp.processes.rain_snow_accretion, mp, tps, micro, thermo_cold)
            TT.@test r.S_melt == FT(0)
        end

        # nothing variants return zero
        micro_zero = (; q_tot = FT(0), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        TT.@test CM1.accretion(nothing, mp, tps, micro_zero, thermo_warm) == FT(0)
        TT.@test CM1.accretion_snow_rain(nothing, mp, tps, micro_zero, thermo_warm) ==
                 (; S_rai_sno = FT(0), S_melt = FT(0))
        # Active variants: zero inputs → zero rates
        TT.@test CM1.accretion(mp.processes.cloud_liquid_rain_accretion, mp, tps, micro_zero, thermo_warm) == FT(0)
        TT.@test CM1.accretion(mp.processes.cloud_ice_rain_accretion, mp, tps, micro_zero, thermo_warm) == FT(0)
        TT.@test CM1.accretion(mp.processes.cloud_ice_snow_accretion, mp, tps, micro_zero, thermo_warm) == FT(0)
        TT.@test CM1.accretion(mp.processes.cloud_liquid_snow_accretion, mp, tps, micro_zero, thermo_warm).S_accr ==
                 FT(0)
        TT.@test CM1.accretion_snow_rain(
            mp.processes.rain_snow_accretion,
            mp,
            tps,
            micro_zero,
            thermo_warm,
        ) == (; S_rai_sno = FT(0), S_melt = FT(0))
    end

    TT.@testset "RainEvaporation" begin

        # eq. 5c in [Grabowski1996](@cite)
        function rain_evap_empir(
            tps::TDI.TD.Parameters.ThermodynamicsParameters,
            q_rai::FT,
            q_tot::FT,
            q_lcl::FT,
            q_ice::FT,
            T::FT,
            p::FT,
            ρ::FT,
        ) where {FT <: Real}

            q_sat = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
            q_vap = q_tot - q_lcl - q_ice - q_rai
            rr = q_rai / (1 - q_tot)
            rv_sat = q_sat / (1 - q_tot)
            S = q_vap / q_sat - 1

            ag, bg = FT(5.4 * 1e2), FT(2.55 * 1e5)
            G = FT(1) / (ag + bg / p / rv_sat) / ρ

            av, bv = FT(1.6), FT(124.9)
            F =
                av * (ρ / FT(1e3))^FT(0.525) * rr^FT(0.525) +
                bv * (ρ / FT(1e3))^FT(0.7296) * rr^FT(0.7296)

            return 1 / (1 - q_tot) * S * F * G
        end

        # example values
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        T, p = T_freeze + FT(15), FT(90000)
        ϵ = TDI.Rd_over_Rv(tps)
        p_sat = TDI.saturation_vapor_pressure_over_liquid(tps, T)
        q_sat = ϵ * p_sat / (p + p_sat * (ϵ - 1))
        q_rain_range = range(FT(1e-8), stop = FT(5e-3), length = 10)
        q_tot = FT(15e-3)
        q_vap = FT(0.15) * q_sat
        for q_rai in q_rain_range
            q_lcl = q_tot - q_vap - q_rai
            R = TDI.Rₘ(tps, q_tot, q_lcl + q_rai, FT(0))
            ρ = p / R / T

            micro = (; q_tot, q_lcl, q_icl = FT(0), q_rai, q_sno = FT(0))
            thermo = (; ρ, T)
            tmp1 = CM1.conv_q_rai_to_q_vap(CMP.RainEvaporation(), mp, tps, micro, thermo)
            tmp2 = rain_evap_empir(tps, q_rai, q_tot, q_lcl, FT(0), T, p, ρ)

            TT.@test tmp1 ≈ tmp2 atol = 1e-6
        end

        # no condensational growth for rain
        T, p = T_freeze + FT(15), FT(90000)
        ϵ = TDI.Rd_over_Rv(tps)
        p_sat = TDI.saturation_vapor_pressure_over_liquid(tps, T)
        q_sat = ϵ * p_sat / (p + p_sat * (ϵ - 1))
        q_rai = FT(1e-4)
        q_tot = FT(15e-3)
        q_vap = FT(1.15) * q_sat
        q_ice = FT(0)
        q_liq = q_tot - q_vap - q_ice
        q_sno = FT(0)
        R = TDI.Rₘ(tps, q_tot, q_liq, q_ice)
        ρ = p / R / T

        micro = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
        thermo = (; ρ, T)
        TT.@test CM1.conv_q_rai_to_q_vap(CMP.RainEvaporation(), mp, tps, micro, thermo) ≈ FT(0)

    end

    TT.@testset "SnowSublimation" begin
        # Regression test: keep results constant when code changes

        cnt = 0
        ref_val = [
            FT(-1.0266556620174861e-7),
            FT(0),
            FT(-8.5696570260856837e-8),
            FT(0),
        ]
        # some example values
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        for T in [T_freeze + FT(2), T_freeze - FT(2)]
            p = FT(90000)
            ϵ = TDI.Rd_over_Rv(tps)
            p_sat = TDI.saturation_vapor_pressure_over_ice(tps, T)
            q_sat = ϵ * p_sat / (p + p_sat * (ϵ - 1))

            for eps in [FT(0.95), FT(1.05)]
                cnt += 1

                q_sno = FT(1e-4)
                q_rai = FT(0)
                q_tot = eps * q_sat + q_sno
                q_ice = FT(0)
                q_liq = FT(0)

                R = TDI.Rₘ(tps, q_tot, q_liq + q_rai, q_ice + q_sno)
                ρ = p / R / T

                micro = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
                thermo = (; ρ, T)
                tmp1 = CM1.conv_q_sno_to_q_vap(CMP.SublimationOnly(), mp, tps, micro, thermo)
                TT.@test tmp1 ≈ ref_val[cnt] rtol = 1e-2
            end
        end
    end

    TT.@testset "SnowSublimation and Deposition" begin
        # Regression test: keep results constant when code changes
        # Uses DepositionSublimation(). Above freezing, deposition is
        # suppressed (zero), while sublimation stays active.
        cnt = 0
        ref_val = [
            FT(-1.0266556620174861e-7),
            FT(0),
            FT(-8.5696570260856837e-8),
            FT(8.6028345621641585e-8),
        ]
        # some example values
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        for T in [T_freeze + FT(2), T_freeze - FT(2)]
            p = FT(90000)
            ϵ = TDI.Rd_over_Rv(tps)
            p_sat = TDI.saturation_vapor_pressure_over_ice(tps, T)
            q_sat = ϵ * p_sat / (p + p_sat * (ϵ - 1))

            for eps in [FT(0.95), FT(1.05)]
                cnt += 1

                q_sno = FT(1e-4)
                q_rai = FT(0)
                q_tot = eps * q_sat + q_sno
                q_ice = FT(0)
                q_liq = FT(0)

                R = TDI.Rₘ(tps, q_tot, q_liq + q_rai, q_ice + q_sno)
                ρ = p / R / T

                micro = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
                thermo = (; ρ, T)
                tmp1 = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, micro, thermo)
                TT.@test tmp1 ≈ ref_val[cnt] rtol = 1e-2
            end
        end
    end

    TT.@testset "SnowMelt" begin

        # Regression test: keep result constant when code changes
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        T = T_freeze + FT(2)
        ρ = FT(1.2)
        q_sno = FT(1e-4)
        micro_sno = (; q_tot = FT(1e-2), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno)
        thermo_sno = (; ρ, T)
        (melt_rate) = CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, micro_sno, thermo_sno)
        TT.@test melt_rate ≈ FT(5.061257626317532e-6)

        # no snow -> no snow melt
        T = T_freeze + FT(2)
        ρ = FT(1.2)
        q_sno = FT(0)
        micro_sno = (; q_tot = FT(1e-2), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno)
        thermo_sno = (; ρ, T)
        TT.@test CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, micro_sno, thermo_sno) ≈
                 FT(0)

        # T < T_freeze -> no snow melt
        T = T_freeze - FT(2)
        ρ = FT(1.2)
        q_sno = FT(1e-4)
        micro_sno = (; q_tot = FT(1e-2), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno)
        thermo_sno = (; ρ, T)
        TT.@test CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, micro_sno, thermo_sno) ≈
                 FT(0)

    end

    TT.@testset "CloudIceMelt" begin

        # Regression test: keep result constant when code changes
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        T = T_freeze + FT(2)
        ρ = FT(1.2)
        q_icl = FT(1e-4)
        mp_melt = CMP.Microphysics1MParams(FT;
            cloud_ice_melt = CMP.CloudIceMelt(),
        )
        micro = (; q_tot = FT(1e-2), q_lcl = FT(0), q_icl, q_rai = FT(0), q_sno = FT(0))
        thermo = (; ρ, T)
        melt_rate = CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp_melt, tps, micro, thermo)
        TT.@test melt_rate > 0

        # no cloud ice → no melt
        micro_0 = (; q_tot = FT(1e-2), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        TT.@test CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp_melt, tps, micro_0, thermo) ≈ FT(0)

        # T < T_freeze → no melt
        thermo_cold = (; ρ, T = T_freeze - FT(2))
        TT.@test CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp_melt, tps, micro, thermo_cold) ≈ FT(0)

        # more ice → higher melt rate
        thermo_warm = (; ρ, T = T_freeze + FT(5))
        micro_s = (; q_tot = FT(1e-2), q_lcl = FT(0), q_icl = FT(1e-5), q_rai = FT(0), q_sno = FT(0))
        micro_l = (; q_tot = FT(1e-2), q_lcl = FT(0), q_icl = FT(1e-3), q_rai = FT(0), q_sno = FT(0))
        rate_small = CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp_melt, tps, micro_s, thermo_warm)
        rate_large = CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp_melt, tps, micro_l, thermo_warm)
        TT.@test rate_large > rate_small

        # warmer T → higher melt rate
        thermo_w = (; ρ, T = T_freeze + FT(10))
        thermo_c = (; ρ, T = T_freeze + FT(1))
        rate_warm = CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp_melt, tps, micro, thermo_w)
        rate_cool = CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp_melt, tps, micro, thermo_c)
        TT.@test rate_warm > rate_cool

        # nothing returns zero
        TT.@test CM1.conv_q_icl_to_q_lcl(nothing, mp, tps, micro, thermo) == FT(0)

    end

    TT.@testset "Homogeneous freezing" begin

        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        ρ = FT(1.2)
        q_lcl = FT(1e-4)
        mp_frz = CMP.Microphysics1MParams(FT;
            cloud_liquid_freezing = CMP.Homogeneous(),
        )
        micro = (; q_tot = FT(0.01), q_lcl, q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))

        # Above T_hom → zero
        thermo_warm = (; ρ, T = FT(250))
        TT.@test CM1.conv_q_lcl_to_q_icl(
            CMP.Homogeneous(), mp_frz, tps, micro, thermo_warm) ≈ FT(0)

        # Below T_hom → q_lcl / τ_hom
        T_hom_test = FT(220)
        thermo_hom = (; ρ, T = T_hom_test)
        τ_hom = mp_frz.process_params.cloud_liquid_freezing.τ_hom
        rate_hom = CM1.conv_q_lcl_to_q_icl(
            CMP.Homogeneous(), mp_frz, tps, micro, thermo_hom)
        TT.@test rate_hom > FT(0)
        TT.@test rate_hom ≈ q_lcl / τ_hom

        # No liquid → zero
        micro_0 = (; q_tot = FT(0.01), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        TT.@test CM1.conv_q_lcl_to_q_icl(
            CMP.Homogeneous(), mp_frz, tps, micro_0, thermo_hom) ≈ FT(0)

        # nothing returns zero
        TT.@test CM1.conv_q_lcl_to_q_icl(nothing, mp, tps, micro, thermo_hom) == FT(0)

    end

    TT.@testset "Heterogeneous freezing" begin

        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        ρ = FT(1.2)
        q_lcl = FT(1e-4)
        mp_frz = CMP.Microphysics1MParams(FT;
            cloud_liquid_freezing = CMP.HomogeneousAndHeterogeneous(),
        )
        micro = (; q_tot = FT(0.01), q_lcl, q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))

        # Above freezing → zero
        thermo_warm = (; ρ, T = T_freeze + FT(5))
        TT.@test CM1.conv_q_lcl_to_q_icl(
            CMP.Heterogeneous(), mp_frz, tps, micro, thermo_warm) ≈ FT(0)

        # Heterogeneous regime (T < T_freeze)
        T_het = T_freeze - FT(15)  # -15°C
        thermo_het = (; ρ, T = T_het)
        rate_het = CM1.conv_q_lcl_to_q_icl(
            CMP.Heterogeneous(), mp_frz, tps, micro, thermo_het)
        TT.@test rate_het > FT(0)

        # No liquid → zero
        micro_0 = (; q_tot = FT(0.01), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        TT.@test CM1.conv_q_lcl_to_q_icl(
            CMP.Heterogeneous(), mp_frz, tps, micro_0, thermo_het) ≈ FT(0)

        # More liquid → higher rate
        micro_s = (; q_tot = FT(0.01), q_lcl = FT(1e-5), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        micro_l = (; q_tot = FT(0.01), q_lcl = FT(1e-3), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
        rate_small = CM1.conv_q_lcl_to_q_icl(
            CMP.Heterogeneous(), mp_frz, tps, micro_s, thermo_het)
        rate_large = CM1.conv_q_lcl_to_q_icl(
            CMP.Heterogeneous(), mp_frz, tps, micro_l, thermo_het)
        TT.@test rate_large > rate_small

        # Colder → higher het rate
        thermo_cold = (; ρ, T = T_freeze - FT(25))
        rate_cold = CM1.conv_q_lcl_to_q_icl(
            CMP.Heterogeneous(), mp_frz, tps, micro, thermo_cold)
        TT.@test rate_cold > rate_het

        # nothing returns zero
        TT.@test CM1.conv_q_lcl_to_q_icl(nothing, mp, tps, micro, thermo_het) == FT(0)

    end

    TT.@testset "Snow vapor exchange and deposition blocking" begin
        T_freeze = TDI.T_freeze(tps)
        ρ = FT(1.0)
        micro_cld = (; q_tot = FT(5e-3), q_lcl = FT(1e-4), q_icl = FT(0), q_rai = FT(0), q_sno = FT(5e-4))
        micro_clr = (; q_tot = FT(5e-3), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(5e-4))
        thermo_cold = (; ρ, T = T_freeze - FT(10))
        thermo_warm = (; ρ, T = T_freeze + FT(3))

        TT.@test CM1.snow_deposition_blocked(nothing, tps, micro_clr, thermo_cold)
        TT.@test CM1.snow_deposition_blocked(CMP.SublimationOnly(), tps, micro_clr, thermo_cold)
        TT.@test !CM1.snow_deposition_blocked(CMP.DepositionAndSublimation(), tps, micro_cld, thermo_cold)
        TT.@test CM1.snow_deposition_blocked(CMP.DepositionAndSublimation(), tps, micro_cld, thermo_warm)
        TT.@test !CM1.snow_deposition_blocked(CMP.DepositionWithoutCloudCondensate(), tps, micro_clr, thermo_cold)
        TT.@test CM1.snow_deposition_blocked(CMP.DepositionWithoutCloudCondensate(), tps, micro_cld, thermo_cold)
        TT.@test CM1.snow_deposition_blocked(CMP.DepositionWithoutCloudCondensate(), tps, micro_clr, thermo_warm)

        for opt in (
                nothing,
                CMP.SublimationOnly(),
                CMP.DepositionAndSublimation(),
                CMP.DepositionWithoutCloudCondensate(),
            ),
            mic in (micro_cld, micro_clr),
            th in (thermo_cold, thermo_warm)

            mp_sno = CMP.Microphysics1MParams(FT; snow_deposition_sublimation = opt)
            exch = TT.@inferred CM1.exchange_q_sno_to_q_vap(opt, mp_sno, tps, mic, th)
            TT.@test exch.S === CM1.conv_q_sno_to_q_vap(opt, mp_sno, tps, mic, th)
            TT.@test exch.deposition_blocked === (TT.@inferred CM1.snow_deposition_blocked(opt, tps, mic, th))
            exch.deposition_blocked && TT.@test exch.S <= zero(FT)
        end
    end

    TT.@testset "SnowExchange capacitance and local air transport" begin
        exch = snow.exch
        TT.@test exch.cap_ratio == FT(0.25)
        TT.@test exch.ρ_0 == FT(1.225)

        # At T = T_0 and ideal-gas p = p_0, recover D_v0, μ_0, and K_0
        ρ_ref = exch.p_0 / (TDI.Rd(tps) * exch.T_0)
        loc_ref = TT.@inferred CMC.air_transport_properties(exch, tps, ρ_ref, exch.T_0)
        TT.@test all(v -> v isa FT, values(loc_ref))
        TT.@test loc_ref.D_vapor ≈ exch.D_v0 rtol = FT(1e-5)
        TT.@test loc_ref.ν_air * ρ_ref ≈ exch.μ_0 rtol = FT(1e-5)
        TT.@test loc_ref.K_therm ≈ exch.K_0 rtol = FT(1e-5)
        TT.@test loc_ref.v_rho_scale ≈ sqrt(exch.ρ_0 / ρ_ref) rtol = FT(1e-5)

        # Upper-tropospheric scaling: lower pressure boosts D_vapor as 1/p
        T_ut = FT(233.15)
        ρ_ut = FT(0.35)
        loc_ut = CMC.air_transport_properties(exch, tps, ρ_ut, T_ut)
        p_ut = ρ_ut * TDI.Rd(tps) * T_ut
        rT = T_ut / exch.T_0
        TT.@test loc_ut.D_vapor ≈ exch.D_v0 * rT^exch.α_Dv * (exch.p_0 / p_ut) rtol = FT(1e-5)
        TT.@test loc_ut.D_vapor > 2 * aps.D_vapor
        TT.@test loc_ut.K_therm ≈ exch.K_0 * rT^(FT(1.5)) * (exch.T_0 + exch.S_K) / (T_ut + exch.S_K) rtol = FT(1e-5)
        TT.@test loc_ut.ν_air ≈
                 exch.μ_0 * rT^(FT(1.5)) * (exch.T_0 + exch.S_μ) / (T_ut + exch.S_μ) / ρ_ut rtol = FT(1e-5)
        TT.@test loc_ut.v_rho_scale ≈ sqrt(exch.ρ_0 / ρ_ut) rtol = FT(1e-5)

        # Guards keep helpers finite (positive transport properties,
        # non-negative G) at non-positive ρ and T
        for ρ_e in (FT(0), FT(-1), FT(1e-20), FT(1.2)), T_e in (FT(0), FT(-10), FT(150), FT(280))
            le = CMC.air_transport_properties(exch, tps, ρ_e, T_e)
            TT.@test isfinite(le.K_therm) && le.K_therm > 0
            TT.@test isfinite(le.D_vapor) && le.D_vapor > 0
            TT.@test isfinite(le.ν_air) && le.ν_air > 0
            TT.@test isfinite(le.v_rho_scale) && le.v_rho_scale > 0
            ge = CMC._G_func_ice_local(le.K_therm, le.D_vapor, tps, T_e, FT(0))
            TT.@test isfinite(ge) && ge >= 0
        end

        _td_override(k::String, v::Real) =
            CP.create_toml_dict(FT; override_file = Dict(k => Dict("value" => Float64(v), "type" => "float")))

        # Rate-level upper-tropospheric check against an independent formula so
        # dropping any local transport factor or v_rho_scale fails tightly.
        p_sat_ut = TDI.saturation_vapor_pressure_over_ice(tps, T_ut)
        TT.@test CMC.G_func_ice(aps, tps, T_ut, p_sat_ut) ===
                 CMC._G_func_ice_local(aps.K_therm, aps.D_vapor, tps, T_ut, p_sat_ut)
        q_sno_ut = FT(1e-4)
        q_sat_ut = p_sat_ut / (ρ_ut * TDI.Rᵥ(tps) * T_ut)
        mic_ut =
            (; q_tot = FT(1.2) * q_sat_ut + q_sno_ut, q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = q_sno_ut)
        th_ut = (; ρ = ρ_ut, T = T_ut)
        rate_ut = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, mic_ut, th_ut)
        D_exp = exch.D_v0 * rT^exch.α_Dv * (exch.p_0 / p_ut)
        K_exp = exch.K_0 * rT^FT(1.5) * (exch.T_0 + exch.S_K) / (T_ut + exch.S_K)
        ν_exp = exch.μ_0 * rT^FT(1.5) * (exch.T_0 + exch.S_μ) / (T_ut + exch.S_μ) / ρ_ut
        L_s = TDI.Lₛ(tps, T_ut)
        R_v = TDI.Rᵥ(tps)
        G_exp = inv(L_s / (K_exp * T_ut) * (L_s / (R_v * T_ut) - 1) + R_v * T_ut / (D_exp * p_sat_ut))
        sd_ut = CM1.size_distr_parameters(mp, mic_ut, th_ut)
        vel_s = mp.terminal_velocity.snow
        S_ut = TDI.supersaturation_over_ice(tps, mic_ut.q_tot, FT(0), q_sno_ut, ρ_ut, T_ut, p_sat_ut)
        pref_ut = 2 * exch.cap_ratio * 4 * FT(π) * sd_ut.n0_sno / ρ_ut * G_exp * sd_ut.λ_inv_sno^2 * S_ut
        vent_b_ut =
            snow.vent.b * cbrt(ν_exp / D_exp) /
            (snow.mass.r0 / sd_ut.λ_inv_sno)^((vel_s.ve + vel_s.Δv) / 2) *
            sqrt(2 * (sd_ut.v0_sno * sqrt(exch.ρ_0 / ρ_ut)) * vel_s.χv / ν_exp * sd_ut.λ_inv_sno) *
            vel_s.gamma_vent
        TT.@test rate_ut ≈ pref_ut * (snow.vent.a + vent_b_ut) rtol = FT(1e-5)

        # Quadrupling ρ_0 doubles v_rho_scale and scales the b_vent term by √2.
        mp_4rho = CMP.Microphysics1MParams(
            _td_override("snow_terminal_velocity_reference_air_density", 4 * exch.ρ_0),
        )
        rate_4rho = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp_4rho, tps, mic_ut, th_ut)
        TT.@test rate_4rho ≈ pref_ut * (snow.vent.a + sqrt(FT(2)) * vent_b_ut) rtol = FT(1e-5)

        # Zero capacitance disables exchange; zero exponents/Sutherland
        # constants are accepted.
        mp_zero_cap = CMP.Microphysics1MParams(_td_override("snow_capacitance_to_diameter_ratio", 0.0))
        TT.@test CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp_zero_cap, tps, mic_ut, th_ut) === zero(FT)
        for k_zero in (
            "water_vapor_diffusivity_temperature_exponent",
            "air_dynamic_viscosity_sutherland_temperature",
            "air_thermal_conductivity_sutherland_temperature",
        )
            TT.@test CMP.SnowExchange(_td_override(k_zero, 0.0)) isa CMP.SnowExchange{FT}
        end

        # Rate scales linearly with C / D_max for deposition, sublimation, and
        # snow melt, while accretion and rain evaporation stay invariant.
        mp_sph = CMP.Microphysics1MParams(_td_override("snow_capacitance_to_diameter_ratio", 0.5))
        for (q_tot_v, T_v, want_pos) in ((FT(3e-4), FT(260), false), (FT(5e-3), FT(260), true))
            mic = (; q_tot = q_tot_v, q_lcl = FT(1e-4), q_icl = FT(1e-5), q_rai = FT(1e-4), q_sno = FT(2e-4))
            th = (; ρ = FT(0.85), T = T_v)
            r_agg = TT.@inferred CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, mic, th)
            r_sph = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp_sph, tps, mic, th)
            TT.@test r_agg isa FT
            TT.@test want_pos ? (r_agg > 0) : (r_agg < 0)
            TT.@test r_agg ≈ FT(0.5) * r_sph rtol = FT(1e-6)
            TT.@test CM1.accretion(CMP.CloudLiquidSnowAccretion(), mp, tps, mic, th) ===
                     CM1.accretion(CMP.CloudLiquidSnowAccretion(), mp_sph, tps, mic, th)
            TT.@test CM1.conv_q_rai_to_q_vap(CMP.RainEvaporation(), mp, tps, mic, th) ===
                     CM1.conv_q_rai_to_q_vap(CMP.RainEvaporation(), mp_sph, tps, mic, th)
        end
        mic_w = (; q_tot = FT(5e-3), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(2e-4))
        th_w = (; ρ = FT(0.9), T = FT(276))
        m_agg = TT.@inferred CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, mic_w, th_w)
        m_sph = CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp_sph, tps, mic_w, th_w)
        TT.@test m_agg isa FT && m_agg > 0
        TT.@test m_agg ≈ FT(0.5) * m_sph rtol = FT(1e-6)
        # Thermal ventilation uses local Pr = cp_d * μ_air / K_therm
        loc_w = CMC.air_transport_properties(exch, tps, th_w.ρ, th_w.T)
        TT.@test loc_w.μ_air ≈ loc_w.ν_air * th_w.ρ rtol = FT(1e-5)
        Pr_w = TDI.cp_d(tps) * loc_w.μ_air / loc_w.K_therm
        TT.@test FT(0.68) < Pr_w < FT(0.75)

        # Validation rejects invalid signs and non-finite inputs directly on
        # SnowExchange as well as via Snow.
        for (k_bad, v_bad) in (
            ("snow_capacitance_to_diameter_ratio", -0.1),
            ("snow_capacitance_to_diameter_ratio", Inf),
            ("snow_capacitance_to_diameter_ratio", NaN),
            ("water_vapor_diffusivity_temperature_exponent", -0.5),
            ("water_vapor_diffusivity_temperature_exponent", NaN),
            ("water_vapor_diffusivity_temperature_exponent", Inf),
            ("snow_terminal_velocity_reference_air_density", 0.0),
            ("water_vapor_diffusivity_at_freezing", -1.0),
            ("air_dynamic_viscosity_at_freezing", 0.0),
            ("air_thermal_conductivity_at_freezing", -1.0),
            ("air_dynamic_viscosity_sutherland_temperature", -1.0),
            ("air_dynamic_viscosity_sutherland_temperature", Inf),
            ("air_thermal_conductivity_sutherland_temperature", -1.0),
            ("mean_sea_level_pressure", 0.0),
            ("temperature_water_freeze", 0.0),
        )
            td_bad = _td_override(k_bad, v_bad)
            TT.@test_throws ArgumentError CMP.SnowExchange(td_bad)
            TT.@test_throws ArgumentError CMP.Snow(td_bad)
        end

        # Zero-allocation sentinel under --check-bounds=no
        if Base.JLOptions().check_bounds != 1
            mic_a = (; q_tot = FT(5e-3), q_lcl = FT(1e-4), q_icl = FT(1e-5), q_rai = FT(0), q_sno = FT(1e-4))
            th_a = (; ρ = FT(0.75), T = FT(260))
            @noinline _alloc_snow_exch(m, t, mi, th) =
                @allocated CM1.exchange_q_sno_to_q_vap(CMP.DepositionAndSublimation(), m, t, mi, th)
            _alloc_snow_exch(mp, tps, mic_a, th_a)
            TT.@test _alloc_snow_exch(mp, tps, mic_a, th_a) == 0
            @noinline _alloc_snow_melt(m, t, mi, th) =
                @allocated CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), m, t, mi, th)
            _alloc_snow_melt(mp, tps, mic_w, th_w)
            TT.@test _alloc_snow_melt(mp, tps, mic_w, th_w) == 0
        end
    end

end

TT.@testset "Microphysics 1M Tests ($FT)" for FT in (Float64, Float32)
    test_microphysics1M(FT)
end
nothing
