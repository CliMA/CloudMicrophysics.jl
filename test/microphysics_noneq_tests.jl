import Test as TT

import ClimaParams

import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Common as CO
import CloudMicrophysics.MicrophysicsNonEq as CMNe

function test_microphysics_noneq(FT)

    ice = CMP.CloudIce(FT)
    liquid = CMP.CloudLiquid(FT)
    aps = CMP.AirProperties(FT)
    frs = CMP.Frostenberg2023(FT)
    fit = CMP.IceNumberTemperatureFit(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    Ch2022 = CMP.Chen2022VelType(FT)

    TT.@testset "τ_relax" begin
        # Default τ_relax values live in process_params
        mp = CMP.Microphysics1MParams(FT)
        TT.@test mp.process_params.cloud_liquid_formation.τ_relax ≈ FT(10)
        TT.@test mp.process_params.cloud_ice_formation.τ_relax ≈ FT(10)
    end

    TT.@testset "τ_relax Frostenberg" begin
        q_icl = FT(1e-4)
        T_cold = FT(250)
        ρ_frs = FT(0.8)
        τ_frs = CMNe.τ_relax(ice, aps, frs, q_icl, T_cold, ρ_frs)
        TT.@test τ_frs > FT(0)
        TT.@test isfinite(τ_frs)
        # Increasing ice content should decrease τ (larger crystals → faster relaxation)
        τ_frs_more = CMNe.τ_relax(ice, aps, frs, FT(10) * q_icl, T_cold, ρ_frs)
        TT.@test τ_frs_more < τ_frs
    end

    TT.@testset "τ_relax PrescribedIceNumber" begin
        q_icl = FT(1e-4)
        ρ_pin = FT(0.8)

        # Basic smoke test
        τ_pin = CMNe.τ_relax(ice, aps, q_icl, ρ_pin)
        TT.@test τ_pin > FT(0)
        TT.@test isfinite(τ_pin)

        # Increasing ice content should decrease τ (larger crystals → faster relaxation)
        τ_pin_more = CMNe.τ_relax(ice, aps, FT(10) * q_icl, ρ_pin)
        TT.@test τ_pin_more < τ_pin

        # Higher density (same q) → more ice mass per m³ → larger r
        # Since τ = 1/(4π D_v N_0 r) with N_0 fixed, larger r → smaller τ
        τ_dense = CMNe.τ_relax(ice, aps, q_icl, FT(1.2))
        TT.@test τ_dense < τ_pin
    end

    TT.@testset "ice_number_concentration temperature fit" begin
        T_freeze = fit.T_freeze
        N_0C = CMNe.ice_number_concentration(fit, T_freeze)
        TT.@test N_0C ≈ fit.N_ref * exp(fit.a)   # ~6e1 m⁻³ with the default fit
        TT.@test N_0C isa FT
        # held at the freezing-point value above freezing
        TT.@test CMNe.ice_number_concentration(fit, T_freeze + FT(5)) == N_0C
        # exponential increase toward colder temperatures: a factor exp(10 b) per 10 K
        N_m10 = CMNe.ice_number_concentration(fit, T_freeze - FT(10))
        N_m20 = CMNe.ice_number_concentration(fit, T_freeze - FT(20))
        TT.@test N_0C < N_m10 < N_m20
        TT.@test N_m10 / N_0C ≈ exp(10 * fit.b) rtol = FT(1e-5)
        TT.@test N_m20 / N_m10 ≈ exp(10 * fit.b) rtol = FT(1e-5)
        # cold-end cap
        TT.@test CMNe.ice_number_concentration(fit, FT(200)) == fit.N_max
    end

    TT.@testset "τ_relax TemperatureDependentIceNumber" begin
        q_icl = FT(1e-5)
        ρ = FT(0.8)
        T1, T2 = FT(263), FT(253)
        τ1 = CMNe.τ_relax(ice, aps, fit, q_icl, T1, ρ)
        τ2 = CMNe.τ_relax(ice, aps, fit, q_icl, T2, ρ)
        TT.@test τ1 > FT(0) && isfinite(τ1)
        TT.@test τ1 isa FT
        TT.@test τ2 < τ1   # more crystals at colder T → faster relaxation
        # above the 1 μm radius floor, τ ∝ N^(-2/3)
        N1 = CMNe.ice_number_concentration(fit, T1)
        N2 = CMNe.ice_number_concentration(fit, T2)
        TT.@test τ2 / τ1 ≈ (N2 / N1)^(-FT(2) / 3) rtol = FT(1e-4)
        # identical to the prescribed-number timescale evaluated with N_0 = N_ice(T)
        ice_N1 = CMP.CloudIce(; ice.pdf, ice.mass, ice.ρᵢ, ice.r_eff, N_0 = N1)
        TT.@test τ1 ≈ CMNe.τ_relax(ice_N1, aps, q_icl, ρ)
        # hours at -10 °C for a typical ice content, versus seconds for a dense prescribed
        # number (5e8 m⁻³; compared explicitly so the test does not depend on the ClimaParams default)
        TT.@test FT(3600) < τ1 < FT(24 * 3600)
        ice_dense = CMP.CloudIce(; ice.pdf, ice.mass, ice.ρᵢ, ice.r_eff, N_0 = FT(5e8))
        TT.@test τ1 > FT(100) * CMNe.τ_relax(ice_dense, aps, q_icl, ρ)
    end

    TT.@testset "TemperatureDependentIceNumber conv_q_vap_to_q_icl" begin
        ρ = FT(0.8)
        T = FT(273 - 10)
        qᵥ_si = TDI.p2q(tps, T, ρ, TDI.saturation_vapor_pressure_over_ice(tps, T))
        mp_fit = (; cloud = (; ice), air_properties = aps, process_params = (; cloud_ice_formation = fit))
        opt = CMP.TemperatureDependentIceNumber()

        #! format: off
        _conv(q_tot, q_icl, ρ, T) = CMNe.conv_q_vap_to_q_icl(
            opt, mp_fit, tps,
            (; q_tot, q_lcl = FT(0), q_icl, q_rai = FT(0), q_sno = FT(0)),
            (; ρ, T),
        )
        #! format: on

        # sign tests
        TT.@test _conv(FT(1.5) * qᵥ_si, FT(0), ρ, T) > FT(0)
        TT.@test _conv(FT(0.5) * qᵥ_si, FT(1e-4), ρ, T) < FT(0)
        TT.@test _conv(FT(0.5) * qᵥ_si, FT(0), ρ, T) == FT(0)   # nothing to sublimate
        TT.@test _conv(qᵥ_si, FT(0), ρ, T) ≈ FT(0)
        TT.@test _conv(FT(1.5) * qᵥ_si, FT(1e-5), ρ, T) isa FT

        # equals the constant-τ kernel evaluated at the fit's τ, which the accessor returns
        micro = (; q_tot = FT(1.5) * qᵥ_si, q_lcl = FT(0), q_icl = FT(1e-5), q_rai = FT(0), q_sno = FT(0))
        τ = CMNe.τ_vap_to_q_icl(opt, mp_fit, tps, micro, (; ρ, T))
        TT.@test τ == CMNe.τ_relax(ice, aps, fit, micro.q_icl, T, ρ)
        TT.@test _conv(micro.q_tot, micro.q_icl, ρ, T) ==
                 CMNe.conv_q_vap_to_q_icl(τ, tps, micro, (; ρ, T))

        # deposition per unit supersaturation is faster at colder temperatures (more crystals)
        T2 = FT(273 - 20)
        qᵥ_si2 = TDI.p2q(tps, T2, ρ, TDI.saturation_vapor_pressure_over_ice(tps, T2))
        rate_per_excess(T_, q_si_) = _conv(FT(1.5) * q_si_, FT(1e-5), ρ, T_) / (FT(0.5) * q_si_)
        TT.@test rate_per_excess(T2, qᵥ_si2) > rate_per_excess(T, qᵥ_si)

        # INP limiter: no deposition above freezing; sublimation still allowed
        T_warm = FT(280)
        qᵥ_si_w = TDI.p2q(tps, T_warm, ρ, TDI.saturation_vapor_pressure_over_ice(tps, T_warm))
        TT.@test _conv(FT(1.5) * qᵥ_si_w, FT(0), ρ, T_warm) == FT(0)
        TT.@test _conv(FT(0.5) * qᵥ_si_w, FT(1e-3), ρ, T_warm) < FT(0)

        # deposition temperature limits: none above T_dep_max, and above T_vap_nuc only with cloud liquid
        fit_lim = CMP.IceNumberTemperatureFit(;
            fit.N_ref, fit.a, fit.b, fit.N_max, fit.T_freeze, T_dep_max = FT(268.15), T_vap_nuc = FT(248.15),
        )
        mp_lim = (; cloud = (; ice), air_properties = aps, process_params = (; cloud_ice_formation = fit_lim))
        function _conv_lim(mp_, T_, RHi, q_lcl)
            q_icl = FT(1e-5)
            q_si = TDI.p2q(tps, T_, ρ, TDI.saturation_vapor_pressure_over_ice(tps, T_))
            micro = (; q_tot = RHi * q_si + q_lcl + q_icl, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0))
            return CMNe.conv_q_vap_to_q_icl(opt, mp_, tps, micro, (; ρ, T = T_))
        end
        q_lcl = FT(1e-4)
        TT.@test _conv_lim(mp_lim, FT(270), FT(1.05), q_lcl) == FT(0)
        TT.@test _conv_lim(mp_lim, FT(260), FT(1.05), FT(0)) == FT(0)
        TT.@test _conv_lim(mp_lim, FT(260), FT(1.05), q_lcl) == _conv_lim(mp_fit, FT(260), FT(1.05), q_lcl) > FT(0)
        TT.@test _conv_lim(mp_lim, FT(240), FT(1.05), FT(0)) == _conv_lim(mp_fit, FT(240), FT(1.05), FT(0)) > FT(0)
        TT.@test _conv_lim(mp_lim, FT(260), FT(0.9), FT(0)) == _conv_lim(mp_fit, FT(260), FT(0.9), FT(0)) < FT(0)
        TT.@test _conv_lim(mp_fit, FT(260), FT(1.05), FT(0)) > FT(0)
        TT.@test _conv_lim(mp_lim, FT(260), FT(1.05), FT(5e-11)) == FT(0)   # liquid below q_min counts as none
        # the timescale accessor reports a blocked deposition as no relaxation
        micro_lim = (; q_tot = FT(1.05) * qᵥ_si, q_lcl = FT(0), q_icl = FT(1e-5), q_rai = FT(0), q_sno = FT(0))
        TT.@test CMNe.τ_vap_to_q_icl(opt, mp_lim, tps, micro_lim, (; ρ, T)) == FT(Inf)
        TT.@test isfinite(CMNe.τ_vap_to_q_icl(opt, mp_fit, tps, micro_lim, (; ρ, T)))
    end

    TT.@testset "CondEvap_DepSub" begin



        ρ = FT(0.8)
        T = FT(273 - 10)

        pᵥ_sl = TDI.saturation_vapor_pressure_over_liquid(tps, T)
        qᵥ_sl = TDI.p2q(tps, T, ρ, pᵥ_sl)

        pᵥ_si = TDI.saturation_vapor_pressure_over_ice(tps, T)
        qᵥ_si = TDI.p2q(tps, T, ρ, pᵥ_si)

        #! format: off
        # Test helpers (call the timescale kernels directly with an explicit τ)
        T_hom = FT(233)
        _conv_lcl(q_tot, q_lcl, q_icl, ρ, T) = CMNe.conv_q_vap_to_q_lcl(
            FT(10),
            tps,
            (; q_tot, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0)),
            (; ρ, T);
            T_hom,
        )

        _conv_icl(q_tot, q_lcl, q_icl, ρ, T) = CMNe.conv_q_vap_to_q_icl(
            FT(10),
            tps,
            (; q_tot, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0)),
            (; ρ, T)
        )

        _conv_icl_dep(q_tot, q_lcl, q_icl, ρ, T) = CMNe.conv_q_vap_to_q_icl(
            CMP.TemperatureDependent(),
            (; cloud = (; ice), air_properties = aps,
                process_params = (; cloud_ice_formation = (; τ_relax = FT(10), frostenberg = frs))),
            tps,
            (; q_tot, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0)),
            (; ρ, T)
        )

        # test sign
        TT.@test _conv_lcl(FT(0.5 * qᵥ_sl), FT(0), FT(0), ρ, T) == FT(0)
        TT.@test _conv_lcl(FT(1.5 * qᵥ_sl), FT(0), FT(0), ρ, T) > FT(0)
        TT.@test _conv_lcl(         qᵥ_sl,  FT(0), FT(0), ρ, T) ≈ FT(0)

        TT.@test _conv_icl(FT(0.5 * qᵥ_si), FT(0), FT(0), ρ, T) == FT(0)
        TT.@test _conv_icl(FT(1.5 * qᵥ_si), FT(0), FT(0), ρ, T) > FT(0)
        TT.@test _conv_icl(         qᵥ_si,  FT(0), FT(0), ρ, T) ≈ FT(0)

        # smoke test for values
        TT.@test _conv_lcl(FT(1.2 * qᵥ_sl), FT(0), FT(0), ρ, T) ≈ 3.763045798130144e-5  rtol = 1e-6
        TT.@test _conv_icl(FT(1.2 * qᵥ_si), FT(0), FT(0), ρ, T) ≈ 3.235984203087906e-5 rtol = 1e-6

        TT.@test _conv_lcl(FT(1.2 * qᵥ_sl), FT(0), FT(0), ρ, T) ≈ 3.7630474f-5 rtol = 1e-6
        TT.@test _conv_icl(FT(1.2 * qᵥ_si), FT(0), FT(0), ρ, T) ≈ 3.2359854f-5 rtol = 1e-6

        # ice grows faster than liquid (same saturation excess w.r.t. liquid)
        TT.@test _conv_lcl(FT(1.2 * qᵥ_sl), FT(0), FT(0), ρ, T) <
                 _conv_icl(FT(1.2 * qᵥ_sl), FT(0), FT(0), ρ, T)

        # --- INP limiter: above freezing, positive ice deposition should be zero ---
        T_warm = FT(280) # above freezing
        pᵥ_si_w = TDI.saturation_vapor_pressure_over_ice(tps, T_warm)
        qᵥ_si_w = TDI.p2q(tps, T_warm, ρ, pᵥ_si_w)
        pᵥ_sl_w = TDI.saturation_vapor_pressure_over_liquid(tps, T_warm)
        qᵥ_sl_w = TDI.p2q(tps, T_warm, ρ, pᵥ_sl_w)

        # Supersaturated w.r.t. ice above freezing → would deposit, but INP limiter zeros it
        TT.@test _conv_icl(FT(1.5 * qᵥ_si_w), FT(0), FT(0), ρ, T_warm) == FT(0)
        # Liquid condensation above freezing should be unaffected
        TT.@test _conv_lcl(FT(1.5 * qᵥ_sl_w), FT(0), FT(0), ρ, T_warm) > FT(0)
        # Ice sublimation (negative tendency) above freezing should NOT be limited
        TT.@test _conv_icl(FT(0.5 * qᵥ_si_w), FT(0), FT(0.001), ρ, T_warm) <= FT(0)

        # --- Homogeneous limiter: below T_hom, positive liquid condensation should be zero ---
        T_cold = FT(220) # well below T_hom ≈ 233 K
        pᵥ_sl_c = TDI.saturation_vapor_pressure_over_liquid(tps, T_cold)
        qᵥ_sl_c = TDI.p2q(tps, T_cold, ρ, pᵥ_sl_c)
        # Supersaturated w.r.t. liquid below T_hom → would condense, but limiter zeros it
        TT.@test _conv_lcl(FT(1.5 * qᵥ_sl_c), FT(0), FT(0), ρ, T_cold) == FT(0)
        # Liquid evaporation below T_hom should NOT be limited
        TT.@test _conv_lcl(FT(0.5 * qᵥ_sl_c), FT(0.001), FT(0), ρ, T_cold) < FT(0)

        # --- Asymmetric τ_dep ≠ τ_sub ---
        # Faster sublimation (smaller τ_relax) should give a larger magnitude sublimation rate
        # We test by calling the constant-timescale kernel with different τ values
        function _conv_icl_custom(τ, q_tot, q_lcl, q_icl, ρ, T)
            CMNe.conv_q_vap_to_q_icl(
                τ,
                tps,
                (; q_tot, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0)),
                (; ρ, T)
            )
        end
        sub_fast = _conv_icl_custom(FT(1), FT(0.5 * qᵥ_si), FT(0), FT(0.001), ρ, T)
        sub_slow = _conv_icl_custom(FT(100), FT(0.5 * qᵥ_si), FT(0), FT(0.001), ρ, T)
        TT.@test sub_fast < sub_slow  # faster sublimation → more negative

        # Deposition rate with TemperatureDependent should depend only on τ_dep, not τ_sub
        # (τ_sub is only used for sublimation, deposition uses the Frostenberg timescale)
        function _conv_icl_dep_custom(τ_sub, q_tot, q_lcl, q_icl, ρ, T)
            CMNe.conv_q_vap_to_q_icl(
                CMP.TemperatureDependent(),
                (; cloud = (; ice), air_properties = aps,
                    process_params = (; cloud_ice_formation = (; τ_relax = τ_sub, frostenberg = frs))),
                tps,
                (; q_tot, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0)),
                (; ρ, T)
            )
        end
        dep_a = _conv_icl_dep_custom(FT(1), FT(1.5 * qᵥ_si), FT(0), FT(0), ρ, T)
        dep_b = _conv_icl_dep_custom(FT(100), FT(1.5 * qᵥ_si), FT(0), FT(0), ρ, T)
        TT.@test dep_a ≈ dep_b  # τ_sub doesn't affect deposition

        #! format: on
    end

    TT.@testset "PrescribedIceNumber conv_q_vap_to_q_icl" begin
        ρ = FT(0.8)
        T = FT(273 - 10)

        pᵥ_si = TDI.saturation_vapor_pressure_over_ice(tps, T)
        qᵥ_si = TDI.p2q(tps, T, ρ, pᵥ_si)

        #! format: off
        _conv_pin(q_tot, q_lcl, q_icl, ρ, T) = CMNe.conv_q_vap_to_q_icl(
            CMP.PrescribedIceNumber(),
            (; cloud = (; ice), air_properties = aps, process_params = (;)),
            tps,
            (; q_tot, q_lcl, q_icl, q_rai = FT(0), q_sno = FT(0)),
            (; ρ, T)
        )
        #! format: on

        # Sign tests
        TT.@test _conv_pin(FT(0.5 * qᵥ_si), FT(0), FT(0), ρ, T) == FT(0)
        TT.@test _conv_pin(FT(1.5 * qᵥ_si), FT(0), FT(0), ρ, T) > FT(0)
        TT.@test _conv_pin(qᵥ_si, FT(0), FT(0), ρ, T) ≈ FT(0)

        # INP limiter: above freezing, positive ice deposition should be zero
        T_warm = FT(280)
        pᵥ_si_w = TDI.saturation_vapor_pressure_over_ice(tps, T_warm)
        qᵥ_si_w = TDI.p2q(tps, T_warm, ρ, pᵥ_si_w)
        TT.@test _conv_pin(FT(1.5 * qᵥ_si_w), FT(0), FT(0), ρ, T_warm) == FT(0)

        # Ice sublimation above freezing should NOT be limited
        TT.@test _conv_pin(FT(0.5 * qᵥ_si_w), FT(0), FT(0.001), ρ, T_warm) <= FT(0)

        # The tendency should differ from a constant-timescale result (τ depends on q_icl, ρ)
        rate_a = _conv_pin(FT(1.5 * qᵥ_si), FT(0), FT(1e-5), ρ, T)
        rate_b = _conv_pin(FT(1.5 * qᵥ_si), FT(0), FT(1e-3), ρ, T)
        TT.@test rate_a != rate_b  # timescale changes with q_icl
    end

    TT.@testset "OptionParamsMismatch" begin
        # passing an option inconsistent with how `mp` was built must fail
        # with an actionable error, not an obscure field-access failure (or a
        # silent success: TemperatureDependent params also carry `τ_relax`)
        mp = CMP.Microphysics1MParams(FT)
        mpTD = CMP.Microphysics1MParams(FT; cloud_ice_formation = CMP.TemperatureDependent())
        mpPIN = CMP.Microphysics1MParams(FT; cloud_ice_formation = CMP.PrescribedIceNumber())
        mpTDIN = CMP.Microphysics1MParams(FT; cloud_ice_formation = CMP.TemperatureDependentIceNumber())
        mpNoLiq = CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing)
        micro = (; q_tot = FT(1e-2), q_lcl = FT(1e-3), q_icl = FT(1e-3), q_rai = FT(0), q_sno = FT(0))
        thermo = (; ρ = FT(0.8), T = FT(263))
        TT.@test_throws ArgumentError CMNe.conv_q_vap_to_q_icl(CMP.ConstantTimescale(), mpTD, tps, micro, thermo)
        TT.@test_throws ArgumentError CMNe.conv_q_vap_to_q_icl(CMP.ConstantTimescale(), mpPIN, tps, micro, thermo)
        TT.@test_throws ArgumentError CMNe.conv_q_vap_to_q_icl(CMP.TemperatureDependent(), mp, tps, micro, thermo)
        TT.@test_throws ArgumentError CMNe.conv_q_vap_to_q_lcl(CMP.CloudLiquidFormation(), mpNoLiq, tps, micro, thermo)
        TT.@test_throws ArgumentError CMNe.conv_q_vap_to_q_icl(
            CMP.TemperatureDependentIceNumber(),
            mp,
            tps,
            micro,
            thermo,
        )
        TT.@test_throws ArgumentError CMNe.conv_q_vap_to_q_icl(
            CMP.TemperatureDependentIceNumber(),
            mpTD,
            tps,
            micro,
            thermo,
        )
        TT.@test_throws ArgumentError CMNe.conv_q_vap_to_q_icl(CMP.ConstantTimescale(), mpTDIN, tps, micro, thermo)
        # the timescale accessors check the pairing too
        TT.@test_throws ArgumentError CMNe.τ_vap_to_q_lcl(CMP.CloudLiquidFormation(), mpNoLiq, tps, micro, thermo)
        TT.@test_throws ArgumentError CMNe.τ_vap_to_q_icl(CMP.ConstantTimescale(), mpTD, tps, micro, thermo)
        TT.@test_throws ArgumentError CMNe.τ_vap_to_q_icl(CMP.TemperatureDependent(), mp, tps, micro, thermo)
        TT.@test_throws ArgumentError CMNe.τ_vap_to_q_icl(CMP.TemperatureDependentIceNumber(), mpTD, tps, micro, thermo)
        # matched combinations still work
        TT.@test CMNe.conv_q_vap_to_q_icl(CMP.ConstantTimescale(), mp, tps, micro, thermo) isa FT
        TT.@test CMNe.conv_q_vap_to_q_icl(CMP.TemperatureDependent(), mpTD, tps, micro, thermo) isa FT
        TT.@test CMNe.conv_q_vap_to_q_lcl(CMP.CloudLiquidFormation(), mp, tps, micro, thermo) isa FT
        TT.@test CMNe.conv_q_vap_to_q_icl(CMP.TemperatureDependentIceNumber(), mpTDIN, tps, micro, thermo) isa FT
        TT.@test CMNe.τ_vap_to_q_lcl(CMP.CloudLiquidFormation(), mp, tps, micro, thermo) isa FT
        TT.@test CMNe.τ_vap_to_q_icl(CMP.ConstantTimescale(), mp, tps, micro, thermo) isa FT
        TT.@test CMNe.τ_vap_to_q_icl(CMP.TemperatureDependent(), mpTD, tps, micro, thermo) isa FT
        TT.@test CMNe.τ_vap_to_q_icl(CMP.TemperatureDependentIceNumber(), mpTDIN, tps, micro, thermo) isa FT
    end



    TT.@testset "Cloud condensate sedimentation - liquid" begin
        #setup
        ρ = FT(1.1)
        q_lcl = FT(1 * 1e-3)
        stokes_vel = CMP.StokesRegimeVelType(FT)

        #action
        vt_zero = CMNe.terminal_velocity(liquid, stokes_vel, ρ, FT(0))
        vt_liq = CMNe.terminal_velocity(liquid, stokes_vel, ρ, q_lcl)
        v_double = CMNe.terminal_velocity(liquid, stokes_vel, ρ, q_lcl * 2)

        #test
        TT.@test vt_zero == FT(0)
        TT.@test vt_liq > FT(0)

        # Test Stokes law scaling: v ∝ D² and D ∝ (q/N)^(1/3), so v ∝ q^(2/3)
        # Doubling q should scale velocity by 2^(2/3) ≈ 1.587
        expected_ratio = FT(2)^(FT(2) / 3)
        TT.@test v_double / vt_liq ≈ expected_ratio rtol = 1e-6
    end

    TT.@testset "Cloud condensate sedimentation - ice" begin
        #setup
        ρ = FT(0.75)
        q_icl = FT(0.5 * 1e-3)

        #action
        vt_zero = CMNe.terminal_velocity(ice, Ch2022.small_ice, ρ, FT(0))
        vt_ice = CMNe.terminal_velocity(ice, Ch2022.small_ice, ρ, q_icl)
        v_bigger = CMNe.terminal_velocity(ice, Ch2022.small_ice, ρ, q_icl * 2)

        #test
        TT.@test vt_zero == FT(0)
        TT.@test vt_ice > FT(0)  # Updated regression: 6/π factor added
        TT.@test v_bigger > vt_ice
    end

    TT.@testset "Cloud condensate sedimentation - ice velocity bound" begin
        ρ = FT(0.75)
        vel = Ch2022.small_ice
        TT.@test vel.v_max == FT(1.5)

        # monodisperse velocity at the mean volume diameter, before the bound
        w_unbounded(q) =
            CO.particle_terminal_velocity(vel, ρ, ice.ρᵢ)(cbrt(FT(6 / π) * ρ * q / ice.N_0 / ice.ρᵢ))

        # for w ≪ v_max, the bound lowers the velocity by a factor 1 - (w / v_max)² / 2
        q_small = FT(1e-6)
        w_small = w_unbounded(q_small)
        vt_small = TT.@inferred CMNe.terminal_velocity(ice, vel, ρ, q_small)
        TT.@test vt_small isa FT
        TT.@test 0 < w_small < vel.v_max / 50
        TT.@test vt_small < w_small
        TT.@test vt_small ≈ w_small rtol = (w_small / vel.v_max)^2

        # at intermediate w, the velocity follows w / √(1 + (w / v_max)²)
        q_mid = FT(1e-3)
        w_mid = w_unbounded(q_mid)
        vt_mid = TT.@inferred CMNe.terminal_velocity(ice, vel, ρ, q_mid)
        TT.@test vel.v_max / 4 < w_mid < vel.v_max
        TT.@test vt_mid ≈ w_mid / sqrt(1 + (w_mid / vel.v_max)^2) rtol = 10 * eps(FT)

        # bounded by v_max at large q / low density
        vt_extreme = TT.@inferred CMNe.terminal_velocity(ice, vel, FT(0.1), FT(0.05))
        TT.@test vt_extreme isa FT
        TT.@test 0 < vt_extreme < vel.v_max

        # for w ≫ v_max, the velocity saturates at v_max
        q_icl = FT(0.5 * 1e-3)
        (; A, B, C, E, F, G, cutoff) = vel
        vel_low = CMP.Chen2022VelTypeSmallIce(; A, B, C, E, F, G, cutoff, v_max = w_unbounded(q_icl) / 100)
        vt_low = TT.@inferred CMNe.terminal_velocity(ice, vel_low, ρ, q_icl)
        TT.@test vt_low isa FT
        TT.@test vt_low < vel_low.v_max
        TT.@test vt_low ≈ vel_low.v_max rtol = 1e-4
        TT.@test CMNe.terminal_velocity(ice, vel_low, ρ, FT(0)) == FT(0)
    end

    TT.@testset "Solver relaxation descriptors, 2M overloads, and deposition limits" begin
        ρ = FT(0.9)
        mp_2m = CMP.Microphysics2MParams(FT; with_ice = false)
        micro = (; q_tot = FT(8e-3), q_lcl = FT(2e-4), q_icl = FT(1e-4), q_rai = FT(0), q_sno = FT(0))
        thermo = (; ρ, T = FT(258))
        TT.@test (TT.@inferred CMNe.conv_q_vap_to_q_lcl(mp_2m.warm_rain.condevap, tps, micro, thermo)) ===
                 CMNe.conv_q_vap_to_q_lcl(mp_2m.warm_rain.condevap.τ_relax, tps, micro, thermo)
        subdep = CMP.SubDep2M(FT)
        TT.@test (TT.@inferred CMNe.conv_q_vap_to_q_icl(subdep, tps, micro, thermo)) ===
                 CMNe.conv_q_vap_to_q_icl(subdep.τ_relax, tps, micro, thermo)

        # Cloud liquid relaxation descriptor: active vs homogeneous-freezing vs disabled
        mp_lcl = CMP.Microphysics1MParams(FT)
        mp_no_lcl = CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing)
        T_hom = CMP.process_params(mp_lcl, CMP.CloudLiquidFormation()).T_hom
        for (T_test, expect_blocked) in ((FT(260), false), (T_hom - FT(5), true))
            th = (; ρ, T = T_test)
            rel = TT.@inferred CMNe.relaxation_q_vap_to_q_lcl(CMP.CloudLiquidFormation(), mp_lcl, tps, micro, th)
            TT.@test rel.S === CMNe.conv_q_vap_to_q_lcl(CMP.CloudLiquidFormation(), mp_lcl, tps, micro, th)
            TT.@test rel.τ === CMNe.τ_vap_to_q_lcl(CMP.CloudLiquidFormation(), mp_lcl, tps, micro, th)
            TT.@test rel.condensation_blocked === expect_blocked
        end
        rel_off = TT.@inferred CMNe.relaxation_q_vap_to_q_lcl(nothing, mp_no_lcl, tps, micro, thermo)
        TT.@test rel_off === (; S = zero(FT), τ = FT(Inf), condensation_blocked = true)

        # Cloud ice relaxation descriptor and deposition limits across all options
        T_freeze = TDI.T_freeze(tps)
        for opt in (
            nothing,
            CMP.ConstantTimescale(),
            CMP.PrescribedIceNumber(),
            CMP.TemperatureDependent(),
            CMP.TemperatureDependentIceNumber(),
        )
            mp_i = CMP.Microphysics1MParams(FT; cloud_ice_formation = opt)
            lims = TT.@inferred CMNe.ice_deposition_limits(opt, mp_i, tps)
            if opt isa CMP.TemperatureDependentIceNumber
                fit_i = CMP.process_params(mp_i, opt)
                TT.@test lims === (; T_dep_max = fit_i.T_dep_max, T_vap_nuc = fit_i.T_vap_nuc)
            else
                TT.@test lims === (; T_dep_max = T_freeze, T_vap_nuc = T_freeze)
            end
            for T_test in (FT(245), FT(265), T_freeze + FT(3))
                th = (; ρ, T = T_test)
                rel = TT.@inferred CMNe.relaxation_q_vap_to_q_icl(opt, mp_i, tps, micro, th)
                TT.@test rel.S === CMNe.conv_q_vap_to_q_icl(opt, mp_i, tps, micro, th)
                TT.@test rel.τ === CMNe.τ_vap_to_q_icl(opt, mp_i, tps, micro, th)
                TT.@test rel.τ_reverse === CMNe.τ_reverse_vap_to_q_icl(opt, mp_i, tps, micro, th)
                TT.@test rel.deposition_blocked ===
                         (TT.@inferred CMNe.ice_deposition_blocked(opt, mp_i, tps, T_test, micro.q_lcl))
                if isnothing(opt) || T_test > T_freeze
                    TT.@test rel.deposition_blocked
                end
            end
        end
    end
end

TT.@testset "Microphysics Non-Equilibrium Tests ($FT)" for FT in (Float64, Float32)
    test_microphysics_noneq(FT)
end
nothing
