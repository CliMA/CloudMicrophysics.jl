import Test as TT

import ClimaParams
import ForwardDiff as FD
import CloudMicrophysics as CM
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Common as CO
import CloudMicrophysics.Parameters as CMP

TT.@testset "logistic_function unit tests" begin

    TT.@test CO.logistic_function(-1.0, 1.0, 2.0) == 0.0
    TT.@test CO.logistic_function(0.0, 1.0, 2.0) == 0.0
    TT.@test CO.logistic_function(1.0, 1.0, 2.0) == 0.5
    TT.@test CO.logistic_function(2.0, 1.0, 2.0) ≈ 0.9525 atol = 1e-4

    TT.@test CO.logistic_function(1.0, 0.0, 2.0) == 1.0
    TT.@test CO.logistic_function(0.0, 0.0, 2.0) == 0.0
end

TT.@testset "logistic_function_integral unit tests" begin

    TT.@test CO.logistic_function_integral(-1.0, 1.0, 2.0) == 0.0
    TT.@test CO.logistic_function_integral(0.0, 1.0, 2.0) == 0.0
    TT.@test CO.logistic_function_integral(1.0, 1.0, 2.0) ≈ 0.3115 atol = 1e-4
    TT.@test CO.logistic_function_integral(3.0, 1.0, 2.0) ≈ 2.0 atol = 1e-2

    TT.@test CO.logistic_function_integral(1.0, 0.0, 2.0) == 1.0
    TT.@test CO.logistic_function_integral(0.0, 0.0, 2.0) == 0.0

    # the integral against its exact value, also far below the threshold and for a steep transition
    exact(x, x_0, k) = (t = -log1p(-exp(-big(k))) / k; x_0 * (log1p(exp(k * (big(x) / x_0 - 1 + t))) / k - t))
    for FT in (Float32, Float64),
        k in FT.((2, 10, 100)),
        r in (1e-30, 1e-12, 1e-3, 0.1, 0.5, 0.9, 0.999, 1, 1.001, 2, 10)

        x_0 = FT(5e-4)
        x = FT(r) * x_0
        TT.@test CO.logistic_function_integral(x, x_0, k) ≈ exact(x, x_0, k) rtol = 64 * eps(FT) atol =
            max(4 * eps(FT) * x_0 * max(r - 1, 0), floatmin(FT) / eps(FT))
    end
    TT.@test isfinite(CO.logistic_function_integral(0.999f0, 1.0f0, 100.0f0))

    # the derivative is the logistic function, continuous across the threshold, where `k x / x_0` can round to `k`
    for FT in (Float32, Float64), k in FT.((2, 10, 100)), x_0 in FT.((1e-7, 5e-4, 1))
        slope(x) = FD.derivative(y -> CO.logistic_function_integral(y, x_0, k), x)
        for x in (prevfloat(x_0, 2), prevfloat(x_0), x_0, nextfloat(x_0))
            TT.@test slope(x) ≈ inv(1 + exp(-k * CO.logistic_translation(k))) rtol = 8 * k * eps(FT)
        end
        TT.@test slope(FT(1e4) * x_0) ≈ 1
    end

    # the type follows every argument, also the translation
    trnslt = FD.Dual{Nothing}(CO.logistic_translation(2.0), 1.0)
    TT.@test TT.@inferred(CO.logistic_function_integral(1.0, 1.0, 2.0, trnslt)) isa typeof(trnslt)
end

TT.@testset "Chen2022_log_inv" begin
    λ_inv = 2e-4
    TT.@test CO.Chen2022_log_inv(0.0, log(λ_inv), λ_inv) === -log(λ_inv)
    TT.@test CO.Chen2022_log_inv(3.0, log(λ_inv), λ_inv) === log(1 / λ_inv + 3.0)
    # at c = 0 the value has the type and the derivatives of log(1 / λ_inv + c)
    c = FD.Dual{Nothing}(0.0, 0.0)
    TT.@test TT.@inferred(CO.Chen2022_log_inv(c, log(λ_inv), λ_inv)) isa typeof(c)
    TT.@test FD.derivative(c -> CO.Chen2022_log_inv(c, log(λ_inv), λ_inv), 0.0) ≈ λ_inv
    TT.@test FD.derivative(λ -> CO.Chen2022_log_inv(0.0, log(λ), λ), λ_inv) ≈ -1 / λ_inv
end

function test_H2SO4_soln_saturation_vapor_pressure(FT)

    H2SO4_prs = CMP.H2SO4SolutionParameters(FT)

    TT.@testset "H2SO4 solution saturated vapor pressure" begin

        T_warm = FT(225.0)
        T_cold = FT(200.0)
        x_sulph = FT(0.1)

        # Note: @assert removed for GPU compatibility - T bounds no longer throw

        # p_sol should be higher at warmer temperatures
        TT.@test CO.H2SO4_soln_saturation_vapor_pressure(
            H2SO4_prs,
            x_sulph,
            T_warm,
        ) > CO.H2SO4_soln_saturation_vapor_pressure(
            H2SO4_prs,
            x_sulph,
            T_cold,
        )
    end
end

function test_a_w_xT(FT)

    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    H2SO4_prs = CMP.H2SO4SolutionParameters(FT)

    TT.@testset "a_w_xT" begin

        T_warm = FT(229.2)
        T_cold = FT(228.8)
        x_sulph_low = FT(0.06)
        x_sulph_high = FT(0.1)

        # a_w greater at warmer temperatures
        for x_sulph in [x_sulph_high, x_sulph_low]
            TT.@test CO.a_w_xT(H2SO4_prs, tps, x_sulph, T_cold) <
                     CO.a_w_xT(H2SO4_prs, tps, x_sulph, T_warm)
        end

        # a_w greater at lower sulphuric acid concentration
        for T in [T_warm, T_cold]
            TT.@test CO.a_w_xT(H2SO4_prs, tps, x_sulph_high, T) <
                     CO.a_w_xT(H2SO4_prs, tps, x_sulph_low, T)
        end
    end
end

function test_a_w_eT(FT)

    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)

    TT.@testset "a_w_eT" begin

        T_warm = FT(285)
        T_cold = FT(251)
        e_high = FT(1088)
        e_low = FT(544)

        # a_w greater at higher altitudes
        TT.@test CO.a_w_eT(tps, e_low, T_cold) > CO.a_w_eT(tps, e_high, T_warm)

        # a_w greater at greater partial pressures
        for T in [T_warm, T_cold]
            TT.@test CO.a_w_eT(tps, e_low, T) < CO.a_w_eT(tps, e_high, T)
        end
    end
end

function test_a_w_ice(FT)

    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)

    TT.@testset "a_w_ice" begin

        T_warm = FT(240)
        T_cold = FT(230)

        # a_w greater at warmer temperatures
        TT.@test CO.a_w_ice(tps, T_cold) < CO.a_w_ice(tps, T_warm)

    end
end

function test_Chen_coefficients(FT)
    ρ = FT(1.2)
    tol = 10 * eps(FT)
    Ch2022 = CMP.Chen2022VelType(FT)
    snow = CMP.Snow(FT)
    ice = CMP.CloudIce(FT)

    TT.@testset "Chen terminal velocity rain (B1)" begin
        aiu, bi, ciu = CO.Chen2022_vel_coeffs(Ch2022.rain, ρ)

        TT.@test all(
            isapprox.(
                aiu,
                [
                    FT(286768.02047954104),
                    FT(-1.6916433443360287e6),
                    FT(9843.240767655458),
                ],
                rtol = tol,
            ),
        )
        TT.@test all(
            isapprox.(
                bi,
                [FT(2.249342), FT(2.249342), FT(1.098942)],
                rtol = tol,
            ),
        )
        TT.@test all(
            isapprox.(ciu, [FT(0), FT(184.325), FT(184.325)], rtol = tol),
        )
    end

    TT.@testset "Chen terminal velocity small ice (B2)" begin
        aiu, bi, ciu = CO.Chen2022_vel_coeffs(Ch2022.small_ice, ρ, ice.ρᵢ)

        TT.@test all(
            isapprox.(aiu, [312.9777159510928, -316.5335670126842], rtol = tol),
        )
        TT.@test all(
            isapprox.(bi, [0.7295470725655279, 0.7295470725655279], rtol = tol),
        )
        TT.@test all(isapprox.(ciu, [0.0, 4715.089121981011], rtol = tol))
    end

    TT.@testset "Chen terminal velocity large ice (B4)" begin
        aiu, bi, ciu = CO.Chen2022_vel_coeffs(Ch2022.large_ice, ρ, snow.ρᵢ)

        TT.@test all(
            isapprox.(aiu, [51.86069839334009, -1.394567234046072], rtol = tol),
        )
        TT.@test all(
            isapprox.(
                bi,
                [0.5655671081749194, 0.18155881980108224],
                rtol = tol,
            ),
        )
        TT.@test all(isapprox.(ciu, [0.0, 34.820462392120504], rtol = tol))
    end

    TT.@testset "Chen large ice coefficients at the lowest density of the fit (B5)" begin
        (; Hl, bi) = CO.Chen2022_large_ice_table(Ch2022.large_ice, FT(50))
        TT.@test bi[2] ≈ 0.515453 - 0.0725042 * log(50) - 1.8681e19 * exp(-50)
        TT.@test Hl ≈ -0.346044 - 7.17829e-11 * 50^(5 / 2) - 1.24394e20 * exp(-50)
    end

    TT.@testset "Chen terminal velocity coefficients finite at ρ ≤ 0" begin
        for ρ0 in (FT(0), FT(-0.5))
            TT.@test all(all.(isfinite, CO.Chen2022_vel_coeffs(Ch2022.rain, ρ0)))
            TT.@test all(all.(isfinite, CO.Chen2022_vel_coeffs(Ch2022.small_ice, ρ0, ice.ρᵢ)))
            TT.@test all(all.(isfinite, CO.Chen2022_vel_coeffs(Ch2022.large_ice, ρ0, snow.ρᵢ)))
        end
    end
end

function test_volume_sphere(FT)
    TT.@testset "volume_sphere_{R/D} implemenations and type stability" begin
        R = FT(4)
        D = FT(2R)
        TT.@test CO.volume_sphere_D(D) === FT(π * D^3 / 6)
        TT.@test CO.volume_sphere_R(R) === FT(π * (2R)^3 / 6)
    end
end

function test_thermodynamics_interface(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    TT.@testset "ThermodynamicsInterface helpers" begin
        T, ρ, p = FT(280), FT(1.1), FT(9e4)
        q_lcl, q_icl, q_rai, q_sno = FT(4e-4), FT(1e-4), FT(2e-4), FT(1e-4)
        q_liq, q_ice = q_lcl + q_rai, q_icl + q_sno
        q_tot = FT(8e-3)

        # Constants, latent heats, and heat capacities
        TT.@test TDI.grav(tps) > FT(0) && TDI.T_freeze(tps) > FT(270)
        TT.@test TDI.Rᵥ(tps) > TDI.Rd(tps) > FT(0)
        TT.@test TDI.Rd_over_Rv(tps) ≈ TDI.Rd(tps) / TDI.Rᵥ(tps)
        TT.@test TDI.Lₛ(tps, T) ≈ TDI.Lᵥ(tps, T) + TDI.Lf(tps, T)
        TT.@test TDI.Rₘ(tps, q_tot, q_liq, q_ice) > TDI.Rd(tps)
        TT.@test TDI.cpₘ(tps, q_tot, q_liq, q_ice) > FT(0)
        TT.@test TDI.cp_l(tps) >= TDI.cv_l(tps) > FT(0)

        # Internal energies and liquid fraction
        TT.@test TDI.internal_energy_liquid(tps, T) > TDI.internal_energy_ice(tps, T)
        TT.@test TDI.liquid_fraction(tps, T, q_lcl, q_icl) ≈ q_lcl / (q_lcl + q_icl)

        # Clamped `q_vap` (3-arg and 5-arg), pressure/density helpers, and RH conversion
        TT.@test TDI.q_vap(q_tot, q_liq, q_ice) ≈ q_tot - q_liq - q_ice
        TT.@test TDI.q_vap(q_tot, q_lcl, q_icl, q_rai, q_sno) ≈ q_tot - q_liq - q_ice
        TT.@test TDI.q_vap(FT(1e-4), q_liq, q_ice) === zero(FT)
        TT.@test TDI.q_vap(FT(1e-4), q_lcl, q_icl, q_rai, q_sno) === zero(FT)
        q_v = TDI.q_vap(q_tot, q_liq, q_ice)
        p_v = TDI.q2p(tps, T, ρ, q_v)
        TT.@test p_v ≈ q_v * ρ * TDI.Rᵥ(tps) * T
        TT.@test TDI.air_density(tps, T, p, q_tot, q_liq, q_ice) ≈ p / (TDI.Rₘ(tps, q_tot, q_liq, q_ice) * T)
        ρ_dry_sat = TDI.air_density(tps, T, p, FT(0), FT(0), FT(0))
        TT.@test TDI.q_vap_from_RH_over_liquid(tps, p, T, FT(0)) == zero(FT)
        TT.@test TDI.q_vap_from_RH_over_liquid(tps, p, T, FT(1)) > FT(0)
        TT.@test ρ_dry_sat > FT(0)

        # `thermo::NamedTuple` saturation overloads with and without precomputed `p_sat_*`
        th_plain = (; ρ, T)
        th_cached = (;
            ρ,
            T,
            p_sat_liq = TDI.saturation_vapor_pressure_over_liquid(tps, T),
            p_sat_ice = TDI.saturation_vapor_pressure_over_ice(tps, T),
        )
        TT.@test TDI.saturation_vapor_specific_content_over_liquid(tps, th_plain) ==
                 TDI.saturation_vapor_specific_content_over_liquid(tps, th_cached) ==
                 TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        TT.@test TDI.saturation_vapor_specific_content_over_ice(tps, th_plain) ==
                 TDI.saturation_vapor_specific_content_over_ice(tps, th_cached) ==
                 TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        TT.@test TDI.supersaturation_over_liquid(tps, FT(1e-5), q_liq, q_ice, ρ, T) == -one(FT)
        TT.@test TDI.supersaturation_over_ice(tps, FT(1e-5), q_liq, q_ice, ρ, T) == -one(FT)
    end
end

TT.@testset "Common Functions Tests ($FT)" for FT in (Float64, Float32)
    test_H2SO4_soln_saturation_vapor_pressure(FT)
    test_a_w_xT(FT)
    test_a_w_eT(FT)
    test_a_w_ice(FT)
    test_Chen_coefficients(FT)
    test_volume_sphere(FT)
    test_thermodynamics_interface(FT)
end
nothing
