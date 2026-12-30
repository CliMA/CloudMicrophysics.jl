using Test

import ClimaParams as CP
import CloudMicrophysics as CM
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Common as CO
import CloudMicrophysics.DistributionTools as DT
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.ThermodynamicsInterface as TDI
import ForwardDiff as FD

# ForwardDiff compatibility of P3State, Microphysics2M, and Microphysics1M kernels.
# The P3 distribution holds `logλ` constant under differentiation; differentiating
# through the shape solve additionally requires a `∂/∂a` rule for the forward `gamma_inc`.

function test_ad_compatibility(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics2MParams(FT; with_ice = true)
    p3 = mp.ice.scheme
    quad = mp.ice.integration
    D(v, ∂) = FD.Dual{:ad_test}(FT(v), FT(∂))

    @testset "P3State construction with Dual prognostics ($FT)" begin
        st = P3.P3State(p3, quad, FT(1e-4), FT(1e4), FT(2e-5), FT(4e-8))
        std = P3.P3State(p3, quad, D(1e-4, 1), D(1e4, 0), D(2e-5, 0), D(4e-8, 0))
        @test eltype(std) <: FD.Dual
        # primal values are unchanged by differentiation
        @test FD.value(std.particles.ρ_g) == st.particles.ρ_g
        @test FD.value(std.particles.D_gr) == st.particles.D_gr
        @test FD.value(std.particles.D_cr) == st.particles.D_cr
        @test FD.value(std.particles.D_th) == st.particles.D_th
        dist, distd = st.dist, std.dist
        @test eltype(distd) <: FD.Dual
        @test FD.value(distd.logN₀) == dist.logN₀
        # `μ` and `logλ` are constant under differentiation
        @test distd.μ === dist.μ && distd.logλ === dist.logλ
        # params-only field is a true constant; rime-derived fields carry sensitivity
        @test iszero(FD.partials(std.particles.D_th))
        @test !iszero(FD.partials(std.particles.ρ_g))
        @test !iszero(FD.partials(std.particles.D_cr))
        # partial seeding (derivative w.r.t. a single prognostic) also constructs
        st1 = P3.P3State(p3, quad, D(1e-4, 1), FT(1e4), FT(2e-5), FT(4e-8))
        @test eltype(st1) <: FD.Dual
        # the `F_rim = 0` branch stays intact under Duals
        st0 = P3.P3State(p3, quad, D(1e-4, 1), D(1e4, 0), D(0, 0), D(0, 0))
        @test FD.value(st0.particles.D_gr) == FT(Inf) && FD.value(st0.particles.D_cr) == FT(Inf)
    end

    @testset "regularised ratios stay NaN-free across tiny denominators ($FT)" begin
        # The regularised ratios must stay differentiable as the denominator
        # approaches zero, where the presence test switches. Sweep denominators
        # across that band for both ratios.
        for denom in (eps(FT)^2, eps(FT) / 8, eps(FT), sqrt(eps(FT)), FT(1e-9))
            std = P3.P3State(p3, quad, D(denom, 1), D(10, 0), D(denom / 10, 1), D(denom / 10, 1))
            # the regularised ratios must always be differentiable
            @test all(isfinite, FD.partials(std.particles.F_rim))
            @test all(isfinite, FD.partials(std.particles.ρ_rim))
            # the cached thresholds are NaN/Inf markers in degenerate rime
            # regimes (gated downstream); they need finite partials only where
            # their value is finite
            for field in (std.particles.ρ_g, std.particles.D_gr, std.particles.D_cr)
                isfinite(FD.value(field)) && @test all(isfinite, FD.partials(field))
            end
        end
    end

    @testset "rain_evaporation is concretely typed for mixed arguments ($FT)" begin
        # the early return (no rain / supersaturated) must have the same type
        # as the main path when species are Duals over a plain-float q_tot —
        # a union here heap-boxes every call in the Jacobian hot loop
        sb = mp.warm_rain.seifert_beheng
        aps = mp.warm_rain.air_properties
        z = D(0, 0)
        # subsaturated (main path) and supersaturated (early return) states
        for (q_tot, T) in ((FT(0.005), FT(288)), (FT(0.02), FT(288)))
            t = @inferred CM2.rain_evaporation(
                sb, aps, tps, q_tot, D(2e-4, 1), z, D(1e-4, 1), z, FT(1.05), D(4e4, 1), T,
            )
            @test all(v -> v isa FD.Dual, values(t))
        end
    end

    @testset "terminal velocity promotes mixed coefficient tuples ($FT)" begin
        # A Dual air or ice density makes only some Chen 2022 coefficients Dual
        vel = mp.ice.terminal_velocity
        ρₐ = D(1.2, 1)
        for v_term in (
            CO.particle_terminal_velocity(vel.rain, ρₐ),
            CO.particle_terminal_velocity(vel.small_ice, ρₐ, FT(916.7)),
            CO.particle_terminal_velocity(vel.large_ice, ρₐ, FT(916.7)),
            CO.particle_terminal_velocity(vel.small_ice, ρₐ, D(916.7, 0)),
        )
            vt = v_term(FT(1e-3))
            @test vt isa FD.Dual
            @test isfinite(FD.value(vt))
        end
    end
end

test_ad_compatibility(Float64)
test_ad_compatibility(Float32)

# ForwardDiff compatibility of the 1-moment process rates. The 1M kernels take
# parameters (plain floats) and state alongside each other, so a `::FT ...
# where {FT}` signature would bind both to one type and reject a `Dual`
# state; the rates are duck-typed instead, with `zero(rate)` fallbacks and
# value-keyed `ϵ_numerics` gates.
function test_ad_compatibility_1M(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics1MParams(FT)
    mpS = CMP.Microphysics1MParams(FT; snow_autoconversion = CMP.WithSupersaturation())
    mpKK = CMP.Microphysics1MParams(FT;
        rain_autoconversion = CMP.KK2000Autoconversion(),
        cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
    )
    chen = CMP.Chen2022VelType(FT)
    rain, snow = mp.precip.rain, mp.precip.snow
    ρ0, T_cold, T_warm = FT(1.2), FT(270), FT(280)
    state(q) = (; q_tot = q + FT(5e-3), q_lcl = q, q_icl = q, q_rai = q, q_sno = q)

    # (name, f) pairs differentiated w.r.t. a single scalar
    rates_q = (
        (
            "accretion lcl-rai",
            q -> CM1.accretion(CMP.CloudLiquidRainAccretion(), mp, tps, state(q), (; ρ = ρ0, T = T_cold)),
        ),
        (
            "accretion icl-sno",
            q -> CM1.accretion(CMP.CloudIceSnowAccretion(), mp, tps, state(q), (; ρ = ρ0, T = T_cold)),
        ),
        (
            "accretion rain sink",
            q -> CM1.accretion_rain_sink(CMP.CloudIceRainAccretion(), mp, tps, state(q), (; ρ = ρ0, T = T_cold)),
        ),
        (
            "accretion snow-rain",
            q ->
                CM1.accretion_snow_rain(CMP.RainSnowAccretion(), mp, tps, state(q), (; ρ = ρ0, T = T_cold)).S_rai_sno,
        ),
        ("snow melt", q -> CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, state(q), (; ρ = ρ0, T = T_warm))),
        (
            "snow dep/subl",
            q -> CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, state(q), (; ρ = ρ0, T = T_cold)),
        ),
        ("cloud ice melt", q -> CM1.conv_q_icl_to_q_lcl(CMP.CloudIceMelt(), mp, tps, state(q), (; ρ = ρ0, T = T_warm))),
        (
            "rain autoconversion",
            q -> CM1.conv_q_lcl_to_q_rai(CMP.Kessler1M(), mp, tps, state(q), (; ρ = ρ0, T = T_cold, w = zero(ρ0))),
        ),
        (
            "rain autoconversion KK2000",
            q -> CM1.conv_q_lcl_to_q_rai(
                CMP.KK2000Autoconversion(),
                mpKK,
                tps,
                state(q),
                (; ρ = ρ0, T = T_cold, w = zero(ρ0)),
            ),
        ),
        (
            "accretion KK2000",
            q -> CM1.accretion(CMP.KK2000Accretion(), mpKK, tps, state(q), (; ρ = ρ0, T = T_cold)),
        ),
        (
            "snow autoconversion",
            q -> CM1.conv_q_icl_to_q_sno(CMP.NoSupersaturation(), mp, tps, state(q), (; ρ = ρ0, T = T_cold)),
        ),
        (
            "snow autoconversion supersat",
            q -> CM1.conv_q_icl_to_q_sno(CMP.WithSupersaturation(), mpS, tps, state(q), (; ρ = ρ0, T = T_cold)),
        ),
        ("v_t rain blk1m", q -> CM1.terminal_velocity(rain, mp.terminal_velocity.rain, ρ0, q)),
        ("v_t snow blk1m", q -> CM1.terminal_velocity(snow, mp.terminal_velocity.snow, ρ0, q)),
        ("v_t rain Chen", q -> CM1.terminal_velocity(rain, chen.rain, ρ0, q)),
        ("v_t snow Chen", q -> CM1.terminal_velocity(snow, chen.large_ice, ρ0, q)),
        ("v_t snow Oblate", q -> CM1.terminal_velocity(snow, chen.large_ice, ρ0, q, CM1.Oblate())),
        ("v_t snow Prolate", q -> CM1.terminal_velocity(snow, chen.large_ice, ρ0, q, CM1.Prolate())),
        ("lambda_inverse", q -> CM1.lambda_inverse(rain.pdf, rain.mass, q, ρ0)),
    )

    @testset "1M ForwardDiff w.r.t. q, $name ($FT)" for (name, f) in rates_q
        q0 = FT(1e-4)
        d = FD.derivative(f, q0)
        @test isfinite(d)
        # value must be unchanged by seeding a Dual
        @test FD.value(f(FD.Dual{:ad_1m}(q0, one(FT)))) ≈ f(q0) rtol = 10 * eps(FT)
        # Agreement with a central difference. `cbrt(eps)` is the step that
        # balances truncation against round-off. The tolerance is set by the
        # difference quotient's accuracy, not the derivative's: where |f'|
        # is large relative to |f| (the Chen velocities, f' ~ 8e3 with
        # f ~ O(1)) cancellation leaves ~0.2% in Float32. An AD defect (a
        # dropped term or a wrong chain rule) is an O(1) relative error, so
        # 1% still catches every failure mode this test exists to catch.
        # The atol scales with the observed magnitudes so the comparison
        # stays meaningful for small derivatives.
        h = q0 * cbrt(eps(FT))
        fd = (f(q0 + h) - f(q0 - h)) / (2h)
        rtol_fd = FT === Float32 ? FT(1e-2) : FT(1e-4)
        @test d ≈ fd rtol = rtol_fd atol = rtol_fd * max(abs(d), abs(fd))
    end

    # The Dual now arrives through a *different* argument than above, which
    # a single-argument `eltype(q)` would type incorrectly.
    rates_ρ = (
        ("v_t rain blk1m", r -> CM1.terminal_velocity(rain, mp.terminal_velocity.rain, r, FT(1e-4))),
        ("v_t rain Chen", r -> CM1.terminal_velocity(rain, chen.rain, r, FT(1e-4))),
        ("v_t snow Chen", r -> CM1.terminal_velocity(snow, chen.large_ice, r, FT(1e-4))),
        ("v_t snow Oblate", r -> CM1.terminal_velocity(snow, chen.large_ice, r, FT(1e-4), CM1.Oblate())),
        ("lambda_inverse", r -> CM1.lambda_inverse(rain.pdf, rain.mass, FT(1e-4), r)),
        ("get_v0", r -> CM1.get_v0(mp.terminal_velocity.rain, r)),
    )
    @testset "1M ForwardDiff w.r.t. ρ, $name ($FT)" for (name, f) in rates_ρ
        @test isfinite(FD.derivative(f, ρ0))
    end
    @testset "1M ForwardDiff w.r.t. ρ, sign and guards ($FT)" begin
        # denser air slows the fall speed
        @test FD.derivative(r -> CM1.terminal_velocity(rain, mp.terminal_velocity.rain, r, FT(1e-4)), ρ0) < 0
        # the ρ ≤ 0 and ρ ≥ ρw density guards must not poison the derivative
        ρw = mp.terminal_velocity.rain.ρw
        @test isfinite(FD.derivative(r -> CM1.get_v0(mp.terminal_velocity.rain, r), FT(0)))
        @test isfinite(FD.derivative(r -> CM1.get_v0(mp.terminal_velocity.rain, r), ρw))
        @test isfinite(FD.derivative(r -> CM1.get_v0(mp.terminal_velocity.rain, r), 2 * ρw))
        mic_s = (; q_tot = FT(5e-3), q_lcl = FT(1e-4), q_icl = FT(1e-5), q_rai = FT(0), q_sno = FT(1e-4))
        d_rho = FD.derivative(
            r -> CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, mic_s, (; ρ = r, T = T_cold)),
            FT(0.75),
        )
        d_T = FD.derivative(
            t -> CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, mic_s, (; ρ = FT(0.75), T = t)),
            T_cold,
        )
        d_q0 = FD.derivative(
            q -> CM1.conv_q_sno_to_q_vap(
                CMP.DepositionAndSublimation(),
                mp,
                tps,
                (; mic_s..., q_sno = q),
                (; ρ = FT(0.75), T = T_cold),
            ),
            FT(0),
        )
        @test isfinite(d_rho) && isfinite(d_T) && isfinite(d_q0)
        # Non-positive (ρ, T) guards must keep ForwardDiff partials finite in
        # air_transport_properties and _G_func_ice_local (no p_dry^2 underflow).
        exch = mp.precip.snow.exch
        for (ρ_bad, T_bad) in ((FT(0), FT(0)), (FT(-1), FT(-10)), (FT(0), FT(260)), (FT(1.2), FT(0)))
            for fld in (:K_therm, :D_vapor, :μ_air, :ν_air, :v_rho_scale)
                @test isfinite(
                    FD.derivative(
                        r -> getproperty(CO.air_transport_properties(exch, tps, r, T_bad), fld),
                        ρ_bad,
                    ),
                )
                @test isfinite(
                    FD.derivative(
                        t -> getproperty(CO.air_transport_properties(exch, tps, ρ_bad, t), fld),
                        T_bad,
                    ),
                )
            end
            for p_vs_e in (FT(0), FT(100))
                @test isfinite(
                    FD.derivative(
                        r -> let loc = CO.air_transport_properties(exch, tps, r, T_bad)
                            CO._G_func_ice_local(loc.K_therm, loc.D_vapor, tps, T_bad, p_vs_e)
                        end,
                        ρ_bad,
                    ),
                )
                @test isfinite(
                    FD.derivative(
                        t -> let loc = CO.air_transport_properties(exch, tps, ρ_bad, t)
                            CO._G_func_ice_local(loc.K_therm, loc.D_vapor, tps, t, p_vs_e)
                        end,
                        T_bad,
                    ),
                )
            end
        end
        if FT === Float64
            h_r = 1e-6
            h_T = 1e-4
            fr(r) = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, mic_s, (; ρ = r, T = T_cold))
            fT(t) = CM1.conv_q_sno_to_q_vap(CMP.DepositionAndSublimation(), mp, tps, mic_s, (; ρ = 0.75, T = t))
            @test d_rho ≈ (fr(0.75 + h_r) - fr(0.75 - h_r)) / (2 * h_r) rtol = 1e-5
            @test d_T ≈ (fT(T_cold + h_T) - fT(T_cold - h_T)) / (2 * h_T) rtol = 1e-5
            mic_m = (; mic_s..., q_sno = 2e-4)
            T_melt = 276.0
            mr(r) = CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, mic_m, (; ρ = r, T = T_melt))
            mT(t) = CM1.conv_q_sno_to_q_rai(CMP.SnowMelt(), mp, tps, mic_m, (; ρ = 0.9, T = t))
            @test FD.derivative(mr, 0.9) ≈ (mr(0.9 + h_r) - mr(0.9 - h_r)) / (2 * h_r) rtol = 1e-5
            @test FD.derivative(mT, T_melt) ≈ (mT(T_melt + h_T) - mT(T_melt - h_T)) / (2 * h_T) rtol = 1e-5
            @test isfinite(
                FD.derivative(
                    q -> CM1.conv_q_sno_to_q_rai(
                        CMP.SnowMelt(),
                        mp,
                        tps,
                        (; mic_m..., q_sno = q),
                        (; ρ = 0.9, T = T_melt),
                    ),
                    0.0,
                ),
            )
        end
    end

    # Process rates must stay concretely typed with Dual state and plain
    # thermo (kernel-level argument mixes are swept in return_type_tests.jl).
    @testset "1M rates concretely typed under Dual state ($FT)" begin
        DT = FD.Dual{:ad_1m, FT, 1}
        for (opt, params, f) in (
            (CMP.CloudLiquidRainAccretion(), mp, CM1.accretion),
            (CMP.RainSnowAccretion(), mp, CM1.accretion_snow_rain),
            (CMP.CloudIceRainAccretion(), mp, CM1.accretion_rain_sink),
            (CMP.RainEvaporation(), mp, CM1.conv_q_rai_to_q_vap),
            (CMP.DepositionAndSublimation(), mp, CM1.conv_q_sno_to_q_vap),
            (CMP.SnowMelt(), mp, CM1.conv_q_sno_to_q_rai),
            (CMP.CloudIceMelt(), mp, CM1.conv_q_icl_to_q_lcl),
            (CMP.Kessler1M(), mp, CM1.conv_q_lcl_to_q_rai),
            (CMP.KK2000Autoconversion(), mpKK, CM1.conv_q_lcl_to_q_rai),
            (CMP.KK2000Accretion(), mpKK, CM1.accretion),
        )
            rts = Base.return_types(
                f,
                Tuple{
                    typeof(opt),
                    typeof(params),
                    typeof(tps),
                    NamedTuple{(:q_tot, :q_lcl, :q_icl, :q_rai, :q_sno), NTuple{5, DT}},
                    NamedTuple{(:ρ, :T, :w), NTuple{3, FT}},
                },
            )
            @test length(rts) == 1 && isconcretetype(rts[1])
        end
    end
end

test_ad_compatibility_1M(Float64)
test_ad_compatibility_1M(Float32)
