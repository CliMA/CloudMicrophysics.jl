using Test

import ClimaParams as CP
import CloudMicrophysics as CM
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Common as CO
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.ThermodynamicsInterface as TDI
import ForwardDiff as FD

# ForwardDiff compatibility of the P3 size distribution, Microphysics2M, and Microphysics1M kernels.
# The P3 distribution holds the slope constant under differentiation.
# Differentiating through the shape solve would also require a `∂/∂a` rule for the forward `gamma_inc`.

function test_ad_compatibility(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = CMP.Microphysics2MParams(FT; with_ice = true)
    ice(L, N, L_rim, B_rim) = SD.SizeDistribution(mp.ice, (; L, N, L_rim, B_rim), mp.integration)
    regimes_of(d) = P3.size_regimes(d.particle)
    D(v, ∂) = FD.Dual{:ad_test}(FT(v), FT(∂))

    @testset "P3 size distribution with Dual moments ($FT)" begin
        d = ice(FT(1e-4), FT(1e4), FT(2e-5), FT(4e-8))
        d_dual = ice(D(1e-4, 1), D(1e4, 0), D(2e-5, 0), D(4e-8, 0))
        (regimes, regimes_dual) = (regimes_of(d), regimes_of(d_dual))
        # primal values are unchanged by differentiation
        for name in (:ρ_g, :D_th, :D_gr, :D_cr)
            @test FD.value(getproperty(regimes_dual, name)) == getproperty(regimes, name)
        end
        @test d_dual.m̄ isa FD.Dual && FD.value(d_dual.m̄) == d.m̄
        # the exponent and the slope are constant under differentiation: L ∂λ/∂L is a rounding error of λ
        @test d_dual.shape.μ === d.shape.μ
        λ = SD.slope(d_dual)
        @test FD.value(λ) ≈ SD.slope(d)
        @test abs(d.L * FD.partials(λ, 1)) < 64eps(FT) * FD.value(λ)
        # `D_th` depends on the parameters alone, and the fields that depend on the rime have derivatives
        @test iszero(FD.partials(regimes_dual.D_th))
        @test !iszero(FD.partials(regimes_dual.ρ_g))
        @test !iszero(FD.partials(regimes_dual.D_cr))
        # the construction also takes a `Dual` in one moment alone
        @test ice(D(1e-4, 1), FT(1e4), FT(2e-5), FT(4e-8)).m̄ isa FD.Dual
        # the `F_rim = 0` branch stays intact under Duals
        unrimed = regimes_of(ice(D(1e-4, 1), D(1e4, 0), D(0, 0), D(0, 0)))
        @test FD.value(unrimed.D_gr) == FT(Inf) && FD.value(unrimed.D_cr) == FT(Inf)
    end

    @testset "unrimed ice keeps its value with a derivative in the rime ($FT)" begin
        aps = mp.air_properties
        (; processes, integration) = mp
        ρₐ = FT(0.8)
        d_c = SD.SizeDistribution(mp.cloud, (; L = FT(5e-4), N = FT(1e8)))
        d_r = SD.SizeDistribution(mp.rain, (; L = FT(1e-4), N = FT(1e4)))
        rates(d) = (;
            P3.ice_terminal_velocities(d, ρₐ, integration)...,
            self_collection = P3.ice_self_collection(d, ρₐ, integration).∂ₜN_ice,
            melt = P3.ice_melt(processes.ice_ventilation, d, aps, tps, ρₐ, FT(275), integration).∂ₜL_ice,
            map(
                r -> r.∂ₜL_col,
                P3.collected_liquid(processes.liquid_ice_collisions, d_c, d_r, d, ρₐ, FT(265), integration),
            )...,
        )
        for (L, N) in ((1e-4, 1e4), (1e-3, 1e4), (1e-6, 1e5))
            d = ice(FT(L), FT(N), FT(0), FT(0))
            regimes = regimes_of(d)
            for (∂L_rim, ∂B_rim) in ((1, 0), (-1, 0), (0, 1), (1, 1))
                d_dual = ice(D(L, 0), D(N, 0), D(0, ∂L_rim), D(0, ∂B_rim))
                regimes_dual = regimes_of(d_dual)
                @test P3.isunrimed(regimes_dual.particle)
                @test FD.value(regimes_dual.D_gr) == FD.value(regimes_dual.D_cr) == Inf
                @test FD.value(SD.slope(d_dual)) ≈ SD.slope(d) rtol = 4 * eps(FT)
                for diameter in (FT(1e-5), FT(1e-3))
                    @test FD.value(P3.ice_mass(regimes_dual, diameter)) == P3.ice_mass(regimes, diameter)
                    @test FD.value(P3.ice_area(regimes_dual, diameter)) == P3.ice_area(regimes, diameter)
                end
                for (rate_dual, rate) in zip(rates(d_dual), rates(d))
                    @test FD.value(rate_dual) ≈ rate rtol = 16 * eps(FT)
                    @test all(isfinite, FD.partials(rate_dual))
                end
            end
        end
    end

    @testset "regularised ratios stay NaN-free across tiny denominators ($FT)" begin
        # The regularised ratios must stay differentiable as the denominator
        # approaches zero, where the presence test switches. Sweep denominators
        # across that band for both ratios.
        for denom in (eps(FT)^2, eps(FT) / 8, eps(FT), sqrt(eps(FT)), FT(1e-9))
            regimes = regimes_of(ice(D(denom, 1), D(10, 0), D(denom / 10, 1), D(denom / 10, 1)))
            # the regularised ratios must always be differentiable
            @test all(isfinite, FD.partials(regimes.particle.F_rim))
            @test all(isfinite, FD.partials(regimes.particle.ρ_rim))
            # the cached thresholds are NaN/Inf markers in degenerate rime
            # regimes (gated downstream); they need finite partials only where
            # their value is finite
            for field in (regimes.ρ_g, regimes.D_gr, regimes.D_cr)
                isfinite(FD.value(field)) && @test all(isfinite, FD.partials(field))
            end
        end
    end

    @testset "rain_evaporation is concretely typed for mixed arguments ($FT)" begin
        # the early return (no rain / supersaturated) must have the same type
        # as the main path when species are Duals over a plain-float q_tot —
        # a union here heap-boxes every call in the Jacobian hot loop
        (; processes) = mp
        aps = mp.air_properties
        z = D(0, 0)
        d_rai = SD.SizeDistribution(mp.rain, (; L = FT(1.05) * D(1e-4, 1), N = D(4e4, 1)))
        # subsaturated (main path) and supersaturated (early return) states
        for (q_tot, T) in ((FT(0.005), FT(288)), (FT(0.02), FT(288)))
            t = @inferred CM2.rain_evaporation(
                processes.evaporation, d_rai, aps, tps, q_tot, D(2e-4, 1), z, D(1e-4, 1), z, FT(1.05), T,
            )
            @test all(v -> v isa FD.Dual, values(t))
        end
    end

    @testset "rain_evaporation has derivatives with respect to its parameters ($FT)" begin
        (; processes, air_properties, rain) = mp
        # the evaporation rate for the density `ρw` of water and the latent heat of vaporization `LH_v0`
        function rate(ρw, LH_v0, q_tot)
            particle = CMP.SphericalParticle(; ρ = ρw, rain.particle.terminal_velocity)
            category = CMP.ParticleCategory(particle, rain.shape, rain.limits)
            d_rai = SD.SizeDistribution(category, (; L = FT(1e-4), N = FT(4e4)))
            tps_LH = TDI.TD.Parameters.ThermodynamicsParameters(
                promote((name === :LH_v0 ? LH_v0 : getproperty(tps, name) for name in fieldnames(typeof(tps)))...)...,
            )
            z = FT(0)
            return CM2.rain_evaporation(
                processes.evaporation, d_rai, air_properties, tps_LH, q_tot, z, z, FT(1e-4), z, FT(1), FT(288),
            ).dL_rai_dt
        end
        (ρw, LH_v0) = (rain.particle.ρ, tps.LH_v0)
        for q_tot in (FT(0.005), FT(0.02))  # subsaturated, and supersaturated with the early return
            @test rate(D(ρw, 1), LH_v0, q_tot) isa FD.Dual
            @test rate(ρw, D(LH_v0, 1), q_tot) isa FD.Dual
        end
        q_tot = FT(0.005)
        (hρ, hL) = (FT(10), FT(2e4))
        @test FD.derivative(ρ -> rate(ρ, LH_v0, q_tot), ρw) ≈
              (rate(ρw + hρ, LH_v0, q_tot) - rate(ρw - hρ, LH_v0, q_tot)) / 2hρ rtol = 1e-2
        @test FD.derivative(L -> rate(ρw, L, q_tot), LH_v0) ≈
              (rate(ρw, LH_v0 + hL, q_tot) - rate(ρw, LH_v0 - hL, q_tot)) / 2hL rtol = 1e-2
    end

    @testset "terminal velocity promotes mixed coefficient tuples ($FT)" begin
        # A Dual air or ice density makes only some Chen 2022 coefficients Dual
        vel = mp.ice.particle.terminal_velocity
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
