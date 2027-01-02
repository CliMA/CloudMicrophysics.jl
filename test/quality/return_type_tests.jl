using Test

import ClimaParams as CP
import CloudMicrophysics as CM
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.MicrophysicsNonEq as CMNonEq
import CloudMicrophysics.DistributionTools as DT
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.TerminalVelocities as TV
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Common as CO
import CloudMicrophysics.Utilities as UT
import CloudMicrophysics.Nucleation as HN
import CloudMicrophysics.ThermodynamicsInterface as TDI
import ForwardDiff as FD

# Functions must return CONCRETE types for every mix of plain-float and Dual
# arguments: fallback returns typed from a single argument produce silent,
# heap-boxed unions otherwise (see Utilities.promote_typeof). Each entry below
# is checked with every single-Dual signature and the all-Dual signature.

const FT64 = Float64
const D8 = FD.Dual{Nothing, Float64, 8}

function concrete_for_all_mixes(f, pre::Tuple, n::Int; post::Tuple = ())
    ok = true
    for i in 0:n  # 0 = all-Dual; i >= 1 = Dual only in slot i
        numeric = ntuple(j -> (i == 0 || i == j) ? D8 : FT64, n)
        rts = Base.return_types(f, Tuple{pre..., numeric..., post...})
        ok &= length(rts) >= 1 && all(isconcretetype, rts)
    end
    return ok
end

@testset "early returns are concretely typed under mixed Dual/plain args" begin
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT64)
    mp = CMP.Microphysics2MParams(FT64; with_ice = true)
    (; processes) = mp
    aps = mp.air_properties

    P = typeof
    (pdf_c, pdf_r) = (CMP.CloudParticlePDF_SB2006(FT64), CMP.RainParticlePDF_SB2006(FT64))
    @test concrete_for_all_mixes(CM2.pdf_rain_parameters, (P(pdf_r),), 3)
    @test concrete_for_all_mixes(CM2.pdf_rain_parameters_mass, (P(pdf_r),), 3)
    @test concrete_for_all_mixes(CM2.log_pdf_cloud_parameters_mass, (P(pdf_c),), 3)
    @test concrete_for_all_mixes(CM2.pdf_cloud_parameters_mass, (P(pdf_c),), 3)
    @test concrete_for_all_mixes(CM2.pdf_cloud_parameters, (P(pdf_c),), 3)
    @test concrete_for_all_mixes(CM2.get_size_distribution_bounds, (P(pdf_r),), 3)
    @test concrete_for_all_mixes(CM2.get_size_distribution_bounds, (P(pdf_c),), 3)
    (cloud, rain) = (mp.cloud, mp.rain)
    rain_sb = CMP.ParticleCategory(CMP.Rain, FT64; terminal_velocity = CMP.SB2006VelType(FT64))
    distribution(category, L, N) = SD.SizeDistribution(category, (; L, N))
    fall_speeds(category, L, N, ρₐ) = TV.terminal_velocity(distribution(category, L, N), ρₐ)
    for category in (cloud, rain)
        @test concrete_for_all_mixes(distribution, (P(category),), 2)
        @test concrete_for_all_mixes(fall_speeds, (P(category),), 3)
        for T in (FT64, D8)
            d = SD.SizeDistribution{P(category.particle), P(category.shape), T}
            @test concrete_for_all_mixes(CM2.number_bounded_by_mass_limits, (d,), 1)
        end
    end
    @test concrete_for_all_mixes(fall_speeds, (P(rain_sb),), 3)
    # the rates take size distributions of either number type
    for T in (FT64, D8)
        d_lcl = SD.SizeDistribution{P(cloud.particle), P(cloud.shape), T}
        d_rai = SD.SizeDistribution{P(rain.particle), P(rain.shape), T}
        for d_other in (d_rai, SD.SizeDistribution{P(rain.particle), P(rain.shape), T == D8 ? FT64 : D8})
            @test concrete_for_all_mixes(CM2.autoconversion, (P(processes.autoconversion), d_lcl, d_other), 1)
            @test concrete_for_all_mixes(CM2.accretion, (P(processes.accretion), d_lcl, d_other), 1)
        end
        @test concrete_for_all_mixes(CM2.cloud_liquid_self_collection, (P(processes.autoconversion), d_lcl), 2)
        @test concrete_for_all_mixes(CM2.rain_self_collection, (P(processes.rain_self_collection), d_rai), 1)
        @test concrete_for_all_mixes(CM2.rain_breakup, (P(processes.breakup), d_rai), 1)
        @test concrete_for_all_mixes(
            CM2.rain_self_collection_and_breakup, (P(processes.rain_self_collection), P(processes.breakup), d_rai), 1,
        )
        @test concrete_for_all_mixes(CM2.rain_evaporation, (P(processes.evaporation), d_rai, P(aps), P(tps)), 7)
    end
    @test concrete_for_all_mixes(
        CO.Chen2022_exponential_pdf, (), 4; post = (Int,),
    )
    @test concrete_for_all_mixes(CO.logistic_function_integral, (), 3)
    @test concrete_for_all_mixes(UT._regularised_ratio, (), 3)
    @test concrete_for_all_mixes(HN.apparent_nucleation_rate, (), 5)
    @test concrete_for_all_mixes(HN.apparent_nucleation_rate, (), 6)
    @test concrete_for_all_mixes(
        CMNonEq.τ_relax,
        (P(CMP.CloudIce(FT64)), P(CMP.AirProperties(FT64)), P(CMP.Frostenberg2023(FT64))), 3,
    )
    @test concrete_for_all_mixes(
        CMNonEq.τ_relax,
        (P(CMP.CloudIce(FT64)), P(CMP.AirProperties(FT64))), 2,
    )
    @test concrete_for_all_mixes(P3.loggamma_inc_moment, (), 4)
    # P3 aspect ratio: plain state with Dual D and vice versa
    st = P3.P3State(mp.ice.scheme, P3.GaussLegendre(FT64, 12), FT64(1e-4), FT64(1e4), FT64(2e-5), FT64(4e-8))
    @test concrete_for_all_mixes(P3.ϕᵢ, (P(st.particles),), 1)
    # ice terminal velocities: plain state, Dual ρₐ
    rts = Base.return_types(P3.ice_terminal_velocities, Tuple{P(mp.ice.terminal_velocity), P(st), D8})
    @test all(isconcretetype, rts)

    # size-distribution closures: zero branch must match the main branch when
    # the node D and the captured parameters mix plain/Dual
    for (category, q) in ((rain, FT64(1e-4)), (cloud, FT64(1e-3)))
        N′_plain = SD.size_distribution(SD.SizeDistribution(category, (; L = FT64(1.1) * q, N = FT64(1e7))))
        @test isconcretetype(only(Base.return_types(N′_plain, Tuple{D8})))
        N′_dual = SD.size_distribution(SD.SizeDistribution(category, (; L = FT64(1.1) * D8(q), N = D8(1e7))))
        @test isconcretetype(only(Base.return_types(N′_dual, Tuple{FT64})))
        N′_zero = SD.size_distribution(SD.SizeDistribution(category, (; L = zero(FT64), N = zero(FT64))))
        @test N′_zero(D8(1e-4)) isa D8  # zero branch, Dual node
    end

    # the same for the size distributions in the collisions with ice
    for (pdf, q) in ((pdf_r, FT64(1e-4)), (pdf_c, FT64(1e-3)))
        n_plain = DT.size_distribution(pdf, q, FT64(1.1), FT64(1e7))
        @test isconcretetype(only(Base.return_types(n_plain, Tuple{D8})))
        n_dual = DT.size_distribution(pdf, D8(q), FT64(1.1), D8(1e7))
        @test isconcretetype(only(Base.return_types(n_dual, Tuple{FT64})))
        n_zero = DT.size_distribution(pdf, zero(FT64), FT64(1.1), zero(FT64))
        @test n_zero(D8(1e-4)) isa D8  # zero branch, Dual node
    end

    # MicrophysicsSolvers 1M and 2M coupled_step across vapor/limiter configs and constraints
    Q1 = MS.Condensates1M{FT64}
    for mp1_ms in (
            CMP.Microphysics1MParams(FT64),
            CMP.Microphysics1MParams(FT64; cloud_liquid_formation = nothing, cloud_ice_formation = nothing),
            CMP.Microphysics1MParams(
                FT64;
                cloud_liquid_formation = nothing,
                cloud_ice_formation = nothing,
                rain_condensation_evaporation = nothing,
                snow_deposition_sublimation = nothing,
            ),
        ),
        constraint in (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy())

        @test concrete_for_all_mixes(
            MS.coupled_step,
            (P(MS.Microphysics1Moment()), P(constraint), P(mp1_ms), P(tps)), 4;
            post = (Q1, Q1, Q1, FT64),
        )
    end
    # 1M cloud conversion split: every single-Dual and the all-Dual signature of
    # (ρ, T, w, q_tot, q, Δq_in, Δt), and of (coefficients, q_new, q_available, Δt)
    number(is_dual) = is_dual ? D8 : FT64
    for mp1_ms in (
            CMP.Microphysics1MParams(FT64),
            CMP.Microphysics1MParams(
                FT64;
                rain_autoconversion = CMP.PrescribedNd(),
                snow_autoconversion = CMP.WithSupersaturation(),
            ),
            CMP.Microphysics1MParams(FT64; cloud_liquid_formation = nothing, cloud_ice_formation = nothing),
        ),
        phase in (Val(true), Val(false))

        pre = (P(phase), P(MS.FixedPressureEnthalpy()), P(mp1_ms), P(tps))
        for i in 0:7  # 0 = all-Dual; i >= 1 = Dual only in slot i
            (ρ, T, w, q_tot, q, Δq_in, Δt) = ntuple(j -> number(i == 0 || i == j), 7)
            signature = Tuple{pre..., ρ, T, w, q_tot, MS.Condensates1M{q}, Δq_in, Δt}
            @test only(Base.return_types(MS.prepare_cloud_conversion, signature)) === MS.CloudConversionCoefficients{D8}
        end
        # plain state with an integer Δq_in and Δt
        signature = Tuple{pre..., FT64, FT64, FT64, FT64, Q1, Int, Int}
        @test only(Base.return_types(MS.prepare_cloud_conversion, signature)) === MS.CloudConversionCoefficients{FT64}
    end
    for i in 0:4
        (coefficients, q_new, q_available, Δt) = ntuple(j -> number(i == 0 || i == j), 4)
        signature = Tuple{MS.CloudConversionCoefficients{coefficients}, Bool, q_new, q_available, Δt}
        @test only(Base.return_types(MS.realize_cloud_conversion, signature)) ===
              @NamedTuple{Δq_precip::D8, Δq_freeze::D8}
    end
    signature = Tuple{MS.CloudConversionCoefficients{FT64}, Bool, FT64, Int, Int}
    @test only(Base.return_types(MS.realize_cloud_conversion, signature)) ===
          @NamedTuple{Δq_precip::FT64, Δq_freeze::FT64}
    X2 = MS.WarmRain2M{FT64}
    for constraint in (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy())

        @test concrete_for_all_mixes(
            MS.coupled_step,
            (P(MS.Microphysics2Moment()), P(constraint), P(mp), P(tps)), 3;
            post = (X2, X2, X2, FT64, Int),
        )
        # Dual Δt with plain state arguments
        rts_dt = Base.return_types(
            MS.coupled_step,
            Tuple{P(MS.Microphysics2Moment()), P(constraint), P(mp), P(tps), FT64, FT64, FT64, X2, X2, X2, D8, Int},
        )
        @test length(rts_dt) >= 1 && all(isconcretetype, rts_dt)
    end
end

@testset "1M kernels are concretely typed under mixed Dual/plain args" begin
    mp1 = CMP.Microphysics1MParams(FT64)
    chen = CMP.Chen2022VelType(FT64)
    rain, snow, ice = mp1.precip.rain, mp1.precip.snow, mp1.cloud.ice
    velr, vels = mp1.terminal_velocity.rain, mp1.terminal_velocity.snow

    P = typeof
    @test concrete_for_all_mixes(CM1.get_n0, (P(snow.pdf),), 2)
    @test concrete_for_all_mixes(CM1.get_v0, (P(velr),), 1)
    @test concrete_for_all_mixes(CM1.lambda_inverse, (P(rain.pdf), P(rain.mass)), 2)
    @test concrete_for_all_mixes(CM1.lambda_inverse, (P(snow.pdf), P(snow.mass)), 2)
    @test concrete_for_all_mixes(CM1.terminal_velocity, (P(rain), P(velr)), 2)
    @test concrete_for_all_mixes(CM1.terminal_velocity, (P(snow), P(vels)), 2)
    @test concrete_for_all_mixes(CM1.terminal_velocity, (P(rain), P(velr)), 4)
    @test concrete_for_all_mixes(CM1.terminal_velocity, (P(rain), P(chen.rain)), 2)
    @test concrete_for_all_mixes(CM1.terminal_velocity, (P(snow), P(chen.large_ice)), 2)
    @test concrete_for_all_mixes(
        CM1.terminal_velocity, (P(snow), P(chen.large_ice)), 2; post = (P(CM1.Oblate()),),
    )
    @test concrete_for_all_mixes(
        CM1.terminal_velocity, (P(snow), P(chen.large_ice)), 2; post = (P(CM1.Prolate()),),
    )
    @test concrete_for_all_mixes(CM1.accretion, (P(mp1.cloud.liquid), P(rain), P(velr)), 7)
    # the full kernels: 7 and 10 numeric arguments respectively
    @test concrete_for_all_mixes(CM1.accretion_rain_sink, (P(rain), P(ice), P(velr)), 7)
    @test concrete_for_all_mixes(CM1.accretion_snow_rain, (P(snow), P(rain), P(vels), P(velr)), 10)
    # and their argument-computing wrappers
    @test concrete_for_all_mixes(CM1.accretion_rain_sink, (P(rain), P(ice), P(velr)), 4)
    @test concrete_for_all_mixes(CM1.accretion_snow_rain, (P(snow), P(rain), P(vels), P(velr)), 5)
    # non-equilibrium ice relaxation with the temperature-dependent ice number N_ice(T)
    fit = CMP.IceNumberTemperatureFit(FT64)
    aps = mp1.air_properties
    @test concrete_for_all_mixes(CMNonEq.ice_number_concentration, (P(fit),), 1)
    @test concrete_for_all_mixes(CMNonEq.τ_relax, (P(ice), P(aps), P(fit)), 3)
end

@testset "MicrophysicsSolvers - inference and broadcast type stability" begin
    for FT in (Float32, Float64)
        tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
        N = 10

        mp1 = CMP.Microphysics1MParams(FT)
        mp1_vd = CMP.Microphysics1MParams(
            CP.create_toml_dict(FT;
                override_file = Dict(
                    "rain_autoconversion_timescale_stratiform_scale" =>
                        Dict("value" => 14.4, "type" => "float"),
                    "cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale" =>
                        Dict("value" => 2.0, "type" => "float"),
                ),
            ),
        )
        mp1_kk = CMP.Microphysics1MParams(FT;
            rain_autoconversion = CMP.KK2000Autoconversion(),
            cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
        )
        mp2_warm = CMP.Microphysics2MParams(FT; with_ice = false)

        ρ = fill(FT(1.2), N)
        T = fill(FT(280), N)
        w = fill(FT(3), N)
        q_tot = fill(FT(0.012), N)
        Δt = FT(60)

        Q = MS.Condensates1M{FT}
        X = MS.WarmRain2M{FT}
        q_1M = Q(1e-3, 1e-4, 1e-4, 1e-4)
        S_in_1M = Q(0, 0, 1e-6, 1e-6)
        D_sed_1M = Q(1e-4, 1e-4, 4e-3, 1e-3)
        x_2M = X(1e-3, 1e8, 1e-4, 1e4)
        S_in_2M = X(0, 0, 1e-6, 15)
        D_sed_2M = X(1e-4, 1e-4, 4e-3, 3e-3)

        for constraint in (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy())
            for mp in (mp1, mp1_vd, mp1_kk)
                step_1M = @inferred MS.coupled_step(
                    MS.Microphysics1Moment(), constraint, mp, tps, ρ[1], T[1], w[1], q_tot[1], q_1M, S_in_1M,
                    D_sed_1M, Δt,
                )
                @test step_1M.q_new isa Q && step_1M.q_out isa Q && step_1M.ΔT isa FT
            end
            for passes in (1, 2)
                step_2M = @inferred MS.coupled_step(
                    MS.Microphysics2Moment(), constraint, mp2_warm, tps, ρ[1], T[1], q_tot[1], x_2M, S_in_2M,
                    D_sed_2M, Δt, passes,
                )
                @test step_2M.x_new isa X && step_2M.x_out isa X && step_2M.ΔT isa FT
            end
        end

        steps_1M = MS.coupled_step.(
            MS.Microphysics1Moment(), MS.FixedDensityEnergy(), Ref(mp1), Ref(tps), ρ, T, w, q_tot,
            Ref(q_1M), Ref(S_in_1M), Ref(D_sed_1M), Δt,
        )
        @test isconcretetype(eltype(steps_1M))
        @test eltype(map(s -> s.q_new, steps_1M)) === Q

        steps_2M = MS.coupled_step.(
            MS.Microphysics2Moment(), MS.FixedDensityEnergy(), Ref(mp2_warm), Ref(tps), ρ, T, q_tot,
            Ref(x_2M), Ref(S_in_2M), Ref(D_sed_2M), Δt, 2,
        )
        @test isconcretetype(eltype(steps_2M))
        @test eltype(map(s -> s.x_new, steps_2M)) === X
    end
end
