import Test as TT
import BenchmarkTools as BT
import JET

import ClimaParams as CP

import CloudMicrophysics as CM
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.ArtifactCalling as AFC
import CloudMicrophysics.Common as CO
import CloudMicrophysics.AerosolModel as AM
import CloudMicrophysics.AerosolActivation as AA
import CloudMicrophysics.HetIceNucleation as CMI_het
import CloudMicrophysics.HomIceNucleation as CMI_hom
import CloudMicrophysics.MicrophysicsNonEq as CMN
import CloudMicrophysics.Microphysics0M as CM0
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.Nucleation as HN
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.CloudDiagnostics as CMD
import Profile

function bench_press(
    type,
    foo,
    args,
    min_run_time,  # minimum allowed run time, in nanoseconds
    min_memory = 0.0,
    min_allocs = 0.0,
)
    @info "Testing $foo"

    # converts a string argument to tuple
    args isa String && (args = (args,))

    # Benchmark foo
    # Note: `$(splat(foo))($args)` is equivalent to `$foo($args...)`
    # but the latter might allocate during the benchmark call due to `...`
    trail = BT.@benchmark $(splat(foo))($args) samples = 100 evals = 100

    show(stdout, MIME("text/plain"), trail)
    println("\n")

    # Coverage instrumentation slows the code severalfold, so timings are only checked without it
    TT.@test BT.minimum(trail).time < min_run_time skip = Base.JLOptions().code_coverage != 0
    TT.@test trail.memory <= min_memory

    if !(trail.allocs <= min_allocs)
        # If allocations are above the threshold, print the allocations
        Profile.clear()
        Profile.Allocs.@profile sample_rate = 1 foo(args...)
        results = Profile.Allocs.fetch()
        sorted = sort(results.allocs, by = x -> x.size)
        if isempty(sorted)
            @info "No allocations detected using Profile.Allocs.@profile"
        else
            sorted_str = join(sorted, "\n\n")
            @error sorted_str
            # largest allocation
            trace = sorted[end].stacktrace
            @error join(trace, "\n")
        end
        Profile.clear()
        TT.@test trail.allocs <= min_allocs
    end

    # Test that foo is free from optimization failures
    # and unresolved method dispatches
    JET.@test_opt(foo(args...))

    # Test that the return type of foo is of correct type (Float32 vs Float64)
    TT.@test typeof(foo(args...)) <: type
end

function benchmark_test(FT)

    @info "Artifacts"
    bench_press(String, AFC.AIDA_ice_nucleation, ("in05_17_aida.edf"), 50_000, 30_000, 300)

    # 0-moment parameters
    p0m = CMP.Parameters0M(FT)

    # 1-moment parameters
    liquid = CMP.CloudLiquid(FT)
    ice = CMP.CloudIce(FT)
    rain = CMP.Rain(FT)
    snow = CMP.Snow(FT)

    # 2-moment parameters
    override_file = joinpath(pkgdir(CM), "src", "parameters", "toml", "SB2006_limiters.toml")
    toml_dict = CP.create_toml_dict(FT; override_file)
    sb2006 = CMP.SB2006(toml_dict)
    sb2006_no_limiters = CMP.SB2006(toml_dict; is_limited = false)

    # P3 parameters
    params_P3 = CMP.ParametersP3(FT)

    # Terminal velocity parameters
    blk1mvel = CMP.Blk1MVelType(FT)
    sb2006vel = CMP.SB2006VelType(FT)
    ch2022 = CMP.Chen2022VelType(FT)
    stokes_vel = CMP.StokesRegimeVelType(FT)

    # Aerosol parameters
    ap = CMP.AerosolActivationParameters(FT)

    # Ice nucleation parameters
    desert_dust = CMP.DesertDust(FT)
    kaolinite = CMP.Kaolinite(FT)
    ip = CMP.IceNucleationParameters(FT)
    H2SO4_prs = CMP.H2SO4SolutionParameters(FT)
    ip_frostenberg = CMP.Frostenberg2023(FT)

    # Aerosol nucleation parameters
    mixed_nuc = CMP.MixedNucleationParameters(FT)
    h2so4_nuc = CMP.H2S04NucleationParameters(FT)
    organ_nuc = CMP.OrganicNucleationParameters(FT)

    # Thermodynamics parameters and atmospheric state
    aps = CMP.AirProperties(FT)
    wtr = CMP.WaterProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)

    # 1-moment microphysics unified params (both liquid autoconversion flavours)
    mp_1m = CMP.Microphysics1MParams(FT)
    mp_1m_2M = CMP.Microphysics1MParams(FT;
        rain_autoconversion = CMP.PrescribedNd(),
    )
    mp_1m_kk = CMP.Microphysics1MParams(FT;
        rain_autoconversion = CMP.KK2000Autoconversion(),
        cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
    )
    # Kessler1M with different quiescent and convective regime values (velocity dependent).
    # τ_slow = 1000 s · 14.4 = 14400 s;  q_slow = 5·10⁻⁴ · 2.0 = 1·10⁻³.
    mp_1m_vd = CMP.Microphysics1MParams(
        CP.create_toml_dict(FT;
            override_file = Dict(
                "rain_autoconversion_timescale_stratiform_scale" =>
                    Dict("value" => 14.4, "type" => "float"),
                "cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale" =>
                    Dict("value" => 2.0, "type" => "float"),
            ),
        ),
    )
    E_lcl_rai = mp_1m.process_params.cloud_liquid_rain_accretion.e

    ρ_air = FT(1.2)
    T_air = FT(280)
    T_air_2 = FT(250)
    T_air_cold = FT(230)
    p_air = FT(1e5)
    w_air = FT(0.5)
    RH_2 = FT(1.5)
    S_ice = FT(1.2)
    dSi_dt = FT(0.05)

    q_liq = FT(5e-4)
    q_ice = FT(5e-4)
    q_rai = FT(1e-4)
    q_sno = FT(1e-4)
    q_tot = FT(1e-3)

    N_liq = FT(1e8)
    N_rai = FT(1e8)
    N_ice = FT(1e8)
    L_ice = ρ_air * q_ice

    e = FT(600)
    ρ_rim = FT(400)
    F_rim = FT(0.95)

    r_aer = FT(0.05 * 1e-6)
    σ_aer = FT(2)
    N_aer = FT(100.0 * 1e6)
    M_seasalt = FT(0.058443)
    κ_seasalt = FT(1.12)
    seasalt_mode = AM.Mode_κ(r_aer, σ_aer, N_aer, (FT(1),), (FT(1),), (M_seasalt,), (κ_seasalt,))
    aer_distr = AM.AerosolDistribution((seasalt_mode,))

    x_sulph = FT(0.1)
    Delta_a_w = FT(0.27)
    r_liq = FT(1e-6)
    V_liq = FT(4 / 3 * π * r_liq^3)
    INPC = FT(1e5)

    @info "P3 Scheme"
    quad = P3.ChebyshevGauss(FT, 100)
    state = P3.P3State(params_P3, quad, L_ice, N_ice, F_rim * L_ice, F_rim * L_ice / ρ_rim)
    # Includes the shape solve
    bench_press(P3.P3State, P3.P3State, (params_P3, quad, L_ice, N_ice, F_rim * L_ice, F_rim * L_ice / ρ_rim), 220_500)
    bench_press(P3.P3Distribution, P3.P3Distribution, (state.particles, quad, state.ρq_ice, state.ρn_ice), 220_000)
    # The weighted-velocity integrals build a nested terminal-velocity closure
    # that escapes into `integrate`. With `ice_particle_terminal_velocity`
    # returning a single (concretely-typed) closure, this path is type-stable
    # on both 1.10 and 1.12 and allocates nothing — keep the default zero
    # allocation/memory budget so a future closure regression is caught here.
    bench_press(@NamedTuple{v_n::FT, v_m::FT}, P3.ice_terminal_velocities, (ch2022, state, ρ_air), 220_000)
    bench_press(FT, P3.integrate, (x -> x^4, FT(0), FT(1), P3.ChebyshevGauss(FT, 100)), 7_000)
    bench_press(FT, P3.D_m, (state.particles, state.dist), 18_000)

    @info "P3 Ice Nucleation"
    bench_press(
        @NamedTuple{dNdt::FT, dLdt::FT},
        P3.het_ice_nucleation,
        (kaolinite, tps, q_liq, N_liq, RH_2, T_air_2, ρ_air),
        220,
    )
    bench_press(
        @NamedTuple{dNdt::FT, dLdt::FT},
        P3.ice_melt,
        (ch2022, aps, tps, state, ρ_air, T_air),
        150_000,
    )
    bench_press(FT, CMI_het.P3_deposition_N_i, (ip.p3, T_air_cold), 230)
    bench_press(FT, CMI_het.P3_het_N_i, (ip.p3, T_air_cold, N_liq, V_liq, FT(25)), 230)

    @info "Cloud/Ice Terminal Velocity (Non-Eq)"
    bench_press(FT, CMN.terminal_velocity, (liquid, stokes_vel, ρ_air, q_liq), 350)
    bench_press(FT, CMN.terminal_velocity, (ice, ch2022.small_ice, ρ_air, q_ice), 400)

    @info "Precipitation Terminal Velocity (1M)"
    bench_press(FT, CM1.terminal_velocity, (rain, ch2022.rain, ρ_air, q_rai), 850)
    bench_press(FT, CM1.terminal_velocity, (snow, ch2022.large_ice, ρ_air, q_sno), 850)

    @info "Aerosol Activation"
    bench_press(FT, AA.total_N_activated, (ap, aer_distr, aps, tps, T_air, p_air, w_air, q_tot, FT(0), FT(0)), 1300)

    @info "Common Functions"
    bench_press(FT, CO.H2SO4_soln_saturation_vapor_pressure, (H2SO4_prs, x_sulph, T_air_cold), 50)
    bench_press(FT, CO.a_w_xT, (H2SO4_prs, tps, x_sulph, T_air_cold), 230)
    bench_press(FT, CO.a_w_eT, (tps, e, T_air_cold), 230)
    bench_press(FT, CO.a_w_ice, (tps, T_air_cold), 230)

    @info "Ice Nucleation"
    bench_press(FT, CMI_het.dust_activated_number_fraction, (desert_dust, ip.deposition, S_ice, T_air_2), 50)
    bench_press(FT, CMI_het.MohlerDepositionRate, (desert_dust, ip.deposition, S_ice, T_air_2, dSi_dt, N_aer), 80)
    bench_press(FT, CMI_het.deposition_J, (kaolinite, Delta_a_w), 230)
    bench_press(FT, CMI_het.ABIFM_J, (desert_dust, Delta_a_w), 230)
    bench_press(FT, CMI_het.INP_concentration_frequency, (ip_frostenberg, INPC, T_air_cold), 150)
    bench_press(FT, CMI_hom.homogeneous_J_cubic, (ip.homogeneous, Delta_a_w), 230)
    bench_press(FT, CMI_hom.homogeneous_J_linear, (ip.homogeneous, Delta_a_w), 230)

    @info "Non-equilibrium Microphysics"
    bench_press(FT, CMN.τ_relax, (ice, aps, ip_frostenberg, FT(1e-4), FT(250), FT(0.8)), 300)

    mp_mock = (;
        cloud = (; liquid = liquid),
        process_params = mp_1m.process_params,
    )
    micro_mock = (; q_tot = FT(0.00145), q_lcl = FT(0), q_icl = FT(0), q_rai = FT(0), q_sno = FT(0))
    thermo_mock = (; ρ = FT(0.8), T = FT(263))
    bench_press(FT, CMN.conv_q_vap_to_q_lcl,
        (CMP.CloudLiquidFormation(), mp_mock, tps, micro_mock, thermo_mock), 160)

    @info "0-Moment Scheme"
    bench_press(FT, CM0.remove_precipitation, (p0m, q_liq, q_ice), 12)
    bench_press(FT, CM0.∂remove_precipitation_∂q_tot, (p0m, q_liq, q_ice), 12)

    @info "1-Moment Scheme"
    micro_1m = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
    thermo_1m = (; ρ = ρ_air, T = T_air, w = FT(0))
    bench_press(
        FT, CM1.conv_q_lcl_to_q_rai,
        (mp_1m.processes.rain_autoconversion, mp_1m, tps, micro_1m, thermo_1m),
        500,
    )
    bench_press(
        FT, CM1.conv_q_lcl_to_q_rai,
        (mp_1m_2M.processes.rain_autoconversion, mp_1m_2M, tps, micro_1m, thermo_1m),
        500,
    )
    bench_press(
        FT, CM1.conv_q_lcl_to_q_rai,
        (mp_1m_kk.processes.rain_autoconversion, mp_1m_kk, tps, micro_1m, thermo_1m),
        500,
    )
    bench_press(
        FT, CM1.accretion,
        (mp_1m_kk.processes.cloud_liquid_rain_accretion, mp_1m_kk, tps, micro_1m, thermo_1m),
        500,
    )
    thermo_1m_w = (; ρ = ρ_air, T = T_air, w = FT(3))
    bench_press(
        FT, CM1.conv_q_lcl_to_q_rai,
        (mp_1m_vd.processes.rain_autoconversion, mp_1m_vd, tps, micro_1m, thermo_1m_w),
        500,
    )
    bench_press(
        FT, CM1.rain_autoconversion_timescale,
        (mp_1m_vd.processes.rain_autoconversion, mp_1m_vd, FT(3)),
        50,
    )
    bench_press(
        FT, CM1.rain_autoconversion_threshold,
        (mp_1m_vd.processes.rain_autoconversion, mp_1m_vd, FT(3)),
        50,
    )
    bench_press(FT, CM1.accretion, (liquid, rain, blk1mvel.rain, E_lcl_rai, q_liq, q_rai, ρ_air), 650)
    bench_press(FT, CM1.accretion, (mp_1m.processes.cloud_liquid_rain_accretion, mp_1m, tps, micro_1m, thermo_1m), 650)
    bench_press(
        @NamedTuple{S_accr::FT, S_melt::FT},
        CM1.accretion,
        (mp_1m.processes.cloud_liquid_snow_accretion, mp_1m, tps, micro_1m, thermo_1m),
        650,
    )
    bench_press(FT, CM1.accretion, (mp_1m.processes.cloud_ice_rain_accretion, mp_1m, tps, micro_1m, thermo_1m), 650)
    bench_press(FT, CM1.accretion, (mp_1m.processes.cloud_ice_snow_accretion, mp_1m, tps, micro_1m, thermo_1m), 650)
    bench_press(
        @NamedTuple{S_rai_sno::FT, S_melt::FT},
        CM1.accretion_snow_rain,
        (mp_1m.processes.rain_snow_accretion, mp_1m, tps, micro_1m, thermo_1m),
        1400,
    )
    bench_press(FT, CMD.radar_reflectivity_1M, (rain, q_rai, ρ_air), 300)

    @info "1-Moment Bulk Tendencies"
    CM1M = BMT.Microphysics1Moment()
    mp_1m_nocloud = CMP.Microphysics1MParams(FT;
        cloud_liquid_formation = nothing,
        cloud_ice_formation = nothing,
    )
    Δt = FT(1)
    bench_press(
        Bool,
        BMT.no_rates,
        (CM1M, mp_1m_nocloud, tps, T_air, FT(0), FT(0), FT(0), FT(0)),
        50,
    )
    bench_press(
        @NamedTuple{dq_lcl_dt::FT, dq_icl_dt::FT, dq_rai_dt::FT, dq_sno_dt::FT},
        BMT.bulk_microphysics_tendencies,
        (BMT.Instantaneous(), CM1M, mp_1m_nocloud, tps, ρ_air, T_air, FT(0), q_tot, FT(0), FT(0), FT(0), FT(0)),
        100,
    )
    bench_press(
        @NamedTuple{dq_lcl_dt::FT, dq_icl_dt::FT, dq_rai_dt::FT, dq_sno_dt::FT},
        BMT.bulk_microphysics_tendencies,
        (BMT.Instantaneous(), CM1M, mp_1m, tps, ρ_air, T_air, FT(0), q_tot, FT(0), FT(0), FT(0), FT(0)),
        300,
    )
    bench_press(
        @NamedTuple{dq_lcl_dt::FT, dq_icl_dt::FT, dq_rai_dt::FT, dq_sno_dt::FT},
        BMT.bulk_microphysics_tendencies,
        (BMT.LinearizedAverage(), CM1M, mp_1m, tps, ρ_air, T_air, FT(0), q_tot, FT(0), FT(0), FT(0), FT(0), Δt, 3),
        300,
    )
    bench_press(
        @NamedTuple{dq_lcl_dt::FT, dq_icl_dt::FT, dq_rai_dt::FT, dq_sno_dt::FT},
        BMT.bulk_microphysics_tendencies,
        (BMT.Instantaneous(), CM1M, mp_1m, tps, ρ_air, T_air, FT(0), q_tot, q_liq, q_ice, q_rai, q_sno),
        5500,
    )
    bench_press(
        @NamedTuple{dq_lcl_dt::FT, dq_icl_dt::FT, dq_rai_dt::FT, dq_sno_dt::FT},
        BMT.bulk_microphysics_tendencies,
        (BMT.LinearizedAverage(), CM1M, mp_1m, tps, ρ_air, T_air, FT(0), q_tot, q_liq, q_ice, q_rai, q_sno, Δt),
        5500,
    )
    bench_press(
        @NamedTuple{dq_lcl_dt::FT, dq_icl_dt::FT, dq_rai_dt::FT, dq_sno_dt::FT},
        BMT.bulk_microphysics_tendencies,
        (BMT.LinearizedAverage(), CM1M, mp_1m, tps, ρ_air, T_air, FT(0), q_tot, q_liq, q_ice, q_rai, q_sno, Δt, 3),
        18000,
    )

    q_1m = BMT.Condensates1M(q_liq, q_ice, q_rai, q_sno)
    S_in_1m = BMT.Condensates1M(FT(0), FT(0), FT(2e-6), FT(1e-6))
    D_sed_1m = BMT.Condensates1M(FT(1e-4), FT(1e-4), FT(4e-3), FT(2e-3))
    Δt_cell = FT(120)
    Step1MType = NamedTuple{
        (:q_new, :q_out, :ΔT, :rates, :α_cap, :f_lim, :f_melt),
        <:Tuple{BMT.Condensates1M{FT}, BMT.Condensates1M{FT}, FT, NamedTuple, FT, FT, FT},
    }
    for constraint in (BMT.FixedDensityEnergy(), BMT.FixedPressureEnthalpy())
        bench_press(
            Step1MType,
            BMT.coupled_step,
            (CM1M, constraint, mp_1m, tps, ρ_air, T_air, FT(0), FT(8e-3), q_1m, S_in_1m, D_sed_1m, Δt_cell),
            10_000,
        )
    end
    bench_press(
        Step1MType,
        BMT.coupled_step_1m,
        (
            BMT.FixedDensityEnergy(), mp_1m, tps, ρ_air, T_air, FT(0), FT(8e-3), q_1m, S_in_1m, D_sed_1m,
            Δt_cell,
        ),
        10_000,
    )

    CM2M = BMT.Microphysics2Moment()
    mp_2m_warm = CMP.Microphysics2MParams(FT; with_ice = false)
    x_2m = BMT.WarmRain2M(q_liq, FT(5e7), q_rai, FT(3e3))
    S_in_2m = BMT.WarmRain2M(FT(0), FT(1e3), FT(2e-6), FT(30))
    D_sed_2m = BMT.WarmRain2M(FT(1e-4), FT(1e-4), FT(4e-3), FT(3e-3))
    Step2MType = @NamedTuple{
        x_new::BMT.WarmRain2M{FT},
        x_out::BMT.WarmRain2M{FT},
        ΔT::FT,
        rates::@NamedTuple{cond::FT, acnv::FT, accr::FT, evap::FT},
        α_cap::FT,
        f_lim::FT,
    }
    for constraint in (BMT.FixedDensityEnergy(), BMT.FixedPressureEnthalpy())
        bench_press(
            Step2MType,
            BMT.coupled_step,
            (CM2M, constraint, mp_2m_warm, tps, ρ_air, T_air, FT(8e-3), x_2m, S_in_2m, D_sed_2m, Δt_cell),
            8_000,
        )
        bench_press(
            Step2MType,
            BMT.coupled_step,
            (CM2M, constraint, mp_2m_warm, tps, ρ_air, T_air, FT(8e-3), x_2m, S_in_2m, D_sed_2m, Δt_cell, 2),
            14_000,
        )
    end
    bench_press(
        Step2MType,
        BMT.coupled_step_2m,
        (BMT.FixedDensityEnergy(), mp_2m_warm, tps, ρ_air, T_air, FT(8e-3), x_2m, S_in_2m, D_sed_2m, Δt_cell),
        8_000,
    )



    @info "2-Moment Scheme"
    for sb in [sb2006, sb2006_no_limiters]
        bench_press(
            @NamedTuple{au::CM2.LclRaiRates{FT}, sc::FT},
            CM2.autoconversion_and_cloud_liquid_self_collection,
            (sb, q_liq, q_rai, ρ_air, N_liq),
            300,
        )
        bench_press(@NamedTuple{sc::FT, br::FT}, CM2.rain_self_collection_and_breakup, (sb, q_rai, ρ_air, N_rai), 1200)
        bench_press(
            @NamedTuple{∂ₜρn_rai::FT, ∂ₜq_rai::FT},
            CM2.rain_evaporation,
            (sb, aps, tps, q_tot, q_liq, q_ice, q_rai, q_sno, ρ_air, N_rai, T_air),
            2000,
        )
        bench_press(Tuple{FT, FT}, CM2.rain_terminal_velocity, (sb, sb2006vel, q_rai, ρ_air, N_rai), 700)
        bench_press(Tuple{FT, FT}, CM2.rain_terminal_velocity, (sb, ch2022.rain, q_rai, ρ_air, N_rai), 2200)
        bench_press(FT, CMD.radar_reflectivity_2M, (sb, q_liq, q_rai, N_liq, N_rai, ρ_air), 2000)
        bench_press(FT, CMD.effective_radius_2M, (sb, q_liq, q_rai, N_liq, N_rai, ρ_air), 2000)

        @info "P3 Collisions"
        # Julia <= 1.11 inference exceeds its depth budget on this collision
        # assembly, widening intermediates to Any (runtime dispatch + boxing;
        # correct but unoptimized), so the JET and allocation assertions fail
        # spuriously there. 1.12 resolves the chain: zero JET reports, zero
        # allocations. TODO: drop the gate once CI runs >= 1.12.
        if VERSION >= v"1.12"
            quad = P3.GaussLegendre(FT, 6)
            state_coll = P3.P3State(params_P3, quad, L_ice, N_ice, F_rim * L_ice, F_rim * L_ice / ρ_rim)
            bench_press(@NamedTuple{∂ₜq_c::FT, ∂ₜq_r::FT, ∂ₜN_c::FT, ∂ₜN_r::FT, ∂ₜL_rim::FT, ∂ₜL_ice::FT, ∂ₜB_rim::FT},
                P3.bulk_liquid_ice_collision_sources,
                (
                    sb.pdf_c, sb.pdf_r, aps, tps, ch2022, state_coll,
                    ρ_air * q_liq, N_liq, ρ_air * q_rai, N_rai, ρ_air, T_air,
                ), 1e7)
        end
    end
    bench_press(FT, CMD.effective_radius_Liu_Hallet_97, (wtr, ρ_air, q_liq, N_liq, q_rai, N_rai), 300)
    bench_press(
        FT, CM2.number_tendency_from_mass_limits,
        ((; x_min = FT(2.6e-10), x_max = FT(5e-6), sb2006.numadj.τ), q_rai, N_rai / ρ_air), 50,
    )

    @info "Homogeneous Nucleation"
    bench_press(
        @NamedTuple{binary_rate::FT, ternary_rate::FT},
        HN.h2so4_nucleation_rate,
        (FT(1e12), FT(1), FT(1), FT(208), h2so4_nuc),
        470,
    )
    bench_press(FT, HN.organic_nucleation_rate, (FT(0), FT(1e3), FT(1e3), FT(1e3), FT(300), FT(1), organ_nuc), 850)
    bench_press(FT, HN.organic_and_h2so4_nucleation_rate, (FT(2.6e6), FT(1), FT(1), FT(300), FT(1), mixed_nuc), 120)
end

TT.@testset "Performance Tests ($FT)" for FT in (Float64, Float32)
    benchmark_test(FT)
end
nothing
