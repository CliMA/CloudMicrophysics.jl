import Test as TT
using KernelAbstractions
using ClimaComms
ClimaComms.@import_required_backends

# Needed for parameters
import ClimaParams as CP

# Reference implementation for the fast incomplete-gamma approximations
import SpecialFunctions as SF

# Modules to test
import CloudMicrophysics.Utilities as UT
import CloudMicrophysics.ExponentialIntegrators as EI
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.TerminalVelocities as TV
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.AerosolModel as AM
import CloudMicrophysics.AerosolActivation as AA
import CloudMicrophysics.HetIceNucleation as CMI_het
import CloudMicrophysics.HomIceNucleation as CMI_hom
import CloudMicrophysics.Common as CO
import CloudMicrophysics.Microphysics0M as CM0
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.MicrophysicsNonEq as CMN
import CloudMicrophysics.Nucleation as MN
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.MicrophysicsSolvers as MS

work_groups = 2

ClimaComms.device() isa ClimaComms.CUDADevice || error("No GPU found")

# Set up GPU
using CUDA
backend = CUDABackend()
CUDA.allowscalar(false)
ArrayType = CuArray

# For debugging on the CPU
# backend = CPU()
# ArrayType = Array

@info "GPU Tests" backend ArrayType

@kernel inbounds = true function aerosol_activation_kernel!(
    ap, aps, tps, output, r, stdev, N, ϵ, ϕ, M, ν, ρ, κ,
)
    i = @index(Global, Linear)
    FT = eltype(ap)
    # atmospheric conditions (taken from aerosol activation tests)
    T = FT(294)      # air temperature K
    p = FT(1e5)    # air pressure Pa
    w = FT(0.5)         # vertical velocity m/s
    p_vs = TDI.saturation_vapor_pressure_over_liquid(tps, T)
    q_vs = 1 / (1 - 1 / TDI.Rd_over_Rv(tps) * (p_vs - p) / p_vs)
    q_liq = FT(0)
    q_ice = FT(0)

    args = (aps, tps, T, p, w, q_vs, q_liq, q_ice)

    mode_B = AM.Mode_B(
        r[i], stdev[i], N[i], (FT(1.0),), (ϵ[i],), (ϕ[i],), (M[i],), (ν[i],), (ρ[i],),
    )
    mode_κ = AM.Mode_κ(r[i], stdev[i], N[i], (FT(1.0),), (FT(1.0),), (M[i],), (κ[i],))

    arsl_dst_B = AM.AerosolDistribution((mode_B,))
    arsl_dst_κ = AM.AerosolDistribution((mode_κ,))

    mean_B = AA.mean_hygroscopicity_parameter(ap, arsl_dst_B)[1]
    mean_κ = AA.mean_hygroscopicity_parameter(ap, arsl_dst_κ)[1]

    N_act_B = AA.total_N_activated(ap, arsl_dst_B, args...)
    N_act_κ = AA.total_N_activated(ap, arsl_dst_κ, args...)

    M_act_B = AA.total_M_activated(ap, arsl_dst_B, args...)
    M_act_κ = AA.total_M_activated(ap, arsl_dst_κ, args...)

    output[i] = (; mean_B, N_act_B, M_act_B, mean_κ, N_act_κ, M_act_κ)
end

@kernel inbounds = true function test_noneq_micro_kernel!(
    lcl, icl, tps, clf, τ_relax, output, ρ, T, qᵥ_sl, qᵢ, qᵢ_s,
)
    i = @index(Global, Linear)
    FT = eltype(tps)
    q_lcl = q_icl = q_rai = q_sno = FT(0) # set to zero in this test
    mp_mock = (;
        cloud = (; liquid = lcl),
        process_params = (; cloud_liquid_formation = (; τ_relax, T_hom = FT(233))),
    )
    micro_mock = (; q_tot = qᵥ_sl[i], q_lcl, q_icl, q_rai, q_sno)
    thermo_mock = (; ρ = ρ[i], T = T[i])
    S_cond = CMN.conv_q_vap_to_q_lcl(
        clf, mp_mock, tps, micro_mock, thermo_mock,
    )
    output[i] = (; S_cond)
end

@kernel inbounds = true function test_chen2022_terminal_velocity_kernel!(
    lcl, icl, rain, snow, Ch2022, STVel, output, ρₐ, qₗ, qᵢ, qᵣ, qₛ,
)
    i = @index(Global, Linear)
    # CloudLiquid supports StokesRegimeVelType, not Chen2022VelTypeRain
    lcl_stokes = CMN.terminal_velocity(lcl, STVel, ρₐ[i], qₗ[i])
    lci_chen2022 = CMN.terminal_velocity(icl, Ch2022.small_ice, ρₐ[i], qᵢ[i])
    rai_chen2022 = CM1.terminal_velocity(rain, Ch2022.rain, ρₐ[i], qᵣ[i])
    sno_chen2022 = CM1.terminal_velocity(snow, Ch2022.large_ice, ρₐ[i], qₛ[i])
    output[i] = (; lcl_stokes, lci_chen2022, rai_chen2022, sno_chen2022)
end

@kernel inbounds = true function test_0_moment_micro_kernel!(p0m, liquid_frac, output, qc)
    i = @index(Global, Linear)
    ql = qc[i] * liquid_frac[i]
    qi = (1 - liquid_frac[i]) * qc[i]
    S_pr = CM0.remove_precipitation(p0m, ql, qi)
    S_pr_ref = -max(0, ql + qi - p0m.qc_0) / p0m.τ_precip
    output[i] = (; S_pr, S_pr_ref)
end

@kernel inbounds = true function test_0M_derivatives_kernel!(
    p0m,
    liquid_frac,
    output,
    qc,
    q_vap_sat,
)
    i = @index(Global, Linear)
    ql = qc[i] * liquid_frac[i]
    qi = (1 - liquid_frac[i]) * qc[i]
    qvs = q_vap_sat[i]

    # qc_0 threshold
    ∂S_pr_qc0 = CM0.∂remove_precipitation_∂q_tot(p0m, ql, qi)
    ∂S_pr_qc0_ref = ifelse(ql + qi > p0m.qc_0, -1 / p0m.τ_precip, zero(ql))

    # S_0 threshold
    ∂S_pr_S0 = CM0.∂remove_precipitation_∂q_tot(p0m, ql, qi, qvs)
    ∂S_pr_S0_ref = ifelse(ql + qi > p0m.S_0 * qvs, -1 / p0m.τ_precip, zero(ql))

    output[i] = (; ∂S_pr_qc0, ∂S_pr_qc0_ref, ∂S_pr_S0, ∂S_pr_S0_ref)
end

@kernel inbounds = true function test_1_moment_micro_acnv_kernel!(mp, tps, output, ql)
    i = @index(Global, Linear)
    micro = (; q_tot = zero(ql[i]), q_lcl = ql[i], q_icl = zero(ql[i]), q_rai = zero(ql[i]), q_sno = zero(ql[i]))
    thermo = (; ρ = zero(ql[i]), T = zero(ql[i]), w = zero(ql[i]))
    output[i] = CM1.conv_q_lcl_to_q_rai(mp.processes.rain_autoconversion, mp, tps, micro, thermo)
end

@kernel inbounds = true function test_1_moment_micro_acnv2M_kernel!(mp, tps, output, ql)
    i = @index(Global, Linear)
    micro = (; q_tot = zero(ql[i]), q_lcl = ql[i], q_icl = zero(ql[i]), q_rai = zero(ql[i]), q_sno = zero(ql[i]))
    thermo = (; ρ = zero(ql[i]), T = zero(ql[i]), w = zero(ql[i]))
    output[i] = CM1.conv_q_lcl_to_q_rai(mp.processes.rain_autoconversion, mp, tps, micro, thermo)
end

@kernel inbounds = true function test_1_moment_veldep_acnv_kernel!(mp, tps, output, ql, w)
    i = @index(Global, Linear)
    FT = eltype(ql)
    micro = (; q_tot = zero(FT), q_lcl = ql[i], q_icl = zero(FT), q_rai = zero(FT), q_sno = zero(FT))
    thermo = (; ρ = FT(1), T = FT(280), w = w[i])
    output[i] = CM1.conv_q_lcl_to_q_rai(mp.processes.rain_autoconversion, mp, tps, micro, thermo)
end

@kernel inbounds = true function test_1_moment_micro_accretion_kernel!(
    lcl, rain, icl, snow, e_lr, e_is, e_ls, e_ir, e_rs, coeff_disp, blk1mvel, output, ρ, qi, qs, ql, qr,
)
    i = @index(Global, Linear)
    liq_rai = CM1.accretion(lcl, rain, blk1mvel.rain, e_lr, ql[i], qr[i], ρ[i])
    ice_sno = CM1.accretion(icl, snow, blk1mvel.snow, e_is, qi[i], qs[i], ρ[i])
    liq_sno = CM1.accretion(lcl, snow, blk1mvel.snow, e_ls, ql[i], qs[i], ρ[i])
    ice_rai = CM1.accretion(icl, rain, blk1mvel.rain, e_ir, qi[i], qr[i], ρ[i])
    rai_sink = CM1.accretion_rain_sink(rain, icl, blk1mvel.rain, e_ir, qi[i], qr[i], ρ[i])
    sno_rai = CM1.accretion_snow_rain(
        snow, rain, blk1mvel.snow, blk1mvel.rain, e_rs, coeff_disp, qs[i], qr[i], ρ[i],
    )
    rai_sno = CM1.accretion_snow_rain(
        rain, snow, blk1mvel.rain, blk1mvel.snow, e_rs, coeff_disp, qr[i], qs[i], ρ[i],
    )
    output[i] = (; liq_rai, ice_sno, liq_sno, ice_rai, rai_sink, sno_rai, rai_sno)
end

@kernel inbounds = true function test_1_moment_micro_accretion_opt_kernel!(
    mp, tps, output, ρ, T, qi, qs, ql, qr,
)
    i = @index(Global, Linear)
    micro = (; q_tot = zero(ρ[i]), q_lcl = ql[i], q_icl = qi[i], q_rai = qr[i], q_sno = qs[i])
    thermo = (; ρ = ρ[i], T = T[i])
    liq_rai = CM1.accretion(mp.processes.cloud_liquid_rain_accretion, mp, tps, micro, thermo)
    liq_sno = CM1.accretion(mp.processes.cloud_liquid_snow_accretion, mp, tps, micro, thermo).S_accr
    ice_rai = CM1.accretion(mp.processes.cloud_ice_rain_accretion, mp, tps, micro, thermo)
    ice_sno = CM1.accretion(mp.processes.cloud_ice_snow_accretion, mp, tps, micro, thermo)
    rai_sink = CM1.accretion_rain_sink(mp.processes.cloud_ice_rain_accretion, mp, tps, micro, thermo)
    r_sr = CM1.accretion_snow_rain(mp.processes.rain_snow_accretion, mp, tps, micro, thermo)
    output[i] = (; liq_rai, ice_sno, liq_sno, ice_rai, rai_sink,
        sno_rai = r_sr.S_rai_sno, sr_melt = r_sr.S_melt)
end

@kernel inbounds = true function test_1_moment_micro_snow_melt_kernel!(
    mp, tps, output, ρ, T, qs)
    i = @index(Global, Linear)
    micro = (; q_tot = zero(ρ[i]), q_lcl = zero(ρ[i]), q_icl = zero(ρ[i]), q_rai = zero(ρ[i]), q_sno = qs[i])
    thermo = (; ρ = ρ[i], T = T[i])
    output[i] = CM1.conv_q_sno_to_q_rai(mp.processes.snow_melt, mp, tps, micro, thermo)
end

@kernel inbounds = true function test_2_moment_acnv_kernel!(
    KK2000, B1994, TC1980, LD2004, output, ql, ρ, Nd,
)
    i = @index(Global, Linear)
    S_LD2004 = CM2.conv_q_lcl_to_q_rai(LD2004, ql[i], ρ[i], Nd[i])
    S_TC1980 = CM2.conv_q_lcl_to_q_rai(TC1980, ql[i], ρ[i], Nd[i])
    S_B1994 = CM2.conv_q_lcl_to_q_rai(B1994, ql[i], ρ[i], Nd[i])
    S_KK2000 = CM2.conv_q_lcl_to_q_rai(KK2000, ql[i], ρ[i], Nd[i])
    output[i] = (; S_LD2004, S_TC1980, S_B1994, S_KK2000)
end

@kernel inbounds = true function test_2_moment_accr_kernel!(
    KK2000, B1994, TC1980, output, ql, qr, ρ,
)
    i = @index(Global, Linear)
    S_KK2000 = CM2.accretion(KK2000, ql[i], qr[i], ρ[i])
    S_B1994 = CM2.accretion(B1994, ql[i], qr[i], ρ[i])
    S_TC1980 = CM2.accretion(TC1980, ql[i], qr[i])
    output[i] = (; S_KK2000, S_B1994, S_TC1980)
end

@kernel inbounds = true function test_velocity_table_kernel!(table, output, L, N, ρₐ)
    i = @index(Global, Linear)
    output[i] = TV.terminal_velocity(SD.SizeDistribution(table.category, (; L = L[i], N = N[i])), ρₐ[i], table)
end

function SB2006_2M_kernel(aps, tps, processes, (cloud, rain, rain_sb), qt, ql, qr, Nl, Nr, ρ, T)
    FT = eltype(aps)
    d_lcl = SD.SizeDistribution(cloud, (; L = ρ * ql, N = Nl))
    d_rai = SD.SizeDistribution(rain, (; L = ρ * qr, N = Nr))
    d_rai_sb = SD.SizeDistribution(rain_sb, (; L = ρ * qr, N = Nr))
    lcl_aconv_scoll = CM2.autoconversion_and_cloud_liquid_self_collection(processes.autoconversion, d_lcl, d_rai, ρ)
    accr = CM2.accretion(processes.accretion, d_lcl, d_rai, ρ)
    rain_scoll = CM2.rain_self_collection_and_breakup(processes.rain_self_collection, processes.breakup, d_rai, ρ)
    rain_vel = TV.terminal_velocity(d_rai_sb, ρ)
    rain_evap = CM2.rain_evaporation(processes.evaporation, d_rai, aps, tps, qt, ql, FT(0), qr, FT(0), ρ, T)
    num_mass_limit = CM2.number_bounded_by_mass_limits(d_rai) / ρ
    return (; lcl_aconv_scoll, accr, rain_scoll, rain_vel, rain_evap, num_mass_limit)
end

@kernel inbounds = true function test_2_moment_SB2006_kernel!(
    aps, tps, processes_2m, species, output, qt, ql, qr, Nl, Nr, ρ, T,
)
    i = @index(Global, Linear)
    output[i] = SB2006_2M_kernel(
        aps, tps, processes_2m, species, qt[i], ql[i], qr[i], Nl[i], Nr[i], ρ[i], T[i],
    )
end

@kernel inbounds = true function h2so4_nucleation_kernel!(
    h2so4_nuc, output, h2so4_conc, nh3_conc, negative_ion_conc, temp,
)
    i = @index(Global, Linear)
    output[i] = sum(MN.h2so4_nucleation_rate(
        h2so4_conc[i], nh3_conc[i], negative_ion_conc[i], temp[i], h2so4_nuc,
    ))
end

@kernel inbounds = true function organic_nucleation_kernel!(
    org_nuc, output, negative_ion_conc, monoterpene_conc, O3_conc, OH_conc,
    temp, condensation_sink,
)
    i = @index(Global, Linear)
    output[i] = MN.organic_nucleation_rate(
        negative_ion_conc[i], monoterpene_conc[i], O3_conc[i], OH_conc[i],
        temp[i], condensation_sink[i], org_nuc,
    )
end

@kernel inbounds = true function organic_and_h2so4_nucleation_kernel!(
    mix_nuc, output, h2so4_conc, monoterpene_conc, OH_conc, temp, condensation_sink,
)
    i = @index(Global, Linear)
    output[i] = MN.organic_and_h2so4_nucleation_rate(
        h2so4_conc[i], monoterpene_conc[i], OH_conc[i],
        temp[i], condensation_sink[i], mix_nuc,
    )
end

@kernel inbounds = true function apparent_nucleation_rate_kernel!(
    output, output_diam, nucleation_rate, condensation_growth_rate, coag_sink,
    coag_sink_input_diam, input_diam,
)
    i = @index(Global, Linear)
    output[i] = MN.apparent_nucleation_rate(
        output_diam[i], nucleation_rate[i], condensation_growth_rate[i], coag_sink[i],
        coag_sink_input_diam[i], input_diam[i],
    )
end

@kernel inbounds = true function Common_H2SO4_kernel!(H2SO4_prs, tps, output, x_sulph, T)
    i = @index(Global, Linear)
    H2SO4_soln_qv_sat = CO.H2SO4_soln_saturation_vapor_pressure(H2SO4_prs, x_sulph[i], T[i])
    H2SO4_soln_a_w = CO.a_w_xT(H2SO4_prs, tps, x_sulph[i], T[i])
    output[i] = (; H2SO4_soln_qv_sat, H2SO4_soln_a_w)
end

@kernel inbounds = true function Common_a_w_eT_kernel!(tps, output, e, T)
    i = @index(Global, Linear)
    output[i] = CO.a_w_eT(tps, e[i], T[i])
end

@kernel inbounds = true function Common_a_w_ice_kernel!(tps, output, T)
    i = @index(Global, Linear)
    output[i] = CO.a_w_ice(tps, T[i])
end

@kernel inbounds = true function IceNucleation_dust_activated_number_fraction_kernel!(
    desert_dust, arizona_test_dust, ip, output, S_i, T,
)
    i = @index(Global, Linear)
    desert_act_N_frac =
        CMI_het.dust_activated_number_fraction(desert_dust, ip, S_i[i], T[i])
    arizona_act_N_frac =
        CMI_het.dust_activated_number_fraction(arizona_test_dust, ip, S_i[i], T[i])
    output[i] = (; desert_act_N_frac, arizona_act_N_frac)
end

@kernel inbounds = true function IceNucleation_MohlerDepositionRate_kernel!(
    desert_dust, arizona_test_dust, ip, output, S_i, T, dSi_dt, N_aero,
)
    i = @index(Global, Linear)
    args = (ip, S_i[i], T[i], dSi_dt[i], N_aero[i])
    desert_dep_rate = CMI_het.MohlerDepositionRate(desert_dust, args...)
    arizona_dep_rate = CMI_het.MohlerDepositionRate(arizona_test_dust, args...)
    output[i] = (; desert_dep_rate, arizona_dep_rate)
end

@kernel inbounds = true function IceNucleation_deposition_J_kernel!(mineral, output, Delta_a_w)
    i = @index(Global, Linear)
    output[i] = CMI_het.deposition_J(mineral, Delta_a_w[i])
end

@kernel inbounds = true function IceNucleation_ABIFM_J_kernel!(mineral, output, Delta_a_w)
    i = @index(Global, Linear)
    output[i] = CMI_het.ABIFM_J(mineral, Delta_a_w[i])
end

@kernel inbounds = true function IceNucleation_P3_deposition_N_i_kernel!(ip, output, T)
    i = @index(Global, Linear)
    output[i] = CMI_het.P3_deposition_N_i(ip, T[i])
end

@kernel inbounds = true function IceNucleation_P3_het_N_i_kernel!(ip, output, T, N_l, V_l, Δt)
    i = @index(Global, Linear)
    output[i] = CMI_het.P3_het_N_i(ip, T[i], N_l[i], V_l[i], Δt[i])
end

@kernel inbounds = true function IceNucleation_INPC_frequency_kernel!(ip, output, INPC, T)
    i = @index(Global, Linear)
    output[i] = CMI_het.INP_concentration_frequency(ip, INPC[i], T[i])
end

@kernel inbounds = true function IceNucleation_homogeneous_J_kernel!(ip, output, Delta_a_w)
    i = @index(Global, Linear)
    J_cubic = CMI_hom.homogeneous_J_cubic(ip.homogeneous, Delta_a_w[i])
    J_linear = CMI_hom.homogeneous_J_linear(ip.homogeneous, Delta_a_w[i])
    output[i] = (; J_cubic, J_linear)
end

@kernel inbounds = true function IceNucleation_homogeneous_J_linear_kernel!(
    ip, output, Delta_a_w,
)
    i = @index(Global, Linear)
    output[i] = CMI_hom.homogeneous_J_linear(ip.homogeneous, Delta_a_w[i])
end

# The 1-moment cell step with sedimentation, under a thermodynamic constraint
@kernel inbounds = true function test_coupled_step_1m_kernel!(
    constraint, mp, tps, output, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, S_rai, D_rai, Δt,
)
    i = @index(Global, Linear)
    FT = eltype(ρ)
    q = MS.Condensates1M(q_lcl[i], q_icl[i], q_rai[i], q_sno[i])
    S_in = MS.Condensates1M(zero(FT), zero(FT), S_rai[i], S_rai[i] / 2)
    D_sed = MS.Condensates1M(D_rai[i] / 100, D_rai[i] / 10, D_rai[i], D_rai[i] / 4)
    step = MS.coupled_step(
        MS.Microphysics1Moment(),
        constraint,
        mp,
        tps,
        ρ[i],
        T[i],
        zero(FT),
        q_tot[i],
        q,
        S_in,
        D_sed,
        Δt[i],
    )
    output[i] = (; q_new = Tuple(step.q_new), q_out = Tuple(step.q_out), step.ΔT, step.limiters.f_melt)
end

@kernel inbounds = true function test_coupled_step_2m_kernel!(
    constraint, mp, tps, output, passes, ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai, S_rai, D_rai, Δt,
)
    i = @index(Global, Linear)
    FT = eltype(ρ)
    x = MS.WarmRain2M(q_lcl[i], n_lcl[i], q_rai[i], n_rai[i])
    # rain drops of 6.5e-8 kg enter, and the numbers fall at 3/4 of the speed of the masses
    S_in = MS.WarmRain2M(zero(FT), zero(FT), S_rai[i], S_rai[i] / FT(6.5e-8))
    D_sed = MS.WarmRain2M(D_rai[i] / 100, D_rai[i] / 100, D_rai[i], 3 * D_rai[i] / 4)
    step = MS.coupled_step(
        MS.Microphysics2Moment(),
        constraint,
        mp,
        tps,
        ρ[i],
        T[i],
        q_tot[i],
        x,
        S_in,
        D_sed,
        Δt[i],
        passes,
    )
    output[i] = (; x_new = Tuple(step.x_new), x_out = Tuple(step.x_out), step.ΔT)
end

@kernel inbounds = true function test_P3_distribution_slope_kernel!(
    category, quad, output, L_ice, N_ice, F_rim, ρ_rim,
)
    i = @index(Global, Linear)
    L_rim = F_rim[i] * L_ice[i]
    ice = SD.SizeDistribution(category, (; L = L_ice[i], N = N_ice[i], L_rim, B_rim = L_rim / ρ_rim[i]), quad)
    output[i] = SD.slope(ice)
end

@kernel inbounds = true function test_P3_ice_self_collection_kernel!(
    category, quad, output, L_ice, N_ice, F_rim, ρ_rim, ρₐ,
)
    i = @index(Global, Linear)
    L_rim = F_rim[i] * L_ice[i]
    ice = SD.SizeDistribution(category, (; L = L_ice[i], N = N_ice[i], L_rim, B_rim = L_rim / ρ_rim[i]), quad)
    output[i] = P3.ice_self_collection(ice, ρₐ[i], quad)
end

# The rates of the ice in one cell: the collisions with cloud droplets and raindrops, the melting, and the mean fall speeds
function P3_rates(mp, tps, L_c, N_c, L_r, N_r, L_ice, N_ice, F_rim, ρ_rim, ρₐ, T)
    (; processes, air_properties, integration) = mp
    L_rim = F_rim * L_ice
    d_c = SD.SizeDistribution(mp.cloud, (; L = L_c, N = N_c))
    d_r = SD.SizeDistribution(mp.rain, (; L = L_r, N = N_r))
    d_i = SD.SizeDistribution(mp.ice, (; L = L_ice, N = N_ice, L_rim, B_rim = L_rim / ρ_rim), integration)
    sources = P3.bulk_liquid_ice_collision_sources(processes, d_c, d_r, d_i, air_properties, tps, ρₐ, T, integration)
    return (;
        collisions = (; sources.∂ₜL_c, sources.∂ₜL_r, sources.∂ₜN_c, sources.∂ₜN_r, sources.∂ₜL_ice, sources.∂ₜB_rim),
        melting = P3.ice_melt(processes.ice_ventilation, d_i, air_properties, tps, ρₐ, T, integration),
        fall_speeds = P3.ice_terminal_velocities(d_i, ρₐ, integration),
    )
end

@kernel inbounds = true function test_P3_rates_kernel!(
    mp, tps, output, L_c, N_c, L_r, N_r, L_ice, N_ice, F_rim, ρ_rim, ρₐ, T,
)
    i = @index(Global, Linear)
    output[i] = P3_rates(
        mp, tps, L_c[i], N_c[i], L_r[i], N_r[i], L_ice[i], N_ice[i], F_rim[i], ρ_rim[i], ρₐ[i], T[i],
    )
end

# Evaluates the fast incomplete-gamma approximations on the device. This is the
# load-bearing check that `SF.loggamma` / `SF.gamma`, called inside
# `Utilities._gamma_inc`, compile and run on the GPU.
@kernel inbounds = true function test_gamma_inc_kernel!(output, a, x, p, q)
    i = @index(Global, Linear)
    P, Q = UT.gamma_inc(a[i], x[i])
    x_inv = UT.gamma_inc_inv(a[i], p[i], q[i])
    output[i] = (; P, Q, x_inv)
end

# The matrix functions of `ExponentialIntegrators`, which call its scalar functions and divided differences
@kernel inbounds = true function test_metzler_exponential_kernel!(output, D1, D2, D12, D21, Δt)
    i = @index(Global, Linear)
    (E, Φ₁, Φ₂) = EI.metzler_2x2_exp_phi1_phi2(D1[i], D2[i], D12[i], D21[i], Δt[i])
    (ψ₁, ψ₂) = EI.psi1_psi2_neg(D1[i] * Δt[i])
    output[i] = (; E = Tuple(E), Φ₁ = Tuple(Φ₁), Φ₂ = Tuple(Φ₂), φ₁ = EI.phi1_neg(D1[i] * Δt[i]), ψ₁, ψ₂)
end

@kernel inbounds = true function test_rain_freezing_kernel!(
    rf, rain, tps, output, L, N, T,
)
    i = @index(Global, Linear)
    output[i] = CMI_het.liquid_freezing_rate(rf, SD.SizeDistribution(rain, (; L = L[i], N = N[i])), tps, T[i])
end

"""
    setup_output(dims, FT)
Helper function for GPU tests. Allocates an array of type `FT` with dimensions
`dims`. The last element of `dims` is the `data_length`.

Optionally, `default_value` can be provided to
uniformly initialize the output array values.
"""
function setup_output(dims, FT, default_value = nothing)
    output = allocate(backend, FT, dims...)
    !isnothing(default_value) && fill!(output, FT(default_value))
    return (; output, ndrange = (dims[end],))
end

"""
    constant_data(value; ndrange)
Helper function for GPU tests. Allocates a vector of type `FT` with length
`ndrange` and fills it with `value`.
"""
function constant_data(value; ndrange)
    FT = eltype(value)
    return fill!(allocate(backend, FT, ndrange), value)
end

function test_gpu(FT)

    # thermodynamics and air properties
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)

    # aerosol activation
    ap = CMP.AerosolActivationParameters(FT)

    # 0-moment microphysocs
    p0m = CMP.Parameters0M(FT)

    # 1-momeny microphysics
    lcl = CMP.CloudLiquid(FT)
    icl = CMP.CloudIce(FT)
    rain = CMP.Rain(FT)
    snow = CMP.Snow(FT)
    mp = CMP.Microphysics1MParams(FT)
    pp = mp.process_params
    e_lr = pp.cloud_liquid_rain_accretion.e
    e_is = pp.cloud_ice_snow_accretion.e
    e_ls = pp.cloud_liquid_snow_accretion.e
    e_ir = pp.cloud_ice_rain_accretion.e
    e_rs = pp.rain_snow_accretion.e

    # Terminal velocity
    blk1mvel = CMP.Blk1MVelType(FT)
    SB2006Vel = CMP.SB2006VelType(FT)
    Ch2022 = CMP.Chen2022VelType(FT)
    STVel = CMP.StokesRegimeVelType(FT)

    # 2-moment microphysics
    processes_2m = CMP.Microphysics2MProcesses(CP.create_toml_dict(FT))
    KK2000 = CMP.KK2000(FT)
    B1994 = CMP.B1994(FT)
    TC1980 = CMP.TC1980(FT)
    LD2004 = CMP.LD2004(FT)
    VarTSc = CMP.VarTimescaleAcnv(FT)

    # P3 microphysics
    p3_params = CMP.ParametersP3(FT)
    ice_category = CMP.ParticleCategory(p3_params; terminal_velocity = CMP.Chen2022VelType(FT))

    # Bulk microphysics parameters
    mp_0m = CMP.Microphysics0MParams(FT)
    mp_1m = CMP.Microphysics1MParams(FT)
    mp_1m_2M = CMP.Microphysics1MParams(FT;
        rain_autoconversion = CMP.PrescribedNd(),
    )
    # Khairoutdinov and Kogan (2000) autoconversion and accretion with a prescribed droplet number
    mp_1m_kk = CMP.Microphysics1MParams(FT;
        rain_autoconversion = CMP.KK2000Autoconversion(),
        cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
    )
    # Kessler1M with different quiescent and convective regime values (velocity dependent).
    # Stratiform ("slow") values are scale factors on the convective ("fast") defaults:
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
    mp_2m_warm = CMP.Microphysics2MParams(FT; with_ice = false)
    mp_2m_p3 = CMP.Microphysics2MParams(FT; with_ice = true)

    # aerosol nucleation
    mix_nuc = CMP.MixedNucleationParameters(FT)
    h2so4_nuc = CMP.H2S04NucleationParameters(FT)
    org_nuc = CMP.OrganicNucleationParameters(FT)

    # ice nucleation
    H2SO4_prs = CMP.H2SO4SolutionParameters(FT)
    desert_dust = CMP.DesertDust(FT)
    arizona_test_dust = CMP.ArizonaTestDust(FT)
    illite = CMP.Illite(FT)
    kaolinite = CMP.Kaolinite(FT)
    feldspar = CMP.Feldspar(FT)
    ferrihydrite = CMP.Ferrihydrite(FT)
    ip = CMP.IceNucleationParameters(FT)
    ip_frostenberg = CMP.Frostenberg2023(FT)

    TT.@testset "Aerosol activation kernels" begin
        r = ArrayType([FT(0.243 * 1e-6), FT(1.5 * 1e-6)])
        stdev = ArrayType([FT(1.4), FT(2.1)])
        N = ArrayType([FT(100 * 1e6), FT(1 * 1e6)])
        ϵ = ArrayType([FT(1), FT(1)])
        ϕ = ArrayType([FT(1), FT(0.9)])
        M = ArrayType([FT(0.132), FT(0.058443)])
        ν = ArrayType([FT(3), FT(2)])
        ρ = ArrayType([FT(1770), FT(2170)])
        κ = ArrayType([FT(0.53), FT(1.12)])
        DT = @NamedTuple{
            mean_B::FT, N_act_B::FT, M_act_B::FT,
            mean_κ::FT, N_act_κ::FT, M_act_κ::FT,
        }
        (; ndrange, output) = setup_output(2, DT)

        kernel! = aerosol_activation_kernel!(backend, work_groups)
        kernel!(ap, aps, tps, output, r, stdev, N, ϵ, ϕ, M, ν, ρ, κ; ndrange)
        for nt in Array(output)
            # test if all aerosol activation output is positive
            TT.@test isapprox(nt.mean_B, nt.mean_κ, rtol = 0.3)
            # test if higroscopicity parameter is the same for κ and B modes
            TT.@test isapprox(nt.N_act_B, nt.N_act_κ, rtol = 1e-5)
            # test if the number and mass activated are the same for κ and B modes
            TT.@test isapprox(nt.M_act_B, nt.M_act_κ, rtol = 1e-5)
        end
    end

    TT.@testset "non-equilibrium microphysics kernels" begin
        DT = @NamedTuple{S_cond::FT}
        (; ndrange, output) = setup_output(1, DT)

        ρ = ArrayType([FT(0.8)])
        T = ArrayType([FT(263)])
        qᵥ_sl = ArrayType([FT(0.0035)])
        qᵢ = ArrayType([FT(0.003)])
        qᵢ_s = ArrayType([FT(0.002)])

        clf = CMP.CloudLiquidFormation()
        τ_relax = mp_1m.process_params.cloud_liquid_formation.τ_relax
        kernel! = test_noneq_micro_kernel!(backend, work_groups)
        kernel!(lcl, icl, tps, clf, τ_relax, output, ρ, T, qᵥ_sl, qᵢ, qᵢ_s; ndrange)
        (; S_cond) = Array(output)[1]
        # test that nonequilibrium cloud formation is callable and returns a reasonable value
        TT.@test S_cond ≈ FT(3.76347635339803e-5)
    end

    TT.@testset "Chen 2022 terminal velocity kernels" begin
        DT = @NamedTuple{
            lcl_stokes::FT, lci_chen2022::FT,
            rai_chen2022::FT, sno_chen2022::FT,
        }
        (; ndrange, output) = setup_output(1, DT)

        ρ = ArrayType([FT(0.95)])
        qₗ = ArrayType([FT(0.004)])
        qᵢ = ArrayType([FT(0.003)])
        qᵣ = ArrayType([FT(0.002)])
        qₛ = ArrayType([FT(0.001)])

        # The Chen 2022 small-ice velocity depends on the prescribed ice number; the reference value below
        # was computed with N_0 = 5e8 m⁻³, so pin it rather than rely on the ClimaParams default.
        icl_dense = CMP.CloudIce(; icl.pdf, icl.mass, icl.ρᵢ, icl.r_eff, N_0 = FT(5e8))
        kernel! = test_chen2022_terminal_velocity_kernel!(backend, work_groups)
        kernel!(lcl, icl_dense, rain, snow, Ch2022, STVel, output, ρ, qₗ, qᵢ, qᵣ, qₛ; ndrange)
        v_term = Array(output)[1]

        # test that terminal velocity is callable and returns a reasonable value
        TT.@test v_term.lcl_stokes ≈ FT(0.021314907475574747)  # CloudLiquid with Stokes velocity
        TT.@test v_term.lci_chen2022 ≈ FT(0.016960206186236292)  # CloudIce with Chen2022 small ice
        TT.@test v_term.rai_chen2022 ≈ FT(5.6926728181788775)    # Rain with Chen2022 rain
        TT.@test v_term.sno_chen2022 ≈ FT(0.9069269283566964)    # Snow with Chen2022 large ice
    end

    TT.@testset "0-moment microphysics kernels" begin
        DT = @NamedTuple{S_pr::FT, S_pr_ref::FT}
        (; ndrange, output) = setup_output(10, DT)

        liquid_frac = ArrayType([FT(0), FT(0.5), FT(1)])
        qc = ArrayType([FT(3e-3), FT(4e-3), FT(5e-3)])

        kernel! = test_0_moment_micro_kernel!(backend, work_groups)
        kernel!(p0m, liquid_frac, output, qc; ndrange)
        # test that remove_precipitation matches the direct formula
        TT.@test all(map(nt -> nt.S_pr_ref == nt.S_pr, Array(output)))
    end

    TT.@testset "0-moment microphysics derivatives kernels" begin
        DT = @NamedTuple{
            ∂S_pr_qc0::FT,
            ∂S_pr_qc0_ref::FT,
            ∂S_pr_S0::FT,
            ∂S_pr_S0_ref::FT,
        }
        (; ndrange, output) = setup_output(10, DT)

        liquid_frac = ArrayType([FT(0), FT(0.5), FT(1)])
        qc = ArrayType([FT(3e-3), FT(4e-3), FT(5e-3)])
        # real q_vap_sat needed for S_0 case
        q_vap_sat = ArrayType([FT(1e-3), FT(1e-3), FT(1e-3)])

        kernel! = test_0M_derivatives_kernel!(backend, work_groups)
        kernel!(p0m, liquid_frac, output, qc, q_vap_sat; ndrange)

        TT.@test all(map(nt -> nt.∂S_pr_qc0_ref == nt.∂S_pr_qc0, Array(output)))
        TT.@test all(map(nt -> nt.∂S_pr_S0_ref == nt.∂S_pr_S0, Array(output)))
    end

    TT.@testset "1-moment microphysics kernels" begin
        bad_value = -99999.99
        (; output, ndrange) = setup_output(2, FT, bad_value)
        ql = ArrayType([FT(1e-3), FT(5e-4)])

        kernel! = test_1_moment_micro_acnv_kernel!(backend, work_groups)
        kernel!(mp_1m, tps, output, ql; ndrange)
        out = Array(output)

        # Sanity checks for the GPU KernelAbstractions workflow
        # See https://github.com/CliMA/SurfaceFluxes.jl/issues/142
        TT.@test !any(isequal(FT(bad_value)), out)
        # Both inputs are above threshold so both should give positive autoconversion
        TT.@test all(x -> x > 0, out)

        # PrescribedNd: variable-timescale autoconversion
        bad_value = -99999.99
        (; output, ndrange) = setup_output(2, FT, bad_value)
        ql = ArrayType([FT(2e-3), FT(0)])

        kernel! = test_1_moment_micro_acnv2M_kernel!(backend, work_groups)
        kernel!(mp_1m_2M, tps, output, ql; ndrange)
        out = Array(output)

        # Sanity checks
        TT.@test !any(isequal(FT(bad_value)), out)
        # q_lcl = 2e-3 → positive rate; q_lcl = 0 → zero rate
        TT.@test out[1] > FT(0)
        TT.@test out[2] == FT(0)
        # Regression: q_lcl = 2e-3 with default autoconv_2M.Nc ≈ 1e8 → ≈ 2e-6
        TT.@test out[1] ≈ FT(2e-6) rtol = 1e-3

        # Kessler1M autoconversion with velocity-dependent regime values
        bad_value = -99999.99
        (; output, ndrange) = setup_output(3, FT, bad_value)
        ql = ArrayType([FT(1e-3), FT(1e-3), FT(0)])
        w_arr = ArrayType([FT(0), FT(5), FT(3)])

        kernel! = test_1_moment_veldep_acnv_kernel!(backend, work_groups)
        kernel!(mp_1m_vd, tps, output, ql, w_arr; ndrange)
        out = Array(output)

        # Sanity checks
        TT.@test !any(isequal(FT(bad_value)), out)
        # q_lcl = 1e-3, w = 0 → positive rate (slow timescale)
        TT.@test out[1] > FT(0)
        # q_lcl = 1e-3, w = 5 → faster rate than w = 0
        TT.@test out[2] > out[1]
        # q_lcl = 0 → zero rate regardless of w
        TT.@test out[3] == FT(0)

        # KK2000 autoconversion with a prescribed droplet number
        kernel!(mp_1m_kk, tps, output, ql, w_arr; ndrange)
        out = Array(output)
        TT.@test out[1] > FT(0)
        TT.@test out[3] == FT(0)

        DT = @NamedTuple{
            liq_rai::FT, ice_sno::FT, liq_sno::FT, ice_rai::FT,
            rai_sink::FT, sno_rai::FT, rai_sno::FT,
        }
        (; output, ndrange) = setup_output(2, DT)

        ρ = ArrayType([FT(1.2), FT(1.2)])
        qi = ArrayType([FT(0), FT(5e-4)])
        qs = ArrayType([FT(0), FT(5e-4)])
        ql = ArrayType([FT(0), FT(5e-4)])
        qr = ArrayType([FT(0), FT(5e-4)])

        coeff_disp = mp.process_params.rain_snow_accretion.coeff_disp
        kernel! = test_1_moment_micro_accretion_kernel!(backend, work_groups)
        kernel!(
            lcl,
            rain,
            icl,
            snow,
            e_lr,
            e_is,
            e_ls,
            e_ir,
            e_rs,
            coeff_disp,
            blk1mvel,
            output,
            ρ,
            qi,
            qs,
            ql,
            qr;
            ndrange,
        )
        out0, out1 = Array(output)

        # test 1-moment accretion is callable and returns a reasonable value
        TT.@test all(iszero, out0)
        TT.@test out1.liq_rai ≈ FT(1.4150106417043544e-6)
        TT.@test out1.ice_sno ≈ FT(2.453070979562392e-7)
        TT.@test out1.liq_sno ≈ FT(2.453070979562392e-7)
        TT.@test out1.ice_rai ≈ FT(1.768763302130443e-6)
        TT.@test out1.rai_sink ≈ FT(3.590060148920767e-5)
        TT.@test out1.sno_rai ≈ FT(2.466313958248222e-4)
        TT.@test out1.rai_sno ≈ FT(6.830957197816771e-5)

        # Option-dispatched wrappers must give identical values on GPU
        DT_opt = @NamedTuple{
            liq_rai::FT, ice_sno::FT, liq_sno::FT, ice_rai::FT,
            rai_sink::FT, sno_rai::FT, sr_melt::FT,
        }
        (; output, ndrange) = setup_output(2, DT_opt)
        T_arr = ArrayType([FT(290), FT(290)])

        kernel_opt! = test_1_moment_micro_accretion_opt_kernel!(backend, work_groups)
        kernel_opt!(mp_1m, tps, output, ρ, T_arr, qi, qs, ql, qr; ndrange)
        out0_opt, out1_opt = Array(output)

        TT.@test all(iszero, out0_opt)
        TT.@test out1_opt.liq_rai ≈ FT(1.4150106417043544e-6)
        TT.@test out1_opt.ice_sno ≈ FT(2.453070979562392e-7)
        TT.@test out1_opt.liq_sno ≈ FT(2.453070979562392e-7)
        TT.@test out1_opt.ice_rai ≈ FT(1.768763302130443e-6)
        TT.@test out1_opt.rai_sink ≈ FT(3.590060148920767e-5)
        TT.@test out1_opt.sno_rai ≈ FT(2.466313958248222e-4)
        TT.@test out1_opt.sr_melt > FT(0)

        # KK2000 cloud liquid + rain accretion
        kernel_opt!(mp_1m_kk, tps, output, ρ, T_arr, qi, qs, ql, qr; ndrange)
        out0_kk, out1_kk = Array(output)
        TT.@test out0_kk.liq_rai == FT(0)
        TT.@test out1_kk.liq_rai > FT(0)

        (; output, ndrange) = setup_output(3, FT)

        T_freeze = FT(273.15)
        ρ = ArrayType([FT(1.2), FT(1.2), FT(1.2)])
        T = ArrayType([T_freeze + 2, T_freeze + 2, T_freeze - 2])
        qs = ArrayType([FT(1e-4), FT(0), FT(1e-4)])

        kernel! = test_1_moment_micro_snow_melt_kernel!(backend, work_groups)
        kernel!(mp_1m, tps, output, ρ, T, qs; ndrange)
        out = Array(output)

        # test if 1-moment snow melt is callable and returns reasonable values
        TT.@test out ≈ FT[9.516553267013084e-6, 0, 0]
    end

    TT.@testset "2-moment microphysics kernels" begin

        TT.@testset "autoconversion" begin
            DT = @NamedTuple{S_LD2004::FT, S_TC1980::FT, S_B1994::FT, S_KK2000::FT}
            (; output, ndrange) = setup_output(10, DT)

            ql = constant_data(FT(2e-3); ndrange)
            ρ = constant_data(FT(1.2); ndrange)
            Nd = constant_data(FT(1e8); ndrange)

            kernel! = test_2_moment_acnv_kernel!(backend, work_groups)
            kernel!(KK2000, B1994, TC1980, LD2004, output, ql, ρ, Nd; ndrange)
            out = Array(output)

            TT.@test allequal(out)
            (; S_LD2004, S_TC1980, S_B1994, S_KK2000) = out[1]
            TT.@test S_LD2004 ≈ FT(1.6963072465911614e-6)
            TT.@test S_TC1980 ≈ FT(3.5482867084128596e-6)
            TT.@test S_B1994 ≈ FT(9.825462758968215e-7)
            TT.@test S_KK2000 ≈ FT(5.854386977448622e-8)
        end

        TT.@testset "accretion" begin
            DT = @NamedTuple{S_KK2000::FT, S_B1994::FT, S_TC1980::FT}
            (; output, ndrange) = setup_output(10, DT)

            ql = constant_data(FT(2e-3); ndrange)
            qr = constant_data(FT(5e-4); ndrange)
            ρ = constant_data(FT(1.2); ndrange)

            kernel! = test_2_moment_accr_kernel!(backend, work_groups)
            kernel!(KK2000, B1994, TC1980, output, ql, qr, ρ; ndrange)
            out = Array(output)
            TT.@test allequal(out)
            (; S_KK2000, S_B1994, S_TC1980) = out[1]
            TT.@test S_KK2000 ≈ FT(6.6548664e-6) rtol = 1e-6
            TT.@test S_B1994 ≈ FT(7.2e-6)
            TT.@test S_TC1980 ≈ FT(4.7e-6)
        end

        rain_2m = mp_2m_warm.rain
        rain_sb = CMP.ParticleCategory(CMP.Rain, FT; terminal_velocity = SB2006Vel)
        species = (mp_2m_warm.cloud, rain_2m, rain_sb)
        param_types = typeof.((aps, tps, processes_2m, species))
        data = ntuple(i -> FT, 7)
        DT = Core.Compiler.return_type(SB2006_2M_kernel, Tuple{param_types..., data...})
        (; output, ndrange) = setup_output(10, DT)

        T = constant_data(FT(290); ndrange)
        qt = constant_data(FT(7e-3); ndrange)
        ql = constant_data(FT(2e-3); ndrange)
        qr = constant_data(FT(5e-4); ndrange)
        ρ = constant_data(FT(1.2); ndrange)
        Nl = constant_data(FT(1e8); ndrange)
        Nr = constant_data(FT(1e7); ndrange)

        kernel! = test_2_moment_SB2006_kernel!(backend, work_groups)
        kernel!(aps, tps, processes_2m, species, output, qt, ql, qr, Nl, Nr, ρ, T; ndrange)
        out = Array(output)
        TT.@test allequal(out)
        tendencies = out[1]

        (; lcl_aconv_scoll, accr, rain_scoll, rain_vel, rain_evap, num_mass_limit) =
            tendencies

        TT.@test isapprox(lcl_aconv_scoll.au.dL_lcl_dt, FT(-6.891083998545478e-7), rtol = 1e-6)
        TT.@test isapprox(lcl_aconv_scoll.au.dN_lcl_dt, FT(-5300.833845034984), rtol = 1e-6)
        TT.@test isapprox(lcl_aconv_scoll.au.dL_rai_dt, FT(6.891083998545478e-7), rtol = 1e-6)
        TT.@test isapprox(lcl_aconv_scoll.au.dN_rai_dt, FT(2650.416922517492), rtol = 1e-6)
        TT.@test isapprox(lcl_aconv_scoll.sc, FT(-33859.96615496501), rtol = 1e-6)
        TT.@test isapprox(accr.dL_lcl_dt, FT(-7.6307112e-6), rtol = 1e-6)
        TT.@test isapprox(accr.dN_lcl_dt, FT(-317946.28), rtol = 1e-6)
        TT.@test isapprox(accr.dL_rai_dt, FT(7.6307112e-6), rtol = 1e-6)
        TT.@test isapprox(accr.dN_rai_dt, FT(0.0), rtol = 1e-6)
        # mean drop mass 6e-11 kg < m_min
        TT.@test isapprox(rain_scoll.sc, FT(-38841.729), rtol = 1e-6)
        TT.@test isapprox(rain_scoll.br, FT(0), rtol = 1e-6)
        TT.@test isapprox(rain_vel.v_n, FT(0.020535688), rtol = 1e-5)
        TT.@test isapprox(rain_vel.v_m, FT(0.40780485), rtol = 1e-5)
        TT.@test isapprox(rain_evap.dN_rai_dt, FT(-865912.46), rtol = 1e-6)
        TT.@test isapprox(rain_evap.dL_rai_dt, FT(-5.19547476e-5), rtol = 1e-6)
        # the number per kg of air, bounded by the mean drop mass m_min
        TT.@test isapprox(num_mass_limit, FT(5e-4 / 2.6e-10), rtol = 1e-5)

        # a table gives the same mean terminal velocities on the device and on the host, also without rain
        L, N, ρₐ = FT[0, 1e-6, 1e-4, 3e-3], FT[0, 1e2, 1e3, 1e4], FT[0.1, 0.4, 0.8, 1.2]
        (; output, ndrange) = setup_output(length(L), @NamedTuple{v_n::FT, v_m::FT})
        kernel! = test_velocity_table_kernel!(backend, work_groups)
        kernel!(TV.VelocityTable(rain_2m, ArrayType), output, ArrayType(L), ArrayType(N), ArrayType(ρₐ); ndrange)
        table = TV.VelocityTable(rain_2m)
        host = map((L, N, ρₐ) -> TV.terminal_velocity(SD.SizeDistribution(rain_2m, (; L, N)), ρₐ, table), L, N, ρₐ)
        TT.@test all(map((a, b) -> all(isapprox.(values(a), values(b); rtol = 1e-4)), Array(output), host))
    end

    TT.@testset "Common Kernels" begin

        TT.@testset "H2SO4 kernels" begin
            DT = @NamedTuple{H2SO4_soln_qv_sat::FT, H2SO4_soln_a_w::FT}
            (; output, ndrange) = setup_output(10, DT)

            T = constant_data(FT(230); ndrange)
            x_sulph = constant_data(FT(0.1); ndrange)

            kernel! = Common_H2SO4_kernel!(backend, work_groups)
            kernel!(H2SO4_prs, tps, output, x_sulph, T; ndrange)
            out = Array(output)
            TT.@test allequal(out)
            (; H2SO4_soln_qv_sat, H2SO4_soln_a_w) = out[1]

            # test CO.H2SO4_soln_saturation_vapor_pressure
            TT.@test H2SO4_soln_qv_sat ≈ FT(12.685507586924)
            # test CO.a_w_xT
            TT.@test H2SO4_soln_a_w ≈ FT(0.928418590276476)
        end

        TT.@testset "CO.a_w_eT" begin
            (; output, ndrange) = setup_output(10, FT)

            T = constant_data(FT(282); ndrange)
            e = constant_data(FT(1001); ndrange)

            kernel! = Common_a_w_eT_kernel!(backend, work_groups)
            kernel!(tps, output, e, T; ndrange)
            out = Array(output)
            TT.@test allequal(out)
            a_w_eT = out[1]

            # test CO.a_w_eT
            TT.@test a_w_eT ≈ FT(0.880951366899518)
        end

        TT.@testset "CO.a_w_ice" begin
            (; output, ndrange) = setup_output(10, FT)

            T = constant_data(FT(230); ndrange)

            kernel! = Common_a_w_ice_kernel!(backend, work_groups)
            kernel!(tps, output, T; ndrange)
            out = Array(output)
            TT.@test allequal(out)
            a_w_ice = out[1]

            # test CO.a_w_ice
            TT.@test a_w_ice ≈ FT(0.6538439184585567)
        end
    end   # TT.@testset "Common Kernels"

    TT.@testset "Ice Nucleation kernels" begin
        TT.@testset "CMI_het.IN.dust_activated_number_fraction" begin
            DT = @NamedTuple{desert_act_N_frac::FT, arizona_act_N_frac::FT}
            (; output, ndrange) = setup_output(10, DT)

            T = constant_data(FT(240); ndrange)
            S_i = constant_data(FT(1.2); ndrange)

            kernel! = IceNucleation_dust_activated_number_fraction_kernel!(backend, work_groups)
            kernel!(desert_dust, arizona_test_dust, ip.deposition, output, S_i, T; ndrange)
            out = Array(output)
            TT.@test allequal(out)
            (; desert_act_N_frac, arizona_act_N_frac) = out[1]

            # test IN.dust_activated_number_fraction
            TT.@test desert_act_N_frac ≈ FT(0.0129835639)
            TT.@test arizona_act_N_frac ≈ FT(1.2233164999)
        end

        TT.@testset "CMI_het.IN.MohlerDepositionRate" begin
            DT = @NamedTuple{desert_dep_rate::FT, arizona_dep_rate::FT}
            (; output, ndrange) = setup_output(10, DT)

            T = constant_data(FT(240); ndrange)
            S_i = constant_data(FT(1.2); ndrange)
            dSi_dt = FT(0.03)
            N_aero = FT(3000)

            kernel! = IceNucleation_MohlerDepositionRate_kernel!(backend, work_groups)
            kernel!(desert_dust, arizona_test_dust, ip.deposition, output, S_i, T, dSi_dt, N_aero; ndrange)
            out = Array(output)
            TT.@test allequal(out)
            (; desert_dep_rate, arizona_dep_rate) = out[1]

            # test IN.MohlerDepositionRate
            TT.@test desert_dep_rate ≈ FT(38.6999999999)
            TT.@test arizona_dep_rate ≈ FT(423)
        end

        TT.@testset "CMI_het.IN.deposition_J" begin
            (; output, ndrange) = setup_output(10, FT)

            Δa_ws = FT[0.16, 0.15, 0.15]
            minerals = [kaolinite, feldspar, ferrihydrite]
            ref_dep_J = FT[1.5390757663075784e6, 5.693312205851678e6, 802555.3607426438]
            for (Δa_w, mineral, ref_J) in zip(Δa_ws, minerals, ref_dep_J)
                Delta_a_w = constant_data(Δa_w; ndrange)
                kernel! = IceNucleation_deposition_J_kernel!(backend, work_groups)
                kernel!(mineral, output, Delta_a_w; ndrange)
                out = Array(output)
                TT.@test allequal(out)
                dep_J = out[1]
                TT.@test dep_J ≈ ref_J
            end
        end

        TT.@testset "CMI_het.IN.ABIFM_J" begin
            (; output, ndrange) = setup_output(2, FT)

            Δa_ws = FT[0.16, 0.15]
            minerals = [kaolinite, illite]
            ref_J = FT[153.65772539109, 31.870032033791]
            for (Δa_w, mineral, ref_J) in zip(Δa_ws, minerals, ref_J)
                Delta_a_w = constant_data(Δa_w; ndrange)
                kernel! = IceNucleation_ABIFM_J_kernel!(backend, work_groups)
                kernel!(mineral, output, Delta_a_w; ndrange)
                out = Array(output)
                TT.@test allequal(out)
                J = out[1]
                TT.@test J ≈ ref_J
            end
        end

        TT.@testset "CMI_het.P3_deposition_N_i" begin
            (; output, ndrange) = setup_output(1, FT)

            ip_P3 = ip.p3
            T = constant_data(FT(240); ndrange)

            kernel! = IceNucleation_P3_deposition_N_i_kernel!(backend, work_groups)
            kernel!(ip_P3, output, T; ndrange)

            # test if P3_deposition_N_i is callable and returns reasonable values
            TT.@test Array(output)[1] ≈ FT(119018.93920746)
        end

        TT.@testset "CMI_het.P3_het_N_i" begin
            (; output, ndrange) = setup_output(1, FT)

            ip_P3 = ip.p3
            T = constant_data(FT(240); ndrange)
            N_l = constant_data(FT(2000); ndrange)
            V_l = constant_data(FT(3e-18); ndrange)
            Δt = constant_data(FT(0.1); ndrange)

            kernel! = IceNucleation_P3_het_N_i_kernel!(backend, work_groups)
            kernel!(ip_P3, output, T, N_l, V_l, Δt; ndrange)

            # test if P3_het_N_i is callable and returns reasonable values
            ref_val = if FT == Float64
                FT(0.0002736160475969029)
            else
                # loss of precision due to
                # `exp(-het_B * V_l * Δt * exp(het_a * Tₛ))` -> 0.9999999 (Float32)
                # instead of 0.9999998631919762 (Float64).
                FT(0.00023841858f0)
            end
            TT.@test Array(output)[1] ≈ ref_val
        end

        TT.@testset "CMI_het.INP_concentration_frequency" begin
            (; output, ndrange) = setup_output(10, FT)

            T = constant_data(FT(233); ndrange)
            INPC = constant_data(FT(220000); ndrange)

            kernel! = IceNucleation_INPC_frequency_kernel!(backend, work_groups)
            kernel!(ip_frostenberg, output, INPC, T; ndrange)
            out = Array(output)

            # test INPC_frequency is callable and returns a reasonable value
            TT.@test allequal(out)
            TT.@test out[1] ≈ FT(0.26) rtol = 0.1
        end

        TT.@testset "CMI_het.homogeneous_J_[cubic/linear]" begin
            DT = @NamedTuple{J_cubic::FT, J_linear::FT}
            (; output, ndrange) = setup_output(10, DT)

            T = constant_data(FT(220); ndrange)
            Delta_a_w = constant_data(FT(0.2907389666103033); ndrange)

            kernel! = IceNucleation_homogeneous_J_kernel!(backend, work_groups)
            kernel!(ip, output, Delta_a_w; ndrange)
            out = Array(output)
            TT.@test allequal(out)
            (; J_cubic, J_linear) = out[1]

            # test homogeneous_J_cubic is callable and returns a reasonable value
            TT.@test J_cubic ≈ FT(2.66194650334444e12)
            # test homogeneous_J_linear is callable and returns a reasonable value
            TT.@test J_linear ≈ FT(7.156568123338207e11)
        end

        TT.@testset "CMI_het.liquid_freezing_rate (rain, Bigg)" begin
            DT = @NamedTuple{∂ₜN_frz::FT, ∂ₜL_frz::FT}
            (; output, ndrange) = setup_output(1, DT)

            rf = CMP.RainFreezing(CP.create_toml_dict(FT))
            rain = CMP.ParticleCategory(CMP.Rain, FT)
            T_freeze = TDI.TD.Parameters.T_freeze(tps)

            L = ArrayType([FT(1e-4)])
            N = ArrayType([FT(1e3)])
            T = ArrayType([T_freeze - FT(20)])

            kernel! = test_rain_freezing_kernel!(backend, work_groups)
            kernel!(rf, rain, tps, output, L, N, T; ndrange)
            out = Array(output)[1]

            TT.@test all(isfinite, out) && all(>(0), out)
        end
    end  # TT.@testset "Ice nucleation kernels"

    TT.@testset "Modal nucleation kernels" begin
        (; output, ndrange) = setup_output(5, FT)

        TT.@testset "h2so4 nucleation" begin
            h2so4_conc = constant_data(FT(1e12); ndrange)
            nh3_conc = constant_data(FT(1); ndrange)
            negative_ion_conc = constant_data(FT(1); ndrange)
            temp = constant_data(FT(208); ndrange)

            kernel! = h2so4_nucleation_kernel!(backend, work_groups)
            kernel!(h2so4_nuc, output, h2so4_conc, nh3_conc, negative_ion_conc, temp; ndrange)

            TT.@test all(Array(output) .> FT(0))
        end

        TT.@testset "Organic nucleation" begin
            negative_ion_conc = constant_data(FT(0.0); ndrange)
            monoterpene_conc = constant_data(FT(1e24); ndrange)
            O3_conc = constant_data(FT(1e24); ndrange)
            OH_conc = constant_data(FT(1e24); ndrange)
            temp = constant_data(FT(300); ndrange)
            condensation_sink = constant_data(FT(1); ndrange)

            kernel! = organic_nucleation_kernel!(backend, work_groups)
            kernel!(
                org_nuc, output, negative_ion_conc, monoterpene_conc,
                O3_conc, OH_conc, temp, condensation_sink; ndrange,
            )

            TT.@test all(Array(output) .> FT(0))
        end

        TT.@testset "Organic and h2so4 nucleation" begin
            h2so4_conc = constant_data(FT(2.6e6); ndrange)
            monoterpene_conc = constant_data(FT(1); ndrange)
            OH_conc = constant_data(FT(1); ndrange)
            temp = constant_data(FT(300); ndrange)
            condensation_sink = constant_data(FT(1); ndrange)

            kernel! = organic_and_h2so4_nucleation_kernel!(backend, work_groups)
            kernel!(mix_nuc, output, h2so4_conc, monoterpene_conc, OH_conc, temp, condensation_sink; ndrange)

            TT.@test all(Array(output) .> FT(0))
        end

        TT.@testset "Apparent nucleation rate" begin
            output_diam = constant_data(FT(1e-9); ndrange)
            nucleation_rate = constant_data(FT(1e6); ndrange)
            condensation_growth_rate = constant_data(FT(1e6); ndrange)
            coag_sink = constant_data(FT(1e6); ndrange)
            coag_sink_input_diam = constant_data(FT(1e-9); ndrange)
            input_diam = constant_data(FT(1e-9); ndrange)

            kernel! = apparent_nucleation_rate_kernel!(backend, work_groups)
            kernel!(
                output, output_diam, nucleation_rate, condensation_growth_rate,
                coag_sink, coag_sink_input_diam, input_diam; ndrange,
            )
        end
    end  # TT.@testset "Modal nucleation kernels"

    TT.@testset "MicrophysicsSolvers coupled_step kernels" begin
        TT.@testset "1M cell step with sedimentation" begin
            # a mixed-phase cell, and snow melting above freezing
            states = (
                (FT(0.9), FT(265), FT(4.3e-3), FT(8e-4), FT(2e-4), FT(3e-4), FT(5e-4)),
                (FT(1.1), FT(273.65), FT(4.6e-3), FT(0), FT(0), FT(1e-4), FT(1e-3)),
            )
            cell_ndrange = (length(states),)
            DT_cell = @NamedTuple{q_new::NTuple{4, FT}, q_out::NTuple{4, FT}, ΔT::FT, f_melt::FT}
            cell_output = setup_output(cell_ndrange, DT_cell).output
            host = (map(k -> FT[s[k] for s in states], 1:7)..., FT[2e-6, 1e-6], FT[4e-3, 1e-3], FT[120, 300])
            cell_kernel! = test_coupled_step_1m_kernel!(backend, work_groups)
            for constraint in (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy())
                cell_kernel!(constraint, mp_1m, tps, cell_output, map(ArrayType, host)...; ndrange = cell_ndrange)
                result = Array(cell_output)
                for i in eachindex(states)
                    (ρ_i, T_i, q_tot_i, q_i...) = states[i]
                    S_i, D_i, Δt_i = host[8][i], host[9][i], host[10][i]
                    step = MS.coupled_step(
                        MS.Microphysics1Moment(), constraint, mp_1m, tps, ρ_i, T_i, zero(FT), q_tot_i,
                        MS.Condensates1M(q_i...),
                        MS.Condensates1M(zero(FT), zero(FT), S_i, S_i / 2),
                        MS.Condensates1M(D_i / 100, D_i / 10, D_i, D_i / 4), Δt_i,
                    )
                    atol = 64 * eps(FT) * FT(1e-2)
                    TT.@test all(isapprox.(result[i].q_new, Tuple(step.q_new); rtol = FT(1e-4), atol))
                    TT.@test all(isapprox.(result[i].q_out, Tuple(step.q_out); rtol = FT(1e-4), atol))
                    TT.@test isapprox(result[i].ΔT, step.ΔT; rtol = FT(1e-4), atol = 64 * eps(FT))
                    TT.@test isapprox(result[i].f_melt, step.limiters.f_melt; rtol = FT(1e-4))
                end
            end
        end

        TT.@testset "2M cell step with sedimentation" begin
            # a cloud with rain near saturation, and rain in subsaturated clear air
            states = (
                (FT(1.0), FT(288), FT(1.17e-2), FT(1e-3), FT(5e7), FT(2e-4), FT(3e3)),
                (FT(1.1), FT(290), FT(8.5e-3), FT(0), FT(0), FT(5e-4), FT(8e3)),
            )
            cell_ndrange = (length(states),)
            DT_cell = @NamedTuple{x_new::NTuple{4, FT}, x_out::NTuple{4, FT}, ΔT::FT}
            cell_output = setup_output(cell_ndrange, DT_cell).output
            host = (map(k -> FT[s[k] for s in states], 1:7)..., FT[1e-6, 4e-6], FT[4e-3, 4e-2], FT[120, 300])
            cell_kernel! = test_coupled_step_2m_kernel!(backend, work_groups)
            for constraint in (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy()), passes in (1, 2)
                cell_kernel!(
                    constraint, mp_2m_warm, tps, cell_output, passes, map(ArrayType, host)...; ndrange = cell_ndrange,
                )
                result = Array(cell_output)
                for i in eachindex(states)
                    (ρ_i, T_i, q_tot_i, x_i...) = states[i]
                    S_i, D_i, Δt_i = host[8][i], host[9][i], host[10][i]
                    step = MS.coupled_step(
                        MS.Microphysics2Moment(), constraint, mp_2m_warm, tps, ρ_i, T_i, q_tot_i,
                        MS.WarmRain2M(x_i...),
                        MS.WarmRain2M(zero(FT), zero(FT), S_i, S_i / FT(6.5e-8)),
                        MS.WarmRain2M(D_i / 100, D_i / 100, D_i, 3 * D_i / 4), Δt_i, passes,
                    )
                    # masses up to 1e-2 kg/kg and numbers up to 1e8 /kg
                    scales = (FT(1e-2), FT(1e8), FT(1e-2), FT(1e8))
                    matches(a, b) =
                        all(map((x, y, s) -> isapprox(x, y; rtol = FT(1e-4), atol = 64 * eps(FT) * s), a, b, scales))
                    TT.@test matches(result[i].x_new, Tuple(step.x_new))
                    TT.@test matches(result[i].x_out, Tuple(step.x_out))
                    TT.@test isapprox(result[i].ΔT, step.ΔT; rtol = FT(1e-4), atol = 64 * eps(FT))
                end
            end
        end
    end  # TT.@testset "MicrophysicsSolvers coupled_step kernels"

    TT.@testset "P3 distribution slope" begin
        quad = P3.GaussLegendre(FT, 16)

        (; output, ndrange) = setup_output(10, FT)

        L_ice = constant_data(FT(1e-4); ndrange)
        N_ice = constant_data(FT(1e4); ndrange)
        F_rim = constant_data(FT(0.5); ndrange)
        ρ_rim = constant_data(FT(400); ndrange)

        kernel! = test_P3_distribution_slope_kernel!(backend, work_groups)
        kernel!(ice_category, quad, output, L_ice, N_ice, F_rim, ρ_rim; ndrange)
        out = Array(output)

        TT.@test allequal(out)
        L_rim = FT(0.5) * FT(1e-4)
        ice = SD.SizeDistribution(ice_category, (; L = FT(1e-4), N = FT(1e4), L_rim, B_rim = L_rim / FT(400)), quad)
        TT.@test out[1] ≈ SD.slope(ice)
    end

    TT.@testset "P3 ice_self_collection" begin
        DT = @NamedTuple{∂ₜN_ice::FT}
        (; output, ndrange) = setup_output(10, DT)

        L_ice = constant_data(FT(1e-4); ndrange)
        N_ice = constant_data(FT(1e4); ndrange)
        F_rim = constant_data(FT(0.5); ndrange)
        ρ_rim = constant_data(FT(400); ndrange)
        ρₐ = constant_data(FT(1.2); ndrange)

        kernel! = test_P3_ice_self_collection_kernel!(backend, work_groups)
        quad = P3.GaussLegendre(FT, 16)
        kernel!(ice_category, quad, output, L_ice, N_ice, F_rim, ρ_rim, ρₐ; ndrange)
        out = Array(output)

        TT.@test allequal(out)
        res = out[1]
        TT.@test isfinite(res.∂ₜN_ice)
        TT.@test res.∂ₜN_ice < 0
    end

    TT.@testset "P3 lookup tables" begin
        # Coarse tables built on the device and on the host
        grid = P3.P3TableGrid(
            mp_2m_p3;
            ice = (; ice_mass = 17, w = 5, ρ_rim = 3, root_ρₐ = 3),
            cloud_collision = (; ice_mass = 9, w = 3, ρ_rim = 2, root_ρₐ = 2, cloud_logm̄ = 4),
            rain_collision = (; ice_mass = 9, w = 3, ρ_rim = 2, root_ρₐ = 2, rain_logm̄ = 3),
            rime_density = (; ice_mass = 9, w = 2, cloud_logm̄ = 3, rain_logm̄ = 2, logR = 8),
        )
        mp_host = P3.with_tables(mp_2m_p3, Array; grid)
        mp_device = P3.with_tables(mp_2m_p3, ArrayType; grid)
        tables_host, tables_device = mp_host.integration, mp_device.integration
        for name in keys(tables_host.groups)
            TT.@test tables_device.groups[name].data isa ArrayType
            TT.@test Array(tables_device.groups[name].data) ≈ tables_host.groups[name].data rtol = sqrt(eps(FT))
        end

        # Self-collection with the state built in a kernel and in a broadcast
        (; output, ndrange) = setup_output(10, @NamedTuple{∂ₜN_ice::FT})
        L_ice = constant_data(FT(1e-4); ndrange)
        N_ice = constant_data(FT(1e4); ndrange)
        F_rim = constant_data(FT(0.5); ndrange)
        ρ_rim = constant_data(FT(400); ndrange)
        ρₐ = constant_data(FT(1.2); ndrange)
        kernel! = test_P3_ice_self_collection_kernel!(backend, work_groups)
        kernel!(ice_category, tables_device, output, L_ice, N_ice, F_rim, ρ_rim, ρₐ; ndrange)
        distribution(category, L, N, F_rim, ρ_rim, tables) =
            SD.SizeDistribution(category, (; L, N, L_rim = F_rim * L, B_rim = F_rim * L / ρ_rim), tables)
        ice_host = distribution(ice_category, FT(1e-4), FT(1e4), FT(0.5), FT(400), tables_host)
        expected = P3.ice_self_collection(ice_host, FT(1.2), tables_host).∂ₜN_ice
        TT.@test all(r -> r.∂ₜN_ice ≈ expected, Array(output))
        rates =
            P3.ice_self_collection.(
                distribution.(Ref(ice_category), L_ice, N_ice, F_rim, ρ_rim, tables_device), ρₐ, tables_device,
            )
        TT.@test all(r -> r.∂ₜN_ice ≈ expected, Array(rates))

        # Collisions, melting and fall speeds on the device and on the host, with a quadrature rule and with tables.
        # The cells have dry growth, wet growth and melting.
        state = (
            FT[1e-4, 2e-3, 5e-4], FT[1e8, 1e8, 1e8],  # cloud droplets: L_c, N_c
            FT[1e-5, 1e-3, 1e-4], FT[1e3, 1e3, 1e3],  # raindrops: L_r, N_r
            FT[1e-4, 2e-3, 1e-3], FT[1e4, 1e3, 1e4],  # ice: L_ice, N_ice
            FT[0, 0.9, 0.5], FT[400, 800, 400],       # rime: F_rim, ρ_rim
            FT[0.6, 0.9, 1.1], FT[250, 272, 275],     # air: ρₐ, T
        )
        agree(a::NamedTuple, b) = all(map(agree, values(a), values(b)))
        agree(a, b) = isapprox(a, b; rtol = FT(1e-3))
        for (host, device) in ((mp_2m_p3, mp_2m_p3), (mp_host, mp_device))
            expected = map((cell...) -> P3_rates(host, tps, cell...), state...)
            (; output, ndrange) = setup_output(length(expected), eltype(expected))
            kernel! = test_P3_rates_kernel!(backend, work_groups)
            kernel!(device, tps, output, map(ArrayType, state)...; ndrange)
            TT.@test all(map(agree, Array(output), expected))
        end
    end

    TT.@testset "incomplete gamma (UT vs SpecialFunctions) on device" begin
        # Direct comparison of the fast `UT.gamma_inc` / `UT.gamma_inc_inv`
        # against `SpecialFunctions`, evaluated ON the GPU. This validates both
        # the accuracy of the approximation and — the load-bearing assumption of
        # the whole exercise — that `SF.loggamma`/`SF.gamma` (still called inside
        # `_gamma_inc`) actually compile and run on the device.
        #
        # `p` values are dyadic so that `q = 1 - p` is exact and `SF.gamma_inc_inv`
        # (which requires `p + q == 1`) accepts the host reference unchanged.
        avals = FT[1, 1.5, 2, 2.5, 3.5, 5, 7.5]
        xvals = FT[0.1, 0.5, 1, 2.5, 5, 8, 12]
        pvals = FT[0.03125, 0.125, 0.25, 0.5, 0.75, 0.875, 0.96875]
        a_d = ArrayType(avals)
        x_d = ArrayType(xvals)
        p_d = ArrayType(pvals)
        q_d = ArrayType(FT(1) .- pvals)

        DT = @NamedTuple{P::FT, Q::FT, x_inv::FT}
        (; output, ndrange) = setup_output(length(avals), DT)
        kernel! = test_gamma_inc_kernel!(backend, work_groups)
        kernel!(output, a_d, x_d, p_d, q_d; ndrange)
        out = Array(output)

        # native-FT approximation is less precise than the Float64-backed SF
        atol_PQ = FT == Float32 ? FT(2e-5) : FT(1e-6)
        rtol_inv = FT == Float32 ? FT(2e-4) : FT(1e-5)
        for i in eachindex(avals)
            P_sf, Q_sf = SF.gamma_inc(avals[i], xvals[i])
            TT.@test isapprox(out[i].P, P_sf; atol = atol_PQ)
            TT.@test isapprox(out[i].Q, Q_sf; atol = atol_PQ)
            x_sf = SF.gamma_inc_inv(avals[i], pvals[i], FT(1) - pvals[i])
            TT.@test isapprox(out[i].x_inv, x_sf; rtol = rtol_inv, atol = rtol_inv)
        end
    end

    TT.@testset "exponential integrators on device" begin
        # zero matrix, diagonal, one-way transfer, equal decay rates, two-way transfer, stiff
        D1 = FT[0, 1e-3, 2e-3, 3e-3, 2e-2, 250]
        D2 = FT[0, 5e-3, 1e-3, 3e-3, 5e-2, 180]
        D12 = FT[0, 0, 2e-3, 1e-3, 1e-2, 120]
        D21 = FT[0, 0, 0, 0, 3e-2, 90]
        Δt = FT[300, 60, 600, 100, 20, 400]
        DT = @NamedTuple{E::NTuple{4, FT}, Φ₁::NTuple{4, FT}, Φ₂::NTuple{4, FT}, φ₁::FT, ψ₁::FT, ψ₂::FT}
        (; output, ndrange) = setup_output(length(D1), DT)
        kernel! = test_metzler_exponential_kernel!(backend, work_groups)
        kernel!(output, map(ArrayType, (D1, D2, D12, D21, Δt))...; ndrange)
        out = Array(output)
        for i in eachindex(D1)
            (E, Φ₁, Φ₂) = EI.metzler_2x2_exp_phi1_phi2(D1[i], D2[i], D12[i], D21[i], Δt[i])
            (ψ₁, ψ₂) = EI.psi1_psi2_neg(D1[i] * Δt[i])
            rtol = 16 * eps(FT)
            TT.@test all(isapprox.(out[i].E, Tuple(E); rtol, atol = floatmin(FT)))
            TT.@test all(isapprox.(out[i].Φ₁, Tuple(Φ₁); rtol))
            TT.@test all(isapprox.(out[i].Φ₂, Tuple(Φ₂); rtol))
            TT.@test isapprox(out[i].φ₁, EI.phi1_neg(D1[i] * Δt[i]); rtol)
            TT.@test isapprox(out[i].ψ₁, ψ₁; rtol)
            TT.@test isapprox(out[i].ψ₂, ψ₂; rtol = 64 * eps(FT))
        end
    end
end  # function test_gpu(FT)

TT.@testset "GPU tests ($FT)" for FT in (Float64, Float32)
    test_gpu(FT)
end
nothing
