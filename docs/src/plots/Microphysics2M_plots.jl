using CairoMakie
CairoMakie.activate!(type = "svg")

import ClimaParams
import CloudMicrophysics
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Parameters as CMP

FT = Float64

const aps = CMP.AirProperties(FT)

const KK2000 = CMP.KK2000(FT)
const B1994 = CMP.B1994(FT)
const TC1980 = CMP.TC1980(FT)
const LD2004 = CMP.LD2004(FT)
const VarTSc = CMP.VarTimescaleAcnv(FT)
const processes = CMP.Microphysics2MProcesses(FT)
const cloud_2m = CMP.ParticleCategory(CMP.CloudLiquid, FT)
const rain_2m = CMP.ParticleCategory(CMP.Rain, FT)

const mp_1m = CMP.Microphysics1MParams(FT)

const E_lcl_rai = mp_1m.process_params.cloud_liquid_rain_accretion.e

const liquid = CMP.CloudLiquid(FT)
const rain = CMP.Rain(FT)
const blk1mvel = CMP.Blk1MVelType(FT)

include(
    joinpath(pkgdir(CloudMicrophysics), "docs", "src", "plots", "Wooddata.jl"),
)

# Example values
q_lcl_range = range(1e-8, stop = 1e-3, length = 1000)
q_rai_range = range(1e-8, stop = 1e-3, length = 1000)
N_d_range = range(1e7, stop = 1e9, length = 1000)
q_lcl = 5e-4
q_rai = 5e-4
N_d = 1e8
ρ_air = 1.0 # kg m^-3
N_rai = 1e4  # raindrop number [1/m³], on which the mass rates of SB2006 do not depend

cloud_distribution(q_lcl, N_d) = SD.SizeDistribution(cloud_2m, (; L = ρ_air * q_lcl, N = N_d))
rain_distribution(q_rai) = SD.SizeDistribution(rain_2m, (; L = ρ_air * q_rai, N = N_rai))

q_lcl_KK2000 = [
    CM2.conv_q_lcl_to_q_rai(KK2000, q_lcl, ρ_air, N_d) for q_lcl in q_lcl_range
]
q_lcl_B1994 =
    [CM2.conv_q_lcl_to_q_rai(B1994, q_lcl, ρ_air, N_d) for q_lcl in q_lcl_range]
q_lcl_TC1980 = [
    CM2.conv_q_lcl_to_q_rai(TC1980, q_lcl, ρ_air, N_d) for q_lcl in q_lcl_range
]
q_lcl_LD2004 = [
    CM2.conv_q_lcl_to_q_rai(LD2004, q_lcl, ρ_air, N_d) for q_lcl in q_lcl_range
]
q_lcl_VarTimeScaleAcnv = [
    max(0, q_lcl) / (VarTSc.τ * (N_d / 100_000_000)^VarTSc.α) for q_lcl in q_lcl_range
]
q_lcl_SB2006 = [
    CM2.autoconversion(
        processes.autoconversion, cloud_distribution(q_lcl, N_d), rain_distribution(q_rai), ρ_air,
    ).dL_rai_dt / ρ_air for q_lcl in q_lcl_range
]
q_lcl_K1969 = [
    CM1.conv_q_lcl_to_q_rai(
        CMP.Kessler1M(), mp_1m, nothing,
        (; q_tot = FT(0), q_lcl = q, q_icl = FT(0), q_rai = FT(0), q_sno = FT(0)),
        (; ρ = ρ_air, T = FT(288), w = FT(0)),
    ) for q in q_lcl_range
]

N_d_KK2000 =
    [CM2.conv_q_lcl_to_q_rai(KK2000, q_lcl, ρ_air, N_d) for N_d in N_d_range]
N_d_B1994 =
    [CM2.conv_q_lcl_to_q_rai(B1994, q_lcl, ρ_air, N_d) for N_d in N_d_range]
N_d_TC1980 =
    [CM2.conv_q_lcl_to_q_rai(TC1980, q_lcl, ρ_air, N_d) for N_d in N_d_range]
N_d_LD2004 =
    [CM2.conv_q_lcl_to_q_rai(LD2004, q_lcl, ρ_air, N_d) for N_d in N_d_range]
N_d_VarTimeScaleAcnv = [
    max(0, q_lcl) / (VarTSc.τ * (N_d / 100_000_000)^VarTSc.α) for N_d in N_d_range
]
N_d_SB2006 = [
    CM2.autoconversion(
        processes.autoconversion, cloud_distribution(q_lcl, N_d), rain_distribution(q_rai), ρ_air,
    ).dL_rai_dt / ρ_air for N_d in N_d_range
]

accKK2000_q_lcl =
    [CM2.accretion(KK2000, q_lcl, q_rai, ρ_air) for q_lcl in q_lcl_range]
accB1994_q_lcl =
    [CM2.accretion(B1994, q_lcl, q_rai, ρ_air) for q_lcl in q_lcl_range]
accTC1980_q_lcl = [CM2.accretion(TC1980, q_lcl, q_rai) for q_lcl in q_lcl_range]
accSB2006_q_lcl = [
    CM2.accretion(
        processes.accretion, cloud_distribution(q_lcl, N_d), rain_distribution(q_rai), ρ_air,
    ).dL_rai_dt / ρ_air for q_lcl in q_lcl_range
]
accK1969_q_lcl = [
    CM1.accretion(liquid, rain, blk1mvel.rain, E_lcl_rai, q_lcl, q_rai, ρ_air) for
    q_lcl in q_lcl_range
]

accKK2000_q_rai =
    [CM2.accretion(KK2000, q_lcl, q_rai, ρ_air) for q_rai in q_rai_range]
accB1994_q_rai =
    [CM2.accretion(B1994, q_lcl, q_rai, ρ_air) for q_rai in q_rai_range]
accTC1980_q_rai = [CM2.accretion(TC1980, q_lcl, q_rai) for q_rai in q_rai_range]
accSB2006_q_rai = [
    CM2.accretion(
        processes.accretion, cloud_distribution(q_lcl, N_d), rain_distribution(q_rai), ρ_air,
    ).dL_rai_dt / ρ_air for q_rai in q_rai_range
]
accK1969_q_rai = [
    CM1.accretion(liquid, rain, blk1mvel.rain, E_lcl_rai, q_lcl, q_rai, ρ_air) for
    q_rai in q_rai_range
]

fig = Figure(size = (900, 600))

ax1 = Axis(fig[1, 1]; yscale = log10)
ax2 = Axis(fig[1, 2]; xscale = log10, yscale = log10)
ax3 = Axis(fig[2, 1]; yscale = log10)
ax4 = Axis(fig[2, 2]; yscale = log10)

ylims!(ax1, [1e-13, 1e-5])
ylims!(ax2, [1e-13, 1e-5])
ylims!(ax3, [1e-7, 5e-6])
ylims!(ax4, [1e-7, 5e-6])

l1 = lines!(ax1, q_lcl_range * 1e3, q_lcl_KK2000, color = :red)
l2 = lines!(ax1, q_lcl_range * 1e3, q_lcl_B1994, color = :green)
l3 = lines!(ax1, q_lcl_range * 1e3, q_lcl_TC1980, color = :blue)
l4 = lines!(ax1, q_lcl_range * 1e3, q_lcl_LD2004, color = :purple)
l5 = lines!(ax1, q_lcl_range * 1e3, q_lcl_K1969, color = :black)
l6 =
    lines!(ax1, KK2000_x_q_lcl, KK2000_y_q_lcl, color = :red, linestyle = :dash)
l7 =
    lines!(ax1, B1994_x_q_lcl, B1994_y_q_lcl, color = :green, linestyle = :dash)
l8 = lines!(
    ax1,
    TC1980_x_q_lcl,
    TC1980_y_q_lcl,
    color = :blue,
    linestyle = :dash,
)
l9 = lines!(
    ax1,
    LD2004_x_q_lcl,
    LD2004_y_q_lcl,
    color = :purple,
    linestyle = :dash,
)

l10 = lines!(ax2, N_d_range * 1e-6, N_d_KK2000, color = :red)
l11 = lines!(ax2, N_d_range * 1e-6, N_d_B1994, color = :green)
l12 = lines!(ax2, N_d_range * 1e-6, N_d_TC1980, color = :blue)
l13 = lines!(ax2, N_d_range * 1e-6, N_d_LD2004, color = :purple)
l14 = lines!(ax2, KK2000_x_N_d, KK2000_y_N_d, color = :red, linestyle = :dash)
l15 = lines!(ax2, B1994_x_N_d, B1994_y_N_d, color = :green, linestyle = :dash)
l16 = lines!(ax2, TC1980_x_N_d, TC1980_y_N_d, color = :blue, linestyle = :dash)
l17 =
    lines!(ax2, LD2004_x_N_d, LD2004_y_N_d, color = :purple, linestyle = :dash)

l18 = lines!(ax3, q_lcl_range * 1e3, accKK2000_q_lcl, color = :red)
l19 = lines!(ax3, q_lcl_range * 1e3, accB1994_q_lcl, color = :green)
l20 = lines!(ax3, q_lcl_range * 1e3, accTC1980_q_lcl, color = :blue)
l21 = lines!(ax3, q_lcl_range * 1e3, accK1969_q_lcl, color = :black)

l22 = lines!(ax4, q_rai_range * 1e3, accKK2000_q_rai, color = :red)
l23 = lines!(ax4, q_rai_range * 1e3, accB1994_q_rai, color = :green)
l24 = lines!(ax4, q_rai_range * 1e3, accTC1980_q_rai, color = :blue)
l25 = lines!(ax4, q_rai_range * 1e3, accK1969_q_rai, color = :black)

l26 = lines!(ax1, q_lcl_range * 1e3, q_lcl_SB2006, color = :cyan)
l27 = lines!(ax2, N_d_range * 1e-6, N_d_SB2006, color = :cyan)
l28 = lines!(ax3, q_lcl_range * 1e3, accSB2006_q_lcl, color = :cyan)
l28 = lines!(ax4, q_rai_range * 1e3, accSB2006_q_rai, color = :cyan)

l29 = lines!(ax1, q_lcl_range * 1e3, q_lcl_VarTimeScaleAcnv, color = :orange)
l30 = lines!(ax2, N_d_range * 1e-6, N_d_VarTimeScaleAcnv, color = :orange)

ax1.xlabel = "q_lcl [g/kg]"
ax1.ylabel = "autoconversion rate [1/s]"
ax2.xlabel = "N_d [1/cm3]"
ax2.ylabel = "autoconversion rate [1/s]"
ax3.xlabel = "q_lcl [g/kg] (q_rai = 0.5 g/kg)"
ax3.ylabel = "accretion rate [1/s]"
ax4.xlabel = "q_rai [g/kg] (q_lcl = 0.5 g/kg)"
ax4.ylabel = "accretion rate [1/s]"

Legend(
    fig[1, 3],
    [l1, l2, l3, l4, l26, l5, l6, l7, l8, l9, l29],
    [
        "KK2000",
        "B1994",
        "TC1980",
        "LD2004",
        "SB2006",
        "K1969",
        "Wood_KK2000",
        "Wood_B1994",
        "Wood_TC1980",
        "Wood_LD2004",
        "SA2023",
    ],
)
save("Autoconversion_accretion.svg", fig)
