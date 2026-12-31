import CairoMakie as MK
import Random

import ClimaParams as CP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.TerminalVelocities as TV
import CloudMicrophysics.Parameters as CMP

FT = Float64

const rain = CMP.Rain(FT)
# raindrops that fall with the law of Seifert and Beheng (2006)
const rain_sb = CMP.ParticleCategory(CMP.Rain, FT; terminal_velocity = CMP.SB2006VelType(FT))

ρ_air = 1.2
# random q and N values for plotting vt vs. mean radius
Random.seed!(1234)
q_rain_random = rand(10000) .* 5e-3
N_rain_random = 10.0 .^ (1.0 .+ 6.0 .* rand(10000))
r_mean =
    ((ρ_air .* q_rain_random ./ N_rain_random) / 1000.0 * 3 / 4 / pi) .^
    (1.0 / 3) .* 1e6

#! format: off

# SB2006 terminal velocities for random combinations of q and N
SB_rain_bN_rm = [TV.terminal_velocity(SD.SizeDistribution(rain_sb, (; L = ρ_air * q_rain_random[i], N = N_rain_random[i])), ρ_air).v_n for i in 1:length(q_rain_random)]
SB_rain_bM_rm = [TV.terminal_velocity(SD.SizeDistribution(rain_sb, (; L = ρ_air * q_rain_random[i], N = N_rain_random[i])), ρ_air).v_m for i in 1:length(q_rain_random)]

#! format: on

# SB2006 group velocities vs. mean radius
fig = MK.Figure(size = (900, 450))
ax1 = MK.Axis(fig[1, 1]; xlabel = "r_mean [mm]", ylabel = "terminal velocity [m/s]", title = "Number-weighted")
ax2 = MK.Axis(fig[1, 2]; xlabel = "r_mean [mm]", ylabel = "terminal velocity [m/s]", title = "Mass-weighted")
# rasterize the dense scatters to keep the SVG small
scatter_style = (; markersize = 3, strokewidth = 0, rasterize = 2)
legend_marker = (; markersize = 10)
MK.scatter!(ax1, r_mean ./ 1000, SB_rain_bN_rm; label = "Rain-SB2006 [ND]" => legend_marker, scatter_style...)
MK.scatter!(ax2, r_mean ./ 1000, SB_rain_bM_rm; label = "Rain-SB2006 [M]" => legend_marker, scatter_style...)
MK.limits!(ax1, 0, 2, 0, 5.5)
MK.limits!(ax2, 0, 2, 0, 10)
MK.axislegend(ax1; position = :rb)
MK.axislegend(ax2; position = :rb)
MK.save("2M_terminal_velocity_comparisons.svg", fig)
nothing
