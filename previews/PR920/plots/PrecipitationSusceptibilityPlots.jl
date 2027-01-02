using CairoMakie
CairoMakie.activate!(type = "svg")

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.PrecipitationSusceptibility as CMPS
import CloudMicrophysics.SizeDistributions as SD

const FT = Float64

(; cloud, rain, processes) = CMP.Microphysics2MParams(FT)

q_tot = FT(0.5e-3)

# Start from small nonzero value to more clearly see the asymptotes
q_rai = range(0.0001 * q_tot, q_tot, 1000)
q_lcl = q_tot .- q_rai

N_lcl = FT(1e8)
N_rai = FT(1e4)
ρ = FT(1)

τ = q_rai ./ q_tot

d_lcl = [SD.SizeDistribution(cloud, (; L = ρ * q, N = N_lcl)) for q in q_lcl]
d_rai = [SD.SizeDistribution(rain, (; L = ρ * q, N = N_rai)) for q in q_rai]

aut_rates = CMPS.precipitation_susceptibility_autoconversion.(processes.autoconversion, d_lcl, d_rai, ρ)
acc_rates = CMPS.precipitation_susceptibility_accretion.(processes.accretion, d_lcl, d_rai, ρ)

fig = Figure()

ax = Axis(fig[1, 1])

ax.xlabel = "q_rai / (q_lcl + q_rai)"
ax.ylabel = "Precipitation susceptibility"

l1 = lines!(ax, τ, [r.d_ln_pp_d_ln_q_lcl for r in aut_rates], color = :red)
l2 = lines!(ax, τ, [r.d_ln_pp_d_ln_q_rai for r in aut_rates], color = :brown)
l3 = lines!(ax, τ, [r.d_ln_pp_d_ln_q_lcl for r in acc_rates], color = :blue)
l4 = lines!(ax, τ, [r.d_ln_pp_d_ln_q_rai for r in acc_rates], color = :green)

Legend(
    fig[1, 2],
    [l1, l2, l3, l4],
    [
        "autoconversion, q_lcl",
        "autoconversion, q_rai",
        "accretion, q_lcl",
        "accretion, q_rai",
    ],
)

save("Glassmeier-Lohmann_Fig2.svg", fig)
