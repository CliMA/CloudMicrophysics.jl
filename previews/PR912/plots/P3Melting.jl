import CairoMakie: CairoMakie, Makie
CairoMakie.activate!(type = "svg")

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.ThermodynamicsInterface as TDI
FT = Float64

# parameters
mp = CMP.Microphysics2MParams(FT; with_ice = true)
(; ice_ventilation) = mp.processes
aps = mp.air_properties
tps = TDI.PS(FT)

# ice content [kg/m³] and number concentration [1/m³]
Lᵢ = FT(1e-4)
Nᵢ = FT(2e5)

# temperature above freezing [K]
ΔT_range = range(FT(0), FT(2), length = 200)

# (ρₐ [kg/m³], Fᵣ, ρᵣ [kg/m³]) and line color
cases = (
    (FT(1.2), FT(0.8), FT(800), :skyblue),
    (FT(1.2), FT(0.2), FT(800), :blue3),
    (FT(1.2), FT(0.2), FT(200), :orchid),
    (FT(0.5), FT(0.2), FT(200), :purple),
)

Makie.with_theme(Makie.theme_minimal(), fontsize = 20, linewidth = 3) do
    fig = Makie.Figure(size = (1000, 500))
    ax_L = Makie.Axis(fig[1, 1]; xlabel = "T - T_freeze [K]", ylabel = "ice mass melting rate [g/m³/s]")
    ax_N = Makie.Axis(fig[1, 2]; xlabel = "T - T_freeze [K]", ylabel = "ice number melting rate [1/cm³/s]")
    for (ρₐ, Fᵣ, ρᵣ, color) in cases
        ice = SD.SizeDistribution(mp.ice, (; L = Lᵢ, N = Nᵢ, L_rim = Fᵣ * Lᵢ, B_rim = Fᵣ * Lᵢ / ρᵣ), mp.integration)
        melt = P3.ice_melt.(ice_ventilation, ice, aps, tps, ρₐ, TDI.T_freeze(tps) .+ ΔT_range, mp.integration)
        label = "ρₐ = $ρₐ kg/m³, Fᵣ = $Fᵣ, ρᵣ = $(Int(ρᵣ)) kg/m³"
        Makie.lines!(ax_L, ΔT_range, -getfield.(melt, :∂ₜL_ice) * 1e3; color, label)
        Makie.lines!(ax_N, ΔT_range, -getfield.(melt, :∂ₜN_ice) * 1e-6; color)
    end
    Makie.Legend(fig[2, 1:2], ax_L; orientation = :horizontal, nbanks = 2, framevisible = false)
    Makie.save("P3_ice_melt.svg", fig)
end
