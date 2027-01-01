import CairoMakie: CairoMakie, Makie
CairoMakie.activate!(type = "svg")

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3
FT = Float64

ice = CMP.Microphysics2MParams(FT; with_ice = true).ice
(; μ_law) = ice.shape
ρ_rim = FT(400)
logλ_lo, logλ_hi = P3.logλ_bounds(ice)
logλs = range(logλ_lo, logλ_hi; length = 400)

unrimed = P3.size_regimes(P3.IceParticle(ice.particle, FT(0), ρ_rim))
m̄_unrimed = exp.(P3.logLdivN.(unrimed, logλs, μ_law))
dμ_dlogm̄ = abs.(diff(P3.get_μ.(μ_law, logλs)) ./ diff(log.(m̄_unrimed)))
steep_range = extrema(m̄_unrimed[findall(>(maximum(dμ_dlogm̄) / 2), dμ_dlogm̄)])

fig = Makie.with_theme(Makie.theme_minimal()) do
    fig = Makie.Figure(size = (900, 340), figure_padding = 20)
    ax_λ = Makie.Axis(fig[1, 1];
        title = "Slope", xscale = log10, yscale = log10,
        xlabel = "mean particle mass (kg)", ylabel = "λ (m⁻¹)",
    )
    ax_μ = Makie.Axis(fig[1, 2];
        title = "Shape parameter", xscale = log10,
        xlabel = "mean particle mass (kg)", ylabel = "μ",
    )
    for (F_rim, color) in ((0, :black), (0.5, :royalblue), (0.9, :darkorange))
        regimes = P3.size_regimes(P3.IceParticle(ice.particle, FT(F_rim), ρ_rim))
        m̄ = exp.(P3.logLdivN.(regimes, logλs, μ_law))
        μ = P3.get_μ.(μ_law, logλs)
        Makie.lines!(ax_λ, m̄, exp.(logλs); color, label = "F_rim = $F_rim")
        Makie.lines!(ax_μ, m̄, μ; color, label = "F_rim = $F_rim")
    end
    Makie.vspan!(ax_μ, steep_range...; color = (:gray, 0.2))
    Makie.axislegend(ax_λ; position = :rt)
    Makie.axislegend(ax_μ; position = :rt)
    fig
end
Makie.save("P3SlopeTable.svg", fig)
