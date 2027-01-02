import CairoMakie: CairoMakie, Makie
CairoMakie.activate!(type = "svg")

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.Common as CO
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Utilities as UT
FT = Float64

mp = CMP.Microphysics2MParams(FT; with_ice = true)
aps = CMP.AirProperties(FT)
tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
ρₐ = FT(1)

# Ice of the mean mass `m̄` [kg] and the number `N` [1/m³]
ice(m̄, N, F_rim, ρ_rim) =
    P3.P3State(mp.ice.scheme, mp.ice.integration, N * m̄, N, F_rim * N * m̄, F_rim * N * m̄ / ρ_rim)

# The function `W -> f_c` of the freezing limit applied to each ice diameter, for ice that collects small cloud droplets
# at the wetness `W`
function limit_of_each_particle(state)
    (; particles, dist) = state
    v = P3.ice_particle_terminal_velocity(mp.ice.terminal_velocity, particles, ρₐ)
    F_v = CO.ventilation_factor(mp.ice.scheme.vent, aps, v)
    N′ = SD.size_distribution(dist)
    bounds = P3.velocity_integral_bounds(particles, dist, v; p = FT(1e-6))
    D = exp.(range(log(first(bounds)), log(last(bounds)); length = 2000))
    # Collected mass and maximum freezing rate of one particle times D N′(D), up to constant factors
    u = @. D * N′(D) * P3.ice_area((particles,), D) * v(D)
    c = @. D * N′(D) * D * F_v(D)
    (u, c) = (u ./ sum(u), c ./ sum(c))
    return W -> sum(min.(u, c ./ W))
end

# The fraction `f_r` of the collected rain that freezes at the temperature `T`
function frozen_rain(state, T; L_r = FT(1e-3), D = FT(1e-3))
    d_c = SD.SizeDistribution(mp.cloud, (; L = FT(0), N = FT(0)))
    d_r = SD.SizeDistribution(mp.rain, (; L = L_r, N = L_r / SD.particle_mass(mp.rain.particle, D)))
    (; rain) = P3.collected_liquid(d_c, d_r, mp.ice.terminal_velocity, state, ρₐ, T)
    V_i = P3.ice_ventilation_integral(mp.ice.terminal_velocity, aps, state, ρₐ)
    (; D_eq, F̄_v) = CM2.rain_ventilation(mp.processes.evaporation, d_r, aps, ρₐ)
    budget = P3.freezing_heat_budget(aps, tps, ρₐ, T)
    return P3.frozen_fractions(FT(0), rain.∂ₜL_col, V_i, state.dist.ρn, D_eq * F̄_v, d_r.Ñ, budget).rain
end

populations = (
    (ice(1e-9, 5e4, 0.0, 400.0), :royalblue, "crystals of 1 μg, 50 per liter"),
    (ice(1e-6, 500.0, 0.9, 400.0), :teal, "graupel of 1 mg, 0.5 per liter"),
    (ice(3e-5, 50.0, 0.99, 800.0), :orchid, "hail of 30 mg, 0.05 per liter"),
)

fig = Makie.with_theme(Makie.theme_minimal()) do
    fig = Makie.Figure(size = (900, 420), figure_padding = 20)
    ax = Makie.Axis(fig[1, 1];
        title = "Collected cloud water", xscale = log10, xlabel = "wetness of the ice W",
        ylabel = "frozen fraction", xticks = ([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"]),
    )
    W = exp10.(range(-1, 1; length = 200))
    for (state, color, label) in populations
        Makie.lines!(ax, W, limit_of_each_particle(state).(W); color, label)
    end
    f_c(W) = 1 / UT.smooth_maximum(one(W), W)
    Makie.lines!(ax, W, f_c.(W); color = :black, linestyle = :dash, linewidth = 2, label = "(1 + W⁴)^(-1/4)")
    ax_r = Makie.Axis(fig[1, 2];
        title = "Collected rain, 1 g/m³ of drops of 1 mm", xlabel = "temperature [°C]",
        ylabel = "frozen fraction",
    )
    T°C = range(-20, 0; length = 101)
    for (state, color, _) in populations
        Makie.lines!(ax_r, T°C, frozen_rain.(Ref(state), T°C .+ TDI.T_freeze(tps)); color)
    end
    Makie.ylims!(ax_r, 0, 1)
    Makie.linkyaxes!(ax, ax_r)
    Makie.Legend(fig[2, 1:2], ax; orientation = :horizontal, nbanks = 2, framevisible = false)
    fig
end
Makie.save("P3FrozenFractions.svg", fig)
