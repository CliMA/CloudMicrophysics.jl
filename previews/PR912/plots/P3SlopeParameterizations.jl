import CairoMakie: Makie
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3
import RootSolvers as RS

# Every root of the shape solve on [10², 10⁶] m⁻¹: bracket each sign change of the residual on a
# fine grid, and solve on each bracket
function all_shape_solutions(shape_problem)
    logλ_grid = log.(10.0 .^ (2.0:0.01:6.0))
    brackets = filter(collect(zip(logλ_grid[1:(end - 1)], logλ_grid[2:end]))) do (lo, hi)
        shape_problem(lo) * shape_problem(hi) < 0
    end
    return [RS.find_zero(shape_problem, RS.BrentsMethod(lo, hi)).root for (lo, hi) in brackets]
end

# The size distribution `N′(D)` of the number `N` at the logarithm `logλ` of the slope
function number_distribution(slope_law, N, logλ)
    μ = P3.get_μ(slope_law, logλ)
    logN₀ = log(N) - P3.loggamma_moment(μ, logλ)
    return D -> exp(logN₀ + μ * log(D) - exp(logλ) * D)
end

FT = Float64

logλs = @. log(10.0^FT(3:0.01:5))

function make_slope_plot(hard_slope, smooth_slope, λ_bnds)
    fig = Makie.Figure(size = (500, 320), figure_padding = 20)

    ax = Makie.Axis(fig[1, 1]; title = "Slope parameter", xscale = log10,
        xlabel = "λ (m⁻¹)", ylabel = "μ",
    )
    Makie.vlines!(ax, λ_bnds; color = (:gray, 0.5))

    Makie.lines!(ax, exp.(logλs), P3.get_μ.(hard_slope, logλs); color = :black, label = "Hard limits")
    Makie.lines!(ax, exp.(logλs), P3.get_μ.(smooth_slope, logλs); color = :royalblue, label = "Smooth default")
    Makie.axislegend(ax; position = :lt)

    return fig
end


smooth_params = CMP.ParametersP3(FT)
hard_params = CMP.ParametersP3(FT; slope = CMP.SlopePowerLaw(FT))

log_λ_from_μ(spl::CMP.SlopePowerLaw, μ) = log((μ + spl.c) / spl.a) / spl.b
λ_bnds = log_λ_from_μ.(hard_params.slope, [0.0, 6.0]) .|> exp

fig = Makie.with_theme(Makie.theme_minimal()) do
    make_slope_plot(hard_params.slope, smooth_params.slope, λ_bnds)
end
Makie.save("P3SlopeParameterizations_slope_laws.svg", fig)

function make_multiple_solutions_plot(hard_params, smooth_params, λ_bnds)
    L_known = 1.566e-4
    N_known = 1e5
    target_logLdN = log(L_known) - log(N_known)
    # The residual of the shape solve as a function of `logλ`, for unrimed ice
    function shape_problem(params)
        regimes = P3.size_regimes(P3.IceParticle(CMP.IceParticleLaw(params), 0.0, 0.0))
        return logλ -> P3.logLdivN(regimes, logλ, params.slope) - target_logLdN
    end
    (hard_shape_problem, smooth_shape_problem) = (shape_problem(hard_params), shape_problem(smooth_params))
    hard_roots = all_shape_solutions(hard_shape_problem)
    smooth_roots = all_shape_solutions(smooth_shape_problem)
    @assert length(hard_roots) == 3
    @assert length(smooth_roots) == 1

    fig = Makie.Figure(size = (950, 350), figure_padding = 20)
    ax = Makie.Axis(fig[1, 1];
        title = "Shape solve for the same ice state",
        xscale = log10, xlabel = "λ (m⁻¹)", ylabel = "shape residual", limits = ((10^3.55, 10^4.7), (-0.5, 0.5)),
    )
    Makie.vlines!(ax, λ_bnds; color = (:gray, 0.5))
    Makie.hlines!(ax, 0; color = (:gray, 0.2))

    Makie.lines!(ax, exp.(logλs), hard_shape_problem.(logλs); color = :black, label = "Hard limits: three roots")
    Makie.lines!(ax, exp.(logλs), smooth_shape_problem.(logλs); color = :royalblue, label = "Smooth default: one root")
    Makie.scatter!(ax, exp.(hard_roots), zeros(length(hard_roots));
        color = :white, strokecolor = :black, strokewidth = 1.5, markersize = 12)
    Makie.scatter!(ax, exp.(smooth_roots), zeros(length(smooth_roots));
        color = :royalblue, marker = :diamond, markersize = 9)
    Makie.axislegend(ax; position = :rt)

    mm_to_m = 1e-3 # m
    m_to_mm = 1e3  # mm
    m_to_cm = 1e2  # cm
    Ds = 10.0 .^ (-4:0.001:1.0) * mm_to_m  # in m
    Ds_mm = Ds * m_to_mm # for plotting
    ax_psd = Makie.Axis(fig[1, 2];
        limits = (extrema(Ds_mm), nothing), xscale = log10,
        xlabel = "D (mm)", ylabel = "N′(D) (cm⁻⁴)",
        title = "Number distributions",
    )
    Makie.vlines!(ax_psd, P3.get_D_th(hard_params.mass, hard_params.ρ_i) * m_to_mm; color = (:gray, 0.5))
    for (i, logλ) in enumerate(hard_roots)
        N′ = number_distribution(hard_params.slope, N_known, logλ)
        Makie.lines!(ax_psd, Ds_mm, N′.(Ds) / m_to_cm^4;
            color = (:black, 0.5), label = i == 1 ? "Hard limits" : nothing)
    end
    N′ = number_distribution(smooth_params.slope, N_known, only(smooth_roots))
    Makie.lines!(ax_psd, Ds_mm, N′.(Ds) / m_to_cm^4; color = :royalblue, linewidth = 2, label = "Smooth default")
    Makie.axislegend(ax_psd; position = :rt)

    return fig
end

fig = Makie.with_theme(Makie.theme_minimal()) do
    make_multiple_solutions_plot(hard_params, smooth_params, λ_bnds)
end
Makie.save("P3SlopeParameterizations_multiple_solutions.svg", fig)
