import ClimaParams as CP
import CloudMicrophysics as CM
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CairoMakie: Makie

FT = Float64

params = CMP.ParametersP3(FT; slope = CMP.SlopeConstant(FT))
params_noar = CMP.ParametersP3(FT; slope = CMP.SlopeConstant(FT), aspect_ratio = CMP.NoAspectRatio())

function get_values(
    params::CMP.ParametersP3,
    params_noar::CMP.ParametersP3,
    Chen2022::CMP.Chen2022VelType,
    L::FT,
    N::FT,
    ρ_a::FT,
    x_resolution::Int,
    y_resolution::Int,
) where {FT}
    F_rims = range(FT(0), stop = FT(1 - eps(FT)), length = x_resolution)
    ρ_rims = range(P3.rime_density_bounds(CMP.IceParticleLaw(params))..., length = y_resolution)

    v_m = zeros(x_resolution, y_resolution)
    v_m_ϕ = zeros(x_resolution, y_resolution)
    D_m = zeros(x_resolution, y_resolution)
    D_m_regimes = zeros(x_resolution, y_resolution)
    ϕᵢ = zeros(x_resolution, y_resolution)
    quad = CMP.Microphysics2MParams(FT; with_ice = true).integration  # the package default rule
    category = CMP.ParticleCategory(params; terminal_velocity = Chen2022)
    category_noar = CMP.ParticleCategory(params_noar; terminal_velocity = Chen2022)

    for i in 1:x_resolution
        for j in 1:y_resolution
            F_rim = F_rims[i]
            ρ_rim = ρ_rims[j]
            L_rim = F_rim * L
            moments = (; L, N, L_rim, B_rim = L_rim / ρ_rim)
            ice = SD.SizeDistribution(category, moments, quad)
            regimes = P3.size_regimes(ice.particle)
            v_m[i, j] = P3.ice_terminal_velocities(SD.SizeDistribution(category_noar, moments, quad), ρ_a, quad).v_m
            v_m_ϕ[i, j] = P3.ice_terminal_velocities(ice, ρ_a, quad).v_m
            D_m[i, j] = P3.D_m(ice)
            D_m_regimes[i, j] = D_m[i, j]
            ϕᵢ[i, j] = P3.ϕᵢ(regimes, D_m[i, j])

            (; D_th, D_gr, D_cr) = regimes
            # plot the regimes
            if D_th > D_m[i, j]
                # small spherical ice
                D_m_regimes[i, j] = 0
            elseif F_rim == 0
                # large nonspherical unrimed ice
                D_m_regimes[i, j] = 0
            elseif D_gr > D_m[i, j] >= D_th
                # dense nonspherical ice
                D_m_regimes[i, j] = 1
            elseif D_cr > D_m[i, j] >= D_gr
                # graupel
                D_m_regimes[i, j] = 2
            else #elseif D >= D_cr
                # partially rimed ice
                D_m_regimes[i, j] = 3
            end
        end
    end
    D_m *= 1e3
    return (; F_rims, ρ_rims, D_m_regimes, D_m, ϕᵢ, v_m, v_m_ϕ)
end

theme = Makie.Theme(
    Axis = (;
        width = 350,
        height = 350,
        limits = ((0, 1.0), (25, 975)),
        xticks = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0],
        yticks = [200, 400, 600, 800],
    ),
    Contour = (;
        color = :black,
        labels = true,
        levels = 3,
        linewidth = 1.5,
        labelsize = 18,
    ),
)

function figure_2()

    ### CALCULATE VALUES ###
    Chen2022 = CMP.Chen2022VelType(FT)
    # density of air in kg/m^3
    ρ_a = FT(1.2) #FT(1.293)
    # small D_m
    L_s = FT(0.0008)
    N_s = FT(1e6)
    # medium D_m
    L_m = FT(0.22)
    N_m = FT(1e6)
    # large D_m
    L_l = FT(0.7)
    N_l = FT(1e6)

    # get v_m and D_m
    xres = 100
    yres = 100

    (F_rims, ρ_rims, D_m_regimes_s, D_m_s, ϕᵢ_s, v_m_s, v_m_ϕ_s) =
        get_values(params, params_noar, Chen2022, L_s, N_s, ρ_a, xres, yres)
    (F_rimm, ρ_rimm, D_m_regimes_m, D_m_m, ϕᵢ_m, v_m_m, v_m_ϕ_m) =
        get_values(params, params_noar, Chen2022, L_m, N_m, ρ_a, xres, yres)
    (F_riml, ρ_riml, D_m_regimes_l, D_m_l, ϕᵢ_l, v_m_l, v_m_ϕ_l) =
        get_values(params, params_noar, Chen2022, L_l, N_l, ρ_a, xres, yres)

    ### PLOT ###
    fig = Makie.Figure()

    # Plot velocities as in Fig 2 in Morrison and Milbrandt 2015

    colormap = Makie.cgrad(:PuBuGn_3, 3, categorical = true)
    regime_contour_kwargs = (; levels = 3, colormap)

    row = 1
    ax1 = Makie.Axis(fig[row, 1]; title = "Particle regimes with small Dₘ")
    hm = Makie.contourf!(ax1, F_rims, ρ_rims, D_m_regimes_s; regime_contour_kwargs...)

    ax2 = Makie.Axis(fig[row, 2]; title = "Particle regimes with medium Dₘ")
    hm = Makie.contourf!(ax2, F_rimm, ρ_rimm, D_m_regimes_m; regime_contour_kwargs...)

    ax3 = Makie.Axis(fig[row, 3]; title = "Particle regimes with large Dₘ")
    hm = Makie.contourf!(ax3, F_riml, ρ_riml, D_m_regimes_l; regime_contour_kwargs...)

    map(1:3) do col
        ticks = (
            [1, 2, 3],
            ["dense\n nonspherical ice", "graupel", "partially\n rimed ice"],
        )
        Makie.Colorbar(
            fig[row, col];
            colormap,
            ticks,
            vertical = false,
            width = Makie.Relative(0.95),
            height = 10,
            halign = 0.5,
            valign = 0.02,
            tellheight = false,
            colorrange = (0.5, 3.5),
            ticklabelpad = 0,
        )
    end

    function make_plots(
        row,
        col,
        F_rim,
        ρ_rim;
        cfvals,
        cvals = nothing,
        title = "",
    )
        gp = fig[row, col]
        ax = Makie.Axis(gp; title)
        row3_opts =
            row == 3 ?
            (;
                ticklabelcolor = :white,
                ticks = 0:0.25:1,
                leftspinecolor = :white,
                rightspinecolor = :white,
                bottomspinecolor = :white,
                topspinecolor = :white,
            ) : (;)
        hm = Makie.contourf!(ax, F_rim, ρ_rim, cfvals)
        Makie.Colorbar(
            gp,
            hm;
            halign = 0.05,
            valign = 0.05,
            height = Makie.Relative(0.60),
            width = 10,
            tellwidth = false,
            ticklabelpad = 0,
            row3_opts...,
        )
        !isnothing(cvals) && Makie.contour!(ax, F_rim, ρ_rim, cvals)
    end

    row += 1
    title = "Dₘ (mm) (L = 8e-4 kgm⁻³, N = 1e6 m⁻³)"
    make_plots(row, 1, F_rims, ρ_rims; cfvals = D_m_s, title)
    title = "Dₘ (mm) (L = 0.22 kgm⁻³, N = 1e6 m⁻³)"
    make_plots(row, 2, F_rimm, ρ_rimm; cfvals = D_m_m, title)
    title = "Dₘ (mm) (L = 0.7 kgm⁻³, N = 1e6 m⁻³)"
    make_plots(row, 3, F_riml, ρ_riml; cfvals = D_m_l, title)

    row += 1
    title = "ϕᵢ with small Dₘ"
    make_plots(row, 1, F_rims, ρ_rims; cfvals = ϕᵢ_s, cvals = D_m_s, title)
    title = "ϕᵢ with medium Dₘ"
    make_plots(row, 2, F_rimm, ρ_rimm; cfvals = ϕᵢ_m, cvals = D_m_m, title)
    title = "ϕᵢ with large Dₘ"
    make_plots(row, 3, F_riml, ρ_riml; cfvals = ϕᵢ_l, cvals = D_m_l, title)

    row += 1
    title = "vₘ (ϕᵢ = 1) with small Dₘ"
    make_plots(row, 1, F_rims, ρ_rims; cfvals = v_m_s, cvals = D_m_s, title)
    title = "vₘ (ϕᵢ = 1) with medium Dₘ"
    make_plots(row, 2, F_rimm, ρ_rimm; cfvals = v_m_m, cvals = D_m_m, title)
    title = "vₘ (ϕᵢ = 1) with large Dₘ"
    make_plots(row, 3, F_riml, ρ_riml; cfvals = v_m_l, cvals = D_m_l, title)

    row += 1
    title = "vₘ (using ϕᵢ) with small Dₘ"
    make_plots(row, 1, F_rims, ρ_rims; cfvals = v_m_ϕ_s, cvals = D_m_s, title)
    title = "vₘ (using ϕᵢ) with medium Dₘ"
    make_plots(row, 2, F_rimm, ρ_rimm; cfvals = v_m_ϕ_m, cvals = D_m_m, title)
    title = "vₘ (using ϕᵢ) with large Dₘ"
    make_plots(row, 3, F_riml, ρ_riml; cfvals = v_m_ϕ_l, cvals = D_m_l, title)

    axs = filter(ax -> ax isa Makie.Axis, fig.content)
    Makie.linkaxes!(axs...)

    Makie.resize_to_layout!(fig)
    Makie.save("MorrisonandMilbrandtFig2.svg", fig)
    fig
end
#! format: on

# Terminal Velocity figure
Makie.with_theme(figure_2, theme)
