import ClimaParams as CP
import CloudMicrophysics
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.MicrophysicsSolvers as MS
using CairoMakie

function _term_species_tendency(t::MS.Transfer{Donor, Receiver}, ::Type{Q}) where {Donor, Receiver, Q}
    dq = Base.setindex(zero(Q), -t.S, Donor)
    return Base.setindex(dq, dq[Receiver] + t.S, Receiver)
end
_term_species_tendency(t::Union{MS.VaporExchange{C}, MS.VaporRelaxation{C}}, ::Type{Q}) where {C, Q} =
    Base.setindex(zero(Q), t.S, C)

function _explicit_1m_rates(::MS.Microphysics1Moment, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    FT = typeof(q_tot)
    state = MS._source_state(mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    terms = MS._foldl_source_terms(merge, (;), mp, tps, state, MS._vapor_source_terms(mp, tps, state))
    return sum(t -> _term_species_tendency(t, MS.Condensates1M{FT}), values(terms))
end

"""
Integrate the nonlinear 1-moment microphysics system with explicit Euler steps of width `dt`.
"""
function integrate_explicit_euler(
    cm::MS.Microphysics1Moment,
    mp::CMP.Microphysics1MParams,
    tps,
    ρ,
    T0,
    w,
    q_tot,
    q_lcl0,
    q_icl0,
    q_rai0,
    q_sno0,
    t_end;
    dt = 0.1,
)
    FT = typeof(q_tot)
    nsteps = Int(round(t_end / dt))
    times = collect(FT, range(zero(FT), step = FT(dt), length = nsteps + 1))

    q_lcl = similar(times)
    q_icl = similar(times)
    q_rai = similar(times)
    q_sno = similar(times)
    T = similar(times)

    q_lcl[1] = q_lcl0
    q_icl[1] = q_icl0
    q_rai[1] = q_rai0
    q_sno[1] = q_sno0
    T[1] = T0

    for i in 1:nsteps
        dq_dt = _explicit_1m_rates(
            cm,
            mp,
            tps,
            ρ,
            T[i],
            w,
            q_tot,
            q_lcl[i],
            q_icl[i],
            q_rai[i],
            q_sno[i],
        )

        q_lcl[i + 1] = q_lcl[i] + FT(dt) * dq_dt.q_lcl
        q_icl[i + 1] = q_icl[i] + FT(dt) * dq_dt.q_icl
        q_rai[i + 1] = q_rai[i] + FT(dt) * dq_dt.q_rai
        q_sno[i + 1] = q_sno[i] + FT(dt) * dq_dt.q_sno

        heating = MS.PhaseChangeHeating(
            MS.FixedDensityEnergy(),
            tps,
            T[i],
            q_tot,
            q_lcl[i] + q_rai[i],
            q_icl[i] + q_sno[i],
        )
        T[i + 1] = T[i] + MS.phase_change_ΔT(heating, FT(dt) * dq_dt)
    end

    return (; times, q_lcl, q_icl, q_rai, q_sno, T)
end

"""
Integrate the 1-moment system over `t_end` using `nsteps` calls to `MS.coupled_step`
of width `Δt = t_end / nsteps`, updating `T` between steps.
"""
function integrate_coupled_step(
    cm::MS.Microphysics1Moment,
    mp::CMP.Microphysics1MParams,
    tps,
    ρ,
    T0,
    w,
    q_tot,
    q_lcl0,
    q_icl0,
    q_rai0,
    q_sno0,
    t_end;
    nsteps = 1,
)
    FT = typeof(q_tot)
    times = collect(FT, range(zero(FT), stop = FT(t_end), length = nsteps + 1))

    q_lcl = similar(times)
    q_icl = similar(times)
    q_rai = similar(times)
    q_sno = similar(times)
    T = similar(times)

    q_lcl[1] = q_lcl0
    q_icl[1] = q_icl0
    q_rai[1] = q_rai0
    q_sno[1] = q_sno0
    T[1] = T0

    Δt = FT(t_end) / FT(nsteps)

    for i in 1:nsteps
        q_in = MS.Condensates1M(q_lcl[i], q_icl[i], q_rai[i], q_sno[i])
        step = MS.coupled_step(
            cm,
            MS.FixedDensityEnergy(),
            mp,
            tps,
            ρ,
            T[i],
            w,
            q_tot,
            q_in,
            zero(q_in),
            zero(q_in),
            Δt,
        )

        q_lcl[i + 1] = step.q_new.q_lcl
        q_icl[i + 1] = step.q_new.q_icl
        q_rai[i + 1] = step.q_new.q_rai
        q_sno[i + 1] = step.q_new.q_sno
        T[i + 1] = T[i] + step.ΔT
    end

    return (; times, q_lcl, q_icl, q_rai, q_sno, T)
end

"""
Plot the finely resolved nonlinear reference trajectory alongside `MS.coupled_step`
trajectories for `N` steps over `t_end` and explicit Euler integrations (`N = 1` and `N = 10`).
"""
function plot_microphysics_solvers_convergence(;
    FT = Float64,
    t_end = 60.0,
    dt_ref = 0.1,
    step_counts = [1, 2, 5, 10],
)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    # Disable the optional max_latent_heating_rate cap so coupled_step and the explicit
    # reference integrate the same unthrottled system.
    mp = CMP.Microphysics1MParams(
        CP.create_toml_dict(
            FT;
            override_file = Dict(
                "microphysics_max_latent_heating_rate" => Dict("value" => Inf, "type" => "float"),
            ),
        ),
    )
    cm = MS.Microphysics1Moment()

    ρ = FT(1.0)
    T0 = TDI.T_freeze(tps) + FT(5.0)
    q_lcl0 = FT(1e-3)
    q_icl0 = FT(5e-4)
    q_rai0 = FT(1e-3)
    q_sno0 = FT(5e-4)
    q_vap0 = FT(0.01)
    q_tot = q_vap0 + q_lcl0 + q_icl0 + q_rai0 + q_sno0

    ref = integrate_explicit_euler(
        cm, mp, tps, ρ, T0, FT(0), q_tot, q_lcl0, q_icl0, q_rai0, q_sno0, FT(t_end);
        dt = FT(dt_ref),
    )

    explicit_one = integrate_explicit_euler(
        cm, mp, tps, ρ, T0, FT(0), q_tot, q_lcl0, q_icl0, q_rai0, q_sno0, FT(t_end);
        dt = FT(t_end),
    )

    n_exp = step_counts[end]
    explicit_multi = integrate_explicit_euler(
        cm, mp, tps, ρ, T0, FT(0), q_tot, q_lcl0, q_icl0, q_rai0, q_sno0, FT(t_end);
        dt = FT(t_end / n_exp),
    )

    runs = Dict{Int, Any}()
    for n in step_counts
        runs[n] = integrate_coupled_step(
            cm, mp, tps, ρ, T0, FT(0), q_tot, q_lcl0, q_icl0, q_rai0, q_sno0, FT(t_end);
            nsteps = n,
        )
    end

    fig = Figure(size = (1100, 800))

    ax1 = Axis(fig[1, 1], title = "Cloud liquid", xlabel = "time [s]", ylabel = "q_lcl [g/kg]")
    ax2 = Axis(fig[1, 2], title = "Cloud ice", xlabel = "time [s]", ylabel = "q_icl [g/kg]")
    ax3 = Axis(fig[2, 1], title = "Rain", xlabel = "time [s]", ylabel = "q_rai [g/kg]")
    ax4 = Axis(fig[2, 2], title = "Snow", xlabel = "time [s]", ylabel = "q_sno [g/kg]")

    lines!(ax1, ref.times, ref.q_lcl * 1e3, linewidth = 3, label = "nonlinear reference (dt = $dt_ref s)")
    lines!(ax2, ref.times, ref.q_icl * 1e3, linewidth = 3)
    lines!(ax3, ref.times, ref.q_rai * 1e3, linewidth = 3)
    lines!(ax4, ref.times, ref.q_sno * 1e3, linewidth = 3)

    lines!(
        ax1,
        explicit_one.times,
        explicit_one.q_lcl * 1e3,
        linestyle = :dash,
        linewidth = 2,
        label = "explicit Euler, N = 1",
    )
    lines!(ax2, explicit_one.times, explicit_one.q_icl * 1e3, linestyle = :dash, linewidth = 2)
    lines!(ax3, explicit_one.times, explicit_one.q_rai * 1e3, linestyle = :dash, linewidth = 2)
    lines!(ax4, explicit_one.times, explicit_one.q_sno * 1e3, linestyle = :dash, linewidth = 2)

    lines!(
        ax1,
        explicit_multi.times,
        explicit_multi.q_lcl * 1e3,
        linestyle = :dashdot,
        linewidth = 2,
        label = "explicit Euler, N = $n_exp",
    )
    lines!(ax2, explicit_multi.times, explicit_multi.q_icl * 1e3, linestyle = :dashdot, linewidth = 2)
    lines!(ax3, explicit_multi.times, explicit_multi.q_rai * 1e3, linestyle = :dashdot, linewidth = 2)
    lines!(ax4, explicit_multi.times, explicit_multi.q_sno * 1e3, linestyle = :dashdot, linewidth = 2)

    q_lcl_max = maximum(ref.q_lcl)
    q_icl_max = maximum(ref.q_icl)
    q_rai_max = maximum(ref.q_rai)
    q_sno_max = maximum(ref.q_sno)
    for n in step_counts
        sol = runs[n]
        label = "coupled_step, N = $n"
        l1 = lines!(ax1, sol.times, sol.q_lcl * 1e3, label = label)
        l2 = lines!(ax2, sol.times, sol.q_icl * 1e3, label = label)
        l3 = lines!(ax3, sol.times, sol.q_rai * 1e3, label = label)
        l4 = lines!(ax4, sol.times, sol.q_sno * 1e3, label = label)
        scatter!(ax1, sol.times, sol.q_lcl * 1e3, color = l1.color, markersize = 10)
        scatter!(ax2, sol.times, sol.q_icl * 1e3, color = l2.color, markersize = 10)
        scatter!(ax3, sol.times, sol.q_rai * 1e3, color = l3.color, markersize = 10)
        scatter!(ax4, sol.times, sol.q_sno * 1e3, color = l4.color, markersize = 10)
        q_lcl_max = max(q_lcl_max, maximum(sol.q_lcl))
        q_icl_max = max(q_icl_max, maximum(sol.q_icl))
        q_rai_max = max(q_rai_max, maximum(sol.q_rai))
        q_sno_max = max(q_sno_max, maximum(sol.q_sno))
    end

    ylims!(ax1, FT(-1e-2), 1.2 * q_lcl_max * 1e3)
    ylims!(ax2, FT(-1e-2), 1.2 * q_icl_max * 1e3)
    ylims!(ax3, FT(-1e-2), 1.2 * q_rai_max * 1e3)
    ylims!(ax4, FT(-1e-2), 1.2 * q_sno_max * 1e3)
    for ax in (ax1, ax2, ax3, ax4)
        ax.xgridvisible = true
        ax.ygridvisible = true
        ax.leftspinevisible = true
        ax.rightspinevisible = true
        ax.topspinevisible = true
        ax.bottomspinevisible = true
    end
    axislegend(ax1, position = :rb, framevisible = false)
    rowgap!(fig.layout, 10)
    colgap!(fig.layout, 10)

    return fig
end

colors = Makie.wong_colors()[[1, 2, 7, 3, 4, 5, 6]]
fig = with_theme(palette = (color = colors,)) do
    plot_microphysics_solvers_convergence(
        FT = Float64,
        t_end = 60.0,
        dt_ref = 0.1,
        step_counts = [1, 2, 5, 10],
    )
end
save("microphysics_solvers_convergence.svg", fig)
