using Test

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.ThermodynamicsInterface as TDI

# Accuracy of the 1-moment substep (`BMT._substep_1m`) in a box: a step of width
# `Δt`, taken in `n` substeps, is compared with the same step taken in
# `BOX_N_REF` substeps. The error of a step is the largest species error at its
# end relative to the largest species change of the reference. The statistics
# over all states and step widths are pinned below for the two substep solvers,
# so that a change of a solver or of its limiters shows up as a change of these
# numbers.

"""
    box_states(FT, tps)

Initial states of the box test, with all four vapor-driven phase changes
enabled: the density `ρ` [kg/m³], the temperature `T` [K], the species `q`
[kg/kg] and the total water `q_tot` [kg/kg], which is the vapor content plus
the species.
"""
function box_states(FT, tps)
    q_sat_liq(T, ρ) = TDI.saturation_vapor_specific_content_over_liquid(tps, FT(T), FT(ρ))
    q_sat_ice(T, ρ) = TDI.saturation_vapor_specific_content_over_ice(tps, FT(T), FT(ρ))
    state(name, ρ, T, q_vap, q) =
        (; name, ρ = FT(ρ), T = FT(T), q = BMT.Condensates1M{FT}(q...), q_tot = FT(q_vap + sum(q)))
    return (
        # (q_lcl, q_icl, q_rai, q_sno)
        state("warm rain: autoconversion and accretion", 1.0, 288, q_sat_liq(288, 1.0), (1e-3, 0, 2e-4, 0)),
        state("rain evaporating at 70% relative humidity", 1.1, 290, 0.7 * q_sat_liq(290, 1.1), (0, 0, 5e-4, 0)),
        state("condensation onset at 2% supersaturation", 1.0, 285, 1.02 * q_sat_liq(285, 1.0), (0, 0, 0, 0)),
        state("mixed phase: vapor transfer to ice and riming", 0.8, 258, q_sat_liq(258, 0.8), (5e-4, 1e-4, 0, 2e-4)),
        state("melting snow at 275 K", 1.1, 275, 0.9 * q_sat_liq(275, 1.1), (0, 0, 1e-4, 1e-3)),
        state("ice cloud with snow, 5% supersaturation", 0.5, 240, 1.05 * q_sat_ice(240, 0.5), (0, 2e-4, 0, 1e-4)),
        state("all four species at 265 K", 0.9, 265, q_sat_liq(265, 0.9), (8e-4, 2e-4, 3e-4, 5e-4)),
    )
end

const BOX_STEP_WIDTHS = (10, 30, 60, 120, 300, 600)  # Δt [s]
const BOX_SUBSTEPS = 1:8
const BOX_N_REF = 20_000

"""
    box_step(mp, tps, state, Δt, n)

The species after a step of width `Δt` from `state`, taken in `n` substeps of
`BMT._substep_1m`, which also updates the temperature.
"""
function box_step(mp, tps, (; ρ, T, q, q_tot), Δt, n)
    Δt_sub = oftype(T, Δt) / n
    for _ in 1:n
        (; q, T) = BMT._substep_1m(mp, tps, ρ, T, zero(T), q_tot, q, Δt_sub)
    end
    return q
end

"""
    box_error(q, q_ref, q₀)

Largest species error of `q` against the reference `q_ref`, relative to the
largest species change of the reference from the initial state `q₀`.
"""
box_error(q, q_ref, q₀) = maximum(abs, q - q_ref) / max(maximum(abs, q_ref - q₀), 1e-9)

"""
    box_errors(FT, mp, references)

Errors of the steps with `n in BOX_SUBSTEPS` substeps in the float type `FT`,
one row per state and step width and one column per `n`, against the
`references` from [`box_references`](@ref).
"""
function box_errors(FT, mp, references)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    states = box_states(FT, tps)
    errors = zeros(length(states) * length(BOX_STEP_WIDTHS), length(BOX_SUBSTEPS))
    for (i, state) in enumerate(states), (j, Δt) in enumerate(BOX_STEP_WIDTHS)
        row = (i - 1) * length(BOX_STEP_WIDTHS) + j
        (; q₀, q_ref) = references[row]
        for (col, n) in enumerate(BOX_SUBSTEPS)
            errors[row, col] = box_error(Float64.(box_step(mp, tps, state, Δt, n)), q_ref, q₀)
        end
    end
    return errors
end

"""
    box_references(mp)

Reference solutions in `Float64` for every state and step width, in the order
of the rows of [`box_errors`](@ref): the initial species `q₀`, the species
`q_ref` after `BOX_N_REF` substeps, and those after half and a quarter as many
substeps (`q_half`, `q_quarter`), which measure the error of the reference.
"""
function box_references(mp)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(Float64)
    return [
        (;
            q₀ = state.q,
            q_ref = box_step(mp, tps, state, Δt, BOX_N_REF),
            q_half = box_step(mp, tps, state, Δt, BOX_N_REF ÷ 2),
            q_quarter = box_step(mp, tps, state, Δt, BOX_N_REF ÷ 4),
        ) for state in box_states(Float64, tps) for Δt in BOX_STEP_WIDTHS
    ]
end

box_mean(x) = sum(x) / length(x)
box_median(x) = (y = sort(x); n = length(y); isodd(n) ? y[(n + 1) ÷ 2] : (y[n ÷ 2] + y[n ÷ 2 + 1]) / 2)

# statistics of the errors over the states and step widths, per number of substeps
box_statistics(errors) = (;
    median = map(box_median, eachcol(errors)),
    mean = map(box_mean, eachcol(errors)),
    max = map(maximum, eachcol(errors)),
)

# Statistics of the error over the 7 states and 6 step widths, per number of
# substeps `n`, measured with this file in `Float64` for the default
# `Microphysics1MParams` (ClimaParams 1.3.14) and its two substep solvers. The
# limiters are active in both. The test allows 10% above these values.
const BOX_ERRORS = (;
    backward_euler = (;
        #          n = 1      2      3      4      5      6      7      8
        median = (0.0961, 0.0508, 0.0316, 0.0255, 0.0204, 0.0170, 0.0146, 0.0127),
        mean = (0.1190, 0.0642, 0.0446, 0.0339, 0.0276, 0.0234, 0.0204, 0.0179),
        max = (0.4389, 0.2706, 0.1941, 0.1530, 0.1264, 0.1078, 0.0939, 0.0832),
    ),
    exponential = (;
        median = (0.0547, 0.0157, 0.0090, 0.0053, 0.0038, 0.0036, 0.0034, 0.0030),
        mean = (0.0814, 0.0330, 0.0226, 0.0170, 0.0135, 0.0113, 0.0098, 0.0085),
        max = (0.3100, 0.1699, 0.1160, 0.0880, 0.0709, 0.0593, 0.0510, 0.0447),
    ),
)
const BOX_ERROR_MARGIN = 1.1
const BOX_SOLVERS = (; backward_euler = CMP.BackwardEulerSubstep(), exponential = CMP.ExponentialSubstep())

@testset "1M substep accuracy in a box" begin
    stats = Dict{Symbol, Any}()
    references = Dict{Symbol, Any}()
    for (solver_name, substep_solver) in pairs(BOX_SOLVERS)
        @testset "$solver_name" begin
            mp = CMP.Microphysics1MParams(Float64; substep_solver)
            refs = references[solver_name] = box_references(mp)

            @testset "the reference converges at first order" begin
                # The error of n substeps is C/n, so the solutions with N/2 and N/4
                # substeps differ from the one with N substeps by C/N and 3C/N.
                ref_errors = [box_error(r.q_half, r.q_ref, r.q₀) for r in refs]
                @test maximum(ref_errors) < 1e-4  # measured 3.7e-5 and 1.8e-5
                ratios = [box_error(r.q_quarter, r.q_ref, r.q₀) / box_error(r.q_half, r.q_ref, r.q₀) for r in refs]
                @test all(r -> 2.8 < r < 3.2, ratios)  # measured 2.99 to 3.10
            end

            st = stats[solver_name] = box_statistics(box_errors(Float64, mp, refs))

            @testset "the error decays at first order in the number of substeps" begin
                for statistic in st
                    @test issorted(statistic; rev = true)
                end
                # least-squares slope of log(mean error) against log(n)
                x = log.(BOX_SUBSTEPS) .- box_mean(log.(BOX_SUBSTEPS))
                slope = sum(x .* log.(st.mean)) / sum(abs2, x)
                @test -1.15 < slope < -0.85  # measured -0.92 and -1.08
            end

            @testset "error statistics" begin
                for name in keys(st), (col, n) in enumerate(BOX_SUBSTEPS)
                    @test st[name][col] <= BOX_ERROR_MARGIN * BOX_ERRORS[solver_name][name][col]
                end
            end

            @testset "Float32" begin
                # Float32 steps against the Float64 references: the statistics are those
                # of Float64 to within the margin.
                mp32 = CMP.Microphysics1MParams(Float32; substep_solver)
                stats32 = box_statistics(box_errors(Float32, mp32, refs))
                for name in keys(stats32), (col, n) in enumerate(BOX_SUBSTEPS)
                    @test stats32[name][col] <= BOX_ERROR_MARGIN * BOX_ERRORS[solver_name][name][col]
                end
            end
        end
    end

    @testset "the two solvers converge to the same solution" begin
        differences = [
            box_error(e.q_ref, b.q_ref, b.q₀) for (e, b) in zip(references[:exponential], references[:backward_euler])
        ]
        @test maximum(differences) < 1e-4  # measured 2.1e-5
    end

    @testset "the exponential substep has the smaller errors" begin
        (be, ex) = (stats[:backward_euler], stats[:exponential])
        for name in keys(be)
            # at an equal number of substeps
            @test all(ex[name] .< be[name])
            # two exponential substeps against three backward Euler substeps
            @test ex[name][2] < be[name][3]
        end
        # median over the states and step widths: 0.009 against 0.032 at three substeps
        @test ex.median[3] < 0.4 * be.median[3]
    end
end
nothing
