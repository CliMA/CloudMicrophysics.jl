using Test: @testset, @test, @test_logs, @test_throws, @inferred
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.LookupTables as LT
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Common as CO
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Utilities as UT
import ClimaParams as CP
import ForwardDiff as FD
import BenchmarkTools as BT
import Adapt
import Random

# Adaptor that wraps every array in a view, for the Adapt path of the tables
struct ViewAdaptor end
Adapt.adapt_storage(::ViewAdaptor, a::Array) = view(a, axes(a)...)

# Point counts of the axes for the tests, coarser than the default grid
const TEST_ICE_AXES = (; ice_mass = 81, w = 17, ρ_rim = 9, root_ρₐ = 6)
const TEST_GRID = (;
    ice = TEST_ICE_AXES,
    cloud_collision = (; ice_mass = 49, w = 9, ρ_rim = 4, root_ρₐ = 5, cloud_logm̄ = 10),
    rain_collision = (; ice_mass = 49, w = 9, ρ_rim = 4, root_ρₐ = 5, rain_logm̄ = 9),
    rime_density = (; ice_mass = 17, w = 4, cloud_logm̄ = 5, rain_logm̄ = 6, logR = 24),
)

# The coarsest grid, for tests of the construction
const TINY_GRID = (;
    ice = (; ice_mass = 17, w = 5, ρ_rim = 3, root_ρₐ = 3),
    cloud_collision = (; ice_mass = 9, w = 3, ρ_rim = 2, root_ρₐ = 2, cloud_logm̄ = 4),
    rain_collision = (; ice_mass = 9, w = 3, ρ_rim = 2, root_ρₐ = 2, rain_logm̄ = 3),
    rime_density = (; ice_mass = 9, w = 2, cloud_logm̄ = 3, rain_logm̄ = 2, logR = 8),
)

# A terminal velocity that throws when evaluated, so a test detects any quadrature node
struct ThrowingVelocity{FT}
    cutoff::FT
end
CO.particle_terminal_velocity(::ThrowingVelocity, ρₐ, ρ_i) = D -> error("a quadrature node was evaluated")
CO.particle_terminal_velocity(::ThrowingVelocity, ρₐ) = D -> error("a quadrature node was evaluated")

# `n` seeded states `(log m̄, F_rim, ρ_rim)` between the grid points:
# - a fifth unrimed,
# - a fifth with `F_rim` log-uniform in [1e-8, 1e-2],
# - two fifths with `F_rim` uniform in [0.01, 0.9],
# - a fifth with `1 - F_rim` log-uniform in [1e-3, 1e-1].
function sample_ice_states(ice, n)
    rng = Random.Xoshiro(1)
    logm̄_lo, logm̄_hi = log(ice.limits.m_min), log(ice.limits.m_max)
    ρ_rim_lo, ρ_rim_hi = P3.rime_density_bounds(ice.particle)
    return map(1:n) do i
        logm̄ = logm̄_lo + (logm̄_hi - logm̄_lo) * rand(rng)
        ρ_rim = ρ_rim_lo + (ρ_rim_hi - ρ_rim_lo) * rand(rng)
        F_rim =
            i % 5 == 0 ? 0.0 :
            i % 5 == 1 ? exp10(-8 + 6 * rand(rng)) :
            i % 5 == 4 ? 1 - exp10(-1 - 2 * rand(rng)) : 0.01 + 0.89 * rand(rng)
        (logm̄, F_rim, ρ_rim)
    end
end

# The states of `sample_ice_states` with seeded air densities, log-uniform in [0.005, 1.7] kg/m³
function sample_ice_states_in_air(ice, n)
    rng = Random.Xoshiro(2)
    return [(s..., exp(log(0.005) + log(1.7 / 0.005) * rand(rng))) for s in sample_ice_states(ice, n)]
end

# The default ice category in `Float64`, whose limits set the range of the sampled states
default_ice() = CMP.Microphysics2MParams(CP.create_toml_dict(Float64); with_ice = true).ice

# Size distribution of the category `ice`, with the `rule` for its integrals, a quadrature rule or tables
ice_distribution(ice, rule, L, N, L_rim, B_rim) = SD.SizeDistribution(ice, (; L, N, L_rim, B_rim), rule)

# The category `ice` with another terminal velocity law
function with_terminal_velocity((; particle, shape, limits), terminal_velocity)
    (; mass, area, ρ_i, ρ_rim_min, D_th, aspect_ratio) = particle
    law = CMP.IceParticleLaw(; mass, area, ρ_i, ρ_rim_min, D_th, aspect_ratio, terminal_velocity)
    return CMP.ParticleCategory(law, shape, limits)
end

# The ice integrals of a state under the integration `rule`, at 2 °C for the melting
function ice_integrals(mp, rule, (logm̄, F_rim, ρ_rim, ρₐ), aps, tps)
    FT = eltype(mp)
    N_ice = FT(1e4)
    L_ice = FT(exp(logm̄)) * N_ice
    L_rim = FT(F_rim) * L_ice
    d = ice_distribution(mp.ice, rule, L_ice, N_ice, L_rim, L_rim / FT(ρ_rim))
    (; ice_ventilation) = mp.processes
    ρₐ = FT(ρₐ)
    (; v_n, v_m) = P3.ice_terminal_velocities(d, ρₐ, rule)
    return (;
        ventilation = P3.ice_ventilation_integral(ice_ventilation, d, aps, ρₐ, rule),
        self_collection = P3.ice_self_collection(d, ρₐ, rule).∂ₜN_ice,
        v_n,
        v_m,
        melt = P3.ice_melt(ice_ventilation, d, aps, tps, ρₐ, FT(275.15), rule).∂ₜL_ice,
    )
end

# The derivatives of the outputs of `f` with respect to the logarithms of `x`, from central differences
function central_differences(f, x; h = oftype(first(x), 0.01))
    columns = map(eachindex(x)) do i
        shifted(s) = f([j == i ? x[j] * exp(s) : x[j] for j in eachindex(x)])
        (shifted(h) .- shifted(-h)) ./ 2h
    end
    return reduce(hcat, columns)
end

# The median, 99th percentile and maximum of `errors`
function quantiles(errors)
    e = sort(collect(errors))
    return (; median = e[cld(length(e), 2)], p99 = e[ceil(Int, 0.99 * length(e))], max = e[end])
end

# The quantiles of the relative errors of `tabulated` against the nonzero values of `reference`,
# and the number of states where only one of the two is zero
function error_quantiles(reference, tabulated)
    nonzero = [(r, t) for (r, t) in zip(reference, tabulated) if r != 0]
    mismatch = count(((r, t),) -> iszero(r) != iszero(t), zip(reference, tabulated))
    return (; quantiles(abs(t / r - 1) for (r, t) in nonzero)..., mismatch)
end

# The quantiles of the relative errors of the ice integrals of `tables` against the quadrature of `mp`,
# on `n_states` seeded states and on states in dense and in thin air
function ice_error_quantiles(mp, tables, n_states)
    FT = eltype(mp)
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    states = sample_ice_states_in_air(default_ice(), n_states)
    # Dense cold surface air and thin air above 20 km
    states = [states; [(s[1:3]..., ρₐ) for s in states[1:10] for ρₐ in (0.02, 1.5)]]
    reference = [ice_integrals(mp, mp.integration, s, aps, tps) for s in states]
    tabulated = [ice_integrals(mp, tables, s, aps, tps) for s in states]
    names = keys(first(reference))
    integrals = map(name -> error_quantiles(getproperty.(reference, name), getproperty.(tabulated, name)), names)
    return NamedTuple{names}(integrals)
end

function test_ice_table_accuracy(mp, tables; n_states, median, p99)
    q = ice_error_quantiles(mp, tables, n_states)
    for name in keys(q)
        @test q[name].median < median
        @test q[name].p99 < p99
        @test q[name].mismatch == 0
    end
end

# Seeded liquid-ice collision states between the grid points: the ice states of
# `sample_ice_states_in_air`, cloud and rain contents and numbers, and temperatures from 235 to
# 278 K
function sample_collision_states(ice, n)
    rng = Random.Xoshiro(3)
    return map(sample_ice_states_in_air(ice, n)) do (logm̄, F_rim, ρ_rim, ρₐ)
        N_ice = exp10(2 + 4 * rand(rng))
        m̄_c = exp(log(5e-15) + log(5e4) * rand(rng))
        N_c = exp10(7 + 2 * rand(rng))
        (;
            L_ice = exp(logm̄) * N_ice, N_ice, F_rim, ρ_rim, ρₐ,
            L_c = m̄_c * N_c, N_c, L_r = exp10(-6 + 3 * rand(rng)), N_r = exp10(2 + 4 * rand(rng)),
            T = 235 + 43 * rand(rng),
        )
    end
end

# The bulk tendencies of the collisions from the moments of the ice, `(L, N, L_rim, B_rim)`, and of the liquid,
# `(L_c, N_c, L_r, N_r)`
function collision_sources(mp, rule, aps, tps, moments, liquid, ρₐ, T)
    d_c = SD.SizeDistribution(mp.cloud, (; L = liquid[1], N = liquid[2]))
    d_r = SD.SizeDistribution(mp.rain, (; L = liquid[3], N = liquid[4]))
    d_i = ice_distribution(mp.ice, rule, moments...)
    return P3.bulk_liquid_ice_collision_sources(mp.processes, d_c, d_r, d_i, aps, tps, ρₐ, T, rule)
end

# The collected cloud and rain and the bulk tendencies of a state `s` of `sample_collision_states`,
# with the integrals evaluated by `rule`
function collision_rates(mp, rule, s)
    FT = eltype(mp)
    (; L_ice, N_ice, F_rim, ρ_rim, ρₐ, L_c, N_c, L_r, N_r, T) = s
    B_rim = F_rim * L_ice / ρ_rim
    d_i = ice_distribution(mp.ice, rule, L_ice, N_ice, F_rim * L_ice, B_rim)
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    d_c = SD.SizeDistribution(mp.cloud, (; L = L_c, N = N_c))
    d_r = SD.SizeDistribution(mp.rain, (; L = L_r, N = N_r))
    collected = P3.collected_liquid(mp.processes.liquid_ice_collisions, d_c, d_r, d_i, ρₐ, T, rule)
    sources = P3.bulk_liquid_ice_collision_sources(mp.processes, d_c, d_r, d_i, aps, tps, ρₐ, T, rule)
    return (; collected, sources)
end

# The fractions of the collected cloud and rain that freeze, from the rates of `collision_rates`
frozen_fractions((; collected, sources)) = (;
    cloud = UT.guarded_quotient(sources.∂ₜB_rim_riming_c, collected.cloud.∂ₜB_col),
    rain = UT.guarded_quotient(sources.∂ₜB_rim_riming_r, collected.rain.∂ₜB_col),
)

# The quantiles of the errors of the collision rates of `tables` against the quadrature of `mp`.
# The errors are relative, except those of the frozen fractions, which are absolute.
function collision_error_quantiles(mp, tables, n_states)
    states = map(s -> map(eltype(mp), s), sample_collision_states(default_ice(), n_states))
    reference = [collision_rates(mp, mp.integration, s) for s in states]
    tabulated = [collision_rates(mp, tables, s) for s in states]
    relative(f) = error_quantiles(map(f, reference), map(f, tabulated))
    absolute(f) = quantiles(abs(f(t) - f(r)) for (r, t) in zip(reference, tabulated))
    return (;
        cloud_mass = relative(x -> x.collected.cloud.∂ₜL_col),
        rain_mass = relative(x -> x.collected.rain.∂ₜL_col),
        cloud_number = relative(x -> x.collected.cloud.∂ₜN_col),
        rain_number = relative(x -> x.collected.rain.∂ₜN_col),
        cloud_rime_volume = relative(x -> x.collected.cloud.∂ₜB_col),
        rain_rime_volume = relative(x -> x.collected.rain.∂ₜB_col),
        cloud_frozen_fraction = absolute(x -> frozen_fractions(x).cloud),
        rain_frozen_fraction = absolute(x -> frozen_fractions(x).rain),
        ice_mass_tendency = relative(x -> x.sources.∂ₜL_ice),
        rime_mass_tendency = relative(x -> x.sources.∂ₜL_rim),
        rime_volume_tendency = relative(x -> x.sources.∂ₜB_rim),
    )
end
