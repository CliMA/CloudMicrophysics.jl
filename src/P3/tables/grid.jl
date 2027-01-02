"""
    rime_coordinate(F_rim)

Return the rime coordinate `w = 1 - √(1 - F_rim)` of the tables.

The coordinate spreads the rime mass fractions near one, where the ice properties change fastest
with `F_rim`. Its inverse is [`rime_mass_fraction_at`](@ref).
"""
@inline rime_coordinate(F_rim) = 1 - sqrt(1 - F_rim)

"""
    rime_mass_fraction_at(w)

Return the rime mass fraction `F_rim = w (2 - w)` at the rime coordinate `w`, below one.

It inverts [`rime_coordinate`](@ref), and returns the largest float below one at `w = 1`.
"""
@inline rime_mass_fraction_at(w) = min(w * (2 - w), prevfloat(one(w)))

"""
    P3TableGrid

The axes of each table group of the [`P3Tables`](@ref), with bounds derived from the parameters.

`groups` is a `NamedTuple` with a tuple of [`TableAxis`](@ref) objects for each table group, in
the float type of the parameters. A group whose point function evaluates every point of an axis
in one pass has that axis first. The coordinates are

- `logλ` [log(1/m)]: within [`integral_logλ_bounds`](@ref), and within [`logλ_bounds`](@ref) for
  the inverse slope table,
- `w`: the rime coordinate of [`rime_coordinate`](@ref), from 0 to 1,
- `ρ_rim` [kg/m³]: within [`rime_density_bounds`](@ref),
- `logρₐ` [log(kg/m³)]: within the log of `ρₐ_bounds`,
- `cloud_logm̄`, `rain_logm̄` [log(kg)]: within [`liquid_mass_bounds`](@ref),
- `logR`: the log of the ratio of the impact scale to the temperature below freezing, see
  [`rime_density_point`](@ref), from 6 below to 6 above the range from 1 to 12 of
  [`rime_density_at`](@ref),
- `logD` [log(m)] and `μ`: the ice diameters and shape parameters of the collision integrals, see
  `collision_diameter_bounds`,
- `number_logit`: the logit of the number fraction of the ice below a diameter, see
  `number_logit`, within the quantiles of [`liquid_ice_collision_quantile`](@ref).

A coordinate outside an axis reads the table at the nearest end of the axis.

# Construction

    P3TableGrid(mp; ρₐ_bounds = (0.005, 1.7), rime_table_densities = (; ρ_rim = 500, ρₐ = 0.6), points...)

# Arguments
- `mp`: [`CMP.Microphysics2MParams`](@ref) with P3 ice, whose cloud and rain categories set the limits of `cloud_logm̄` and `rain_logm̄`

# Keyword Arguments
- `ρₐ_bounds`: smallest and largest air density [kg/m³]
- `rime_table_densities`: rime density `ρ_rim` of the ice and air density `ρₐ` [kg/m³] of the rime density tables,
  which have no axis for these two
- `points`: numbers of points that replace those of the families of [`TABLE_POINTS`](@ref)

# Fields
$(FIELDS)
"""
struct P3TableGrid{G <: NamedTuple, R <: NamedTuple}
    "Axes of each table group"
    groups::G
    "Rime density `ρ_rim` and air density `ρₐ` [kg/m³] of the rime density tables"
    rime_table_densities::R
end

"""
    TABLE_POINTS

The default numbers of points of the axes of the [`P3TableGrid`](@ref), for each family of table groups.
"""
const TABLE_POINTS = (;
    slope = (; logλ = 128, w = 16, ρ_rim = 16),
    ice = (; logλ = 128, w = 33, ρ_rim = 12, logρₐ = 18),
    cloud_collision = (; logλ = 96, w = 17, ρ_rim = 8, logρₐ = 10, cloud_logm̄ = 24),
    rain_collision = (; logλ = 64, w = 33, ρ_rim = 12, logρₐ = 10, rain_logm̄ = 12),
    rime_density = (; logλ = 32, w = 9, cloud_logm̄ = 12, rain_logm̄ = 16, logR = 32),
    wet_set = (;
        logλ = 32,
        w = 9,
        ρ_rim = 4,
        logρₐ = 5,
        cloud_logm̄ = 8,
        rain_logm̄ = 8,
        logD = 96,
        number_logit = 25,
        μ = 64,
    ),
)

function P3TableGrid(
    mp::CMP.Microphysics2MParams;
    ρₐ_bounds = (0.005, 1.7), rime_table_densities = (; ρ_rim = 500, ρₐ = 0.6), points...,
)
    issubset(keys(points), keys(TABLE_POINTS)) ||
        throw(ArgumentError("the table families are $(keys(TABLE_POINTS)), got $(keys(points))"))
    (; slope, ice, cloud_collision, rain_collision, rime_density, wet_set) = merge(TABLE_POINTS, values(points))
    params = ice_parameters(mp).scheme
    FT = eltype(params)
    λ_bounds = integral_logλ_bounds(params)
    (; logD_bounds, μ_bounds) = collision_diameter_bounds(params, λ_bounds)
    p = liquid_ice_collision_quantile(FT)
    bounds = (;
        logλ = λ_bounds,
        w = (zero(FT), one(FT)),
        ρ_rim = rime_density_bounds(params),
        logρₐ = log.(FT.(ρₐ_bounds)),
        cloud_logm̄ = log.(liquid_mass_bounds(mp.cloud)),
        rain_logm̄ = log.(liquid_mass_bounds(mp.rain)),
        logR = (FT(-6), log(FT(12)) + 6),
        logD = logD_bounds,
        number_logit = (log(p) - log(1 - p), log(1 - p) - log(p)),
        μ = μ_bounds,
    )
    axes(family, names...) = map(name -> TableAxis(bounds[name]..., family[name]), names)
    ice_axes = (:logλ, :w, :ρ_rim, :logρₐ)
    particle_axes = (:logD, :w, :ρ_rim, :logρₐ)
    groups = (;
        slope = (TableAxis(logλ_bounds(params)..., slope.logλ), axes(slope, :w, :ρ_rim)...),
        ice = axes(ice, ice_axes...),
        cloud_collision = axes(cloud_collision, ice_axes..., :cloud_logm̄),
        rain_collision = axes(rain_collision, ice_axes..., :rain_logm̄),
        cloud_rime_density = axes(rime_density, :logR, :logλ, :w, :cloud_logm̄),
        rain_rime_density = axes(rime_density, :logR, :logλ, :w, :rain_logm̄),
        collision_bounds = axes(wet_set, :μ),
        cloud_collected = axes(wet_set, particle_axes..., :cloud_logm̄),
        rain_collected = axes(wet_set, particle_axes..., :rain_logm̄),
        capacity = axes(wet_set, particle_axes...),
        cloud_fraction = axes(wet_set, :number_logit, ice_axes..., :cloud_logm̄),
        rain_fraction = axes(wet_set, :number_logit, ice_axes..., :rain_logm̄),
        capacity_fraction = axes(wet_set, :number_logit, ice_axes...),
    )
    return P3TableGrid(groups, map(FT, rime_table_densities))
end


"""
    integral_logλ_bounds(params)

Return the smallest and largest `logλ` [log(1/m)] of a size distribution with a mean particle mass within the limits of [`bounded_ice_number`](@ref).

The largest is that of [`logλ_bounds`](@ref), and the smallest is the slope of unrimed ice of the
mean mass [`ice_mean_particle_mass_max`](@ref).
"""
function integral_logλ_bounds(params)
    unrimed = P3Particles(params, zero(params.ρ_i), params.ρ_i)
    largest = get_distribution_logλ(unrimed, ice_mean_particle_mass_max(params), one(params.ρ_i))
    return (largest, last(logλ_bounds(params)))
end

ice_parameters(mp::CMP.Microphysics2MParams) = ice_parameters(mp.ice)
ice_parameters(ice_params::CMP.P3IceParams) = ice_params
ice_parameters(::Nothing) = throw(ArgumentError("the P3 tables need parameters with P3 ice"))

"""
    collision_diameter_bounds(params, (logλ_lo, logλ_hi); n = 257)

Return the bounds of the ice diameters of the liquid-ice collisions over the slopes from `logλ_lo` to `logλ_hi`.

The collision integrals extend between the quantiles of [`liquid_ice_collision_quantile`](@ref)
of the size distribution, see [`integral_bounds`](@ref). The result is a `NamedTuple` of the
bounds of the log diameter `logD_bounds` [log(m)] and of the shape parameter `μ_bounds` over `n`
uniform values of `logλ`. A constant shape parameter gives the bounds `(μ, μ + 1)`.

# Arguments
- `params`: [`CMP.ParametersP3`](@ref)
- `(logλ_lo, logλ_hi)`: bounds of `logλ` [log(1/m)]
"""
function collision_diameter_bounds(params, (logλ_lo, logλ_hi); n = 257)
    logλs = range(logλ_lo, logλ_hi; length = n)
    μs = map(logλ -> get_μ(params.slope, logλ), logλs)
    logξ_lo = map(collision_logξ_lo, μs)
    logξ_hi = map(collision_logξ_hi, μs)
    μ_lo, μ_hi = extrema(μs)
    return (;
        logD_bounds = (minimum(logξ_lo .- logλs), maximum(logξ_hi .- logλs)),
        μ_bounds = μ_lo < μ_hi ? (μ_lo, μ_hi) : (μ_lo, μ_lo + 1),
    )
end

"""
    collision_logξ_lo(μ)
    collision_logξ_hi(μ)

Return the log of the lower or upper bound of the scaled diameter `ξ = D λ` of the liquid-ice collisions.

The bounds are the quantiles `p` and `1 - p` of the gamma distribution of shape `μ + 1`, with
`p` from [`liquid_ice_collision_quantile`](@ref), as in [`integral_bounds`](@ref).
"""
function collision_logξ_lo(μ)
    p = liquid_ice_collision_quantile(typeof(μ))
    return log(UT.gamma_inc_inv(μ + 1, p, 1 - p))
end
function collision_logξ_hi(μ)
    p = liquid_ice_collision_quantile(typeof(μ))
    return log(UT.gamma_inc_inv(μ + 1, 1 - p, p))
end

"""
    liquid_mass_bounds(category)

Return the smallest and largest mean particle mass [kg] of a liquid category that the tables support.

For a [`CMP.ParticleCategory`](@ref), these are the limits of the mean particle mass of its field `limits`.
Any other argument throws an `ArgumentError`.
"""
liquid_mass_bounds((; limits)::CMP.ParticleCategory) = (limits.m_min, limits.m_max)
liquid_mass_bounds(category) =
    throw(ArgumentError("the P3 tables do not support the liquid category $(nameof(typeof(category)))"))
