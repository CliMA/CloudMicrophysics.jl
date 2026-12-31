"""
    rime_coordinate(F_rim)

Return the rime coordinate `w = 1 - √(1 - F_rim)` of the tables.

The coordinate spreads the rime mass fractions near one, where the ice properties change fastest
with `F_rim`. Its inverse is `rime_mass_fraction_at`.
"""
@inline rime_coordinate(F_rim) = 1 - sqrt(1 - F_rim)

"""
    rime_mass_fraction_at(w)

Return the rime mass fraction `F_rim = w (2 - w)` at the rime coordinate `w`, below one.

It inverts [`rime_coordinate`](@ref), and returns the largest float below one at `w = 1`.
"""
@inline rime_mass_fraction_at(w) = min(w * (2 - w), prevfloat(one(w)))

"""
    piecewise_linear(x, xs, ys)

Return the piecewise linear function through the four points `(xs[i], ys[i])` at `x`, constant outside them.

`xs` and `ys` are increasing, so exchanging them gives the inverse function.
"""
@inline function piecewise_linear(x, xs::NTuple{4, Any}, ys::NTuple{4, Any})
    (x, xs...) = promote(x, xs...)
    ys = promote(ys...)
    (first_segment, second_segment) = (x < xs[2], x < xs[3])
    # The end `i` of the segment that contains `x`
    @inline limit(t, i) = ifelse(first_segment, t[i], ifelse(second_segment, t[i + 1], t[i + 2]))
    (x₁, x₂, y₁, y₂) = (limit(xs, 1), limit(xs, 2), limit(ys, 1), limit(ys, 2))
    return y₁ + (y₂ - y₁) * clamp((x - x₁) / (x₂ - x₁), 0, 1)
end

"""
    ice_mass_breaks(FT)

Return the values of the coordinate of [`ice_mass_coordinate`](@ref) at the limits of its three segments.

They are multiples of 1/8, so they are points of an axis of `8k + 1` points.
"""
@inline ice_mass_breaks(::Type{FT}) where {FT} = (FT(0), FT(3 // 8), FT(5 // 8), FT(1))

"""
    IceMassRange{FT}

The constants of [`ice_mass_coordinate`](@ref), from `ice_mass_range`.

# Fields
$(FIELDS)
"""
@params struct IceMassRange{FT}
    "Log of the smallest mean particle mass of the ice category [log(kg)]"
    lo::FT
    "Log of the largest mean particle mass of the ice category [log(kg)]"
    hi::FT
    "Log mean particle mass of unrimed ice at the slope of `transition_logλ` [log(kg)], in the middle segment"
    unrimed::FT
    "Increase of this log mass with the rime, per unit of `F_rim * ρ_rim` [m³/kg], exact for `F_rim = 1` and the largest `ρ_rim`"
    rime_shift::FT
end

"""
    ice_mass_range(category)

Return the `IceMassRange` of an ice category.
"""
function ice_mass_range(category)
    (; particle, shape, limits) = category
    (lo, hi) = log.((limits.m_min, limits.m_max))
    ρ_rim = last(rime_density_bounds(particle))
    logλ = transition_logλ(shape.μ_law, category)
    # The limits of the middle segment stay between `lo` and `hi`
    function transition_logm̄(F_rim)
        regimes = size_regimes(IceParticle(particle, F_rim, ρ_rim))
        return clamp(logLdivN(regimes, logλ, shape.μ_law), lo + 1, hi - 1)
    end
    unrimed = transition_logm̄(zero(ρ_rim))
    rimed = transition_logm̄(prevfloat(one(ρ_rim)))
    return IceMassRange(; lo, hi, unrimed, rime_shift = (rimed - unrimed) / ρ_rim)
end

"""
    transition_logλ(μ_law, category)

Return the log slope [log(1/m)] at which the slope law `μ_law` gives half of its largest shape parameter.

For a constant shape parameter, the result is the middle of [`logλ_bounds`](@ref).
"""
transition_logλ((; a, b, c, μ_max)::Union{CMP.SlopePowerLaw, CMP.SmoothSlopePowerLaw}, category) =
    log((μ_max / 2 + c) / a) / b
transition_logλ(::CMP.SlopeConstant, category) = sum(logλ_bounds(category)) / 2

# The log mean masses at the limits of the segments of `ice_mass_coordinate`.
# The middle segment extends from 0.4 below to 0.8 above the log mean mass at the transition.
# With the default slope law, it contains the range in which `-dlogλ/dlogm̄` of unrimed ice exceeds 1.
@inline function ice_logm̄_breaks((; lo, hi, unrimed, rime_shift), F_rim, ρ_rim)
    transition = unrimed + rime_shift * F_rim * ρ_rim
    return (lo, transition - oftype(lo, 0.4), transition + oftype(lo, 0.8), hi)
end

"""
    ice_mass_coordinate(logm̄, F_rim, ρ_rim, range)

Return the coordinate `s` of the ice tables, from 0 to 1, for the log mean particle mass `logm̄` [log(kg)].

The coordinate is linear in `logm̄` on three segments, see [Mean mass coordinate](@ref P3-mean-mass-coordinate).

# Arguments
- `logm̄`: log of the mean particle mass [log(kg)]
- `F_rim`, `ρ_rim`: rime mass fraction and rime density [kg/m³]
- `range`: the constants of `ice_mass_range`
"""
@inline ice_mass_coordinate(logm̄, F_rim, ρ_rim, range) =
    piecewise_linear(logm̄, ice_logm̄_breaks(range, F_rim, ρ_rim), ice_mass_breaks(typeof(range.lo)))

"""
    ice_logm̄_at(s, F_rim, ρ_rim, range)

Return the log mean particle mass [log(kg)] at the coordinate `s`, the inverse of [`ice_mass_coordinate`](@ref).
"""
@inline ice_logm̄_at(s, F_rim, ρ_rim, range) =
    piecewise_linear(s, ice_mass_breaks(typeof(range.lo)), ice_logm̄_breaks(range, F_rim, ρ_rim))

"""
    P3TableGrid

The axes of each table group of the [`P3Tables`](@ref), with bounds derived from the parameters.

The coordinates of the axes are

- `ice_mass`: coordinate of the mean particle mass of the ice, from 0 to 1, see [`ice_mass_coordinate`](@ref),
- `w`: coordinate of the rime mass fraction, from 0 to 1, see [`rime_coordinate`](@ref),
- `ρ_rim`: rime density [kg/m³], within [`rime_density_bounds`](@ref),
- `root_ρₐ`: fourth root of the air density [(kg/m³)^(1/4)], for air densities within `ρₐ_bounds`,
- `cloud_logm̄`, `rain_logm̄`: log of the mean particle mass of the liquid [log(kg)],
  within the limits of the cloud and rain categories,
- `logR`: log of the ratio of the mean impact scale to the degrees below freezing, see [`rime_density_point`](@ref),
  from `log(1) - 6` to `log(12) + 6`, where 1 to 12 is the range of the ratio in [`CMP.LocalRimeDensity`](@ref).

A coordinate outside an axis reads the table at the nearest end of the axis.

# Construction

    P3TableGrid(mp; ρₐ_bounds = (0.005, 1.7), rime_table_densities = (; ρ_rim = 500, ρₐ = 0.6), points...)

returns the axes for the parameters `mp`, with the numbers of points of [`TABLE_POINTS`](@ref).

# Arguments
- `mp`: [`CMP.Microphysics2MParams`](@ref) with P3 ice

# Keyword Arguments
- `ρₐ_bounds`: smallest and largest air density [kg/m³]
- `rime_table_densities`: rime density `ρ_rim` of the ice and air density `ρₐ` [kg/m³] of the rime density tables,
  which have no axis for these two
- `points`: numbers of points that replace those of a family of `TABLE_POINTS`,
  such as `ice = (; ice_mass = 257, w = 33, ρ_rim = 16, root_ρₐ = 12)`.
  A family needs the number for each of its axes, and that of `ice_mass` is `8k + 1` for an integer `k ≥ 1`.

# Fields
$(FIELDS)
"""
struct P3TableGrid{G <: NamedTuple, R <: NamedTuple}
    "Axes of each table group, a tuple of [`TableAxis`](@ref CloudMicrophysics.LookupTables.TableAxis) objects in the float type of the parameters"
    groups::G
    "Rime density `ρ_rim` and air density `ρₐ` [kg/m³] of the rime density tables"
    rime_table_densities::R
end

"""
    TABLE_POINTS

The default numbers of points of the axes of the [`P3TableGrid`](@ref), for each family of table groups.

The family `rime_density` holds for the groups `cloud_rime_density` and `rain_rime_density`.
Each other family holds for the group of the same name.
"""
const TABLE_POINTS = (;
    ice = (; ice_mass = 129, w = 33, ρ_rim = 16, root_ρₐ = 12),
    cloud_collision = (; ice_mass = 97, w = 17, ρ_rim = 8, root_ρₐ = 8, cloud_logm̄ = 24),
    rain_collision = (; ice_mass = 65, w = 33, ρ_rim = 8, root_ρₐ = 6, rain_logm̄ = 20),
    rime_density = (; ice_mass = 33, w = 9, cloud_logm̄ = 12, rain_logm̄ = 16, logR = 32),
)

function P3TableGrid(
    mp::CMP.Microphysics2MParams;
    ρₐ_bounds = (0.005, 1.7), rime_table_densities = (; ρ_rim = 500, ρₐ = 0.6), points...,
)
    issubset(keys(points), keys(TABLE_POINTS)) ||
        throw(ArgumentError("the table families are $(keys(TABLE_POINTS)), got $(keys(points))"))
    (; ice, cloud_collision, rain_collision, rime_density) = merge(TABLE_POINTS, values(points))
    # The limits of the segments of the mean mass coordinate must be grid points
    for (family, numbers) in pairs((; ice, cloud_collision, rain_collision, rime_density))
        n = numbers.ice_mass
        mod(n, 8) == 1 || throw(ArgumentError("the axis ice_mass has 8k + 1 points, got $n for the tables $family"))
    end
    FT = eltype(mp)
    bounds = (;
        ice_mass = (zero(FT), one(FT)),
        w = (zero(FT), one(FT)),
        ρ_rim = rime_density_bounds(ice_category(mp).particle),
        root_ρₐ = fourth_root.(FT.(ρₐ_bounds)),
        cloud_logm̄ = log.(liquid_mass_bounds(mp.cloud)),
        rain_logm̄ = log.(liquid_mass_bounds(mp.rain)),
        logR = (FT(-6), log(FT(12)) + 6),
    )
    axes(family, names...) = map(name -> table_axis(FT, bounds[name]..., family[name]), names)
    ice_axes = (:ice_mass, :w, :ρ_rim, :root_ρₐ)
    groups = (;
        ice = axes(ice, ice_axes...),
        cloud_collision = axes(cloud_collision, ice_axes..., :cloud_logm̄),
        rain_collision = axes(rain_collision, ice_axes..., :rain_logm̄),
        cloud_rime_density = axes(rime_density, :logR, :ice_mass, :w, :cloud_logm̄),
        rain_rime_density = axes(rime_density, :logR, :ice_mass, :w, :rain_logm̄),
    )
    return P3TableGrid(groups, map(FT, rime_table_densities))
end

ice_category((; ice)) = isnothing(ice) ? throw(ArgumentError("the P3 tables need parameters with P3 ice")) : ice

"""
    liquid_mass_bounds(category)

Return the smallest and largest mean particle mass [kg] of a liquid category, the ends of its axis in the tables.

They are the `limits` of a [`CMP.ParticleCategory`](@ref). Any other argument throws an `ArgumentError`.
"""
liquid_mass_bounds((; limits)::CMP.ParticleCategory) = (limits.m_min, limits.m_max)
liquid_mass_bounds(category) =
    throw(ArgumentError("the P3 tables do not support the liquid category $(nameof(typeof(category)))"))
