"""
    collision_point(category, collisions, liquid, generator, (logm̄_ice, w, ρ_rim, root_ρₐ, logm̄))

Return the collection rates of one liquid species at a point of its collision table.

The value is an `SVector` of

1. the collected number per unit time, per ice particle and per unit liquid number [m³/s], times `√ρₐ`,
2. the collected mass per unit time, per ice particle and per unit liquid mass [m³/s], times `√ρₐ`,
3. the mean `log κ̄` of `log κ` over the collected mass, with the impact scale `κ = r Δv` [μm m/s]
   of a drop of radius `r` and impact speed `Δv`,

with the air density `ρₐ = root_ρₐ^4` [kg/m³].
The table stores the logarithms of the first two.
Its first axis is the coordinate `s` of [`ice_mass_coordinate`](@ref), which [`table_groups`](@ref) converts to `logm̄_ice`.

# Arguments
- `category`: [`CMP.ParticleCategory`](@ref) of the ice
- `collisions`: [`CMP.LiquidIceCollisions`](@ref)
- `liquid`: [`CMP.ParticleCategory`](@ref) of the liquid species
- `generator`: the `QuadratureRule` that evaluates the integrals of the tables
- `logm̄_ice`, `w`, `ρ_rim`: the ice state, see `table_distribution`
- `root_ρₐ`: fourth root of the air density [(kg/m³)^(1/4)]
- `logm̄`: log of the mean particle mass of the liquid species [log(kg)]
"""
function collision_point(category, collisions, liquid, generator, (logm̄_ice, w, ρ_rim, root_ρₐ, logm̄))
    (number_rate, mass_rate, log_κ̄) =
        collection_integrals(category, collisions, liquid, generator, logm̄_ice, w, ρ_rim, root_ρₐ^4, logm̄, ())
    return SA.SVector(number_rate * root_ρₐ^2, mass_rate * root_ρₐ^2, log_κ̄)
end

"""
    rime_density_point(category, collisions, liquid, generator, logR, (; ρ_rim, ρₐ), (logm̄_ice, w, logm̄))

Return the mean local rime density [kg/m³] of the mass of one liquid species that the ice collects, at each point of `logR`.

The mean is the collected mass over the rime volume that it forms.
A point of `logR` stands for the temperature `T = -exp(log κ̄ - logR)` [°C],
with the mean impact scale `log κ̄` of [`collision_point`](@ref).

# Arguments
- `category`, `collisions`, `liquid`, `generator`: see [`collision_point`](@ref)
- `logR`: `Tuple` of the points of the axis `logR`
- `ρ_rim`, `ρₐ`: rime density of the ice and air density [kg/m³],
  the field `rime_table_densities` of the [`P3TableGrid`](@ref)
- `logm̄_ice`, `w`: log of the mean particle mass [log(kg)] and rime coordinate of the ice
- `logm̄`: log of the mean particle mass of the liquid species [log(kg)]
"""
function rime_density_point(category, collisions, liquid, generator, logR, (; ρ_rim, ρₐ), (logm̄_ice, w, logm̄))
    K = Val(length(logR))
    args = (category, collisions, liquid, generator, logm̄_ice, w, ρ_rim, ρₐ, logm̄)
    (_, _, log_κ̄) = collection_integrals(args..., ())
    T°Cs = ntuple(k -> -exp(log_κ̄ - logR[k]), K)
    rates = collection_integrals(args..., T°Cs)
    mass_rate = rates[2]
    return SA.SVector(ntuple(k -> mass_rate / rates[k + 3], K))  # the rime volume rates follow the first three
end

"""
    collection_integrals(category, collisions, liquid, generator, logm̄_ice, w, ρ_rim, ρₐ, logm̄, T°Cs)

Return the rates at which the ice of `table_distribution` collects one liquid species.

The result is an `SVector` of
1. the number rate per ice particle and per unit liquid number [m³/s],
2. the mass rate per ice particle and per unit liquid mass [m³/s],
3. the mean `log κ̄` of `log κ` over the collected mass, with the impact scale `κ` of `impact_scale`,
4. the rime volume rate per ice particle and per unit liquid mass [m⁶/(kg s)], one element for each temperature of `T°Cs`.

The integrals are those of [`collected_liquid`](@ref) with the rule `generator`.
`particle_collection` gives the rates of one ice particle.

# Arguments
- `category`: [`CMP.ParticleCategory`](@ref) of the ice
- `collisions`: [`CMP.LiquidIceCollisions`](@ref)
- `liquid`: [`CMP.ParticleCategory`](@ref) of the liquid species
- `generator`: the `QuadratureRule` that evaluates the integrals of the tables
- `logm̄_ice`, `w`, `ρ_rim`: the ice state, see `table_distribution`
- `ρₐ`: air density [kg/m³]
- `logm̄`: log of the mean particle mass of the liquid species [log(kg)]
- `T°Cs`: `Tuple` of temperatures [°C]
"""
function collection_integrals(category, collisions, liquid, generator, logm̄_ice, w, ρ_rim, ρₐ, logm̄, T°Cs)
    d_i = table_distribution(category, logm̄_ice, w, ρ_rim)
    regimes = size_regimes(d_i.particle)
    parts = table_liquid(regimes, liquid, ρₐ, logm̄)
    rates_at = particle_collection(collisions, regimes, parts, T°Cs, generator)
    N′_i = SD.size_distribution(d_i)
    p = liquid_ice_collision_quantile(eltype(regimes))
    ice_bounds = velocity_integral_bounds(regimes, d_i, parts.v_i; p)
    rates = integrate(Dᵢ -> N′_i(Dᵢ) * rates_at(Dᵢ), ice_bounds, generator) / d_i.Ñ  # per ice particle
    return SA.SVector(
        rates[1] / parts.number,
        rates[2] / parts.mass,
        rates[3] / rates[2],
        ntuple(k -> rates[k + 3] / parts.mass, Val(length(T°Cs)))...,
    )
end

"""
    particle_collection(collisions, regimes, parts, T°Cs, generator)

Return the function of the ice diameter `Dᵢ` [m] that gives the rates at which one ice particle collects one liquid species.

The rates are an `SVector` of
1. the collected number [1/s],
2. the collected mass [kg/s],
3. the integral of the collected mass times `log κ` [kg/s], with the impact scale `κ` of `impact_scale`,
4. the rime volume [m³/s], one element for each temperature of `T°Cs`.

Each rate is an integral over the liquid size distribution with the rule `generator`.
The integral is split at the diameter at which a drop falls as fast as the ice particle, see `crossing_integral_bounds`.

# Arguments
- `collisions`: [`CMP.LiquidIceCollisions`](@ref)
- `regimes`: [`IceSizeRegimes`](@ref)
- `parts`: the functions and the bounds of the integrals, from `table_liquid`
- `T°Cs`: `Tuple` of temperatures [°C]
- `generator`: the `QuadratureRule` that evaluates the integrals of the tables
"""
function particle_collection(collisions, regimes, parts, T°Cs, generator)
    (; v_i, v_l, N′_l, bounds_l, m_liq) = parts
    K = Val(length(T°Cs))
    ρ′s = ntuple(k -> CollisionRimeDensity(collisions.ρ_rim_local, T°Cs[k], nothing, nothing), K)
    return function (Dᵢ)
        v_i_at_Dᵢ = v_i(Dᵢ)
        coeffs = collision_cross_section_ice_liquid_coeffs(regimes, Dᵢ)
        inner = D -> begin
            Δv = abs(v_i_at_Dᵢ - v_l(D))
            ∂ₜN = evalpoly(D, coeffs) * Δv * N′_l(D)
            ∂ₜm = ∂ₜN * m_liq(D)
            log_κ = log(max(impact_scale(D, Δv), floatmin(Δv)))
            B = ntuple(k -> ∂ₜm / rime_density_at(ρ′s[k], Δv, D), K)
            return SA.SVector(∂ₜN, ∂ₜm, ∂ₜm * log_κ, B...)
        end
        return integrate(inner, crossing_integral_bounds(bounds_l, v_l, v_i_at_Dᵢ), generator)
    end
end

"""
    impact_scale(D, Δv)

Return the impact scale `κ = r Δv` [μm m/s] of a drop of diameter `D` [m] and radius `r = D / 2` [μm] at the impact speed `Δv` [m/s].

The ratio of `κ` to the degrees below freezing determines the local rime density, see `rime_density_at`.
"""
@inline impact_scale(D, Δv) = D * 1_000_000 * Δv / 2

"""
    table_liquid(regimes, category, ρₐ, logm̄)

Return the functions and the bounds of the liquid-ice collision integrals over 1 kg/m³ of a liquid species.

The result is a `NamedTuple` of
- `v_i`, `v_l`: terminal velocity of the ice and of the liquid, functions of the diameter [m/s],
- `N′_l`: size distribution of the liquid, a function of the diameter [1/m⁴],
- `bounds_l`: bounds of the liquid diameter in the integrals [m],
- `m_liq`: mass of a drop, a function of the diameter [kg],
- `mass`, `number`: mass [kg/m³] and number [1/m³] of the liquid.

An integral divided by `mass` or by `number` does not depend on the mass of the liquid.

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref), whose particle has the terminal velocity law of the ice and of the liquid
- `category`: [`CMP.ParticleCategory`](@ref) of the liquid species
- `ρₐ`: air density [kg/m³]
- `logm̄`: log of the mean particle mass of the liquid species [log(kg)]
"""
function table_liquid(regimes, category, ρₐ, logm̄)
    m̄ = exp(logm̄)
    d = SD.SizeDistribution(category, (; L = one(m̄), N = 1 / m̄))
    p = liquid_ice_collision_quantile(eltype(regimes))
    return (;
        v_i = ice_particle_terminal_velocity(regimes, ρₐ),
        v_l = CO.particle_terminal_velocity(regimes.particle.law.terminal_velocity.rain, ρₐ),
        N′_l = SD.size_distribution(d),
        bounds_l = SD.diameter_bounds(d, p),
        m_liq = D -> SD.particle_mass(category.particle, D),
        mass = d.L,
        number = d.Ñ,
    )
end

"""
    liquid_table_scales(d)

Return the scales of the liquid-ice collision tables for the size distribution `d` of a liquid category.

The result is a `NamedTuple` of
- `present`: whether the liquid is present, see [`UT.is_absent`](@ref),
- `logm̄`: log of the mean particle mass [log(kg)], the coordinate of the tables,
- `mass`: mass [kg/m³], the factor of the tabulated mass rate, zero without liquid,
- `number`: number of the size distribution [1/m³], the factor of the tabulated number rate, zero without liquid.
"""
@inline function liquid_table_scales(d::SD.SizeDistribution)
    (; L) = d
    present = !UT.is_absent(d)
    return (; present, logm̄ = log(d.m̄), mass = ifelse(present, L, zero(L)), number = ifelse(present, d.Ñ, zero(d.Ñ)))
end

"""
    log_supercooling(T, T_freeze)

Return the log of the supercooling `ΔT = T_freeze - T` [log(°C)] at the temperature `T` [K].

The rime density tables are read at `logR = log κ̄ - log ΔT`, see `tabulated_collection`.
At and above freezing, the result is the log of `floatmin`.
`logR` is then beyond the upper end of its axis, where the rime density is that of solid ice.
"""
@inline function log_supercooling(T, T_freeze)
    T°C = T - T_freeze
    return log(max(-T°C, floatmin(UT.primal_value(T°C))))
end

"""
    tabulated_collection(collision, rime_density, key, d, logΔT, Ñ_i)

Return the collected rates of one liquid species from its liquid-ice tables, a `NamedTuple` as in [`collected_liquid`](@ref).

# Arguments
- `collision`: the collision table of the species, see [`collision_point`](@ref)
- `rime_density`: the rime density table of the species, see [`rime_density_point`](@ref)
- `key`: the ice coordinates of [`ice_table_key`](@ref)
- `d`: the size distribution of the liquid, a [`SD.SizeDistribution`](@ref)
- `logΔT`: log of the supercooling, see `log_supercooling`
- `Ñ_i`: number of the ice size distribution [1/m³], zero without ice
"""
@inline function tabulated_collection(collision, rime_density, key, d, logΔT, Ñ_i)
    (; present, logm̄, mass, number) = liquid_table_scales(d)
    (log_number, log_mass, log_impact) = lookup_or(present, 0, collision, key..., logm̄)
    (s, w, _, root_ρₐ) = key
    scale = Ñ_i / root_ρₐ^2  # the tables hold the rates times √ρₐ
    ρ′ = lookup_or(present, 1, rime_density, log_impact - logΔT, s, w, logm̄)[1]
    ∂ₜL_col = scale * (exp(log_mass) * mass)
    return (; ∂ₜN_col = scale * (exp(log_number) * number), ∂ₜL_col, ∂ₜB_col = ∂ₜL_col / ρ′)
end

@inline function collected_liquid((; T_freeze), d_c, d_r, d_i, ρₐ, T, tables::P3Tables)
    (; groups) = tables
    key = ice_table_key(tables, d_i, ρₐ)
    logΔT = log_supercooling(T, T_freeze)
    Ñ_i = ifelse(UT.is_absent(d_i), zero(d_i.Ñ), d_i.Ñ)
    return (;
        cloud = tabulated_collection(groups.cloud_collision, groups.cloud_rime_density, key, d_c, logΔT, Ñ_i),
        rain = tabulated_collection(groups.rain_collision, groups.rain_rime_density, key, d_r, logΔT, Ñ_i),
    )
end
