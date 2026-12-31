"""
    collision_point(params, vel, category, generator, (logλ, w, ρ_rim, logρₐ, logm̄))

Return the collected rates of one liquid species at a point of its collision table.

The value is an `SVector` of the first three elements of [`collection_integrals`](@ref): the
collected number rate per unit ice number and per unit liquid number [m³/s], the collected mass
rate per unit ice number and per unit liquid mass [m³/s], and the impact scale `log κ̄`. The table
stores the logarithms of the two rates. Per unit liquid number, the liquid size distribution
depends only on its mean mass, see [`table_liquid`](@ref).
"""
function collision_point(params, vel, category, generator, (logλ, w, ρ_rim, logρₐ, logm̄))
    r = collection_integrals(params, vel, category, generator, logλ, w, ρ_rim, logρₐ, logm̄, ())
    return SA.SVector(r[1], r[2], r[3])
end

"""
    RIME_DENSITY_REFERENCE

The rime density `ρ_rim` of the ice and the air density `ρₐ` [kg/m³] at which the rime density tables are evaluated.

At a given impact ratio, the mean local rime density of the collected mass depends little on them.
"""
const RIME_DENSITY_REFERENCE = (; ρ_rim = 500, ρₐ = 0.6)

"""
    rime_density_point(params, vel, category, generator, logR, (logλ, w, logm̄))

Return the mean local rime density [kg/m³] of the mass of one liquid species that the ice collects, at each point of `logR`.

A point of `logR` stands for the temperature `T = -exp(log κ̄ - logR)` [°C] at the impact
scale `log κ̄` of [`collection_integrals`](@ref).
The ice and the air have the densities [`RIME_DENSITY_REFERENCE`](@ref).
"""
function rime_density_point(params, vel, category, generator, logR, (logλ, w, logm̄))
    K = Val(length(logR))
    ρ_rim = oftype(logλ, RIME_DENSITY_REFERENCE.ρ_rim)
    logρₐ = log(oftype(logλ, RIME_DENSITY_REFERENCE.ρₐ))
    args = (params, vel, category, generator, logλ, w, ρ_rim, logρₐ, logm̄)
    log_impact = collection_integrals(args..., ())[3]
    r = collection_integrals(args..., ntuple(k -> -exp(log_impact - logR[k]), K))
    return SA.SVector(ntuple(k -> r[2] / r[k + 3], K))
end

"""
    collection_integrals(params, vel, category, generator, logλ, w, ρ_rim, logρₐ, logm̄, T°Cs)

Return the collected rates of one liquid species by the ice of [`table_state`](@ref).

The result is an `SVector` of
1. the number rate per unit ice number and per unit liquid number [m³/s],
2. the mass rate per unit ice number and per unit liquid mass [m³/s],
3. the impact scale `log κ̄`, the mean of `log κ` over the collected mass, see [`impact_scale`](@ref),
4. the rime volume rate per unit ice number and per unit liquid mass at each temperature of
   `T°Cs` [m⁶/(kg s)].

The integrals are those of [`collected_liquid`](@ref) with the rule `generator`, with the
rates of one ice particle of [`particle_collection`](@ref).

# Arguments
- `params`: [`CMP.ParametersP3`](@ref)
- `vel`: [`CMP.Chen2022VelType`](@ref)
- `category`: [`CMP.ParticleCategory`](@ref) of the liquid species
- `generator`: `QuadratureRule`
- `logλ`, `w`, `ρ_rim`: the ice state, see [`table_state`](@ref)
- `logρₐ`: log air density [log(kg/m³)]
- `logm̄`: log mean mass of the liquid species [log(kg)], see [`table_liquid`](@ref)
- `T°Cs`: `Tuple` of temperatures [°C]
"""
function collection_integrals(params, vel, category, generator, logλ, w, ρ_rim, logρₐ, logm̄, T°Cs)
    (; particles, dist) = table_state(params, generator, logλ, w, ρ_rim)
    liquid = table_liquid(vel, particles, category, exp(logρₐ), logm̄)
    rates_at = particle_collection(params, particles, liquid, T°Cs, generator)
    N′_i = SD.size_distribution(dist)
    p = liquid_ice_collision_quantile(eltype(particles))
    rates =
        integrate(Dᵢ -> N′_i(Dᵢ) * rates_at(Dᵢ), velocity_integral_bounds(particles, dist, liquid.v_i; p), generator)
    return SA.SVector(
        rates[1] / liquid.number,
        rates[2] / liquid.mass,
        rates[3] / rates[2],
        ntuple(k -> rates[k + 3] / liquid.mass, Val(length(T°Cs)))...,
    )
end

"""
    particle_collection(params, particles, liquid, T°Cs, generator)

Return the function of the ice diameter `Dᵢ` [m] that gives the rates at which one ice particle collects one liquid species.

The rates are an `SVector` of the collected number rate [1/s], the collected mass rate [kg/s],
the collected mass rate times `log κ` (see [`impact_scale`](@ref)) [kg/s], and the rime volume
rate at each temperature of `T°Cs` [m³/s], each integrated over the liquid size distribution
with the rule `generator`, split at the fall-speed crossing (see
[`crossing_integral_bounds`](@ref)).

# Arguments
- `params`: [`CMP.ParametersP3`](@ref)
- `particles`: [`P3Particles`](@ref)
- `liquid`: the parts of the integrals of [`table_liquid`](@ref)
- `T°Cs`: `Tuple` of temperatures [°C]
- `generator`: `QuadratureRule`
"""
function particle_collection(params, particles, liquid, T°Cs, generator)
    (; v_i, v_l, N′_l, bounds_l, m_liq) = liquid
    K = Val(length(T°Cs))
    ρ′s = ntuple(k -> CollisionRimeDensity(params.ρ_rim_local, T°Cs[k], nothing, nothing), K)
    return function (Dᵢ)
        v_i_at_Dᵢ = v_i(Dᵢ)
        coeffs = collision_cross_section_ice_liquid_coeffs(particles, Dᵢ)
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

Return the product `κ = r Δv` of the radius `r = D / 2` [μm] of a drop of diameter `D` [m] and its impact speed `Δv` [m/s], see [`rime_density_at`](@ref).
"""
@inline impact_scale(D, Δv) = D * 1_000_000 * Δv / 2

"""
    table_liquid(vel, particles, category, ρₐ, logm̄)

Return the parts of the integrals over one liquid species of mean particle mass `exp(logm̄)` in the liquid-ice collisions.

The distribution has the mass 1 kg/m³. An integral divided by its `number` or its `mass` does not depend on this choice.
The result is a `NamedTuple` with the ice and liquid terminal velocities `v_i` and `v_l`, the
liquid size distribution `N′_l`, its integration bounds `bounds_l`, the liquid particle mass
`m_liq`, and the `mass` and the `number` of the distribution.

# Arguments
- `vel`: [`CMP.Chen2022VelType`](@ref)
- `particles`: [`P3Particles`](@ref)
- `category`: [`CMP.ParticleCategory`](@ref) of the liquid species
- `ρₐ`: air density [kg/m³]
- `logm̄`: log mean mass of the liquid species [log(kg)]
"""
function table_liquid(vel, particles, category, ρₐ, logm̄)
    m̄ = exp(logm̄)
    d = SD.SizeDistribution(category, (; L = one(m̄), N = 1 / m̄))
    p = liquid_ice_collision_quantile(eltype(particles))
    return (;
        v_i = ice_particle_terminal_velocity(vel, particles, ρₐ),
        v_l = CO.particle_terminal_velocity(vel.rain, ρₐ),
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

The distribution `d`, a [`SD.SizeDistribution`](@ref), is its number times a shape that depends only on its mean mass. The result is a `NamedTuple` with
- `present`: whether the distribution is nonzero,
- `logm̄`: the log of its mean mass [log(kg)], the table coordinate,
- `mass`: its mass [kg/m³], which scales the mass rates,
- `number`: its number [1/m³], which scales the number rates.
"""
@inline function liquid_table_scales(d::SD.SizeDistribution)
    (; L) = d
    present = !UT.is_absent(d)
    return (; present, logm̄ = log(d.m̄), mass = ifelse(present, L, zero(L)), number = ifelse(present, d.Ñ, zero(d.Ñ)))
end

"""
    table_log_temperature(T, T_freeze)

Return `log|T - T_freeze|` [log(°C)] of the temperature `T` [K], at least the log of `floatmin`.

The rime density tables are read at `logR = log κ̄ - log|T - T_freeze|`, see
[`tabulated_collection`](@ref).
"""
@inline function table_log_temperature(T, T_freeze)
    T°C = T - T_freeze
    return log(max(-T°C, floatmin(primal_value(T°C))))
end

"""
    tabulated_collection(collision, rime_density, key, d, logT, ρn)

Return the collected rates of one liquid species from its liquid-ice tables, a `NamedTuple` as in [`collected_liquid`](@ref).

# Arguments
- `collision`: the collision table of the species, see [`collision_point`](@ref)
- `rime_density`: the rime density table of the species, see [`rime_density_point`](@ref)
- `key`: the ice coordinates of [`ice_table_key`](@ref)
- `d`: the size distribution of the liquid, a [`SD.SizeDistribution`](@ref)
- `logT`: the temperature coordinate of [`table_log_temperature`](@ref)
- `ρn`: number of the ice size distribution [1/m³]
"""
@inline function tabulated_collection(collision, rime_density, key, d, logT, ρn)
    (; present, logm̄, mass, number) = liquid_table_scales(d)
    (log_number, log_mass, log_impact) = lookup_or(present, 0, collision, key..., logm̄)
    (logλ, w) = key
    ρ′ = lookup_or(present, 1, rime_density, log_impact - logT, logλ, w, logm̄)[1]
    ∂ₜL_col = ρn * (exp(log_mass) * mass)
    return (; ∂ₜN_col = ρn * (exp(log_number) * number), ∂ₜL_col, ∂ₜB_col = ∂ₜL_col / ρ′)
end

@inline function collected_liquid(d_c, d_r, vel, state::TabulatedP3State, ρₐ, T)
    (; particles, dist) = state
    (; groups) = state.integration
    key = ice_table_key(state, ρₐ)
    logT = table_log_temperature(T, particles.params.T_freeze)
    return (;
        cloud = tabulated_collection(groups.cloud_collision, groups.cloud_rime_density, key, d_c, logT, dist.ρn),
        rain = tabulated_collection(groups.rain_collision, groups.rain_rime_density, key, d_r, logT, dist.ρn),
    )
end
