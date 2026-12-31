"""
    ice_point(category, generator, (logm̄, w, ρ_rim, root_ρₐ))

Return the values of the ice table at a point, for the ice of `table_distribution` at the air density `root_ρₐ^4` [kg/m³].

The value is an `SVector` of

1. `v_n √ρₐ`, of which the table stores the logarithm,
2. `v_m / v_n`,
3. `M_v / (D̄^(3/2) v_n^(1/2))`,
4. `Kᵢᵢ / (D̄² (v_m - v_n))`,
5. `D̄ / D_eq`,

with

- `v_n`, `v_m`: number- and mass-weighted fall speeds [m/s], see [`ice_terminal_velocities`](@ref),
- `M_v`: ventilation moment per ice particle [m² s^(-1/2)], see `ventilation_moment`,
- `Kᵢᵢ`: self-collection rate per unit number squared [m³/s], see `node_self_collection`,
- `D̄`: mean diameter [m],
- `D_eq`: equivalent diameter of the mean particle [m], see [`SD.equivalent_diameter`](@ref).

The last four values are dimensionless. `ice_integrals_from` computes the integrals from the five values.

# Arguments
- `category`: [`CMP.ParticleCategory`](@ref) of the ice
- `generator`: the `QuadratureRule` that evaluates the integrals of the tables
- `logm̄`, `w`, `ρ_rim`: the ice state, see `table_distribution`
- `root_ρₐ`: fourth root of the air density [(kg/m³)^(1/4)]
"""
function ice_point(category, generator, (logm̄, w, ρ_rim, root_ρₐ))
    d = table_distribution(category, logm̄, w, ρ_rim)
    ρₐ = root_ρₐ^4
    D̄ = SD.mean_diameter_power(d, 1)
    (; v_n, v_m) = ice_terminal_velocities(d, ρₐ, generator)
    M_v = ventilation_moment(d, ρₐ, generator)
    Kᵢᵢ = node_self_collection(d, ρₐ, generator)
    return SA.SVector(
        v_n * root_ρₐ^2, v_m / v_n, M_v / (D̄ * sqrt(D̄ * v_n)), Kᵢᵢ / (D̄^2 * (v_m - v_n)), D̄ / SD.equivalent_diameter(d),
    )
end

"""
    ventilation_moment(d, ρₐ, rule)

Return the ventilation moment `M_v = ∫ D^(3/2) v(D)^(1/2) N′(D) dD / Ñ` [m² s^(-1/2)] per ice particle by quadrature.

`N′(D)` and `Ñ` are those of the size distribution `d`, and `v(D)` is the fall speed at the air density `ρₐ` [kg/m³].
The ventilation integral of [`ice_ventilation_integral`](@ref) is `Ñ (a D̄ + b M_v)`,
with the mean diameter `D̄` and the coefficients `(a, b)` of [`CO.ventilation_coefficients`](@ref).
"""
function ventilation_moment(d, ρₐ, rule)
    regimes = size_regimes(d.particle)
    v_term = ice_particle_terminal_velocity(regimes, ρₐ)
    N′ = SD.size_distribution(d)
    bnds = velocity_integral_bounds(regimes, d, v_term; p = ice_integral_quantile(eltype(regimes)))
    return integrate(D -> D * N′(D) * sqrt(D * v_term(D)), bnds, rule) / d.Ñ
end

"""
    node_self_collection(d, ρₐ, generator)

Return the self-collection rate per unit number squared [m³/s], `-∂ₜN_ice / (N Ñ)`, with `∂ₜN_ice` from [`ice_self_collection`](@ref).

`N` is the number of the state, and `Ñ` is that of the size distribution `d`.

A `GaussLegendre` rule gives the same value with fewer evaluations,
see the section Ice tables of the P3 internals.

# Arguments
- `d`: `IceDistribution` built with a quadrature rule
- `ρₐ`: air density [kg/m³]
- `generator`: `QuadratureRule`
"""
node_self_collection(d, ρₐ, generator) = -ice_self_collection(d, ρₐ, generator).∂ₜN_ice / (d.N * d.Ñ)
function node_self_collection(d, ρₐ, generator::GaussLegendre{<:Any, n_nodes}) where {n_nodes}
    regimes = size_regimes(d.particle)
    N′ = SD.size_distribution(d)
    pdf(D) = N′(D) / d.Ñ  # probability density of the diameter [1/m]
    v_ice = ice_particle_terminal_velocity(regimes, ρₐ)
    bounds = velocity_integral_bounds(regimes, d, v_ice; p = eps(UT.real_float_type(eltype(regimes))))
    M = length(bounds) - 1
    # At the nodes of each subinterval: the diameter, the weight times the probability density of the diameter,
    # the effective radius, and the terminal velocity
    nodes = ntuple(Val(M)) do i
        h = (bounds[i + 1] - bounds[i]) / 2
        c = (bounds[i] + bounds[i + 1]) / 2
        D = map(y -> h * y + c, generator.nodes)
        return (;
            D,
            w_pdf = map((w, D) -> h * w * pdf(D), generator.weights, D),
            r = map(D -> r_eff_ice(regimes, D), D),
            v = map(v_ice, D),
        )
    end
    pair(r₁, v₁, r₂, v₂) = π * (r₁ + r₂)^2 * abs(v₁ - v₂)
    total = zero(eltype(first(nodes).w_pdf))
    for i in 1:M, a in 1:n_nodes
        (; D, r, v) = nodes[i]
        D₁, r₁, v₁ = D[a], r[a], v[a]
        inner =
            integrate(D₂ -> pair(r₁, v₁, r_eff_ice(regimes, D₂), v_ice(D₂)) * pdf(D₂), D₁, bounds[i + 1], generator)
        for j in (i + 1):M, b in 1:n_nodes
            node = nodes[j]
            inner += node.w_pdf[b] * pair(r₁, v₁, node.r[b], node.v[b])
        end
        total += nodes[i].w_pdf[a] * inner
    end
    return total
end

"""
    table_distribution(category, logm̄, w, ρ_rim)

Return the size distribution of 1 kg/m³ of ice at a point of the tables.

The ice has the mean particle mass `exp(logm̄)` [kg],
the rime mass fraction at the coordinate `w` of [`rime_coordinate`](@ref),
and the rime density `ρ_rim` [kg/m³].
The integrals per particle do not depend on the mass concentration.
"""
function table_distribution((; particle, shape)::CMP.ParticleCategory, logm̄, w, ρ_rim)
    m̄ = exp(logm̄)
    ice = IceParticle(particle, rime_mass_fraction_at(w), ρ_rim)
    moments = (one(m̄), 1 / m̄, 1 / m̄, m̄)  # L, N, Ñ and m̄
    return SD.SizeDistribution(ice, solve_shape(SD.SizeDistribution(ice, shape, moments...)), moments...)
end

"""
    ice_table_key(tables, d, ρₐ)

Return the coordinates `(s, w, ρ_rim, ρₐ^(1/4))` of the size distribution `d` of the ice in `tables`.

- `s`: coordinate of the mean particle mass, see [`ice_mass_coordinate`](@ref)
- `w`: coordinate of the rime mass fraction, see [`rime_coordinate`](@ref)
- `ρ_rim`: rime density [kg/m³]
- `ρₐ`: air density [kg/m³]

Every coordinate keeps its partials.
The derivatives of the tabulated integrals therefore include the change of the slope with the state,
while the quadrature holds the slope constant.
"""
@inline function ice_table_key(tables, d, ρₐ)
    (; F_rim, ρ_rim) = d.particle
    s = ice_mass_coordinate(log(d.m̄), F_rim, ρ_rim, tables.ice_mass_range)
    return (s, rime_coordinate(F_rim), ρ_rim, fourth_root(ρₐ))
end

"""
    fourth_root(ρₐ)

Return `ρₐ^(1/4)`, the coordinate of the air density `ρₐ` [kg/m³] in the tables.

An air density below `floatmin` gives the coordinate of `floatmin`, so that the coordinate is positive.
"""
@inline fourth_root(ρₐ) = sqrt(sqrt(max(ρₐ, floatmin(UT.primal_value(ρₐ)))))

"""
    tabulated_ice_integrals(tables, d, ρₐ)

Return the integrals of `ice_integrals_from` for the size distribution `d` from the ice table of `tables`.
"""
@inline function tabulated_ice_integrals(tables, d, ρₐ)
    key = ice_table_key(tables, d, ρₐ)
    return ice_integrals_from(lookup(tables.groups.ice, key...), SD.equivalent_diameter(d), last(key))
end

"""
    ice_integrals_from(values, D_eq, root_ρₐ)

Return the integrals `(; D̄, M_v, self_collection, v_n, v_m)` of the ice from the values of the ice table.

- `D̄`: mean diameter [m]
- `M_v`: ventilation moment per ice particle [m² s^(-1/2)], see `ventilation_moment`
- `self_collection`: self-collection rate per unit number squared [m³/s], see `node_self_collection`
- `v_n`, `v_m`: number- and mass-weighted fall speeds [m/s]

# Arguments
- `values`: the values of [`ice_point`](@ref) as the table stores them, so the first one is a logarithm
- `D_eq`: equivalent diameter of the mean particle [m]
- `root_ρₐ`: fourth root of the air density [(kg/m³)^(1/4)]
"""
@inline function ice_integrals_from((log_v, speed_ratio, C_v, C_K, C_D), D_eq, root_ρₐ)
    D̄ = C_D * D_eq
    v_n = exp(log_v) / root_ρₐ^2
    v_m = speed_ratio * v_n
    M_v = C_v * D̄ * sqrt(D̄ * v_n)
    return (; D̄, M_v, self_collection = C_K * D̄^2 * (v_m - v_n), v_n, v_m)
end

@inline function ice_ventilation_integral(vent, d, aps, ρₐ, tables::P3Tables)
    (a, b) = CO.ventilation_coefficients(vent, aps)
    (; D̄, M_v) = tabulated_ice_integrals(tables, d, ρₐ)
    V = d.Ñ * (a * D̄ + b * M_v)
    return ifelse(UT.is_absent(d), zero(V), V)
end

@inline function ice_self_collection(d, ρₐ, tables::P3Tables)
    ∂ₜN_ice = -tabulated_ice_integrals(tables, d, ρₐ).self_collection * d.Ñ * d.N
    return (; ∂ₜN_ice = ifelse(UT.is_absent(d), zero(∂ₜN_ice), ∂ₜN_ice))
end

@inline function ice_terminal_velocities(d, ρₐ, tables::P3Tables)
    (; v_n, v_m) = tabulated_ice_integrals(tables, d, ρₐ)
    absent = UT.is_absent(d)
    return (; v_n = ifelse(absent, zero(v_n), v_n), v_m = ifelse(absent, zero(v_m), v_m))
end
