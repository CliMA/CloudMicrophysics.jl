"""
    collision_cross_section_ice_liquid_coeffs(rᵢ)
    collision_cross_section_ice_liquid_coeffs(particles, Dᵢ)

Return the monomial coefficients `(k₀, k₁, k₂)` of the ice-liquid collision cross-section.

The cross-section is a polynomial in the liquid diameter `Dₗ`,

```math
σ(Dᵢ, Dₗ) = π (rᵢ + Dₗ/2)² = k₀ + k₁ Dₗ + k₂ Dₗ²,
```

with `k₀ = π rᵢ²`, `k₁ = π rᵢ`, `k₂ = π/4`, where the ice effective radius
is `rᵢ = √(ice_area(particles, Dᵢ)/π)`; see [`ice_area`](@ref).

Used in [`collision_cross_section_ice_liquid`](@ref)
"""
@inline collision_cross_section_ice_liquid_coeffs(rᵢ::FT) where {FT} =
    (π * rᵢ^2, π * rᵢ, FT(π / 4))
@inline collision_cross_section_ice_liquid_coeffs(particles, Dᵢ) =
    collision_cross_section_ice_liquid_coeffs(√(ice_area(particles, Dᵢ) / π))

"""
    collision_cross_section_ice_liquid(particles, Dᵢ, Dₗ)

Return the ice-liquid collision cross-section [m²], `π (rᵢ(Dᵢ) + Dₗ/2)²`.

It is evaluated by Horner from the shared [`collision_cross_section_ice_liquid_coeffs`](@ref).
"""
collision_cross_section_ice_liquid(particles, Dᵢ, Dₗ) =
    evalpoly(Dₗ, collision_cross_section_ice_liquid_coeffs(particles, Dᵢ))

"""
    volumetric_collision_rate_integrand(velocity_params, particles, ρₐ)

Return a function that computes the volumetric collision rate integrand for ice-liquid collisions [m³/s].

The returned function takes ice and liquid particle diameters as arguments.

# Arguments
- `velocity_params`: velocity parameterization, e.g. [`CMP.Chen2022VelType`](@ref)
- `particles`: [`P3Particles`](@ref)
- `ρₐ`: air density [kg/m³]

# Returns
A [`VolumetricCollisionRate`](@ref), a function `(D_ice, D_liq) -> E * K * |vᵢ - vₗ|` where:
- `D_ice` and `D_liq` are the (maximum) diameters of the ice and liquid particles
- `E` is the collision efficiency
- `K` is the collision cross section
- `vᵢ` and `vₗ` are the terminal velocities of ice and liquid particles

Note that `E`, `K`, `vᵢ` and `vₗ` are all, in general, functions of `D_ice` and `D_liq`.

This function is a component of integrals like

```math
∫ ∫ E * K * |vᵢ - vₗ| * N'_i * N'_l dD_i dD_l
```
"""
function volumetric_collision_rate_integrand(velocity_params, particles, ρₐ)
    v_ice = ice_particle_terminal_velocity(velocity_params, particles, ρₐ)
    v_liq = CO.particle_terminal_velocity(velocity_params.rain, ρₐ)
    return VolumetricCollisionRate(particles, v_ice, v_liq)
end

"""
    VolumetricCollisionRate(particles, v_i, v_l)

The volumetric collision rate `(D_ice, D_liq) -> E * K * |vᵢ - vₗ|` [m³/s] of ice-liquid collisions.

See [`volumetric_collision_rate_integrand`](@ref).

# Fields
- `particles`: [`P3Particles`](@ref)
- `v_i`, `v_l`: ice and liquid terminal velocity functions [m/s]
"""
struct VolumetricCollisionRate{P, VI, VL} <: Function
    particles::P
    v_i::VI
    v_l::VL
end
function (∂ₜV::VolumetricCollisionRate)(D_ice::FT, D_liq::FT) where {FT}
    E = FT(1)  # TODO - Make collision efficiency a function of Dᵢ and Dₗ
    K = collision_cross_section_ice_liquid(∂ₜV.particles, D_ice, D_liq)
    return E * K * abs(∂ₜV.v_i(D_ice) - ∂ₜV.v_l(D_liq))
end

"""
    freezing_heat_budget(aps, tps, ρₐ, T)

Return the heat budget `(; heat_loss, heat_release)` of a wet particle with its surface at the freezing temperature `T_frz`.

A particle of diameter `D` freezes at most the mass `D F_v(D) heat_loss / heat_release` [kg/s],
Eq. (A7) in Musil (1970), [Musil1970](@cite), with the ventilation factor `F_v` of [`CO.ventilation_factor`](@ref).
The air is taken as saturated with respect to ice, see [Collisions with liquid droplets](@ref P3-collisions).

# Arguments
- `aps`: [`CMP.AirProperties`](@ref)
- `tps`: `TDP.ThermodynamicsParameters`
- `ρₐ`: air density [kg/m³]
- `T`: air temperature [K]

# Returns
- `heat_loss`: heat that the particle loses to the air by conduction and by vapor diffusion, per unit of `D F_v(D)` [W/m].
  It is zero at and above `T_frz`.
- `heat_release`: heat of fusion of one kilogram of liquid, less the heat that warms it from `T` to `T_frz` [J/kg].
  It is zero where `T` is about 80 K or more below `T_frz`, because this warming then takes all of the heat of fusion.
"""
@inline function freezing_heat_budget(aps, tps, ρₐ, T)
    (; D_vapor, K_therm) = aps
    T_frz = TDI.T_freeze(tps)
    Lᵥ = TDI.Lᵥ(tps, T_frz)
    L_f = TDI.Lf(tps, T_frz)
    ΔT = T_frz - T  # temperature difference between the surface of the particle and the air
    Δρᵥ_sat =
        ρₐ * (  # saturation vapor density difference between the surface of the particle and the air
            TDI.p2q(tps, T_frz, ρₐ, TDI.saturation_vapor_pressure_over_ice(tps, T_frz)) -
            TDI.p2q(tps, T, ρₐ, TDI.saturation_vapor_pressure_over_ice(tps, T))
        )
    heat_loss = 2 * (π * (K_therm * ΔT + Lᵥ * D_vapor * Δρᵥ_sat))
    heat_release = L_f - TDI.cp_l(tps) * ΔT
    return (; heat_loss = max(heat_loss, 0), heat_release = max(heat_release, 0))
end

"""
    compute_local_rime_density(velocity_params, particles, ρₐ, T)

Return a function `ρ′_rim(Dᵢ, Dₗ)` that computes the local rime density [kg/m³].

The arguments are the ice particle diameter `Dᵢ` [m] and the liquid particle diameter `Dₗ` [m].

# Arguments
- `velocity_params`: velocity parameterization, e.g. [`CMP.Chen2022VelType`](@ref)
- `particles`: [`P3Particles`](@ref)
- `ρₐ`: air density [kg/m³]
- `T`: temperature [K]

# Returns
A function that computes the local rime density [kg/m³] using the equation:

```math
ρ'_{rim} = a + b R_i + c R_i^2
```
where
```math
R_i = -\\frac{ 10^6 ⋅ D_{liq} ⋅ |v_{liq} - v_{ice}| }{ 2 T_{sfc} }
```
and ``T_{sfc} < 0`` is the sub-zero surface temperature [°C], ``D_{liq}`` is the liquid
particle diameter [m], ``v_{liq/ice}`` is the particle terminal velocity [m/s].
With the ``10^6`` factor converting ``D_{liq}`` from [m] to [μm], the units of
``R_i`` are [μm m s⁻¹ °C⁻¹]. The units of ``ρ'_{rim}`` are [kg/m³].

We assume for simplicity that ``T_{sfc}`` equals ``T``, the ambient air temperature.
For real graupel, ``T_{sfc}`` is slightly higher than ``T`` due to latent heat release
of freezing liquid particles onto the ice particle. Morrison & Milbrandt (2013)
found little sensitivity to "realistic" increases in ``T_{sfc}``.

See also [`LocalRimeDensity`](@ref CloudMicrophysics.Parameters.LocalRimeDensity).

# Extended help

 Implementation follows Cober and List (1993), Eq. 16 and 17.
 The range of the calculation extends to ``R_i ≤ 12``, as in the
 [P3 Fortran code](https://github.com/P3-microphysics/P3-microphysics/blob/v5.3.15/src/microphy_p3.f90#L3197-L3206),
 with the density of solid ice, ``ρ_ice = 916.7 kg/m^3``, at the upper limit, where the Fortran code has ``900 kg/m^3``.
 At and above ``T_{sfc} = 0``, the local rime density is ``ρ_ice``.

 Note that Morrison & Milbrandt (2015) [MorrisonMilbrandt2015](@cite) only uses this
 parameterization for collisions with cloud droplets.
 For rain drops, they use a value near the solid bulk ice density, ``ρ^* = 900 kg/m^3``.
 We do not consider this distinction, and use this parameterization for all liquid particles.
"""
function compute_local_rime_density(velocity_params, particles, ρₐ, T)
    (; T_freeze, ρ_rim_local) = particles.params
    T°C = T - T_freeze  # Convert to °C

    v_ice = ice_particle_terminal_velocity(velocity_params, particles, ρₐ)
    v_liq = CO.particle_terminal_velocity(velocity_params.rain, ρₐ)
    return CollisionRimeDensity(ρ_rim_local, T°C, v_ice, v_liq)
end

"""
    CollisionRimeDensity(ρ_rim_local, T°C, v_i, v_l)

Local rime density `ρ′_rim(Dᵢ, Dₗ)` [kg/m³] of a collision, returned by [`compute_local_rime_density`](@ref).

# Fields
- `ρ_rim_local`: [`CMP.LocalRimeDensity`](@ref)
- `T°C`: temperature [°C]
- `v_i`, `v_l`: ice and liquid terminal velocity functions [m/s]
"""
struct CollisionRimeDensity{R, FT, VI, VL} <: Function
    ρ_rim_local::R
    T°C::FT
    v_i::VI
    v_l::VL
end
@inline (ρ′::CollisionRimeDensity)(Dᵢ, Dₗ) = rime_density_at(ρ′, abs(ρ′.v_i(Dᵢ) - ρ′.v_l(Dₗ)), Dₗ)

"""
    rime_density_at(ρ′, Δv, Dₗ)

Return the local rime density [kg/m³] of a collision at the fall-speed difference `Δv`.

# Arguments
- `ρ′`: [`CollisionRimeDensity`](@ref)
- `Δv`: fall-speed difference `|vᵢ - vₗ|` [m/s]
- `Dₗ`: drop diameter [m]
"""
@inline function rime_density_at(ρ′, Δv, Dₗ)
    μm = 1_000_000  # m to μm factor, c.f. units of rₘ in Eq. 16 in Cober and List (1993)
    Rᵢ = -(Dₗ * μm * Δv) / (2 * ρ′.T°C)  # Eq. 16 in Cober and List (1993), Rᵢ > 0 for T°C < 0
    # At and above the melting point, use the solid-ice limit Rᵢ = 12
    Rᵢ = ifelse(ρ′.T°C < 0, Rᵢ, oftype(Rᵢ, 12))
    return ρ′.ρ_rim_local(Rᵢ)
end


"""
    get_liquid_integrals(N′, ∂ₜV, m_liq, ρ′_rim, liq_bounds, quad)

Return a function `liquid_integrals(Dᵢ)` of the liquid particle integrals at ice diameter `Dᵢ`.

For a [`VolumetricCollisionRate`](@ref) and a [`CollisionRimeDensity`](@ref), the integrals are split at the
fall-speed crossing, see [`crossing_integral_bounds`](@ref).

# Arguments
- `N′`: liquid particle size distribution function `N′(D)`
- `∂ₜV`: volumetric collision rate integrand function `∂ₜV(Dᵢ, D)`
- `m_liq`: liquid particle mass function `m_liq(D)`
- `ρ′_rim`: local rime density function `ρ′_rim(Dᵢ, D)`
- `liq_bounds`: integration bounds for liquid particles
- `quad`: quadrature rule, a `QuadratureRule`

# Notes
The function `liquid_integrals(Dᵢ)` returns an `SVector` of the number [1/s], the mass [kg/s] and the rime volume [m³/s]
that one ice particle of diameter `Dᵢ` collects per unit time.
"""
@inline function get_liquid_integrals(N′, ∂ₜV, m_liq, ρ′_rim, liq_bounds, quad)
    function liquid_integrals(Dᵢ)
        integrand = D -> begin
            ∂ₜN = ∂ₜV(Dᵢ, D) * N′(D)
            ∂ₜm = ∂ₜN * m_liq(D)
            ∂ₜB = ∂ₜm / ρ′_rim(Dᵢ, D)
            return SA.SVector((∂ₜN, ∂ₜm, ∂ₜB))
        end
        return integrate(integrand, liq_bounds, quad)
    end
    return liquid_integrals
end
@inline function get_liquid_integrals(
    N′, ∂ₜV::VolumetricCollisionRate, m_liq, ρ′_rim::CollisionRimeDensity, liq_bounds, quad,
)
    function liquid_integrals(Dᵢ)
        v_i_at_Dᵢ = ∂ₜV.v_i(Dᵢ)
        coeffs = collision_cross_section_ice_liquid_coeffs(∂ₜV.particles, Dᵢ)
        integrand = liquid_collision_integrand(N′, ∂ₜV.v_l, m_liq, ρ′_rim, v_i_at_Dᵢ, coeffs)
        bounds = crossing_integral_bounds(liq_bounds, ∂ₜV.v_l, v_i_at_Dᵢ)
        return integrate(integrand, bounds, quad)
    end
    return liquid_integrals
end

"""
    liquid_collision_integrand(N′, v_l, m_liq, ρ′_rim, v_i_at_Dᵢ, coeffs)

Return the integrand `D -> (∂ₜN, ∂ₜm, ∂ₜB)` of [`get_liquid_integrals`](@ref) at one ice diameter.

# Arguments
- `N′`: liquid particle size distribution function `N′(D)`
- `v_l`: liquid terminal velocity function [m/s]
- `m_liq`: liquid particle mass function `m_liq(D)`
- `ρ′_rim`: local rime density, a [`CollisionRimeDensity`](@ref)
- `v_i_at_Dᵢ`: terminal velocity of the ice particle [m/s]
- `coeffs`: cross-section coefficients from [`collision_cross_section_ice_liquid_coeffs`](@ref)
"""
@inline function liquid_collision_integrand(N′, v_l, m_liq, ρ′_rim, v_i_at_Dᵢ, coeffs)
    return D -> begin
        Δv = abs(v_i_at_Dᵢ - v_l(D))
        ∂ₜV = evalpoly(D, coeffs) * Δv  # E = 1, as in `VolumetricCollisionRate`
        ∂ₜN = ∂ₜV * N′(D)
        ∂ₜm = ∂ₜN * m_liq(D)
        ∂ₜB = ∂ₜm / rime_density_at(ρ′_rim, Δv, D)
        return SA.SVector((∂ₜN, ∂ₜm, ∂ₜB))
    end
end

"""
    crossover_diameter(v_target, v_l, D_min, D_max)

Find the diameter `D` in `[D_min, D_max]` where `v_l(D) = v_target`
"""
function crossover_diameter(v_target, v_l::F, D_min, D_max) where {F}
    FT = float(promote_type(typeof(v_target), typeof(D_min), typeof(D_max)))
    f(D) = v_l(D) - v_target
    maxiters = FT === Float32 ? 8 : 10
    sol = RS.find_zero(f,
        RS.BrentsMethod(FT(D_min), FT(D_max)), RS.CompactSolution(),
        FixedIterations{FT}(), maxiters,
    )
    return sol.root
end

"""
    crossing_integral_bounds((D_min, D_max), v_l, v_i_at_Dᵢ)

Return the liquid integration bounds `(D_min, D*, D_max)` split at the fall-speed crossing `D*`.

At `D*` a drop falls as fast as the ice particle, `v_l(D*) = v_i_at_Dᵢ`, and `|v_i_at_Dᵢ - v_l(D)|` is
not smooth.
"""
@inline function crossing_integral_bounds((D_min, D_max), v_l, v_i_at_Dᵢ)
    Dstar = crossover_diameter(v_i_at_Dᵢ, v_l, D_min, D_max)
    return promote(D_min, clamp(Dstar, D_min, D_max), D_max)
end

"""
    collected_liquid(d_c, d_r, vel, state, ρₐ, T)

Return the rates `(; cloud, rain)` at which the ice of `state` collects cloud droplets and raindrops.

The rates of each species are a `NamedTuple` of
- `∂ₜN_col`: collected number [1/m³/s],
- `∂ₜL_col`: collected mass [kg/m³/s],
- `∂ₜB_col`: volume of the collected mass at its local rime density [m³/m³/s].

# Arguments
- `d_c`, `d_r`: size distributions of the cloud droplets and the raindrops,
  [`SD.SizeDistribution`](@ref)
- `vel`: velocity parameterization, e.g. [`CMP.Chen2022VelType`](@ref)
- `state`: [`P3State`](@ref)
- `ρₐ`: air density [kg/m³]
- `T`: temperature [K]
"""
@inline function collected_liquid(d_c, d_r, vel, state, ρₐ, T)
    (; particles, integration, dist) = state
    N′_i = SD.size_distribution(dist)  # N′_i(Dᵢ)
    # NOTE: We assume collision efficiency, shape (spherical), and terminal velocity is the
    #   same for cloud and precipitating liquid particles ⟹ same volumetric collision rate, ∂ₜV
    ∂ₜV = volumetric_collision_rate_integrand(vel, particles, ρₐ)  # ∂ₜV(Dᵢ, Dₗ)
    ρ′_rim = compute_local_rime_density(vel, particles, ρₐ, T)  # ρ′_rim(Dᵢ, Dₗ)
    p = liquid_ice_collision_quantile(eltype(state))
    ice_bounds = velocity_integral_bounds(particles, dist, ∂ₜV.v_i; p)
    return map((; cloud = d_c, rain = d_r)) do d
        m_l(D) = SD.particle_mass(d.particle, D)
        liquid_integrals =
            get_liquid_integrals(SD.size_distribution(d), ∂ₜV, m_l, ρ′_rim, SD.diameter_bounds(d, p), integration)
        (∂ₜN_col, ∂ₜL_col, ∂ₜB_col) = integrate(Dᵢ -> N′_i(Dᵢ) * liquid_integrals(Dᵢ), ice_bounds, integration)
        return (; ∂ₜN_col, ∂ₜL_col, ∂ₜB_col)
    end
end

"""
    liquid_ice_collision_quantile(FT)

Return the quantile `p` of the size distributions at which the liquid-ice collision integrals are cut.

The integrals extend from the quantile `p` to the quantile `1 - p` of the ice, cloud and rain size
distributions, see [`integral_bounds`](@ref).
"""
liquid_ice_collision_quantile(::Type{FT}) where {FT} = UT.real_float_type(FT)(1e-5)

"""
    frozen_fractions(∂ₜL_col_c, ∂ₜL_col_r, V_i, Ñ_i, V_drop, Ñ_r, (; heat_loss, heat_release))

Return the fractions `(; cloud, rain)` of the collected cloud water and rain that freeze.

The heat loss to the air limits the freezing.
The ice freezes at most the rate `C_i = V_i heat_loss / heat_release` [kg/m³/s],
and the raindrops freeze at most the rate `C_r = Ñ_r V_drop heat_loss / heat_release` [kg/m³/s].
The wetness of the ice is the ratio of the mass that it collects to the mass that it can freeze.
It differs for the cloud droplets, `W_c`, and the raindrops, `W_r`:

    W_c = (∂ₜL_col_c + ∂ₜL_col_r / (1 + ∂ₜL_col_r / C_r)) / C_i
    W_r = ∂ₜL_col_c / C_i + ∂ₜL_col_r / (C_i + Ñ_i C_r / Ñ_r)

    cloud = 1 / (1 + W_c^4)^(1/4)
    rain = 1 / ((1 + W_r^4)^(1/4) + ∂ₜL_col_r / C_r)

[Collisions with liquid droplets](@ref P3-collisions) explains these equations.
Nothing freezes for `heat_loss = 0`, and everything freezes for `heat_release = 0`.

# Arguments
- `∂ₜL_col_c`, `∂ₜL_col_r`: collected cloud water and rain [kg/m³/s]
- `V_i`: ventilation integral of the ice [1/m²], see [`ice_ventilation_integral`](@ref)
- `V_drop`: ventilation integral per raindrop [m], the product `D_eq F̄_v` of `Microphysics2M.rain_ventilation`
- `Ñ_i`, `Ñ_r`: numbers of the size distributions of the ice and of the raindrops [1/m³]
- `(; heat_loss, heat_release)`: heat budget of [`freezing_heat_budget`](@ref)
"""
@inline function frozen_fractions(∂ₜL_col_c, ∂ₜL_col_r, V_i, Ñ_i, V_drop, Ñ_r, (; heat_loss, heat_release))
    # The terms of the equations are multiplied by `heat_loss` [W/m], because `C_i` and `C_r` can be zero or infinite:
    # in_drops = heat_loss ∂ₜL_col_r / C_r,  on_ice_c = heat_loss W_c,  on_ice_r = heat_loss W_r
    in_drops = heat_release * UT.guarded_quotient(∂ₜL_col_r, Ñ_r * V_drop)
    ∂ₜL_frz_dry = ∂ₜL_col_r * UT.guarded_quotient(heat_loss, heat_loss + in_drops)  # rain that would freeze in dry growth
    on_ice_c = heat_release * UT.guarded_quotient(∂ₜL_col_c + ∂ₜL_frz_dry, V_i)
    on_ice_r = heat_release * (UT.guarded_quotient(∂ₜL_col_c, V_i) + UT.guarded_quotient(∂ₜL_col_r, V_i + Ñ_i * V_drop))
    return (;
        cloud = UT.guarded_quotient(heat_loss, UT.smooth_maximum(heat_loss, on_ice_c)),
        rain = UT.guarded_quotient(heat_loss, UT.smooth_maximum(heat_loss, on_ice_r) + in_drops),
    )
end

"""
    bulk_liquid_ice_collision_sources(
        cloud, rain, evap, aps, tps, vel, state,
        L_c, N_c, L_r, N_r, ρₐ, T, [V_i],
    )

Compute the bulk rates of the collisions of ice with cloud droplets and raindrops.

# Arguments
- `cloud`, `rain`: [`CMP.ParticleCategory`](@ref) of the cloud droplets and the raindrops
- `evap`: [`CMP.EvaporationSB2006`](@ref), the ventilation of the raindrops
- `aps`: [`CMP.AirProperties`](@ref)
- `tps`: thermodynamics parameters
- `vel`: the velocity parameterization, e.g. [`CMP.Chen2022VelType`](@ref)
- `state`: [`P3State`](@ref)
- `L_c`: cloud liquid water content [kg/m³]
- `N_c`: cloud liquid water number concentration [1/m³]
- `L_r`: rain water content [kg/m³]
- `N_r`: rain number concentration [1/m³]
- `ρₐ`: air density [kg/m³]
- `T`: temperature [K]
- `V_i`: the ventilation integral of [`ice_ventilation_integral`](@ref) [1/m²], evaluated by default

# Returns
A `NamedTuple` of rates of change per volume of air, negative for a loss,
of masses `L` [kg/m³/s], numbers `N` [1/m³/s] and the rime volume `B_rim` [m³/m³/s]:
- `∂ₜL_c`, `∂ₜL_r`, `∂ₜN_c`, `∂ₜN_r`, `∂ₜL_rim`, `∂ₜL_ice`, `∂ₜB_rim`: the sums over the processes.
  The number of the ice particles does not change.
- `∂ₜL_c_riming`, `∂ₜL_r_riming`, `∂ₜN_r_riming`: cloud water and raindrops that freeze on the ice.
- `∂ₜB_rim_riming_c`, `∂ₜB_rim_riming_r`: rime volume from the cloud water and from the rain.
- `∂ₜL_r_shedding`, `∂ₜN_r_shedding`: raindrops from the collected cloud water that does not freeze.
- `∂ₜL_rim_densification`, `∂ₜB_rim_densification`: densification of the rime in wet growth.
"""
@inline function bulk_liquid_ice_collision_sources(
    cloud, rain, evap, aps, tps, vel, state,
    L_c, N_c, L_r, N_r, ρₐ, T, V_i = ice_ventilation_integral(vel, aps, state, ρₐ),
)
    (; τ_wet, ρ_i) = state.particles.params
    D_shd = oftype(ρ_i, 1e-3) # 1mm  # TODO: Externalize this parameter

    d_c = SD.SizeDistribution(cloud, (; L = L_c, N = N_c))
    d_r = SD.SizeDistribution(rain, (; L = L_r, N = N_r))
    collected = collected_liquid(d_c, d_r, vel, state, ρₐ, T)
    (∂ₜL_col_c, ∂ₜL_col_r) = (collected.cloud.∂ₜL_col, collected.rain.∂ₜL_col)

    (; D_eq, F̄_v) = CM2.rain_ventilation(evap, d_r, aps, ρₐ)
    budget = freezing_heat_budget(aps, tps, ρₐ, T)
    f_frz = frozen_fractions(∂ₜL_col_c, ∂ₜL_col_r, V_i, state.dist.ρn, D_eq * F̄_v, d_r.Ñ, budget)

    # Riming: the collected cloud water and rain that freezes
    ∂ₜL_c_riming = -f_frz.cloud * ∂ₜL_col_c
    ∂ₜL_r_riming = -f_frz.rain * ∂ₜL_col_r
    ∂ₜB_rim_riming_c = f_frz.cloud * collected.cloud.∂ₜB_col
    ∂ₜB_rim_riming_r = f_frz.rain * collected.rain.∂ₜB_col
    # The factor N / Ñ applies the loss of drops of the distribution to the drops of the state
    ∂ₜN_r_riming = -f_frz.rain * collected.rain.∂ₜN_col * SD.number_ratio(d_r)

    # Shedding: the cloud water that does not freeze becomes drops of 1 mm.
    # The rain that does not freeze stays unchanged.
    ∂ₜL_r_shedding = ∂ₜL_col_c + ∂ₜL_c_riming
    ∂ₜN_r_shedding = ∂ₜL_r_shedding / SD.particle_mass(rain.particle, D_shd)

    # Densification of rime in wet growth, which needs freezing:
    # relax the rime mass and volume toward `(ρq_ice, ρq_ice / ρ_i)`.
    # The rime volume is that of the particles, whose rime density is limited.
    (; ρq_ice) = state
    (; F_rim, ρ_rim) = state.particles
    B_rim = UT.guarded_quotient(ρq_ice * F_rim, ρ_rim)
    f_wet = ifelse(primal_value(T) < TDI.T_freeze(tps), 1 - f_frz.cloud, zero(f_frz.cloud))
    ∂ₜL_rim_densification = f_wet * ρq_ice * (1 - F_rim) / τ_wet
    ∂ₜB_rim_densification = f_wet * (ρq_ice / ρ_i - B_rim) / τ_wet

    # Liquid phase
    ∂ₜL_c = -∂ₜL_col_c
    ∂ₜL_r = ∂ₜL_r_riming + ∂ₜL_r_shedding
    ∂ₜN_c = -collected.cloud.∂ₜN_col * SD.number_ratio(d_c)
    ∂ₜN_r = ∂ₜN_r_riming + ∂ₜN_r_shedding
    # Ice phase, whose number does not change
    ∂ₜL_ice = -(∂ₜL_c_riming + ∂ₜL_r_riming)
    ∂ₜL_rim = ∂ₜL_ice + ∂ₜL_rim_densification
    ∂ₜB_rim = ∂ₜB_rim_riming_c + ∂ₜB_rim_riming_r + ∂ₜB_rim_densification

    return (;
        ∂ₜL_c, ∂ₜL_r, ∂ₜN_c, ∂ₜN_r, ∂ₜL_rim, ∂ₜL_ice, ∂ₜB_rim,
        ∂ₜL_c_riming, ∂ₜL_r_riming, ∂ₜN_r_riming, ∂ₜB_rim_riming_c, ∂ₜB_rim_riming_r,
        ∂ₜL_r_shedding, ∂ₜN_r_shedding, ∂ₜL_rim_densification, ∂ₜB_rim_densification,
    )
end
