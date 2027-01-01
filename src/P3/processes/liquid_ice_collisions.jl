"""
    collision_cross_section_ice_liquid_coeffs(rᵢ)
    collision_cross_section_ice_liquid_coeffs(regimes, Dᵢ)

Return the coefficients `(k₀, k₁, k₂)` of the cross section of a collision, a polynomial in the drop diameter `Dₗ`.

The cross section [m²] is

    K(Dᵢ, Dₗ) = π (rᵢ + Dₗ/2)² = k₀ + k₁ Dₗ + k₂ Dₗ²,    k₀ = π rᵢ²,  k₁ = π rᵢ,  k₂ = π/4

where `rᵢ = √(ice_area(regimes, Dᵢ) / π)` is the radius [m] of a circle with the projected area of the ice particle.
The coefficients depend only on the ice particle, so an integral over the drops computes them once.
"""
@inline collision_cross_section_ice_liquid_coeffs(rᵢ::FT) where {FT} =
    (π * rᵢ^2, π * rᵢ, FT(π / 4))
@inline collision_cross_section_ice_liquid_coeffs(regimes, Dᵢ) =
    collision_cross_section_ice_liquid_coeffs(√(ice_area(regimes, Dᵢ) / π))

"""
    collision_cross_section_ice_liquid(regimes, Dᵢ, Dₗ)

Return the cross section `π (rᵢ(Dᵢ) + Dₗ/2)²` [m²] of a collision between an ice particle and a drop.
"""
collision_cross_section_ice_liquid(regimes, Dᵢ, Dₗ) =
    evalpoly(Dₗ, collision_cross_section_ice_liquid_coeffs(regimes, Dᵢ))

"""
    volumetric_collision_rate_integrand(regimes, ρₐ)

Return the volumetric collision rate `∂ₜV(Dᵢ, Dₗ)` [m³/s] of an ice particle and a drop, as a function of their diameters [m].

The rate is `E K |vᵢ - vₗ|` with

- `E`: collision efficiency, which is 1,
- `K`: cross section `π (rᵢ + Dₗ/2)²` [m²], where `rᵢ` is the radius of a circle with the projected area of the ice particle,
- `vᵢ`, `vₗ`: terminal velocities of the ice particle and of the drop [m/s].

The rate times both size distributions is the integrand of the collected number, see [`collected_liquid`](@ref).

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref), whose particle has the terminal velocity laws of the ice and of rain.
  Cloud droplets also fall with the law of rain.
- `ρₐ`: air density [kg/m³]
"""
function volumetric_collision_rate_integrand(regimes, ρₐ)
    v_ice = ice_particle_terminal_velocity(regimes, ρₐ)
    v_liq = CO.particle_terminal_velocity(regimes.particle.law.terminal_velocity.rain, ρₐ)
    return VolumetricCollisionRate(regimes, v_ice, v_liq)
end

"""
    VolumetricCollisionRate(regimes, v_i, v_l)

The volumetric collision rate `(D_ice, D_liq) -> E * K * |vᵢ - vₗ|` [m³/s] of ice-liquid collisions.

See [`volumetric_collision_rate_integrand`](@ref).

# Fields
- `regimes`: [`IceSizeRegimes`](@ref)
- `v_i`, `v_l`: ice and liquid terminal velocity functions [m/s]
"""
struct VolumetricCollisionRate{P, VI, VL} <: Function
    regimes::P
    v_i::VI
    v_l::VL
end
function (∂ₜV::VolumetricCollisionRate)(D_ice::FT, D_liq::FT) where {FT}
    # TODO - Make the collision efficiency a function of Dᵢ and Dₗ,
    # also in `liquid_collision_integrand` and in `particle_collection` of the tables, which assume E = 1
    E = FT(1)
    K = collision_cross_section_ice_liquid(∂ₜV.regimes, D_ice, D_liq)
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
    heat_loss = 2 * (π * (K_therm * ΔT + Lᵥ * D_vapor * Δρᵥ_sat))  # `2π` would be a `Float64`
    heat_release = L_f - TDI.cp_l(tps) * ΔT
    return (; heat_loss = max(heat_loss, 0), heat_release = max(heat_release, 0))
end

"""
    compute_local_rime_density((; T_freeze, ρ_rim_local), regimes, ρₐ, T)

Return the local rime density `ρ′_rim(Dᵢ, Dₗ)` [kg/m³] of an ice particle and a drop, as a function of their diameters [m].

It is the [`CMP.LocalRimeDensity`](@ref) at the ratio

    Rᵢ = 10⁶ Dₗ |vᵢ - vₗ| / (2 (T_freeze - T))

of the impact of the drop, with its diameter in μm, to the degrees below freezing [μm m s⁻¹ °C⁻¹].
`vᵢ` and `vₗ` are the terminal velocities of the ice particle and of the drop [m/s].
At and above the freezing temperature, the density is that of solid ice.
The function applies to all drops.
Its assumptions are in the note on the local rime density of [Collisions with liquid droplets](@ref P3-collisions).

# Arguments
- `(; T_freeze, ρ_rim_local)`: the [`CMP.LiquidIceCollisions`](@ref),
  with the freezing temperature [K] and the [`CMP.LocalRimeDensity`](@ref)
- `regimes`: [`IceSizeRegimes`](@ref), whose particle has the terminal velocity laws of the ice and of rain
- `ρₐ`: air density [kg/m³]
- `T`: temperature [K]
"""
function compute_local_rime_density((; T_freeze, ρ_rim_local), regimes, ρₐ, T)
    T°C = T - T_freeze  # Convert to °C

    v_ice = ice_particle_terminal_velocity(regimes, ρₐ)
    v_liq = CO.particle_terminal_velocity(regimes.particle.law.terminal_velocity.rain, ρₐ)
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
- `ρ′`: `CollisionRimeDensity`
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

Return the function `liquid_integrals(Dᵢ)` of the rates at which one ice particle of diameter `Dᵢ` collects liquid.

It returns an `SVector` of the collected number [1/s], the collected mass [kg/s] and the collected rime volume [m³/s].
For a `VolumetricCollisionRate` and a `CollisionRimeDensity`, the integrals are split at the fall-speed crossing,
see `crossing_integral_bounds`.

# Arguments
- `N′`: liquid particle size distribution function `N′(D)`
- `∂ₜV`: volumetric collision rate integrand function `∂ₜV(Dᵢ, D)`
- `m_liq`: liquid particle mass function `m_liq(D)`
- `ρ′_rim`: local rime density function `ρ′_rim(Dᵢ, D)`
- `liq_bounds`: integration bounds for liquid particles
- `quad`: quadrature rule, a `QuadratureRule`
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
        coeffs = collision_cross_section_ice_liquid_coeffs(∂ₜV.regimes, Dᵢ)
        integrand = liquid_collision_integrand(N′, ∂ₜV.v_l, m_liq, ρ′_rim, v_i_at_Dᵢ, coeffs)
        bounds = crossing_integral_bounds(liq_bounds, ∂ₜV.v_l, v_i_at_Dᵢ)
        return integrate(integrand, bounds, quad)
    end
    return liquid_integrals
end

"""
    liquid_collision_integrand(N′, v_l, m_liq, ρ′_rim, v_i_at_Dᵢ, coeffs)

Return the integrand `D -> (∂ₜN, ∂ₜm, ∂ₜB)` of `get_liquid_integrals` at one ice diameter.

# Arguments
- `N′`: liquid particle size distribution function `N′(D)`
- `v_l`: liquid terminal velocity function [m/s]
- `m_liq`: liquid particle mass function `m_liq(D)`
- `ρ′_rim`: local rime density, a `CollisionRimeDensity`
- `v_i_at_Dᵢ`: terminal velocity of the ice particle [m/s]
- `coeffs`: cross-section coefficients from `collision_cross_section_ice_liquid_coeffs`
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

Return the diameter `D` in `[D_min, D_max]` [m] at which a drop has the terminal velocity `v_l(D) = v_target` [m/s].

If all drops in this range are faster or all are slower than `v_target`,
the result is the end of the range with the nearer velocity.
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

Return the bounds `(D_min, D*, D_max)` [m] of an integral over the drops, split at the fall-speed crossing `D*`.

At `D*`, a drop falls as fast as the ice particle, `v_l(D*) = v_i_at_Dᵢ`, so `|v_i_at_Dᵢ - v_l(D)|` is not smooth there.
Without a crossing, `D*` is at one of the ends, and one of the two intervals is empty.
"""
@inline function crossing_integral_bounds((D_min, D_max), v_l, v_i_at_Dᵢ)
    Dstar = crossover_diameter(v_i_at_Dᵢ, v_l, D_min, D_max)
    return promote(D_min, clamp(Dstar, D_min, D_max), D_max)
end

"""
    collected_liquid(collisions, d_c, d_r, d_i, ρₐ, T, method)

Return the rates `(; cloud, rain)` at which the ice collects cloud droplets and raindrops.

The rates of each species are a `NamedTuple` of
- `∂ₜN_col`: collected number [1/m³/s],
- `∂ₜL_col`: collected mass [kg/m³/s],
- `∂ₜB_col`: volume of the collected mass at its local rime density [m³/m³/s].

# Arguments
- `collisions`: [`CMP.LiquidIceCollisions`](@ref)
- `d_c`, `d_r`, `d_i`: size distributions of the cloud droplets, the raindrops and the ice, [`SD.SizeDistribution`](@ref).
  That of the ice is built with `method`.
- `ρₐ`: air density [kg/m³]
- `T`: temperature [K]
- `method`: how the integrals are evaluated, a `QuadratureRule` or [`P3Tables`](@ref)
"""
@inline function collected_liquid(collisions, d_c, d_r, d_i, ρₐ, T, rule::QuadratureRule)
    regimes = size_regimes(d_i.particle)
    N′_i = SD.size_distribution(d_i)  # N′_i(Dᵢ)
    # NOTE: We assume collision efficiency, shape (spherical), and terminal velocity is the
    #   same for cloud and precipitating liquid particles ⟹ same volumetric collision rate, ∂ₜV
    ∂ₜV = volumetric_collision_rate_integrand(regimes, ρₐ)  # ∂ₜV(Dᵢ, Dₗ)
    ρ′_rim = compute_local_rime_density(collisions, regimes, ρₐ, T)  # ρ′_rim(Dᵢ, Dₗ)
    p = liquid_ice_collision_quantile(eltype(regimes))
    ice_bounds = velocity_integral_bounds(regimes, d_i, ∂ₜV.v_i; p)
    # The rates at which the ice collects the liquid with the size distribution `d`
    function collected(d)
        m_l(D) = SD.particle_mass(d.particle, D)
        liquid_integrals =
            get_liquid_integrals(SD.size_distribution(d), ∂ₜV, m_l, ρ′_rim, SD.diameter_bounds(d, p), rule)
        (∂ₜN_col, ∂ₜL_col, ∂ₜB_col) = integrate(Dᵢ -> N′_i(Dᵢ) * liquid_integrals(Dᵢ), ice_bounds, rule)
        return (; ∂ₜN_col, ∂ₜL_col, ∂ₜB_col)
    end
    return (; cloud = collected(d_c), rain = collected(d_r))
end

"""
    liquid_ice_collision_quantile(FT)

Return the fraction `p` of the particles that the collision integrals leave out at each end of a size distribution.

The bounds follow from `p` with [`velocity_integral_bounds`](@ref) for the ice,
and with [`SD.diameter_bounds`](@ref) for the cloud droplets and the raindrops.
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
        processes, d_c, d_r, d_i, aps, tps, ρₐ, T, method,
        V_i = ice_ventilation_integral(processes.ice_ventilation, d_i, aps, ρₐ, method),
    )

Compute the bulk rates of the collisions of ice with cloud droplets and raindrops.

The processes are riming, shedding and densification, see [Collisions with liquid droplets](@ref P3-collisions).

# Arguments
- `processes`: [`CMP.Microphysics2MProcesses`](@ref) with P3 ice.
  The function uses its fields `liquid_ice_collisions` and `ice_ventilation`,
  and `evaporation` for the ventilation of the raindrops.
- `d_c`, `d_r`, `d_i`: size distributions of the cloud droplets, the raindrops and the ice, [`SD.SizeDistribution`](@ref).
  That of the ice is built with `method`.
- `aps`: [`CMP.AirProperties`](@ref)
- `tps`: thermodynamics parameters
- `ρₐ`: air density [kg/m³]
- `T`: temperature [K]
- `method`: how the integrals are evaluated, a `QuadratureRule` or [`P3Tables`](@ref)
- `V_i`: ventilation integral of the ice [1/m²], evaluated if it is not given

# Returns
A `NamedTuple` of the rates of change of masses `L` [kg/m³/s], numbers `N` [1/m³/s] and the rime volume `B_rim` [m³/m³/s].
A loss is negative, and the number of ice particles does not change.
- `∂ₜL_c`, `∂ₜL_r`, `∂ₜN_c`, `∂ₜN_r`, `∂ₜL_rim`, `∂ₜL_ice`, `∂ₜB_rim`: sums over the processes.
- `∂ₜL_c_riming`, `∂ₜL_r_riming`, `∂ₜN_r_riming`: cloud water and raindrops that freeze on the ice.
- `∂ₜB_rim_riming_c`, `∂ₜB_rim_riming_r`: rime volume from the cloud water and from the rain.
- `∂ₜL_r_shedding`, `∂ₜN_r_shedding`: raindrops from the collected cloud water that does not freeze.
- `∂ₜL_rim_densification`, `∂ₜB_rim_densification`: densification of the rime in wet growth.
"""
@inline function bulk_liquid_ice_collision_sources(
    processes, d_c, d_r, d_i, aps, tps, ρₐ, T, method,
    V_i = ice_ventilation_integral(processes.ice_ventilation, d_i, aps, ρₐ, method),
)
    (; evaporation, liquid_ice_collisions) = processes
    (; τ_wet) = liquid_ice_collisions
    (; ρ_i) = d_i.particle.law
    D_shd = oftype(ρ_i, 1e-3) # 1mm  # TODO: Externalize this parameter

    collected = collected_liquid(liquid_ice_collisions, d_c, d_r, d_i, ρₐ, T, method)
    (∂ₜL_col_c, ∂ₜL_col_r) = (collected.cloud.∂ₜL_col, collected.rain.∂ₜL_col)

    (; D_eq, F̄_v) = CM2.rain_ventilation(evaporation, d_r, aps, ρₐ)
    budget = freezing_heat_budget(aps, tps, ρₐ, T)
    f_frz = frozen_fractions(∂ₜL_col_c, ∂ₜL_col_r, V_i, d_i.Ñ, D_eq * F̄_v, d_r.Ñ, budget)

    # Riming: the collected cloud water and rain that freeze
    ∂ₜL_c_riming = -f_frz.cloud * ∂ₜL_col_c
    ∂ₜL_r_riming = -f_frz.rain * ∂ₜL_col_r
    ∂ₜB_rim_riming_c = f_frz.cloud * collected.cloud.∂ₜB_col
    ∂ₜB_rim_riming_r = f_frz.rain * collected.rain.∂ₜB_col
    # The factor N / Ñ applies the loss of drops of the distribution to the drops of the state
    ∂ₜN_r_riming = -f_frz.rain * collected.rain.∂ₜN_col * SD.number_ratio(d_r)

    # Shedding: the cloud water that does not freeze becomes drops of 1 mm.
    # The rain that does not freeze stays unchanged.
    ∂ₜL_r_shedding = ∂ₜL_col_c + ∂ₜL_c_riming
    ∂ₜN_r_shedding = ∂ₜL_r_shedding / SD.particle_mass(d_r.particle, D_shd)

    # Densification of rime in wet growth, only below the freezing temperature:
    # relax the rime mass and volume toward `(L, L / ρ_i)`
    (; L) = d_i
    (; F_rim, ρ_rim) = d_i.particle
    # The rime volume at the rime density of the particle, which is limited.
    # It differs from that of the state if the rime density of the state is outside the limits.
    B_rim = UT.guarded_quotient(L * F_rim, ρ_rim)
    f_wet = ifelse(UT.primal_value(T) < TDI.T_freeze(tps), 1 - f_frz.cloud, zero(f_frz.cloud))
    ∂ₜL_rim_densification = f_wet * L * (1 - F_rim) / τ_wet
    ∂ₜB_rim_densification = f_wet * (L / ρ_i - B_rim) / τ_wet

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
