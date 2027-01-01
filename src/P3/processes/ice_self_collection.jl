"""
    ice_self_collection(d, ρₐ, method)

Compute the rate of change `(; ∂ₜN_ice)` of the ice number by self-collection (aggregation).

`∂ₜN_ice` [1/m³/s] is at most zero, and it is zero for a state without ice mass or without ice number.
It is the rate of change of the number `Ñ` of the size distribution, times the [`SD.number_ratio`](@ref) `N / Ñ`,
so that it applies to the number `N` of the state.
The ice mass, the rime mass and the rime volume do not change.

See [Self-collection](@ref P3-self-collection).

# Arguments
- `d`: size distribution of the ice, a [`SD.SizeDistribution`](@ref) built with `method`
- `ρₐ`: air density [kg/m³]
- `method`: how the integral is evaluated, a `QuadratureRule` or [`P3Tables`](@ref)
"""
@inline function ice_self_collection(d, ρₐ, rule::QuadratureRule)
    regimes = size_regimes(d.particle)
    N′_i = SD.size_distribution(d)
    v_ice = ice_particle_terminal_velocity(regimes, ρₐ)

    p = eps(UT.real_float_type(eltype(regimes)))
    ice_bounds = velocity_integral_bounds(regimes, d, v_ice; p)

    function inner_integral(D_1)
        v1 = v_ice(D_1)
        r1 = r_eff_ice(regimes, D_1)
        # Volumetric collision rate integrand: E · K · |v₁ − v₂| · N′(D₂)
        # where E = 1 (collision efficiency),
        #       K = π (r₁ + r₂)² is the geometric collision cross-section,
        #       |v₁ − v₂| is the differential sedimentation speed,
        #       r = √(A/π) is the effective radius from projected ice area A.
        integrand = D_2 -> begin
            v2 = v_ice(D_2)
            r2 = r_eff_ice(regimes, D_2)
            K = π * (r1 + r2)^2                    # collision cross section
            return K * abs(v1 - v2) * N′_i(D_2)     # E = 1 implied
        end
        # Integrate over D_2 ≥ D_1, so the triangle counts each unordered particle pair once.
        # The |v1 - v2| cusp at D_2 = D_1 is then an end point of the inner integral.
        rate_at_D1 = integrate(integrand, map(D -> max(D, D_1), ice_bounds), rule)
        return rate_at_D1 * N′_i(D_1)
    end

    total_rate = integrate(inner_integral, ice_bounds, rule)

    return (; ∂ₜN_ice = -total_rate * SD.number_ratio(d))
end
