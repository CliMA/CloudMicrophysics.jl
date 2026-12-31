###
### P3 terminal velocity functions
###

# `ParametersP3` stores the aspect-ratio choice, but the functor methods need `ϕᵢ`,
# which is defined in this module, so the methods are defined here.
@inline (::CMP.Oblate)(particles, D) = cbrt(ϕᵢ(particles, D))
@inline (::CMP.NoAspectRatio)(particles, D) = one(D)

# Callable returned by `ice_particle_terminal_velocity`: piecewise small/large-ice
# Chen 2022 velocity at the volume-equivalent diameter of the solid ice, scaled by the
# aspect-ratio factor from `particles.params`. `D_cutoff` is a volume-equivalent diameter.
struct P3IceParticleVelocityFunctor{FT, VS, VL, S} <: Function
    v_term_small::VS
    v_term_large::VL
    D_cutoff::FT
    particles::S
end
@inline function (f::P3IceParticleVelocityFunctor)(D)
    D_eq = solid_ice_diameter(f.particles, D)
    vₜ = ifelse(D_eq <= f.D_cutoff, f.v_term_small(D_eq), f.v_term_large(D_eq))
    return vₜ * f.particles.params.aspect_ratio(f.particles, D)
end

# Terminal velocity of an ice particle from its Best number `X = 2 m g D² / (A ρₐ ν²)`, with the
# kinematic viscosity `ν = η / ρₐ` of the air density
struct P3BestNumberVelocityFunctor{FT, V, P} <: Function
    velocity_params::V
    particles::P
    ρₐ::FT
end
@inline function (f::P3BestNumberVelocityFunctor)(D)
    (; η_air, grav, δ₀, C₀) = f.velocity_params
    ν_air = η_air / f.ρₐ
    m = ice_mass(f.particles, D)
    A = ice_area(f.particles, D)
    X = 2 * m * grav * D^2 / (A * f.ρₐ * ν_air^2)
    # √(1 + y) - 1 = y / (√(1 + y) + 1), without cancellation for the small `y` of small particles
    y = 4 * sqrt(X) / (δ₀^2 * sqrt(C₀))
    Re = δ₀^2 / 4 * (y / (sqrt(1 + y) + 1))^2
    v = ν_air * Re / D
    return ifelse(D > 0, v, zero(v))
end

"""
    velocity_breakpoints(v_term)

Return the diameters where the terminal-velocity closure `v_term` changes functional form.

Integrals with `v_term` in the integrand place these on subinterval boundaries,
see [`velocity_integral_bounds`](@ref).
"""
velocity_breakpoints(f::P3IceParticleVelocityFunctor) = (maximum_dimension(f.particles, f.D_cutoff),)
velocity_breakpoints(::P3BestNumberVelocityFunctor) = ()
velocity_breakpoints(::CO.Chen2022VelocityCurve) = ()

"""
    ice_particle_terminal_velocity(velocity_params, particles, ρₐ)

Return the terminal velocity `v_term(D)` of an ice particle of maximum dimension `D`.

For [`CMP.Chen2022VelType`](@ref), the velocity is that of a spheroid of solid ice with the mass and the projected area of the particle.
It is evaluated at the volume-equivalent diameter [`solid_ice_diameter`](@ref) and scaled by the
aspect-ratio factor selected by `particles.params.aspect_ratio`.

For [`CMP.MitchellHeymsfield2005VelType`](@ref), the velocity follows from the Best number of the
mass and the projected area of the particle. It does not use the aspect ratio.

# Arguments
 - `velocity_params`: A [`CMP.Chen2022VelType`](@ref) or [`CMP.MitchellHeymsfield2005VelType`](@ref)
 - `particles`: A [`P3Particles`](@ref)
 - `ρₐ`: Air density [kg/m³]
"""
@inline function ice_particle_terminal_velocity(velocity_params, particles, ρₐ)
    (; small_ice, large_ice) = velocity_params
    D_cutoff = small_ice.cutoff
    (; ρ_i) = particles.params
    v_term_small = CO.particle_terminal_velocity(small_ice, ρₐ, ρ_i)
    v_term_large = CO.particle_terminal_velocity(large_ice, ρₐ, ρ_i)
    return P3IceParticleVelocityFunctor(v_term_small, v_term_large, D_cutoff, particles)
end
@inline ice_particle_terminal_velocity(velocity_params::CMP.MitchellHeymsfield2005VelType, particles, ρₐ) =
    P3BestNumberVelocityFunctor(velocity_params, particles, ρₐ)

# Integrand of `ice_terminal_velocities`: `(N′, N′ v, N′ m, N′ m v)` at diameter `D`
struct P3VelocityIntegrand{N, V, P} <: Function
    N′::N
    v_term::V
    particles::P
end
@inline function (f::P3VelocityIntegrand)(D)
    N′ = f.N′(D)
    v = f.v_term(D)
    m = ice_mass(f.particles, D)
    return SA.SVector(N′, N′ * v, N′ * m, N′ * m * v)
end

"""
    ice_terminal_velocities(velocity_params, state, ρₐ; [p])

Return the number- and mass-weighted mean terminal velocities of the ice size distribution.

The velocities are

- `v_n = ∫ N′(D) v(D) dD / ∫ N′(D) dD`, the number-weighted velocity [m/s],
- `v_m = ∫ N′(D) m(D) v(D) dD / ∫ N′(D) m(D) dD`, the mass-weighted velocity [m/s].

All four integrals come from one quadrature over the size distribution, so each velocity is a
weighted mean of `v(D)` over the quadrature nodes. Both are zero without ice number.

# Arguments
- `velocity_params`: [`CMP.Chen2022VelType`](@ref)
- `state`: [`P3State`](@ref)
- `ρₐ`: air density [kg/m³]

# Keyword arguments
- `p`: tolerance parameter for the integral bounds, see [`integral_bounds`](@ref). Default is 1e-6.

# Returns
- `(; v_n, v_m)`: the number- and mass-weighted velocities [m/s]
"""
function ice_terminal_velocities(velocity_params, state, ρₐ; p = eltype(state)(1e-6))
    (; particles, integration, dist) = state
    v_term = ice_particle_terminal_velocity(velocity_params, particles, ρₐ)
    N′ = SD.size_distribution(dist)
    bnds = velocity_integral_bounds(particles, dist, v_term; p)
    (∫N′, ∫N′v, ∫N′m, ∫N′mv) = integrate(P3VelocityIntegrand(N′, v_term, particles), bnds, integration)
    return (; v_n = UT.guarded_quotient(∫N′v, ∫N′), v_m = UT.guarded_quotient(∫N′mv, ∫N′m))
end
