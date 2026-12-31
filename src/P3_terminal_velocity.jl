###
### P3 terminal velocity functions
###

# `ParametersP3` stores the aspect-ratio choice, but the functor methods need `ϕᵢ`,
# which is defined in this module, so the methods are defined here.
@inline (::CMP.Oblate)(regimes, D) = cbrt(ϕᵢ(regimes, D))
@inline (::CMP.NoAspectRatio)(regimes, D) = one(D)

# Callable returned by `ice_particle_terminal_velocity`:
# piecewise small/large-ice Chen 2022 velocity at the volume-equivalent diameter of the solid ice,
# scaled by the aspect-ratio factor of the particle.
# `D_cutoff` is a volume-equivalent diameter.
struct P3IceParticleVelocityFunctor{FT, VS, VL, S} <: Function
    v_term_small::VS
    v_term_large::VL
    D_cutoff::FT
    regimes::S
end
@inline function (f::P3IceParticleVelocityFunctor)(D)
    D_eq = solid_ice_diameter(f.regimes, D)
    vₜ = ifelse(D_eq <= f.D_cutoff, f.v_term_small(D_eq), f.v_term_large(D_eq))
    return vₜ * f.regimes.particle.law.aspect_ratio(f.regimes, D)
end

# Terminal velocity of an ice particle from its Best number `X = 2 m g D² / (A ρₐ ν²)`, with the
# kinematic viscosity `ν = η / ρₐ` of the air density
struct P3BestNumberVelocityFunctor{FT, V, P} <: Function
    velocity_params::V
    regimes::P
    ρₐ::FT
end
@inline function (f::P3BestNumberVelocityFunctor)(D)
    (; η_air, grav, δ₀, C₀) = f.velocity_params
    ν_air = η_air / f.ρₐ
    m = ice_mass(f.regimes, D)
    A = ice_area(f.regimes, D)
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
velocity_breakpoints(f::P3IceParticleVelocityFunctor) = (maximum_dimension(f.regimes, f.D_cutoff),)
velocity_breakpoints(::P3BestNumberVelocityFunctor) = ()

"""
    ice_particle_terminal_velocity(regimes, ρₐ)

Return the function `v_term(D)` that gives the terminal velocity [m/s] of an ice particle of maximum dimension `D` [m].

The field `terminal_velocity` of the [`CMP.IceParticleLaw`](@ref) of the particle selects the law:

- [`CMP.Chen2022VelType`](@ref): the velocity of a spheroid of solid ice with the mass and the projected area of the particle.
  It is evaluated at the volume-equivalent diameter [`solid_ice_diameter`](@ref),
  and multiplied by the factor of the field `aspect_ratio` of the same laws, an [`CMP.AspectRatio`](@ref).
- [`CMP.MitchellHeymsfield2005VelType`](@ref): the velocity from the Best number,
  which depends on the mass and the projected area of the particle. It does not use the aspect ratio.

See [Terminal Velocity](@ref P3-terminal-velocity).

# Arguments
 - `regimes`: [`IceSizeRegimes`](@ref)
 - `ρₐ`: Air density [kg/m³]
"""
@inline ice_particle_terminal_velocity(regimes, ρₐ) =
    _ice_particle_terminal_velocity(regimes.particle.law.terminal_velocity, regimes, ρₐ)

@inline function _ice_particle_terminal_velocity((; small_ice, large_ice), regimes, ρₐ)
    D_cutoff = small_ice.cutoff
    (; ρ_i) = regimes.particle.law
    v_term_small = CO.particle_terminal_velocity(small_ice, ρₐ, ρ_i)
    v_term_large = CO.particle_terminal_velocity(large_ice, ρₐ, ρ_i)
    return P3IceParticleVelocityFunctor(v_term_small, v_term_large, D_cutoff, regimes)
end
@inline _ice_particle_terminal_velocity(velocity_params::CMP.MitchellHeymsfield2005VelType, regimes, ρₐ) =
    P3BestNumberVelocityFunctor(velocity_params, regimes, ρₐ)

# Integrand of `ice_terminal_velocities`: `(N′, N′ v, N′ m, N′ m v)` at diameter `D`
struct P3VelocityIntegrand{N, V, P} <: Function
    N′::N
    v_term::V
    regimes::P
end
@inline function (f::P3VelocityIntegrand)(D)
    N′ = f.N′(D)
    v = f.v_term(D)
    m = ice_mass(f.regimes, D)
    return SA.SVector(N′, N′ * v, N′ * m, N′ * m * v)
end

"""
    ice_terminal_velocities(d, ρₐ, method)

Return the number- and mass-weighted mean terminal velocities `(; v_n, v_m)` [m/s] of the ice size distribution.

The velocities are

- `v_n = ∫ N′(D) v(D) dD / ∫ N′(D) dD`, the number-weighted velocity,
- `v_m = ∫ N′(D) m(D) v(D) dD / ∫ N′(D) m(D) dD`, the mass-weighted velocity,

with the velocity `v(D)` of [`ice_particle_terminal_velocity`](@ref) and the mass `m(D)` of a particle.
Both are zero without ice.

# Arguments
- `d`: size distribution of the ice, a [`SD.SizeDistribution`](@ref) built with `method`
- `ρₐ`: air density [kg/m³]
- `method`: how the integrals are evaluated, a `QuadratureRule` or [`P3Tables`](@ref)
"""
function ice_terminal_velocities(d, ρₐ, rule::QuadratureRule)
    regimes = size_regimes(d.particle)
    v_term = ice_particle_terminal_velocity(regimes, ρₐ)
    bnds = velocity_integral_bounds(regimes, d, v_term; p = ice_integral_quantile(eltype(regimes)))
    # One quadrature for all four integrals makes each velocity a weighted mean of `v(D)` at the nodes
    (∫N′, ∫N′v, ∫N′m, ∫N′mv) = integrate(P3VelocityIntegrand(SD.size_distribution(d), v_term, regimes), bnds, rule)
    return (; v_n = UT.guarded_quotient(∫N′v, ∫N′), v_m = UT.guarded_quotient(∫N′mv, ∫N′m))
end
