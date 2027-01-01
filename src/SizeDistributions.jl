"""
    SizeDistributions

Size distributions of categories of particles, their moments and their quantiles.
"""
module SizeDistributions

import DocStringExtensions
import LogExpFunctions as LEF
import SpecialFunctions as SF

import ..Utilities as UT
import ..Parameters as CMP
import ..Common as CO

export SizeDistribution, size_distribution

"""
    SizeDistribution{P, S, FT}

The size distribution `N′(D)` of the particles of a category, for a given mass and number.

`N′(D)` [1/m⁴] is the number of particles per volume of air and per interval of the diameter `D`.
It is a shape `N̂′`, scaled with the number `Ñ` and the mean particle mass `m̄` of the distribution:

    N′(D) = Ñ N̂′(D̂) / D_eq,    D̂ = D / D_eq

- `D_eq` is the diameter of a sphere of the mass `m̄`, the [`equivalent_diameter`](@ref).
- `N̂′` is the [`normalized_distribution`](@ref), which is the same for all moments if the particles are spheres.

A hat marks a quantity that is scaled with `D_eq` and `Ñ`.

# Construction

    SizeDistribution(category, (; L, N))
    SizeDistribution(category, (; L, N, L_rim, B_rim))

returns the distribution of the `category`, a [`CMP.ParticleCategory`](@ref), for the moments of a state.
The moments are amounts per volume of air:
- `L`: mass of the particles [kg/m³]
- `N`: number of the particles [1/m³]
- `L_rim`, `B_rim`: rime mass [kg/m³] and rime volume [m³/m³], only for P3 ice

The distribution has the mass `L` of the state, but its number can differ from `N`:
- The mean particle mass `m̄` is `L / N`, limited to `[m_min, m_max]` of the category, [`CMP.MeanMassLimits`](@ref).
- The number is `Ñ = L / m̄`, which is `N` where `L / N` is within these limits.
- Where `L` is below `ϵ_numerics`, the particles are absent, see [`UT.is_absent`](@ref), and `N′(D)` is zero.
  `m̄` and `Ñ` are then those of the mass `ϵ_numerics`, so that they stay finite.

A process removes particles of the state, so [`number_ratio`](@ref) scales a number sink of the distribution.

    SizeDistribution(category, moments, method)

returns the distribution for the `method` that evaluates the integrals over it.
The `method` matters only for P3 ice, whose slope and power exponent `μ` follow from the moments with a solve:
- For a quadrature rule, the constructor solves for both.
  The field `shape` is then `N̂′`, a [`NormalizedDistribution`](@ref).
- For lookup tables, the constructor returns the distribution without a `method`,
  because the tables need only the mean particle mass and the rime.

For P3 ice, a distribution without a quadrature rule has no slope,
so [`slope`](@ref), [`size_distribution`](@ref) and the moments in the diameter throw an `ArgumentError`.

# Fields
$(DocStringExtensions.FIELDS)
"""
struct SizeDistribution{P, S, FT}
    "Properties of one particle, such as a [`CMP.SphericalParticle`](@ref), from [`particle_from_moments`](@ref)"
    particle::P
    "Shape of the distribution: the law of the category, such as a [`CMP.ExponentialShape`](@ref), or `N̂′`"
    shape::S
    "Mass concentration of the state [kg/m³], at least zero"
    L::FT
    "Number concentration of the state [1/m³], at least zero"
    N::FT
    "Number concentration of the distribution [1/m³]"
    Ñ::FT
    "Mean particle mass of the distribution [kg]"
    m̄::FT
end

Base.broadcastable(d::SizeDistribution) = tuple(d)

@inline function SizeDistribution((; particle, shape, limits)::CMP.ParticleCategory, moments::NamedTuple)
    # the limits take part in the promotion,
    # so that `ϵ` is the threshold that `is_absent` applies to the stored `L`
    (L, N, m_min, m_max) =
        promote(UT.clamp_to_nonneg(moments.L), UT.clamp_to_nonneg(moments.N), limits.m_min, limits.m_max)
    ϵ = UT.ϵ_numerics(L)
    L_present = max(L, ϵ)
    m̄ = clamp(L_present / max(N, ϵ), m_min, m_max)
    # Within the limits, `L_present / m̄` is `N` only up to rounding,
    # so `N` itself gives the distribution exactly the number of the state
    Ñ = ifelse((m_min < m̄) & (m̄ < m_max), N, L_present / m̄)
    return SizeDistribution(particle_from_moments(particle, moments), shape, L, N, Ñ, m̄)
end

@inline SizeDistribution(category::CMP.ParticleCategory, moments::NamedTuple, method) =
    SizeDistribution(category, moments)

"""
    particle_from_moments(particle, moments)

Return the properties of one particle of a population with the moments `moments`.

`particle` is the particle of the category, which does not depend on the state.
For a [`CMP.SphericalParticle`](@ref), the function returns it unchanged.
For P3 ice, it adds the rime mass fraction and the rime density.
"""
@inline particle_from_moments(particle::CMP.SphericalParticle, moments) = particle

"""
    ExponentialDistribution

A [`SizeDistribution`](@ref) of the shape [`CMP.ExponentialShape`](@ref), such as that of the raindrops.
"""
const ExponentialDistribution = SizeDistribution{<:Any, <:CMP.ExponentialShape}

"""
    is_absent(d::SizeDistribution)

Return whether the particles of `d` are treated as absent, because their mass `L` is below `ϵ_numerics`.
"""
@inline UT.is_absent(d::SizeDistribution) = UT.is_absent(d.L)

"""
    number_ratio(d::SizeDistribution)

Return the ratio `N / Ñ` of the number of the state to the number of the distribution `d`.

A number sink of the distribution, times this ratio, is the number sink of the state.
Where the particles are absent, the sinks of the distribution are zero and the ratio is finite, so the product is zero.
"""
@inline number_ratio((; N, Ñ)::SizeDistribution) = N / Ñ

"""
    equivalent_diameter(particle, m)
    equivalent_diameter(d::SizeDistribution)

Return the diameter `D_eq = (6 m / (π ρ))^(1/3)` [m] of a sphere of the mass `m` [kg].

The density `ρ` of the sphere is the [`equivalent_density`](@ref) of the particle.
For a size distribution `d`, `m` is its mean particle mass `m̄`, and `D_eq` is the scale of the distribution.

- For a drop, `D_eq` is the diameter of the drop.
- For P3 ice, `D_eq` is the diameter of the solid ice sphere of the same mass,
  while the diameter `D` of an ice particle is its maximum dimension.
"""
@inline equivalent_diameter(particle, m) = cbrt(_equivalent_diameter_cubed(particle, m))
@inline equivalent_diameter((; particle, m̄)::SizeDistribution) = equivalent_diameter(particle, m̄)
@inline _equivalent_diameter_cubed(particle, m) = m * (6 / (π * equivalent_density(particle)))

"""
    equivalent_density(particle)

Return the density [kg/m³] of the sphere that defines the [`equivalent_diameter`](@ref).

It is the density of a [`CMP.SphericalParticle`](@ref), and the density of solid ice for P3 ice.
"""
@inline equivalent_density(particle::CMP.SphericalParticle) = particle.ρ

"""
    NormalizedDistribution{M, G, FT}

Normalized size distribution `N̂′(D̂)`, the probability density of the scaled diameter `D̂ = D / D_eq`.

The object is a function of `D̂`, with the [`equivalent_diameter`](@ref) `D_eq` of the size distribution as the scale:

    N̂′(D̂) = c λ̂ (λ̂ D̂)^μ exp(-(λ̂ D̂)^γ),    c = γ / Γ((μ + 1) / γ)

Its integral over a range of `D̂` is the fraction of the particles in that range, so its integral over all `D̂` is one.
It has three parameters, all dimensionless:
- The power exponent `μ` sets the number of small particles, `N̂′ ∝ D̂^μ`.
  Most of the literature calls it the shape parameter.
- The tail exponent `γ` sets how fast the number of large particles decreases.
- The scaled slope `λ̂ = λ D_eq` sets where this decrease starts.

The symbols `μ` and `γ` are those of [PettyHuang2011](@cite).

# Fields
$(DocStringExtensions.FIELDS)
"""
struct NormalizedDistribution{M, G, FT}
    "Power exponent"
    μ::M
    "Tail exponent"
    γ::G
    "Scaled slope"
    λ̂::FT
    "Prefactor `c = γ / Γ((μ + 1) / γ)`"
    prefactor::FT
end

@inline ((; μ, γ, λ̂, prefactor)::NormalizedDistribution)(D̂) = prefactor * λ̂ * exp(LEF.xlogy(μ, λ̂ * D̂) - (λ̂ * D̂)^γ)

"""
    normalized_distribution(d::SizeDistribution)

Return the normalized size distribution `N̂′(D̂)` of `d`, a [`NormalizedDistribution`](@ref).

- For spheres, it is a constant of the category.
- For P3 ice, `d` must be built with a quadrature rule, `SizeDistribution(category, moments, rule)`.
  Otherwise the function throws an `ArgumentError`.
"""
@inline normalized_distribution((; shape)::SizeDistribution) = _normalized_distribution(shape)
@inline _normalized_distribution(N̂′::NormalizedDistribution) = N̂′
@inline _normalized_distribution((; λ̂)::CMP.ExponentialShape) = NormalizedDistribution(0, 1, λ̂, one(λ̂))
@inline _normalized_distribution((; μ, γ, λ̂, prefactor)::CMP.GeneralizedGammaShape) =
    NormalizedDistribution(μ, γ, λ̂, prefactor)
_normalized_distribution(::CMP.GammaShape) = throw(
    ArgumentError(
        "the size distribution of the ice has no solved shape, build it with `SizeDistribution(category, moments, rule)`",
    ),
)

"""
    slope(d::SizeDistribution)

Return the slope `λ = λ̂ / D_eq` [1/m] of the size distribution `d`.

`λ̂` is the scaled slope of its [`normalized_distribution`](@ref), and `D_eq` is its [`equivalent_diameter`](@ref).
For an exponential distribution, `1 / λ` is the mean diameter.
"""
@inline slope(d::SizeDistribution) = normalized_distribution(d).λ̂ / equivalent_diameter(d)

"""
    size_distribution(d::SizeDistribution)

Return the size distribution `d` as a function `N′(D)` [1/m⁴] of the diameter `D` [m].

The function is `N′(D) = Ñ N̂′(D / D_eq) / D_eq`, and zero for all `D` where the particles are absent.
`N̂′` is the [`normalized_distribution`](@ref) of `d`, and `D_eq` is its [`equivalent_diameter`](@ref).
For a power exponent `μ > 0`, the derivatives of `N′(D)` with respect to the moments are defined only for `D > 0`.
"""
@inline function size_distribution(d::SizeDistribution)
    (; μ, γ, prefactor) = normalized_distribution(d)
    λ = slope(d)
    N₀ = d.Ñ * λ * prefactor
    absent = UT.is_absent(d)
    function N′(D)
        v = N₀ * exp(LEF.xlogy(μ, λ * D) - (λ * D)^γ)
        return ifelse(absent, zero(v), v)
    end
    return N′
end
@inline function size_distribution(d::ExponentialDistribution)
    λ = slope(d)
    N₀ = ifelse(UT.is_absent(d), zero(d.Ñ), d.Ñ * λ)
    N′(D) = N₀ * exp(-λ * D)
    return N′
end

"""
    moment(N̂′::NormalizedDistribution, k)

Return the mean of `D̂ᵏ` over the particles, `∫ D̂ᵏ N̂′(D̂) dD̂ = Γ((μ + k + 1) / γ) / Γ((μ + 1) / γ) λ̂^(-k)`.
"""
@inline moment((; μ, γ, λ̂)::NormalizedDistribution, k) =
    exp(SF.loggamma((μ + k + 1) / oftype(λ̂, γ)) - SF.loggamma((μ + 1) / oftype(λ̂, γ)) - k * log(λ̂))

"""
    diameter_moment(d::SizeDistribution, k)

Return the `k`-th moment of the size distribution `d` in the diameter, `∫ Dᵏ N′(D) dD` [m^k/m³].

The moment is the number `Ñ` times the [`mean_diameter_power`](@ref), which states the possible values of `k`.
It is zero where the particles are absent.
"""
@inline function diameter_moment(d::SizeDistribution, k)
    # the number multiplies first,
    # so that the derivatives of high moments of small droplets stay in the range of `Float32`
    M = _scaled_diameter_power(d.Ñ, d, k)
    return ifelse(UT.is_absent(d), zero(M), M)
end

"""
    mean_diameter_power(d::SizeDistribution, k)

Return the mean of `Dᵏ` [m^k] over the particles of the size distribution `d`.

It is `⟨D̂ᵏ⟩ D_eqᵏ`, with the [`equivalent_diameter`](@ref) `D_eq`,
and with the mean `⟨D̂ᵏ⟩` of the power of the scaled diameter `D̂ = D / D_eq` over the particles.

- For spheres, `k` is an integer from 0 to 6, and `⟨D̂ᵏ⟩` is a constant of the shape.
- For P3 ice, `k` is any number `k ≥ 0`, and `d` must be built with a quadrature rule.
"""
@inline mean_diameter_power(d::SizeDistribution, k) = _scaled_diameter_power(one(d.m̄), d, k)

# `A` times the mean of `Dᵏ` over the particles, `A ⟨D̂ᵏ⟩ D_eqᵏ`.
@inline _scaled_diameter_power(A, d::SizeDistribution{<:Any, <:NormalizedDistribution}, k) =
    A * moment(d.shape, k) * equivalent_diameter(d)^k
# Ice without a solved shape has no moments in the diameter: `normalized_distribution` throws the `ArgumentError`
_scaled_diameter_power(A, d::SizeDistribution{<:Any, <:CMP.GammaShape}, k) = normalized_distribution(d)

# For a literal `k`, the loops and the branch resolve at compile time.
# Only multiplications remain, and one cube root unless `k` is a multiple of 3.
# `A` multiplies first, to keep the products in the range of `Float32`.
@inline function _scaled_diameter_power(A, d::SizeDistribution, k)
    D_eq³ = _equivalent_diameter_cubed(d.particle, d.m̄)
    (n, r) = divrem(k, 3)  # D_eqᵏ = (D_eq³)ⁿ D_eqʳ
    M = A * d.shape.moment_ratios[k + 1]  # A ⟨D̂ᵏ⟩
    # multiply by (D_eq³)ⁿ
    for _ in 1:n
        M *= D_eq³
    end
    r == 0 && return M  # no cube root for k = 0, 3, 6
    # multiply by D_eqʳ
    D_eq = cbrt(D_eq³)
    for _ in 1:r
        M *= D_eq
    end
    return M
end

"""
    mass_moment(d::SizeDistribution, n)

Return the `n`-th moment in the particle mass, `∫ m(D)ⁿ N′(D) dD` [kg^n/m³], of a size distribution `d` of spheres.

`m(D)` is the [`particle_mass`](@ref), and `n` is an integer from 0 to 3.
The moment is `rₙ Ñ m̄ⁿ`, with the constant `rₙ` of the shape from `mass_moment_ratio`.
It is zero where the particles are absent.
In `Float32`, the third moment of small cloud droplets can lie below the smallest normal number.
"""
@inline function mass_moment(d::SizeDistribution, n)
    # the number multiplies first, because `m̄ⁿ` alone can be below the range of `Float32`
    M = mass_moment_ratio(d, n) * d.Ñ
    for _ in 1:n
        M *= d.m̄
    end
    return ifelse(UT.is_absent(d), zero(M), M)
end

"""
    mass_moment_ratio(d::SizeDistribution, n)

Return the mean `rₙ` of `(m / m̄)ⁿ` over the spheres of the size distribution `d`, with the particle mass `m`.

`n` is an integer from 0 to 3.
The mass of a sphere is `m̄ D̂³`, so `rₙ` is the mean of `D̂³ⁿ`, a constant of the shape.
It is one for `n = 0` and `n = 1`, and `(3n)! / 6ⁿ` for the exponential distribution.
"""
@inline mass_moment_ratio(d::SizeDistribution{<:CMP.SphericalParticle}, n) = d.shape.moment_ratios[3n + 1]  # m / m̄ = D̂³

"""
    diameter_bounds(d::SizeDistribution, p)

Return the two diameters [m] below which the fractions `p` and `1 - p` of the particles of `d` lie.

`p` must be at least the machine epsilon.
For a smaller `p`, `1 - p` can round to one, and the upper bound of an exponential distribution is then infinite.
Where the particles are absent, the bounds are those of the mass `ϵ_numerics`.
"""
function diameter_bounds(d::SizeDistribution, p)
    (; μ, γ) = normalized_distribution(d)
    λ = slope(d)
    # `(λ D)^γ` has a gamma distribution of shape `(μ + 1) / γ`
    inv_γ = one(UT.real_float_type(typeof(λ))) / γ  # `γ` of the ice is an integer
    diameter(P, Q) = UT.gamma_inc_inv((μ + 1) / γ, P, Q)^inv_γ / λ
    return (diameter(p, 1 - p), diameter(1 - p, p))
end
function diameter_bounds(d::ExponentialDistribution, p)
    D_mean = 1 / slope(d)
    return (exponential_quantile(D_mean, p), exponential_quantile(D_mean, 1 - p))
end

"""
    particle_mass(particle::CMP.SphericalParticle, D)

Return the mass `ρ (π / 6) D³` [kg] of a sphere of the diameter `D` [m], with the density `ρ` of the `particle`.
"""
@inline particle_mass(particle::CMP.SphericalParticle, D) = particle.ρ * CO.volume_sphere_D(D)

"""
    exponential_quantile(D_mean, Y)

Return the diameter `D = -D_mean log(1 - Y)` below which the fraction `Y` of the particles lies.

The size distribution is exponential, `N′(D) ∝ exp(-D / D_mean)`, with the mean diameter `D_mean`.
The function returns `NaN` if `Y` is outside `[0, 1]`, or if `D_mean` is not positive.
"""
function exponential_quantile(D_mean, Y)
    T = UT.promote_typeof(float(D_mean), float(Y))  # the type of the quantile
    ((0 ≤ Y ≤ 1) & (D_mean > 0)) || return T(NaN)
    logquantile = log(D_mean) + LEF.cloglog(Y)  # log(D), with cloglog(Y) = log(-log(1 - Y))
    return exp(logquantile)
end

end # module SizeDistributions
