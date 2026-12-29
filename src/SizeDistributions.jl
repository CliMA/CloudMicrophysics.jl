"""
    SizeDistributions

Size distributions of categories of particles.
"""
module SizeDistributions

import DocStringExtensions
import LogExpFunctions as LEF
import SpecialFunctions as SF

import ..Utilities as UT
import ..Parameters as CMP
import ..DistributionTools: size_distribution

export SizeDistribution, size_distribution

"""
    SizeDistribution{P, S, FT}

Size distribution of a category of particles for given moments, `n(D) dD = N̄ φ(δ) dδ` with the scaled diameter `δ = D / Dₓ`.

It holds the number `N̄` and the mean particle mass `x̄`, which sets the scale `Dₓ`, the [`equivalent_diameter`](@ref).
It holds the particle of these moments, [`particle_from_moments`](@ref), and the shape law of the category.
[`normalized_distribution`](@ref) gives the function `φ`, which is the same for all moments if the particles are spheres.

# Construction

    SizeDistribution(category, (; L, N))
    SizeDistribution(category, (; L, N, L_rim, B_rim))

returns the distribution of the [`CMP.ParticleCategory`](@ref) `category` with the mass `L` [kg/m³] and the number `N` [1/m³] of the particles, both per volume of air.
P3 ice also needs its rime mass `L_rim` [kg/m³] and its rime volume `B_rim` [m³/m³].
Its mean particle mass `x̄` is `L / N` limited to `[x_min, x_max]` of the category, [`CMP.MeanMassLimits`](@ref),
and its number `N̄ = L / x̄` keeps the mass `L`.
Where `L` is below `ϵ_numerics`, the particles are absent, see [`UT.is_absent`](@ref):
`n(D)` is zero, and `x̄` and `N̄` are those of the mass `ϵ_numerics`, so that they stay finite.

The number `N` of the state may differ from `N̄`.
Sinks of the number apply to the particles of the state,
so a sink of the distribution is scaled by [`number_ratio`](@ref).

# Fields
$(DocStringExtensions.FIELDS)
"""
struct SizeDistribution{P, S, FT}
    "Properties of one particle, such as a [`CMP.SphericalParticle`](@ref)"
    particle::P
    "Shape of the distribution, such as a [`CMP.ExponentialShape`](@ref)"
    shape::S
    "Mass concentration of the state [kg/m³], at least zero"
    L::FT
    "Number concentration of the state [1/m³], at least zero"
    N::FT
    "Number concentration of the distribution [1/m³]"
    N̄::FT
    "Mean particle mass [kg]"
    x̄::FT
end

Base.broadcastable(d::SizeDistribution) = tuple(d)

@inline function SizeDistribution((; particle, shape, limits)::CMP.ParticleCategory, moments::NamedTuple)
    # the limits take part in the promotion, so that `ϵ` is the threshold that `is_absent` applies to the stored `L`
    (L, N, x_min, x_max) =
        promote(UT.clamp_to_nonneg(moments.L), UT.clamp_to_nonneg(moments.N), limits.x_min, limits.x_max)
    ϵ = UT.ϵ_numerics(L)
    L_present = max(L, ϵ)
    x̄ = clamp(L_present / max(N, ϵ), x_min, x_max)
    N̄ = L_present / x̄  # the distribution holds the mass of the state
    return SizeDistribution(particle_from_moments(particle, moments), shape, L, N, N̄, x̄)
end

"""
    particle_from_moments(particle, moments)

Return the properties of one particle of a population with the moments `moments`, given the `particle` of its category.

A [`CMP.SphericalParticle`](@ref) does not depend on the moments.
"""
@inline particle_from_moments(particle::CMP.SphericalParticle, moments) = particle

"""
    ExponentialDistribution

A [`SizeDistribution`](@ref) of the shape [`CMP.ExponentialShape`](@ref), such as that of the raindrops.
"""
const ExponentialDistribution = SizeDistribution{<:Any, <:CMP.ExponentialShape}

"""
    is_absent(d::SizeDistribution)

Return whether the particles of the size distribution `d` are treated as absent, because their mass `L` is below `ϵ_numerics`.
"""
@inline UT.is_absent(d::SizeDistribution) = UT.is_absent(d.L)

"""
    number_ratio(d::SizeDistribution)

Return the ratio `N / N̄` of the number of the state to the number of the distribution `d`.

A sink of the number of the distribution, times this ratio, is the sink of the number of the state.
Without particles, the ratio is finite and has no meaning, because the sinks of the distribution are zero.
"""
@inline number_ratio((; N, N̄)::SizeDistribution) = N / N̄

"""
    equivalent_diameter(d::SizeDistribution)

Return `Dₓ = (6 x̄ / (π ρ))^(1/3)` [m], the diameter of a sphere of the mean particle mass `x̄` with the density `ρ` of the solid or liquid particle.

It is the scale of the size distribution, and for ice the solid-equivalent diameter of the mean particle.
The diameter `D` of a particle is its maximum dimension.
"""
@inline equivalent_diameter((; particle, x̄)::SizeDistribution) = cbrt(x̄ * (6 / (π * equivalent_density(particle))))

"""
    equivalent_density(particle)

Return the density [kg/m³] of the sphere that defines the [`equivalent_diameter`](@ref).
"""
@inline equivalent_density(particle::CMP.SphericalParticle) = particle.ρ

"""
    NormalizedDistribution{M, G, FT}

Normalized size distribution `φ(δ) = c Λ (Λ δ)^μ exp(-(Λ δ)^γ)`, the probability density of the scaled diameter `δ = D / Dₓ`, with the prefactor `c = γ / Γ((μ + 1) / γ)`.

`φ(δ) dδ` is the fraction of the particles with a scaled diameter in `dδ`.
`φ` integrates to one, and its integral over a range of `δ` is the fraction of the particles in that range.
`φ` has three parameters, all dimensionless:
- the power exponent `μ`, which sets the number of small particles, `φ ∝ δ^μ`; most of the literature calls it the shape parameter,
- the tail exponent `γ`, which sets how fast the number of large particles decreases,
- the scaled slope `Λ = λ Dₓ`, which sets where this decrease starts.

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
    Λ::FT
    "`γ / Γ((μ + 1) / γ)`"
    prefactor::FT
end

@inline ((; μ, γ, Λ, prefactor)::NormalizedDistribution)(δ) = prefactor * Λ * exp(LEF.xlogy(μ, Λ * δ) - (Λ * δ)^γ)

"""
    normalized_distribution(d::SizeDistribution)

Return the normalized size distribution `φ(δ)`, the probability density of the scaled diameter `δ = D / Dₓ`.

It is a [`NormalizedDistribution`](@ref). For spheres, it is a constant of the category.
"""
@inline normalized_distribution((; shape)::SizeDistribution{<:CMP.SphericalParticle}) = _normalized_distribution(shape)
@inline _normalized_distribution((; Λ)::CMP.ExponentialShape) = NormalizedDistribution(0, 1, Λ, one(Λ))
@inline _normalized_distribution((; μ, γ, Λ, prefactor)::CMP.GeneralizedGammaShape) =
    NormalizedDistribution(μ, γ, Λ, prefactor)

"""
    slope(d::SizeDistribution, [φ])

Return the slope `λ = Λ / Dₓ` [1/m] of the size distribution `d` with the [`NormalizedDistribution`](@ref) `φ`, by default the [`normalized_distribution`](@ref) of spheres.

For an exponential distribution, `1 / λ` is the mean diameter.
"""
@inline slope(d::SizeDistribution, φ = normalized_distribution(d)) = φ.Λ / equivalent_diameter(d)

"""
    size_distribution(d::SizeDistribution, [φ])

Return `n(D) = N̄ φ(D / Dₓ) / Dₓ`, the size distribution `d` as a function of the diameter `D` [m], in [1/m⁴].

`φ` is the [`NormalizedDistribution`](@ref) of `d`, by default the [`normalized_distribution`](@ref) of spheres.
"""
@inline function size_distribution(d::SizeDistribution, φ = normalized_distribution(d))
    (; μ, γ, prefactor) = φ
    λ = slope(d, φ)
    N₀ = d.N̄ * λ * prefactor
    absent = UT.is_absent(d)
    function n(D)
        v = N₀ * exp(LEF.xlogy(μ, λ * D) - (λ * D)^γ)
        return ifelse(absent, zero(v), v)
    end
    return n
end
@inline function size_distribution(d::ExponentialDistribution)
    λ = slope(d)
    N₀ = ifelse(UT.is_absent(d), zero(d.N̄), d.N̄ * λ)
    n(D) = N₀ * exp(-λ * D)
    return n
end

"""
    moment(φ::NormalizedDistribution, k)

Return the mean of `δᵏ` over the particles, `∫ δᵏ φ(δ) dδ = Γ((μ + k + 1) / γ) / Γ((μ + 1) / γ) Λ^(-k)`.
"""
@inline moment((; μ, γ, Λ)::NormalizedDistribution, k) =
    exp(SF.loggamma((μ + k + 1) / oftype(Λ, γ)) - SF.loggamma((μ + 1) / oftype(Λ, γ)) - k * log(Λ))

end # module SizeDistributions
