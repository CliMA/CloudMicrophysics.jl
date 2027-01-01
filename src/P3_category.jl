# TODO: Add the liquid fraction `F_liq` to `IceParticle`
"""
    IceParticle{FT, L}

A P3 ice particle: the laws of the ice, and the rime mass fraction and rime density of its population.

It is the field `particle` of a size distribution of the ice.
The functions of the maximum dimension `D`, such as [`ice_mass`](@ref),
take its [`size_regimes`](@ref) instead of the particle.

# Fields
$(FIELDS)
"""
struct IceParticle{FT, L <: CMP.IceParticleLaw}
    "Laws of the ice particle, a [`CMP.IceParticleLaw`](@ref)"
    law::L
    "Rime mass fraction [-]"
    F_rim::FT
    "Rime density [kg/m³]"
    ρ_rim::FT
end

@inline SD.equivalent_density(law::CMP.IceParticleLaw) = law.ρ_i
@inline SD.equivalent_density(particle::IceParticle) = SD.equivalent_density(particle.law)

IceParticle(law::CMP.IceParticleLaw, F_rim, ρ_rim) = IceParticle(law, promote(F_rim, ρ_rim)...)

# The rime volume moves to the nearest value with a rime density within its limits
@inline function SD.particle_from_moments(law::CMP.IceParticleLaw, moments)
    (L, L_rim, B_rim) = map(UT.clamp_to_nonneg, promote(moments.L, moments.L_rim, moments.B_rim))
    B_rim_admissible = UT.nearest_admissible_b(L_rim, B_rim, law.ρ_rim_min, law.ρ_i)
    F_rim = min(UT.rime_mass_fraction(L_rim, L), 1 - eps(typeof(FD.value(L))))
    # The quotient can exceed `ρ_i` by rounding.
    # `ρ_rim ≤ ρ_i` gives `ρ_g ≤ ρ_i`, and so the order `D_th ≤ D_gr` of the size regimes.
    ρ_rim = min(UT.rime_density(L_rim, B_rim_admissible), law.ρ_i)
    return IceParticle(law, F_rim, ρ_rim)
end

# The laws of the parameters `params`.
# Without a `terminal_velocity`, they give the mass, the area and the aspect ratio of a particle, but no fall speed.
function CMP.IceParticleLaw(params::CMP.ParametersP3; terminal_velocity = nothing)
    (; mass, area, ρ_i, aspect_ratio) = params
    ρ_rim_min = params.ρ_rim_local(one(ρ_i))  # the smallest local rime density
    D_th = get_D_th(mass, ρ_i)
    return CMP.IceParticleLaw(; mass, area, ρ_i, ρ_rim_min, D_th, aspect_ratio, terminal_velocity)
end

# The smallest mean particle mass is that of a newly nucleated crystal, a sphere of solid ice of diameter `D_nuc`.
function CMP.ParticleCategory(params::CMP.ParametersP3; terminal_velocity)
    (; slope, ρ_i, D_nuc, m_max) = params
    limits = CMP.MeanMassLimits(; m_min = ρ_i * CO.volume_sphere_D(D_nuc), m_max)
    return CMP.ParticleCategory(CMP.IceParticleLaw(params; terminal_velocity), CMP.GammaShape(; μ_law = slope), limits)
end

const IceCategory = CMP.ParticleCategory{<:CMP.IceParticleLaw}

"""
    IceDistribution

A [`SizeDistribution`](@ref CloudMicrophysics.SizeDistributions.SizeDistribution) of P3 ice.
"""
const IceDistribution = SD.SizeDistribution{<:IceParticle}

@inline function SD.SizeDistribution(
    category::IceCategory, moments::NamedTuple, ::QuadratureRule,
)
    d = SD.SizeDistribution(category, moments)
    return SD.SizeDistribution(d.particle, solve_shape(d), d.L, d.N, d.Ñ, d.m̄)
end

"""
    solve_shape(d::IceDistribution)

Return the [`SD.NormalizedDistribution`](@ref) of the ice for the mean particle mass and the rime of `d`.

The function solves for the slope `λ` between the bounds of [`logλ_bounds`](@ref),
with the exponent `μ(λ)` of [`get_μ`](@ref).
`λ` and `μ` are constant under differentiation with respect to the state.

# Arguments
- `d`: `IceDistribution` built without a quadrature rule, whose field `shape` is the [`CMP.GammaShape`](@ref) of the ice
"""
function solve_shape(d::IceDistribution)
    (; μ_law) = d.shape
    (; law, F_rim, ρ_rim) = d.particle
    regimes = size_regimes(IceParticle(law, FD.value(F_rim), FD.value(ρ_rim)))
    D_eq = SD.equivalent_diameter(d)
    logm̄ = log(FD.value(d.m̄))
    (lo, hi) = logλ_bounds(μ_law, FD.value(D_eq))
    # The rime and the mean mass of a state can have different float types
    FT = promote_type(eltype(regimes), typeof(logm̄))
    logλ = _solve_logλ(regimes, μ_law, FT(logm̄), FT(lo), FT(hi))
    μ = get_μ(μ_law, logλ)
    λ̂ = exp(logλ) * D_eq
    prefactor = exp(-SF.loggamma(μ + 1))  # γ / Γ((μ + 1) / γ) with γ = 1
    return SD.NormalizedDistribution(μ, 1, promote(λ̂, prefactor)...)
end
@inline SD.particle_mass(particle::IceParticle, D) = ice_mass(size_regimes(particle), D)
