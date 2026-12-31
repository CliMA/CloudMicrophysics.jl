"""
    IceParticle{FT, L}

A P3 ice particle: the laws of the ice, and the rime mass fraction and rime density of its population.

The mass, the area and the terminal velocity of a particle follow from [`P3Particles`](@ref)`(particle)`,
which adds the thresholds between the size regimes.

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

@inline SD.equivalent_density(particle::IceParticle) = particle.law.ρ_i

P3Particles((; law, F_rim, ρ_rim)::IceParticle) = P3Particles(law, F_rim, ρ_rim)

# The rime volume moves to the nearest value with a rime density within its limits, as in `P3State`
@inline function SD.particle_from_moments(law::CMP.IceParticleLaw, moments)
    (L, L_rim, B_rim) = map(UT.clamp_to_nonneg, promote(moments.L, moments.L_rim, moments.B_rim))
    B_rim_admissible = UT.nearest_admissible_b(L_rim, B_rim, law.ρ_rim_min, law.ρ_i)
    F_rim = min(UT.rime_mass_fraction(L_rim, L), 1 - eps(typeof(FD.value(L))))
    ρ_rim = min(UT.rime_density(L_rim, B_rim_admissible), law.ρ_i)
    return IceParticle(law, promote(F_rim, ρ_rim)...)
end

function CMP.ParticleCategory(params::CMP.ParametersP3; terminal_velocity)
    (; mass, area, ρ_i, aspect_ratio, slope) = params
    ρ_rim_min = first(rime_density_bounds(params))
    D_th = get_D_th(mass, ρ_i)
    particle = CMP.IceParticleLaw(; mass, area, ρ_i, ρ_rim_min, D_th, aspect_ratio, terminal_velocity)
    shape = CMP.GammaShape(; μ_law = slope)
    (m_min, m_max) = (ice_mean_particle_mass_min(params), ice_mean_particle_mass_max(params))
    return CMP.ParticleCategory(particle, shape, CMP.MeanMassLimits(; m_min, m_max))
end

"""
    IceDistribution

A [`SizeDistribution`](@ref CloudMicrophysics.SizeDistributions.SizeDistribution) of P3 ice.
"""
const IceDistribution = SD.SizeDistribution{<:IceParticle, <:CMP.GammaShape}

"""
    SlopeSolve()

The method of [`SizeDistributions.normalized_distribution`](@ref CloudMicrophysics.SizeDistributions.normalized_distribution) that finds the slope of the ice with a root solve.
"""
struct SlopeSolve end

"""
    normalized_distribution(d::IceDistribution, solver::SlopeSolve)

Solve for the scaled slope `λ̂` and the power exponent `μ` of the ice, and return its [`SizeDistributions.NormalizedDistribution`](@ref CloudMicrophysics.SizeDistributions.NormalizedDistribution).

The average mass of the particles of the distribution is the mean particle mass of `d`.
Ice is at most as dense as solid ice, so `λ̂` is at most that of solid spheres, `((μ + 1) (μ + 2) (μ + 3))^(1/3)`.
The slope `λ = λ̂ / D_eq` is constant under differentiation.
"""
function SD.normalized_distribution(d::IceDistribution, ::SlopeSolve)
    (; μ_law) = d.shape
    FT = eltype(d.particle.law)
    particles = _primal_particles(P3Particles(d.particle))
    D_eq = SD.equivalent_diameter(d)
    μ_max = _largest_μ(μ_law)
    logλ_max = log(cbrt((μ_max + 1) * (μ_max + 2) * (μ_max + 3)) / FD.value(D_eq))
    logλ = _solve_logλ(particles, μ_law, map(FT, (log(FD.value(d.m̄)), 2, logλ_max))...)
    μ = get_μ(μ_law, logλ)
    return SD.NormalizedDistribution(μ, 1, promote(exp(logλ) * D_eq, exp(-SF.loggamma(μ + 1)))...)
end
@inline _largest_μ((; μ_max)::Union{CMP.SlopePowerLaw, CMP.SmoothSlopePowerLaw}) = μ_max
@inline _largest_μ((; μ)::CMP.SlopeConstant) = μ

@inline SD.particle_mass(particle::IceParticle, D) = ice_mass(P3Particles(particle), D)
