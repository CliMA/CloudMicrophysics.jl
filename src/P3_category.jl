"""
    IceParticle{FT, L}

A P3 ice particle: the laws of the ice, and the rime mass fraction and rime density of its population.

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
