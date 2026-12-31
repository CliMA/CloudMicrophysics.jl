export ExponentialShape, GeneralizedGammaShape, GammaShape
export SphericalParticle, IceParticleLaw, MeanMassLimits, ParticleCategory

"""
    ExponentialShape{FT}

Exponential shape of a size distribution, `N̂′(D̂) = λ̂ exp(-λ̂ D̂)`, with the scaled diameter `D̂ = D / D_eq`.

`N̂′(D̂)` is the fraction of the particles per interval of `D̂`.
`D_eq` is the diameter of a sphere of the mean particle mass,
[`SizeDistributions.equivalent_diameter`](@ref CloudMicrophysics.SizeDistributions.equivalent_diameter).

# Construction

    ExponentialShape{FT}()

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct ExponentialShape{FT} <: ParametersType
    "Scaled slope `λ̂` for spheres, `6^(1/3)` [-]"
    λ̂::FT = cbrt(FT(6))
    "Means of `D̂ᵏ` over spheres for `k = 0, …, 9`"
    moment_ratios::NTuple{10, FT} = _moment_ratios(FT(0), FT(1))
end

"""
    GeneralizedGammaShape{FT}

Generalized gamma shape of a size distribution, with exponents `μ` and `γ` that do not depend on the state.

The fraction of the particles per interval of the scaled diameter `D̂ = D / D_eq` is

    N̂′(D̂) = γ λ̂ / Γ((μ + 1) / γ) (λ̂ D̂)^μ exp(-(λ̂ D̂)^γ)

`D_eq` is the diameter of a sphere of the mean particle mass, as for the [`ExponentialShape`](@ref).
[`SizeDistributions.NormalizedDistribution`](@ref CloudMicrophysics.SizeDistributions.NormalizedDistribution) explains `μ`, `γ` and `λ̂`.

The stored `λ̂` and the stored means hold for spheres only.
For a power exponent that depends on the state, see [`GammaShape`](@ref).

# Construction

    GeneralizedGammaShape(; μ, γ)

The other fields are constants that follow from the exponents.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct GeneralizedGammaShape{FT} <: ParametersType
    "Power exponent [-]"
    μ::FT
    "Tail exponent [-], positive"
    γ::FT
    "Scaled slope `λ̂` for spheres, `(Γ((μ + 4) / γ) / Γ((μ + 1) / γ))^(1/3)` [-]"
    λ̂::FT = cbrt(SF.gamma((μ + 4) / γ) / SF.gamma((μ + 1) / γ))
    "Factor `γ / Γ((μ + 1) / γ)` of the shape [-]"
    prefactor::FT = γ / SF.gamma((μ + 1) / γ)
    "Means of `D̂ᵏ` over spheres for `k = 0, …, 9`"
    moment_ratios::NTuple{10, FT} = _moment_ratios(μ, γ)
end

"""
    GammaShape{S}

Gamma shape of the size distribution of P3 ice, with a power exponent `μ(λ)` that depends on the slope `λ`.

The fraction of the particles per interval of the scaled diameter `D̂ = D / D_eq` is

    N̂′(D̂) = λ̂ / Γ(μ + 1) (λ̂ D̂)^μ exp(-λ̂ D̂),    λ̂ = λ D_eq

It is the [`GeneralizedGammaShape`](@ref) with the tail exponent `γ = 1`.
It stores only the law for `μ`, because `μ` and `λ̂` depend on the state.
For a size distribution that is built with a quadrature rule,
[`SizeDistributions.normalized_distribution`](@ref CloudMicrophysics.SizeDistributions.normalized_distribution) gives both.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct GammaShape{S <: SlopeLaw} <: ParametersType
    "Law for the power exponent `μ`, a [`SlopeLaw`](@ref)"
    μ_law::S
end

# The means of `D̂ᵏ` over spheres for `k = 0, …, 9`, with `D̂ = D / D_eq`, so that the mean of `D̂³` is one
function _moment_ratios(μ::FT, γ::FT) where {FT}
    mean_power(k) = SF.gamma((μ + k + 1) / γ) / SF.gamma((μ + 1) / γ)  # mean of (λ̂ D̂)ᵏ
    return ntuple(i -> mean_power(i - 1) / mean_power(3)^(FT(i - 1) / 3), Val(10))
end

"""
    SphericalParticle{FT, V}

A sphere of uniform density `ρ` that falls with the terminal velocity law `terminal_velocity`.

A particle of diameter `D` has the volume `(π / 6) D³` and the mass `ρ (π / 6) D³`.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct SphericalParticle{FT, V} <: ParametersType
    "Density [kg/m³]"
    ρ::FT
    "Terminal velocity law, such as [`StokesRegimeVelType`](@ref) or [`Chen2022VelTypeRain`](@ref)"
    terminal_velocity::V
end

"""
    IceParticleLaw{FT, AR, V}

The laws of a P3 ice particle, which hold for every rime mass fraction and rime density.

With the rime mass fraction and the rime density, they give one particle,
[`P3Scheme.IceParticle`](@ref CloudMicrophysics.P3Scheme.IceParticle).

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct IceParticleLaw{FT, AR <: AspectRatio, V} <: ParametersType
    "Mass-size relation, a [`MassPowerLaw`](@ref)"
    mass::MassPowerLaw{FT}
    "Area-size relation, an [`AreaPowerLaw`](@ref)"
    area::AreaPowerLaw{FT}
    "Density of solid ice [kg/m³], the largest rime density"
    ρ_i::FT
    "Smallest rime density [kg/m³]"
    ρ_rim_min::FT
    "Largest diameter of the ice particles that are solid spheres [m]"
    D_th::FT
    "Aspect-ratio factor of the terminal velocity, an [`AspectRatio`](@ref)"
    aspect_ratio::AR
    "Terminal velocity law, a [`Chen2022VelType`](@ref) or a [`MitchellHeymsfield2005VelType`](@ref)"
    terminal_velocity::V
end

"""
    MeanMassLimits{FT}

Limits of the mean particle mass of a category.

For a state with the mass `L` and the number `N` of the particles per volume of air,
the mean particle mass `m̄` of the size distribution is `L / N`, limited to `[m_min, m_max]`.
The size distribution has the mass `L` and the number `Ñ = L / m̄`.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct MeanMassLimits{FT} <: ParametersType
    "Lower limit of the mean particle mass [kg]"
    m_min::FT
    "Upper limit of the mean particle mass [kg]"
    m_max::FT
end

"""
    ParticleCategory{P, S, L}

A category of particles, such as the cloud droplets, the raindrops or the ice.

It has the properties of one particle, the shape of the size distribution and the limits of the mean particle mass.
None of them depends on the state.
[`SizeDistributions.SizeDistribution`](@ref CloudMicrophysics.SizeDistributions.SizeDistribution)
gives the size distribution of a category for given moments.
A state can have several populations of one category, each with its own size distribution.

# Construction

    ParticleCategory(CloudLiquid, toml_dict; terminal_velocity = StokesRegimeVelType(toml_dict))
    ParticleCategory(Rain, toml_dict; terminal_velocity = Chen2022VelTypeRain(toml_dict))

return the cloud droplets and the raindrops,
which are spheres of liquid water with the size distributions of [SeifertBeheng2006](@cite).
With a float type `FT` in place of `toml_dict`, they have the default parameters in this type.
The keyword `terminal_velocity` sets their terminal velocity law,
by default [`StokesRegimeVelType`](@ref) for the cloud droplets and [`Chen2022VelTypeRain`](@ref) for the raindrops.

    ParticleCategory(params::ParametersP3; terminal_velocity)

returns the P3 ice of the parameters `params`, with the terminal velocity law `terminal_velocity`,
a [`Chen2022VelType`](@ref) or a [`MitchellHeymsfield2005VelType`](@ref).

    ParticleCategory(particle, shape, limits)

returns the category of the given particle, shape and limits.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct ParticleCategory{P, S, L} <: ParametersType
    "Properties of one particle, a [`SphericalParticle`](@ref) or an [`IceParticleLaw`](@ref)"
    particle::P
    "Shape of the size distribution, an [`ExponentialShape`](@ref), a [`GeneralizedGammaShape`](@ref) or a [`GammaShape`](@ref)"
    shape::S
    "Limits of the mean particle mass, a [`MeanMassLimits`](@ref)"
    limits::L
end

ParticleCategory(particles::Type{<:Union{CloudLiquid, Rain}}, ::Type{FT}; kw...) where {FT <: AbstractFloat} =
    ParticleCategory(particles, CP.create_toml_dict(FT); kw...)
function ParticleCategory(::Type{CloudLiquid}, td::CP.ParamDict; terminal_velocity = StokesRegimeVelType(td))
    (; νc, μc, ρw, m_min, m_max) = make_params(td, name_map(ParticleCategory, CloudLiquid))
    # SB2006 give the number per interval of the drop mass m, ∝ m^νc exp(-B m^μc).
    # With m ∝ D³ and dm ∝ D² dD, the number per interval of the diameter is ∝ D^(3νc + 2) exp(-B′ D^(3μc)).
    shape = GeneralizedGammaShape(; μ = 3νc + 2, γ = 3μc)
    particle = SphericalParticle(; ρ = ρw, terminal_velocity)
    return ParticleCategory(particle, shape, MeanMassLimits(; m_min, m_max))
end
function ParticleCategory(::Type{Rain}, td::CP.ParamDict; terminal_velocity = Chen2022VelTypeRain(td))
    (; ρw, m_min, m_max) = make_params(td, name_map(ParticleCategory, Rain))
    particle = SphericalParticle(; ρ = ρw, terminal_velocity)
    return ParticleCategory(particle, ExponentialShape{typeof(ρw)}(), MeanMassLimits(; m_min, m_max))
end
