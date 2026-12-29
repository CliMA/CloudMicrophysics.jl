export ExponentialShape, GeneralizedGammaShape, GammaShape
export SphericalParticle, IceParticleLaw, MeanMassLimits, ParticleCategory

"""
    ExponentialShape{FT}

Exponential shape of a size distribution, `φ(δ) = Λ exp(-Λ δ)`, with the scaled diameter `δ = D / Dₓ`.

`Dₓ` is the diameter of a sphere of the mean particle mass, see
[`SizeDistributions.equivalent_diameter`](@ref CloudMicrophysics.SizeDistributions.equivalent_diameter).

# Construction

    ExponentialShape{FT}()

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct ExponentialShape{FT} <: ParametersType
    "Scaled slope `Λ` for spheres, `6^(1/3)` [-]"
    Λ::FT = cbrt(FT(6))
    "Means of `δᵏ` over spheres for `k = 0, …, 9`"
    moment_ratios::NTuple{10, FT} = _moment_ratios(FT(0), FT(1))
end

"""
    GeneralizedGammaShape{FT}

Generalized gamma shape of a size distribution, `φ(δ) = γ Λ / Γ((μ + 1) / γ) (Λ δ)^μ exp(-(Λ δ)^γ)`, with the scaled diameter `δ = D / Dₓ`.

`Dₓ` is the diameter of a sphere of the mean particle mass, as for the [`ExponentialShape`](@ref).
[`SizeDistributions.NormalizedDistribution`](@ref CloudMicrophysics.SizeDistributions.NormalizedDistribution) defines `μ`, `γ` and `Λ`.

`μ` and `γ` are constants of the category, and the stored `Λ` and means hold for spheres only.
For an exponent that depends on the state, see [`GammaShape`](@ref).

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
    "Scaled slope `Λ` for spheres, `(Γ((μ + 4) / γ) / Γ((μ + 1) / γ))^(1/3)` [-]"
    Λ::FT = cbrt(SF.gamma((μ + 4) / γ) / SF.gamma((μ + 1) / γ))
    "Factor `γ / Γ((μ + 1) / γ)` of the shape [-]"
    prefactor::FT = γ / SF.gamma((μ + 1) / γ)
    "Means of `δᵏ` over spheres for `k = 0, …, 9`"
    moment_ratios::NTuple{10, FT} = _moment_ratios(μ, γ)
end

"""
    GammaShape{S}

Gamma shape of a size distribution, `φ(δ) = Λ / Γ(μ + 1) (Λ δ)^μ exp(-Λ δ)`, with a power exponent `μ(λ)` that depends on the slope `λ = Λ / Dₓ`.

It is the [`GeneralizedGammaShape`](@ref) with the tail exponent `γ = 1`, but it stores no constants,
because `μ` and `Λ` depend on the state, see
[`SizeDistributions.normalized_distribution`](@ref CloudMicrophysics.SizeDistributions.normalized_distribution).

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct GammaShape{S <: SlopeLaw} <: ParametersType
    "Law for the power exponent `μ`, a [`SlopeLaw`](@ref)"
    μ_law::S
end

# The means of `δᵏ` over spheres for `k = 0, …, 9`, with `δ = D / Dₓ`, so that the mean of `δ³` is one
function _moment_ratios(μ::FT, γ::FT) where {FT}
    mean_power(k) = SF.gamma((μ + k + 1) / γ) / SF.gamma((μ + 1) / γ)  # mean of (Λ δ)ᵏ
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

The mean particle mass `x̄ = L / N` is limited to `[x_min, x_max]`, and the size distribution has the number `L / x̄`.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct MeanMassLimits{FT} <: ParametersType
    "Lower limit of the mean particle mass [kg]"
    x_min::FT
    "Upper limit of the mean particle mass [kg]"
    x_max::FT
end

"""
    ParticleCategory{P, S, L}

A category of particles, such as the cloud droplets, the raindrops or the ice: its particle, the shape of its size distribution and its limits.

A category holds what does not depend on the state.
[`SizeDistributions.SizeDistribution`](@ref CloudMicrophysics.SizeDistributions.SizeDistribution)
gives the size distribution of a category for given moments.
A state can have several populations of one category, each with its own size distribution.

# Construction

    ParticleCategory(CloudLiquid, toml_dict; [terminal_velocity])
    ParticleCategory(Rain, toml_dict; [terminal_velocity])

return the cloud droplets and the raindrops with the size distributions of [SeifertBeheng2006](@cite), spheres of liquid water.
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

function ParticleCategory(::Type{CloudLiquid}, td::CP.ParamDict; terminal_velocity = StokesRegimeVelType(td))
    (; νc, μc, ρw, x_min, x_max) = make_params(td, name_map(ParticleCategory, CloudLiquid))
    # the distribution in mass f(x) ∝ x^νc exp(-B x^μc), written in diameter
    shape = GeneralizedGammaShape(; μ = 3νc + 2, γ = 3μc)
    particle = SphericalParticle(; ρ = ρw, terminal_velocity)
    return ParticleCategory(particle, shape, MeanMassLimits(; x_min, x_max))
end
function ParticleCategory(::Type{Rain}, td::CP.ParamDict; terminal_velocity = Chen2022VelTypeRain(td))
    (; ρw, x_min, x_max) = make_params(td, name_map(ParticleCategory, Rain))
    particle = SphericalParticle(; ρ = ρw, terminal_velocity)
    return ParticleCategory(particle, ExponentialShape{typeof(ρw)}(), MeanMassLimits(; x_min, x_max))
end
