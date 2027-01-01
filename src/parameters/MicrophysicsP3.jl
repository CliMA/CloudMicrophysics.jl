export ParametersP3
export MassPowerLaw, AreaPowerLaw, SlopePowerLaw, SmoothSlopePowerLaw, SlopeConstant, VentilationFactor

### ----------------------------- ###
### --- SUB-PARAMETERIZATIONS --- ###
### ----------------------------- ###

"""
    MassPowerLaw{FT}

Parameters for mass(size) relation.

The mass law is that of [BrownFrancis1995](@cite), from measurements of ice grown by vapor diffusion and aggregation
in midlatitude cirrus, for the maximum dimension of the particles as converted by [Hogan2012](@cite).

A part of the [`ParametersP3`](@ref) parameter set.

# Construction

    MassPowerLaw(toml_dict; α_va = 0.0121)

`β_va` is the ClimaParams parameter `BF1995_mass_exponent_beta`.
The ClimaParams parameter `BF1995_mass_coeff_alpha` is not used. It holds for the mean dimension of the particles.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct MassPowerLaw{FT} <: ParametersType
    "Coefficient in mass(size) relation [`kg m^(-β_va)`]"
    α_va::FT
    "Coefficient in mass(size) relation [`-`]"
    β_va::FT
end
function MassPowerLaw(toml_dict::CP.ParamDict; α_va = 0.0121)
    (; β_va) = make_params(toml_dict, name_map(MassPowerLaw))
    FT = CP.float_type(toml_dict)
    return MassPowerLaw{FT}(; α_va, β_va)
end

"""
    AreaPowerLaw{FT}

Parameters for area(size) relation.

```math
A(D) = γ D^σ
```

where `γ` and `σ` are coefficients in area(size) for ice side plane, column, bullet,
and planar polycrystal aggregates. Values are from Mitchell (1996) [Mitchell1996](@cite)

A part of the [`ParametersP3`](@ref) parameter set.

!!! note
    The `M1996_area_coeff_gamma` parameter is provided in the cgs units of Mitchell (1996),
    [`cm^(2-σ)`], but the `γ` field is stored in SI units of [`m^(2-σ)`], as the P3 Fortran
    converts it (`aas` of `create_p3_lookupTable_1.f90`).

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct AreaPowerLaw{FT} <: ParametersType
    "Scale [`m^(2-σ)`]"
    γ::FT
    "Power [`-`]"
    σ::FT
end
function AreaPowerLaw(toml_dict::CP.ParamDict)
    (; σ) = p = make_params(toml_dict, name_map(AreaPowerLaw))
    γ = p.γ * 10^(2 * σ - 4)
    FT = CP.float_type(toml_dict)
    return AreaPowerLaw{FT}(; γ, σ)
end

"""
    SlopeLaw

The top-level super-type for slope parameterizations.

See [`SlopePowerLaw`](@ref) and [`SlopeConstant`](@ref) for concrete implementations.
"""
abstract type SlopeLaw <: ParametersType end

"""
    SlopePowerLaw{FT}

Slope parameter μ as a power law in shape parameter λ:

```math
μ(λ) = a λ^b - c
```

and is limited to:

```math
0 ≤ μ ≤ μ_{max}
```

See also Eq. 3 in Morrison and Milbrandt (2015) [MorrisonMilbrandt2015](@cite)

A part of the [`ParametersP3`](@ref) parameter set.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct SlopePowerLaw{FT} <: SlopeLaw
    "Scale [`m^b`]"
    a::FT
    "Power [`-`]"
    b::FT
    "Offset [`-`]"
    c::FT
    "Upper limiter [`-`]"
    μ_max::FT
end

"""
    SmoothSlopePowerLaw{FT}

Slope parameter μ as a power law in slope λ, with smooth limiters.

It is identical to [`SlopePowerLaw`](@ref), but applies the limits `0 ≤ μ ≤ μ_max`
as smooth transitions of sharpness `κ`, first the lower limit and then the upper one:

```math
\\begin{align*}
μ_{≥0} &= \\frac{1}{κ} \\log\\left(1 + e^{κ (a λ^b - c)}\\right), \\\\
μ(λ) &= μ_{max} - \\frac{1}{κ} \\log\\left(1 + e^{κ (μ_{max} - μ_{≥0})}\\right).
\\end{align*}
```

The width of each transition in `μ` is of order `1/κ`.
As `κ → ∞`, `μ(λ)` converges to the [`SlopePowerLaw`](@ref) with its sharp limits.

A part of the [`ParametersP3`](@ref) parameter set.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct SmoothSlopePowerLaw{FT} <: SlopeLaw
    "Scale [`m^b`]"
    a::FT
    "Power [`-`]"
    b::FT
    "Offset [`-`]"
    c::FT
    "Upper limiter [`-`]"
    μ_max::FT
    "Corner sharpness [`-`]"
    κ::FT
end

"""
    SlopeConstant{FT}

Slope parameter μ as a constant:

```math
μ(λ) = μ_{const}
```

A part of the [`ParametersP3`](@ref) parameter set.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct SlopeConstant{FT} <: SlopeLaw
    "Slope parameter μ [`-`]"
    μ::FT
end

"""
    VentilationFactor{FT}

Parameters for ventilation factor:

```math
F(D) = a_{v} + b_{v}  N_{Sc}^{1/3} N_{Re}(D)^{1/2}
```
where `N_{Sc}` is the Schmidt number and `N_{Re}(D)` is the Reynolds number for a particle with diameter `D`.

From Seifert and Beheng (2006) [SeifertBeheng2006](@cite),
see also Eq. (13-61) in Pruppacher and Klett (2010) [PruppacherKlett2010](@cite)

A part of the [`ParametersP3`](@ref) parameter set.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct VentilationFactor{FT} <: ParametersType
    "Constant coefficient in ventilation factor [`-`]"
    aᵥ::FT
    "Linear coefficient in ventilation factor [`-`]"
    bᵥ::FT
end

"""
    LocalRimeDensity{FT}
    (ρ′_rim::LocalRimeDensity)(Rᵢ)

Local rime density parameterization of Cober and List (1993) [CoberList1993](@cite), Eq. 16 and 17.

Given an instance `ρ′_rim::LocalRimeDensity`, obtain the local rime density
for a given Rᵢ [μm m s⁻¹ °C⁻¹] by calling `ρ′_rim(Rᵢ)`.

The parameterization is given by:

```math
ρ'_{rim} = a + b R_i + c R_i^2, \\quad 1 ≤ R_i ≤ 8,
```
The range is extended to `R_i ≤ 12`, by linearly interpolating between
`ρ′_rim(8)` and `ρ_ice = 916.7 kg/m³`. The latter is the solid bulk ice density.

For calculating Rᵢ, see [`compute_local_rime_density`](@ref CloudMicrophysics.P3Scheme.compute_local_rime_density).

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct LocalRimeDensity{FT} <: ParametersType
    "Constant coefficient"
    a::FT
    "Linear coefficient"
    b::FT
    "Quadratic coefficient"
    c::FT
    "Density of solid bulk ice [`kg m⁻³`]"
    ρ_ice::FT
end
function ((; a, b, c, ρ_ice)::LocalRimeDensity)(Rᵢ)
    # TODO: make the Rᵢ bounds ClimaParams parameters
    # The limits of Rᵢ and the linear fit above 8 follow the P3 Fortran code,
    # https://github.com/P3-microphysics/P3-microphysics/blob/v5.3.15/src/microphy_p3.f90#L3197-L3206
    Rᵢ = clamp(Rᵢ, 1, 12)

    # Eq. 17 in Cober and List (1993), in [kg / m³], valid for 1 ≤ Rᵢ ≤ 8
    ρ′_rim_CL93(Rᵢ) = a + b * Rᵢ + c * Rᵢ^2

    ρ′_rim = if Rᵢ ≤ 8
        ρ′_rim_CL93(Rᵢ)
    else
        # linear between ρ′_rim(8) = 611 kg/m³ and ρ_ice = 916.7 kg/m³ at Rᵢ = 12, where the Fortran code has 900 kg/m³
        ρ′_rim8 = ρ′_rim_CL93(8)
        f_ρ_ice = (Rᵢ - 8) / (12 - 8)
        (1 - f_ρ_ice) * ρ′_rim8 + f_ρ_ice * ρ_ice  # Linear interpolation beyond 8.
    end
    return ρ′_rim
end

"""
    AspectRatio

Aspect-ratio treatment for the ice terminal-velocity correction.

An instance of a subtype is a function of the size regimes `regimes` of a particle and its diameter `D` [m].
It returns the factor that multiplies the terminal velocity:

  - `Oblate`: `cbrt(ϕᵢ(regimes, D))`, with the aspect ratio `ϕᵢ` of the particle.
  - `NoAspectRatio`: 1.

The methods are in the module `P3Scheme`, which defines `ϕᵢ`.
"""
abstract type AspectRatio end
struct Oblate <: AspectRatio end
struct NoAspectRatio <: AspectRatio end

### ----------------------------- ###
### --- TOP-LEVEL CONSTRUCTOR --- ###
### ----------------------------- ###

"""
    ParametersP3

Parameters for P3 bulk microphysics scheme.

From Morrison and Milbrandt (2015) [MorrisonMilbrandt2015](@cite)

[`Microphysics2MParams`](@ref) does not store these parameters.
It stores the [`ParticleCategory`](@ref) of the ice and the ice processes of [`Microphysics2MProcesses`](@ref),
which are built from them.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct ParametersP3{FT, SLOPELAW <: SlopeLaw, AR <: AspectRatio} <: ParametersType
    "Mass-size relation, e.g. [`MassPowerLaw`](@ref)"
    mass::MassPowerLaw{FT}
    "Area-size relation, e.g. [`AreaPowerLaw`](@ref)"
    area::AreaPowerLaw{FT}
    "Slope relation, e.g. [`SlopePowerLaw`](@ref) or [`SlopeConstant`](@ref)"
    slope::SLOPELAW
    "Ventilation relation, e.g. [`VentilationFactor`](@ref)"
    vent::VentilationFactor{FT}
    "Local rime density, e.g. [`LocalRimeDensity`](@ref)"
    ρ_rim_local::LocalRimeDensity{FT}
    "Wet growth time scale [`s`]"
    τ_wet::FT
    "Diameter of a newly nucleated ice crystal [`m`]"
    D_nuc::FT
    "Largest mean ice particle mass [`kg`]"
    m_max::FT
    "Cloud ice density [`kg m⁻³`]"
    ρ_i::FT
    "Cloud liquid water density [`kg m⁻³`]"
    ρ_l::FT
    "Water freeze temperature [`K`]"
    T_freeze::FT
    "Terminal-velocity aspect-ratio treatment, an [`AspectRatio`](@ref)"
    aspect_ratio::AR
end

"""
    ParametersP3(toml_dict::CP.ParamDict)

Create a `ParametersP3` object from a `ClimaParams` TOML dictionary.

# Arguments
- `toml_dict::CP.ParamDict`: A `ClimaParams` TOML dictionary

# Keyword Arguments
- `opts...`: Keyword arguments to override any default parameterizations
"""
function ParametersP3(toml_dict::CP.ParamDict; opts...)
    params = make_params(toml_dict, name_map(ParametersP3))
    return ParametersP3(;
        mass = MassPowerLaw(toml_dict),
        area = AreaPowerLaw(toml_dict),
        slope = SmoothSlopePowerLaw(toml_dict),
        vent = VentilationFactor(toml_dict),
        ρ_rim_local = LocalRimeDensity(toml_dict),
        aspect_ratio = Oblate(),
        params...,
        opts...,  # override any defaults
    )
end

### ----------------- ###
### ----- UTILS ----- ###
### ----------------- ###

# Unit annotations for verbose show (used by ShowMethods.verbose_show_type_and_fields)
ShowMethods.field_units(::MassPowerLaw) = (; α_va = "kg m^(-β_va)")
ShowMethods.field_units(::AreaPowerLaw) = (; γ = "m^(2-σ)")
ShowMethods.field_units(::SlopePowerLaw) = (; a = "m^b")
ShowMethods.field_units(::SmoothSlopePowerLaw) = (; a = "m^b")
ShowMethods.field_units(::LocalRimeDensity) = (; ρ_ice = "kg m⁻³")
ShowMethods.field_units(::ParametersP3) =
    (; τ_wet = "s", D_nuc = "m", m_max = "kg", ρ_i = "kg m⁻³", ρ_l = "kg m⁻³", T_freeze = "K")
