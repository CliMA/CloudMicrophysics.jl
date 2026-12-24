export Microphysics2MParams, WarmRainParams2M, P3IceParams

"""
    WarmRainParams2M

Parameters for 2-moment warm rain processes (Seifert-Beheng 2006).

# Fields
- `seifert_beheng::SB`: SB2006 — all warm rain parameters (autoconversion, accretion, etc.)
- `air_properties::AP`: AirProperties — air properties for evaporation
- `condevap::CE`: MM2015 cond-evap relaxation timescale
"""
@kwdef struct WarmRainParams2M{SB, AP, CE} <: ParametersType
    seifert_beheng::SB
    air_properties::AP
    condevap::CE
end
# Construct WarmRainParams2M from a ClimaParams TOML dictionary
WarmRainParams2M(toml_dict::CP.ParamDict) =
    WarmRainParams2M(;
        seifert_beheng = SB2006(toml_dict),
        air_properties = AirProperties(toml_dict),
        condevap = CondEvap2M(toml_dict),
    )

Base.show(io::IO, mime::MIME"text/plain", x::WarmRainParams2M) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)

"""
    P3IceParams

Parameters for P3 ice-phase processes.

# Fields
$(DocStringExtensions.FIELDS)

# Constructor

The main constructor is
```
P3IceParams(toml_dict::CP.ParamDict; quadrature_order = 16,
    integration = Quadrature.GaussLegendre(FT, quadrature_order),
    terminal_velocity = Chen2022VelType(toml_dict))
```
which constructs the parameterization with components:
- `scheme` = [`ParametersP3`](@ref)
- `terminal_velocity`
- `cloud_pdf` = [`CloudParticlePDF_SB2006`](@ref)
- `rain_pdf` = [`RainParticlePDF_SB2006`](@ref)

# Keyword arguments
- `quadrature_order`: order of the default `Quadrature.GaussLegendre` rule (default: 16)
- `terminal_velocity`: the ice and rain terminal velocities, [`Chen2022VelType`](@ref) (default) or
  [`MitchellHeymsfield2005VelType`](@ref)
- `integration`: how the size-distribution integrals are evaluated, a `Quadrature.QuadratureRule`
  (default: `Quadrature.GaussLegendre(FT, quadrature_order)`). Pass a quadrature rule to use a rule
  other than Gauss-Legendre; for lookup tables, build the parameters with `P3Scheme.with_tables`.
  Tables built from other parameters throw an `ArgumentError`, see [`check_integration`](@ref).

"""
@kwdef struct P3IceParams{P3, VL, PDc, PDr, Q} <: ParametersType
    "The core P3 scheme parameters"
    scheme::P3
    "The terminal velocity parameterization"
    terminal_velocity::VL
    "The cloud droplet size distribution"
    cloud_pdf::PDc
    "The rain drop size distribution"
    rain_pdf::PDr
    "How the size-distribution integrals are evaluated, a quadrature rule such as [`Quadrature.GaussLegendre`](@ref), or lookup tables, [`P3Scheme.P3Tables`](@ref CloudMicrophysics.P3Scheme.P3Tables)"
    integration::Q = QUAD.GaussLegendre(Float64, 16)
end
Base.show(io::IO, mime::MIME"text/plain", x::P3IceParams) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)
Adapt.@adapt_structure P3IceParams

function P3IceParams(toml_dict::CP.ParamDict;
    quadrature_order = 16,
    integration = QUAD.GaussLegendre(CP.float_type(toml_dict), quadrature_order),
    terminal_velocity = Chen2022VelType(toml_dict),
)
    ice_params = P3IceParams(;
        scheme = ParametersP3(toml_dict),
        terminal_velocity,
        cloud_pdf = CloudParticlePDF_SB2006(toml_dict),
        rain_pdf = RainParticlePDF_SB2006(toml_dict),
        integration,
    )
    check_integration(integration, ice_params)
    return ice_params
end

"""
    check_integration(integration, ice_params)

Throw an `ArgumentError` if `integration` cannot evaluate the size-distribution integrals of the [`P3IceParams`](@ref) `ice_params`.

A quadrature rule evaluates them for any parameters. Lookup tables evaluate them only for the
parameters they were built from, see `P3Scheme.with_tables`.
"""
check_integration(integration, ice_params) = nothing

"""
    Microphysics2MParams{WR, ICE}

Unified parameter container for 2-moment microphysics.

Supports:
- **Warm rain only** (SB2006): when `ice` is `nothing`
- **Warm rain + P3 ice**: when `ice` is `P3IceParams`

# Fields
- `warm_rain::WR`: WarmRainParams2M — SB2006 parameters + air properties
- `ice::ICE`: P3IceParams or Nothing — optional P3 ice parameters

# Example
```julia
using CloudMicrophysics.Parameters as CMP

# Warm rain only
mp_warm = CMP.Microphysics2MParams(Float64; with_ice = false)

# Warm rain + P3 ice
mp_p3 = CMP.Microphysics2MParams(Float64; with_ice = true)
```
"""
@kwdef struct Microphysics2MParams{WR, ICE} <: ParametersType
    warm_rain::WR
    ice::ICE
end
Base.show(io::IO, mime::MIME"text/plain", x::Microphysics2MParams) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)
Adapt.@adapt_structure Microphysics2MParams

"""
    Microphysics2MParams(toml_dict::CP.ParamDict; with_ice = false,
        quadrature_order = 16, integration = Quadrature.GaussLegendre(FT, quadrature_order),
        terminal_velocity = Chen2022VelType(toml_dict))

Create a `Microphysics2MParams` object from a ClimaParams TOML dictionary.

# Arguments
- `toml_dict`: ClimaParams parameter dictionary
- `with_ice`: Include P3 ice-phase parameters (default: false)
- `quadrature_order`: order of the default `Quadrature.GaussLegendre` rule passed to
  [`P3IceParams`](@ref) when `with_ice` (default: 16)
- `integration`: the evaluation of the size-distribution integrals passed to
  [`P3IceParams`](@ref) when `with_ice` (default: `Quadrature.GaussLegendre(FT, quadrature_order)`)
- `terminal_velocity`: the ice and rain terminal velocities passed to [`P3IceParams`](@ref) when `with_ice`,
  [`Chen2022VelType`](@ref) or [`MitchellHeymsfield2005VelType`](@ref) (default: `Chen2022VelType(toml_dict)`)
"""
Microphysics2MParams(toml_dict::CP.ParamDict;
    with_ice = false,
    quadrature_order = 16,
    integration = QUAD.GaussLegendre(CP.float_type(toml_dict), quadrature_order),
    terminal_velocity = Chen2022VelType(toml_dict),
) = Microphysics2MParams(;
    # Warm rain parameters (always present)
    warm_rain = WarmRainParams2M(toml_dict),
    # Optional ice phase parameters
    ice = with_ice ?
          P3IceParams(toml_dict; integration, terminal_velocity) :
          nothing,
)
