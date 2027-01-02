export Microphysics2MParams, Microphysics2MProcesses, P3IceParams

"""
    Microphysics2MProcesses{AC, AR, SC, BR, EV, CE}

The parameterizations of the processes of 2-moment warm rain, one per process.

# Fields
$(DocStringExtensions.FIELDS)
"""
@kwdef struct Microphysics2MProcesses{AC, AR, SC, BR, EV, CE} <: ParametersType
    "Autoconversion and cloud droplet self-collection, [`AcnvSB2006`](@ref)"
    autoconversion::AC
    "Accretion of cloud droplets by raindrops, [`AccrSB2006`](@ref)"
    accretion::AR
    "Raindrop self-collection, [`SelfColSB2006`](@ref)"
    rain_self_collection::SC
    "Raindrop breakup, [`BreakupSB2006`](@ref)"
    breakup::BR
    "Rain evaporation, [`EvaporationSB2006`](@ref)"
    evaporation::EV
    "Condensation and evaporation of cloud droplets, [`CondEvap2M`](@ref)"
    condensation::CE
end
Base.show(io::IO, mime::MIME"text/plain", x::Microphysics2MProcesses) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)

# Construct Microphysics2MProcesses from a ClimaParams TOML dictionary
Microphysics2MProcesses(toml_dict::CP.ParamDict) =
    Microphysics2MProcesses(;
        autoconversion = AcnvSB2006(toml_dict),
        accretion = AccrSB2006(toml_dict),
        rain_self_collection = SelfColSB2006(toml_dict),
        breakup = BreakupSB2006(toml_dict),
        evaporation = EvaporationSB2006(toml_dict),
        condensation = CondEvap2M(toml_dict),
    )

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
    Microphysics2MParams{CL, RA, PR, AP, ICE}

Parameters of the 2-moment microphysics: its categories of particles, its warm rain and its ice.

With `ice = nothing` the scheme is warm rain only, and with [`P3IceParams`](@ref) it includes P3 ice.
The liquid-ice collisions describe the drops with `cloud_pdf` and `rain_pdf` of the `P3IceParams`, not with `cloud` and `rain`.

# Fields
$(DocStringExtensions.FIELDS)

# Example
```julia
import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP

toml_dict = CP.create_toml_dict(Float64)
mp_warm = CMP.Microphysics2MParams(toml_dict)                  # warm rain only
mp_p3 = CMP.Microphysics2MParams(toml_dict; with_ice = true)   # warm rain and P3 ice
```
"""
@kwdef struct Microphysics2MParams{CL, RA, PR, AP, ICE} <: ParametersType
    "Cloud droplets, a [`ParticleCategory`](@ref)"
    cloud::CL
    "Raindrops, a [`ParticleCategory`](@ref)"
    rain::RA
    "Parameterizations of the warm rain processes, one per process, [`Microphysics2MProcesses`](@ref)"
    processes::PR
    "Air properties, [`AirProperties`](@ref)"
    air_properties::AP
    "P3 ice, [`P3IceParams`](@ref), or `nothing`"
    ice::ICE
end
Base.show(io::IO, mime::MIME"text/plain", x::Microphysics2MParams) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)
Adapt.@adapt_structure Microphysics2MParams
Base.eltype(mp::Microphysics2MParams) = eltype(mp.cloud)

"""
    Microphysics2MParams(toml_dict::CP.ParamDict; with_ice = false,
        quadrature_order = 16, integration = Quadrature.GaussLegendre(FT, quadrature_order),
        terminal_velocity = Chen2022VelType(toml_dict))

Create a `Microphysics2MParams` object from a ClimaParams TOML dictionary with the float type `FT`.

# Arguments
- `toml_dict`: ClimaParams parameter dictionary
- `with_ice`: Include P3 ice-phase parameters (default: false)
- `quadrature_order`: order of the default `Quadrature.GaussLegendre` rule passed to
  [`P3IceParams`](@ref) when `with_ice` (default: 16)
- `integration`: the evaluation of the size-distribution integrals passed to
  [`P3IceParams`](@ref) when `with_ice` (default: `Quadrature.GaussLegendre(FT, quadrature_order)`)
- `terminal_velocity`: the terminal velocity laws of rain and ice,
  a [`Chen2022VelType`](@ref) or a [`MitchellHeymsfield2005VelType`](@ref) (default: `Chen2022VelType(toml_dict)`).
  The raindrops take the law for rain.
  With `with_ice`, [`P3IceParams`](@ref) takes both laws,
  because the collisions of ice with drops need the fall speed of each.
"""
Microphysics2MParams(toml_dict::CP.ParamDict;
    with_ice = false,
    quadrature_order = 16,
    integration = QUAD.GaussLegendre(CP.float_type(toml_dict), quadrature_order),
    terminal_velocity = Chen2022VelType(toml_dict),
) = Microphysics2MParams(;
    cloud = ParticleCategory(CloudLiquid, toml_dict),
    rain = ParticleCategory(Rain, toml_dict; terminal_velocity = terminal_velocity.rain),
    processes = Microphysics2MProcesses(toml_dict),
    air_properties = AirProperties(toml_dict),
    ice = with_ice ? P3IceParams(toml_dict; integration, terminal_velocity) : nothing,
)
