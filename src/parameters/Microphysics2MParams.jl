export Microphysics2MParams, Microphysics2MProcesses, LiquidIceCollisions

"""
    LiquidIceCollisions{FT}

Parameters of the collisions of P3 ice with cloud droplets and raindrops.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct LiquidIceCollisions{FT} <: ParametersType
    "Density of the rime that the collected liquid forms, [`LocalRimeDensity`](@ref)"
    ρ_rim_local::LocalRimeDensity{FT}
    "Time scale of the densification of the rime in wet growth [`s`]"
    τ_wet::FT
    "Freezing temperature of water [`K`]"
    T_freeze::FT
end
LiquidIceCollisions((; ρ_rim_local, τ_wet, T_freeze)::ParametersP3) =
    LiquidIceCollisions(; ρ_rim_local, τ_wet, T_freeze)
Base.show(io::IO, mime::MIME"text/plain", x::LiquidIceCollisions) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)
ShowMethods.field_units(::LiquidIceCollisions) = (; τ_wet = "s", T_freeze = "K")

"""
    Microphysics2MProcesses(toml_dict, params_p3 = nothing)

Parameters of the processes of the 2-moment microphysics.

The parameters of the ice processes come from `params_p3`, a [`ParametersP3`](@ref).
Without it, `ice_ventilation` and `liquid_ice_collisions` are `nothing`,
and the processes are those of warm rain only.

# Fields
$(DocStringExtensions.FIELDS)
"""
@kwdef struct Microphysics2MProcesses{AC, AR, SC, BR, EV, CE, IV, LI} <: ParametersType
    "Autoconversion and cloud droplet self-collection, [`AcnvSB2006`](@ref)"
    autoconversion::AC
    "Accretion of cloud droplets by raindrops, [`AccrSB2006`](@ref)"
    accretion::AR
    "Raindrop self-collection, [`SelfColSB2006`](@ref)"
    rain_self_collection::SC
    "Raindrop breakup, [`BreakupSB2006`](@ref)"
    breakup::BR
    "Rain evaporation, and the ventilation of the raindrops in the collisions with ice, [`EvaporationSB2006`](@ref)"
    evaporation::EV
    "Condensation and evaporation of cloud droplets, [`CondEvap2M`](@ref)"
    condensation::CE
    "Ventilation of the ice as it melts and as it freezes the liquid that it collects, [`VentilationFactor`](@ref)"
    ice_ventilation::IV = nothing
    "Collisions of the ice with cloud droplets and raindrops, [`LiquidIceCollisions`](@ref)"
    liquid_ice_collisions::LI = nothing
end
Base.show(io::IO, mime::MIME"text/plain", x::Microphysics2MProcesses) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)

Microphysics2MProcesses(toml_dict::CP.ParamDict, params_p3 = nothing) =
    Microphysics2MProcesses(;
        autoconversion = AcnvSB2006(toml_dict),
        accretion = AccrSB2006(toml_dict),
        rain_self_collection = SelfColSB2006(toml_dict),
        breakup = BreakupSB2006(toml_dict),
        evaporation = EvaporationSB2006(toml_dict),
        condensation = CondEvap2M(toml_dict),
        ice_processes(params_p3)...,
    )
ice_processes(::Nothing) = (;)
ice_processes(params::ParametersP3) =
    (; ice_ventilation = params.vent, liquid_ice_collisions = LiquidIceCollisions(params))

"""
    check_integration(integration, mp)

Throw an `ArgumentError` if `integration` cannot evaluate the size-distribution integrals of the [`Microphysics2MParams`](@ref) `mp`.

A quadrature rule evaluates them for any parameters.
Lookup tables evaluate them only for the parameters they were built from, see `P3Scheme.with_tables`.
"""
check_integration(integration, mp) = nothing

"""
    Microphysics2MParams{CL, RA, ICE, PR, AP, Q}

Parameters of the 2-moment microphysics: its categories of particles, its processes, and how it evaluates its integrals.

With `ice = nothing`, the scheme is warm rain only.
Otherwise it includes P3 ice, whose processes act on the same cloud droplets and raindrops.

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

To change a parameter of the ice, build its category and its processes from the same [`ParametersP3`](@ref):
```julia
params_p3 = CMP.ParametersP3(toml_dict; slope = CMP.SlopeConstant(toml_dict))
mp = CMP.Microphysics2MParams(;
    mp_p3.cloud,
    mp_p3.rain,
    ice = CMP.ParticleCategory(params_p3; terminal_velocity = CMP.Chen2022VelType(toml_dict)),
    processes = CMP.Microphysics2MProcesses(toml_dict, params_p3),
    mp_p3.air_properties,
)
```
"""
@kwdef struct Microphysics2MParams{CL, RA, ICE, PR, AP, Q} <: ParametersType
    "Cloud droplets, a [`ParticleCategory`](@ref)"
    cloud::CL
    "Raindrops, a [`ParticleCategory`](@ref)"
    rain::RA
    "P3 ice, a [`ParticleCategory`](@ref), or `nothing`"
    ice::ICE = nothing
    "Parameters of the processes, [`Microphysics2MProcesses`](@ref)"
    processes::PR
    "Air properties, [`AirProperties`](@ref)"
    air_properties::AP
    """
    Evaluation of the integrals over the size distribution of the ice:
    a quadrature rule, such as [`Quadrature.GaussLegendre`](@ref),
    or lookup tables, [`P3Scheme.P3Tables`](@ref CloudMicrophysics.P3Scheme.P3Tables).
    It is `nothing` without ice.
    """
    integration::Q = isnothing(ice) ? nothing : QUAD.GaussLegendre(eltype(ice), 16)
    function Microphysics2MParams(
        cloud::CL,
        rain::RA,
        ice::ICE,
        processes::PR,
        air_properties::AP,
        integration::Q,
    ) where {CL, RA, ICE, PR, AP, Q}
        if !isnothing(ice) && (isnothing(processes.ice_ventilation) || isnothing(processes.liquid_ice_collisions))
            throw(ArgumentError("P3 ice needs its processes, see `Microphysics2MProcesses(toml_dict, params_p3)`"))
        end
        mp = new{CL, RA, ICE, PR, AP, Q}(cloud, rain, ice, processes, air_properties, integration)
        check_integration(integration, mp)
        return mp
    end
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

# Keyword Arguments
- `with_ice`: whether to include P3 ice, with the default [`ParametersP3`](@ref)
- `quadrature_order`: number of nodes of the default quadrature rule
- `integration`: the `Quadrature.QuadratureRule` for the integrals over the size distribution of the ice,
  unused without ice.
  For lookup tables, call `P3Scheme.with_tables` on the parameters that this constructor returns.
  Tables that were built from other parameters throw an `ArgumentError`.
- `terminal_velocity`: terminal velocity laws of rain and ice,
  a [`Chen2022VelType`](@ref) or a [`MitchellHeymsfield2005VelType`](@ref).
  The raindrops take the law for rain.
  The ice takes both laws, because its collisions with drops need the fall speed of each.
"""
function Microphysics2MParams(toml_dict::CP.ParamDict;
    with_ice = false,
    quadrature_order = 16,
    integration = QUAD.GaussLegendre(CP.float_type(toml_dict), quadrature_order),
    terminal_velocity = Chen2022VelType(toml_dict),
)
    params_p3 = with_ice ? ParametersP3(toml_dict) : nothing
    return Microphysics2MParams(;
        cloud = ParticleCategory(CloudLiquid, toml_dict),
        rain = ParticleCategory(Rain, toml_dict; terminal_velocity = terminal_velocity.rain),
        ice = with_ice ? ParticleCategory(params_p3; terminal_velocity) : nothing,
        processes = Microphysics2MProcesses(toml_dict, params_p3),
        air_properties = AirProperties(toml_dict),
        integration = with_ice ? integration : nothing,
    )
end
