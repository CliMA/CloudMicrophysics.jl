export Microphysics1MParams, CloudPhaseParams1M, PrecipPhaseParams1M, without_processes

"""
    CloudPhaseParams1M{LCL, ICL}

Parameters for cloud-phase (non-precipitating) hydrometeors in 1-moment scheme.

# Fields
- `liquid::LCL`: CloudLiquid — cloud liquid water parameters
- `ice::ICL`: CloudIce — cloud ice parameters
"""
@kwdef struct CloudPhaseParams1M{LCL, ICL} <: ParametersType
    liquid::LCL
    ice::ICL
end

Base.show(io::IO, mime::MIME"text/plain", x::CloudPhaseParams1M) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)

"""
    PrecipPhaseParams1M{RAI, SNO}

Parameters for precipitating hydrometeors in 1-moment scheme.

# Fields
- `rain::RAI`: Rain — rain parameters
- `snow::SNO`: Snow — snow parameters
"""
@kwdef struct PrecipPhaseParams1M{RAI, SNO} <: ParametersType
    rain::RAI
    snow::SNO
end

Base.show(io::IO, mime::MIME"text/plain", x::PrecipPhaseParams1M) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)

"""
    Microphysics1MParams{OPT, PPR, CP, PP, AP, VL, FT}

Unified parameter container for 1-moment bulk microphysics.

`processes` selects which variant of each process runs. The parameter values each
selected variant needs live in `process_params`, whose fields mirror `processes`
one-to-one. For example, `processes.rain_autoconversion = Kessler1M()` picks the
Kessler scheme, and its timescales, thresholds, velocity scale, and `k` live in
`process_params.rain_autoconversion`. Turning a process off with `nothing` (e.g.
`processes.cloud_ice_melt = nothing`) gives it a `nothing` slot in
`process_params`, as does any option that needs no parameters. Shared parameters
(particle size distributions, air properties, terminal velocities) are stored
directly.

# Fields
- `processes::OPT`: Microphysics1MOptions — process selection
- `process_params::PPR`: parameter data for each selected process, mirroring
  `processes` (`nothing` when a process is disabled with `nothing` or needs no
  parameters)
- `cloud::CP`: CloudPhaseParams1M — cloud liquid and ice parameters
- `precip::PP`: PrecipPhaseParams1M — rain and snow parameters
- `air_properties::AP`: AirProperties — air properties (diffusivities, thermal conductivity)
- `terminal_velocity::VL`: Blk1MVelType — terminal velocity parameters for rain and snow
- `max_latent_heating_rate::FT`: bound on the latent heating or cooling rate of the phase
  changes within a step [K/s], from ClimaParams
  `microphysics_max_latent_heating_rate` (`inf` disables the limiter; must be positive)
- `temperature_rain_collision_snow::FT`: temperature [K] at and below which all the rain collected
  by cloud ice and snow freezes into snow; from it to freezing the liquid fraction of the collected
  rain rises linearly to one, and with a value at or above freezing all the collected rain freezes
  below freezing (ClimaParams `temperature_rain_collision_snow`)

# Constructors

    Microphysics1MParams(::Type{FT}; options_kwargs...)
    Microphysics1MParams(toml_dict::CP.ParamDict; options_kwargs...)

Create a `Microphysics1MParams` from a float type or a ClimaParams TOML dictionary.
Pass keyword arguments to override individual options.

# Example
```julia
using CloudMicrophysics.Parameters as CMP

# Create 1M parameters with default (baseline) settings
mp = CMP.Microphysics1MParams(Float64)

# Create with temperature-dependent ice formation and cloud ice melt disabled
mp = CMP.Microphysics1MParams(Float64;
    cloud_ice_formation = CMP.TemperatureDependent(),
    cloud_ice_melt = nothing,
)
```
"""
@params struct Microphysics1MParams{OPT, PPR, CP, PP, AP, VL, FT} <: ParametersType
    processes::OPT
    process_params::PPR
    cloud::CP
    precip::PP
    air_properties::AP
    terminal_velocity::VL
    "Upper bound on the latent heating or cooling rate of all phase changes over a step [K/s]; `Inf` disables the limiter"
    max_latent_heating_rate::FT
    "Temperature at and below which all the rain collected by cloud ice and snow freezes; its liquid fraction rises linearly to one at freezing [K]"
    temperature_rain_collision_snow::FT
end
Base.show(io::IO, mime::MIME"text/plain", x::Microphysics1MParams) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)
Base.eltype(mp::Microphysics1MParams) = eltype(mp.cloud.liquid)

"""
    Microphysics1MParams(toml_dict::CP.ParamDict; options_kwargs...)

Create a `Microphysics1MParams` object from a ClimaParams TOML dictionary.

# Arguments
- `toml_dict`: ClimaParams parameter dictionary
- `options_kwargs...`: Keyword arguments forwarded to `Microphysics1MOptions`
"""
function Microphysics1MParams(
    toml_dict::CP.ParamDict;
    options_kwargs...,
)
    processes = Microphysics1MOptions(; options_kwargs...)
    return Microphysics1MParams(;
        processes,
        process_params = microphysics_1m_process_params(toml_dict, processes),
        cloud = CloudPhaseParams1M(;
            liquid = CloudLiquid(toml_dict),
            ice = CloudIce(toml_dict),
        ),
        precip = PrecipPhaseParams1M(;
            rain = Rain(toml_dict),
            snow = Snow(toml_dict),
        ),
        air_properties = AirProperties(toml_dict),
        terminal_velocity = Blk1MVelType(toml_dict),
        max_latent_heating_rate = _validated_max_latent_heating_rate(
            CP.get_parameter_values(
                toml_dict,
                "microphysics_max_latent_heating_rate",
                "CloudMicrophysics",
            ).microphysics_max_latent_heating_rate,
        ),
        temperature_rain_collision_snow = CP.get_parameter_values(
            toml_dict,
            "temperature_rain_collision_snow",
            "CloudMicrophysics",
        ).temperature_rain_collision_snow,
    )
end


function _validated_max_latent_heating_rate(rate)
    rate > 0 || throw(
        ArgumentError(
            "microphysics_max_latent_heating_rate must be positive (Inf disables the limiter), got $rate",
        ),
    )
    return rate
end

"""
    without_processes(mp::Microphysics1MParams, ::Val{names})

Return 1-moment parameters with the processes `names` disabled.

The fields `names` of both `mp.processes` and `mp.process_params` become `nothing`. All other
settings and calibrated values are kept. The mask is a `Val`, so the result has a concrete type
before a kernel launch.

# Arguments
- `mp`: 1-moment parameters.
- `Val(names)`: Tuple of the names of the processes to disable, each a field of
  [`Microphysics1MOptions`](@ref). An unknown name throws an `ArgumentError`.

# Examples
```julia
import CloudMicrophysics.Parameters as CMP

mp_cell = CMP.without_processes(mp, Val((:rain_autoconversion, :snow_melt)))
isnothing(mp_cell.processes.snow_melt)  # true
```
"""
function without_processes(mp::Microphysics1MParams, ::Val{names}) where {names}
    processes = mp.processes
    fields = fieldnames(typeof(processes))
    all(name -> name in fields, names) ||
        throw(ArgumentError("The 1-moment processes are $fields; cannot disable $names."))
    disabled = NamedTuple{names}(ntuple(_ -> nothing, Val(length(names))))
    enabled = NamedTuple{fields}(ntuple(i -> getfield(processes, i), Val(length(fields))))
    return Microphysics1MParams(;
        processes = Microphysics1MOptions(; enabled..., disabled...),
        process_params = merge(mp.process_params, disabled),
        mp.cloud,
        mp.precip,
        mp.air_properties,
        mp.terminal_velocity,
        mp.max_latent_heating_rate,
        mp.temperature_rain_collision_snow,
    )
end
