export AirProperties, AirTransport

"""
    AirProperties{FT}

Parameters with air properties.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct AirProperties{FT} <: ParametersType
    "thermal conductivity of air [W/m/K]"
    K_therm::FT
    "diffusivity of water vapor [m²/s]"
    D_vapor::FT
    "kinematic viscosity of air [m²/s]"
    ν_air::FT
end

ShowMethods.field_units(::AirProperties) =
    (; K_therm = "W/m/K", D_vapor = "m²/s", ν_air = "m²/s")

"""
    AirTransport{FT}

Reference properties for local vapor diffusivity, viscosity and conductivity.

# Fields
$(DocStringExtensions.FIELDS)
"""
@params struct AirTransport{FT} <: ParametersType
    "water-vapor diffusivity in air at T_0 and p_0 [m²/s]"
    D_v0::FT
    "temperature power-law exponent for water-vapor diffusivity [-]"
    α_Dv::FT
    "dry-air dynamic viscosity at T_0 [Pa s]"
    μ_0::FT
    "Sutherland temperature constant for dry-air dynamic viscosity [K]"
    S_μ::FT
    "dry-air thermal conductivity at T_0 [W/m/K]"
    K_0::FT
    "Sutherland temperature constant for dry-air thermal conductivity [K]"
    S_K::FT
    "reference pressure [Pa]; reads mean_sea_level_pressure (pair with D_v0)"
    p_0::FT
    "reference freezing temperature for diffusivity and Sutherland laws [K]"
    T_0::FT
end
ShowMethods.field_units(::AirTransport) = (;
    D_v0 = "m²/s",
    μ_0 = "Pa s",
    S_μ = "K",
    K_0 = "W/m/K",
    S_K = "K",
    p_0 = "Pa",
    T_0 = "K",
)

function AirTransport(td::CP.ParamDict)
    p = make_params(td, name_map(AirTransport))
    for k in keys(p)
        v = getproperty(p, k)
        if k in (:α_Dv, :S_μ, :S_K)
            isfinite(v) && v >= 0 || throw(ArgumentError("AirTransport.$k must be finite and non-negative, got $v"))
        else
            isfinite(v) && v > 0 || throw(ArgumentError("AirTransport.$k must be finite and positive, got $v"))
        end
    end
    return AirTransport(; p...)
end
