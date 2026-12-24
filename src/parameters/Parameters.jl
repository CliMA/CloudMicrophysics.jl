"""
    Parameters

A module for CloudMicrophysics.jl free parameters.
"""
module Parameters

using DocStringExtensions

import ClimaParams as CP
import ClimaParams: @params
import SpecialFunctions as SF
import Adapt
import UnrolledUtilities as UU
import CloudMicrophysics: ShowMethods
import CloudMicrophysics.Quadrature  # bind the module name (docstring @refs resolve here)
import CloudMicrophysics.Quadrature as QUAD

# Super-types (dispatch, broadcasting, etc...)
include("AbstractTypes.jl")

# Parameters for moist air and water
include("AirProperties.jl")
include("WaterProperties.jl")

# Parameters for different aerosol species
include("Aerosol_H2SO4_Solution.jl")
include("AerosolATD.jl")
include("AerosolSeasalt.jl")
include("AerosolSulfate.jl")
include("AerosolIllite.jl")
include("AerosolKaolinite.jl")
include("AerosolDesertDust.jl")
include("AerosolFeldspar.jl")
include("AerosolFerrihydrite.jl")
include("AerosolAsianDust.jl")
include("AerosolMiddleEasternDust.jl")
include("AerosolSaharanDust.jl")
include("AerosolDust.jl")

# Parameters for aerosol specific parameterizations
include("AerosolActivation.jl")
include("IceNucleation.jl")
include("AerosolModalNucleation.jl")

# Cloud microphysics parameters
include("Microphysics0M.jl")
include("Microphysics1M.jl")
include("Microphysics2M.jl")
include("MicrophysicsP3.jl")
# Terminal velocity parameters  (can be used with different microph. schemes)
include("TerminalVelocity.jl")
include("Particles.jl")

# Unified parameter containers
include("Microphysics0MParams.jl")
include("Microphysics1MOptions.jl")
include("Microphysics1MParams.jl")
include("Microphysics2MParams.jl")


# ClimaParams name maps, generated constructors, and the summary used by the docs and tests
include("name_maps.jl")

### Create methods that enables the creation of parameter types with a given float type
### for all subtypes of `ParametersType`
### e.g. `Microphysics1MParams(Float32)`
import InteractiveUtils
function get_concrete_subtypes(type)
    sub_types = InteractiveUtils.subtypes(type)
    isempty(sub_types) && return [type]

    concrete_types = []
    for t in sub_types
        append!(concrete_types, get_concrete_subtypes(t))
    end
    return concrete_types
end
for T in get_concrete_subtypes(ParametersType)
    @eval (::Type{$T})(::Type{FT}; kw...) where {FT} = $T(CP.create_toml_dict(FT); kw...)
end

end # module
