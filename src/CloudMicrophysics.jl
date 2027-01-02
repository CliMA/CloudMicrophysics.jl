module CloudMicrophysics

include("show.jl")
include("Utilities.jl")
include("ExponentialIntegrators.jl")

# Quadrature rules are defined before `Parameters` so that a constructed
# quadrature object can be stored on a parameter struct (host-side, once) and
# shipped to GPU kernels, rather than rebuilt inside a kernel.
include("Quadrature.jl")
import .Quadrature

include("parameters/Parameters.jl")
import .Parameters
const CMP = Parameters

# function stubs to be re-defined inside Microphysics1M and Microphysics2M
export conv_q_lcl_to_q_rai
export accretion
function conv_q_lcl_to_q_rai end
function accretion end

include("ThermodynamicsInterface.jl")
include("Common.jl")
include("DistributionTools.jl")
include("SizeDistributions.jl")
include("TerminalVelocities.jl")
include("Microphysics0M.jl")
include("Microphysics1M.jl")
include("Microphysics2M.jl")
include("IceNucleation.jl")
include("P3.jl")
include("MicrophysicsNonEq.jl")
include("CloudDiagnostics.jl")
include("AerosolModel.jl")
include("AerosolActivation.jl")
include("MicrophysicsSolvers.jl")
include("Nucleation.jl")
include("PrecipitationSusceptibility.jl")
include("ArtifactCalling.jl")

end # module
