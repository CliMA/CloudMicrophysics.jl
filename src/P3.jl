"""
Predicted particle properties scheme P3 for ice [MorrisonMilbrandt2015](@cite).

See online docs for more information.
"""
module P3Scheme

using DocStringExtensions

import SpecialFunctions as SF
import RootSolvers as RS
import ForwardDiff as FD
import LogExpFunctions
import StaticArrays as SA
import UnrolledUtilities as UU
import Adapt

import ClimaParams as CP
import ClimaParams: @params

import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Common as CO
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.HetIceNucleation as CM_HetIce
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.Utilities as UT
import CloudMicrophysics: ShowMethods

# Quadrature rules live in their own module (included before `Parameters` so a
# constructed rule can be stored on a parameter struct). Bring the names into
# `P3Scheme` for the scheme and its tests.
import CloudMicrophysics.Quadrature:
    QuadratureRule, ChebyshevGauss, GaussLegendre, integrate, node, weight,
    inv_weight_fun, subintervals

import CloudMicrophysics.LookupTables: table_axis, axis_points, UniformTable, lookup, lookup_or

include("P3_category.jl")
include("P3_particle_properties.jl")
include("P3_size_distribution.jl")
include("P3_integral_properties.jl")
include("P3_terminal_velocity.jl")
include("P3_processes.jl")
include("P3/processes/liquid_ice_collisions.jl")
include("P3/processes/ice_self_collection.jl")
include("P3/tables/grid.jl")
include("P3/tables/tables.jl")
include("P3/tables/slope_law.jl")
include("P3/tables/ice.jl")
include("P3/tables/liquid_ice.jl")

end
