import Test as TT

TT.@testset "All tests" begin
    # Aerosols and nucleation
    include("aerosols_and_nucleation/aerosol_activation_tests.jl")
    include("aerosols_and_nucleation/aerosol_activation_calibration_tests.jl")
    include("aerosols_and_nucleation/artifact_calling_tests.jl")
    include("aerosols_and_nucleation/heterogeneous_ice_nucleation_tests.jl")
    include("aerosols_and_nucleation/homogeneous_ice_nucleation_tests.jl")
    include("aerosols_and_nucleation/ice_nucleation_calibration_tests.jl")
    include("aerosols_and_nucleation/nucleation_tests.jl")

    # Bulk and P3 microphysics parameterizations (0M, 1M, 2M, NonEq, P3)
    include("microphysics/microphysics_0m_tests.jl")
    include("microphysics/microphysics_1m_tests.jl")
    include("microphysics/microphysics_2m_tests.jl")
    include("microphysics/microphysics_noneq_tests.jl")
    include("microphysics/p3_tests.jl")
    include("microphysics/p3_category_tests.jl")
    include("microphysics/p3_fall_speed_tests.jl")
    include("microphysics/p3_tables_tests.jl")
    include("microphysics/p3_rho_d_stability_tests.jl")
    include("microphysics/ventilation_tests.jl")

    # Coupled microphysics cell solvers and exponential integrators
    include("microphysics_solvers/exponential_integrators_tests.jl")
    include("microphysics_solvers/donor_linearization_tests.jl")
    include("microphysics_solvers/joint_relaxation_tests.jl")
    include("microphysics_solvers/cloud_conversion_1m_tests.jl")
    include("microphysics_solvers/phase_change_thermodynamics_tests.jl")
    include("microphysics_solvers/cell_step_1m_tests.jl")
    include("microphysics_solvers/cell_step_2m_tests.jl")

    # Cloud and precipitation diagnostics
    include("diagnostics/cloud_diagnostics_tests.jl")
    include("diagnostics/precipitation_susceptibility_tests.jl")

    # Shared helpers, parameters, distributions, and math utilities
    include("common/velocity_tables_tests.jl")
    include("common/common_functions_tests.jl")
    include("common/common_types_tests.jl")
    include("common/parameter_name_maps_tests.jl")
    include("common/size_distributions_tests.jl")
    include("common/lookup_tables_tests.jl")
    include("common/gamma_inc_tests.jl")
    include("common/unrolled_logsumexp_tests.jl")
    include("common/utilities_tests.jl")

    # Code quality, AD, return types, and allocations
    include("quality/aqua_tests.jl")
    include("quality/ad_compat_tests.jl")
    include("quality/return_type_tests.jl")
    include("quality/performance_tests.jl")
end
nothing
