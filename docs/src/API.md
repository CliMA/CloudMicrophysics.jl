```@meta
CurrentModule = CloudMicrophysics
```

# API

This page lists the functions and types for host models and analyses.
Their names, arguments and meaning change only in a breaking release, unless their docstring marks them as experimental.

The pages [Size distributions](Internals.md) and [P3 internals](P3Internals.md)
describe the parts that a change or an extension of the package involves.
The functions on the internals pages can change in any release.
So can the functions whose docstrings are on none of these pages,
except the nucleation rates of [Aerosol Nucleation](AerosolNucleation.md).

# Non-equilibrium cloud formation

```@docs
MicrophysicsNonEq
MicrophysicsNonEq.τ_relax
MicrophysicsNonEq.conv_q_vap_to_q_lcl
MicrophysicsNonEq.conv_q_vap_to_q_icl
MicrophysicsNonEq.τ_vap_to_q_lcl
MicrophysicsNonEq.τ_vap_to_q_icl
MicrophysicsNonEq.τ_reverse_vap_to_q_icl
MicrophysicsNonEq.relaxation_q_vap_to_q_lcl
MicrophysicsNonEq.relaxation_q_vap_to_q_icl
MicrophysicsNonEq.conv_and_τ_vap_to_q_icl
MicrophysicsNonEq.ice_number_concentration
MicrophysicsNonEq.INP_limiter
MicrophysicsNonEq.ice_deposition_limits
MicrophysicsNonEq.ice_deposition_blocked
MicrophysicsNonEq.terminal_velocity
MicrophysicsNonEq.dqcld_dT
MicrophysicsNonEq.gamma_helper
```

# 0-moment precipitation microphysics

```@docs
Microphysics0M
Microphysics0M.remove_precipitation
Microphysics0M.∂remove_precipitation_∂q_tot
Microphysics0M.evaporate_precipitation
```

## Parameters

```@autodocs
Modules = [Parameters]
Pages   = ["Microphysics0M.jl", "Microphysics0MParams.jl"]
```

## Parameter name maps

```@autodocs
Modules = [Parameters]
Pages   = ["name_maps.jl"]
```

# 1-moment precipitation microphysics

```@docs
Microphysics1M
Microphysics1M.get_v0
Microphysics1M.get_n0
Microphysics1M.lambda_inverse
Microphysics1M.terminal_velocity
Microphysics1M.conv_q_lcl_to_q_rai
Microphysics1M.rain_autoconversion_timescale
Microphysics1M.rain_autoconversion_threshold
Microphysics1M.conv_q_icl_to_q_sno
Microphysics1M.accretion
Microphysics1M.accretion_snow_rain
Microphysics1M.conv_q_rai_to_q_vap
Microphysics1M.conv_q_sno_to_q_vap
Microphysics1M.exchange_q_sno_to_q_vap
Microphysics1M.snow_deposition_blocked
Microphysics1M.conv_q_icl_to_q_lcl
Microphysics1M.conv_q_sno_to_q_rai
Microphysics1M.conv_q_lcl_to_q_icl
```

## Parameters

```@autodocs
Modules = [Parameters]
Pages   = ["Microphysics1M.jl", "Microphysics1MOptions.jl", "Microphysics1MParams.jl"]
```

# 2-moment precipitation microphysics

```@docs
Microphysics2M
```

## Parameters of the scheme

```@docs
Parameters.Microphysics2MParams
Parameters.Microphysics2MProcesses
Parameters.P3IceParams
```

## Categories of particles

```@docs
Parameters.ParticleCategory
Parameters.SphericalParticle
Parameters.IceParticleLaw
Parameters.ExponentialShape
Parameters.GeneralizedGammaShape
Parameters.GammaShape
Parameters.MeanMassLimits
```

## Parameters of the 2-moment processes

```@docs
Parameters.AcnvSB2006
Parameters.AccrSB2006
Parameters.SelfColSB2006
Parameters.BreakupSB2006
Parameters.EvaporationSB2006
Parameters.CondEvap2M
Parameters.SubDep2M
```

## Other autoconversion and accretion parameterizations

```@docs
Parameters.KK2000
Parameters.AcnvKK2000
Parameters.KK2000_autoconversion_coefficient
Parameters.AccrKK2000
Parameters.B1994
Parameters.AcnvB1994
Parameters.AccrB1994
Parameters.TC1980
Parameters.AcnvTC1980
Parameters.AccrTC1980
Parameters.LD2004
```

## Rates

```@docs
Microphysics2M.autoconversion
Microphysics2M.accretion
Microphysics2M.cloud_liquid_self_collection
Microphysics2M.autoconversion_and_cloud_liquid_self_collection
Microphysics2M.rain_self_collection
Microphysics2M.rain_breakup
Microphysics2M.rain_self_collection_and_breakup
Microphysics2M.rain_evaporation
Microphysics2M.conv_q_lcl_to_q_rai
Microphysics2M.number_bounded_by_mass_limits
```

## Former size distributions

No other function of the package uses these types and functions.

```@docs
Parameters.CloudParticlePDF_SB2006
Parameters.RainParticlePDF_SB2006
Microphysics2M.pdf_cloud_parameters
Microphysics2M.pdf_rain_parameters
Microphysics2M.pdf_cloud_parameters_mass
Microphysics2M.pdf_rain_parameters_mass
Microphysics2M.log_pdf_cloud_parameters_mass
Microphysics2M.bounded_mean_mass
Microphysics2M.mean_mass_bounds
Microphysics2M.bounded_number
Microphysics2M.size_distribution(::CMP.RainParticlePDF_SB2006, _, _, _)
Microphysics2M.size_distribution(::CMP.CloudParticlePDF_SB2006, _, _, _)
Microphysics2M.size_distribution_value
Microphysics2M.get_size_distribution_bounds
DistributionTools
DistributionTools.generalized_gamma_quantile
DistributionTools.generalized_gamma_cdf
DistributionTools.exponential_cdf
DistributionTools.exponential_quantile
```

# Size distributions

```@docs
SizeDistributions
SizeDistributions.SizeDistribution
SizeDistributions.size_distribution
SizeDistributions.equivalent_diameter
SizeDistributions.NormalizedDistribution
SizeDistributions.normalized_distribution
SizeDistributions.slope
SizeDistributions.diameter_moment
SizeDistributions.mean_diameter_power
SizeDistributions.mass_moment
SizeDistributions.diameter_bounds
SizeDistributions.particle_mass
Utilities.is_absent(::SizeDistributions.SizeDistribution)
```

# Mean terminal velocities

```@docs
TerminalVelocities
TerminalVelocities.terminal_velocity
```

# Microphysics solvers

Coupled cell solvers for 1-moment and 2-moment warm-rain microphysics schemes with sedimentation.

```@docs
MicrophysicsSolvers
MicrophysicsSolvers.MicrophysicsScheme
MicrophysicsSolvers.Microphysics1Moment
MicrophysicsSolvers.Microphysics2Moment
MicrophysicsSolvers.Condensates1M
MicrophysicsSolvers.WarmRain2M
MicrophysicsSolvers.coupled_step
MicrophysicsSolvers.CloudConversionCoefficients
MicrophysicsSolvers.prepare_cloud_conversion
MicrophysicsSolvers.realize_cloud_conversion
MicrophysicsSolvers.has_cloud_conversion
MicrophysicsSolvers.without_cloud_conversion
MicrophysicsSolvers.cloud_formation_only
MicrophysicsSolvers.without_cloud_formation
MicrophysicsSolvers.ThermodynamicConstraint
MicrophysicsSolvers.FixedDensityEnergy
MicrophysicsSolvers.FixedPressureEnthalpy
MicrophysicsSolvers.PhaseChangeHeating
MicrophysicsSolvers.phase_change_ΔT
```

# P3 scheme

```@docs
P3Scheme
```

## Construct parameterization set

```@docs
CMP.ParametersP3
```

### Sub-parameterizations

```@docs
CMP.MassPowerLaw
CMP.AreaPowerLaw
CMP.SlopeLaw
CMP.SlopePowerLaw{Float64}
CMP.SlopeConstant{Float64}
CMP.VentilationFactor
CMP.LocalRimeDensity
CMP.AspectRatio
CMP.SmoothSlopePowerLaw
```

## Ice state

The state of the P3 ice in one cell is a [`P3Scheme.P3State`](@ref), which holds the
[`P3Scheme.P3Particles`](@ref) and the [`P3Scheme.P3Distribution`](@ref).

```@docs
P3Scheme.P3State
P3Scheme.P3Particles
P3Scheme.P3Distribution
```

As a [category of particles](@ref P3-category), the ice of a state is a `SizeDistribution` with an [`P3Scheme.IceParticle`](@ref).

```@docs
P3Scheme.IceParticle
```

### Limits of the ice moments

The rime mass fraction and the rime density follow from the prognostic moments of a host.
A host that limits these moments needs the bounds of the rime density.
Where the rime density is outside them, the host replaces the rime volume by the nearest one that satisfies them.

```@docs
Utilities.rime_mass_fraction
Utilities.rime_density
P3Scheme.bounded_ice_number
P3Scheme.ice_mean_particle_mass_min
P3Scheme.ice_mean_particle_mass_max
P3Scheme.ice_moments_are_admissible
P3Scheme.rime_density_bounds
Utilities.nearest_admissible_b
```

## Particle properties

These methods are a function of the particle diameter, `D`.

```@docs
P3Scheme.ice_mass
P3Scheme.ice_density
P3Scheme.ice_area
P3Scheme.ϕᵢ
P3Scheme.ice_particle_terminal_velocity
```

## Size distribution

```@docs
P3Scheme.size_distribution(::P3Scheme.P3Distribution)
P3Scheme.integral_bounds
P3Scheme.D_m
```

## Fall speeds

```@docs
P3Scheme.ice_terminal_velocities
```

## Processes

```@docs
P3Scheme.het_ice_nucleation
P3Scheme.ice_melt
P3Scheme.bulk_liquid_ice_collision_sources
P3Scheme.ice_self_collection
```

## Quadrature rules

```@docs
Quadrature
Quadrature.QuadratureRule
Quadrature.GaussLegendre
Quadrature.ChebyshevGauss
```

## Lookup tables

[`P3Scheme.with_tables`](@ref) returns a copy of the [`Parameters.Microphysics2MParams`](@ref) `mp`
whose `mp.ice.integration` is a [`P3Scheme.P3Tables`](@ref).
The tables replace the slope solve and the size-distribution quadratures of the ice,
see [Lookup tables](@ref P3-lookup-tables).

```@docs
P3Scheme.with_tables
P3Scheme.P3Tables
P3Scheme.P3TableGrid
```

# Aerosol model

```@docs
AerosolModel
AerosolModel.Mode_B
AerosolModel.Mode_κ
AerosolModel.AerosolDistribution
```

## Parameters

```@autodocs
Modules = [Parameters]
Pages   = [
    "AerosolATD.jl",
    "AerosolAsianDust.jl",
    "AerosolDesertDust.jl",
    "AerosolDust.jl",
    "AerosolFeldspar.jl",
    "AerosolFerrihydrite.jl",
    "AerosolIllite.jl",
    "AerosolKaolinite.jl",
    "AerosolMiddleEasternDust.jl",
    "AerosolSaharanDust.jl",
    "AerosolSeasalt.jl",
    "AerosolSulfate.jl",
    "Aerosol_H2SO4_Solution.jl",
]
```

# Aerosol activation

```@docs
AerosolActivation
AerosolActivation.mean_hygroscopicity_parameter
AerosolActivation.max_supersaturation
AerosolActivation.N_activated_per_mode
AerosolActivation.M_activated_per_mode
AerosolActivation.total_N_activated
AerosolActivation.total_M_activated
```

## Parameters

```@autodocs
Modules = [Parameters]
Pages   = ["AerosolActivation.jl", "AerosolModalNucleation.jl"]
```

# Artifact calling

```@docs
ArtifactCalling
ArtifactCalling.AIDA_ice_nucleation
```

# Heterogeneous ice nucleation

```@docs
HetIceNucleation
HetIceNucleation.dust_activated_number_fraction
HetIceNucleation.MohlerDepositionRate
HetIceNucleation.deposition_J
HetIceNucleation.ABIFM_J
HetIceNucleation.P3_deposition_N_i
HetIceNucleation.P3_het_N_i
HetIceNucleation.INP_concentration_frequency
HetIceNucleation.INP_concentration_mean
HetIceNucleation.deposition_rate
HetIceNucleation.immersion_limit_rate
HetIceNucleation.liquid_freezing_rate
HetIceNucleation.n_active
```

## Parameters

```@autodocs
Modules = [Parameters]
Pages   = ["IceNucleation.jl"]
```

# Homogeneous ice nucleation

```@docs
HomIceNucleation
HomIceNucleation.homogeneous_J_cubic
HomIceNucleation.homogeneous_J_linear
```

# Cloud diagnostics

```@docs
CloudDiagnostics
CloudDiagnostics.radar_reflectivity_1M
CloudDiagnostics.radar_reflectivity
CloudDiagnostics.effective_radius_const
CloudDiagnostics.effective_radius_Liu_Hallet_97
CloudDiagnostics.effective_radius
```

# Common Parameters

General parameters for thermodynamics, the environment, and base types that are shared across different microphysics parameterizations.

```@autodocs
Modules = [Parameters]
Pages   = [
    "Parameters.jl",
    "AbstractTypes.jl",
    "AirProperties.jl",
    "WaterProperties.jl",
    "TerminalVelocity.jl",
]
```

# Exponential integrators

Scalar and `2 × 2` matrix functions for the exact integration of linear decay
systems over a step.

```@docs
ExponentialIntegrators
ExponentialIntegrators.phi1_neg
ExponentialIntegrators.phi2_neg
ExponentialIntegrators.exp_phi1_phi2_neg
ExponentialIntegrators.psi1_psi2_neg
ExponentialIntegrators.dd_exp_phi1_phi2_neg
ExponentialIntegrators.metzler_det
ExponentialIntegrators.metzler_2x2_exp_phi1_phi2
```

# Utilities

Lightweight numerical utility functions shared across modules.

```@docs
Utilities
Utilities.clamp_to_nonneg
Utilities.promote_typeof
Utilities.real_float_type
Utilities.return_type_of
Utilities.find_zeros
Utilities.scan_zeros
Utilities.ϵ_numerics
Utilities.is_absent(::Real)
Utilities.precomputed
Utilities.gamma_inc
Utilities.gamma_inc_inv
Utilities.unrolled_logsumexp
Utilities.fac
Utilities.guarded_quotient
```

# Common utility functions

```@docs
Common
Common.G_func_liquid
Common.G_func_ice
Common.logistic_function
Common.logistic_function_integral
Common.H2SO4_soln_saturation_vapor_pressure
Common.a_w_xT
Common.a_w_eT
Common.a_w_ice
Common.Chen2022_vel_coeffs
Common.Chen2022_large_ice_table
Common.Chen2022_monodisperse_pdf
Common.Chen2022_exponential_pdf
Common.bounded_fall_speed
Common.volume_sphere_D
Common.volume_sphere_R
Common.ventilation_factor
Common.ventilation_coefficients
Common.KK2000_autoconversion
Common.KK2000_accretion
```

# Precipitation susceptibility

```@docs
PrecipitationSusceptibility.precip_susceptibility_rates
PrecipitationSusceptibility.precipitation_susceptibility_autoconversion
PrecipitationSusceptibility.precipitation_susceptibility_accretion
```


# Developer docs

```@autodocs
Modules = [ShowMethods]
```
