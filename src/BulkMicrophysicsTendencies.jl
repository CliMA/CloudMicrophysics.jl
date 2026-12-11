"""
    BulkMicrophysicsTendencies

Fused bulk microphysics source terms for atmospheric models.

Provides a dispatch-based API to compute all microphysics tendencies
in a single function call, enabling:
- Simplified integration in atmospheric models
- Point-evaluation suitable for quadrature over subgrid-scale fluctuations
- GPU-friendly pure function design

# Usage

```julia
using CloudMicrophysics.BulkMicrophysicsTendencies

# For 1-moment microphysics
tendencies = bulk_microphysics_tendencies(
    Instantaneous(), Microphysics1Moment(), mp, tps,
    ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno
)
(; dq_lcl_dt, dq_icl_dt, dq_rai_dt, dq_sno_dt) = tendencies
```
"""
module BulkMicrophysicsTendencies

import ..Parameters as CMP
import ..Utilities as UT
import ..ExponentialIntegrators as EI
import ..Microphysics0M as CM0
import ..Microphysics1M as CM1
import ..Microphysics2M as CM2
import ..MicrophysicsNonEq as CMNonEq
import ..P3Scheme as CMP3
import ..HetIceNucleation as CM_HetIce
import ...ThermodynamicsInterface as TDI
import ..Common as CO
import StaticArrays as SA
import UnrolledUtilities as UU

export MicrophysicsScheme,
    Microphysics0Moment,
    Microphysics1Moment,
    Microphysics2Moment,
    TendencyMode,
    Instantaneous,
    InstantaneousVerbose,
    LinearizedAverage,
    LinearizedAverageVerbose,
    bulk_microphysics_tendencies,
    no_rates,
    ThermodynamicConstraint,
    FixedDensityEnergy,
    FixedPressureEnthalpy,
    Condensates1M,
    coupled_step,
    coupled_step_1m,
    WarmRain2M,
    coupled_step_2m

#####
##### Singleton types for dispatch
#####

"""
    MicrophysicsScheme

Abstract type for microphysics scheme dispatch.
"""
abstract type MicrophysicsScheme end
Base.broadcastable(x::MicrophysicsScheme) = tuple(x)

"""
    Microphysics0Moment <: MicrophysicsScheme

Singleton type for 0-moment microphysics scheme dispatch.
"""
struct Microphysics0Moment <: MicrophysicsScheme end

"""
    Microphysics1Moment <: MicrophysicsScheme

Singleton type for 1-moment microphysics scheme dispatch.
"""
struct Microphysics1Moment <: MicrophysicsScheme end

"""
    Microphysics2Moment <: MicrophysicsScheme

Singleton type for 2-moment microphysics scheme dispatch.

This unified scheme handles:
- Warm rain only (Seifert-Beheng 2006) when ice parameters are not provided
- Warm rain + P3 ice when ice state is provided
"""
struct Microphysics2Moment <: MicrophysicsScheme end

# --- Tendency output mode dispatch ---

"""
    TendencyMode

Abstract type for selecting the output mode of `bulk_microphysics_tendencies`.
"""
abstract type TendencyMode end
Base.broadcastable(x::TendencyMode) = tuple(x)

"""
    Instantaneous <: TendencyMode

Return raw nonlinear tendencies from a single evaluation of all microphysical
processes (no linearization, no time-averaging).
"""
struct Instantaneous <: TendencyMode end

"""
    InstantaneousVerbose <: TendencyMode

Return all individual source terms alongside aggregated `dq_*_dt` tendencies.
Useful for model diagnostics. Only works with instantaneous (nonlinear) evaluation.
"""
struct InstantaneousVerbose <: TendencyMode end

"""
    LinearizedAverage <: TendencyMode

Return time-averaged tendencies computed via repeated linearized implicit substeps.
This is the mode used operationally by ClimaAtmos.
"""
struct LinearizedAverage <: TendencyMode end

"""
    LinearizedAverageVerbose <: TendencyMode

Return the time-averaged tendencies of [`LinearizedAverage`](@ref) and the time-averaged
rate of each process, with the `S_*` names of [`InstantaneousVerbose`](@ref).
"""
struct LinearizedAverageVerbose <: TendencyMode end


"""
    Condensates1M{FT} <: StaticArrays.FieldVector{4, FT}

Specific contents of the four 1-moment condensate species [kg/kg].

The fields are `q_lcl`, `q_icl`, `q_rai` and `q_sno`. The state is indexed by position or
by species name, for example `q[:q_lcl]`.
"""
struct Condensates1M{FT} <: SA.FieldVector{4, FT}
    q_lcl::FT
    q_icl::FT
    q_rai::FT
    q_sno::FT
end
SA.similar_type(::Type{<:Condensates1M}, ::Type{FT}, ::SA.Size{(4,)}) where {FT} = Condensates1M{FT}

@inline Base.getindex(q::Condensates1M, species::Symbol) = getproperty(q, species)
@inline Base.setindex(q::Q, v, species::Symbol) where {Q <: Condensates1M} =
    Base.setindex(q, v, Base.fieldindex(Q, species))


include(joinpath("solvers", "process_terms.jl"))
include(joinpath("solvers", "thermodynamics.jl"))
include(joinpath("solvers", "donor_linearization.jl"))
include(joinpath("solvers", "joint_relaxation.jl"))
include(joinpath("solvers", "exponential_cell_solve.jl"))
include(joinpath("solvers", "scheme_0m.jl"))
include(joinpath("solvers", "scheme_1m.jl"))
include(joinpath("solvers", "scheme_2m.jl"))
include(joinpath("solvers", "legacy_average.jl"))

end # module BulkMicrophysicsTendencies
