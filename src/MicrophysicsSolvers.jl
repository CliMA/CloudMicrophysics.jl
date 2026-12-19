"""
    MicrophysicsSolvers

Coupled cell solvers for bulk microphysics schemes with sedimentation.

Provides [`coupled_step`](@ref), a cell solver that integrates donor-linearized
microphysical conversions, joint `Γ`-consistent vapor relaxation, melting/freezing, and
sedimentation inflow (`S_in`) and fallout decay (`D_sed`) analytically over a step `Δt`
under a [`ThermodynamicConstraint`](@ref):

- [`FixedDensityEnergy`](@ref) — holds air density `ρ` and specific internal energy `e`
  fixed (isochoric moist heat capacity `c_vm`, internal-energy latent heats, and
  `(∂q_sat/∂T)_ρ`), matching an Eulerian grid cell or EDMF environment with prognostic
  `ρ` and `ρe`. All active processes and sedimentation are solved jointly.
- [`FixedPressureEnthalpy`](@ref) — holds ambient pressure `p` and specific enthalpy `h`
  fixed (isobaric moist heat capacity `c_pm`, enthalpy latent heats `L_v`, `L_s`, and
  `(∂q_sat/∂T)_p`), matching an adiabatic parcel or an EDMF updraft subdomain at the
  pressure of its environment. When a host already couples cloud condensation and ice
  deposition into its updraft scalar transport solve, setting
  `cloud_liquid_formation = nothing` and `cloud_ice_formation = nothing` in
  `Microphysics1MParams` lets `coupled_step` advance precipitation conversions, collisions,
  rain/snow vapor exchange, melting/freezing, and sedimentation without double-counting
  cloud vapor relaxation.

# Usage

```julia
import CloudMicrophysics.MicrophysicsSolvers as MS

q = MS.Condensates1M(q_lcl, q_icl, q_rai, q_sno)
step = MS.coupled_step(
    MS.Microphysics1Moment(), MS.FixedDensityEnergy(), mp, tps,
    ρ, T, w, q_tot, q, S_in, D_sed, Δt,
)
(; q_new, q_out, ΔT, rates, limiters) = step
```

where:
- `q_new` (`x_new` for 2-moment): end-of-step cell state ([`Condensates1M`](@ref) or
  [`WarmRain2M`](@ref)).
- `q_out` (`x_out` for 2-moment): sedimentation fallout through the bottom face over `Δt`.
- `ΔT`: cell temperature change from latent heating/cooling over `Δt` [K].
- `rates`: `NamedTuple` of realized post-limiter step-mean process rates [kg/kg/s].
- `limiters`: `NamedTuple` of active limiter scaling factors in `[0, 1]` (`1` if inactive).
"""
module MicrophysicsSolvers

import ..Parameters as CMP
import ..Utilities as UT
import ..ExponentialIntegrators as EI
import ..Microphysics1M as CM1
import ..Microphysics2M as CM2
import ..MicrophysicsNonEq as CMNonEq
import ..ThermodynamicsInterface as TDI
import StaticArrays as SA
import UnrolledUtilities as UU

export MicrophysicsScheme,
    Microphysics1Moment,
    Microphysics2Moment,
    ThermodynamicConstraint,
    FixedDensityEnergy,
    FixedPressureEnthalpy,
    Condensates1M,
    WarmRain2M,
    coupled_step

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
    Microphysics1Moment <: MicrophysicsScheme

Singleton type for 1-moment microphysics scheme dispatch.
"""
struct Microphysics1Moment <: MicrophysicsScheme end

"""
    Microphysics2Moment <: MicrophysicsScheme

Singleton type for 2-moment microphysics scheme dispatch (warm rain: Seifert-Beheng 2006).
"""
struct Microphysics2Moment <: MicrophysicsScheme end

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
include(joinpath("solvers", "scheme_1m.jl"))
include(joinpath("solvers", "scheme_2m.jl"))

end # module MicrophysicsSolvers
