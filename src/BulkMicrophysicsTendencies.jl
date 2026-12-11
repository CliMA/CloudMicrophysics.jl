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

include("bulk_process_terms.jl")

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

include("bulk_phase_change_thermodynamics.jl")
include("bulk_donor_step.jl")
include("bulk_joint_relaxation.jl")

# --- 1-Moment Microphysics ---

# --- Internal helpers ---

"""
    _microphysics_source_terms(
        ::Microphysics1Moment, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
    )

Compute the term of each 1-moment microphysics process.

Each term is a [`Transfer`](@ref), [`VaporExchange`](@ref) or [`VaporRelaxation`](@ref), and
its type gives the species of the process and the direction of its rate. A collision with a
cold and a warm branch has one term for each branch; the branches switch at freezing, and the
term of the inactive branch is zero. Below freezing, the rain collected by cloud ice and snow
freezes into snow, except for its liquid fraction `f_liq`, which stays rain: `f_liq` is zero at
and below `T_snow` (the `temperature_rain_collision_snow` of `mp`) and rises linearly to one at
freezing. Ice melts in rain collisions only at and above freezing: the collected cloud ice melts
into the rain, and snow melts by the heat of the collected rain.

# Arguments
- `mp`: 1-moment microphysics parameters.
- `tps`: thermodynamics parameters.
- `ρ`: air density [kg/m³].
- `T`: temperature [K].
- `w`: vertical velocity [m/s].
- `q_tot`, `q_lcl`, `q_icl`, `q_rai`, `q_sno`: specific contents of total water, cloud
  liquid, cloud ice, rain and snow [kg/kg].

# Returns
- `NamedTuple` of process terms. The terms of the two cloud phase changes store their
  relaxation timescale `τ` [s], which is `Inf` if the process is disabled.
"""
@inline function _microphysics_source_terms(
    ::Microphysics1Moment, mp::CMP.Microphysics1MParams, tps,
    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
)
    state = _source_state(mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    return _foldl_source_terms(merge, (;), mp, tps, state, _vapor_source_terms(mp, tps, state))
end

"""
    _source_state(mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)

Inputs of the 1-moment process rates, with negative values clamped to zero (robustness
against numerical errors): the state tuples `micro = (; q_tot, q_lcl, q_icl, q_rai, q_sno)`
and `thermo = (; ρ, T, w)`, and the size-distribution and fall-speed quantities `sd` (λ⁻¹,
n₀, v₀ of rain, snow and cloud ice), which are pow/exp-heavy and shared by several processes
of a species. If a vapor-driven phase change is enabled (`_vapor_coupling`), `thermo` also
holds the saturation vapor pressures over liquid and ice (`p_sat_liq` and `p_sat_ice`),
which those processes share.
"""
@inline function _source_state(mp::CMP.Microphysics1MParams, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    micro = (;
        q_tot = UT.clamp_to_nonneg(q_tot),
        q_lcl = UT.clamp_to_nonneg(q_lcl), q_icl = UT.clamp_to_nonneg(q_icl),
        q_rai = UT.clamp_to_nonneg(q_rai), q_sno = UT.clamp_to_nonneg(q_sno),
    )
    thermo = (; ρ = UT.clamp_to_nonneg(ρ), T, w)
    thermo =
        isnothing(_vapor_coupling(mp.processes)) ? thermo :
        (; thermo..., p_sat_liq = TDI.saturation_vapor_pressure_over_liquid(tps, T),
            p_sat_ice = TDI.saturation_vapor_pressure_over_ice(tps, T))
    return (; micro, thermo, sd = CM1.size_distr_parameters(mp, micro, thermo))
end

"""
    _vapor_source_terms(mp, tps, state)

The terms of the four vapor-driven phase changes of the 1-moment scheme at the `state` of
`_source_state`: the two cloud phase changes (bidirectional, with their relaxation timescales
without Γ, `Inf` when disabled; for cloud ice, also the timescale of the other direction) and the
two exchanges of the precipitation with the vapor.
"""
@inline function _vapor_source_terms(mp::CMP.Microphysics1MParams, tps, (; micro, thermo, sd))
    procs = mp.processes
    (; ρ, T) = thermo
    FT = UT.promote_typeof(ρ, T, values(micro)...)
    (S_icl, τ_icl, τ_icl_rev) =
        CMNonEq._conv_τ_τ_reverse_vap_to_q_icl(procs.cloud_ice_formation, mp, tps, micro, thermo)
    return (;
        S_phase_change_vap_lcl = VaporRelaxation(:q_lcl,
            CMNonEq.conv_q_vap_to_q_lcl(procs.cloud_liquid_formation, mp, tps, micro, thermo),
            CMNonEq.τ_vap_to_q_lcl(procs.cloud_liquid_formation, mp, tps, micro, thermo),
        ),
        S_phase_change_vap_icl = VaporRelaxation(:q_icl, S_icl, τ_icl,
            CMNonEq.INP_limiter(
                one(FT), tps, T; micro.q_lcl, CMNonEq._ice_deposition_limits(procs.cloud_ice_formation, mp)...,
            ),
            τ_icl_rev,
        ),
        S_phase_change_vap_rai = VaporExchange(:q_rai,
            CM1.conv_q_rai_to_q_vap(procs.rain_condensation_evaporation, mp, tps, micro, thermo, sd),
        ),
        S_phase_change_vap_sno = VaporExchange(:q_sno,
            CM1.conv_q_sno_to_q_vap(procs.snow_deposition_sublimation, mp, tps, micro, thermo, sd),
            CM1._snow_deposition_blocked(procs.snow_deposition_sublimation, tps, micro, thermo),
        ),
    )
end

"""
    _foldl_source_terms(op, init, mp, tps, state, vapor)

Left fold of `op` over the terms of the 1-moment processes at the `state` of `_source_state`:
`op(acc, terms)` is called with the `NamedTuple` of the terms of one process at a time, in the
order of the terms of `_microphysics_source_terms`, so that a rate is consumed as soon as it
is computed. `vapor` holds the terms of the four vapor-driven phase changes, from
`_vapor_source_terms` or solved jointly by `_vapor_terms`.
"""
@inline function _foldl_source_terms(
    op::F, init, mp::CMP.Microphysics1MParams, tps, (; micro, thermo, sd), vapor,
) where {F}
    procs = mp.processes
    (; ρ, T) = thermo
    FT = UT.promote_typeof(ρ, T, values(micro)...)

    # --- Phase change: vapor ↔ cloud condensate (bidirectional, ±) ---
    acc = op(init, (; vapor.S_phase_change_vap_lcl, vapor.S_phase_change_vap_icl))

    # --- Autoconversion (cloud → precipitation, ≥ 0) ---
    S_acnv_lcl_rai =
        Transfer(:q_lcl => :q_rai, CM1.conv_q_lcl_to_q_rai(procs.rain_autoconversion, mp, tps, micro, thermo))
    acc = op(acc, (; S_acnv_lcl_rai))
    S_acnv_icl_sno =
        Transfer(:q_icl => :q_sno, CM1.conv_q_icl_to_q_sno(procs.snow_autoconversion, mp, tps, micro, thermo, sd))
    acc = op(acc, (; S_acnv_icl_sno))

    # --- Accretion (collisions between species) ---
    T_freeze, T_snow = TDI.T_freeze(tps), mp.temperature_rain_collision_snow
    is_warm = T >= T_freeze
    # Liquid fraction of the rain collected by cloud ice and snow: the collected rain freezes as fast as its
    # latent heat is conducted away, a rate proportional to T_freeze - T, approximated by a linear ramp
    f_liq = ifelse(is_warm, one(FT), ifelse(T <= T_snow, zero(FT), (T - T_snow) / (T_freeze - T_snow)))

    # Cloud liquid + rain → rain
    S_accr_lcl_rai =
        Transfer(:q_lcl => :q_rai, CM1.accretion(procs.cloud_liquid_rain_accretion, mp, tps, micro, thermo, sd))
    acc = op(acc, (; S_accr_lcl_rai))

    # Cloud liquid + snow: product goes to sno (cold) or rai (warm), plus thermal melt.
    # The previous accretion versions return a single number, this one has to return a tuple.
    (; S_accr, S_melt) = if isnothing(procs.cloud_liquid_snow_accretion)
        (; S_accr = zero(FT), S_melt = zero(FT))
    else
        CM1.accretion(procs.cloud_liquid_snow_accretion, mp, tps, micro, thermo, sd)
    end
    S_accr_lcl_sno_cold = Transfer(:q_lcl => :q_sno, ifelse(is_warm, zero(FT), S_accr)) # cold
    S_accr_lcl_sno_warm = Transfer(:q_lcl => :q_rai, ifelse(is_warm, S_accr, zero(FT))) # warm
    S_accr_melt_lcl_sno = Transfer(:q_sno => :q_rai, S_melt) # thermal melt, zero when cold
    acc = op(acc, (; S_accr_lcl_sno_cold, S_accr_lcl_sno_warm, S_accr_melt_lcl_sno))

    # Cloud ice + rain: the collected cloud ice forms snow (cold) or melts into the rain (warm)
    S_icl_rai = CM1.accretion(procs.cloud_ice_rain_accretion, mp, tps, micro, thermo, sd)
    S_accr_icl_rai = Transfer(:q_icl => :q_sno, ifelse(is_warm, zero(FT), S_icl_rai)) # cold
    S_accr_melt_icl_rai = Transfer(:q_icl => :q_rai, ifelse(is_warm, S_icl_rai, zero(FT))) # warm
    acc = op(acc, (; S_accr_icl_rai, S_accr_melt_icl_rai))

    # Rain frozen in cloud ice + rain collision → snow (1 - f_liq of the collected rain), zero when warm
    S_accr_freeze_icl_rai = Transfer(:q_rai => :q_sno,
        (1 - f_liq) * CM1.accretion_rain_sink(procs.cloud_ice_rain_accretion, mp, tps, micro, thermo, sd),
    )
    acc = op(acc, (; S_accr_freeze_icl_rai))

    # Cloud ice + snow → snow
    S_accr_icl_sno =
        Transfer(:q_icl => :q_sno, CM1.accretion(procs.cloud_ice_snow_accretion, mp, tps, micro, thermo, sd))
    acc = op(acc, (; S_accr_icl_sno))

    # Rain-snow collisions: the collected rain freezes into snow (1 - f_liq of it, zero when warm);
    # snow melts only by the heat of the collected rain (thermal melt, zero when cold)
    (; S_rai_sno, S_melt) = CM1.accretion_snow_rain(procs.rain_snow_accretion, mp, tps, micro, thermo, sd)
    S_accr_rai_sno_cold = Transfer(:q_rai => :q_sno, (1 - f_liq) * S_rai_sno)
    S_accr_melt_rai_sno = Transfer(:q_sno => :q_rai, ifelse(is_warm, S_melt, zero(FT)))
    acc = op(acc, (; S_accr_rai_sno_cold, S_accr_melt_rai_sno))

    # --- Phase change: precipitation ↔ vapor ---
    acc = op(acc, (; vapor.S_phase_change_vap_rai, vapor.S_phase_change_vap_sno))

    # --- Melting ---
    S_melt_icl_lcl =
        Transfer(:q_icl => :q_lcl, CM1.conv_q_icl_to_q_lcl(procs.cloud_ice_melt, mp, tps, micro, thermo, sd))
    acc = op(acc, (; S_melt_icl_lcl))
    S_melt_sno_rai =
        Transfer(:q_sno => :q_rai, CM1.conv_q_sno_to_q_rai(procs.snow_melt, mp, tps, micro, thermo, sd))
    acc = op(acc, (; S_melt_sno_rai))

    # --- Freezing ---
    S_freeze_lcl_icl =
        Transfer(:q_lcl => :q_icl, CM1.conv_q_lcl_to_q_icl(procs.cloud_liquid_freezing, mp, tps, micro, thermo))
    return op(acc, (; S_freeze_lcl_icl))
end

"""
    _latent_heating(Δq, tps)

Temperature change [K] from the latent heat of the species change `Δq`, a
[`Condensates1M`](@ref) [kg/kg], with the reference latent heats and the dry-air specific
heat of the substep temperature update: `(L_v (Δq_lcl + Δq_rai) + L_s (Δq_icl + Δq_sno)) / c_p`.
"""
@inline function _latent_heating(Δq::Condensates1M, tps)
    cp_d = TDI.TD.Parameters.cp_d(tps)
    Lv = TDI.TD.Parameters.LH_v0(tps)
    Ls = TDI.TD.Parameters.LH_s0(tps)
    return (Lv * (Δq.q_lcl + Δq.q_rai) + Ls * (Δq.q_icl + Δq.q_sno)) / cp_d
end

"""
    linearized_step_1m(mp, tps, ρ, T, w, q_tot, q, Δt)

Compute one linearized substep of width `Δt` for the 1-moment species `q`.

The substep returns the time-averaged tendencies of the species, the rate of each process
over the substep, and the factors of its limiters.

With the default option `JointVaporRelaxation` the four vapor-driven phase changes enter
the linearization through the transfers solved by one joint, Γ-consistent relaxation of the
shared vapor excess (`_joint_vapor_transfers`, Morrison & Milbrandt 2015, Appendix C), as
[`JointVaporTransfer`](@ref) terms; with `PerProcessVaporRelaxation` the per-process terms
stay as they are (`_vapor_terms`). The donor-based linearization of the terms is then advanced
over the substep as the option `substep_solver` of the processes selects: by backward Euler
steps with `BackwardEulerSubstep` (the default, `_backward_euler_donor_step`), or by its
solution in time with `ExponentialSubstep` (`_exponential_donor_step`). A first solve gives
the realized transfers and the realized heating of all phase changes (with the latent-heat
factors of the substep temperature update, `_latent_heating`). From them:

- vapor limiter: if the solved vapor would fall below the lower saturation at the updated
  temperature (linearized, `q_smin + λ_min ΔT`, `_saturation_state`), the vapor sources are
  scaled by `α_cap = 1 - gap / (Γ_min Σe Δt)` (reducing the sources by `R` raises the vapor by `R`
  and lowers the saturation by `(Γ_min - 1) R`). This removes deposition that a pool exhausted
  within the substep (e.g. liquid taken by freezing) could not feed.
- latent-heating limiter: if the realized heating or cooling of all phase changes exceeds
  `max_latent_heating_rate × Δt`, the realized transfers of the terms that change phase are
  scaled by `f_lim`; transfers within one phase are not scaled.

Each solver applies the two factors in its own way. Should the realized heating still exceed
the bound (pools feeding each other in the backward Euler step) or the condensate grow by more
than the available vapor, the substep tendencies and rates are scaled uniformly by `g_uniform`
(heating and the vapor budget are linear in them, so both bounds are then met exactly; the
condensate pools are non-negative by construction of the decays). Negative species are clamped
to zero on input.

# Arguments
- `q`: species, as a [`Condensates1M`](@ref) [kg/kg].
- `Δt`: width of the substep [s].
- The other arguments are those of `_microphysics_source_terms`.

# Returns
- `(; dq_dt, rates, α_cap, f_lim, g_uniform)`: the tendencies, as a [`Condensates1M`](@ref)
  [kg/kg/s], the rate of each process from [`donor_rates`](@ref) [kg/kg/s], and the factors of
  the vapor limiter, the heating limiter and the uniform scaling [-].
"""
@inline function linearized_step_1m(mp::CMP.Microphysics1MParams, tps, ρ, T, w, q_tot, q::Q, Δt) where {Q}
    FT = eltype(q)
    q = max.(q, zero(FT))   # non-negative pools (hosts may pass slightly negative reconstructed values)
    q_min = TDI.TD.Parameters.q_min(tps)
    solver = mp.processes.substep_solver
    state = _source_state(mp, tps, ρ, T, w, q_tot, q...)
    vapor = _vapor_source_terms(mp, tps, state)
    (vapor, sf) = _vapor_terms(_vapor_coupling(mp.processes), vapor, tps, ρ, T, q_tot, q, Δt, state.thermo)
    init = (LinearizedTendency(Q), (;))
    (lin, terms) = _foldl_source_terms(init, mp, tps, state, vapor) do (lin, terms), new_terms
        @inline
        (donor_linearization!(lin, new_terms, q, q_min, Δt, solver), merge(terms, new_terms))
    end
    (; q2, rates, α_cap, f_lim) = _donor_step(solver, mp, tps, lin, terms, q, sf, q_tot, q_min, Δt)
    g_uniform = _uniform_scale(solver, mp, tps, q, q2, q_tot, Δt)

    dq_dt = (q2 - q) * (g_uniform / Δt)
    return (; dq_dt, rates = UU.unrolled_map(r -> g_uniform * r, rates), α_cap, f_lim, g_uniform)
end

"""
    _donor_step(solver, mp, tps, lin, terms, q, sf, q_tot, q_min, Δt)

Advance the species `q` over a substep of width `Δt` with the donor-based linearization `lin`
of the `terms` and the vapor and latent-heating limiters of `linearized_step_1m`, and return
`(; q2, rates, α_cap, f_lim)`: the species at the end of the substep, the rate of each term
over it [kg/kg/s], and the factors of the two limiters. `sf` holds the saturation quantities
of the vapor limiter (`_vapor_terms`).

`_backward_euler_donor_step` and `_exponential_donor_step` describe the two solvers.
"""
@inline _donor_step(::CMP.BackwardEulerSubstep, args...) = _backward_euler_donor_step(args...)
@inline _donor_step(::CMP.ExponentialSubstep, args...) = _exponential_donor_step(args...)

"""
    _backward_euler_donor_step(mp, tps, lin, terms, q, sf, q_tot, q_min, Δt)

[`_donor_step`](@ref) with up to two backward Euler steps ([`backward_euler_solve`](@ref)).

The first step gives the factors `α_cap` and `f_lim` of the limiters (`_limiter_factors`).
The second step scales the vapor sources by `α_cap f_lim` and the decays of every donor's
terms that change phase by the factor `f_k` of [`_donor_limiter_scale`](@ref), which scales
their realized transfer by `f_lim`. It is taken only when one of the factors is below 1, since
it would otherwise repeat the first.
"""
@inline function _backward_euler_donor_step(mp, tps, lin, terms, q::Q, sf, q_tot, q_min, Δt) where {Q}
    FT = eltype(q)
    # total decay of each donor by its terms that change phase
    Dpc = first(limiter_decay_totals(terms, q, q_min, Δt))
    # A transfer changes phase if its donor (column of M) and its receiver (row) differ in phase. The decay of the
    # donor's other terms is the sum of its column over the other species of its phase: its total decay minus its
    # phase-change decay would lose it to rounding where the phase changes decay the donor much faster.
    is_ice = SA.SVector(map(_is_ice, fieldnames(Q)))
    changes_phase = is_ice .!= is_ice'
    is_diagonal = SA.SMatrix{length(Q), length(Q), Bool}(SA.I)
    Dcol = Q(vec(sum(ifelse.(.!changes_phase .& .!is_diagonal, lin.M, zero(FT)); dims = 1)))
    q1 = backward_euler_solve(lin, q, one(FT), Δt)
    (; α_cap, f_lim) = _limiter_factors(mp, tps, lin, q, q1, sf, q_tot, Δt)
    f_k = _donor_limiter_scale.(f_lim, Dpc, Dcol, Δt)

    # The second step scales the decays of the terms that change phase by the factor of their donor, which makes the
    # diagonal entry of a donor minus its total decay, f_k Dpc + Dcol; with both limiters inactive, it is the first.
    q2 = if (α_cap == one(FT)) & (f_lim == one(FT))
        q1
    else
        D = ifelse.(isone.(f_k), -SA.diag(lin.M), f_k .* Dpc .+ Dcol)
        M_lim = ifelse.(is_diagonal, -D', ifelse.(changes_phase, f_k' .* lin.M, lin.M))
        backward_euler_solve(LinearizedTendency{Q, typeof(M_lim), typeof(lin.e)}(M_lim, lin.e), q, α_cap * f_lim, Δt)
    end
    rates = donor_rates(terms, q, q2, q2, q2, α_cap * f_lim, q_min, Δt, f_k)
    return (; q2, rates, α_cap, f_lim)
end

"""
    _exponential_donor_step(mp, tps, lin, terms, q, sf, q_tot, q_min, Δt)

[`_donor_step`](@ref) with the solution in time of the linearization
([`exponential_solve`](@ref)). The matrix functions of the linearization are evaluated once
([`ExponentialPropagator`](@ref)), and the limiters use that the solution is linear in the
sources and in the initial species:

- The mass that each species loses to the vapor in a solve is bounded by what its decay
  removes from its initial pool alone (`_vapor_sink_limits`, `_bounded_sinks`); the mass
  beyond the bound stays in the species.
- The solve with the unscaled sources gives the factor `α_cap` of the vapor limiter
  (`_vapor_limiter_α`), and the solve with the sources scaled by `α_cap` the species `q_α` and
  their heating `ΔT_α`.
- The substep ends at `f_lim q_α + (1 - f_lim) q_0`, where `q_0` is the end of the substep
  without phase changes ([`exponential_solve_within_phase`](@ref)), which does not heat. The
  realized transfer of every term that changes phase is then `f_lim` times that of the solve
  with `α_cap`, also for pools that feed each other. The species are a convex combination of
  two non-negative states, and the transfers within a phase act on the corresponding
  combination of the means of the species.
- With no melt bound (`melt_max = Inf`), `f_lim` is the smaller of the heating factor
  `min(1, ΔT_max / |ΔT_α|)` (bounding `f_lim ΔT_α` by `ΔT_max = max_latent_heating_rate × Δt`,
  to the rounding of the species in `ΔT_α`) and the vapor-budget factor (bounding the gain of
  the condensate by the vapor available at the start of the substep).

The substep is the cell step without sedimentation (`_exponential_cell_solve`).
"""
@inline function _exponential_donor_step(mp, tps, lin, terms, q::Q, sf, q_tot, q_min, Δt) where {Q}
    FT = eltype(q)
    ΔT_max = mp.max_latent_heating_rate * Δt
    q_vap = max(q_tot - sum(q), zero(FT))
    return _exponential_cell_solve(
        ReferenceHeating(tps), ΔT_max, FT(Inf), lin, terms, q, q, zero(q), zero(q), sf, q_vap, q_min, Δt,
    )
end

"""
    _exponential_cell_solve(heating, ΔT_max, melt_max, lin, terms, q, pools, S_in, D_sed, sf, q_vap, q_min, Δt)

The solution in time of the donor-based linearization `lin` of the `terms` over a step of
width `Δt`, with the sources `S_in` [kg/kg/s] and the decay rates `D_sed` [1/s] of the
sedimentation into and out of a cell, and with the limiters of `_exponential_donor_step`,
which is this solve without sedimentation. Returns `(; q2, q_mean, rates, α_cap, f_lim)`: the
species at the end of the step, the means over the step that the transfers within a phase
act on (the species leave the cell at the rate `D_sed q_mean`), the rate of each term
[kg/kg/s], and the factors of the vapor limiter and of the phase changes.

The limiters act on the microphysical change of the species, `q_new - q - S_in Δt + D_sed
q_mean Δt`, which leaves out the sedimentation:

- `heating` gives the temperature change of the phase changes ([`phase_change_ΔT`](@ref)) for
  the vapor limiter and for the bound `ΔT_max` [K] on it (`_heating_factor`).
- `melt_max` bounds the mass of ice that melts [kg/kg]; see `_bound_melt`.
- The condensate gains at most the vapor `q_vap` of the start of the step.
- The mass that each species loses to the vapor is bounded (`_vapor_sink_limits`,
  `_bounded_sinks`; wrapped by `_vapor_sink_bound`): by the transfer of a decay that is
  matched to a transfer, and by what the decay of a rate removes from the pool `q + S_in Δt`
  in a box. The mass beyond the bound stays in the species.

`pools` holds the species at which the decays of the terms were formed
([`LinearizationPools`](@ref), or `q`), and `sf` the saturation quantities of the vapor
limiter (`_vapor_terms`).
"""
@inline function _exponential_cell_solve(
    heating, ΔT_max, melt_max, lin, terms, q::Q, pools, S_in, D_sed, sf, q_vap, q_min, Δt,
) where {Q}
    FT = eltype(q)
    e = Q(lin.e...)
    inflow = S_in * Δt
    propagator = ExponentialPropagator(lin, Δt, D_sed)
    (x_sink, sink_pool) = _vapor_sink_limits(lin, terms, pools, q_min, Δt)
    # change of the species by the microphysics, from their end state and their mean over the step
    microphysical_change(q_end, q_mean) = q_end - q - inflow + D_sed .* q_mean * Δt

    # In both solves, the excess of the vapor sinks over their transfers stays in the species: the vapor limiter
    # sees the vapor that the bounded sinks leave.
    (q1, q1_mean) = exponential_solve(propagator, q, e + S_in)
    q1 += last(_bounded_sinks(x_sink .* q1_mean, sink_pool))
    Δq1 = microphysical_change(q1, q1_mean)
    q_v1 = q_vap - sum(Δq1)
    α_cap = _vapor_limiter_α(phase_change_ΔT(heating, Δq1), q_v1, e, sf, Δt)

    (q_α, q_α_mean) = exponential_solve(propagator, q, α_cap * e + S_in)
    (sink_fraction, sink_excess) = _bounded_sinks(x_sink .* q_α_mean, sink_pool)
    q_α += sink_excess
    Δq_α = microphysical_change(q_α, q_α_mean)
    f_lim = min(
        _heating_factor(heating, Δq_α, ΔT_max),
        _bounded_fraction(_melted_mass(lin, q_α_mean, Δt), melt_max),
        _bounded_fraction(sum(Δq_α), max(q_vap, zero(FT))),
    )

    (q_0, q_0_mean) = exponential_solve_within_phase(lin, q, Δt, S_in, D_sed)
    w = one(FT) - f_lim
    q2 = f_lim * q_α + w * q_0
    q_mean = f_lim * q_α_mean + w * q_0_mean
    q_phase = f_lim * q_α_mean
    q_vapor = sink_fraction .* q_phase
    solver = CMP.ExponentialSubstep()
    rates = donor_rates(terms, pools, q_mean, q_phase, q_vapor, α_cap * f_lim, q_min, Δt, one.(q), solver)
    return (; q2, q_mean, rates, α_cap, f_lim)
end

"""
    _melted_mass(lin, q_mean, Δt)

Mass of ice that melts over a step of width `Δt` [kg/kg]: the transfers of the
[`LinearizedTendency`](@ref) `lin` from the ice species to the liquid species, acting on the
means `q_mean` of the species over the step.
"""
@inline function _melted_mass((; M)::LinearizedTendency{Q}, q_mean, Δt) where {Q}
    FT = eltype(q_mean)
    is_ice = SA.SVector(map(_is_ice, fieldnames(Q)))
    M_melt = ifelse.(.!is_ice .& is_ice', M, zero(FT))  # rows of liquid receivers, columns of ice donors
    return sum(M_melt * q_mean) * Δt
end

# Dimensionless vapor-sink decay numbers `x` and per-species sink bounds `from_pool` [kg/kg]
# shared across the two solves of `_exponential_cell_solve`.
@inline function _vapor_sink_limits((; M)::LinearizedTendency{Q}, terms, q::Q, q_min, Δt) where {Q}
    FT = eltype(q)
    x = max.(-Q(vec(sum(M; dims = 1))), zero(FT)) * Δt
    return (x, q .* x .* EI.phi1_neg.(x))
end
@inline function _vapor_sink_limits(
    (; M)::LinearizedTendency{Q}, terms, pools::LinearizationPools{Q}, q_min, Δt,
) where {Q}
    FT = eltype(pools.rate)
    x = max.(-Q(vec(sum(M; dims = 1))), zero(FT)) * Δt
    x_box = _box_vapor_decays(terms, pools, q_min, Δt) * Δt
    return (x, (pools.start + pools.inflow) .* x_box .* EI.phi1_neg.(x_box))
end

"""
    _vapor_sink_bound(lin, terms, pools, q_mean, q_min, Δt)

Bound of the mass that each species loses to the vapor over an exponential substep or cell
step. Returns `(fraction, excess)`, two states like `q_mean`: the fraction of the loss of each
species within the bound, and the mass beyond it [kg/kg], which stays in the species.

The decay of a species to the vapor, `D`, is the negative sum of its column of `M`, and the
species loses `D q_mean Δt` over the step with its mean `q_mean`.

- In a substep without sedimentation (`pools` is the state `q` at its start), the bound is
  what the decay removes from the initial pool alone, `q (1 - exp(-D Δt))`, which is the
  transfer that a matched decay represents (`_transfer_coefficients`).
- In a cell step (`pools` are its [`LinearizationPools`](@ref)), the bound is
  `q_total (1 - exp(-x))` with the mass `q_total` that is in the cell at the start of the
  step or enters it by sedimentation. For a decay matched to a transfer, `x` is the decay
  number that removes the transfer from `q_total` in a box, so the bound is the transfer
  (`_matched_decay` of a [`SedimentingPool`](@ref)). For the decay of a
  [`VaporExchange`](@ref), `x = D Δt`.

The loss and the bound differ where other species or sources refill the pool within the
step. A pool that the vapor exchange empties has a fast matched decay, which then also
takes what the pool gains: rain that evaporates entirely into subsaturated air would lose the
rain that autoconversion adds within the step, and the vapor would end above saturation.
`_exponential_cell_solve` precomputes the per-species limits once via `_vapor_sink_limits`
and applies `_bounded_sinks` to both solves.
"""
@inline function _vapor_sink_bound(lin::LinearizedTendency{Q}, terms, pools, q_mean, q_min, Δt) where {Q}
    (x, from_pool) = _vapor_sink_limits(lin, terms, pools, q_min, Δt)
    return _bounded_sinks(x .* q_mean, from_pool)
end

# fraction of the loss `realized` of each species within its bound, and the loss beyond the bound
@inline function _bounded_sinks(realized, bound)
    FT = eltype(realized)
    is_within = realized .<= bound
    fraction = ifelse.(is_within, one(FT), bound ./ max.(realized, floatmin(FT)))
    return (fraction, ifelse.(is_within, zero(FT), realized - bound))
end

# Decay rates of the species to the vapor in a cell step [1/s], with the decay matched to a transfer as in a box
# that holds the mass that is in the cell at the start of the step or enters it: the decays of the bound of
# `_vapor_sink_bound`.
@inline _box_vapor_decays(terms, pools::LinearizationPools, q_min, Δt) = UU.unrolled_reduce(
    (acc, t) -> (@inline; _add_box_vapor_decay(acc, t, pools, q_min, Δt)), values(terms), zero(pools.rate),
)
@inline _add_box_vapor_decay(acc, ::Transfer, pools, q_min, Δt) = acc
@inline function _add_box_vapor_decay(
    acc, t::Union{VaporExchange{Condensate}, VaporRelaxation{Condensate}, JointVaporTransfer{Condensate}}, pools,
    q_min, Δt,
) where {Condensate}
    (_, D) = donor_coefficients(t, _box_pool(t, pools), q_min, Δt, _unit_scale(pools), CMP.ExponentialSubstep())
    return Base.setindex(acc, acc[Condensate] + D, Condensate)
end
@inline _box_pool(::VaporExchange, pools) = pools.rate
@inline _box_pool(::Union{VaporRelaxation, JointVaporTransfer}, pools) = pools.start + pools.inflow

"""
    coupled_step_1m(constraint, mp, tps, ρ, T, w, q_tot, q, S_in, D_sed, Δt)

Advance the 1-moment species `q` of one grid cell over a step of width `Δt` with the
microphysics and the sedimentation through the cell acting together, and return their end
state, the mass that leaves the cell, and the temperature change of the phase changes.

Sedimentation enters as two rates per species: the inflow `S_in` from above and the decay
`D_sed` of the species by fall-out through the bottom face of the cell (the fall speed over
the depth of the cell). With them, the donor-based linearization of the processes
(`donor_linearization`) is integrated in time as in the substep with `ExponentialSubstep`
(`_exponential_cell_solve`): `D_sed` adds to the decays of the species, and `S_in` to their
sources. With `S_in = 0` and `D_sed = 0`, the step is that substep with the thermodynamics of
`constraint`. The step is taken once per call; a host that takes several steps within its
time step updates the temperature, the total water and the inflow between them.

- Rates: the process rates are evaluated at the means of the species over the step under
  sedimentation alone, `q φ₁(-D_sed Δt) + S_in Δt φ₂(-D_sed Δt)` (`ExponentialIntegrators`),
  with the vapor content `q_tot - sum(q)` of the start of the step. A species that enters an
  empty cell takes part in the processes of the step: rain that falls into subsaturated air
  evaporates in the step in which it arrives.
- Vapor sinks: the transfer of a species to the vapor is bounded by the pool `q + S_in Δt`.
  The decay matched to the transfer is that of a box that holds the pool, times the ratio of
  the pool to the mean of the species under sedimentation alone (`_matched_decay` of a
  `SedimentingPool`): a cell of a steady rain shaft evaporates at the rate of the scheme also
  where `D_sed Δt` is large. The decay is bounded by the rate per unit of the mean content
  at which the rate is evaluated: by 5/4 of it for rain and snow, and by the decay of an
  evaporation that the scheme bounds by the pool (`JointVaporTransfer`). The mass that a
  species loses to the vapor is bounded by its transfer, also where other species feed the
  species within the step (`_vapor_sink_limits`, `_bounded_sinks`); the mass beyond the bound
  stays in the species.
- Thermodynamics: `constraint` is [`FixedDensityEnergy`](@ref) for a grid cell of a model
  with density and energy as prognostic variables, or [`FixedPressureEnthalpy`](@ref) for a
  subdomain at the pressure of its environment. It sets the latent-heat feedback of the
  vapor-driven phase changes (`_saturation_state`) and the temperature change
  ([`phase_change_ΔT`](@ref)).
- Melt: the melting ends where it has cooled the cell to freezing. The transfers from ice
  to liquid are bounded by a closed form of the fall of the temperature to freezing under
  the melting and the exchanges with the vapor (`_bound_melt`).
- Limiters: the vapor limiter and the bounds on the heating and on the gain of the
  condensate of `_exponential_cell_solve` act on the change of the species by the
  microphysics, `q_new - q - S_in Δt + q_out`.

# Arguments
- `constraint`: [`ThermodynamicConstraint`](@ref) of the step.
- `mp`: 1-moment microphysics parameters; `tps`: thermodynamics parameters.
- `ρ`: air density [kg/m³]; `T`: temperature [K]; `w`: vertical velocity [m/s].
- `q_tot`: specific content of total water at the start of the step, the vapor plus `q`
  [kg/kg].
- `q`: species at the start of the step, as a [`Condensates1M`](@ref) [kg/kg].
- `S_in`: sedimentation inflow rate of each species, as a state like `q` [kg/kg/s].
- `D_sed`: sedimentation decay rate of each species, as a state like `q` [1/s].
- `Δt`: width of the step [s], positive.

Negative `q`, `S_in` and `D_sed` are treated as zero. Arguments of several number types are
promoted to one; a step width of another float type takes that of the state.

# Returns
`NamedTuple` with the fields:
- `q_new`: species at the end of the step [kg/kg].
- `q_out`: mass of each species that leaves the cell through its bottom face over the step,
  `D_sed q_mean Δt` with the mean of the species over the step [kg/kg]. The species change by
  `q_new - q = S_in Δt - q_out` plus the change by the microphysics, and the vapor changes
  by minus the sum of the latter.
- `ΔT`: temperature change of the cell by the phase changes of the step [K].
- `rates`: mean rate of each process over the step [kg/kg/s], with the names of
  `InstantaneousVerbose`.
- `α_cap`, `f_lim`, `f_melt`: factor of the vapor limiter, factor of the phase changes
  (`_exponential_cell_solve`), and the fraction of the melt that its bound leaves [-].
"""
@inline function coupled_step_1m(
    constraint::ThermodynamicConstraint, mp::CMP.Microphysics1MParams, tps, ρ, T, w, q_tot, q::Condensates1M,
    S_in, D_sed, Δt,
)
    # one number type for the state and the step width: that of the state for a step width of another float type
    FT_state = UT.promote_typeof(ρ, T, w, q_tot, zero(eltype(q)), zero(eltype(S_in)), zero(eltype(D_sed)))
    Δt_state = _step_width(FT_state, Δt)
    FT = UT.promote_typeof(zero(FT_state), Δt_state)
    Q = Condensates1M{FT}
    return _coupled_step_1m(
        constraint, mp, tps, FT(ρ), FT(T), FT(w), FT(q_tot),
        max.(Q(q...), zero(FT)), max.(Q(S_in...), zero(FT)), max.(Q(D_sed...), zero(FT)), FT(Δt_state),
    )
end

# `coupled_step_1m` for non-negative species, inflows and decays of one number type
@inline function _coupled_step_1m(constraint, mp, tps, ρ, T, w, q_tot_start, q::Q, S_in::Q, D_sed::Q, Δt) where {Q}
    FT = eltype(q)
    q_min = TDI.TD.Parameters.q_min(tps)
    q_vap = max(q_tot_start - sum(q), zero(FT))
    q_tot = q_vap + sum(q)

    # means of the species over the step under sedimentation alone, at which the rates are evaluated
    inflow = S_in * Δt
    q_rate = Q(map(_residence_mean, D_sed * Δt, q, inflow))
    q_tot_rate = q_vap + sum(q_rate)
    state = _source_state(mp, tps, ρ, T, w, q_tot_rate, q_rate...)
    vapor_rates = _vapor_source_terms(mp, tps, state)
    coupling = _vapor_coupling(mp.processes)
    # The vapor sinks remove at most the mass that is in the cell at the start of the step or enters it.
    pool = q + inflow
    (vapor, sf) =
        _vapor_terms(coupling, vapor_rates, tps, ρ, T, q_tot_rate, q_rate, Δt, state.thermo, constraint, pool)
    terms = _foldl_source_terms(merge, (;), mp, tps, state, vapor)

    heating = _heating(constraint, tps, T, q_tot, q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
    (terms, f_melt, melt_max) = _bound_melt(heating, tps, terms, vapor_rates, T, q_rate, q_min, Δt)

    pools = LinearizationPools(q_rate, q, inflow)
    lin = donor_linearization(terms, pools, q_min, Δt, CMP.ExponentialSubstep())
    ΔT_max = mp.max_latent_heating_rate * Δt
    (; q2, q_mean, rates, α_cap, f_lim) =
        _exponential_cell_solve(heating, ΔT_max, melt_max, lin, terms, q, pools, S_in, D_sed, sf, q_vap, q_min, Δt)
    q_new = max.(q2, zero(FT))  # the sums of the solve can leave a species negative by rounding
    q_out = max.(D_sed .* q_mean * Δt, zero(FT))
    ΔT = phase_change_ΔT(heating, q_new - q - inflow + q_out)
    return (; q_new, q_out, ΔT, rates, α_cap, f_lim, f_melt)
end

# step width in the float type of the number type `FT` of a state; a step width of another number type, such as a
# `ForwardDiff.Dual`, stays as it is
@inline _step_width(::Type{FT}, Δt::AbstractFloat) where {FT} = UT.real_float_type(FT)(Δt)
@inline _step_width(::Type, Δt) = Δt

"""
    _bound_melt(heating, tps, terms, vapor_rates, T, q, q_min, Δt)

Scale the rates of the transfers from an ice species to a liquid species (melting of cloud ice
and of snow, and the melting in collisions) so that the melting of a step of width `Δt` ends
where it has cooled the cell to freezing, and return `(terms, f_melt, melt_max)`: the terms
with the scaled rates, the fraction of the melt that the bound leaves, and the bound on the
melted mass [kg/kg]. `q` holds the species at which the rates of `terms` were evaluated, and
`vapor_rates` the terms of the exchanges with the vapor with their rates at the start of the
step (`_vapor_source_terms`).

The excess `θ = T - T_freeze` of the temperature over freezing is taken to follow

    dθ/dt = -ν θ - r,

with `ν θ` the cooling rate of the melting, whose rate falls with `θ` from that of the start
of the step, and `r ≥ 0` the cooling rate of the exchanges with the vapor. The exchanges cool
at their rate of the start of the step, with the heat capacity of the start, until they have
cooled the cell by as much as their transfers over the step do (`_add_vapor_transfer`), and
not thereafter: a relaxation toward saturation cools early in the step. Exchanges that warm
the cell enter with `r = 0`: the limiters of the solve can scale their warming, and the bound
holds without it. While `r` acts, `θ` reaches zero after the time `t = log(1 + ν θ / r) / ν`.
Until the time `t`, the melting cools the cell by

    y φ₁(-y) θ - r t y φ₂(-y),    y = ν t,

which is `θ` minus the cooling of the exchanges with the vapor where `θ` reaches zero, and at
most `θ` in total: the melting ends at freezing, and exchanges with the vapor that cool the
cell can take it below freezing. A cell that starts at freezing does not melt. `melt_max` is
the mass whose melting cools the cell by this amount.

At their rates of the start of the step, the melt terms of an ice species with the decay
`D = S / q` remove `q (1 - exp(-D Δt))` from it. If the sum `P` of these masses exceeds
`melt_max`, the decay of each ice species is replaced by the decay that removes the fraction
`f_melt = melt_max / P` of its mass (the matched decay of `_transfer_coefficients`).
The solve bounds the melted mass by `melt_max` also where the ice species gain mass within the
step (`_exponential_cell_solve`).

The [`ReferenceHeating`](@ref) of the substep of `linearized_step_1m` leaves the rates as they
are: its temperature changes between the substeps.
"""
@inline function _bound_melt(heating::PhaseChangeHeating, tps, terms, vapor_rates, T, q::Q, q_min, Δt) where {Q}
    FT = eltype(q)
    S_melt = UU.unrolled_reduce(_add_melt_rate, values(terms), zero(Q))  # melt rate of each ice species
    θ = max(T - TDI.T_freeze(tps), zero(FT))
    is_warm = θ > zero(FT)
    x = _fusion_cooling(heating, sum(S_melt) * Δt) / ifelse(is_warm, θ, one(FT))  # ν Δt

    # Cooling by the exchanges with the vapor: by their transfers over the step, and at their initial
    # rates over the step. They cool at the initial rate for the fraction `s_vap` of the step.
    Δq_vap = UU.unrolled_reduce((acc, t) -> _add_vapor_transfer(acc, t, Δt), values(terms), zero(Q))
    Δq_vap_initial = UU.unrolled_reduce((acc, t) -> acc + _vapor_rate(t, Q), values(vapor_rates), zero(Q)) * Δt
    cooling_vap = max(-phase_change_ΔT(heating, Δq_vap), zero(FT))
    # The initial cooling is a rate: the temperature derivative at the start of the step, with the heat capacity
    # of the start. The rates held over the step need not be a realizable change of the species.
    cooling_vap_initial = -_initial_phase_change_ΔT(heating, Δq_vap_initial)
    cools_early = cooling_vap_initial > cooling_vap
    r = ifelse(cools_early, cooling_vap_initial, cooling_vap)  # r Δt
    s_vap = ifelse(cools_early, cooling_vap / ifelse(cools_early, cooling_vap_initial, one(FT)), one(FT))

    # fraction of the step until the cell reaches freezing under the melting and the cooling `r`
    reaches_freezing = (r > zero(FT)) & (x > zero(FT))
    s_freeze = ifelse(
        reaches_freezing,
        log1p(x * θ / ifelse(reaches_freezing, r, one(FT))) / ifelse(reaches_freezing, x, one(FT)),
        FT(Inf),
    )
    # cooling by the melting while `r` acts, and thereafter from the remaining excess, which decays
    s = min(s_vap, s_freeze)
    (_, p1, p2) = EI.exp_phi1_phi2_neg(x * s)
    ΔT_first = max(x * s * p1 * θ - r * s * x * s * p2, zero(FT))
    θ_left = max(θ - ΔT_first - r * s, zero(FT))
    x_rest = x * (one(FT) - s_vap)
    ΔT_rest = ifelse(s_freeze < s_vap, zero(FT), θ_left * x_rest * EI.phi1_neg(x_rest))
    melt_max = _melt_mass(heating, ifelse(is_warm, ΔT_first + ΔT_rest, zero(FT)))

    # mass that the melt decays remove from the ice species, and the decays that remove the fraction f_melt of it
    x_k = S_melt ./ max.(q, q_min) * Δt
    removed = x_k .* EI.phi1_neg.(x_k)  # 1 - exp(-x_k)
    pooled = sum(q .* removed)
    is_bounded = pooled > melt_max
    f_melt = ifelse(is_bounded, melt_max / ifelse(is_bounded, pooled, one(FT)), one(FT))
    has_melt = x_k .> zero(FT)
    active_melt = is_bounded .& has_melt
    # Mask untaken lanes before `log1p` so unarrested complete melt (`f_melt == 1`, `removed == 1`) does not evaluate `log1p(-1) == -Inf`.
    bounded_removed = min.(ifelse.(active_melt, f_melt .* removed, zero(FT)), prevfloat(one(q_min)))
    scale = ifelse.(
        active_melt, -log1p.(-bounded_removed) ./ ifelse.(active_melt, x_k, one(FT)), one(FT),
    )
    return (UU.unrolled_map(t -> _scale_melt(t, scale), terms), f_melt, melt_max)
end
@inline _bound_melt(::ReferenceHeating, tps, terms, vapor_rates, T, q, q_min, Δt) =
    (terms, one(T), oftype(T, Inf))

# rate of an exchange with the vapor as a state of the type `Q` with the rate at its species
@inline _vapor_rate(t::Union{VaporExchange{Condensate}, VaporRelaxation{Condensate}}, ::Type{Q}) where {Condensate, Q} =
    Base.setindex(zero(Q), t.S, Condensate)

# whether a term melts ice: a transfer from an ice to a liquid species
@inline _melts(::Transfer{Donor, Receiver}) where {Donor, Receiver} = _is_ice(Donor) & !_is_ice(Receiver)
@inline _melts(::Any) = false
# rate of a melt term added to its donor in `S`, and a melt term with its rate scaled by the factor of its donor
@inline _add_melt_rate(S, t::Transfer{Donor}) where {Donor} =
    Base.setindex(S, S[Donor] + ifelse(_melts(t), t.S, zero(t.S)), Donor)
@inline _add_melt_rate(S, ::Any) = S
@inline _scale_melt(t::Transfer{Donor, Receiver}, scale) where {Donor, Receiver} =
    Transfer(Donor => Receiver, ifelse(_melts(t), scale[Donor] * t.S, t.S))
@inline _scale_melt(t, scale) = t

# transfer of an exchange with the vapor over a step of width `Δt` at its rate of the start of the step, added to
# its species in `Δq`
@inline _add_vapor_transfer(Δq, ::Transfer, Δt) = Δq
@inline _add_vapor_transfer(Δq, t::VaporExchange{Condensate}, Δt) where {Condensate} =
    Base.setindex(Δq, Δq[Condensate] + t.S * Δt, Condensate)
@inline _add_vapor_transfer(Δq, t::VaporRelaxation{Condensate}, Δt) where {Condensate} =
    Base.setindex(Δq, Δq[Condensate] + _relaxation_transfer(t.S, t.τ, Δt), Condensate)
@inline _add_vapor_transfer(Δq, t::JointVaporTransfer{Condensate}, Δt) where {Condensate} =
    Base.setindex(Δq, Δq[Condensate] + t.Δq, Condensate)

"""
    _vapor_coupling(procs)

The option `procs.vapor_relaxation` that couples the vapor-driven phase changes of the process
options `procs`, or `nothing` if all four of them are disabled.
"""
@inline _vapor_coupling(procs) =
    isnothing(procs.cloud_liquid_formation) && isnothing(procs.cloud_ice_formation) &&
    isnothing(procs.rain_condensation_evaporation) && isnothing(procs.snow_deposition_sublimation) ?
    nothing : procs.vapor_relaxation

# Saturation parameters that leave `_vapor_limiter_α` inactive (`Σe > Inf` is false).
@inline _inactive_vapor_limiter(::Type{FT}) where {FT} =
    (; q_smin = zero(FT), λ_min = zero(FT), Γ_min = one(FT), q_tol = FT(Inf))

"""
    _vapor_terms(coupling, terms, tps, ρ, T, q_tot, q, Δt, thermo, constraint = SubstepThermodynamics())

The process terms of the substep and the saturation quantities of the vapor limiter
(`q_smin`, `λ_min`, `Γ_min`, `q_tol`), for the option `coupling` and `terms` that hold the
four vapor-driven phase changes (`_vapor_source_terms`):
with `JointVaporRelaxation` these are replaced by the
[`JointVaporTransfer`](@ref) terms solved by `_joint_vapor_transfers`; with
`PerProcessVaporRelaxation` the terms are returned unchanged. With `nothing` (`_vapor_coupling`)
the terms are zero transfers and no saturation is evaluated: without a vapor source the limiter
is inactive, which the infinite tolerance `q_tol` states. `thermo` is the thermodynamic state of
`_source_state`, whose saturation vapor pressures are used if it holds them, and `constraint`
the [`ThermodynamicConstraint`](@ref) of the latent-heat feedback (`_saturation_state`). `pool`
bounds the sinks of the joint transfers (`_joint_vapor_transfers`).
"""
@inline function _vapor_terms(
    ::Nothing, terms, tps, ρ, T, q_tot, q, Δt, thermo, constraint = SubstepThermodynamics(), pool = q,
)
    FT = eltype(q)
    terms = (;
        S_phase_change_vap_lcl = JointVaporTransfer(:q_lcl, zero(FT)),
        S_phase_change_vap_icl = JointVaporTransfer(:q_icl, zero(FT)),
        S_phase_change_vap_rai = JointVaporTransfer(:q_rai, zero(FT)),
        S_phase_change_vap_sno = JointVaporTransfer(:q_sno, zero(FT)),
    )
    return (terms, _inactive_vapor_limiter(FT))
end
@inline function _vapor_terms(
    ::CMP.JointVaporRelaxation, terms, tps, ρ, T, q_tot, q, Δt, thermo, constraint = SubstepThermodynamics(),
    pool = q,
)
    jv = _joint_vapor_transfers(terms, tps, ρ, T, q_tot, q..., Δt, thermo, constraint, pool)
    terms = merge(
        terms,
        (;
            S_phase_change_vap_lcl = JointVaporTransfer(:q_lcl, jv.Δq_lcl, jv.D_lcl),
            S_phase_change_vap_icl = JointVaporTransfer(:q_icl, jv.Δq_icl, jv.D_icl),
            S_phase_change_vap_rai = JointVaporTransfer(:q_rai, jv.Δq_rai, jv.D_rai),
            S_phase_change_vap_sno = JointVaporTransfer(:q_sno, jv.Δq_sno, jv.D_sno),
        ),
    )
    return (terms, (; jv.q_smin, jv.λ_min, jv.Γ_min, jv.q_tol))
end
@inline function _vapor_terms(
    ::CMP.PerProcessVaporRelaxation, terms, tps, ρ, T, q_tot, q, Δt, thermo, constraint = SubstepThermodynamics(),
    pool = q,
)
    st = _saturation_state(constraint, tps, ρ, T, q_tot, q..., thermo)
    return (terms, (; st.q_smin, st.λ_min, st.Γ_min, st.q_tol))
end

"""
    _vapor_limiter_factor(tps, lin, q, q1, sf, q_tot, Δt)

Factor `α_cap` of the vapor limiter of `linearized_step_1m`, from the first solve `q1` of the
linearization `lin` of the terms at `q` and the saturation quantities `sf` (`q_smin`, `λ_min`,
`Γ_min`, `q_tol` of `_saturation_state`), together with the heating `ΔT1` of the first solve
[K] and the sources `e` of `lin` as a state: `(; α_cap, ΔT1, e)`.
"""
@inline function _vapor_limiter_factor(tps, lin, q, q1, sf, q_tot, Δt)
    ΔT1 = _latent_heating(q1 - q, tps)
    e = Condensates1M(lin.e...)
    return (; α_cap = _vapor_limiter_α(ΔT1, q_tot - sum(q1), e, sf, Δt), ΔT1, e)
end

"""
    _vapor_limiter_α(ΔT1, q_v1, e, sf, Δt)

Factor `α_cap` of the vapor limiter from the temperature change `ΔT1` [K] and the vapor `q_v1`
[kg/kg] of a solve with the unscaled vapor sources `e` [kg/kg/s], and the saturation quantities
`sf`: the sources may not leave less vapor than the lower saturation at the changed temperature
(linearized in `ΔT1`). Scaling the sources by `α` raises the vapor by `(1 - α) Σe Δt` and lowers
the saturation by `(Γ_min - 1) (1 - α) Σe Δt`, hence `Γ_min` in the factor.
"""
@inline function _vapor_limiter_α(ΔT1, q_v1, e, sf, Δt)
    FT = typeof(q_v1)
    gap = max(zero(FT), sf.q_smin + sf.λ_min * ΔT1 - q_v1)
    Σe = sum(e) * Δt
    return ifelse(Σe > sf.q_tol, max(zero(FT), one(FT) - gap / (sf.Γ_min * max(Σe, sf.q_tol))), one(FT))
end

"""
    _heating_limiter_factor(mp, ΔT, Δt)

Factor that scales the temperature change `ΔT` [K] of the phase changes over a substep of width
`Δt` to the bound `max_latent_heating_rate × Δt` of `mp`; 1 if `ΔT` is within the bound.
"""
@inline _heating_limiter_factor(mp, ΔT, Δt) = _bounded_fraction(abs(ΔT), mp.max_latent_heating_rate * Δt)

"""
    _limiter_factors(mp, tps, lin, q, q1, sf, q_tot, Δt)

Factors of the vapor limiter and of the latent-heating limiter of the backward Euler substep,
from its first step `q1`: `(; α_cap, f_lim)`, the scale of the vapor sources
(`_vapor_limiter_factor`) and the scale of the realized heating (`_heating_limiter_factor`).
The heating after the vapor limiter is taken as that of the first step minus the heating of the
sources that the vapor limiter removes.
"""
@inline function _limiter_factors(mp, tps, lin, q, q1, sf, q_tot, Δt)
    FT = eltype(q)
    (; α_cap, ΔT1, e) = _vapor_limiter_factor(tps, lin, q, q1, sf, q_tot, Δt)
    ΔT_α = ΔT1 - (one(FT) - α_cap) * _latent_heating(e, tps) * Δt
    return (; α_cap, f_lim = _heating_limiter_factor(mp, ΔT_α, Δt))
end

"""
    _uniform_scale(solver, mp, tps, q, q2, q_tot, Δt)

Uniform scale `g_uniform` of the substep tendencies of `linearized_step_1m` after the species
`q2` of its `solver`: the scale that keeps the condensate from growing by more than the
available vapor (`_vapor_budget_scale`) and, for the backward Euler substep, also the scale
that bounds the realized heating by `max_latent_heating_rate × Δt`; 1 when no bound is exceeded.

The per-donor scaling of the backward Euler substep is exact for a donor whose pool is not
refilled by another phase change. When pools feed each other, the realized heating can still
exceed the bound, and all substep tendencies are scaled uniformly to it (heating is linear in
them). The exponential substep bounds the heating in its limiter (`_exponential_donor_step`).
"""
@inline _uniform_scale(::CMP.BackwardEulerSubstep, mp, tps, q, q2, q_tot, Δt) =
    min(_heating_limiter_factor(mp, _latent_heating(q2 - q, tps), Δt), _vapor_budget_scale(q, q2, q_tot))
@inline _uniform_scale(::CMP.ExponentialSubstep, mp, tps, q, q2, q_tot, Δt) = _vapor_budget_scale(q, q2, q_tot)

"""
    _vapor_budget_scale(q, q2, q_tot)

Scale of the change of the species from `q` to `q2` that keeps the condensate from growing by
more than the vapor `q_tot - sum(q)` available at the start of the substep; 1 if it grows by
less. The condensate pools are non-negative by construction of the decays.
"""
@inline _vapor_budget_scale(q, q2, q_tot) =
    _bounded_fraction(sum(q2 - q), max(q_tot - sum(q), zero(eltype(q))))

"""
    _linearized_implicit_step_factors(
        ::Microphysics1Moment, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
    )

The tendencies of `linearized_step_1m` as `rates = (; dq_lcl_dt, dq_icl_dt, dq_rai_dt, dq_sno_dt)`
[kg/kg/s] together with its factors `α_cap`, `f_lim` and `g_uniform` (for tests).
"""
@inline function _linearized_implicit_step_factors(
    ::Microphysics1Moment, mp::CMP.Microphysics1MParams, tps,
    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt::AbstractFloat,
)
    q = Condensates1M(q_lcl, q_icl, q_rai, q_sno)
    (; dq_dt, rates, α_cap, f_lim, g_uniform) = linearized_step_1m(mp, tps, ρ, T, w, q_tot, q, Δt)
    return (; rates = _output_1m(LinearizedAverage(), dq_dt, rates), α_cap, f_lim, g_uniform)
end

"""
    _linearized_implicit_step(
        ::Microphysics1Moment, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
    )

Compute the tendencies of `linearized_step_1m` as the `NamedTuple`
`(; dq_lcl_dt, dq_icl_dt, dq_rai_dt, dq_sno_dt)` [kg/kg/s].
"""
@inline function _linearized_implicit_step(
    ::Microphysics1Moment, mp::CMP.Microphysics1MParams, tps,
    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt::AbstractFloat,
)
    q = Condensates1M(q_lcl, q_icl, q_rai, q_sno)
    (; dq_dt, rates) = linearized_step_1m(mp, tps, ρ, T, w, q_tot, q, Δt)
    return _output_1m(LinearizedAverage(), dq_dt, rates)
end

"""
    _substep_1m(mp, tps, ρ, T, w, q_tot, q, Δt_sub)

Advance the species `q`, from their non-negative part, and the temperature `T`
over one substep of width `Δt_sub`, and return them as `(; q, T, increments)`
with the increment of each process [kg/kg].

The temperature changes by the latent heat of the species increments.
"""
@inline function _substep_1m(mp, tps, ρ, T, w, q_tot, q, Δt_sub)
    q = max.(q, zero(eltype(q)))  # non-negative pools
    (; dq_dt, rates) = linearized_step_1m(mp, tps, ρ, T, w, q_tot, q, Δt_sub)
    q += dq_dt * Δt_sub
    T += _latent_heating(dq_dt, tps) * Δt_sub
    return (; q, T, increments = UU.unrolled_map(r -> r * Δt_sub, rates))
end

"""
    _zero_increments_1m(mp, tps, ρ, T, w, q_tot, q, Δt_sub)

Return zero increments of the processes, of the type that `_substep_1m` returns for the same arguments.
"""
@inline function _zero_increments_1m(args...)
    Substep = Core.Compiler.return_type(_substep_1m, typeof(args))
    Increments = fieldtype(Substep, :increments)
    return Increments(ntuple(_ -> zero(eltype(Increments)), Val(fieldcount(Increments))))
end

"""
    _output_1m(mode, dq_dt, rates)

Return the output of `bulk_microphysics_tendencies` for the 1-moment tendencies `dq_dt`, a
[`Condensates1M`](@ref) [kg/kg/s], and the rate of each process `rates` [kg/kg/s].

The output has the tendencies `dq_lcl_dt`, `dq_icl_dt`, `dq_rai_dt` and `dq_sno_dt`, and,
with `InstantaneousVerbose` and `LinearizedAverageVerbose`, also the rates.
"""
@inline function _output_1m(mode, dq_dt::Condensates1M, rates)
    tendencies = (;
        dq_lcl_dt = dq_dt.q_lcl, dq_icl_dt = dq_dt.q_icl, dq_rai_dt = dq_dt.q_rai, dq_sno_dt = dq_dt.q_sno,
    )
    return mode isa Union{InstantaneousVerbose, LinearizedAverageVerbose} ? merge(tendencies, rates) : tendencies
end

"""
    no_rates(
        ::Microphysics1Moment, mp, tps, T_hi, q_lcl, q_icl, q_rai, q_sno,
        ϵ_precip = UT.ϵ_numerics(T_hi),
    )
    no_rates(args...)

Return `true` when every 1-moment process rate of `mp` is zero for `q_lcl`, `q_icl`,
`q_rai`, and `q_sno` at all temperatures up to `T_hi`, for any vapor content `q_tot`.
The fallback `no_rates(args...)` returns `false` for other schemes or signatures.

Requires `mp` with `cloud_liquid_formation === nothing` and `cloud_ice_formation === nothing`;
when either cloud-formation process is enabled, compiles to `return false`. Host models with
subgrid quadrature may pass an upper bound `T_hi` on node temperatures and `ϵ_precip = 0` when
subgrid precipitation placement scales cell-mean rain or snow onto shaft nodes.

# Arguments
- `mp`: `Microphysics1MParams` parameter container.
- `tps`: Thermodynamics parameters.
- `T_hi`: Upper bound on air temperature [K].
- `q_lcl`: Cloud liquid specific content [kg/kg].
- `q_icl`: Cloud ice specific content [kg/kg].
- `q_rai`: Rain specific content [kg/kg].
- `q_sno`: Snow specific content [kg/kg].
- `ϵ_precip`: Threshold at or below which rain and snow have zero rates, default
  `UT.ϵ_numerics(T_hi)` [kg/kg].

# Examples
```julia
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.ThermodynamicsInterface as TDI

FT = Float64
tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
mp = CMP.Microphysics1MParams(FT; cloud_liquid_formation = nothing, cloud_ice_formation = nothing)
BMT.no_rates(BMT.Microphysics1Moment(), mp, tps, 280.0, 0.0, 0.0, 0.0, 0.0)
```

See also [`bulk_microphysics_tendencies`](@ref).
"""
@inline no_rates(args...) = false
@inline function no_rates(
    ::Microphysics1Moment, mp::CMP.Microphysics1MParams, tps,
    T_hi, q_lcl, q_icl, q_rai, q_sno,
    ϵ_precip = UT.ϵ_numerics(T_hi),
)
    procs = mp.processes
    forms_cloud =
        !isnothing(procs.cloud_liquid_formation) ||
        !isnothing(procs.cloud_ice_formation)
    forms_cloud && return false

    no_cloud = (q_lcl <= zero(q_lcl)) & (q_icl <= zero(q_icl))
    no_rai = q_rai <= ϵ_precip
    no_sno = q_sno <= ϵ_precip

    no_rain_rates = no_rai | isnothing(procs.rain_condensation_evaporation)
    no_snow_melt = isnothing(procs.snow_melt) | (T_hi <= TDI.T_freeze(tps))
    no_snow_rates =
        no_sno | (isnothing(procs.snow_deposition_sublimation) & no_snow_melt)
    no_collisions = no_rai | no_sno | isnothing(procs.rain_snow_accretion)

    return no_cloud & no_rain_rates & no_snow_rates & no_collisions
end

# True when no hydrometeor is present and vapor cannot nucleate cloud liquid or ice.
# On cloudy or precipitating states, `all_absent` short-circuits before any saturation
# call; on clear subsaturated states, 1–2 saturation checks skip all size-distribution,
# ventilation, and process evaluations in both `Instantaneous*` and `LinearizedAverage*`.
@inline function _clear_and_subsaturated_1m(
    mp::CMP.Microphysics1MParams, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno,
)
    ϵ = UT.ϵ_numerics(T)
    all_absent =
        (q_lcl <= zero(q_lcl)) & (q_icl <= zero(q_icl)) &
        (q_rai <= ϵ) & (q_sno <= ϵ)
    all_absent || return false

    procs = mp.processes
    qᵥ = TDI.q_vap(
        q_tot,
        UT.clamp_to_nonneg(q_rai),
        UT.clamp_to_nonneg(q_sno),
    )

    # Under `JointVaporRelaxation`, `_relaxation_coefficient` zeroes a `T < T_hom`
    # liquid source only when `|qᵥ - q_sl| > q_tol`, so require `qᵥ <= q_sl` at all `T`.
    clf = procs.cloud_liquid_formation
    liq_inactive =
        isnothing(clf) ||
        (qᵥ <= TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ))
    liq_inactive || return false

    cif = procs.cloud_ice_formation
    isnothing(cif) && return true
    ice_blocked = CMNonEq.INP_limiter(
        one(T), tps, T;
        q_lcl = zero(T),
        CMNonEq._ice_deposition_limits(cif, mp)...,
    )
    return ice_blocked ||
           (qᵥ <= TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ))
end

# Zero output matching the return type of `_output_1m` in all four `TendencyMode`s,
# preserving `ForwardDiff.Dual` promotion across mixed real and `Dual` inputs.
@inline function _zero_output_1m(
    mode, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
)
    FT = UT.promote_typeof(ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    z = Condensates1M(zero(FT), zero(FT), zero(FT), zero(FT))
    rates = if mode isa Union{InstantaneousVerbose, LinearizedAverageVerbose}
        _zero_increments_1m(mp, tps, FT(ρ), FT(T), FT(w), FT(q_tot), z, one(UT.real_float_type(FT)))
    else
        (;)
    end
    return _output_1m(mode, z, rates)
end

# Unguarded 1M instantaneous kernel (also called directly by the bit-identity tests).
# On CPU, keeping the entry guard in the outer method avoids hitting Julia's caller-size
# inlining threshold on unannotated `ThermodynamicsInterface` callees (~8% faster on CPU;
# `GPUCompiler` inlines everything either way).
@inline function _instantaneous_1m(
    mode::Union{Instantaneous, InstantaneousVerbose}, s::Microphysics1Moment,
    mp::CMP.Microphysics1MParams, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
)
    FT = UT.promote_typeof(ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    state = _source_state(mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    init = (zero(Condensates1M{FT}), (;))
    (dq_dt, rates) =
        _foldl_source_terms(init, mp, tps, state, _vapor_source_terms(mp, tps, state)) do (dq_dt, rates), terms
            @inline
            (species_tendency(terms, dq_dt), merge(rates, UU.unrolled_map(t -> t.S, terms)))
        end
    return _output_1m(mode, dq_dt, rates)
end

# Unguarded 1M linearized substep loop (also called directly by the bit-identity tests;
# see `_instantaneous_1m` for the CPU caller-size inlining note).
@inline function _linearized_average_1m(
    mode::Union{LinearizedAverage, LinearizedAverageVerbose},
    mp::CMP.Microphysics1MParams, tps, ρ, T, w,
    q_tot, q_lcl, q_icl, q_rai, q_sno,
    Δt::AbstractFloat, nsub::Integer,
)
    q₀ = max.(Condensates1M(q_lcl, q_icl, q_rai, q_sno), zero(q_tot))  # non-negative pools
    Δt_sub = Δt / typeof(Δt)(nsub)

    q = q₀
    increments = _zero_increments_1m(mp, tps, ρ, T, w, q_tot, q₀, Δt_sub)
    for _ in 1:nsub
        substep = _substep_1m(mp, tps, ρ, T, w, q_tot, q, Δt_sub)
        (; q, T) = substep
        increments = UU.unrolled_map(+, increments, substep.increments)
    end
    dq_dt = (q - q₀) / Δt
    return _output_1m(mode, dq_dt, UU.unrolled_map(Δ -> Δ / Δt, increments))
end

# --- Public API: bulk_microphysics_tendencies with TendencyMode dispatch ---

"""
    bulk_microphysics_tendencies(
        ::Union{Instantaneous, InstantaneousVerbose}, ::Microphysics1Moment, mp, tps,
        ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
    )

Compute all 1-moment microphysics tendencies in one fused call.

This is a pure function of local thermodynamic state, suitable for:
- Point quadrature over subgrid-scale (T, q_tot) distributions
- GPU kernel evaluation
- Unit testing in isolation

# Arguments
- `mp`: Microphysics1MParams parameter container
- `tps`: Thermodynamics parameters
- `ρ`: Air density [kg/m³]
- `T`: Temperature [K]
- `w`: air vertical velocity [m/s]
- `q_tot`: Total water specific content [kg/kg]
- `q_lcl`: Cloud liquid water specific content [kg/kg]
- `q_icl`: Cloud ice specific content [kg/kg]
- `q_rai`: Rain specific content [kg/kg]
- `q_sno`: Snow specific content [kg/kg]

# Returns
`NamedTuple` with fields:
- `dq_lcl_dt`: Cloud liquid tendency [kg/kg/s]
- `dq_icl_dt`: Cloud ice tendency [kg/kg/s]
- `dq_rai_dt`: Rain tendency [kg/kg/s]
- `dq_sno_dt`: Snow tendency [kg/kg/s]
- With `InstantaneousVerbose`, also the rate of each process, such as `S_acnv_lcl_rai`
  [kg/kg/s], positive in the direction of the process.

# Notes
- Negative specific contents are clamped to zero for robustness.
- Does NOT apply timestep-dependent limiters.
- Returns zeros immediately when [`no_rates`](@ref) holds or when no hydrometeor is present and
  vapor cannot nucleate cloud condensate.
"""
@inline function bulk_microphysics_tendencies(
    mode::Union{Instantaneous, InstantaneousVerbose}, s::Microphysics1Moment,
    mp::CMP.Microphysics1MParams, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
)
    FT = UT.promote_typeof(ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno =
        FT(ρ), FT(T), FT(w), FT(q_tot), FT(q_lcl), FT(q_icl), FT(q_rai), FT(q_sno)
    # Clear subsaturated and dry-precipitating warps skip size-distribution and process evaluations.
    if no_rates(s, mp, tps, T, q_lcl, q_icl, q_rai, q_sno) ||
       _clear_and_subsaturated_1m(mp, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno)
        return _zero_output_1m(mode, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    end
    return _instantaneous_1m(mode, s, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
end

"""
    bulk_microphysics_tendencies(
        ::Union{LinearizedAverage, LinearizedAverageVerbose}, ::Microphysics1Moment, mp, tps,
        ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, nsub = 1,
    )

Compute average 1-moment microphysics tendencies over `Δt` using repeated linearized
implicit substeps.

The interval `Δt` is divided into `nsub` equal substeps. At each substep, the
linearized tendency is rebuilt from the current state and solved implicitly for cloud
liquid, cloud ice, rain, and snow, with a vapor limiter and a latent-heating limiter
(`linearized_step_1m`), the vapor-driven phase changes relaxed jointly unless the option
`vapor_relaxation = PerProcessVaporRelaxation()` is selected. Temperature is then updated from the latent
heating implied by the substep tendencies. Increasing `nsub` improves how well the method
captures nonlinear changes in the active microphysical processes, including regime changes
near freezing. Returns zeros immediately when [`no_rates`](@ref) holds or when no hydrometeor
is present and vapor cannot nucleate cloud condensate.

# Returns
- `NamedTuple` with the net change of each species over `Δt` divided by `Δt` [kg/kg/s]:
  `dq_lcl_dt`, `dq_icl_dt`, `dq_rai_dt` and `dq_sno_dt`.
- With `LinearizedAverageVerbose`, also the average rate of each process over `Δt`, with
  the names of `InstantaneousVerbose` [kg/kg/s].
"""
@inline function bulk_microphysics_tendencies(
    mode::Union{LinearizedAverage, LinearizedAverageVerbose}, s::Microphysics1Moment,
    mp::CMP.Microphysics1MParams, tps, ρ, T, w,
    q_tot, q_lcl, q_icl, q_rai, q_sno,
    Δt::AbstractFloat, nsub::Integer = 1,
)
    FT = UT.promote_typeof(ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno =
        FT(ρ), FT(T), FT(w), FT(q_tot), FT(q_lcl), FT(q_icl), FT(q_rai), FT(q_sno)
    Δt_ft = UT.real_float_type(FT)(Δt)
    # Clear subsaturated warps skip the `nsub` implicit substep solves.
    if no_rates(s, mp, tps, T, q_lcl, q_icl, q_rai, q_sno) ||
       _clear_and_subsaturated_1m(mp, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno)
        return _zero_output_1m(mode, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    end
    return _linearized_average_1m(mode, mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt_ft, nsub)
end

# --- 0-Moment Microphysics ---
"""
    bulk_microphysics_tendencies(::Microphysics0Moment, mp, tps, T, q_lcl, q_icl)
    bulk_microphysics_tendencies(::Microphysics0Moment, mp, tps, T, q_lcl, q_icl, q_vap_sat)

Compute 0-moment microphysics tendencies in one fused call.

Returns the total water tendency `dq_tot_dt` (a scalar, in kg/kg/s) from precipitation removal.

The first form uses the fixed condensate threshold `qc_0`;
the second form uses the supersaturation threshold `S_0 * q_vap_sat`.

# Arguments
- `mp`: Microphysics0MParams (contains τ_precip, qc_0, S_0)
- `tps`: Thermodynamics parameters
- `T`: Temperature [K]
- `q_lcl`: Cloud liquid specific content [kg/kg]
- `q_icl`: Cloud ice specific content [kg/kg]
- `q_vap_sat`: (second method only) Saturation specific humidity [kg/kg]

# Notes
- Does NOT apply limiters (caller applies based on timestep)
"""
@inline function bulk_microphysics_tendencies(
    ::Microphysics0Moment, mp::CMP.Microphysics0MParams, tps,
    T, q_lcl, q_icl,
)
    q_lcl = UT.clamp_to_nonneg(q_lcl)
    q_icl = UT.clamp_to_nonneg(q_icl)
    dq_tot_dt = CM0.remove_precipitation(mp.precip, q_lcl, q_icl)
    return dq_tot_dt
end
@inline function bulk_microphysics_tendencies(
    ::Microphysics0Moment,
    mp::CMP.Microphysics0MParams,
    tps,
    T,
    q_lcl,
    q_icl,
    q_vap_sat,
)
    q_lcl = UT.clamp_to_nonneg(q_lcl)
    q_icl = UT.clamp_to_nonneg(q_icl)
    dq_tot_dt = CM0.remove_precipitation(mp.precip, q_lcl, q_icl, q_vap_sat)
    return dq_tot_dt
end

# --- 2-Moment Microphysics Helper Functions ---

"""
    warm_rain_tendencies_2m(
        warm_rain, tps, T, q_tot, q_lcl, q_rai, q_ice, ρ, n_lcl, n_rai,
        w = zero(ρ), p = zero(ρ),
    )

Internal helper function that computes 2M warm rain processes:
cloud condensation/evaporation, autoconversion, self-collection, accretion,
rain breakup, rain evaporation, and number adjustment for mass limits.

Used by both warm-only and warm+ice dispatch methods to reduce code duplication.

# Arguments
- `warm_rain`: warm-rain parameters (contains the SB2006 scheme, air
  properties, and condensation/evaporation options)
- `tps`: Thermodynamics parameters
- `T`: Temperature (K)
- `q_tot`: Total water specific content (kg/kg)
- `q_lcl`: Cloud liquid specific content (kg/kg)
- `q_rai`: Rain specific content (kg/kg)
- `q_ice`: Ice specific content (kg/kg)
- `ρ`: Air density (kg/m³)
- `n_lcl`: Cloud droplet number per kg air (1/kg)
- `n_rai`: Rain number per kg air (1/kg)
- `w`: Vertical velocity (m/s), default `0`
- `p`: Air pressure (Pa), default `0`

# Returns
`NamedTuple` with warm rain tendencies:
- `dq_lcl_dt`: Cloud liquid mass tendency (kg/kg/s)
- `dq_rai_dt`: Rain mass tendency (kg/kg/s)
- `dn_lcl_dt`: Cloud number tendency (1/kg/s)
- `dn_rai_dt`: Rain number tendency (1/kg/s)
- `dn_lcl_activation_dt`: Cloud number activation tendency (1/kg/s)
"""
@inline function warm_rain_tendencies_2m(
    warm_rain, tps, T, q_tot, q_lcl, q_rai, q_ice, ρ, n_lcl, n_rai,
    w = zero(ρ), p = zero(ρ),
)
    r = _warm_rain_rates_2m(warm_rain, tps, T, q_tot, q_lcl, q_rai, q_ice, ρ, n_lcl, n_rai)
    FT = typeof(ρ)
    dq_lcl_dt = zero(FT) + r.∂ₜq_lcl_cond + r.acnv.dq_lcl_dt + r.accr.dq_lcl_dt
    dq_rai_dt = zero(FT) + r.evap.∂ₜq_rai + r.acnv.dq_rai_dt + r.accr.dq_rai_dt
    dn_lcl_dt =
        zero(FT) + zero(r.∂ₜq_lcl_cond) + r.acnv.dN_lcl_dt / ρ + r.∂ₜN_lcl_sc / ρ + r.accr.dN_lcl_dt / ρ +
        r.∂ₜn_lcl_numadj
    dn_rai_dt =
        zero(FT) + r.evap.∂ₜρn_rai / ρ + r.acnv.dN_rai_dt / ρ + r.∂ₜN_rai_sc / ρ + r.∂ₜN_rai_br / ρ +
        r.∂ₜn_rai_numadj
    dn_lcl_activation_dt = zero(FT)
    return (; dq_lcl_dt, dq_rai_dt, dn_lcl_dt, dn_rai_dt, dn_lcl_activation_dt)
end

"""
    _warm_rain_rates_2m(warm_rain, tps, T, q_tot, q_lcl, q_rai, q_ice, ρ, n_lcl, n_rai)

The rates of the 2-moment warm rain processes at a state, with the arguments of
[`warm_rain_tendencies_2m`](@ref), which sums them into the tendencies of the species:

- `∂ₜq_lcl_cond`, `τ_cond`: condensation or evaporation of cloud liquid, the relaxation toward
  saturation over liquid [kg/kg/s], and its timescale [s]. The number of cloud droplets does
  not change with it.
- `evap`: rain evaporation (`Microphysics2M.rain_evaporation`).
- `acnv`, `accr`: autoconversion and accretion (`Microphysics2M.autoconversion`,
  `Microphysics2M.accretion`).
- `∂ₜN_lcl_sc`, `∂ₜN_rai_sc`, `∂ₜN_rai_br`: self-collection of cloud liquid and of rain, and
  rain breakup [1/m³/s].
- `∂ₜn_lcl_numadj`, `∂ₜn_rai_numadj`: relaxation of the numbers toward the limits of the mean
  particle mass (`Microphysics2M.number_tendency_from_mass_limits`) [1/kg/s].
"""
@inline function _warm_rain_rates_2m(warm_rain, tps, T, q_tot, q_lcl, q_rai, q_ice, ρ, n_lcl, n_rai)
    sb = warm_rain.seifert_beheng
    aps = warm_rain.air_properties
    τ_cond = warm_rain.condevap.τ_relax

    # Number densities for the `Microphysics2M` functions
    N_lcl = ρ * n_lcl
    N_rai = ρ * n_rai

    micro_mock = (; q_tot, q_lcl, q_icl = q_ice, q_rai, q_sno = zero(q_ice))
    thermo_mock = (; ρ, T)
    ∂ₜq_lcl_cond = CMNonEq._conv_q_vap_to_q_lcl_const(τ_cond, tps, micro_mock, thermo_mock)
    evap = CM2.rain_evaporation(sb, aps, tps, q_tot, q_lcl, q_ice, q_rai, zero(q_ice), ρ, N_rai, T)
    acnv = CM2.autoconversion(sb.acnv, sb.pdf_c, q_lcl, q_rai, ρ, N_lcl)
    ∂ₜN_lcl_sc = CM2.cloud_liquid_self_collection(sb.acnv, sb.pdf_c, q_lcl, ρ, acnv.dN_lcl_dt)
    accr = CM2.accretion(sb, q_lcl, q_rai, ρ, N_lcl)
    ∂ₜN_rai_sc = CM2.rain_self_collection(sb.pdf_r, sb.self, q_rai, ρ, N_rai)
    ∂ₜN_rai_br = CM2.rain_breakup(sb.pdf_r, sb.brek, q_rai, ρ, N_rai, ∂ₜN_rai_sc)
    ∂ₜn_lcl_numadj = CM2.number_tendency_from_mass_limits(_mass_limits_lcl(sb), q_lcl, n_lcl)
    ∂ₜn_rai_numadj = CM2.number_tendency_from_mass_limits(_mass_limits_rai(sb), q_rai, n_rai)
    return (;
        ∂ₜq_lcl_cond, τ_cond, evap, acnv, ∂ₜN_lcl_sc, accr, ∂ₜN_rai_sc, ∂ₜN_rai_br, ∂ₜn_lcl_numadj, ∂ₜn_rai_numadj,
    )
end

# limits of the mean particle mass of cloud liquid and of rain, with the timescale of the relaxation of the number
@inline _mass_limits_lcl(sb) = (; sb.numadj.τ, x_min = sb.pdf_c.xc_min, x_max = sb.pdf_c.xc_max)
@inline _mass_limits_rai(sb) = (; sb.numadj.τ, x_min = sb.pdf_r.xr_min, x_max = sb.pdf_r.xr_max)

# Linearized mass process terms for 2-moment warm rain (cloud condensation/evaporation,
# autoconversion, accretion, rain evaporation) with joint liquid vapor relaxation.
@inline function _warm_rain_mass_terms(r, constraint, tps, ρ, T, q_tot_rate, q_rate, Δt, pool)
    FT = typeof(ρ)
    vapor = (;
        S_phase_change_vap_lcl = VaporRelaxation(:q_lcl, r.∂ₜq_lcl_cond, r.τ_cond),
        S_phase_change_vap_icl = VaporRelaxation(:q_icl, zero(FT), FT(Inf)),
        S_phase_change_vap_rai = VaporExchange(:q_rai, r.evap.∂ₜq_rai),
        S_phase_change_vap_sno = VaporExchange(:q_sno, zero(FT)),
    )
    jv = _joint_vapor_transfers(vapor, tps, ρ, T, q_tot_rate, q_rate..., Δt, (; ρ, T), constraint, pool)
    return (;
        cond = JointVaporTransfer(:q_lcl, jv.Δq_lcl, jv.D_lcl),
        acnv = Transfer(:q_lcl => :q_rai, r.acnv.dq_rai_dt),
        accr = Transfer(:q_lcl => :q_rai, r.accr.dq_rai_dt),
        evap = JointVaporTransfer(:q_rai, jv.Δq_rai, jv.D_rai),
    )
end

# Cloud-droplet number sink [1/kg/s] and rain-drop number source [1/kg/s] (with autoconversion
# scaled to `realized_acnv_rate` [kg/kg/s]) shared by `_substep_2m_warm` and `_cell_pass_2m`.
@inline _warm_rain_lcl_number_sink(r, ρ) = -(r.acnv.dN_lcl_dt + r.∂ₜN_lcl_sc + r.accr.dN_lcl_dt) / ρ
@inline function _warm_rain_rai_number_source(r, ρ, realized_acnv_rate)
    FT = typeof(ρ)
    realized_acnv =
        ifelse(r.acnv.dq_rai_dt > zero(FT), realized_acnv_rate / max(r.acnv.dq_rai_dt, floatmin(FT)), zero(FT))
    return (realized_acnv * r.acnv.dN_rai_dt + max(r.∂ₜN_rai_sc, zero(FT)) + max(r.∂ₜN_rai_br, zero(FT))) / ρ
end

"""
    _substep_2m_warm(constraint, warm_rain, tps, ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai, Δt)

Advance cloud liquid and rain of the 2-moment warm rain scheme, the temperature and the air
density over one substep of width `Δt`, and return `(; q_lcl, n_lcl, q_rai, n_rai, T, ρ)` at
its end.

Masses: the rates of [`_warm_rain_rates_2m`](@ref) become the terms of a donor-based
linearization (`donor_linearization`), which is integrated in time (`exponential_solve`):
- the relaxation of cloud liquid toward saturation and rain evaporation relax the vapor excess
  over liquid together, as in the 1-moment substep (`_joint_vapor_transfers`): the excess
  decays exponentially at the rate of both, with their latent heat, and their transfers over
  the substep follow from its mean. The cloud liquid then approaches saturation monotonically
  for any `Δt`, to the linearization of the saturation in the temperature change of the
  substep. The rate `(q_v - q_sat) / (τ Γ)` held over a substep passes saturation for
  `Δt > τ` and oscillates with growing amplitude for `Δt > 2τ`;
- autoconversion and accretion are [`Transfer`](@ref)s from cloud liquid to rain, which decay
  the cloud liquid.
The substep bounds the mass lost to the vapor as the 1-moment exponential substep does
(`_exponential_donor_step`), which keeps rain that forms within the substep from evaporating
past saturation. The change of the masses is scaled so that the condensate grows by at most
the available vapor.

Numbers: each number decays at the rate of its sinks (autoconversion, self-collection and
accretion for cloud droplets; self-collection and evaporation for rain drops, the latter scaled
by the realized fraction of the evaporated mass) and gains its sources (rain drops from
autoconversion, scaled by the realized fraction of the autoconversion mass, and from
breakup). The relaxation toward the limits of the mean particle mass is then
integrated over the substep with the masses at its end, so the number ends between its value
and the nearest number within the limits.

The [`ThermodynamicConstraint`](@ref) `constraint` sets the latent-heat feedback of the
relaxation toward saturation (`_saturation_state`), the temperature change of the mass
changes (`_warm_rain_ΔT`), and the density at the end: that of the pressure at the start with
[`FixedPressureEnthalpy`](@ref), and `ρ` otherwise.
"""
@inline function _substep_2m_warm(constraint, warm_rain, tps, ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai, Δt)
    FT = typeof(ρ)
    sb = warm_rain.seifert_beheng
    r = _warm_rain_rates_2m(warm_rain, tps, T, q_tot, q_lcl, q_rai, zero(FT), ρ, n_lcl, n_rai)

    # masses: cloud liquid and rain as the liquid species of the 1-moment state
    q = Condensates1M(q_lcl, zero(FT), q_rai, zero(FT))
    q_min = TDI.TD.Parameters.q_min(tps)
    solver = CMP.ExponentialSubstep()
    terms = _warm_rain_mass_terms(r, constraint, tps, ρ, T, q_tot, q, Δt, q)
    # The liquid species share one saturation, which the joint relaxation approaches.
    sf = _inactive_vapor_limiter(FT)
    lin = donor_linearization(terms, q, q_min, Δt, solver)
    limits = (; max_latent_heating_rate = FT(Inf))  # the 2-moment parameters have no bound on the heating
    (; q2, rates) = _exponential_donor_step(limits, tps, lin, terms, q, sf, q_tot, q_min, Δt)
    g = _vapor_budget_scale(q, q2, q_tot)
    q_new = q + g * (q2 - q)

    # numbers: decay by the sinks, and the sources as constant rates
    realized_evap = ifelse(r.evap.∂ₜq_rai < zero(FT), g * rates.evap / min(r.evap.∂ₜq_rai, -floatmin(FT)), zero(FT))
    sink_lcl = _warm_rain_lcl_number_sink(r, ρ)
    sink_rai =
        -(realized_evap * min(r.evap.∂ₜρn_rai, zero(FT)) + min(r.∂ₜN_rai_sc, zero(FT)) + min(r.∂ₜN_rai_br, zero(FT))) /
        ρ
    source_rai = _warm_rain_rai_number_source(r, ρ, g * rates.acnv)
    n_lcl_new = _number_step(n_lcl, sink_lcl, zero(FT), Δt)
    n_rai_new = _number_step(n_rai, sink_rai, source_rai, Δt)
    n_lcl_new = _relax_to_mass_limits(_mass_limits_lcl(sb), q_new.q_lcl, n_lcl_new, Δt)
    n_rai_new = _relax_to_mass_limits(_mass_limits_rai(sb), q_new.q_rai, n_rai_new, Δt)

    T_new = T + _warm_rain_ΔT(constraint, tps, T, q_tot, q_lcl + q_rai, sum(q_new - q))
    ρ_new = _warm_rain_ρ(constraint, tps, ρ, T, T_new, q_tot, q_lcl + q_rai, q_new.q_lcl + q_new.q_rai)
    return (; q_lcl = q_new.q_lcl, n_lcl = n_lcl_new, q_rai = q_new.q_rai, n_rai = n_rai_new, T = T_new, ρ = ρ_new)
end

# Temperature change [K] of air with the liquid content `q_liq` by the condensation of `Δq_liq` [kg/kg]. With
# `SubstepThermodynamics`, it has the latent heat `L_v(T)` and the moist isobaric heat capacity of the factor Γ
# of the rates; with a constraint of a host, it is that of the constraint (`phase_change_ΔT`).
@inline _warm_rain_ΔT(::SubstepThermodynamics, tps, T, q_tot, q_liq, Δq_liq) =
    TDI.Lᵥ(tps, T) / TDI.cpₘ(tps, q_tot, q_liq, zero(q_liq)) * Δq_liq
@inline _warm_rain_ΔT(constraint::ThermodynamicConstraint, tps, T, q_tot, q_liq, Δq_liq) =
    phase_change_ΔT(PhaseChangeHeating(constraint, tps, T, q_tot, q_liq, zero(q_liq)), Δq_liq, zero(Δq_liq))

# Air density [kg/m³] after the temperature and the liquid content of air change from `T` and `q_liq` to `T_new`
# and `q_liq_new`: the density `ρ` before the change, or that of the pressure before it with
# `FixedPressureEnthalpy` (ideal gas law with the gas constant of the moist air).
@inline _warm_rain_ρ(::ThermodynamicConstraint, tps, ρ, T, T_new, q_tot, q_liq, q_liq_new) = ρ
@inline function _warm_rain_ρ(::FixedPressureEnthalpy, tps, ρ, T, T_new, q_tot, q_liq, q_liq_new)
    R_m = TDI.TD.gas_constant_air(tps, q_tot, q_liq, zero(q_liq))
    R_m_new = TDI.TD.gas_constant_air(tps, q_tot, q_liq_new, zero(q_liq))
    return ρ * (R_m * T) / (R_m_new * T_new)
end

# number `n` after a substep of width `Δt` with the sink rate `sink ≥ 0` at its start, taken as a decay of `n`,
# and the constant source rate `source ≥ 0` [1/kg/s]
@inline _number_step(n, sink, source, Δt) =
    first(_number_cell_step(n, max(source, zero(source)), _number_decay(sink, n), zero(n), Δt))

# number `n` after the relaxation toward the limits of the mean particle mass `q / n` over a substep of width
# `Δt`: the solution of `dn/dt = (n_target - n) / τ` (`Microphysics2M.number_tendency_from_mass_limits`)
@inline function _relax_to_mass_limits((; x_min, x_max, τ), q, n, Δt)
    FT = typeof(n)
    n_target = ifelse(q < UT.ϵ_numerics(FT), zero(FT), clamp(n, q / x_max, q / x_min))
    return n_target + (n - n_target) * exp(-Δt / τ)
end

# --- 2-Moment Microphysics (Unified Warm + Optional Ice) ---


"""
    bulk_microphysics_tendencies(
        ::Microphysics2Moment,
        mp::Microphysics2MParams{WR, Nothing}, tps,
        ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai,
        q_ice = 0, n_ice = 0, q_rim = 0, b_rim = 0,
        inpc_log_shift = 0, w = 0, p = 0,
    )

Compute 2-moment **warm rain only** microphysics tendencies (Seifert-Beheng 2006).

This method is type-stable and GPU-optimized for warm rain processes only.
For warm rain + P3 ice, see the method that accepts `Microphysics2MParams{WR, <:P3IceParams}`.

# Arguments
- `mp`: Microphysics2MParams with `mp.ice == nothing` (warm rain only)
- `tps`: Thermodynamics parameters
- `ρ`: Air density (kg/m³)
- `T`: Temperature (K)
- `q_tot`: Total water specific content (kg/kg)
- `q_lcl`: Cloud liquid specific content (kg/kg)
- `n_lcl`: Cloud droplet number per kg air (1/kg)
- `q_rai`: Rain specific content (kg/kg)
- `n_rai`: Rain number per kg air (1/kg)
- `q_ice`, `n_ice`, `q_rim`, `b_rim`: (optional, default `0`)
  ice-state placeholders, accepted for interface uniformity and unused here
- `inpc_log_shift`, `w`, `p`: (optional, default `0`) INP-concentration log
  shift, vertical velocity (m/s), and air pressure (Pa)

# Returns
`NamedTuple` with warm rain tendency fields:
- `dq_lcl_dt`: Cloud liquid tendency (kg/kg/s)
- `dn_lcl_dt`: Cloud number tendency (1/kg/s)
- `dq_rai_dt`: Rain tendency (kg/kg/s)
- `dn_rai_dt`: Rain number tendency (1/kg/s)
- `dq_ice_dt`: Ice tendency (always zero for warm-only)
- `dq_rim_dt`: Rime mass tendency (always zero for warm-only)
- `db_rim_dt`: Rime volume tendency (always zero for warm-only)
- `dn_lcl_activation_dt`: Cloud number activation tendency (1/kg/s)
"""
@inline function bulk_microphysics_tendencies(  # TODO: Delete this function
    ::Microphysics2Moment, mp::CMP.Microphysics2MParams{WR, Nothing}, tps,
    ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai,
    q_ice = zero(ρ), n_ice = zero(ρ), q_rim = zero(ρ), b_rim = zero(ρ),
    inpc_log_shift = zero(ρ),
    w = zero(ρ), p = zero(ρ),
) where {WR}
    # Clamp negative inputs to zero (robustness against numerical errors)
    ρ = UT.clamp_to_nonneg(ρ)
    q_tot = UT.clamp_to_nonneg(q_tot)
    q_lcl = UT.clamp_to_nonneg(q_lcl)
    q_rai = UT.clamp_to_nonneg(q_rai)
    n_lcl = UT.clamp_to_nonneg(n_lcl)
    n_rai = UT.clamp_to_nonneg(n_rai)
    q_ice = UT.clamp_to_nonneg(q_ice)
    n_ice = UT.clamp_to_nonneg(n_ice)
    q_rim = UT.clamp_to_nonneg(q_rim)
    b_rim = UT.clamp_to_nonneg(b_rim)

    # Initialize ice-related tendencies (always zero for warm-only)
    dq_ice_dt = zero(ρ)
    dq_rim_dt = zero(ρ)
    db_rim_dt = zero(ρ)

    # --- Warm Rain Processes
    warm = warm_rain_tendencies_2m(mp.warm_rain, tps, T, q_tot, q_lcl, q_rai, q_ice, ρ, n_lcl, n_rai, w, p)
    dq_lcl_dt = warm.dq_lcl_dt
    dn_lcl_dt = warm.dn_lcl_dt
    dq_rai_dt = warm.dq_rai_dt
    dn_rai_dt = warm.dn_rai_dt
    dn_lcl_activation_dt = warm.dn_lcl_activation_dt

    return (; dq_lcl_dt, dn_lcl_dt, dq_rai_dt, dn_rai_dt,
        dq_ice_dt, dq_rim_dt, db_rim_dt, dn_lcl_activation_dt)
end

"""
    bulk_microphysics_tendencies(
        ::LinearizedAverage, ::Microphysics2Moment,
        mp::Microphysics2MParams{WR, Nothing}, tps,
        ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai, Δt, nsub = 1, [constraint],
    )

Compute average 2-moment **warm rain only** microphysics tendencies over `Δt`, as the
1-moment method with `LinearizedAverage` does: the interval is divided into `nsub` equal
substeps, each of which starts from new process rates and integrates their donor-based
linearization in time (`_substep_2m_warm`), with the temperature updated by the latent heat
between the substeps.

!!! warning "Experimental"
    The 2-moment average tendencies, `WarmRain2M` and `coupled_step_2m` cover warm rain only.
    Their interface and numerics will change, without deprecation, when they are extended to
    the scheme with P3 ice.

The relaxation of cloud liquid toward saturation (timescale `condevap.τ_relax`, 10 s by
default) is integrated as the decay of the vapor excess, so the tendencies can be added
over a step of any width: a cloud near saturation approaches it monotonically, to the
linearization of the saturation in the temperature change of the step. The instantaneous
tendencies hold the rate `(q_v - q_sat) / (τ Γ)` over the step, which passes saturation for
steps longer than `τ` and oscillates with growing amplitude for steps longer than `2τ`.

The latent heat of the condensation changes the saturation as the excess decays. The
[`ThermodynamicConstraint`](@ref) `constraint` states what the host holds fixed while it does:
[`FixedDensityEnergy`](@ref) for a grid cell of a model with density and energy as prognostic
variables, or [`FixedPressureEnthalpy`](@ref) for a parcel or a subdomain at the pressure of
its environment. With it, the excess decays at the rate `Γ / (τ Γ_rate)`, with the factor `Γ`
of the constraint and the factor `Γ_rate` of the rate of the scheme, and the temperature
changes between the substeps by [`phase_change_ΔT`](@ref); with `FixedPressureEnthalpy`, the
density of a substep is that of the pressure at the start of the interval. A host that updates
its temperature under the constraint then approaches saturation monotonically. Without
`constraint`, both factors are `Γ_rate`, which has the latent heat `L_v(T)`, the moist isobaric
heat capacity, and `dq_sat/dT` at fixed density; the temperature changes by
`L_v(T) / c_pm` times the condensed mass.

# Arguments
- `Δt`: width of the interval [s], positive.
- `nsub`: number of substeps.
- `constraint`: [`ThermodynamicConstraint`](@ref) of the host (optional).
- The other arguments are those of the method without `LinearizedAverage`.

# Returns
`NamedTuple` with the net change of each species over `Δt` divided by `Δt`, with the fields of
the method without `LinearizedAverage`: `dq_lcl_dt`, `dn_lcl_dt`, `dq_rai_dt`, `dn_rai_dt`, and
the zero fields `dq_ice_dt`, `dq_rim_dt`, `db_rim_dt` and `dn_lcl_activation_dt`.
"""
@inline function bulk_microphysics_tendencies(
    ::LinearizedAverage, ::Microphysics2Moment, mp::CMP.Microphysics2MParams{WR, Nothing}, tps,
    ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai, Δt::AbstractFloat, nsub::Integer = 1,
    constraint::ThermodynamicConstraint = SubstepThermodynamics(),
) where {WR}
    FT = UT.promote_typeof(ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai)
    ρ, T, q_tot = UT.clamp_to_nonneg(FT(ρ)), FT(T), UT.clamp_to_nonneg(FT(q_tot))
    state₀ = (;
        q_lcl = UT.clamp_to_nonneg(FT(q_lcl)), n_lcl = UT.clamp_to_nonneg(FT(n_lcl)),
        q_rai = UT.clamp_to_nonneg(FT(q_rai)), n_rai = UT.clamp_to_nonneg(FT(n_rai)), T, ρ,
    )
    Δt = UT.real_float_type(FT)(Δt)
    Δt_sub = Δt / nsub

    state = state₀
    for _ in 1:nsub
        (; q_lcl, n_lcl, q_rai, n_rai, T, ρ) = state
        state = _substep_2m_warm(constraint, mp.warm_rain, tps, ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai, Δt_sub)
    end
    return (;
        dq_lcl_dt = (state.q_lcl - state₀.q_lcl) / Δt, dn_lcl_dt = (state.n_lcl - state₀.n_lcl) / Δt,
        dq_rai_dt = (state.q_rai - state₀.q_rai) / Δt, dn_rai_dt = (state.n_rai - state₀.n_rai) / Δt,
        dq_ice_dt = zero(FT), dq_rim_dt = zero(FT), db_rim_dt = zero(FT), dn_lcl_activation_dt = zero(FT),
    )
end

"""
    WarmRain2M{FT} <: StaticArrays.FieldVector{4, FT}

Cloud liquid and rain of the 2-moment warm rain scheme: the specific masses `q_lcl` and
`q_rai` [kg/kg] and the specific numbers `n_lcl` and `n_rai` [1/kg], in the order `q_lcl`,
`n_lcl`, `q_rai`, `n_rai`. The state is indexed by position or by field name, for example
`x[:n_rai]`. [`coupled_step_2m`](@ref) takes the species, their sedimentation inflow rates and
their sedimentation decay rates in this form.

!!! warning "Experimental"
    The 2-moment average tendencies, `WarmRain2M` and `coupled_step_2m` cover warm rain only.
    Their interface and numerics will change, without deprecation, when they are extended to
    the scheme with P3 ice.
"""
struct WarmRain2M{FT} <: SA.FieldVector{4, FT}
    q_lcl::FT
    n_lcl::FT
    q_rai::FT
    n_rai::FT
end
SA.similar_type(::Type{<:WarmRain2M}, ::Type{FT}, ::SA.Size{(4,)}) where {FT} = WarmRain2M{FT}
@inline Base.getindex(x::WarmRain2M, name::Symbol) = getproperty(x, name)

# masses of a `WarmRain2M` as the liquid species of the 1-moment state
@inline _liquid_masses(x::WarmRain2M{FT}) where {FT} = Condensates1M{FT}(x.q_lcl, zero(FT), x.q_rai, zero(FT))

"""
    coupled_step_2m(constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt, passes = 1)

Advance cloud liquid and rain of the 2-moment warm rain scheme in one grid cell over a step of
width `Δt` with the microphysics and the sedimentation through the cell acting together, and
return their end state, the masses and numbers that leave the cell, and the temperature change
of the phase changes. The step is the 2-moment form of [`coupled_step_1m`](@ref).

!!! warning "Experimental"
    The 2-moment average tendencies, `WarmRain2M` and `coupled_step_2m` cover warm rain only.
    Their interface and numerics will change, without deprecation, when they are extended to
    the scheme with P3 ice.

Sedimentation enters as two rates for each mass and number: the inflow `S_in` from above and
the decay `D_sed` by fall-out through the bottom face of the cell (the fall speed of the mass
or of the number over the depth of the cell). The step is taken once per call; a host that
takes several steps within its time step updates the temperature, the total water and the
inflow between them.

- Rates: the process rates (`_warm_rain_rates_2m`) are evaluated at the means of the masses
  and numbers over the step under sedimentation alone, `x φ₁(-D_sed Δt) + S_in Δt φ₂(-D_sed
  Δt)`, with the vapor content of the start of the step. Rain that enters the cell during the
  step collects the cloud liquid of the cell and evaporates in the step in which it arrives.
- Passes: with `passes = 2`, the step is taken a second time from the same start, with the
  process rates evaluated at the means of the masses and numbers over the first pass. These
  means include the processes: where evaporation lowers the rain number within the step, the
  second pass evaporates at the rate of the lower number. Each further pass uses the means of
  the pass before it. Two passes take twice the time of one.
- Masses: the rates become the terms of a donor-based linearization, which is integrated in
  time with the inflow and the decay of the sedimentation (`_exponential_cell_solve`), as in
  the substep of the average tendencies (`_substep_2m_warm`). The relaxation of cloud liquid
  toward saturation and rain evaporation relax the vapor excess together
  (`_joint_vapor_transfers`), with the latent-heat feedback of `constraint`. The mass that a
  species loses to the vapor is bounded by the pool `q + S_in Δt`, and the condensate gains
  at most the vapor of the start of the step.
- Numbers: each number follows `dn/dt = S - (D_sed + λ) n` with constant coefficients. The
  decay `λ` is the sum of the sinks of the number relative to the number at which the rates
  are evaluated: autoconversion, self-collection and accretion for cloud droplets, and
  self-collection for rain drops. Evaporation decays the rain number at the realized decay
  of the rain mass by evaporation times the ratio of the relative rates of number and mass of
  the scheme, so the number follows the mass where the evaporation is bounded by saturation
  or removes the rain. The source `S` is the inflow, and for rain drops also the breakup and
  the drops of the realized autoconversion. The relaxation toward the limits of the mean
  particle mass is then integrated over the step with the masses at its end
  (`_relax_to_mass_limits`).
- Thermodynamics: `constraint` is [`FixedDensityEnergy`](@ref) for a grid cell of a model
  with density and energy as prognostic variables, or [`FixedPressureEnthalpy`](@ref) for a
  subdomain at the pressure of its environment. It sets the latent-heat feedback of the
  relaxation toward saturation (`_saturation_state`) and the temperature change
  ([`phase_change_ΔT`](@ref)).

A host adds the activation rate of cloud droplets [1/kg/s] to `S_in.n_lcl`: the step treats
an inflow of number as a constant source in the cell, matching an activation rate.

# Arguments
- `constraint`: [`ThermodynamicConstraint`](@ref) of the step.
- `mp`: 2-moment microphysics parameters, of which the step uses the warm rain parameters;
  `tps`: thermodynamics parameters.
- `ρ`: air density [kg/m³]; `T`: temperature [K].
- `q_tot`: specific content of the vapor, cloud liquid and rain at the start of the step
  [kg/kg]. The step has no ice: a host with ice species passes its total water less their
  mass.
- `x`: masses and numbers at the start of the step, as a [`WarmRain2M`](@ref).
- `S_in`: sedimentation inflow rate of each mass [kg/kg/s] and number [1/kg/s], as a state
  like `x`.
- `D_sed`: sedimentation decay rate of each mass and number [1/s], as a state like `x`.
- `Δt`: width of the step [s], positive.
- `passes`: number of passes over the step, 1 by default.

Negative `x`, `S_in` and `D_sed` are treated as zero. Arguments of several number types are
promoted to one; a step width of another float type takes that of the state.

# Returns
`NamedTuple` with the fields:
- `x_new`: masses and numbers at the end of the step, as a [`WarmRain2M`](@ref).
- `x_out`: mass and number that leave the cell through its bottom face over the step,
  `D_sed x_mean Δt` with the mean over the step [kg/kg, 1/kg]. Each mass and number changes
  by `x_new - x = S_in Δt - x_out` plus the change by the microphysics, and the vapor changes
  by minus the sum of the latter over the masses.
- `ΔT`: temperature change of the cell by the phase changes of the step [K].
- `rates`: mean rates of the mass processes over the step [kg/kg/s]: `cond`, the condensation
  on cloud liquid (negative for evaporation); `acnv` and `accr`, autoconversion and accretion
  from cloud liquid to rain; and `evap`, the change of the rain by evaporation (negative).
- `α_cap`, `f_lim`: factor of the vapor limiter and factor of the phase changes
  (`_exponential_cell_solve`) [-].
"""
@inline function coupled_step_2m(
    constraint::ThermodynamicConstraint, mp::CMP.Microphysics2MParams, tps, ρ, T, q_tot, x::WarmRain2M, S_in, D_sed,
    Δt, passes::Integer = 1,
)
    # one number type for the state and the step width: that of the state for a step width of another float type
    FT_state = UT.promote_typeof(ρ, T, q_tot, zero(eltype(x)), zero(eltype(S_in)), zero(eltype(D_sed)))
    Δt_state = _step_width(FT_state, Δt)
    FT = UT.promote_typeof(zero(FT_state), Δt_state)
    X = WarmRain2M{FT}
    return _coupled_step_2m(
        constraint, mp.warm_rain, tps, FT(ρ), FT(T), FT(q_tot),
        max.(X(x...), zero(FT)), max.(X(S_in...), zero(FT)), max.(X(D_sed...), zero(FT)), FT(Δt_state), passes,
    )
end

# `coupled_step_2m` for non-negative masses, numbers, inflows and decays of one number type
@inline function _coupled_step_2m(
    constraint, warm_rain, tps, ρ, T, q_tot_start, x::X, S_in::X, D_sed::X, Δt, passes,
) where {X}
    FT = eltype(x)
    q_vap = max(q_tot_start - sum(_liquid_masses(x)), zero(FT))
    # means of the masses and numbers over the step under sedimentation alone: the rate state of the first pass
    x_sed = map(_residence_mean, D_sed * Δt, x, S_in * Δt)
    pass = _cell_pass_2m(constraint, warm_rain, tps, ρ, T, q_vap, x, x_sed, S_in, D_sed, Δt)
    for _ in 2:passes
        pass = _cell_pass_2m(constraint, warm_rain, tps, ρ, T, q_vap, x, pass.x_mean, S_in, D_sed, Δt)
    end
    (; x_new, x_out, ΔT, rates, α_cap, f_lim) = pass
    return (; x_new, x_out, ΔT, rates, α_cap, f_lim)
end

# One pass of `coupled_step_2m` from the masses and numbers `x` and the vapor `q_vap` of the start of the step,
# with the process rates evaluated at `x_rate`.
# Returns the fields of `coupled_step_2m` and the means `x_mean` of the masses and numbers over the step.
@inline function _cell_pass_2m(
    constraint, warm_rain, tps, ρ, T, q_vap, x::X, x_rate::X, S_in::X, D_sed::X, Δt,
) where {X}
    FT = eltype(x)
    sb = warm_rain.seifert_beheng
    q_min = TDI.TD.Parameters.q_min(tps)
    (q, S_q, D_q) = (_liquid_masses(x), _liquid_masses(S_in), _liquid_masses(D_sed))
    q_tot = q_vap + sum(q)

    q_rate = _liquid_masses(x_rate)
    q_tot_rate = q_vap + sum(q_rate)
    r = _warm_rain_rates_2m(
        warm_rain, tps, T, q_tot_rate, x_rate.q_lcl, x_rate.q_rai, zero(FT), ρ, x_rate.n_lcl, x_rate.n_rai,
    )

    # masses: the terms of the substep of the average tendencies, with the vapor sinks bounded by the mass that is
    # in the cell at the start of the step or enters it
    inflow = S_q * Δt
    pool = q + inflow
    terms = _warm_rain_mass_terms(r, constraint, tps, ρ, T, q_tot_rate, q_rate, Δt, pool)
    # The liquid species share one saturation, which the joint relaxation approaches.
    sf = _inactive_vapor_limiter(FT)
    pools = LinearizationPools(q_rate, q, inflow)
    lin = donor_linearization(terms, pools, q_min, Δt, CMP.ExponentialSubstep())
    heating = _heating(constraint, tps, T, q_tot, sum(q), zero(FT))
    # the 2-moment parameters have no bound on the heating, and the step has no melt
    (; q2, q_mean, rates, α_cap, f_lim) =
        _exponential_cell_solve(heating, FT(Inf), FT(Inf), lin, terms, q, pools, S_q, D_q, sf, q_vap, q_min, Δt)
    q_new = max.(q2, zero(FT))  # the sums of the solve can leave a species negative by rounding
    q_out = max.(D_q .* q_mean * Δt, zero(FT))
    ΔT = phase_change_ΔT(heating, q_new - q - inflow + q_out)

    # numbers: decays by the sinks relative to the numbers at which the rates are evaluated
    λ_lcl = _number_decay(_warm_rain_lcl_number_sink(r, ρ), x_rate.n_lcl)
    # Evaporation: the realized decay of the rain mass, `-rates.evap / q_mean`, times the ratio of the relative
    # rates of number and mass of the scheme.
    evaporates = (r.evap.∂ₜq_rai < zero(FT)) & (rates.evap < zero(FT)) & (q_mean.q_rai > zero(FT))
    relative_evap_q = ifelse(evaporates, min(r.evap.∂ₜq_rai / max(q_rate.q_rai, floatmin(FT)), -floatmin(FT)), -one(FT))
    relative_evap_n = -_number_decay(-r.evap.∂ₜρn_rai / ρ, x_rate.n_rai)
    D_evap = ifelse(evaporates, -rates.evap / max(q_mean.q_rai, floatmin(FT)), zero(FT))
    λ_evap = ifelse(evaporates, min(relative_evap_n / relative_evap_q * D_evap, floatmax(FT)), zero(FT))
    λ_rai = λ_evap + _number_decay(-(min(r.∂ₜN_rai_sc, zero(FT)) + min(r.∂ₜN_rai_br, zero(FT))) / ρ, x_rate.n_rai)
    # sources of rain drops: breakup, and the drops of the realized fraction of the autoconversion mass
    source_rai = _warm_rain_rai_number_source(r, ρ, rates.acnv)
    (n_lcl, n_lcl_mean) = _number_cell_step(x.n_lcl, S_in.n_lcl, λ_lcl, D_sed.n_lcl, Δt)
    (n_rai, n_rai_mean) = _number_cell_step(x.n_rai, S_in.n_rai + source_rai, λ_rai, D_sed.n_rai, Δt)
    n_lcl = _relax_to_mass_limits(_mass_limits_lcl(sb), q_new.q_lcl, n_lcl, Δt)
    n_rai = _relax_to_mass_limits(_mass_limits_rai(sb), q_new.q_rai, n_rai, Δt)

    x_new = X(q_new.q_lcl, n_lcl, q_new.q_rai, n_rai)
    x_mean = X(q_mean.q_lcl, n_lcl_mean, q_mean.q_rai, n_rai_mean)
    x_out = X(
        q_out.q_lcl,
        max(D_sed.n_lcl * Δt * n_lcl_mean, zero(FT)),
        q_out.q_rai,
        max(D_sed.n_rai * Δt * n_rai_mean, zero(FT)),
    )
    return (; x_new, x_out, ΔT, rates, α_cap, f_lim, x_mean)
end

# decay rate [1/s] of a number by the sink rate `sink ≥ 0` [1/kg/s] at the number `n` [1/kg]; zero without number
@inline _number_decay(sink, n) =
    ifelse(n > zero(n), max(sink, zero(sink)) / max(n, floatmin(typeof(n))), zero(n))

# Number `n` after a step of width `Δt` with the constant source rate `source ≥ 0` [1/kg/s] and the decay rates `λ`
# of its sinks and `D` of its sedimentation [1/s], and the mean of the number over the step. The number `D Δt`
# times the mean leaves the cell over the step.
@inline function _number_cell_step(n, source, λ, D, Δt)
    (e, p1, p2) = EI.exp_phi1_phi2_neg((λ + D) * Δt)
    return (e * n + Δt * p1 * source, p1 * n + Δt * p2 * source)
end

"""
    bulk_microphysics_tendencies(
        ::Microphysics2Moment,
        mp::Microphysics2MParams{WR, <:P3IceParams}, tps,
        ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai,
        q_ice, n_ice, q_rim, b_rim,
        inpc_log_shift = 0, w = 0, p = 0,
    )

Compute 2-moment **warm rain + P3 ice** microphysics tendencies.

This method is type-stable and GPU-optimized. The P3 ice parameters are guaranteed
to be non-Nothing, eliminating runtime type checks and dynamic dispatch.

# Arguments
## Required
- `mp`: Microphysics2MParams with P3 ice parameters present
- `tps`: Thermodynamics parameters
- `ρ`: Air density (kg/m³)
- `T`: Temperature (K)
- `q_tot`: Total water specific content (kg/kg)
- `q_lcl`: Cloud liquid specific content (kg/kg)
- `n_lcl`: Cloud droplet number per kg air (1/kg)
- `q_rai`: Rain specific content (kg/kg)
- `n_rai`: Rain number per kg air (1/kg)
- `q_ice`: Ice specific content (kg/kg)
- `n_ice`: Ice number per kg air (1/kg)
- `q_rim`: Rime mass (kg/kg)
- `b_rim`: Rime volume (m³/kg)

## Optional
- `inpc_log_shift`: Additive shift to log(INPC) (default `0`)
- `w`: Vertical velocity (m/s), default `0`
- `p`: Air pressure (Pa), default `0`

# Returns
`NamedTuple` with all tendency fields:
- `dq_lcl_dt`: Cloud liquid tendency (kg/kg/s)
- `dn_lcl_dt`: Cloud number tendency (1/kg/s)
- `dq_rai_dt`: Rain tendency (kg/kg/s)
- `dn_rai_dt`: Rain number tendency (1/kg/s)
- `dq_ice_dt`: Ice tendency (kg/kg/s)
- `dn_ice_dt`: Ice number tendency (1/kg/s)
- `dq_rim_dt`: Rime mass tendency (kg/kg/s)
- `db_rim_dt`: Rime volume tendency (m³/kg/s)
- `dn_lcl_activation_dt`: Cloud number activation tendency (1/kg/s)
"""
@inline function bulk_microphysics_tendencies(
    ::Microphysics2Moment, mp::CMP.Microphysics2MParams{WR, ICE}, tps,
    ρ, T, q_tot,
    q_lcl, n_lcl, q_rai, n_rai,
    q_ice, n_ice, q_rim, b_rim,
    inpc_log_shift = zero(ρ),
    w = zero(ρ), p = zero(ρ),
) where {WR, ICE <: CMP.P3IceParams}
    FT = eltype(ρ)
    ϵ = UT.ϵ_numerics(FT)
    # Clamp negative inputs to zero (robustness against numerical errors)
    ρ = UT.clamp_to_nonneg(ρ)
    q_tot = UT.clamp_to_nonneg(q_tot)
    q_lcl = UT.clamp_to_nonneg(q_lcl)
    q_rai = UT.clamp_to_nonneg(q_rai)
    n_lcl = UT.clamp_to_nonneg(n_lcl)
    n_rai = UT.clamp_to_nonneg(n_rai)
    q_ice = UT.clamp_to_nonneg(q_ice)
    n_ice = UT.clamp_to_nonneg(n_ice)
    q_rim = UT.clamp_to_nonneg(q_rim)
    b_rim = UT.clamp_to_nonneg(b_rim)

    # Convert to volumetric quantities for P3 functions
    L_lcl = q_lcl * ρ  # [kg lcl / m³ air]
    L_rai = q_rai * ρ  # [kg rai / m³ air]
    N_lcl = n_lcl * ρ  # [1 / m³ air]
    N_rai = n_rai * ρ  # [1 / m³ air]
    L_ice = q_ice * ρ  # [kg ice / m³ air]
    N_ice = n_ice * ρ  # [1 / m³ air]
    L_rim = q_rim * ρ  # [kg rim / m³ air]
    B_rim = b_rim * ρ  # [m³ rim / m³ air]
    state = CMP3.P3State(mp.ice.scheme, mp.ice.integration, L_ice, N_ice, L_rim, B_rim)
    (; F_rim, ρ_rim) = state.particles

    # Unpack warm rain parameters
    aps = mp.warm_rain.air_properties
    subdep = mp.warm_rain.subdep

    # Initialize ice-related tendencies
    dq_ice_dt = zero(ρ)
    dn_ice_dt = zero(ρ)
    dq_rim_dt = zero(ρ)
    db_rim_dt = zero(ρ)

    # --- Warm Rain Processes
    warm = warm_rain_tendencies_2m(mp.warm_rain, tps, T, q_tot, q_lcl, q_rai, q_ice, ρ, n_lcl, n_rai, w, p)
    dq_lcl_dt = warm.dq_lcl_dt
    dn_lcl_dt = warm.dn_lcl_dt
    dq_rai_dt = warm.dq_rai_dt
    dn_rai_dt = warm.dn_rai_dt
    dn_lcl_activation_dt = warm.dn_lcl_activation_dt

    # --- P3 Ice Processes
    p3 = mp.ice.scheme
    vel = mp.ice.terminal_velocity
    pdf_c = mp.ice.cloud_pdf
    pdf_r = mp.ice.rain_pdf
    ice_nucleation = mp.ice.ice_nucleation
    inp_depletion_model = mp.ice.inp_depletion_model

    # Only compute ice processes if there is ice mass/number present
    if q_ice > ϵ && n_ice > ϵ

        # --- Liquid-ice collisions
        coll = CMP3.bulk_liquid_ice_collision_sources(
            pdf_c, pdf_r, aps, tps, vel, state, L_lcl, N_lcl, L_rai, N_rai, ρ, T,
        )
        dq_lcl_dt += coll.∂ₜq_c
        dq_rai_dt += coll.∂ₜq_r
        dn_lcl_dt += coll.∂ₜN_c / ρ
        dn_rai_dt += coll.∂ₜN_r / ρ
        dq_ice_dt += coll.∂ₜL_ice / ρ
        dq_rim_dt += coll.∂ₜL_rim / ρ
        db_rim_dt += coll.∂ₜB_rim / ρ

        # --- Ice self-collection (aggregation)
        S_ice_agg = CMP3.ice_self_collection(vel, state, ρ)
        dn_ice_dt -= S_ice_agg.dNdt / ρ

        # Ice melting (above freezing temperature)
        T_freeze = TDI.TD.Parameters.T_freeze(tps)
        melt = ifelse(T > T_freeze,
            CMP3.ice_melt(vel, aps, tps, state, ρ, T),
            (; dNdt = zero(ρ), dLdt = zero(ρ)),
        )
        # Specific (per-kg-air) ice-mass melt rate.
        ∂ₜq_ice_melt = melt.dLdt / ρ
        ∂ₜn_ice_melt = melt.dNdt / ρ
        # Melting converts ice to rain.
        dq_rai_dt += ∂ₜq_ice_melt
        dn_rai_dt += ∂ₜn_ice_melt  # Melted ice becomes rain drops
        dq_ice_dt -= ∂ₜq_ice_melt
        dn_ice_dt -= ∂ₜn_ice_melt  # Ice particles consumed by melting
        # Rim mass and rim volume drain proportionally to ice mass during melting
        dq_rim_dt -= ∂ₜq_ice_melt * F_rim
        db_rim_dt -= ifelse(ρ_rim > 0, ∂ₜq_ice_melt * F_rim / ρ_rim, zero(FT))
    end

    # --- Ice nucleation (F23 + Bigg)
    τ_act = inp_depletion_model.τ_act
    m_nuc = CMP3.ice_mean_particle_mass_min(p3)  # a newly nucleated crystal

    # F23 INP-activation depletion proxy.
    n_active = CM_HetIce.n_active(inp_depletion_model, n_ice)

    # --- deposition nucleation (vapor → pristine ice)
    dep = CM_HetIce.deposition_rate(
        ice_nucleation, tps, T, ρ, q_tot, q_lcl + q_rai, q_ice, n_active;
        m_nuc, τ_act, inpc_log_shift,
    )

    dn_ice_dt += dep.∂ₜn_frz
    dq_ice_dt += dep.∂ₜq_frz
    # No contribution to q_rim, b_rim — pristine deposition crystals have F_rim = 0.

    # --- F23-bounded Bigg immersion freezing of cloud drops
    cld_bigg = CM_HetIce.liquid_freezing_rate(
        mp.ice.rain_freezing, pdf_c, tps, q_lcl, ρ, N_lcl, T,
    )
    cld_cap = CM_HetIce.immersion_limit_rate(
        ice_nucleation, T, ρ; τ = τ_act, inpc_log_shift, n_active,
    )
    ∂ₜn_imm = min(cld_bigg.∂ₜn_frz, cld_cap.∂ₜn_frz)
    ∂ₜq_imm = ifelse(cld_bigg.∂ₜn_frz > 0, cld_bigg.∂ₜq_frz * ∂ₜn_imm / cld_bigg.∂ₜn_frz, zero(FT))

    # Drain liquid:
    dq_lcl_dt -= ∂ₜq_imm
    dn_lcl_dt -= ∂ₜn_imm
    # Add to ice as fully-rimed embryo graupel:
    dq_ice_dt += ∂ₜq_imm
    dn_ice_dt += ∂ₜn_imm
    dq_rim_dt += ∂ₜq_imm           # F_rim = 1 (frozen drop)
    db_rim_dt += ∂ₜq_imm / p3.ρ_i  # solid-ice rime volume

    # --- Ice Sublimation / Deposition
    n_per_q_ice = ifelse(q_ice > ϵ, n_ice / q_ice, zero(n_ice))
    # Deposition/sublimation of cloud ice
    micro_mock = (; q_tot, q_lcl, q_icl = q_ice, q_rai, q_sno = zero(q_ice))
    thermo_mock = (; ρ, T)
    ∂ₜq_ice_dep = CMNonEq._conv_q_vap_to_q_icl_const(
        subdep.τ_relax, tps, micro_mock, thermo_mock,
    )
    # No ice deposition above freezing (lack of INPs)
    ∂ₜq_ice_dep = ifelse(T > tps.T_freeze, min(∂ₜq_ice_dep, zero(T)), ∂ₜq_ice_dep)
    # During sublimation, the number of ice particles decreases in proportion to the mean ice mass
    # During deposition, the number of ice particles remain unchanged
    ∂ₜn_ice_dep = ifelse(∂ₜq_ice_dep < 0, n_per_q_ice * ∂ₜq_ice_dep, zero(∂ₜq_ice_dep))
    dq_ice_dt += ∂ₜq_ice_dep
    dn_ice_dt += ∂ₜn_ice_dep
    ∂ₜq_ice_sub = min(∂ₜq_ice_dep, 0)   # ≤ 0; zero on the deposition branch
    dq_rim_dt += ∂ₜq_ice_sub * F_rim
    db_rim_dt += ifelse(ρ_rim > 0, ∂ₜq_ice_sub * F_rim / ρ_rim, zero(FT))

    # --- Ice number adjustment for mass limits
    # Nudges n_ice toward [q_ice / x_max, q_ice / x_min] over timescale τ.
    numadj = (;  # TODO: put into ClimaParams
        τ = FT(100),
        x_min = FT(1e-12),  # min mean ice particle mass [kg] (~10 μm crystal)
        x_max = FT(1e-5),   # max mean ice particle mass [kg] (~5 mm aggregate)
    )
    ∂ₜn_ice_numadj = CM2.number_tendency_from_mass_limits(numadj, q_ice, n_ice)
    dn_ice_dt += ∂ₜn_ice_numadj

    # --- Rain Heterogeneous Freezing (Bigg 1953)
    rain_frz = CM_HetIce.liquid_freezing_rate(mp.ice.rain_freezing, pdf_r, tps, q_rai, ρ, N_rai, T)

    # Rain → ice (frozen rain is fully rimed, per MM15)
    dq_rai_dt -= rain_frz.∂ₜq_frz
    dn_rai_dt -= rain_frz.∂ₜn_frz
    dq_ice_dt += rain_frz.∂ₜq_frz
    dn_ice_dt += rain_frz.∂ₜn_frz
    dq_rim_dt += rain_frz.∂ₜq_frz
    db_rim_dt += rain_frz.∂ₜq_frz / p3.ρ_i  # ρ_i = 916.7 kg m⁻³, the density of solid bulk ice

    # Aerosol activation is folded into `warm_rain_tendencies_2m` above —
    # `dn_lcl_activation_dt` from `warm` is already included in `dn_lcl_dt`.

    return (; dq_lcl_dt, dn_lcl_dt, dq_rai_dt, dn_rai_dt,
        dq_ice_dt, dn_ice_dt, dq_rim_dt, db_rim_dt,
        dn_lcl_activation_dt)
end

end # module BulkMicrophysicsTendencies
