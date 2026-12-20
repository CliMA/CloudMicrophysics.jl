"""
    CloudConversionCoefficients{FT}

`NamedTuple` of the coefficients that [`prepare_cloud_conversion`](@ref) returns for one cell and one
cloud phase (liquid or ice). A transport solve reads the first six entries;
[`realize_cloud_conversion`](@ref) reads the others.

# Fields
- `rate`: Decay rate of the cloud source `source - rate * q` with the candidate autoconversion sink [1/s].
- `source`: Constant part of that source [kg/kg/s].
- `rate_inactive`: Decay rate of the cloud source `source_inactive - rate_inactive * q` without the
  candidate sink [1/s].
- `source_inactive`: Constant part of that source [kg/kg/s].
- `r_acnv`: Rate of the candidate autoconversion sink `r_acnv * (q - q_threshold)` [1/s].
- `q_threshold`: Threshold of the candidate sink, zero for an autoconversion law without one [kg/kg].
- `r_precip_same`: Rate of accretion by the precipitation of the same phase [1/s].
- `r_cloud_other`: Rate of freezing of cloud liquid, zero for cloud ice [1/s].
- `c_precip`: Rate of the exchange of that precipitation with the vapor per unit vapor excess [1/s].
- `q_0`: Nonnegative transported cloud content, including the incoming frozen cloud liquid [kg/kg].
- `δ_eff`: Vapor excess over saturation; for liquid, less the deposition on cloud ice and snow over the
  step at the difference of the saturations over liquid and ice [kg/kg].
- `Γ`: Factor of the latent heating in the decay of the vapor excess at fixed pressure and enthalpy [-].
- `q_pool_0`: Nonnegative precipitation of the same phase before the conversion [kg/kg].
- `wbf_rate`: Rate at which the deposition on cloud ice and snow draws on the vapor excess over
  liquid, zero for cloud ice [1/s].
- `c_precip_deposition`: `c_precip` for a positive vapor excess, zero where the precipitation is a
  sink of its phase only [1/s].
"""
const CloudConversionCoefficients{FT} = NamedTuple{
    (
        :rate, :source, :rate_inactive, :source_inactive,
        :r_acnv, :q_threshold, :r_precip_same, :r_cloud_other, :c_precip,
        :q_0, :δ_eff, :Γ, :q_pool_0, :wbf_rate, :c_precip_deposition,
    ),
    NTuple{15, FT},
}

const _CLOUD_FORMATION_PROCESSES = (:cloud_liquid_formation, :cloud_ice_formation)
const _CLOUD_TRANSFER_PROCESSES = (
    :rain_autoconversion,
    :snow_autoconversion,
    :cloud_liquid_rain_accretion,
    :cloud_ice_snow_accretion,
    :cloud_liquid_freezing,
    :snow_deposition_sublimation,
    :rain_condensation_evaporation,
)
const _CLOUD_CONVERSION_PROCESSES =
    (_CLOUD_FORMATION_PROCESSES..., _CLOUD_TRANSFER_PROCESSES...)

"""
    without_cloud_conversion(mp)

Return the 1-moment parameters `mp` without the processes that [`prepare_cloud_conversion`](@ref)
covers: the exchange of vapor with all four species, both autoconversions, the accretion of cloud
liquid by rain and of cloud ice by snow, and the freezing of cloud liquid.

Pass the result to [`coupled_step`](@ref) when a transport solve handles those processes with the
full `mp`.

# Examples
```julia
import CloudMicrophysics.MicrophysicsSolvers as MS

mp_cell = MS.without_cloud_conversion(mp)
isnothing(mp_cell.processes.rain_autoconversion)  # true
```

See also [`cloud_formation_only`](@ref) and [`without_cloud_formation`](@ref).
"""
without_cloud_conversion(mp::CMP.Microphysics1MParams) =
    CMP.without_processes(mp, Val(_CLOUD_CONVERSION_PROCESSES))

"""
    cloud_formation_only(mp)

Return the 1-moment parameters `mp` restricted, among the processes that
[`prepare_cloud_conversion`](@ref) covers, to the formation of cloud liquid and cloud ice from vapor.

With these parameters, the prepared source has no autoconversion candidate, and the increments of
[`realize_cloud_conversion`](@ref) are zero. Pass [`without_cloud_formation`](@ref) of the same `mp`
to [`coupled_step`](@ref), which then keeps the other processes under its latent heating cap.
"""
cloud_formation_only(mp::CMP.Microphysics1MParams) =
    CMP.without_processes(mp, Val(_CLOUD_TRANSFER_PROCESSES))

"""
    without_cloud_formation(mp)

Return the 1-moment parameters `mp` without the formation of cloud liquid and cloud ice from vapor:
the complement of [`cloud_formation_only`](@ref) within the processes that
[`prepare_cloud_conversion`](@ref) covers.
"""
without_cloud_formation(mp::CMP.Microphysics1MParams) =
    CMP.without_processes(mp, Val(_CLOUD_FORMATION_PROCESSES))

@inline _cloud_donor_rate(S, q, q_min) = ifelse(q > q_min, max(zero(q), S) / max(q, q_min), zero(q))

# Rate and threshold `(r_acnv, q_threshold)` of the candidate autoconversion
# sink. The active set tests the solved donor against the threshold, so the
# rate is nonzero also where the transported donor starts below the threshold.
@inline function _rain_sink(opt::CMP.Kessler1M, mp, tps, micro, thermo, q_min)
    τ = CM1.rain_autoconversion_timescale(opt, mp, thermo.w)
    return (inv(τ), CM1.rain_autoconversion_threshold(opt, mp, thermo.w))
end
@inline function _rain_sink(opt, mp, tps, micro, thermo, q_min)
    S = CM1.conv_q_lcl_to_q_rai(opt, mp, tps, micro, thermo)
    return (_cloud_donor_rate(S, micro.q_lcl, q_min), zero(S))
end
@inline function _snow_sink(opt::CMP.NoSupersaturation, mp, tps, micro, thermo, sd, q_min)
    pp = CMP.process_params(mp, opt)
    return (inv(pp.τ), pp.q_threshold)
end
@inline function _snow_sink(opt, mp, tps, micro, thermo, sd, q_min)
    S = CM1.conv_q_icl_to_q_sno(opt, mp, tps, micro, thermo, sd)
    return (_cloud_donor_rate(S, micro.q_icl, q_min), zero(S))
end

# Coefficient of the precipitation-vapor exchange per unit vapor excess, given
# the coefficient `c` of the rate at the transported state. Where the
# precipitation evaporates, the isolated backward Euler loss
# `Δt * c * deficit / (1 + Δt * Γ * c)`, with the initial vapor `deficit`, is
# bounded by the exponential depletion of the `pool` at fixed deficit, and the
# coefficient follows from the same implicit balance. An empty pool has no
# evaporation, and deposition keeps `c`.
@inline function _precipitation_coefficient(c, δ, Γ, pool, Δt)
    FT = typeof(c)
    deficit = max(zero(FT), -δ)
    depletion = Δt * c * deficit / ifelse(pool > zero(FT), pool, one(FT))
    loss = pool * (-expm1(-depletion))
    residual = deficit - Γ * loss
    limited = loss / (Δt * ifelse(residual > zero(FT), residual, one(FT)))
    return ifelse(pool <= zero(FT), zero(FT), ifelse(residual > zero(FT), min(c, limited), c))
end

# Affine coefficients `(; rate, source, rate_inactive, source_inactive)` of the
# implicit cloud condensate source [1/s, kg/kg/s] that couples the relaxation
# toward saturation with the conversion sinks
# `r_acnv * (q - q_threshold) + r_other * q` and the input `Δq_in` over `Δt`.
# The source is `source - rate * q` with the threshold sink and
# `source_inactive - rate_inactive * q` without it. Here, `q_0` includes
# `Δq_in` (so `Δq_in` is absent from the `δ⁺` balance), while `Δq_in / Δt`
# enters the source because the transport solve starts from the pre-freezing
# state `q_0 - Δq_in`. The vapor excess at the end of the step is eliminated
# (Schur complement) from its backward Euler balance
#
#     δ⁺ = δ_eff - Γ * (β * q⁺ - q_0 - Δt * r_acnv * q_threshold)
#          - Δt * (Γ * c_precip + wbf_rate) * δ⁺,
#
# with `β = 1 + Δt * (r_acnv + r_other)`, in which the condensation
# `c_cloud * δ⁺`, the precipitation-vapor exchange `c_precip * δ⁺`, and the
# deposition on cloud ice and snow of `wbf_rate` draw on the same vapor.
# `k_c` is the resulting relaxation rate and `q_eq_c` the saturation
# equilibrium, clamped to `[0, q_avail_max]`. Where the vapor deficit exceeds
# the cloud content (`q_eq_raw < 0`), the evaporation that the clamp removes
# enters as the sink `r_deficit * q`, which equals it at `q = q_0` and keeps the
# decay rate of the cloud within the relaxation rate `c_cloud * Γ`. The sink
# vanishes where neither the precipitation nor the deposition shares the vapor
# (`k_c = c_cloud * Γ`). The threshold sink and its vapor feedback add
# `(1 + Δt * k_c) * r_acnv * (q_threshold - q)` to the inactive source, so the
# two rates differ by a nonnegative term that vanishes with `r_acnv`.
@inline function _cloud_schur(
    q_0, Δq_in, δ_eff, Γ, q_avail_max, c_cloud, c_precip, r_acnv, q_threshold, r_other, Δt,
    wbf_rate = zero(q_0), q_min = zero(q_0),
)
    FT = typeof(q_0)
    k_c = c_cloud * Γ / (one(FT) + Δt * (Γ * c_precip + wbf_rate))
    q_eq_raw = q_0 + δ_eff / Γ
    q_eq_c = clamp(q_eq_raw, zero(FT), q_avail_max)
    r_deficit = ifelse(
        (q_eq_raw < zero(FT)) & (q_0 > q_min),
        min(c_cloud * Γ - k_c, k_c * (-q_eq_raw) / max(q_0, q_min, floatmin(FT))),
        zero(FT),
    )
    rate_inactive = k_c * (one(FT) + Δt * r_other) + r_other + r_deficit
    source_inactive = k_c * q_eq_c + Δq_in / Δt
    r_candidate = (one(FT) + Δt * k_c) * r_acnv
    rate = rate_inactive + r_candidate
    source = source_inactive + r_candidate * q_threshold
    return (; rate, source, rate_inactive, source_inactive)
end

"""
    prepare_cloud_conversion(Val(is_liquid), FixedPressureEnthalpy(), mp, tps,
                             ρ, T, w, q_tot, q, Δq_in, Δt) -> CloudConversionCoefficients

Prepare the backward Euler source of cloud liquid (`is_liquid = true`) or cloud ice in one cell for
an implicit transport solve.

The source of the solved cloud content `q_new` is `source - rate * q_new` [kg/kg/s]. It couples the
relaxation toward saturation with the sinks of the cloud phase through the vapor excess at the end
of the step, at fixed pressure and enthalpy. The hard thresholds that approximate the smooth
`Kessler1M` and `NoSupersaturation` autoconversion laws start active. Where `r_acnv > 0` and
`q_new < q_threshold`, switch the cell to `source_inactive - rate_inactive * q_new` and solve again
until the active set is consistent. The inactive source is the smaller one for every
`q_new < q_threshold`, so with a monotone transport matrix, a cell that leaves the active set stays
out. Other autoconversion laws use frozen donor rates (`q_threshold = 0`).

Solve liquid first and then ice, and pass each solution to [`realize_cloud_conversion`](@ref). The
liquid pass returns the frozen cloud liquid `Δq_freeze`, which the ice pass takes as `Δq_in`. At or
below freezing, the vapor balance of the liquid pass includes the deposition on cloud ice and snow
(the Wegener-Bergeron-Findeisen process), so cloud liquid evaporates in the step in which the ice
phase grows; the ice pass solves that deposition and returns its increments.

The split covers the exchange of vapor with all four species, both autoconversions, the accretion
of cloud liquid by rain and of cloud ice by snow, and the freezing of cloud liquid. Leave melting,
the collisions across phases, and sedimentation to [`coupled_step`](@ref) with the parameters of
[`without_cloud_conversion`](@ref). The latent heating cap of `coupled_step` does not see the
sources of this split: with a finite cap, restrict the split to cloud formation
([`cloud_formation_only`](@ref)) or use the full coupled step. The derivation is on the
*Bulk Tendencies* page of the documentation.

# Arguments
- `Val(is_liquid)`: `Val(true)` for the cloud liquid pass, `Val(false)` for the cloud ice pass.
- `FixedPressureEnthalpy()`: [`ThermodynamicConstraint`](@ref) of the vapor balance.
- `mp`: 1-moment parameters (`CMP.Microphysics1MParams`).
- `tps`: Thermodynamics parameters.
- `ρ`: Air density of the transported state [kg/m³].
- `T`: Temperature of the transported state [K].
- `w`: Vertical velocity, which the `Kessler1M` autoconversion reads [m/s].
- `q_tot`: Total water of the transported state [kg/kg], raised to the sum of the condensates where
  it falls below it.
- `q`: [`Condensates1M`](@ref) of the transported state [kg/kg], with negative contents taken as
  zero. In the ice pass, `q.q_icl` includes `Δq_in`.
- `Δq_in`: Cloud liquid that froze in the liquid pass [kg/kg]. It enters the ice source as
  `Δq_in / Δt`, because the transport solve of cloud ice starts before that transfer. Pass zero in
  the liquid pass.
- `Δt`: Positive step width [s].

`ρ`, `T`, `w`, `q_tot`, `q`, and the parameters share one precision; a `Δq_in` or `Δt` of another
float type is converted to it. Any of them can be a `ForwardDiff.Dual`, in which case the
coefficients are `Dual`s.

# Returns
The [`CloudConversionCoefficients`](@ref) of the cell. [`has_cloud_conversion`](@ref) tells whether
they describe any source.

# Examples
The cloud liquid of one cell without transport:

```julia
import CloudMicrophysics.MicrophysicsSolvers as MS

q = MS.Condensates1M(q_lcl, q_icl, q_rai, q_sno)
coefficients =
    MS.prepare_cloud_conversion(Val(true), MS.FixedPressureEnthalpy(), mp, tps, ρ, T, w, q_tot, q, 0, Δt)
(; q_0, rate, source, rate_inactive, source_inactive, r_acnv, q_threshold) = coefficients
q_new = (q_0 + Δt * source) / (1 + Δt * rate)
active = !(r_acnv > 0 && q_new < q_threshold)
if !active
    q_new = (q_0 + Δt * source_inactive) / (1 + Δt * rate_inactive)
end
(; Δq_precip, Δq_freeze) = MS.realize_cloud_conversion(coefficients, active, q_new, 0, Δt)
```
"""
@inline function prepare_cloud_conversion(
    phase::Val, constraint::FixedPressureEnthalpy, mp::CMP.Microphysics1MParams, tps,
    ρ, T, w, q_tot, q::Condensates1M, Δq_in, Δt,
)
    # One number type for the state, the frozen cloud liquid, and the step
    # width, as in `coupled_step`: a `Δq_in` or `Δt` of another float type
    # takes that of the state (the conversion of `_step_width`).
    FT_state = UT.promote_typeof(ρ, T, w, q_tot, zero(eltype(q)))
    Δq_in_state, Δt_state = _step_width(FT_state, Δq_in), _step_width(FT_state, Δt)
    FT = UT.promote_typeof(zero(FT_state), Δq_in_state, Δt_state)
    return _prepare_cloud_conversion(
        phase, constraint, mp, tps, FT(ρ), FT(T), FT(w), FT(q_tot),
        max.(Condensates1M{FT}(q...), zero(FT)), FT(Δq_in_state), FT(Δt_state),
    )
end

# `prepare_cloud_conversion` with nonnegative condensates and one number type
# `FT` of the state, `Δq_in`, and `Δt`.
@inline function _prepare_cloud_conversion(
    ::Val{IsLiquid}, constraint, mp, tps, ρ::FT, T, w, q_tot, q, Δq_in, Δt,
) where {IsLiquid, FT}
    q_min = max(TDI.TD.Parameters.q_min(tps), floatmin(FT))
    processes = mp.processes
    # The rates, the saturation state, and the pools share one nonnegative
    # state, as in `coupled_step`.
    (; q_lcl, q_icl, q_rai, q_sno) = q
    q_tot = max(q_tot, q_lcl + q_icl + q_rai + q_sno)
    (; micro, thermo, sd) = _source_state(mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    sat = _saturation_state(constraint, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo)
    (; qᵥ, q_sl, q_si, q_tol) = sat
    snow = CM1.exchange_q_sno_to_q_vap(processes.snow_deposition_sublimation, mp, tps, micro, thermo, sd)
    if IsLiquid
        q_0, q_pool_0 = q_lcl, q_rai
        δ, Γ, Γ_rate = qᵥ - q_sl, sat.Γₗ, sat.Γₗ_rate
        cloud = CMNonEq.relaxation_q_vap_to_q_lcl(processes.cloud_liquid_formation, mp, tps, micro, thermo)
        formation_blocked = cloud.condensation_blocked
        S_precip = CM1.conv_q_rai_to_q_vap(processes.rain_condensation_evaporation, mp, tps, micro, thermo, sd)
        sink_only = true
        r_acnv, q_threshold = map(FT, _rain_sink(processes.rain_autoconversion, mp, tps, micro, thermo, q_min))
        S_accr = CM1.accretion(processes.cloud_liquid_rain_accretion, mp, tps, micro, thermo, sd)
        S_freeze = CM1.conv_q_lcl_to_q_icl(processes.cloud_liquid_freezing, mp, tps, micro, thermo)
        r_cloud_other = _cloud_donor_rate(S_freeze, q_lcl, q_min)

        # The deposition on cloud ice and snow draws on the vapor over liquid
        # through the cross-phase factor κ_il (Wegener-Bergeron-Findeisen).
        # The ice pass returns both increments.
        δ_i = qᵥ - q_si
        deposits = (T <= TDI.T_freeze(tps)) & (δ_i > q_tol)
        ice = CMNonEq.relaxation_q_vap_to_q_icl(processes.cloud_ice_formation, mp, tps, micro, thermo)
        on_ice = deposits & !ice.deposition_blocked
        on_snow = deposits & !snow.deposition_blocked & (q_sno > q_min)
        c_ice = ifelse(on_ice, _relaxation_coefficient(ice.S, ice.τ, sat.Γᵢ_rate, δ_i, q_tol), zero(FT))
        c_snow = ifelse(on_snow, _ratio_coefficient(snow.S, δ_i, q_tol), zero(FT))
        wbf_rate = sat.κ_il * (c_ice + c_snow)
        δ_eff = δ - Δt * wbf_rate * max(zero(FT), q_sl - q_si)
    else
        q_0, q_pool_0 = q_icl, q_sno
        δ, Γ, Γ_rate = qᵥ - q_si, sat.Γᵢ, sat.Γᵢ_rate
        cloud = CMNonEq.relaxation_q_vap_to_q_icl(processes.cloud_ice_formation, mp, tps, micro, thermo)
        formation_blocked = cloud.deposition_blocked
        S_precip = snow.S
        sink_only = snow.deposition_blocked
        r_acnv, q_threshold = map(FT, _snow_sink(processes.snow_autoconversion, mp, tps, micro, thermo, sd, q_min))
        S_accr = CM1.accretion(processes.cloud_ice_snow_accretion, mp, tps, micro, thermo, sd)
        r_cloud_other = zero(FT)
        wbf_rate = zero(FT)
        δ_eff = δ
    end
    r_precip_same = _cloud_donor_rate(S_accr, q_0, q_min)
    # The parameterized cloud rate uses the fixed-density derivative. The
    # vapor balance evolves at fixed pressure and enthalpy (Γ).
    # An empty cell relaxes only where the vapor excess exceeds the round-off
    # tolerance and the formation of the phase is allowed.
    c_cloud = _relaxation_coefficient(cloud.S, cloud.τ, Γ_rate, δ, q_tol)
    forms = (δ > q_tol) & !formation_blocked
    c_cloud = ifelse((q_0 <= zero(FT)) & !forms, zero(FT), c_cloud)
    c_precip = _precipitation_coefficient(_ratio_coefficient(S_precip, δ, q_tol), δ, Γ, q_pool_0, Δt)
    c_precip_deposition = ifelse(sink_only, zero(FT), c_precip)
    schur = _cloud_schur(
        q_0, Δq_in, δ_eff, Γ, q_0 + qᵥ, c_cloud, c_precip, r_acnv, q_threshold,
        r_precip_same + r_cloud_other, Δt, wbf_rate, q_min,
    )
    return (;
        schur.rate, schur.source, schur.rate_inactive, schur.source_inactive,
        r_acnv, q_threshold, r_precip_same, r_cloud_other, c_precip,
        q_0, δ_eff, Γ, q_pool_0, wbf_rate, c_precip_deposition,
    )
end

"""
    has_cloud_conversion(coefficients)

Return whether the `coefficients` of [`prepare_cloud_conversion`](@ref) describe any conversion.

Where the result is `false`, the cloud source is zero with and without the autoconversion candidate,
and [`realize_cloud_conversion`](@ref) returns zero increments.
"""
@inline has_cloud_conversion(coefficients) =
    (coefficients.rate > zero(coefficients.rate)) |
    (coefficients.source > zero(coefficients.source)) |
    (coefficients.c_precip > zero(coefficients.c_precip))

"""
    realize_cloud_conversion(coefficients, active, q_new, q_available, Δt) -> (; Δq_precip, Δq_freeze)

Return the increments of the precipitation and of the frozen cloud liquid that the solved cloud
content `q_new` implies.

The solved content is substituted back into the vapor balance of [`prepare_cloud_conversion`](@ref),
which gives the vapor excess at the end of the step and, with it, the exchange of the precipitation
with the vapor.

# Arguments
- `coefficients`: [`CloudConversionCoefficients`](@ref) of the cell.
- `active`: Whether the candidate autoconversion sink is active in the cell.
- `q_new`: Solved nonnegative cloud content [kg/kg].
- `q_available`: Water available to the solved cloud phase and the vapor before the conversion,
  that is, total water less precipitation and the other cloud phase [kg/kg]. It bounds the
  deposition on snow. Rain exchanges vapor as a sink only, so the liquid pass can pass zero.
- `Δt`: Step width passed to `prepare_cloud_conversion` [s].

A `q_available` or `Δt` of another float type takes that of the coefficients and of `q_new`. Any
argument can be a `ForwardDiff.Dual`, in which case the increments are `Dual`s.

# Returns
- `Δq_precip`: Signed increment of rain (liquid pass) or snow (ice pass) by autoconversion,
  accretion, and the exchange with the vapor, bounded below by the precipitation present [kg/kg].
- `Δq_freeze`: Cloud liquid that freezes, which the ice pass takes as `Δq_in`; zero for cloud ice
  [kg/kg].
"""
@inline function realize_cloud_conversion(coefficients, active, q_new, q_available, Δt)
    # One number type for the coefficients, the solved content, the available
    # water, and the step width, as in `prepare_cloud_conversion`.
    FT_state = UT.promote_typeof(coefficients.rate, q_new)
    q_available_state, Δt_state = _step_width(FT_state, q_available), _step_width(FT_state, Δt)
    FT = UT.promote_typeof(zero(FT_state), q_available_state, Δt_state)
    return _realize_cloud_conversion(
        map(FT, coefficients), active, FT(q_new), FT(q_available_state), FT(Δt_state),
    )
end

# `realize_cloud_conversion` with one number type `FT` of the coefficients,
# `q_new`, `q_available`, and `Δt`.
@inline function _realize_cloud_conversion(coefficients, active, q_new::FT, q_available, Δt) where {FT}
    (; r_acnv, q_threshold, r_precip_same, r_cloud_other, c_precip, c_precip_deposition) = coefficients
    (; q_0, δ_eff, Γ, q_pool_0, wbf_rate) = coefficients
    r_acnv_active = ifelse(active, r_acnv, zero(FT))
    Δq_conv = Δt * (r_acnv_active * max(zero(FT), q_new - q_threshold) + r_precip_same * q_new)
    Δq_freeze = Δt * r_cloud_other * q_new
    # The vapor excess follows from the vapor balance of `_cloud_schur` at the
    # solved content. Transport can increase the local deficit, so the
    # evaporation is bounded by the precipitation present.
    Δq_cloud = (q_new - q_0) + Δq_conv + Δq_freeze
    δ_next = (δ_eff - Γ * Δq_cloud) / (one(FT) + Δt * (Γ * c_precip + wbf_rate))
    q_vap = max(zero(FT), q_available - q_new - Δq_conv - Δq_freeze)
    Δq_exchange = Δt * ifelse(δ_next > zero(FT), c_precip_deposition, c_precip) * δ_next
    Δq_precip = max(-q_pool_0, Δq_conv + min(q_vap, Δq_exchange))
    return (; Δq_precip, Δq_freeze)
end
