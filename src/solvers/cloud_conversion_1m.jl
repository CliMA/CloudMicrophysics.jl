"""
    CloudConversionCoefficients{FT}

Named tuple returned by [`prepare_cloud_conversion`](@ref). Specific contents
are in kg/kg and rates in 1/s.

A transport solve reads the cloud source in affine form: `source - rate * q`
[kg/kg/s] with the candidate autoconversion sink, and
`source_inactive - rate_inactive * q` without it. `r_acnv` and `q_thr` are the
rate and threshold of that sink.

The remaining entries belong to [`realize_cloud_conversion`](@ref):
`r_precip_same` and `r_cloud_other` are the rates of same-phase accretion and
freezing, `q_0` the transported cloud content including any incoming frozen
cloud liquid, `δ_eff` the vapor excess adjusted for deposition on snow
(`wbf_rate`), `Γ_cm` the dimensionless isobaric latent-heat factor, and
`q_pool_0` the precipitation pool. `c_p` is the precipitation exchange rate per
unit excess; `c_p_dep` is its value for positive excess (zero for a sink-only
process).
"""
const CloudConversionCoefficients{FT} = NamedTuple{
    (
        :rate, :source, :rate_inactive, :source_inactive,
        :r_acnv, :q_thr, :r_precip_same, :r_cloud_other, :c_p,
        :q_0, :δ_eff, :Γ_cm, :q_pool_0, :wbf_rate, :c_p_dep,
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

Return the 1-moment parameters `mp` without the processes that
[`prepare_cloud_conversion`](@ref) covers: vapor exchange with all four
species, both autoconversions, same-phase accretion and cloud liquid freezing.
Pass the result to [`coupled_step`](@ref) when a transport solve handles those
processes with the full `mp`.
"""
without_cloud_conversion(mp::CMP.Microphysics1MParams) =
    CMP.without_processes(mp, Val(_CLOUD_CONVERSION_PROCESSES))

"""
    cloud_formation_only(mp)

Return the 1-moment parameters `mp` restricted, among the processes that
[`prepare_cloud_conversion`](@ref) covers, to the formation of cloud liquid and
cloud ice from vapor. With these parameters, the prepared source has no
autoconversion candidate and the realized increments vanish. Pass
[`without_cloud_formation`](@ref) of the same `mp` to [`coupled_step`](@ref).
"""
cloud_formation_only(mp::CMP.Microphysics1MParams) =
    CMP.without_processes(mp, Val(_CLOUD_TRANSFER_PROCESSES))

"""
    without_cloud_formation(mp)

Return the 1-moment parameters `mp` without the formation of cloud liquid and
cloud ice from vapor, the complement of [`cloud_formation_only`](@ref) within
the processes that [`prepare_cloud_conversion`](@ref) covers.
"""
without_cloud_formation(mp::CMP.Microphysics1MParams) =
    CMP.without_processes(mp, Val(_CLOUD_FORMATION_PROCESSES))

@inline function _cloud_donor_rate(S, q, q_min)
    z = zero(q)
    return ifelse(q > q_min, max(z, S) / max(q, q_min), z)
end

# The active set tests the *solved* donor against the threshold. Return the
# candidate slope even when the transported donor starts below threshold.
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

# Bound the isolated backward-Euler loss Δt c d / (1 + Δt Γ c), where d is
# the initial vapor deficit, by the exponential depletion of the donor at
# fixed deficit. Invert the same implicit balance for the coefficient used
# in both passes. A zero pool cannot evaporate; deposition is unrestricted.
@inline function _precipitation_coefficient(c, δ, Γ, pool, Δt)
    z = zero(c)
    d = max(z, -δ)
    x = Δt * c * d / ifelse(pool > z, pool, one(pool))
    loss = pool * (-expm1(-x))
    residual = d - Γ * loss
    limited = loss / (Δt * ifelse(residual > z, residual, one(d)))
    return ifelse(pool <= z, z, ifelse(residual > z, min(c, limited), c))
end

# Affine coefficients `(; rate, source, rate_inactive, source_inactive)` of the
# implicit cloud condensate source [1/s, kg/kg/s] that couples the relaxation
# toward saturation with the conversion sinks
# `r_acnv * (q - q_thr) + r_other * q` and the input `Δq_in` over `Δt`. The
# source is `source - rate * q` with the threshold sink and
# `source_inactive - rate_inactive * q` without it. Here `q_0` already includes
# `Δq_in` (so `Δq_in` is absent from the `δ⁺` balance), while `Δq_in / Δt`
# enters the source because the transport solve starts from the pre-freezing
# state `q_0 - Δq_in`. The vapor excess at the end of the step is eliminated
# (Schur complement) from its backward Euler balance
#
#     δ⁺ = δ_eff - Γ_cm * (β * q⁺ - q_0 - Δt * r_acnv * q_thr)
#          - Δt * (Γ_cm * c_p + wbf_rate) * δ⁺,
#
# with `β = 1 + Δt * (r_acnv + r_other)`, in which the condensation
# `c_c * δ⁺`, the precipitation-vapor exchange `c_p * δ⁺`, and the snow
# deposition of `wbf_rate` draw on the same vapor.
# `k_c` is the resulting relaxation rate and `q_eq_c` the saturation
# equilibrium, clamped to `[0, q_avail_max]`. Where deposition on snow
# (`wbf_rate > 0`) pulls the equilibrium below zero, the excess evaporation
# enters as a sink linear in `q`, bounded by the relaxation rate `c_c * Γ_cm`.
# The threshold sink and its vapor feedback add
# `(1 + Δt * k_c) * r_acnv * (q_thr - q)` to the inactive source, so the two
# rates differ by a nonnegative term that vanishes with `r_acnv`.
@inline function _cloud_schur(
    q_0::FT,
    Δq_in::FT,
    δ_tr::FT,
    Γ_cm::FT,
    q_avail_max::FT,
    c_c::FT,
    c_p::FT,
    r_acnv::FT,
    q_thr::FT,
    r_other::FT,
    Δt::FT,
    wbf_rate::FT = zero(FT),
    δ_eff::FT = δ_tr,
    q_min::FT = zero(FT),
) where {FT}
    z = zero(FT)
    o = one(FT)
    k_c = c_c * Γ_cm / (o + Δt * (Γ_cm * c_p + wbf_rate))
    q_eq_raw = q_0 + δ_eff / Γ_cm
    q_eq_c = clamp(q_eq_raw, z, q_avail_max)
    r_wbf = ifelse(
        (wbf_rate > z) & (q_eq_raw < z) & (q_0 > q_min),
        min(c_c * Γ_cm - k_c, k_c * (-q_eq_raw) / max(q_0, q_min, floatmin(FT))),
        z,
    )
    rate_inactive = k_c * (o + Δt * r_other) + r_other + r_wbf
    source_inactive = k_c * q_eq_c + Δq_in / Δt
    r_candidate = (o + Δt * k_c) * r_acnv
    rate = rate_inactive + r_candidate
    source = source_inactive + r_candidate * q_thr
    return (; rate, source, rate_inactive, source_inactive)
end

"""
    prepare_cloud_conversion(Val(is_liquid), FixedPressureEnthalpy(), mp, tps,
                             ρ, T, w, q_tot, q, Δq_in, Δt)

Prepare a pointwise backward-Euler cloud source for an implicit transport
solve. `ρ` [kg/m³], `T` [K], `w` [m/s], total water `q_tot` and nonnegative
[`Condensates1M`](@ref) `q` [kg/kg] describe the transported state. Solve
liquid first, then ice, updating the state at fixed pressure and enthalpy.
The ice state includes the incoming frozen liquid `Δq_in` [kg/kg] while the
transport right-hand side starts before that transfer. Pass zero for liquid.
Use the same precision for the thermodynamic state, condensates and parameters.
The incoming increment and step width are converted to that precision.

Returns [`CloudConversionCoefficients`](@ref) for a positive step `Δt` [s].
The implicit source is `source - rate * q_new` [kg/kg/s]. The hard thresholds
approximating the smooth Kessler1M and NoSupersaturation laws start active.
Where `r_acnv > 0` and `q_new < q_thr`, switch the cell to
`source_inactive - rate_inactive * q_new` and solve again until the active set
is consistent. The inactive source is the smaller one for every
`q_new < q_thr`, so with a monotone transport matrix a cell that leaves the
active set stays out. Other laws use frozen donor rates (`q_thr = 0`).
Pass the solved state to [`realize_cloud_conversion`](@ref).
[`has_cloud_conversion`](@ref) identifies the cells with a source.

This split owns vapor exchange with all four species, both autoconversions,
same-phase accretion and cloud liquid freezing. Leave melting, cross-phase
collisions and sedimentation to [`coupled_step`](@ref) with the parameters of
[`without_cloud_conversion`](@ref). The latent heating cap of `coupled_step`
does not see the sources of this split. With a finite cap, restrict the split
to cloud formation ([`cloud_formation_only`](@ref)) or use the full coupled
step.
"""
@inline function prepare_cloud_conversion(
    ::Val{IsLiquid}, constraint::FixedPressureEnthalpy, mp::CMP.Microphysics1MParams, tps,
    ρ, T, w, q_tot, q::Condensates1M, Δq_in, Δt,
) where {IsLiquid}
    Δq_in = oftype(q_tot, Δq_in)
    Δt = oftype(q_tot, Δt)
    z = zero(q_tot)
    q_min = max(TDI.TD.Parameters.q_min(tps), floatmin(typeof(q_tot)))
    p = mp.processes
    (; q_lcl, q_icl, q_rai, q_sno) = q
    (; micro, thermo, sd) = _source_state(mp, tps, ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno)
    sat = _saturation_state(constraint, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo)
    (; qᵥ, q_sl, q_si, q_tol) = sat
    snow = CM1.exchange_q_sno_to_q_vap(p.snow_deposition_sublimation, mp, tps, micro, thermo, sd)
    if IsLiquid
        q_0, q_pool_0 = q_lcl, q_rai
        δ, Γ_cm, Γ_rate = qᵥ - q_sl, sat.Γₗ, sat.Γₗ_rate
        cloud = CMNonEq.relaxation_q_vap_to_q_lcl(p.cloud_liquid_formation, mp, tps, micro, thermo)
        S_p = CM1.conv_q_rai_to_q_vap(p.rain_condensation_evaporation, mp, tps, micro, thermo, sd)
        sink_only = true
        r_acnv, q_thr = _rain_sink(p.rain_autoconversion, mp, tps, micro, thermo, q_min)
        S_accr = CM1.accretion(p.cloud_liquid_rain_accretion, mp, tps, micro, thermo, sd)
        S_frz = CM1.conv_q_lcl_to_q_icl(p.cloud_liquid_freezing, mp, tps, micro, thermo)
        r_cloud_other = _cloud_donor_rate(S_frz, q_lcl, q_min)

        # Snow deposition draws on liquid saturation through the cross-phase
        # derivative κ_il. Only the ice pass commits the snow increment.
        δ_i = qᵥ - q_si
        wbf = (T <= TDI.T_freeze(tps)) & (q_sno > q_min) & (δ_i > q_tol) & !snow.deposition_blocked
        wbf_rate = ifelse(wbf, sat.κ_il * _ratio_coefficient(snow.S, δ_i, q_tol), z)
        δ_eff = δ - Δt * wbf_rate * max(z, q_sl - q_si)
    else
        q_0, q_pool_0 = q_icl, q_sno
        δ, Γ_cm, Γ_rate = qᵥ - q_si, sat.Γᵢ, sat.Γᵢ_rate
        cloud = CMNonEq.relaxation_q_vap_to_q_icl(p.cloud_ice_formation, mp, tps, micro, thermo)
        S_p = snow.S
        sink_only = snow.deposition_blocked
        r_acnv, q_thr = _snow_sink(p.snow_autoconversion, mp, tps, micro, thermo, sd, q_min)
        S_accr = CM1.accretion(p.cloud_ice_snow_accretion, mp, tps, micro, thermo, sd)
        r_cloud_other = z
        wbf_rate = z
        δ_eff = δ
    end
    r_precip_same = _cloud_donor_rate(S_accr, q_0, q_min)
    # The parameterized cloud rate uses the fixed-density derivative. The
    # vapor balance evolves at fixed pressure and enthalpy (Γ_cm).
    c_c = _relaxation_coefficient(cloud.S, cloud.τ, Γ_rate, δ, q_tol)
    c_c = ifelse((q_0 <= z) & (δ <= z), z, c_c)
    c_p = _precipitation_coefficient(_ratio_coefficient(S_p, δ, q_tol), δ, Γ_cm, q_pool_0, Δt)
    c_p_dep = ifelse(sink_only, z, c_p)
    sch = _cloud_schur(
        q_0, Δq_in, δ, Γ_cm, q_0 + qᵥ, c_c, c_p, r_acnv, q_thr,
        r_precip_same + r_cloud_other, Δt, wbf_rate, δ_eff, q_min,
    )
    return (;
        sch.rate, sch.source, sch.rate_inactive, sch.source_inactive,
        r_acnv, q_thr, r_precip_same, r_cloud_other, c_p,
        q_0, δ_eff, Γ_cm, q_pool_0, wbf_rate, c_p_dep,
    )
end

"""
    has_cloud_conversion(v)

Whether the coefficients `v` of [`prepare_cloud_conversion`](@ref) describe any
conversion. Where this is `false`, the cloud source vanishes for either state
of the autoconversion candidate, and [`realize_cloud_conversion`](@ref)
returns zero increments.
"""
@inline has_cloud_conversion(v) =
    (v.rate > zero(v.rate)) | (v.source > zero(v.source)) | (v.c_p > zero(v.c_p))

"""
    realize_cloud_conversion(v, active, q_new, q_available, Δt)

Return `(; Δq_precip, Δq_freeze)` [kg/kg] for the solved nonnegative cloud
content `q_new`, using the coefficients `v` of [`prepare_cloud_conversion`](@ref)
and the same `Δt` [s]. `active` selects the candidate autoconversion sink.
`q_available` [kg/kg] is the water available to the solved cloud phase and
vapor before conversion (total water less precipitation and the other cloud
phase). It bounds deposition; the sink-only exchange of rain is independent
of it, so the liquid pass can pass zero. The precipitation increment is signed
(rain for liquid, snow for ice); freezing feeds the ice pass.
"""
@inline function realize_cloud_conversion(v, active, q_new, q_available, Δt)
    Δt = oftype(q_new, Δt)
    q_available = oftype(q_new, q_available)
    z = zero(q_new)
    r = ifelse(active, v.r_acnv, z)
    Δq_conv = Δt * (r * max(z, q_new - v.q_thr) + v.r_precip_same * q_new)
    Δq_freeze = Δt * v.r_cloud_other * q_new
    # Back-substitute into the same vapor balance as _cloud_schur. Transport
    # can increase the local deficit; cap only at the actual remaining pool.
    Δq_cloud = (q_new - v.q_0) + Δq_conv + Δq_freeze
    δ_next = (v.δ_eff - v.Γ_cm * Δq_cloud) / (one(q_new) + Δt * (v.Γ_cm * v.c_p + v.wbf_rate))
    q_vap = max(z, q_available - q_new - Δq_conv - Δq_freeze)
    Δq_exchange = Δt * ifelse(δ_next > z, v.c_p_dep, v.c_p) * δ_next
    Δq_precip = max(-v.q_pool_0, Δq_conv + min(q_vap, Δq_exchange))
    return (; Δq_precip, Δq_freeze)
end
