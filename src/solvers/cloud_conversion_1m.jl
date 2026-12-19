"""
    CloudConversionCoefficients{FT}

Named tuple returned by [`prepare_cloud_conversion`](@ref). Specific contents
are in kg/kg and rates in 1/s. The cloud source is `r_tot * (q_eq_eff - q)`.
`r_acnv` and `q_thr` describe the candidate autoconversion sink;
`r_precip_same` and `r_cloud_other` are rates of same-phase accretion and
freezing. `k_c` and `q_eq_c` are the relaxation rate and equilibrium after
eliminating vapor excess. `q_0` includes any incoming frozen cloud liquid.
`δ_eff` is the vapor excess adjusted for deposition on snow (`wbf_rate`),
`Γ_cm` the dimensionless isobaric latent-heat factor, and `q_pool_0` the
precipitation pool. `c_p` is the precipitation exchange rate per unit excess;
`c_p_dep` is its value for positive excess (zero for a sink-only process).
"""
const CloudConversionCoefficients{FT} = NamedTuple{
    (
        :r_tot, :q_eq_eff, :r_acnv, :q_thr,
        :r_precip_same, :r_cloud_other, :c_p,
        :k_c, :q_eq_c, :q_0, :δ_eff,
        :Γ_cm, :q_pool_0, :wbf_rate, :c_p_dep,
    ),
    NTuple{15, FT},
}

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

# Coefficients `(; r_tot, q_eq_eff, k_c, q_eq_c)` of the implicit cloud
# condensate source `r_tot * (q_eq_eff - q)` [1/s, kg/kg] that couples the
# relaxation toward saturation with the conversion sinks
# `r_acnv * (q - q_thr) + r_other * q` and the input `Δq_in` over `Δt`. Here
# `q_0` already includes `Δq_in` (so `Δq_in` is absent from the `δ⁺` balance),
# while `Δq_in / Δt` enters the RHS because the transport solve starts from the
# pre-freezing state `q_0 - Δq_in`. The vapor excess at the end of the step is
# eliminated (Schur complement) from its backward Euler balance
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
    r_s = r_acnv + r_other
    β = o + Δt * r_s
    k_c = c_c * Γ_cm / (o + Δt * (Γ_cm * c_p + wbf_rate))
    q_eq_raw = q_0 + δ_eff / Γ_cm
    q_eq_c = clamp(q_eq_raw, z, q_avail_max)
    r_wbf = ifelse(
        (wbf_rate > z) & (q_eq_raw < z) & (q_0 > q_min),
        min(c_c * Γ_cm - k_c, k_c * (-q_eq_raw) / max(q_0, q_min, floatmin(FT))),
        z,
    )
    r_tot = k_c * β + r_s + r_wbf
    b_rhs = k_c * (q_eq_c + Δt * r_acnv * q_thr) + Δq_in / Δt + r_acnv * q_thr
    q_eq_eff = ifelse(r_tot > z, b_rhs / max(r_tot, floatmin(FT)), q_0)
    return (; r_tot, q_eq_eff, k_c, q_eq_c)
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
The implicit source is `r_tot * (q_eq_eff - q_new)`, plus `Δq_in / Δt` when
`r_tot == 0`. The hard thresholds approximating the smooth Kessler1M and
NoSupersaturation laws start active. Where `q_new < q_thr`, remove the
candidate source `(1 + Δt * k_c) * r_acnv * (q_thr - q_new)` and solve again
until the active set is consistent. Other laws use frozen donor rates.
Pass the solved state to [`realize_cloud_conversion`](@ref).

This split owns vapor exchange with all four species, both autoconversions,
same-phase accretion and cloud liquid freezing. Leave melting, cross-phase
collisions and sedimentation to [`coupled_step`](@ref). A finite latent
heating cap requires the full coupled step in place of this split.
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
        sch.r_tot, sch.q_eq_eff, r_acnv, q_thr,
        r_precip_same, r_cloud_other, c_p,
        sch.k_c, sch.q_eq_c, q_0, δ_eff,
        Γ_cm, q_pool_0, wbf_rate, c_p_dep,
    )
end

"""
    realize_cloud_conversion(v, active, q_new, q_available, Δt)

Return `(; Δq_precip, Δq_freeze)` [kg/kg] for the solved nonnegative cloud
content `q_new`, using the coefficients `v` of [`prepare_cloud_conversion`](@ref)
and the same `Δt` [s]. `active` selects the candidate autoconversion sink.
`q_available` [kg/kg] is the water available to the solved cloud phase and
vapor before conversion (total water less precipitation and the other cloud
phase). Only ice uses it to bound deposition. The precipitation increment
is signed (rain for liquid, snow for ice); freezing feeds the ice pass.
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
