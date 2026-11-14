#####
##### Joint Γ-consistent relaxation of the vapor-driven phase changes
#####

"""
    _relaxation_coefficient(S, τ, Γ, δ, tol)

Coefficient `c` of a vapor ↔ cloud-condensate phase change written as `rate = c δ`, with `δ`
the vapor excess over the saturation of that phase: `c = 1/(τ Γ)`, the non-equilibrium
scheme's rate per unit excess when its pool is not limiting (`_joint_vapor_transfers` lowers it
to the scheme's pool-bounded rate for a phase that stays a sink over the substep), or `0` when
the process is disabled (`τ = Inf`) or its rate was zeroed by a switch or limiter
(`S = 0` at `|δ| > tol`).
"""
UT.@approx_ops @inline function _relaxation_coefficient(S, τ, Γ, δ, tol)
    FT = typeof(S)
    τ_c = clamp(τ, eps(FT), floatmax(FT))
    c = ifelse(τ < floatmax(FT), one(FT) / (τ_c * Γ), zero(FT))
    off = (S == zero(FT)) & (abs(δ) > tol)
    return ifelse(off, zero(FT), c)
end

"""
    _ratio_coefficient(S, δ, tol)

Coefficient `c = S/δ` of a precipitation vapor exchange (rain evaporation, snow deposition
or sublimation) whose 1-moment rate is linear in the vapor excess `δ`; `0` when the excess
vanishes (`|δ| ≤ tol`) or the rate was zeroed by a switch. The 1-moment rain rate is a sink
only (`conv_q_rai_to_q_vap` returns `min(0, ⋅)`).
"""
UT.@approx_ops @inline function _ratio_coefficient(S, δ, tol)
    FT = typeof(S)
    excess = abs(δ) > tol
    return ifelse(excess, max(S / ifelse(excess, δ, one(FT)), zero(FT)), zero(FT))
end

"""
    _averaged_excess(δ₀, A, invτ, Δt)

Time average over `Δt` of the exact solution of `dδ/dt = A - δ/τ` (Morrison &
Milbrandt 2015, eq. C5): `δ̄ = A τ + (δ₀ - A τ) φ(Δt/τ)` with the factor `φ` of
[`_relaxation_average_factor`](@ref), the same average as the single-process transfer of
[`_relaxation_transfer`](@ref) (which is this with `A = 0`). Reduces to `δ₀` when
`invτ = 1/τ = 0` (no active process).
"""
UT.@approx_ops @inline function _averaged_excess(δ₀, A, invτ, Δt)
    FT = typeof(δ₀)
    x = invτ * Δt                       # Δt/τ
    active = x > eps(FT)                # for x ≤ eps the average is δ₀ to round-off
    τ = Δt / max(x, eps(FT))
    return ifelse(active, A * τ + (δ₀ - A * τ) * _relaxation_average_factor(x), δ₀)
end

"""
    _joint_averaged_excesses(c_l, c_r, c_i, c_s, Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)

Substep-averaged vapor excesses over liquid and over ice saturation of the joint
relaxation (see `_joint_vapor_transfers`), written in the excess of the primary phase.
"""
@inline function _joint_averaged_excesses(c_l, c_r, c_i, c_s, Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)
    FT = typeof(δₗ)
    a = c_l + c_r
    b = c_i + c_s
    liquid_primary = Γₗ * a >= Γᵢ * b
    Γp = ifelse(liquid_primary, Γₗ, Γᵢ)
    κ = ifelse(liquid_primary, κ_il, κ_li)
    Cp = ifelse(liquid_primary, a, b)
    Cs = ifelse(liquid_primary, b, a)
    δp = ifelse(liquid_primary, δₗ, δᵢ)
    σ = ifelse(liquid_primary, one(FT), -one(FT))
    invτ = Γp * Cp + κ * Cs
    A = -σ * Δs * κ * Cs
    δ̄p = _averaged_excess(δp, A, invτ, Δt)
    δ̄s = δ̄p + σ * Δs
    return (ifelse(liquid_primary, δ̄p, δ̄s), ifelse(liquid_primary, δ̄s, δ̄p))
end

# Latent heats and heat capacity governing excess evolution under `constraint`.
@inline _excess_heating_params(::SubstepThermodynamics, tps, T, q_tot, q_liq, q_ice, Lᵥ, Lₛ, cₚ) = (Lᵥ, Lₛ, cₚ)
@inline function _excess_heating_params(
    constraint::ThermodynamicConstraint, tps, T, q_tot, q_liq, q_ice, Lᵥ, Lₛ, cₚ,
)
    (; L_vl, L_vi, c) = PhaseChangeHeating(constraint, tps, T, q_tot, q_liq, q_ice)
    return (L_vl, L_vi, c)
end

# Vapor-limiter Γ factors for the two phases: reference latent heats and dry-air `c_p` for
# `SubstepThermodynamics` (matching `_latent_heating`), and the constraint's own Γ factors otherwise.
@inline function _vapor_limiter_gammas(::SubstepThermodynamics, tps, dqsl_dT, dqsi_dT, Γₗ, Γᵢ)
    cp_d = TDI.TD.Parameters.cp_d(tps)
    return (
        CMNonEq.gamma_helper(TDI.TD.Parameters.LH_v0(tps), cp_d, dqsl_dT),
        CMNonEq.gamma_helper(TDI.TD.Parameters.LH_s0(tps), cp_d, dqsi_dT),
    )
end
@inline _vapor_limiter_gammas(::ThermodynamicConstraint, tps, dqsl_dT, dqsi_dT, Γₗ, Γᵢ) = (Γₗ, Γᵢ)

"""
    _saturation_state(tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo)
    _saturation_state(constraint, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo)

Vapor content (with the same expression as the rate functions, so that a rate of exactly zero
corresponds to a zero excess), saturations over liquid and ice, the latent-heat factors `Γ`
(own phase) and `κ` (other phase acting on this saturation), and the quantities of the vapor
check of `_linearized_implicit_step`: the lower saturation `q_smin`, its temperature derivative
`λ_min`, the corresponding `Γ_min`, and the round-off tolerance `q_tol` (one ulp of the larger
saturation content) for a vanishing excess. The saturation vapor pressures are those of the
thermodynamic state `thermo`, if it holds them (`p_sat_liq` and `p_sat_ice`).

`Γₗ_rate` and `Γᵢ_rate` are the factors in the rates of the non-equilibrium scheme, with `L(T)`,
the moist isobaric heat capacity and `dq_sat/dT` at fixed density: the rate of a cloud phase
change per unit excess is `1 / (τ Γ_rate)`.

The [`ThermodynamicConstraint`](@ref) `constraint` sets the factors of the evolution of the
excess. With [`SubstepThermodynamics`](@ref) (the form without `constraint`), `Γ` and `κ` are
those of the rates, and `Γ_min` uses the reference latent heat and the dry-air heat capacity of
the substep temperature update (`_latent_heating`), as the vapor limiter needs. With
[`FixedDensityEnergy`](@ref) and [`FixedPressureEnthalpy`](@ref), `Γ`, `κ` and `Γ_min` use the
latent heats and the heat capacity of the [`PhaseChangeHeating`](@ref) of the constraint and
its `dq_sat/dT`.
"""
@inline _saturation_state(tps::TDI.PS, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo) =
    _saturation_state(SubstepThermodynamics(), tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo)
@inline function _saturation_state(
    constraint::ThermodynamicConstraint, tps::TDI.PS, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo,
)
    FT = typeof(q_tot)
    q_liq = q_lcl + q_rai
    q_ice = q_icl + q_sno
    qᵥ = TDI.q_vap(q_tot, q_liq, q_ice)
    q_sl = TDI.p2q(tps, T, ρ, TDI.saturation_vapor_pressure_over_liquid(tps, thermo))
    q_si = TDI.p2q(tps, T, ρ, TDI.saturation_vapor_pressure_over_ice(tps, thermo))
    Lᵥ = TDI.Lᵥ(tps, T)
    Lₛ = TDI.Lₛ(tps, T)
    Rᵥ = TDI.Rᵥ(tps)
    cₚ = TDI.cpₘ(tps, q_tot, q_liq, q_ice)
    dqsl_dT_rate = CMNonEq.dqcld_dT(q_sl, Lᵥ, Rᵥ, T)
    dqsi_dT_rate = CMNonEq.dqcld_dT(q_si, Lₛ, Rᵥ, T)
    Γₗ_rate = CMNonEq.gamma_helper(Lᵥ, cₚ, dqsl_dT_rate)
    Γᵢ_rate = CMNonEq.gamma_helper(Lₛ, cₚ, dqsi_dT_rate)
    (L_vl, L_vi, c) = _excess_heating_params(constraint, tps, T, q_tot, q_liq, q_ice, Lᵥ, Lₛ, cₚ)
    dqsl_dT = _dq_sat_dT(constraint, q_sl, Lᵥ, Rᵥ, T)
    dqsi_dT = _dq_sat_dT(constraint, q_si, Lₛ, Rᵥ, T)
    Γₗ = CMNonEq.gamma_helper(L_vl, c, dqsl_dT)
    Γᵢ = CMNonEq.gamma_helper(L_vi, c, dqsi_dT)
    κ_il = CMNonEq.gamma_helper(L_vi, c, dqsl_dT)   # ice-phase latent heat acting on the liquid saturation
    κ_li = CMNonEq.gamma_helper(L_vl, c, dqsi_dT)   # liquid-phase latent heat acting on the ice saturation
    (Γₗ_min, Γᵢ_min) = _vapor_limiter_gammas(constraint, tps, dqsl_dT, dqsi_dT, Γₗ, Γᵢ)
    (q_smin, λ_min, Γ_min) = ifelse(q_si <= q_sl, (q_si, dqsi_dT, Γᵢ_min), (q_sl, dqsl_dT, Γₗ_min))
    # One ulp of the larger saturation content: excesses and source sums below it are indistinguishable from zero.
    q_tol = eps(FT) * max(q_sl, q_si)
    return (; qᵥ, q_sl, q_si, Γₗ, Γᵢ, κ_il, κ_li, Γₗ_rate, Γᵢ_rate, q_smin, λ_min, Γ_min, q_tol)
end

"""
    _joint_vapor_transfers(
        src, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, thermo = (; ρ, T),
        constraint = SubstepThermodynamics(), pool = (; q_lcl, q_icl, q_rai, q_sno),
    )

Transfers over the substep of the four vapor-driven phase changes (cloud liquid
condensation/evaporation, rain evaporation, cloud ice deposition/sublimation, snow
deposition/sublimation), treated as one relaxation of the shared vapor excess with the
latent-heat feedback of all of them (Morrison & Milbrandt 2015, Appendix C, eqs. C1-C7,
extended to snow and rain).

Each process has an instantaneous rate `c_k δ_k`, where `δ_k` is the excess over the
saturation of its phase and `c_k` its rate per unit excess (`_relaxation_coefficient`,
`_ratio_coefficient`). Written in the excess `δ_p` of the primary phase (the phase with the
larger excess-decay rate, so that the single-process limits are exact), with
`δ_s = δ_p + σ (q*_liq - q*_ice)` for the other phase,

    dδ_p/dt = A - δ_p/τ,   1/τ = Γ_p C_p + κ_sp C_s,   A = -σ (q*_liq - q*_ice) κ_sp C_s,

where `C_p`, `C_s` sum the coefficients of the processes of each phase,
`Γ_p = 1 + (L_p/c_p) dq*_p/dT`, and `κ_sp = 1 + (L_s/c_p) dq*_p/dT` is the effect of the
secondary phase's latent heat on the primary saturation. `A` is the Wegener-Bergeron-Findeisen
drive (liquid evaporating while ice deposits). `δ_p` is time-averaged exactly over the substep
(`_averaged_excess`) and the transfers are `Δq_k = c_k δ̄_k Δt`, with sinks clamped to their
pools `pool`: the species, or for a cell with a sedimentation inflow the mass of each species
that the step can remove. For a phase that is a sink at the start of the substep and on
average, the coefficient is lowered to the scheme's pool-bounded rate per unit excess,
`min(c_k, S_k/δ_k)`, and the averages are evaluated again, so a thin cloud in dry air
evaporates at the scheme's rate `S_k` for `Δt ≪ τ` instead of at `|δ_k|/(τ Γ)`. Where the
cloud ice or snow term is `sink_only`, its coefficient is set to zero when the averaged excess
over ice is positive, so it only sublimates. Where the timescales of deposition and of
sublimation of cloud ice differ (`τ_reverse` of its [`VaporRelaxation`](@ref)) and the averaged
excess over ice has the other sign than the initial one, the coefficient is that of the
direction of the averaged excess. The saturation difference and the `Γ`, `κ` factors are held
at their start-of-substep values (as in MM15); as in P3, pools are not tracked within the
substep: the implicit solve shares each pool among its sinks and a Γ-consistent vapor check on
the solved state (`_linearized_implicit_step`) removes any deposition that an exhausted pool
could not feed.

Returns the transfers `(; Δq_lcl, Δq_rai, Δq_icl, Δq_sno)` [kg/kg over the substep,
positive = vapor → condensate], the largest decays `(; D_lcl, D_rai, D_icl, D_sno)` [1/s] of
the sinks in the exponential step ([`JointVaporTransfer`](@ref)), and, for the vapor check, the
lower saturation
`q_smin = min(q*_liq, q*_ice)`, its temperature derivative `λ_min`, the corresponding
`Γ_min`, and the round-off tolerance `q_tol` used for the excesses.
"""
UT.@approx_ops @inline function _joint_vapor_transfers(
    src, tps::TDI.PS, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, thermo = (; ρ, T),
    constraint = SubstepThermodynamics(), pool = (; q_lcl, q_icl, q_rai, q_sno),
)
    (; qᵥ, q_sl, q_si, Γₗ, Γᵢ, κ_il, κ_li, Γₗ_rate, Γᵢ_rate, q_smin, λ_min, Γ_min, q_tol) =
        _saturation_state(constraint, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo)
    δₗ = qᵥ - q_sl
    δᵢ = qᵥ - q_si
    Δs = q_sl - q_si
    S_l = src.S_phase_change_vap_lcl.S
    S_i = src.S_phase_change_vap_icl.S
    S_r = src.S_phase_change_vap_rai.S
    S_s = src.S_phase_change_vap_sno.S
    c_l = _relaxation_coefficient(S_l, src.S_phase_change_vap_lcl.τ, Γₗ_rate, δₗ, q_tol)
    c_i = _relaxation_coefficient(S_i, src.S_phase_change_vap_icl.τ, Γᵢ_rate, δᵢ, q_tol)
    c_r = _ratio_coefficient(S_r, δₗ, q_tol)
    c_s = _ratio_coefficient(S_s, δᵢ, q_tol)
    (δ̄ₗ, δ̄ᵢ) = _joint_averaged_excesses(c_l, c_r, c_i, c_s, Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)
    # pool-bounded evaporation and sublimation: when the scheme bounds the rate by the pool (S = -q/τ
    # instead of δ/(τΓ)), a phase that is a sink at the start of the substep and on average keeps the
    # scheme's rate per unit excess, min(c, S/δ), and the averages are evaluated again; a phase whose
    # averaged excess turns positive (pool exhausted, deposition starting) is not bounded
    FT = typeof(δₗ)
    sink_l = (δₗ < -q_tol) & (δ̄ₗ < zero(FT))
    sink_i = (δᵢ < -q_tol) & (δ̄ᵢ < zero(FT))
    c_bounded_l = max(S_l / min(δₗ, -q_tol), zero(FT))
    c_bounded_i = max(S_i / min(δᵢ, -q_tol), zero(FT))
    # Where the scheme does not bound the rate by the pool, `S/δ = c` to rounding. The relative margin `√eps`
    # keeps such a sink, and a `ForwardDiff.Dual` that compares its partials at equal values, out of the bound.
    margin = one(FT) - sqrt(eps(FT))
    bounded_l = sink_l & (c_bounded_l < margin * c_l)
    bounded_i = sink_i & (c_bounded_i < margin * c_i)
    c_l = ifelse(sink_l, min(c_l, c_bounded_l), c_l)
    c_i = ifelse(sink_i, min(c_i, c_bounded_i), c_i)
    # A cloud ice relaxation whose averaged excess has the other sign than its initial excess takes the timescale
    # of the other direction: where cloud liquid evaporates into air that is subsaturated over ice, the vapor ends
    # above ice saturation, and the ice grows with its deposition timescale.
    ice = src.S_phase_change_vap_icl
    changes_sign_i = ((δᵢ < zero(FT)) & (δ̄ᵢ > zero(FT))) | ((δᵢ > zero(FT)) & (δ̄ᵢ < zero(FT)))
    reverses_i = changes_sign_i & (c_i > zero(FT)) & (ice.τ_reverse != ice.τ)
    c_i = ifelse(reverses_i, _relaxation_coefficient(one(FT), ice.τ_reverse, Γᵢ_rate, δ̄ᵢ, q_tol), c_i)
    c_i = ifelse(src.S_phase_change_vap_icl.sink_only & (δ̄ᵢ > zero(FT)), zero(FT), c_i)
    c_s = ifelse(src.S_phase_change_vap_sno.sink_only & (δ̄ᵢ > zero(FT)), zero(FT), c_s)
    (δ̄ₗ, δ̄ᵢ) = _joint_averaged_excesses(c_l, c_r, c_i, c_s, Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)
    Δq_lcl = max(c_l * δ̄ₗ * Δt, -pool.q_lcl)
    Δq_rai = max(c_r * δ̄ₗ * Δt, -pool.q_rai)
    Δq_icl = max(c_i * δ̄ᵢ * Δt, -pool.q_icl)
    Δq_sno = max(c_s * δ̄ᵢ * Δt, -pool.q_sno)
    # Largest decays of the sinks in the exponential step, from their rates per unit mass at `q_lcl`, `q_icl`,
    # `q_rai` and `q_sno`. The pool-bounded rate `S = -q/τ` held at `S δ̄/δ` is the decay `(δ̄/δ)/τ`; a cloud sink
    # that the scheme does not bound by the pool has none. The rates of rain and snow fall more slowly than their
    # mass. The decay matched to their transfer exceeds the rate per unit mass by up to 16% in a cell of a steady
    # rain shaft (steps of up to 40 times the residence time), and it depends on `q_min` where the transfer is the
    # whole pool: 5/4 of the rate per unit mass bounds it.
    q_min = TDI.TD.Parameters.q_min(tps)
    D_lcl = ifelse(bounded_l, max(-c_l * δ̄ₗ, zero(FT)) / max(q_lcl, q_min), zero(FT))
    D_icl = ifelse(bounded_i, max(-c_i * δ̄ᵢ, zero(FT)) / max(q_icl, q_min), zero(FT))
    D_rai = FT(5 / 4) * max(-c_r * δ̄ₗ, zero(FT)) / max(q_rai, q_min)
    D_sno = FT(5 / 4) * max(-c_s * δ̄ᵢ, zero(FT)) / max(q_sno, q_min)
    return (; Δq_lcl, Δq_rai, Δq_icl, Δq_sno, D_lcl, D_rai, D_icl, D_sno, q_smin, λ_min, Γ_min, q_tol)
end
