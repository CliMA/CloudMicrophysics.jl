#####
##### Joint Γ-consistent relaxation of the vapor-driven phase changes
#####

"""
    _relaxation_coefficient(S, τ, Γ, δ, tol)

Return the coefficient `c` [1/s] of a cloud phase change with the rate `c δ`.

- Disabled process (`τ = Inf`): `0`.
- Formation that the scheme blocks (`S = 0` at `δ > tol`): `0`.
- Otherwise: `1/(τ Γ)`, also without condensate in subsaturated air (`S = 0` at `δ < -tol`),
  because the condensate can form later in the step.

`S` is the rate of the scheme [kg/kg/s], `τ` its relaxation timescale [s] and `Γ` its latent-heat factor.
`δ` is the vapor excess over the saturation of the phase [kg/kg], which counts as zero where `|δ| ≤ tol`.
The coefficient does not include the limit of the rate by the content (`_coefficient_limited_by_content`).
"""
@inline function _relaxation_coefficient(S, τ, Γ, δ, tol)
    FT = typeof(S)
    τ_c = clamp(τ, eps(FT), floatmax(FT))
    c = ifelse(τ < floatmax(FT), one(FT) / (τ_c * Γ), zero(FT))
    blocked = (S == zero(FT)) & (δ > tol)
    return ifelse(blocked, zero(FT), c)
end

"""
    _ratio_coefficient(S, δ, tol)

Coefficient `c = S/δ` of a precipitation vapor exchange (rain evaporation, snow deposition
or sublimation) whose rate is linear in the vapor excess `δ`; `0` when the excess
vanishes (`|δ| ≤ tol`) or the rate was zeroed by a switch. The 1-moment rain rate is a sink
only (`conv_q_rai_to_q_vap` returns `min(0, ⋅)`).
"""
@inline function _ratio_coefficient(S, δ, tol)
    FT = typeof(S)
    excess = abs(δ) > tol
    return ifelse(excess, max(S / ifelse(excess, δ, one(FT)), zero(FT)), zero(FT))
end

# Coefficient of a cloud phase change: `S/δ` in subsaturated air, and `c` otherwise.
# `S/δ` is less than `c` where the content limits the rate.
@inline _coefficient_limited_by_content(c, S, δ, tol) = ifelse(δ < -tol, min(c, _ratio_coefficient(S, δ, tol)), c)

# Coefficient of cloud ice at the averaged excess `δ̄ᵢ`, given its coefficient `c` at the initial excess `δᵢ`.
# Where the two excesses have opposite signs, the cloud ice takes the timescale of the other direction:
# where cloud liquid evaporates into air that is subsaturated over ice, the vapor ends above ice saturation,
# and the ice grows with its deposition timescale.
# A coefficient of zero stays zero.
@inline function _coefficient_in_direction(c, ice::VaporRelaxation, Γ, δᵢ, δ̄ᵢ, tol)
    changes_sign = ((δᵢ < 0) & (δ̄ᵢ > 0)) | ((δᵢ > 0) & (δ̄ᵢ < 0))
    reverses = changes_sign & (c > 0) & (ice.τ_reverse != ice.τ)
    return ifelse(reverses, _relaxation_coefficient(one(c), ice.τ_reverse, Γ, δ̄ᵢ, tol), c)
end

"""
    _averaged_excess(δ₀, A, x, φ, Δt)

Return the average over the step of the solution of `dδ/dt = A - δ/τ` (Morrison & Milbrandt 2015, eq. C5),

    A τ + (δ₀ - A τ) φ,    φ = φ₁(-x),    x = Δt/τ,

which is `δ₀` if no process is active (`x = 0`).
"""
@inline function _averaged_excess(δ₀, A, x, φ, Δt)
    FT = typeof(δ₀)
    is_active = x > eps(FT)  # below, the average is δ₀ to rounding
    τ = Δt / max(x, eps(FT))
    return ifelse(is_active, A * τ + (δ₀ - A * τ) * φ, δ₀)
end

# Cloud liquid or cloud ice whose mass `q` [kg/kg] decays as `q exp(-x t/Δt)` over the step, with `φ = φ₁(-x)`
@inline _decaying_cloud(q, x) = (; q, x, φ = EI.phi1_neg(x))
# Mass that a decaying cloud loses to the vapor over the step [kg/kg]: `q (1 - exp(-x)) = q x φ₁(-x)`
@inline _mass_lost_to_vapor((; q, x, φ)) = q * x * φ
# The decaying cloud if `condition` is true, and one without mass otherwise
@inline _keep_if(condition, (; q, x, φ)) = (; q = ifelse(condition, q, zero(q)), x, φ)

"""
    _averaged_vapor_from(cloud, x, φ)

Return the vapor `v` [kg/kg] that a decaying cloud (`_decaying_cloud`) adds to the air, averaged over the step.

The cloud has the mass `q` and the decay `x_cloud` over the step.
The other phase changes remove its vapor with the decay `x` over the step, at which `φ = φ₁(-x)`:

    dv/ds = q x_cloud exp(-x_cloud s) - x v,    v(0) = 0,    s = t/Δt.

The average of `v` is a divided difference of `φ₁` ([`ExponentialIntegrators.dd_phi1_neg`](@ref)):

    q x_cloud (φ₁(-x_cloud) - φ₁(-x)) / (x - x_cloud).

It is zero without a decaying cloud (`nothing`).
"""
@inline _averaged_vapor_from(::Nothing, x, φ) = zero(x)
@inline _averaged_vapor_from(cloud, x, φ) = cloud.q * cloud.x * EI.dd_phi1_neg(cloud.x, x, cloud.φ, φ)

"""
    _joint_averaged_excesses(
        c_l, c_r, c_i, c_s, Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt,
        decaying_cloud_l = nothing, decaying_cloud_i = nothing,
    )

Return the vapor excesses over liquid and over ice saturation, averaged over the step.

The excess `δp` over the primary phase, which is the phase with the larger `Γ c`, follows

    dδp/dt = A - δp/τ + sources,    1/τ = Γp Cp + κ Cs,    A = -σ Δs κ Cs.

- `Cp`, `Cs`: summed coefficients `c` [1/s] of the primary phase and of the other phase.
- `Γp`, `κ`: factors of the latent heat of the primary phase and of the other phase,
  both for the saturation over the primary phase.
- `Δs`: saturation over liquid minus saturation over ice [kg/kg].
- `σ`: 1 if liquid is the primary phase, and -1 if ice is. The excess over the other phase is `δp + σ Δs`.
- sources: vapor from the decaying cloud liquid and cloud ice, `Γp` or `κ` times `q x_cloud exp(-x_cloud t/Δt) / Δt`.
  They add `Γp` or `κ` times `_averaged_vapor_from` to the average.

With this choice of the primary phase, the average is exact if only one phase exchanges vapor.
Cloud ice that decays alone is an exception, because all coefficients are then zero and liquid is the primary phase.
"""
@inline function _joint_averaged_excesses(
    c_l, c_r, c_i, c_s, Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt,
    decaying_cloud_l = nothing, decaying_cloud_i = nothing,
)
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
    A = -σ * Δs * κ * Cs
    x = (Γp * Cp + κ * Cs) * Δt  # Δt/τ
    φ = EI.phi1_neg(x)
    δ̄p =
        _averaged_excess(δp, A, x, φ, Δt) +
        ifelse(liquid_primary, Γₗ, κ_li) * _averaged_vapor_from(decaying_cloud_l, x, φ) +
        ifelse(liquid_primary, κ_il, Γᵢ) * _averaged_vapor_from(decaying_cloud_i, x, φ)
    δ̄s = δ̄p + σ * Δs
    return (ifelse(liquid_primary, δ̄p, δ̄s), ifelse(liquid_primary, δ̄s, δ̄p))
end

"""
    _saturation_state(constraint, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, thermo)

Vapor content (with the same expression as the rate functions, so that a rate of exactly zero
corresponds to a zero excess), saturations over liquid and ice, the latent-heat factors `Γ`
(own phase) and `κ` (other phase acting on this saturation), and the quantities of the vapor
limiter (`_vapor_limiter_α`): the lower saturation `q_smin`, its temperature derivative
`λ_min`, the corresponding `Γ_min`, and the round-off tolerance `q_tol` (one ulp of the larger
saturation content) for a vanishing excess. The saturation vapor pressures are those of the
thermodynamic state `thermo`, if it holds them (`p_sat_liq` and `p_sat_ice`).

`Γₗ_rate` and `Γᵢ_rate` are the factors in the rates of the non-equilibrium scheme, with `L(T)`,
the moist isobaric heat capacity and `dq_sat/dT` at fixed density: the rate of a cloud phase
change per unit excess is `1 / (τ Γ_rate)`.

The [`ThermodynamicConstraint`](@ref) `constraint` sets the factors of the evolution of the
excess: `Γ`, `κ` and `Γ_min` use the latent heats and the heat capacity of the
[`PhaseChangeHeating`](@ref) of the constraint and its `dq_sat/dT`.
"""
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
    (; L_vl, L_vi, c) = PhaseChangeHeating(constraint, tps, T, q_tot, q_liq, q_ice)
    dqsl_dT = _dq_sat_dT(constraint, q_sl, Lᵥ, Rᵥ, T)
    dqsi_dT = _dq_sat_dT(constraint, q_si, Lₛ, Rᵥ, T)
    Γₗ = CMNonEq.gamma_helper(L_vl, c, dqsl_dT)
    Γᵢ = CMNonEq.gamma_helper(L_vi, c, dqsi_dT)
    κ_il = CMNonEq.gamma_helper(L_vi, c, dqsl_dT)   # ice-phase latent heat acting on the liquid saturation
    κ_li = CMNonEq.gamma_helper(L_vl, c, dqsi_dT)   # liquid-phase latent heat acting on the ice saturation
    (q_smin, λ_min, Γ_min) = ifelse(q_si <= q_sl, (q_si, dqsi_dT, Γᵢ), (q_sl, dqsl_dT, Γₗ))
    # One ulp of the larger saturation content: excesses and source sums below it are indistinguishable from zero.
    q_tol = eps(FT) * max(q_sl, q_si)
    return (; qᵥ, q_sl, q_si, Γₗ, Γᵢ, κ_il, κ_li, Γₗ_rate, Γᵢ_rate, q_smin, λ_min, Γ_min, q_tol)
end

"""
    _joint_vapor_transfers(
        src, constraint, tps, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, thermo, pool;
        max_decay_ratio = 5 // 4,
    )

Return the transfers between the vapor and the four condensate species over the step.

The transfer of the species `k` is

    Δq_k = max(c_k δ̄_k Δt, -pool_k).

- `c_k`: rate per unit excess [1/s] (`_relaxation_coefficient`, `_ratio_coefficient`).
- `δ̄_k`: vapor excess over the saturation of the phase of `k`, averaged over the step [kg/kg],
  with the latent heat of all four phase changes (`_joint_averaged_excesses`).
- `pool_k`: mass of the species that the step can remove, which includes the inflow [kg/kg].

If the content `q` of a cloud limits its rate at the start, `S = -q/τ`, the smaller of two losses applies:

- Decay: `pool (1 - exp(-x))` with `x = |S| Δt / pool`, which is `Δt/τ` without sedimentation.
  The lost mass is a source of vapor for the other species.
- Relaxation: `(S/δ) |δ̄| Δt`, with the excess `δ` at the start.

Further cases:

- `δ̄ > 0`: cloud liquid or cloud ice gains `c δ̄ Δt` with `c = 1/(τ Γ)`, also where it has no mass at the start.
  A decaying cloud still has the loss above.
- `δ` and `δ̄` of opposite sign: cloud ice takes the timescale `τ_reverse` of its [`VaporRelaxation`](@ref).
  Cloud ice with the timescale of sublimation does not gain mass.
- `δ̄ > 0` and `sink_only`: cloud ice or snow gains nothing. The flag of cloud liquid and rain is not read.
- The two species of a phase together gain at most the initial excess and the mass that the other phase loses:
  `Γₗ Δq_liq ≤ max(δₗ, 0) + κ_il max(-Δq_ice, 0)`, and likewise for ice.

`q_lcl`, `q_icl`, `q_rai` and `q_sno` are the contents at which the rates `src` are evaluated [kg/kg].
The equations are in [Joint relaxation of the vapor-driven phase changes](@ref).

# Returns
- `Δq_lcl`, `Δq_rai`, `Δq_icl`, `Δq_sno`: transfers [kg/kg], positive from the vapor to the species.
- `D_max_lcl`, `D_max_rai`, `D_max_icl`, `D_max_sno`: largest decay rates by the loss to the vapor [1/s]
  ([`JointVaporTransfer`](@ref)), `1/τ` for cloud liquid and cloud ice,
  and `max_decay_ratio` times the rate per unit mass for rain and snow.
- `q_smin`, `λ_min`, `Γ_min`, `q_tol`: quantities of the vapor limiter (`_saturation_state`).
"""
@inline function _joint_vapor_transfers(
    src, constraint::ThermodynamicConstraint, tps::TDI.PS, ρ, T, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt, thermo, pool;
    max_decay_ratio = 5 // 4,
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
    FT = typeof(δₗ)
    # Largest decay rates 1/τ of cloud liquid and cloud ice in the exponential step.
    # `_bounded_decay` and the second pass of `_cell_pass_2m` assume that a cloud with the rate -q/τ decays at 1/τ.
    (D_max_lcl, D_max_icl) = (c_l * Γₗ_rate, c_i * Γᵢ_rate)
    # The content q of a cloud limits its loss at the start of the step where S = -q/τ, so that S/δ < c.
    # Elsewhere, S/δ equals c to rounding, and the relative margin √eps keeps `limited_at_start` false.
    margin = 1 - sqrt(eps(FT))
    c_limited_l = _coefficient_limited_by_content(c_l, S_l, δₗ, q_tol)
    c_limited_i = _coefficient_limited_by_content(c_i, S_i, δᵢ, q_tol)
    limited_at_start_l = c_limited_l < margin * c_l
    limited_at_start_i = c_limited_i < margin * c_i
    # A cloud whose content limits its loss at the start decays as q exp(-t/τ)
    # if this loss is smaller than that of a relaxation with the coefficient S/δ.
    decaying_cloud_l = _decaying_cloud(pool.q_lcl, _ratio_to_content(max(-S_l, 0), pool.q_lcl) * Δt)
    decaying_cloud_i = _decaying_cloud(pool.q_icl, _ratio_to_content(max(-S_i, 0), pool.q_icl) * Δt)
    decays(limited_at_start, c_limited, δ̄, cloud) =
        limited_at_start & (_mass_lost_to_vapor(cloud) <= -c_limited * δ̄ * Δt)
    common_args = (Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, Δs, Δt)  # the same in each evaluation of the averages
    (δ̄ₗ, δ̄ᵢ) = _joint_averaged_excesses(c_limited_l, c_r, c_limited_i, c_s, common_args...)
    decays_l = decays(limited_at_start_l, c_limited_l, δ̄ₗ, decaying_cloud_l)
    decays_i = decays(limited_at_start_i, c_limited_i, δ̄ᵢ, decaying_cloud_i)
    # A decaying cloud supplies less vapor than one that relaxes, which leaves a larger deficit for the other cloud.
    # The decay can then be the smaller loss of the other cloud as well. No cloud changes back.
    ice = src.S_phase_change_vap_icl
    c_second_l = ifelse(decays_l, zero(FT), c_limited_l)
    c_second_i = ifelse(decays_i, zero(FT), c_limited_i)
    c_second_i = _coefficient_in_direction(c_second_i, ice, Γᵢ_rate, δᵢ, δ̄ᵢ, q_tol)
    has_two_timescales = ice.τ_reverse != ice.τ
    deposits_i = has_two_timescales & (δᵢ < 0) & (δ̄ᵢ > 0)
    (δ̄ₗ, δ̄ᵢ) = _joint_averaged_excesses(
        c_second_l, c_r, c_second_i, c_s,
        common_args..., _keep_if(decays_l, decaying_cloud_l), _keep_if(decays_i, decaying_cloud_i),
    )
    decays_l |= decays(limited_at_start_l, c_limited_l, δ̄ₗ, decaying_cloud_l)
    # Cloud ice does not decay where the first averages bring the vapor above ice saturation.
    # With its deposition timescale, the second averages include little of its vapor and do not show this.
    decays_i |= decays(limited_at_start_i, c_limited_i, δ̄ᵢ, decaying_cloud_i) & !deposits_i
    decaying_cloud_l = _keep_if(decays_l, decaying_cloud_l)
    decaying_cloud_i = _keep_if(decays_i, decaying_cloud_i)
    # Where the averaged excess is positive, condensate forms with the full coefficient, also where the cloud decays.
    c_l = ifelse(limited_at_start_l & (δ̄ₗ <= 0), ifelse(decays_l, zero(FT), c_limited_l), c_l)
    c_i = ifelse(limited_at_start_i & (δ̄ᵢ <= 0), ifelse(decays_i, zero(FT), c_limited_i), c_i)
    c_i = _coefficient_in_direction(c_i, ice, Γᵢ_rate, δᵢ, δ̄ᵢ, q_tol)
    c_i = ifelse(ice.sink_only & (δ̄ᵢ > zero(FT)), zero(FT), c_i)
    c_s = ifelse(src.S_phase_change_vap_sno.sink_only & (δ̄ᵢ > zero(FT)), zero(FT), c_s)
    sublimates_i = has_two_timescales & (δᵢ < 0) & (δ̄ᵢ <= 0)
    (δ̄ₗ, δ̄ᵢ) = _joint_averaged_excesses(c_l, c_r, c_i, c_s, common_args..., decaying_cloud_l, decaying_cloud_i)
    c_i = ifelse(sublimates_i & (δ̄ᵢ > 0), zero(FT), c_i)  # no gain with the timescale of sublimation
    Δq_lcl = max(c_l * δ̄ₗ * Δt - _mass_lost_to_vapor(decaying_cloud_l), -pool.q_lcl)
    Δq_rai = max(c_r * δ̄ₗ * Δt, -pool.q_rai)
    Δq_icl = max(c_i * δ̄ᵢ * Δt - _mass_lost_to_vapor(decaying_cloud_i), -pool.q_icl)
    Δq_sno = max(c_s * δ̄ᵢ * Δt, -pool.q_sno)
    # Liquid gains at most the excess at the start and the mass that ice loses, with the latent heat of both:
    # Γₗ Δq_liq ≤ max(δₗ, 0) + κ_il max(-Δq_ice, 0), and likewise for ice.
    Δq_liq, Δq_ice = Δq_lcl + Δq_rai, Δq_icl + Δq_sno
    f_gain_liq = _bounded_fraction(Γₗ * Δq_liq, max(δₗ, 0) + κ_il * max(-Δq_ice, 0))
    f_gain_ice = _bounded_fraction(Γᵢ * Δq_ice, max(δᵢ, 0) + κ_li * max(-Δq_liq, 0))
    Δq_lcl, Δq_rai = f_gain_liq * Δq_lcl, f_gain_liq * Δq_rai
    Δq_icl, Δq_sno = f_gain_ice * Δq_icl, f_gain_ice * Δq_sno
    # Largest decay rates of rain and snow: `max_decay_ratio` times their rates per unit mass.
    # A ratio above 1 allows for the 1-moment rates, which fall more slowly than the mass.
    D_max_rai = _ratio_to_content(FT(max_decay_ratio) * max(-c_r * δ̄ₗ, 0), q_rai)
    D_max_sno = _ratio_to_content(FT(max_decay_ratio) * max(-c_s * δ̄ᵢ, 0), q_sno)
    return (;
        Δq_lcl, Δq_rai, Δq_icl, Δq_sno, D_max_lcl, D_max_rai, D_max_icl, D_max_sno, q_smin, λ_min, Γ_min, q_tol,
    )
end
