# --- 2-Moment Warm-Rain Microphysics ---

"""
    _warm_rain_rates_2m(warm_rain, tps, T, q_tot, q_lcl, q_rai, ρ, n_lcl, n_rai)

The rates of the 2-moment warm rain processes at a state:

- `∂ₜq_lcl_cond`, `τ_cond`: condensation or evaporation of cloud liquid, the relaxation toward
  saturation over liquid [kg/kg/s], and its timescale [s]. The number of cloud droplets does
  not change with it.
- `evap`: rain evaporation (`Microphysics2M.rain_evaporation`).
- `acnv`, `accr`: autoconversion and accretion (`Microphysics2M.autoconversion`,
  `Microphysics2M.accretion`).
- `∂ₜN_lcl_sc`, `∂ₜN_rai_sc`, `∂ₜN_rai_br`: self-collection of cloud liquid and of rain, and
  rain breakup [1/m³/s].
"""
@inline function _warm_rain_rates_2m(warm_rain, tps, T, q_tot, q_lcl, q_rai, ρ, n_lcl, n_rai)
    sb = warm_rain.seifert_beheng
    aps = warm_rain.air_properties
    τ_cond = warm_rain.condevap.τ_relax

    # Number densities for the `Microphysics2M` functions
    N_lcl = ρ * n_lcl
    N_rai = ρ * n_rai

    z = zero(q_lcl)
    micro_mock = (; q_tot, q_lcl, q_icl = z, q_rai, q_sno = z)
    thermo_mock = (; ρ, T)
    ∂ₜq_lcl_cond = CMNonEq.conv_q_vap_to_q_lcl(warm_rain.condevap, tps, micro_mock, thermo_mock)
    evap = CM2.rain_evaporation(sb, aps, tps, q_tot, q_lcl, z, q_rai, z, ρ, N_rai, T)
    acnv = CM2.autoconversion(sb.acnv, sb.pdf_c, q_lcl, q_rai, ρ, N_lcl)
    ∂ₜN_lcl_sc = CM2.cloud_liquid_self_collection(sb.acnv, sb.pdf_c, q_lcl, ρ, N_lcl, acnv.dN_lcl_dt)
    accr = CM2.accretion(sb, q_lcl, q_rai, ρ, N_lcl)
    ∂ₜN_rai_sc = CM2.rain_self_collection(sb.pdf_r, sb.self, q_rai, ρ, N_rai)
    ∂ₜN_rai_br = CM2.rain_breakup(sb.pdf_r, sb.brek, q_rai, ρ, N_rai, ∂ₜN_rai_sc)
    return (; ∂ₜq_lcl_cond, τ_cond, evap, acnv, ∂ₜN_lcl_sc, accr, ∂ₜN_rai_sc, ∂ₜN_rai_br)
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
    jv = _joint_vapor_transfers(vapor, constraint, tps, ρ, T, q_tot_rate, q_rate..., Δt, (; ρ, T), pool)
    return (;
        cond = JointVaporTransfer(:q_lcl, jv.Δq_lcl, jv.D_lcl),
        acnv = Transfer(:q_lcl => :q_rai, r.acnv.dq_rai_dt),
        accr = Transfer(:q_lcl => :q_rai, r.accr.dq_rai_dt),
        evap = JointVaporTransfer(:q_rai, jv.Δq_rai, jv.D_rai),
    )
end

# Cloud-droplet number sink [1/kg/s] and rain-drop number source [1/kg/s] (with autoconversion
# scaled to `realized_acnv_rate` [kg/kg/s]).
@inline _warm_rain_lcl_number_sink(r, ρ) = -(r.acnv.dN_lcl_dt + r.∂ₜN_lcl_sc + r.accr.dN_lcl_dt) / ρ
@inline function _warm_rain_rai_number_source(r, ρ, realized_acnv_rate)
    FT = typeof(ρ)
    realized_acnv =
        ifelse(r.acnv.dq_rai_dt > zero(FT), realized_acnv_rate / max(r.acnv.dq_rai_dt, floatmin(FT)), zero(FT))
    return (realized_acnv * r.acnv.dN_rai_dt + max(r.∂ₜN_rai_sc, zero(FT)) + max(r.∂ₜN_rai_br, zero(FT))) / ρ
end

# number `n` after the relaxation toward the limits of the mean particle mass `q / n` over a step of width
# `Δt`: the solution of `dn/dt = (n_target - n) / τ` (`Microphysics2M.number_tendency_from_mass_limits`)
@inline function _relax_to_mass_limits((; x_min, x_max, τ), q, n, Δt)
    FT = typeof(n)
    n_target = ifelse(q < UT.ϵ_numerics(FT), zero(FT), clamp(n, q / x_max, q / x_min))
    return n_target + (n - n_target) * exp(-Δt / τ)
end

"""
    WarmRain2M{FT} <: StaticArrays.FieldVector{4, FT}

Cloud liquid and rain of the 2-moment warm rain scheme: the specific masses `q_lcl` and
`q_rai` [kg/kg] and the specific numbers `n_lcl` and `n_rai` [1/kg], in the order `q_lcl`,
`n_lcl`, `q_rai`, `n_rai`. The state is indexed by position or by field name, for example
`x[:n_rai]`. [`coupled_step`](@ref) with [`Microphysics2Moment`](@ref) takes the species,
their sedimentation inflow rates and their sedimentation decay rates in this form.

!!! warning "Experimental"
    `WarmRain2M` and `coupled_step(::Microphysics2Moment, ...)` cover warm rain only. Their
    interface and numerics will change, without deprecation, when extended to P3 ice.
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
    coupled_step(::Microphysics2Moment, constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt, passes = 1)

Advance cloud liquid and rain of the 2-moment warm rain scheme in one grid cell over a step of
width `Δt` with the microphysics and the sedimentation through the cell acting together, and
return their end state, the masses and numbers that leave the cell, the temperature change of
the phase changes, and the realized mass process rates.
The step is the 2-moment form of [`coupled_step`](@ref) with [`Microphysics1Moment`](@ref).

!!! warning "Experimental"
    `WarmRain2M` and `coupled_step(::Microphysics2Moment, ...)` cover warm rain only. Their
    interface and numerics will change, without deprecation, when extended to P3 ice.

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
- Masses: the rates become the terms of a donor-based linearization, which is integrated
  analytically in time with the inflow and the decay of the sedimentation
  (`_exponential_cell_solve`). The relaxation of cloud liquid toward saturation and rain
  evaporation relax the vapor excess together (`_joint_vapor_transfers`), with the latent-heat
  feedback of `constraint`. The mass that a species loses to the vapor is bounded by the pool
  `q + S_in Δt`, and the condensate gains at most the vapor of the start of the step.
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
  `D_sed x_mean Δt` with the mean over the step [kg/kg, 1/kg]. The masses and numbers change
  by `x_new - x = S_in Δt - x_out` plus the change by the microphysics, and the vapor
  changes by minus the sum of the mass changes of the latter.
- `ΔT`: temperature change of the cell by the phase changes of the step [K].
- `rates`: realized post-limiter mean rates of the mass processes over the step [kg/kg/s]:
  `cond`, the condensation on cloud liquid (negative for evaporation); `acnv` and `accr`,
  autoconversion and accretion from cloud liquid to rain; and `evap`, the change of the rain
  by evaporation (negative).
- `limiters`: `NamedTuple` `(; f_lim)` of the factor of the phase changes
  (`_exponential_cell_solve`) [-].
"""
@inline function coupled_step(
    ::Microphysics2Moment, constraint::ThermodynamicConstraint, mp::CMP.Microphysics2MParams, tps, ρ, T, q_tot,
    x::WarmRain2M, S_in, D_sed, Δt, passes::Integer = 1,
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

# `coupled_step` for 2-moment warm rain with non-negative masses, numbers, inflows and decays of one number type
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
    (; x_new, x_out, ΔT, rates, limiters) = pass
    return (; x_new, x_out, ΔT, rates, limiters)
end

# One pass of `_coupled_step_2m` from the masses and numbers `x` and the vapor `q_vap` of the start of the step,
# with the process rates evaluated at `x_rate`.
# Returns the fields of `_coupled_step_2m` and the means `x_mean` over the step.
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
    r = _warm_rain_rates_2m(warm_rain, tps, T, q_tot_rate, x_rate.q_lcl, x_rate.q_rai, ρ, x_rate.n_lcl, x_rate.n_rai)

    # masses: vapor sinks bounded by the mass that is in the cell at the start of the step or enters it
    inflow = S_q * Δt
    pool = q + inflow
    terms = _warm_rain_mass_terms(r, constraint, tps, ρ, T, q_tot_rate, q_rate, Δt, pool)
    # The liquid species share one saturation, which the joint relaxation approaches.
    sf = _inactive_vapor_limiter(FT)
    pools = LinearizationPools(q_rate, q, inflow)
    lin = donor_linearization(terms, pools, q_min, Δt)
    heating = PhaseChangeHeating(constraint, tps, T, q_tot, sum(q), zero(FT))
    # the 2-moment parameters have no bound on the heating, and the step has no melt
    (; q2, q_mean, rates, f_lim) =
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
    limiters = (; f_lim)
    return (; x_new, x_out, ΔT, rates, limiters, x_mean)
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
