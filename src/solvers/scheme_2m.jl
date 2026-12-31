# --- 2-Moment Warm-Rain Microphysics ---

"""
    _warm_rain_rates_2m(mp, tps, T, q_tot, q_lcl, q_rai, ρ, n_lcl, n_rai)

The rates of the 2-moment warm rain processes at a state:

- `∂ₜq_lcl_cond`, `τ_cond`: condensation or evaporation of cloud liquid,
  the relaxation toward saturation over liquid [kg/kg/s], and its timescale [s].
  Evaporation removes droplets at the mean mass of the state, which the cell pass applies.
- `evap`: rain evaporation (`Microphysics2M.rain_evaporation`) [kg/m³/s, 1/m³/s].
- `acnv`, `accr`: autoconversion and accretion (`Microphysics2M.autoconversion`, `Microphysics2M.accretion`)
  [kg/m³/s, 1/m³/s].
- `∂ₜN_lcl_sc`, `∂ₜN_rai_sc`, `∂ₜN_rai_br`: self-collection of cloud liquid and of rain,
  and rain breakup [1/m³/s].

Only the condensation rate is per kilogram of air. The other rates are per volume of air.
"""
@inline function _warm_rain_rates_2m(mp, tps, T, q_tot, q_lcl, q_rai, ρ, n_lcl, n_rai)
    (; cloud, rain, processes, air_properties) = mp
    τ_cond = processes.condensation.τ_relax

    # The size distributions take the masses and the numbers per volume of air
    d_lcl = SD.SizeDistribution(cloud, (; L = ρ * q_lcl, N = ρ * n_lcl))
    d_rai = SD.SizeDistribution(rain, (; L = ρ * q_rai, N = ρ * n_rai))

    z = zero(q_lcl)
    micro_mock = (; q_tot, q_lcl, q_icl = z, q_rai, q_sno = z)
    thermo_mock = (; ρ, T)
    ∂ₜq_lcl_cond = CMNonEq.conv_q_vap_to_q_lcl(processes.condensation, tps, micro_mock, thermo_mock)
    evap = CM2.rain_evaporation(processes.evaporation, d_rai, air_properties, tps, q_tot, q_lcl, z, q_rai, z, ρ, T)
    acnv = CM2.autoconversion(processes.autoconversion, d_lcl, d_rai, ρ)
    ∂ₜN_lcl_sc = CM2.cloud_liquid_self_collection(processes.autoconversion, d_lcl, ρ, acnv.dN_lcl_dt)
    accr = CM2.accretion(processes.accretion, d_lcl, d_rai, ρ)
    ∂ₜN_rai_sc = CM2.rain_self_collection(processes.rain_self_collection, d_rai, ρ)
    ∂ₜN_rai_br = CM2.rain_breakup(processes.breakup, d_rai, ∂ₜN_rai_sc)
    return (; ∂ₜq_lcl_cond, τ_cond, evap, acnv, ∂ₜN_lcl_sc, accr, ∂ₜN_rai_sc, ∂ₜN_rai_br)
end

# The state with the numbers bounded by the limits of the mean particle mass of their categories.
# The number of cloud droplets has only a lower bound,
# because evaporation removes a surplus of droplets with their mass.
@inline function _bounded_start_2m((; cloud, rain), ρ, x::X, sat_excess) where {X}
    (; m_max) = cloud.limits
    cloud_start = CMP.ParticleCategory(cloud.particle, cloud.shape, CMP.MeanMassLimits(; m_min = zero(m_max), m_max))
    d_lcl = SD.SizeDistribution(cloud_start, (; L = ρ * x.q_lcl, N = ρ * x.n_lcl))
    d_rai = SD.SizeDistribution(rain, (; L = ρ * x.q_rai, N = ρ * x.n_rai))
    N_lcl = CM2.number_bounded_by_mass_limits(d_lcl, sat_excess)
    N_rai = CM2.number_bounded_by_mass_limits(d_rai)
    # A number within its limits stays that of the state, without the rounding error of `ρ n / ρ`
    n_lcl = ifelse(N_lcl == d_lcl.N, x.n_lcl, N_lcl / ρ)
    n_rai = ifelse(N_rai == d_rai.N, x.n_rai, N_rai / ρ)
    return X(x.q_lcl, n_lcl, x.q_rai, n_rai)
end

# Linearized mass process terms for 2-moment warm rain (cloud condensation/evaporation,
# autoconversion, accretion, rain evaporation) with joint liquid vapor relaxation.
@inline function _warm_rain_mass_terms(r, constraint, tps, ρ, T, q_tot_rate, q_rate, Δt, pool)
    FT = typeof(ρ)
    vapor = (;
        S_phase_change_vap_lcl = VaporRelaxation(:q_lcl, r.∂ₜq_lcl_cond, r.τ_cond),
        S_phase_change_vap_icl = VaporRelaxation(:q_icl, zero(FT), FT(Inf)),
        S_phase_change_vap_rai = VaporExchange(:q_rai, r.evap.dL_rai_dt / ρ),
        S_phase_change_vap_sno = VaporExchange(:q_sno, zero(FT)),
    )
    # Evaporation keeps the mean drop mass, on which its rate per unit mass depends, so the rate falls as the mass.
    jv = _joint_vapor_transfers(
        vapor, constraint, tps, ρ, T, q_tot_rate, q_rate..., Δt, (; ρ, T), pool; max_decay_ratio = 1,
    )
    return (;
        cond = JointVaporTransfer(:q_lcl, jv.Δq_lcl, jv.D_lcl),
        acnv = Transfer(:q_lcl => :q_rai, r.acnv.dL_rai_dt / ρ),
        accr = Transfer(:q_lcl => :q_rai, r.accr.dL_rai_dt / ρ),
        evap = JointVaporTransfer(:q_rai, jv.Δq_rai, jv.D_rai),
    )
end

# Cloud-droplet number sink [1/kg/s] and rain-drop number source [1/kg/s] (with autoconversion
# scaled to `realized_acnv_rate` [kg/kg/s]).
@inline _warm_rain_lcl_number_sink(r, ρ) = -(r.acnv.dN_lcl_dt + r.∂ₜN_lcl_sc + r.accr.dN_lcl_dt) / ρ
@inline function _warm_rain_rai_number_source(r, ρ, realized_acnv_rate)
    FT = typeof(ρ)
    acnv_rate = r.acnv.dL_rai_dt / ρ
    realized_acnv = ifelse(acnv_rate > zero(FT), realized_acnv_rate / max(acnv_rate, floatmin(FT)), zero(FT))
    return (realized_acnv * r.acnv.dN_rai_dt + max(r.∂ₜN_rai_sc, zero(FT)) + max(r.∂ₜN_rai_br, zero(FT))) / ρ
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

Advance cloud liquid and rain of the 2-moment warm rain scheme in one grid cell over a step of width `Δt`,
with the microphysics and the sedimentation through the cell acting together.

The method is described in [2-moment cell step with sedimentation](@ref).

!!! warning "Experimental"
    `WarmRain2M` and this method cover warm rain only.
    Their interface and numerics will change, without deprecation, when extended to P3 ice.

# Arguments
- `constraint`: [`FixedDensityEnergy`](@ref) for a grid cell,
  or [`FixedPressureEnthalpy`](@ref) for a subdomain at the pressure of its environment.
- `mp`, `tps`: 2-moment microphysics and thermodynamics parameters.
- `ρ` [kg/m³], `T` [K]: air density and temperature.
- `q_tot` [kg/kg]: vapor, cloud liquid and rain at the start of the step, so total water less any ice.
- `x`: masses [kg/kg] and numbers [1/kg] at the start of the step, as a [`WarmRain2M`](@ref).
- `S_in`: sedimentation inflow rates [kg/kg/s, 1/kg/s]. A host adds the droplet activation rate to `S_in.n_lcl`.
- `D_sed`: sedimentation decay rates [1/s], the fall speed of each mass and number over the depth of the cell.
- `Δt` [s]: width of the step, positive.
- `passes`: passes over the step. With 2, the rates are evaluated again at the means of the first pass.

Negative `x`, `S_in` and `D_sed` count as zero. Arguments of several number types are promoted to one.

# Returns
A `NamedTuple`:
- `x_new`: masses and numbers at the end of the step.
- `x_out`: mass and number that leave through the bottom face of the cell, `D_sed x_mean Δt`.
- `ΔT` [K]: temperature change by the phase changes.
- `rates` [kg/kg/s]: mean rates of `cond` (negative for evaporation), `acnv`, `accr` and `evap` (negative).
- `limiters`: `(; f_lim)`, the factor of the phase changes.
- `x_bound`: change of the numbers by their bounds at the start of the step, with zero masses.

The state changes by `x_new - x = x_bound + S_in Δt - x_out + Δx_mp`,
and the vapor by minus the sum of the mass changes in `Δx_mp`.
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
        constraint, mp, tps, FT(ρ), FT(T), FT(q_tot),
        max.(X(x...), zero(FT)), max.(X(S_in...), zero(FT)), max.(X(D_sed...), zero(FT)), FT(Δt_state), passes,
    )
end

# `coupled_step` for 2-moment warm rain with non-negative masses, numbers, inflows and decays of one number type
@inline function _coupled_step_2m(
    constraint, mp, tps, ρ, T, q_tot_start, x::X, S_in::X, D_sed::X, Δt, passes,
) where {X}
    FT = eltype(x)
    q_vap = max(q_tot_start - sum(_liquid_masses(x)), zero(FT))
    q_vap_sat_liq = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
    x_start = x
    x = _bounded_start_2m(mp, ρ, x, q_vap - q_vap_sat_liq)
    # means of the masses and numbers over the step under sedimentation alone: the rate state of the first pass
    x_sed = map(_residence_mean, D_sed * Δt, x, S_in * Δt)
    # One call site of the inlined pass; each further pass takes the means of the pass before it as its rate state.
    x_rate = x_sed
    local pass
    for _ in 1:max(passes, 1)
        pass = _cell_pass_2m(constraint, mp, tps, ρ, T, q_vap, x, x_rate, S_in, D_sed, Δt)
        x_rate = pass.x_mean
    end
    (; x_new, x_out, ΔT, rates, limiters) = pass
    return (; x_new, x_out, ΔT, rates, limiters, x_bound = x - x_start)
end

# One pass of `_coupled_step_2m` from the masses and numbers `x` and the vapor `q_vap` of the start of the step,
# with the process rates evaluated at `x_rate`.
# Returns the fields of `_coupled_step_2m` and the means `x_mean` over the step.
@inline function _cell_pass_2m(
    constraint, mp, tps, ρ, T, q_vap, x::X, x_rate::X, S_in::X, D_sed::X, Δt,
) where {X}
    FT = eltype(x)
    (q, S_q, D_q) = (_liquid_masses(x), _liquid_masses(S_in), _liquid_masses(D_sed))
    q_tot = q_vap + sum(q)

    q_rate = _liquid_masses(x_rate)
    q_tot_rate = q_vap + sum(q_rate)
    r = _warm_rain_rates_2m(mp, tps, T, q_tot_rate, x_rate.q_lcl, x_rate.q_rai, ρ, x_rate.n_lcl, x_rate.n_rai)

    # masses: vapor sinks bounded by the mass that is in the cell at the start of the step or enters it
    inflow = S_q * Δt
    pool = q + inflow
    terms = _warm_rain_mass_terms(r, constraint, tps, ρ, T, q_tot_rate, q_rate, Δt, pool)
    # The liquid species share one saturation, which the joint relaxation approaches.
    sf = _inactive_vapor_limiter(FT)
    pools = LinearizationPools(q_rate, q, inflow)
    lin = donor_linearization(terms, pools, Δt)
    heating = PhaseChangeHeating(constraint, tps, T, q_tot, sum(q), zero(FT))
    # the 2-moment parameters have no bound on the heating, and the step has no melt
    (; q2, q_mean, rates, f_lim, sink_fraction) =
        _exponential_cell_solve(heating, FT(Inf), FT(Inf), lin, terms, q, pools, S_q, D_q, sf, q_vap, Δt)
    q_new = max.(q2, zero(FT))  # the sums of the solve can leave a species negative by rounding
    q_out = max.(D_q .* q_mean * Δt, zero(FT))
    ΔT = phase_change_ΔT(heating, q_new - q - inflow + q_out)

    # numbers: decays by the sinks relative to the numbers at which the rates are evaluated.
    # Evaporation removes droplets and drops at the mean mass of the state, ∂n/∂t = (n / q) ∂q/∂t,
    # so each number takes the decay that the solve applies to its mass,
    # with the factor `f_lim` of the phase changes, as the solve blends the solves with and without them.
    # The solve keeps the loss of the mass beyond the bound of its pool,
    # and the number keeps the same fraction of its loss.
    # A species without mass has no such decay; its derivative, of order 1 / q, times the number can overflow.
    D_cond = ifelse(UT.is_absent(ρ * pool.q_lcl), zero(FT), f_lim * last(donor_coefficients(terms.cond, pools, Δt)))
    D_evap = ifelse(UT.is_absent(ρ * pool.q_rai), zero(FT), f_lim * last(donor_coefficients(terms.evap, pools, Δt)))
    λ_lcl = D_cond + _number_decay(_warm_rain_lcl_number_sink(r, ρ), x_rate.n_lcl)
    λ_rai = D_evap + _number_decay(-(min(r.∂ₜN_rai_sc, zero(FT)) + min(r.∂ₜN_rai_br, zero(FT))) / ρ, x_rate.n_rai)
    # sources of rain drops: breakup, and the drops of the realized fraction of the autoconversion mass
    source_rai = _warm_rain_rai_number_source(r, ρ, rates.acnv)
    (n_lcl, n_lcl_mean) = _number_cell_step(x.n_lcl, S_in.n_lcl, λ_lcl, D_sed.n_lcl, Δt)
    (n_rai, n_rai_mean) = _number_cell_step(x.n_rai, S_in.n_rai + source_rai, λ_rai, D_sed.n_rai, Δt)
    n_lcl += (1 - sink_fraction.q_lcl) * D_cond * n_lcl_mean * Δt
    n_rai += (1 - sink_fraction.q_rai) * D_evap * n_rai_mean * Δt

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
@inline _number_decay(sink, n) = _ratio_to_content(max(sink, 0), n)

# Number `n` after a step of width `Δt` with the constant source rate `source ≥ 0` [1/kg/s] and the decay rates `λ`
# of its sinks and `D` of its sedimentation [1/s], and the mean of the number over the step. The number `D Δt`
# times the mean leaves the cell over the step.
@inline function _number_cell_step(n, source, λ, D, Δt)
    (e, p1, p2) = EI.exp_phi1_phi2_neg((λ + D) * Δt)
    return (e * n + Δt * p1 * source, p1 * n + Δt * p2 * source)
end
