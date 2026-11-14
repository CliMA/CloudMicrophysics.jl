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
UT.@approx_ops @inline function _foldl_source_terms(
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
    coupled_step(::Microphysics1Moment, constraint, mp, tps, ρ, T, w, q_tot, q, S_in, D_sed, Δt)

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
@inline function coupled_step(
    ::Microphysics1Moment, constraint::ThermodynamicConstraint, mp::CMP.Microphysics1MParams, tps, ρ, T, w, q_tot,
    q::Condensates1M, S_in, D_sed, Δt,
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

"""
    coupled_step_1m(constraint, mp, tps, ρ, T, w, q_tot, q, S_in, D_sed, Δt)

Convenience alias for [`coupled_step`](@ref) with [`Microphysics1Moment`](@ref).
"""
@inline coupled_step_1m(
    constraint::ThermodynamicConstraint, mp::CMP.Microphysics1MParams, tps, ρ, T, w, q_tot, q::Condensates1M,
    S_in, D_sed, Δt,
) = coupled_step(Microphysics1Moment(), constraint, mp, tps, ρ, T, w, q_tot, q, S_in, D_sed, Δt)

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
UT.@approx_ops @inline function _bound_melt(
    heating::PhaseChangeHeating,
    tps,
    terms,
    vapor_rates,
    T,
    q::Q,
    q_min,
    Δt,
) where {Q}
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
