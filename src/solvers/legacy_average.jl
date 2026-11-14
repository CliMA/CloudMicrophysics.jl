"""
    _latent_heating(Δq, tps)

Temperature change [K] from the latent heat of the species change `Δq`, a
[`Condensates1M`](@ref) [kg/kg], with the reference latent heats and the dry-air specific
heat of the substep temperature update: `(L_v (Δq_lcl + Δq_rai) + L_s (Δq_icl + Δq_sno)) / c_p`.
"""
UT.@approx_ops @inline function _latent_heating(Δq::Condensates1M, tps)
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
UT.@approx_ops @inline function linearized_step_1m(
    mp::CMP.Microphysics1MParams,
    tps,
    ρ,
    T,
    w,
    q_tot,
    q::Q,
    Δt,
) where {Q}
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

# Unguarded 1M linearized substep loop (also called directly by the bit-identity tests;
# see `_instantaneous_1m` for the CPU caller-size inlining note).
UT.@approx_ops @inline function _linearized_average_1m(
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
UT.@approx_ops @inline function _substep_2m_warm(
    constraint,
    warm_rain,
    tps,
    ρ,
    T,
    q_tot,
    q_lcl,
    n_lcl,
    q_rai,
    n_rai,
    Δt,
)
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
UT.@approx_ops @inline _warm_rain_ΔT(::SubstepThermodynamics, tps, T, q_tot, q_liq, Δq_liq) =
    TDI.Lᵥ(tps, T) / TDI.cpₘ(tps, q_tot, q_liq, zero(q_liq)) * Δq_liq
@inline _warm_rain_ΔT(constraint::ThermodynamicConstraint, tps, T, q_tot, q_liq, Δq_liq) =
    phase_change_ΔT(PhaseChangeHeating(constraint, tps, T, q_tot, q_liq, zero(q_liq)), Δq_liq, zero(Δq_liq))

# Air density [kg/m³] after the temperature and the liquid content of air change from `T` and `q_liq` to `T_new`
# and `q_liq_new`: the density `ρ` before the change, or that of the pressure before it with
# `FixedPressureEnthalpy` (ideal gas law with the gas constant of the moist air).
@inline _warm_rain_ρ(::ThermodynamicConstraint, tps, ρ, T, T_new, q_tot, q_liq, q_liq_new) = ρ
UT.@approx_ops @inline function _warm_rain_ρ(::FixedPressureEnthalpy, tps, ρ, T, T_new, q_tot, q_liq, q_liq_new)
    R_m = TDI.TD.gas_constant_air(tps, q_tot, q_liq, zero(q_liq))
    R_m_new = TDI.TD.gas_constant_air(tps, q_tot, q_liq_new, zero(q_liq))
    return ρ * (R_m * T) / (R_m_new * T_new)
end

# number `n` after a substep of width `Δt` with the sink rate `sink ≥ 0` at its start, taken as a decay of `n`,
# and the constant source rate `source ≥ 0` [1/kg/s]
@inline _number_step(n, sink, source, Δt) =
    first(_number_cell_step(n, max(source, zero(source)), _number_decay(sink, n), zero(n), Δt))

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
    The 2-moment average tendencies, `WarmRain2M` and `coupled_step(::Microphysics2Moment, ...)`
    cover warm rain only. Their interface and numerics will change, without deprecation, when
    they are extended to the scheme with P3 ice.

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
UT.@approx_ops @inline function bulk_microphysics_tendencies(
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
