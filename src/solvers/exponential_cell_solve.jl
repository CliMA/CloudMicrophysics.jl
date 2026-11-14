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
UT.@approx_ops @inline function _bounded_sinks(realized, bound)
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

# step width in the float type of the number type `FT` of a state; a step width of another number type, such as a
# `ForwardDiff.Dual`, stays as it is
@inline _step_width(::Type{FT}, Δt::AbstractFloat) where {FT} = UT.real_float_type(FT)(Δt)
@inline _step_width(::Type, Δt) = Δt
# Saturation parameters that leave `_vapor_limiter_α` inactive (`Σe > Inf` is false).
@inline _inactive_vapor_limiter(::Type{FT}) where {FT} =
    (; q_smin = zero(FT), λ_min = zero(FT), Γ_min = one(FT), q_tol = FT(Inf))


"""
    _vapor_limiter_α(ΔT1, q_v1, e, sf, Δt)

Factor `α_cap` of the vapor limiter from the temperature change `ΔT1` [K] and the vapor `q_v1`
[kg/kg] of a solve with the unscaled vapor sources `e` [kg/kg/s], and the saturation quantities
`sf`: the sources may not leave less vapor than the lower saturation at the changed temperature
(linearized in `ΔT1`). Scaling the sources by `α` raises the vapor by `(1 - α) Σe Δt` and lowers
the saturation by `(Γ_min - 1) (1 - α) Σe Δt`, hence `Γ_min` in the factor.
"""
UT.@approx_ops @inline function _vapor_limiter_α(ΔT1, q_v1, e, sf, Δt)
    FT = typeof(q_v1)
    gap = max(zero(FT), sf.q_smin + sf.λ_min * ΔT1 - q_v1)
    Σe = sum(e) * Δt
    return ifelse(Σe > sf.q_tol, max(zero(FT), one(FT) - gap / (sf.Γ_min * max(Σe, sf.q_tol))), one(FT))
end
