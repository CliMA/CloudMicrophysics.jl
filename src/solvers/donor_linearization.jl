#####
##### Donor-based linearized tendency and its backward Euler and exponential steps
#####

"""
    LinearizedTendency{Q, MT, ET}
    LinearizedTendency(Q)

Linearized tendency `dq/dt ≈ M q + e` of the species of the state type `Q`.

The `M` matrix and `e` vector can be accessed using the species names from `Q` as symbols,
e.g., if `Q = Condensates1M` (which has fields: `q_lcl`, `q_icl`, `q_rai`, `q_sno`), then
`lin[:q_rai, :q_lcl]` is the entry of `M` that transfers mass from `q_lcl` to `q_rai`, and
`lin[:q_rai]` is the entry of `e` that adds mass to `q_rai`.

Both `M` and `e` can be assigned, e.g., `lin[:q_rai, :q_lcl] += D`.

`LinearizedTendency(Q)` returns a linearized tendency with `M = 0` and `e = 0`.

# Fields
- `M::MMatrix`: matrix of the model [1/s].
- `e::MVector`: source vector of the model [kg/kg/s].
"""
struct LinearizedTendency{Q, MT, ET}
    M::MT
    e::ET
end
@inline function LinearizedTendency(::Type{Q}) where {Q}
    N = length(Q)
    M = zero(SA.MMatrix{N, N, eltype(Q), N * N})
    e = zero(SA.MVector{N, eltype(Q)})
    return LinearizedTendency{Q, typeof(M), typeof(e)}(M, e)
end

# name-based access and assignment of the `M` matrix and `e` vector.
@inline Base.getindex(lin::LinearizedTendency{Q}, row::Symbol, col::Symbol) where {Q} =
    lin.M[Base.fieldindex(Q, row), Base.fieldindex(Q, col)]
@inline Base.getindex(lin::LinearizedTendency{Q}, species::Symbol) where {Q} =
    lin.e[Base.fieldindex(Q, species)]
@inline function Base.setindex!(lin::LinearizedTendency{Q}, v, row::Symbol, col::Symbol) where {Q}
    lin.M[Base.fieldindex(Q, row), Base.fieldindex(Q, col)] = v
    return lin
end
@inline function Base.setindex!(lin::LinearizedTendency{Q}, v, species::Symbol) where {Q}
    lin.e[Base.fieldindex(Q, species)] = v
    return lin
end

"""
    _relaxation_average_factor(x)

`φ₁(-x) = (1 - e^{-x}) / x` for `x = Δt/τ` (`ExponentialIntegrators.phi1_neg`): the time
average over a substep of the exponential relaxation `e^{-t/τ}` relative to its initial value
(Morrison & Milbrandt 2015, Appendix C). Tends to `1` for `x → 0` (the instantaneous rate is
realized) and to `1/x` for `x ≫ 1` (the substep ends at the equilibrium).
"""
@inline _relaxation_average_factor(x) = EI.phi1_neg(x)

"""
    _relaxation_transfer(S, τ, Δt)

Return the transfer of a relaxation over a substep of width `Δt` [kg/kg].

The relaxation `dq/dt = (q⋆ - q) / τ`, with the timescale `τ` [s], starts with the rate
`S = (q⋆ - q) / τ` [kg/kg/s] and transfers
`S τ (1 - exp(-Δt/τ)) = S Δt φ(Δt/τ)` over the substep ([`_relaxation_average_factor`](@ref);
Morrison and Milbrandt, 2015, Appendix C):
- For `Δt ≪ τ`, the transfer tends to `S Δt`, the transfer at the instantaneous rate.
- For `Δt ≫ τ`, the transfer tends to `S τ = q⋆ - q`,
  so the substep does not pass the equilibrium `q⋆`.

A disabled process has `S = 0` and `τ = Inf`, and its transfer is zero.
"""
UT.@approx_ops @inline function _relaxation_transfer(S, τ, Δt)
    τ_c = clamp(τ, eps(typeof(τ)), floatmax(typeof(τ)))
    return S * Δt * _relaxation_average_factor(Δt / τ_c)
end

"""
    _is_ice(species)

Whether the 1-moment species `species` is an ice species (`:q_icl`, `:q_sno`); the other
species (`:q_lcl`, `:q_rai`) are liquid.
"""
@inline _is_ice(species::Symbol) = species === :q_icl || species === :q_sno

"""
    _changes_phase(term)

Whether `term` releases or absorbs latent heat: every exchange with the vapor does, and a
[`Transfer`](@ref) does when its donor and receiver are of different phases (freezing, melting,
riming); a transfer within one phase (autoconversion, accretion, shedding) does not.
"""
@inline _changes_phase(::Transfer{Donor, Receiver}) where {Donor, Receiver} = _is_ice(Donor) != _is_ice(Receiver)
@inline _changes_phase(::Union{VaporExchange, VaporRelaxation, JointVaporTransfer}) = true

# decay scale of a term: the limiter factor `f_k` of its donor for the terms that change phase, 1 otherwise
@inline _decay_scale(t::Transfer{Donor}, f_k) where {Donor} = ifelse(_changes_phase(t), f_k[Donor], one(f_k[Donor]))
@inline _decay_scale(
    ::Union{VaporExchange{Condensate}, VaporRelaxation{Condensate}, JointVaporTransfer{Condensate}},
    f_k,
) where {Condensate} =
    f_k[Condensate]

"""
    donor_coefficients(term, q, q_min, Δt, f_k = one.(q), solver = BackwardEulerSubstep())

Return the donor-based linearization `(s, D)` of `term` at the species `q`,
for a substep of width `Δt`.

The term changes its donor, the species that loses mass, by `s - D q_donor`,
with the source `s` [kg/kg/s] and the decay `D` [1/s]:
- `Transfer(:Donor => :Receiver, S)`: `s = 0` and `D = S / max(q_min, q[Donor])`.
- `VaporExchange(:Condensate, S)`: `s = S` if `S ≥ 0`, and
  `D = -S / max(q_min, q[Condensate])` otherwise.
- `VaporRelaxation(:Condensate, S, τ)`: the transfer over the substep is
  `Δq = S τ (1 - exp(-Δt/τ))`; `s = Δq / Δt` if `Δq ≥ 0`. Otherwise, `D` is the decay that
  removes `|Δq|` from the pool over the substep of the `solver` when acting alone:
  `D = -Δq / (q_left Δt)` for the backward Euler step and `D = log(1 - Δq / q_left) / Δt` for
  the exponential step, with `q_left = max(q[Condensate] + Δq, q_min)` the pool left.
- `JointVaporTransfer(:Condensate, Δq, D)`: the same with the transfer `Δq` solved by the joint relaxation;
  for the exponential step, the decay of a sink with `D > 0` is at most `D`.

With the [`LinearizationPools`](@ref) of a cell step in place of `q`, the decay matched to a
transfer accounts for the sedimentation through the cell (`_matched_decay` of a
[`SedimentingPool`](@ref)).

The optional `f_k`, a state like `q`, scales the decay `D` of a term that changes phase
(`_changes_phase`) by the entry of its donor; it holds the per-donor factors of the
latent-heating limiter of `linearized_step_1m`. The default leaves the decays unscaled.
"""
UT.@approx_ops @inline donor_coefficients(
    t::Transfer{Donor}, q, q_min, Δt, f_k = _unit_scale(q), solver = CMP.BackwardEulerSubstep(),
) where {Donor} = (zero(t.S), _decay_scale(t, f_k) * t.S / max(q_min, q[Donor]))
UT.@approx_ops @inline function donor_coefficients(
    t::VaporExchange{Condensate, FT}, q, q_min, Δt, f_k = _unit_scale(q), solver = CMP.BackwardEulerSubstep(),
) where {Condensate, FT}
    is_source = t.S >= zero(FT)
    D = _decay_scale(t, f_k) * (-t.S) / max(q_min, q[Condensate])
    return (ifelse(is_source, t.S, zero(FT)), ifelse(is_source, zero(FT), D))
end
@inline function donor_coefficients(
    t::VaporRelaxation{Condensate}, q, q_min, Δt, f_k = _unit_scale(q), solver = CMP.BackwardEulerSubstep(),
) where {Condensate}
    Δq = _relaxation_transfer(t.S, t.τ, Δt)
    return _transfer_coefficients(Δq, _transfer_pool(q, Val(Condensate)), q_min, Δt, _decay_scale(t, f_k), solver)
end
@inline donor_coefficients(
    t::JointVaporTransfer{Condensate}, q, q_min, Δt, f_k = _unit_scale(q), solver = CMP.BackwardEulerSubstep(),
) where {Condensate} =
    _joint_transfer_coefficients(solver, t, _transfer_pool(q, Val(Condensate)), q_min, Δt, _decay_scale(t, f_k))
@inline _joint_transfer_coefficients(solver::CMP.BackwardEulerSubstep, t, pool, q_min, Δt, f) =
    _transfer_coefficients(t.Δq, pool, q_min, Δt, f, solver)
# The decay matched to the transfer depends on `q_min` where the transfer is the whole pool. The exponential step
# bounds it by the largest decay `t.D` of the sink.
@inline function _joint_transfer_coefficients(solver::CMP.ExponentialSubstep, t, pool, q_min, Δt, f)
    (s, D) = _transfer_coefficients(t.Δq, pool, q_min, Δt, f, solver)
    return (s, ifelse(t.D > zero(t.D), min(D, f * t.D), D))
end
# source and matched decay of a transfer `Δq` over the substep, the decay scaled by `f`: the unscaled
# decay removes `|Δq|` when acting alone (the `q_min` floor keeps it finite when the whole pool is removed)
UT.@approx_ops @inline function _transfer_coefficients(
    Δq,
    pool,
    q_min,
    Δt,
    f = one(Δq),
    solver = CMP.BackwardEulerSubstep(),
)
    D = ifelse(Δq < zero(Δq), _matched_decay(solver, Δq, pool, q_min, Δt), zero(Δq))
    return (max(zero(Δq), Δq) / Δt, f * D)
end
# decay that removes `-Δq ≥ 0` from a scalar pool `q_cond` over the substep: `q_left = q_cond / (1 + D Δt)`
# for the backward Euler step and `q_left = q_cond exp(-D Δt)` for the exponential step
UT.@approx_ops @inline _matched_decay(::CMP.BackwardEulerSubstep, Δq, q_cond, q_min, Δt) =
    -Δq / (max(q_cond + Δq, q_min) * Δt)
UT.@approx_ops @inline _matched_decay(::CMP.ExponentialSubstep, Δq, q_cond, q_min, Δt) =
    log1p(max(zero(Δq), -Δq) / max(q_cond + Δq, q_min)) / Δt

"""
    LinearizationPools{Q}

The species of a cell step with sedimentation at which the decays of its terms are formed
([`donor_coefficients`](@ref)):

- `rate`: the species at which the rates of the processes are evaluated. A
  [`Transfer`](@ref) and a [`VaporExchange`](@ref) have the decay `S / q_rate` of their rate
  `S`.
- `start`: the species at the start of the step.
- `inflow`: the mass of each species that enters the cell by sedimentation over the step
  [kg/kg].

The rates are evaluated at means of the species over the step: under sedimentation alone
(`_residence_mean`), or in a further pass of a step, the means of the pass before. The decay
matched to a [`VaporRelaxation`](@ref) or [`JointVaporTransfer`](@ref) removes the transfer
from the mass `start + inflow` while it passes through the cell, with the mean `rate` in the
cell (`_matched_decay` of a [`SedimentingPool`](@ref)). A state `q` in place of the pools
stands for a step without sedimentation that starts from `q`.
"""
struct LinearizationPools{Q}
    rate::Q
    start::Q
    inflow::Q
end
@inline _pool(::Any, q) = q
@inline _pool(::Union{Transfer, VaporExchange}, pools::LinearizationPools) = pools.rate
@inline _pool(::Union{VaporRelaxation, JointVaporTransfer}, pools::LinearizationPools) = pools

# factors that leave the decays of the terms at the species or pools `q` unscaled
@inline _unit_scale(q) = one.(q)
@inline _unit_scale(pools::LinearizationPools) = one.(pools.rate)

"""
    SedimentingPool{FT}

One species of a cell step with sedimentation, as the pool of a vapor transfer: the mass
`total` that is in the cell at the start of the step or enters it over the step, and the mean
`mean` of the species in the cell over the step ([`LinearizationPools`](@ref)).
"""
struct SedimentingPool{FT}
    total::FT
    mean::FT
end

# pool of the species `Condensate` for the decay matched to a vapor transfer
@inline _transfer_pool(q, ::Val{Condensate}) where {Condensate} = q[Condensate]
@inline _transfer_pool(pools::LinearizationPools, ::Val{Condensate}) where {Condensate} =
    SedimentingPool(pools.start[Condensate] + pools.inflow[Condensate], pools.rate[Condensate])

# mean over a step of a species that starts at `q`, gains the mass `inflow` at a constant rate over the step, and
# decays at the rate `x` per step width
@inline function _residence_mean(x, q, inflow)
    (_, p1, p2) = EI.exp_phi1_phi2_neg(x)
    return p1 * q + p2 * inflow
end

"""
    _matched_decay(::ExponentialSubstep, Δq, pool::SedimentingPool, q_min, Δt)

Decay rate [1/s] matched to the transfer `-Δq ≥ 0` out of a [`SedimentingPool`](@ref) over a
step of width `Δt`:

    D Δt = (q_total / q_mean) log(1 + r),    r = -Δq / q_left,

with `q_left = max(q_total + Δq, q_min)` the pool left. `log(1 + r)` is the decay that
removes the transfer from a box that holds `q_total` (the `q_min` floor keeps it finite when
the transfer is the whole pool). `q_total / q_mean ≥ 1` accounts for the sedimentation: on
average over the step, the cell holds `q_mean` of the pool. Without sedimentation, the factor
is 1. For a transfer that is small against the pool, the decay is `-Δq / (q_mean Δt)`, that of
the rate `-Δq / Δt` at the mean `q_mean`.

When acting alone with the sedimentation, the decay removes at most the transfer. The mass
`F(x)` that a decay with `x = D Δt` does not remove (it is in the cell at the end of the step
or has left by sedimentation) is `q_total` times the mean of `exp(-x s)` over the mass, with
`s` the fraction of the step that a parcel of it spends in the cell. `log F` is convex in `x`
with the slope `-q_mean / q_total` at `x = 0`, so `F(x) ≥ q_total exp(-x q_mean / q_total)`,
which for this decay is `q_total / (1 + r)`, the mass that the transfer leaves. The mass
removed is above 0.88 of the transfer for transfers up to 0.3 of the pool and above 0.77 of
it for all transfers (measured for sedimentation decays of up to 10⁶ per step and inflows of
up to 40 times the start content); the difference falls with the transfer.
"""
UT.@approx_ops @inline function _matched_decay(
    ::CMP.ExponentialSubstep,
    Δq,
    (; total, mean)::SedimentingPool,
    q_min,
    Δt,
)
    removed = max(zero(Δq), -Δq)
    # The product with `q_total` precedes the division by `q_mean`: at `q_total = q_mean = 0`, the box decay and
    # `q_total` both vanish, so their product has a zero derivative, whereas the derivative of
    # `q_total / floatmin` overflows, and its product with the zero box decay is NaN.
    return total * log1p(removed / max(total - removed, q_min)) / (max(mean, floatmin(typeof(mean))) * Δt)
end

@inline function _add_donor_term!(lin, t::Transfer{Donor, Receiver}, pools, q_min, Δt, solver) where {Donor, Receiver}
    q = _pool(t, pools)
    (_, D) = donor_coefficients(t, q, q_min, Δt, _unit_scale(q), solver)
    lin[Donor, Donor] -= D
    lin[Receiver, Donor] += D
    return nothing
end
@inline function _add_donor_term!(
    lin, t::Union{VaporExchange{Condensate}, VaporRelaxation{Condensate}, JointVaporTransfer{Condensate}}, pools,
    q_min, Δt, solver,
) where {Condensate}
    q = _pool(t, pools)
    (s, D) = donor_coefficients(t, q, q_min, Δt, _unit_scale(q), solver)
    lin[Condensate] += s
    lin[Condensate, Condensate] -= D
    return nothing
end

"""
    donor_linearization(terms, q, q_min, Δt, solver = BackwardEulerSubstep())
    donor_linearization!(lin, terms, q, q_min, Δt, solver = BackwardEulerSubstep())

Return the donor-based [`LinearizedTendency`](@ref) of `terms` at the species `q`, or add it
to `lin`.

Each term adds the coefficients `(s, D)` of [`donor_coefficients`](@ref): `-D` to the
diagonal entry of its donor, `D` to the entry in the row of its receiver if the receiver is
one of the species, and `s` to the entry of `e` of its receiver.

# Arguments
- `terms`: `NamedTuple` of process terms, such as the output of `_microphysics_source_terms`.
- `q`: species, such as a [`Condensates1M`](@ref) [kg/kg], or the [`LinearizationPools`](@ref) of a
  cell step.
- `q_min`: lower bound of the donor in the decay coefficients [kg/kg].
- `Δt`: width of the substep [s].
- `solver`: substep solver, which sets the decay matched to a vapor transfer.
"""
@inline donor_linearization(terms, q::Q, q_min, Δt, solver = CMP.BackwardEulerSubstep()) where {Q} =
    donor_linearization!(LinearizedTendency(Q), terms, q, q_min, Δt, solver)
@inline donor_linearization(terms, pools::LinearizationPools{Q}, q_min, Δt, solver) where {Q} =
    donor_linearization!(LinearizedTendency(Q), terms, pools, q_min, Δt, solver)
@inline donor_linearization!(lin, terms, q, q_min, Δt, solver = CMP.BackwardEulerSubstep()) =
    (UU.unrolled_foreach(t -> (@inline; _add_donor_term!(lin, t, q, q_min, Δt, solver)), values(terms)); lin)

"""
    limiter_decay_totals(terms, q, q_min, Δt, init = (zero(q), zero(q)), solver = BackwardEulerSubstep())

Return per donor the total decay of the terms that change phase and the total decay of the
other terms, `(Dpc, Dcol)`, as two states like `q` [1/s], added to `init`; the inputs of
[`_donor_limiter_scale`](@ref).
"""
@inline limiter_decay_totals(
    terms, q, q_min, Δt, init = (zero(q), zero(q)), solver = CMP.BackwardEulerSubstep(),
) = UU.unrolled_reduce((acc, t) -> (@inline; _add_decay_total(acc, t, q, q_min, Δt, solver)), values(terms), init)

@inline function _add_decay_total((Dpc, Dcol), t::Transfer{Donor}, q, q_min, Δt, solver) where {Donor}
    (_, D) = donor_coefficients(t, q, q_min, Δt, _unit_scale(q), solver)
    return ifelse(
        _changes_phase(t),
        (Base.setindex(Dpc, Dpc[Donor] + D, Donor), Dcol),
        (Dpc, Base.setindex(Dcol, Dcol[Donor] + D, Donor)),
    )
end
@inline function _add_decay_total(
    (Dpc, Dcol), t::Union{VaporExchange{Condensate}, VaporRelaxation{Condensate}, JointVaporTransfer{Condensate}}, q,
    q_min,
    Δt,
    solver,
) where {Condensate}
    (_, D) = donor_coefficients(t, q, q_min, Δt, _unit_scale(q), solver)
    return (Base.setindex(Dpc, Dpc[Condensate] + D, Condensate), Dcol)
end

"""
    _donor_limiter_scale(f, Dpc, Dcol, Δt)

Factor `f_k` for the phase-change decays of one donor such that their realized transfer
over a backward Euler substep, `q f_k Dpc Δt / (1 + (Dcol + f_k Dpc) Δt)`, is `f` times the
unscaled one (`f ∈ (0, 1]`); `f_k ≤ f`, with `f_k = 1` for `f = 1`. `Dpc` is the total decay of
the donor's terms that change phase and `Dcol` that of its other terms
([`limiter_decay_totals`](@ref)).
"""
UT.@approx_ops @inline function _donor_limiter_scale(f, Dpc, Dcol, Δt)
    FT = typeof(f)
    return f * (one(FT) + Dcol * Δt) / (one(FT) + Dcol * Δt + (one(FT) - f) * Dpc * Δt)
end

"""
    donor_rates(
        terms, q, q_within, q_phase, q_vapor, α, q_min, Δt, f_k = _unit_scale(q_within),
        solver = BackwardEulerSubstep(),
    )

Return the rate of each term over a donor-based substep of width `Δt` that starts from `q`.

`q_within`, `q_phase` and `q_vapor` hold the species that the decays act on over the substep:
`q_within` for the transfers within a phase, `q_phase` for the transfers that change phase
(`_changes_phase`), and `q_vapor` for the exchanges with the vapor. For the backward Euler
step, all three are the species at its end. For the exponential step, they are means of the
species over the substep (`_exponential_cell_solve`). `q` holds the species at which the
decays were formed, or their [`LinearizationPools`](@ref). The rates are positive in the
direction of the term [kg/kg/s]. With the coefficients of [`donor_coefficients`](@ref) (with
the decays scaled by the optional `f_k`) and the factor `α` that scales the source `e` [-],
the rate is:
- `Transfer(:Donor => :Receiver, S)`: `D q_phase[Donor]` if it changes phase, and
  `D q_within[Donor]` otherwise.
- `VaporExchange(:Condensate, S)`, `VaporRelaxation(:Condensate, S, τ)`, and
  `JointVaporTransfer(:Condensate, Δq)`: `α s - D q_vapor[Condensate]`.

[`species_tendency`](@ref) of the terms with these rates is the change of the species over the
substep divided by `Δt`.
"""
@inline donor_rates(
    terms, q, q_within, q_phase, q_vapor, α, q_min, Δt, f_k = _unit_scale(q_within),
    solver = CMP.BackwardEulerSubstep(),
) = UU.unrolled_map(t -> _donor_rate(t, q, q_within, q_phase, q_vapor, α, q_min, Δt, f_k, solver), terms)

@inline function _donor_rate(
    t::Transfer{Donor}, pools, q_within, q_phase, _, _, q_min, Δt, f_k, solver,
) where {Donor}
    (_, D) = donor_coefficients(t, _pool(t, pools), q_min, Δt, f_k, solver)
    return D * ifelse(_changes_phase(t), q_phase[Donor], q_within[Donor])
end
@inline function _donor_rate(
    t::Union{VaporExchange{Condensate}, VaporRelaxation{Condensate}, JointVaporTransfer{Condensate}}, pools,
    _, _, q_vapor, α, q_min, Δt, f_k, solver,
) where {Condensate}
    (s, D) = donor_coefficients(t, _pool(t, pools), q_min, Δt, f_k, solver)
    return α * s - D * q_vapor[Condensate]
end

"""
    _solve_2x2(A, b)

Return the solution `x` of `A x = b` for a `2 × 2` diagonal block `A` of the backward Euler
step in [`backward_euler_solve`](@ref), by Cramer's rule.

The block is `I/Δt - M` restricted to two species, with the decays `D ≥ 0` of
[`donor_coefficients`](@ref):

    A = [ 1/Δt + D₁    -D₂₁      ]
        [ -D₁₂         1/Δt + D₂ ]

Here `Dⱼ` is the total decay of species `j`, and `Dⱼᵢ ≤ Dⱼ` is the part of it transferred to
species `i`. Then `det A = (1/Δt + D₁)(1/Δt + D₂) - D₁₂ D₂₁ > 0`, so the closed form needs
no pivoting or check for a singular block.
"""
UT.@approx_ops @inline function _solve_2x2(A, b)
    det = muladd(-A[1, 2], A[2, 1], A[1, 1] * A[2, 2])  # one rounding for the difference
    return SA.SVector(
        (b[1] * A[2, 2] - A[1, 2] * b[2]) / det,
        (A[1, 1] * b[2] - A[2, 1] * b[1]) / det,
    )
end

"""
    backward_euler_solve(lin, q, α, Δt)

Return the species `q_new` at the end of a substep of width `Δt` that starts from the species
`q`, from the backward Euler step `(I/Δt - M) q_new = q/Δt + α e` of the
[`LinearizedTendency`](@ref) `lin`, with the source scaled by `α` [-].

For the 1-moment species, with the cloud species `c = (q_lcl, q_icl)` and the precipitation
species `p = (q_rai, q_sno)`, the step is block lower triangular:

    [ A_cc    0    ] [ q_new_c ]   [ b_c ]
    [ -M_pc   A_pp ] [ q_new_p ] = [ b_p ]

with `A = I/Δt - M` and `b = q/Δt + α e`. `M_pc` holds the transfers from the cloud to the
precipitation species, such as autoconversion and accretion. The step is then solved by
[`_solve_2x2`](@ref), first for `q_new_c` and then for `q_new_p`:

    A_cc q_new_c = b_c
    A_pp q_new_p = b_p + M_pc q_new_c

The solve assumes that the block `M_cp` from the precipitation to the cloud species is zero.
"""
UT.@approx_ops @inline function backward_euler_solve(
    (; M, e)::LinearizedTendency{Q},
    q::Q,
    α,
    Δt,
) where {Q <: Condensates1M}
    (c, p) = _cloud_and_precip_indices(Q)
    invΔt = one(eltype(q)) / Δt
    A = invΔt * SA.I - M
    b = α * e + invΔt * q

    q_cloud = _solve_2x2(A[c, c], b[c])
    M_pc = M[p, c]
    r = muladd.(M_pc[:, 1], q_cloud[1], muladd.(M_pc[:, 2], q_cloud[2], b[p]))  # b_p + M_pc q_new_c
    q_precip = _solve_2x2(A[p, p], r)

    return _from_cloud_and_precip(Q, q_cloud, q_precip)
end

"""
    ExponentialPropagator
    ExponentialPropagator(lin, Δt, D_sed = zero(lin.e))

Matrix functions of the solution in time of the [`LinearizedTendency`](@ref) `lin` of the
1-moment species over a substep of width `Δt`, for [`exponential_solve`](@ref). The optional
`D_sed` holds a further decay rate of each species [1/s], such as that of sedimentation out of
a cell, which is subtracted from the diagonal of `M`.

With the cloud species `c = (q_lcl, q_icl)` and the precipitation species
`p = (q_rai, q_sno)`, the system `dq/dt = M q + b` is block lower triangular:

    dc/dt = M_cc c + b_c
    dp/dt = M_pp p + M_pc c + b_p

The propagator holds `exp(Δt M)`, `φ₁(Δt M)` and `φ₂(Δt M)` of the `2 × 2` Metzler blocks
`M_cc` and `M_pp` (`ExponentialIntegrators.metzler_2x2_exp_phi1_phi2`) and the block `M_pc`
of the transfers from the cloud to the precipitation species. It assumes that the block `M_cp`
from the precipitation to the cloud species is zero.

# Fields
- `cloud`, `precip`: `(exp(Δt M), φ₁(Δt M), φ₂(Δt M))` of the blocks `M_cc` and `M_pp`.
- `M_pc`: transfers from the cloud to the precipitation species [1/s].
- `Δt`: width of the substep [s].
"""
struct ExponentialPropagator{Q, F, MT, FT}
    cloud::F
    precip::F
    M_pc::MT
    Δt::FT
end
@inline function ExponentialPropagator(
    lin::LinearizedTendency{Q}, Δt, D_sed = zero(lin.e),
) where {Q <: Condensates1M}
    (; M) = lin
    (c, p) = _cloud_and_precip_indices(Q)
    cloud = _metzler_block_functions(M[c, c], D_sed[c], Δt)
    precip = _metzler_block_functions(M[p, p], D_sed[p], Δt)
    M_pc = M[p, c]
    return ExponentialPropagator{Q, typeof(cloud), typeof(M_pc), typeof(Δt)}(cloud, precip, M_pc, Δt)
end

# indices of the cloud and of the precipitation species in the state type `Q`
@inline function _cloud_and_precip_indices(::Type{Q}) where {Q <: Condensates1M}
    to_index(s) = Base.fieldindex(Q, s)
    return (map(to_index, SA.SVector((:q_lcl, :q_icl))), map(to_index, SA.SVector((:q_rai, :q_sno))))
end

# state of the type `Q` from its cloud species `c = (q_lcl, q_icl)` and precipitation species
# `p = (q_rai, q_sno)`, in the order of the fields of `Condensates1M`
@inline _from_cloud_and_precip(::Type{Q}, c, p) where {Q <: Condensates1M} = Q(c[1], c[2], p[1], p[2])

# matrix functions of a `2 × 2` diagonal block of `M` with the further decays `D` of its two species; the
# off-diagonal entries of the block are part of the decay of their donor on the diagonal
@inline _metzler_block_functions(M, D, Δt) =
    EI.metzler_2x2_exp_phi1_phi2(-M[1, 1] + D[1], -M[2, 2] + D[2], M[2, 1], M[1, 2], Δt)

# end state and mean over the substep of `dy/dt = M y + b` from the matrix functions of `M`
@inline _exponential_block_solve((E, Φ₁, Φ₂), y, b, Δt) = (E * y + Δt * (Φ₁ * b), Φ₁ * y + Δt * (Φ₂ * b))

"""
    exponential_solve(propagator, q, b)

Return the species at the end of a substep that starts from the species `q`, and their mean
over the substep, `(q_new, q_mean)`, from the solution in time of `dq/dt = M q + b` with the
[`ExponentialPropagator`](@ref) of `M` and the constant source `b` [kg/kg/s].

The cloud species are integrated exactly:

    c_new = exp(Δt M_cc) c + Δt φ₁(Δt M_cc) b_c,    c_mean = φ₁(Δt M_cc) c + Δt φ₂(Δt M_cc) b_c.

The precipitation species are integrated exactly with the transfer from the cloud species at
its mean rate over the substep, `M_pc c_mean`, as a constant source. The species then change by
`q_new - q = Δt (M q_mean + b)`, so that the rates `D q_mean` of the terms
([`donor_rates`](@ref)) sum to the change of each species, and each transfer removes from its
donor what it adds to its receiver. All entries of the matrix functions are non-negative, so
the species stay non-negative for `q ≥ 0` and `b ≥ 0`. The solution is linear in `q` and `b`.
"""
@inline function exponential_solve(propagator::ExponentialPropagator{Q}, q::Q, b) where {Q <: Condensates1M}
    (; cloud, precip, M_pc, Δt) = propagator
    (c, p) = _cloud_and_precip_indices(Q)
    (c_new, c_mean) = _exponential_block_solve(cloud, q[c], b[c], Δt)
    b_p = muladd.(M_pc[:, 1], c_mean[1], muladd.(M_pc[:, 2], c_mean[2], b[p]))  # b_p + M_pc c_mean
    (p_new, p_mean) = _exponential_block_solve(precip, q[p], b_p, Δt)
    return (_from_cloud_and_precip(Q, c_new, p_new), _from_cloud_and_precip(Q, c_mean, p_mean))
end

"""
    exponential_solve_within_phase(lin, q, Δt, S_in = zero(q), D_sed = zero(q))

Return `(q_new, q_mean)` as [`exponential_solve`](@ref), for the transfers within a phase of
the [`LinearizedTendency`](@ref) `lin` alone: the terms that change phase and the sources of
`lin` are left out, so the step neither heats nor exchanges mass with the vapor. The optional
`S_in` and `D_sed` are a source [kg/kg/s] and a further decay rate [1/s] of each species, such
as the sedimentation into and out of a cell.

The two species of a pair (cloud liquid and cloud ice, rain and snow) differ in phase, so the
transfers within a phase go from a cloud species to the precipitation species of its phase,
and each species decays on its own: a cloud species at the sum of these transfers and of its
`D_sed`, a precipitation species at its `D_sed`. The precipitation species gain what the
cloud species lose to them, at its mean rate over the substep.
"""
@inline function exponential_solve_within_phase(
    (; M)::LinearizedTendency{Q}, q::Q, Δt, S_in = zero(q), D_sed = zero(q),
) where {Q <: Condensates1M}
    FT = eltype(q)
    (c, p) = _cloud_and_precip_indices(Q)
    is_ice = SA.SVector(map(_is_ice, fieldnames(Q)))
    M_pc = ifelse.(is_ice[p] .== is_ice[c]', M[p, c], zero(FT))  # transfers within a phase
    D_c = vec(sum(M_pc; dims = 1)) + D_sed[c]

    (c_new, c_mean) = _decay_solve(D_c, q[c], S_in[c], Δt)
    (p_new, p_mean) = _decay_solve(D_sed[p], q[p], S_in[p] + M_pc * c_mean, Δt)
    return (_from_cloud_and_precip(Q, c_new, p_new), _from_cloud_and_precip(Q, c_mean, p_mean))
end

# end state and mean over the substep of species `y` that each decay at their rate `D` and have the constant
# source `b`: `y_new = exp(-D Δt) y + Δt φ₁(-D Δt) b`, `y_mean = φ₁(-D Δt) y + Δt φ₂(-D Δt) b`
@inline function _decay_solve(D, y, b, Δt)
    f = map(EI.exp_phi1_phi2_neg, D * Δt)
    y_new = map((fi, yi, bi) -> fi[1] * yi + Δt * fi[2] * bi, f, y, b)
    y_mean = map((fi, yi, bi) -> fi[2] * yi + Δt * fi[3] * bi, f, y, b)
    return (y_new, y_mean)
end
