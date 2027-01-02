"""
    ExponentialIntegrators

Functions for the exact integration of linear decay systems `dq/dt = M q + b`
over a step: the scalar functions `exp(-x)`, `φ₁(-x)` and `φ₂(-x)` for `x ≥ 0`,
their derivatives and divided differences, and the exponential of a `2 × 2`
Metzler matrix with its `φ₁` and `φ₂` matrix functions.

With `φ₁(z) = (eᶻ - 1) / z` and `φ₂(z) = (eᶻ - 1 - z) / z²`, a species that
decays at the rate `D` and has the constant source `b` goes over a step of
width `Δt` from `q₀` to

    q(Δt) = exp(-x) q₀ + Δt φ₁(-x) b,    x = D Δt,

and its mean over the step is `q̄ = φ₁(-x) q₀ + Δt φ₂(-x) b`.

All functions are branch-free, take `ForwardDiff.Dual` arguments, and choose
their series lengths from the float type of their arguments.
"""
module ExponentialIntegrators

import ForwardDiff as FD
import StaticArrays as SA

import ..Utilities as UT

#####
##### Series about x = 0
#####

# The series below replace the closed forms for `x ≤ _series_cutoff`, where the
# closed forms of `φ₂`, `ψ₁` and `ψ₂` cancel. The number of terms leaves a
# truncation error below half a unit in the last place at the cutoff.
@inline _series_cutoff(::Type{Float32}) = 1.0f0
@inline _series_cutoff(::Type{FT}) where {FT} = FT(1 / 4)

const _N_TERMS_FLOAT32 = 10
const _N_TERMS = 12

# Coefficients of `Σₖ (-x)ᵏ (k + 1)ᵖ / (k + m)!` for `k = 0, …, n - 1`, rounded from exact rationals
_series(::Type{FT}, m, p, n) where {FT} =
    ntuple(k -> FT((-1)^(k - 1) * big(k)^p // factorial(big(k - 1 + m))), n)

# φ₁(-x) = Σ (-x)ᵏ / (k + 1)!,  φ₂(-x) = Σ (-x)ᵏ / (k + 2)!,
# ψ₁(x) = Σ (-x)ᵏ (k + 1) / (k + 2)!,  ψ₂(x) = Σ (-x)ᵏ (k + 1) / (k + 3)!
const _PHI1_FLOAT32 = _series(Float32, 1, 0, _N_TERMS_FLOAT32)
const _PHI2_FLOAT32 = _series(Float32, 2, 0, _N_TERMS_FLOAT32)
const _PSI1_FLOAT32 = _series(Float32, 2, 1, _N_TERMS_FLOAT32)
const _PSI2_FLOAT32 = _series(Float32, 3, 1, _N_TERMS_FLOAT32)
const _PHI1 = _series(Float64, 1, 0, _N_TERMS)
const _PHI2 = _series(Float64, 2, 0, _N_TERMS)
const _PSI1 = _series(Float64, 2, 1, _N_TERMS)
const _PSI2 = _series(Float64, 3, 1, _N_TERMS)

# The coefficients of a series are evaluated with `@inline evalpoly`.
# Without `@inline` at the call, `evalpoly` is a function call on a GPU, which loads the coefficients from memory.
@inline _phi1_series(::Type{Float32}) = _PHI1_FLOAT32
@inline _phi2_series(::Type{Float32}) = _PHI2_FLOAT32
@inline _psi1_series(::Type{Float32}) = _PSI1_FLOAT32
@inline _psi2_series(::Type{Float32}) = _PSI2_FLOAT32
@inline _phi1_series(::Type{FT}) where {FT} = map(FT, _PHI1)
@inline _phi2_series(::Type{FT}) where {FT} = map(FT, _PHI2)
@inline _psi1_series(::Type{FT}) where {FT} = map(FT, _PSI1)
@inline _psi2_series(::Type{FT}) where {FT} = map(FT, _PSI2)

# Value of a number for the comparisons in this module. Two `ForwardDiff.Dual`s with equal values
# are ordered by their partials (`Dual(0, 1) > Dual(0, 0)`), so the conditions compare the values.
@inline _value(x::Real) = x
@inline _value(x::FD.Dual) = _value(FD.value(x))

# `x` for `x ≥ 0` and zero otherwise; at `x = 0` it returns `x`, which keeps the partials of a `Dual`
@inline _nonneg(x) = ifelse(_value(x) < 0, zero(x), x)

# `1 - exp(-x)` for `x` above the series cutoff, where `e = exp(-x)`. In `Float32` the cutoff is 1 and
# the difference from `e` is exact to a unit in the last place, so one exponential gives both values.
@inline _one_minus_exp_neg(::Type{Float32}, x, e) = one(e) - e
@inline _one_minus_exp_neg(::Type{FT}, x, e) where {FT} = -expm1(-x)

#####
##### Scalar functions
#####

"""
    phi1_neg(x)

Compute `φ₁(-x) = (1 - exp(-x)) / x` for `x ≥ 0`: the mean over a step of the decay
`exp(-x s)`, `0 ≤ s ≤ 1`. Tends to `1 - x/2` for `x → 0` and to `1/x` for
`x ≫ 1`. Negative `x` are treated as zero.

The value is `-expm1(-x) / x`, with a relative error below 2 units in the last place. The
derivative of a `ForwardDiff.Dual` argument is `-ψ₁(x)`
([`psi1_psi2_neg`](@ref)); the derivative of the quotient cancels for small `x`.
"""
@inline function phi1_neg(x::Real)
    x = _nonneg(x)
    is_small = x <= eps(one(x))  # φ₁ rounds to 1 here
    x_safe = ifelse(is_small, one(x), x)
    return ifelse(is_small, one(x), -expm1(-x_safe) / x_safe)
end
@inline function phi1_neg(x::FD.Dual{T}) where {T}
    v = FD.value(x)
    is_negative = _value(v) < 0
    dphi1 = ifelse(is_negative, zero(v), -psi1_psi2_neg(v)[1])
    return FD.Dual{T}(phi1_neg(v), dphi1 * FD.partials(x))
end

"""
    exp_phi1_phi2_neg(x)

Return `(exp(-x), φ₁(-x), φ₂(-x))` for `x ≥ 0`, with

    φ₁(-x) = (1 - exp(-x)) / x,    φ₂(-x) = (x - 1 + exp(-x)) / x² = (1 - φ₁(-x)) / x.

`φ₂(-x)` tends to `1/2 - x/6` for `x → 0` and to `1/x` for `x ≫ 1`. Negative
`x` are treated as zero. The three values share one exponential in `Float32`.

A power series is used for `x` up to 1 in `Float32` and up to 1/4 otherwise,
and the closed forms above it. The relative errors against `BigFloat`
references are below 2 units in the last place for `φ₁` and 3 for `φ₂` in
`Float32`, and below 2 and 8 in `Float64` (the closed form of `φ₂` cancels at
the cutoff).
"""
@inline function exp_phi1_phi2_neg(x)
    x = _nonneg(x)
    e = exp(-x)
    return (e, _phi1_phi2_neg(x, e)...)
end

# `(φ₁(-x), φ₂(-x))` for `x ≥ 0`, given `e = exp(-x)`
@inline function _phi1_phi2_neg(x, e)
    FT = UT.real_float_type(typeof(x))
    cutoff = _series_cutoff(FT)
    is_near = _value(x) <= cutoff
    x_near = ifelse(is_near, x, oftype(x, cutoff))  # argument of the series
    x_far = ifelse(is_near, oftype(x, cutoff), x)   # argument of the closed forms
    inv_x_far = inv(x_far)
    p1_far = _one_minus_exp_neg(FT, x_far, e) * inv_x_far  # `e` is `exp(-x_far)` where this is selected
    p2_far = (one(x) - p1_far) * inv_x_far
    p1 = ifelse(is_near, @inline(evalpoly(x_near, _phi1_series(FT))), p1_far)
    p2 = ifelse(is_near, @inline(evalpoly(x_near, _phi2_series(FT))), p2_far)
    return (p1, p2)
end

"""
    phi2_neg(x)

Compute `φ₂(-x) = (x - 1 + exp(-x)) / x²` for `x ≥ 0`; see [`exp_phi1_phi2_neg`](@ref).
"""
@inline phi2_neg(x) = exp_phi1_phi2_neg(x)[3]

"""
    psi1_psi2_neg(x)

Return `(ψ₁(x), ψ₂(x))` for `x ≥ 0`, the negative derivatives of `φ₁(-x)` and
`φ₂(-x)` with respect to `x`:

    ψ₁(x) = (φ₁(-x) - exp(-x)) / x,    ψ₂(x) = (φ₂(-x) - ψ₁(x)) / x.

Both are positive and decreasing, with `ψ₁(0) = 1/2` and `ψ₂(0) = 1/6`. Negative
`x` are treated as zero.

The closed forms cancel at the series cutoff of
[`exp_phi1_phi2_neg`](@ref). The relative errors against `BigFloat` references
are below 5 units in the last place for `ψ₁` and 22 for `ψ₂` in `Float32`, and
below 10 and 200 in `Float64`.
"""
@inline function psi1_psi2_neg(x)
    FT = UT.real_float_type(typeof(x))
    x = _nonneg(x)
    cutoff = _series_cutoff(FT)
    is_near = _value(x) <= cutoff
    x_near = ifelse(is_near, x, oftype(x, cutoff))
    x_far = ifelse(is_near, oftype(x, cutoff), x)
    e_far = exp(-x_far)
    inv_x_far = inv(x_far)
    p1_far = _one_minus_exp_neg(FT, x_far, e_far) * inv_x_far
    p2_far = (one(x) - p1_far) * inv_x_far
    psi1_far = _nonneg(p1_far - e_far) * inv_x_far
    psi2_far = _nonneg(p2_far - psi1_far) * inv_x_far
    psi1 = ifelse(is_near, @inline(evalpoly(x_near, _psi1_series(FT))), psi1_far)
    psi2 = ifelse(is_near, @inline(evalpoly(x_near, _psi2_series(FT))), psi2_far)
    return (psi1, psi2)
end

#####
##### Divided differences
#####

# Number of terms of the series of the divided difference of φ₂ for arguments up to 1/2: the
# truncation error is below half a unit in the last place of its leading term 1/6
@inline _dd_phi2_n_terms(::Type{Float32}) = 8
@inline _dd_phi2_n_terms(::Type{FT}) where {FT} = 14

# Divided difference of φ₂ from its power series,
# `Σₖ (-1)ᵏ⁺¹ hₖ₋₁(u, v) / (k + 2)!` for `k ≥ 1`, with the complete homogeneous symmetric
# polynomials `hₖ(u, v) = Σⱼ uʲ vᵏ⁻ʲ = v hₖ₋₁ + uᵏ`
@inline function _dd_phi2_series(u, v)
    FT = UT.real_float_type(UT.promote_typeof(u, v))
    h = one(u)        # h₀
    u_pow = u         # u¹
    coeff = FT(1 / 6)  # (-1)ᵏ⁺¹ / (k + 2)!
    acc = coeff * h
    for k in 2:_dd_phi2_n_terms(FT)
        h = muladd(v, h, u_pow)
        u_pow *= u
        coeff /= -FT(k + 2)
        acc = muladd(coeff, h, acc)
    end
    return acc
end

"""
    dd_exp_phi1_phi2_neg(u, v)

Return the values `(exp(-u), φ₁(-u), φ₂(-u))`, `(exp(-v), φ₁(-v), φ₂(-v))` and
the divided differences

    (f(-u) - f(-v)) / (v - u),    f ∈ (exp, φ₁, φ₂),

for `u, v ≥ 0`, as `(f_u, f_v, dd)`. The divided differences are symmetric in
`u` and `v`, non-negative, and continuous at `u = v`, where they are the
negative derivatives `(exp(-u), ψ₁(u), ψ₂(u))`.

With `lo ≤ hi` the sorted arguments and `h = hi - lo`, the differences are
evaluated without cancellation:
- `exp`: `exp(-lo) φ₁(-h)`.
- `φ₁`: `(lo (φ₁(-lo) φ₁(-h) - φ₂(-lo)) + h φ₂(-h)) / hi` for `hi ≤ 1`, and
  `(φ₁(-lo) - exp(-lo) φ₁(-h)) / hi` otherwise.
- `φ₂`: a power series for `hi ≤ 1/2`, and `(φ₂(-lo) - dd_φ₁) / hi` otherwise.

The three sets of values share the two exponentials `exp(-u)` and `exp(-v)` in `Float32`.

The relative errors against `BigFloat` references are below 3, 6 and 28 units
in the last place in `Float32`, and below 3, 12 and 76 in `Float64`.
"""
@inline function dd_exp_phi1_phi2_neg(u, v)
    u, v = promote(_nonneg(u), _nonneg(v))
    FT = UT.real_float_type(typeof(u))
    f_u = exp_phi1_phi2_neg(u)
    f_v = exp_phi1_phi2_neg(v)
    is_sorted = _value(u) <= _value(v)
    lo = ifelse(is_sorted, u, v)
    hi = ifelse(is_sorted, v, u)
    (e_lo, p1_lo, p2_lo) = ifelse(is_sorted, f_u, f_v)
    (e_hi, _, _) = ifelse(is_sorted, f_v, f_u)
    h = hi - lo
    # exp(-h) as the ratio of the two exponentials. It enters φ₁(-h) and φ₂(-h) above the series cutoff
    # in `Float32`; where exp(-lo) has underflowed, the differences below do not depend on φ₁(-h).
    e_h = e_hi / ifelse(_value(e_lo) > 0, e_lo, one(e_lo))
    (p1_h, p2_h) = _phi1_phi2_neg(h, e_h)

    dd_e = e_lo * p1_h

    # Guard against `inv(hi)` overflowing to `Inf` for subnormal `hi`: for `hi ≤ eps(FT)`,
    # the first-order Taylor expansion `1/2 - (u + v)/6` is accurate to below 1 ulp (and its
    # derivative is exact without cancellation).
    is_small = _value(hi) <= eps(FT)
    inv_hi = inv(ifelse(is_small, one(hi), hi))
    dd_p1_near = (lo * (p1_lo * p1_h - p2_lo) + h * p2_h) * inv_hi
    dd_p1_far = _nonneg(p1_lo - dd_e) * inv_hi
    dd_p1 = ifelse(_value(hi) <= 1, dd_p1_near, dd_p1_far)
    dd_p1 = ifelse(is_small, one(hi) / 2 - (u + v) / 6, dd_p1)

    dd_p2_far = _nonneg(p2_lo - dd_p1) * inv_hi
    dd_p2 = ifelse(2 * _value(hi) <= 1, _dd_phi2_series(lo, hi), dd_p2_far)

    return (f_u, f_v, (dd_e, dd_p1, dd_p2))
end

"""
    dd_phi1_neg(u, v, p1_u, p1_v)

Compute the divided difference `(φ₁(-u) - φ₁(-v)) / (v - u)` for `u, v ≥ 0`, given `p1_u = φ₁(-u)` and `p1_v = φ₁(-v)`.

This function needs no exponential, but it is accurate only in a product with `u` or `v`:

- The products of the difference with `u` and `v` have an absolute error below 3 `eps` in `Float32` and 8 in `Float64`.
- The difference alone has a large relative error for small arguments.
  Where it must be accurate, use [`dd_exp_phi1_phi2_neg`](@ref).

With `lo ≤ hi` the sorted arguments and `h = hi - lo`, the difference is `(φ₁(-lo) - exp(-lo) φ₁(-h)) / hi`.
For `ForwardDiff.Dual` arguments, the value is that of `dd_exp_phi1_phi2_neg`,
because the derivative of the closed form cancels for small `hi`.
"""
@inline function dd_phi1_neg(u, v, p1_u, p1_v)
    (u, v, p1_u, p1_v) = promote(u, v, p1_u, p1_v)
    T = typeof(u)
    T <: FD.Dual && return dd_exp_phi1_phi2_neg(u, v)[3][2]
    is_sorted = u <= v
    (lo, hi) = ifelse(is_sorted, (u, v), (v, u))
    (p1_lo, p1_hi) = ifelse(is_sorted, (p1_u, p1_v), (p1_v, p1_u))
    (e_lo, e_hi) = (1 - lo * p1_lo, 1 - hi * p1_hi)  # exp(-x) = 1 - x φ₁(-x)
    # exp(-lo) φ₁(-h): the series of φ₁ for small h, and (exp(-lo) - exp(-hi)) / h otherwise
    h = hi - lo
    cutoff = _series_cutoff(T)
    is_near = h <= cutoff
    near = e_lo * @inline(evalpoly(ifelse(is_near, h, cutoff), _phi1_series(T)))
    far = (e_lo - e_hi) / ifelse(is_near, cutoff, h)
    is_small = hi <= eps(T)
    dd = _nonneg(p1_lo - ifelse(is_near, near, far)) / ifelse(is_small, one(hi), hi)
    return ifelse(is_small, one(hi) / 2, dd)
end

#####
##### 2 × 2 Metzler matrix functions
#####

"""
    metzler_det(D1, D2, D12, D21)

Compute the determinant `D1 D2 - D12 D21` of the `2 × 2` matrix of
[`metzler_2x2_exp_phi1_phi2`](@ref) for non-negative rates.

When each transfer is part of the decay of its donor (`D12 ≤ D1` and
`D21 ≤ D2`), or each is bounded by the decay of its receiver, the determinant is
a sum of non-negative products of differences of the rates. It is then
non-negative and has a small relative error also where the two products nearly
cancel.
"""
@inline function metzler_det(D1, D2, D12, D21)
    (d1, d2, d12, d21) = promote(_nonneg(D1), _nonneg(D2), _nonneg(D12), _nonneg(D21))
    det_donor = (d1 - d12) * d2 + d12 * (d2 - d21)
    det_receiver = (d1 - d21) * d2 + d21 * (d2 - d12)
    det_general = _nonneg(muladd(d1, d2, -(d12 * d21)))
    is_donor = (_value(d1) >= _value(d12)) & (_value(d2) >= _value(d21))
    is_receiver = (_value(d1) >= _value(d21)) & (_value(d2) >= _value(d12))
    return ifelse(is_donor, det_donor, ifelse(is_receiver, det_receiver, det_general))
end

"""
    metzler_2x2_exp_phi1_phi2(D1, D2, D12, D21, Δt, det = metzler_det(D1, D2, D12, D21))
    metzler_2x2_exp_phi1_phi2(M::SMatrix{2, 2}, Δt)

Return `(exp(Δt M), φ₁(Δt M), φ₂(Δt M))`, each an `SMatrix{2, 2}`, for the
Metzler matrix

    M = [ -D1    D21 ]
        [  D12   -D2 ]

with non-negative rates [1/s] and real, non-positive eigenvalues
(`D1 D2 ≥ D12 D21`): `D1` and `D2` are the decay rates of two species, `D12` is
the rate of transfer from species 1 to species 2, and `D21` that from species 2
to species 1. Negative rates are treated as zero.

With them, the system `dq/dt = M q + b` with the constant source `b` goes over
a step of width `Δt` from `q₀` to `q(Δt) = exp(Δt M) q₀ + Δt φ₁(Δt M) b`, and
its mean over the step is `q̄ = φ₁(Δt M) q₀ + Δt φ₂(Δt M) b`, so that
`q(Δt) - q₀ = Δt (M q̄ + b)`.

The matrix functions are evaluated from the eigenvalues `-x₋ ≥ -x₊` of `Δt M`:
the diagonal entries are convex combinations of `f(-x₋)` and `f(-x₊)`, and the
off-diagonal entries are the divided difference of `f` times the transfer
([`dd_exp_phi1_phi2_neg`](@ref)). All entries are therefore non-negative and
finite, also for equal eigenvalues, for `M = 0`, and for `Δt ‖M‖ ≫ 1`. If one
transfer is zero, the eigenvalues are the decay rates themselves. Otherwise,
`x₊` is the sum of non-negative terms and `x₋ = Δt² det / x₊`.

The derivatives of `ForwardDiff.Dual` arguments are those of the matrix
functions, except with respect to the transfers at a matrix with equal decay
rates and at most one transfer, where the eigenvalues have no derivative.

`det` is the determinant of `M` [1/s²]. The default [`metzler_det`](@ref) has a
small relative error when each transfer is part of the decay of its donor. For
other matrices, a `det` from an expression without cancellation keeps the
slow eigenvalue accurate.
"""
@inline function metzler_2x2_exp_phi1_phi2(D1, D2, D12, D21, Δt, det = metzler_det(D1, D2, D12, D21))
    (D1, D2, D12, D21, Δt, det) = promote(D1, D2, D12, D21, Δt, det)
    a1 = _nonneg(D1 * Δt)
    a2 = _nonneg(D2 * Δt)
    b21 = _nonneg(D12 * Δt)  # entry [2, 1] of Δt M
    b12 = _nonneg(D21 * Δt)  # entry [1, 2] of Δt M

    # Eigenvalues -x₊ ≤ -x₋ of Δt M: x± = (a1 + a2)/2 ± δ, with δ² = d² + b12 b21 and d = (a1 - a2)/2
    d = (a1 - a2) / 2
    abs_d = abs(d)
    off = b12 * b21
    has_off = _value(off) > 0
    has_d = _value(abs_d) > 0
    sqrt_off = ifelse(has_off, sqrt(ifelse(has_off, off, one(off))), zero(off))
    # δ = hypot(d, √off), scaled by the larger of the two so that neither square underflows.
    # Guarding `δ_d` on `has_off` avoids dividing by subnormal `abs_d` when `off = 0`; when
    # `has_off` and `|d| ≥ √off`, `|d| ≥ √nextfloat(0) ≫ floatmin(FT)`, so dividing by `d_safe`
    # cannot overflow.
    d_safe = ifelse(has_d, abs_d, one(d))
    δ_d = ifelse(has_off, abs_d * sqrt(one(off) + (off / d_safe) / d_safe), abs_d)
    δ_off = sqrt_off * sqrt(one(off) + (abs_d / ifelse(has_off, sqrt_off, one(off)))^2)
    δ = ifelse(_value(abs_d) >= _value(sqrt_off), δ_d, δ_off)
    # equal decay rates and no two-way transfer: one eigenvalue, the decay rate
    is_degenerate = !(_value(δ) > 0)
    δ_minus_abs_d = off / ifelse(is_degenerate, one(δ), δ + abs_d)  # δ - |d| without cancellation

    # x₊ is the faster decay rate plus δ - |d|. x₋ follows from the determinant x₋ x₊ where it
    # would cancel, and is the slower decay rate minus δ - |d| = 0 without a two-way transfer.
    is_first_faster = _value(d) >= 0
    x_plus = ifelse(is_first_faster, a1, a2) + δ_minus_abs_d
    x_minus_det = _nonneg(det) * Δt / ifelse(has_off, x_plus, one(x_plus)) * Δt
    x_minus = ifelse(
        has_off,
        ifelse(_value(x_minus_det) < _value(x_plus), x_minus_det, x_plus),
        ifelse(is_first_faster, a2, a1) - δ_minus_abs_d,
    )

    # Diagonal entries `((δ ± |d|) / 2δ) f(-x₋) + ((δ ∓ |d|) / 2δ) f(-x₊)` rewritten using
    # `f(-x₋) - f(-x₊) = 2δ dd_f` as `f(-x₊) + (δ - |d|) dd_f` (faster species) and
    # `f(-x₋) - (δ - |d|) dd_f` (slower species). Avoiding the division by `2δ` keeps both values
    # and `ForwardDiff.Dual` derivatives finite for subnormal `δ` and preserves the exact off-diagonal
    # transfer derivative at `off = 0` via `δ_minus_abs_d`.
    (f_minus, f_plus, dd) = dd_exp_phi1_phi2_neg(x_minus, x_plus)
    return map(f_minus, f_plus, dd) do f_m, f_p, dd_f
        shift = δ_minus_abs_d * dd_f
        diag_fast = f_p + shift
        diag_slow = f_m - shift
        d11 = ifelse(is_first_faster, diag_fast, diag_slow)
        d22 = ifelse(is_first_faster, diag_slow, diag_fast)
        SA.SMatrix{2, 2}(d11, dd_f * b21, dd_f * b12, d22)
    end
end
@inline metzler_2x2_exp_phi1_phi2(M::SA.SMatrix{2, 2}, Δt) =
    metzler_2x2_exp_phi1_phi2(-M[1, 1], -M[2, 2], M[2, 1], M[1, 2], Δt)

end # module ExponentialIntegrators
