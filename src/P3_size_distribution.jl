### ------------------------------------------------ ###
### ----- Obtaining P3 distribution parameters ----- ###
### ------------------------------------------------ ###

"""
    loggamma_inc_moment(D₁, D₂, μ, logλ, [k = 0], [scale = 1])

Compute `log(Iᵏ)` where `Iᵏ` is the following integral:

    ``I^k = ∫_{D₁}^{D₂} G(D) D^k dD``

 ``G(D) ≡ D^μ e^{-λD}`` is the (unnormalized) gamma kernel, and `k` is an arbitrary exponent.

 If `scale` is provided, `log(scale ⋅ Iᵏ)` is returned.

 With appropriate scaling, we can compute useful quantities like:
 - the `k`-th moment of the ice PSD,
    ``M^k = N₀ I^k``
 - combined power law and moment weighted integrals,
    ``∫_{D₁}^{D₂} (aD^b) D^n K(D) dD ≡ a I^(b + n)``

# Arguments
 - `D₁`: The minimum diameter [`m`]
 - `D₂`: The maximum diameter [`m`]
 - `μ`: The PSD shape parameter [`-`]
 - `logλ`: The log of the PSD slope parameter [`log(1/m)`]
 - `k`: An arbitrary exponent [`-`], default is `0`
 - `scale`: The scale factor [`-`], default is `1`

# Extended help
 ## Implementation details
 We can write `∫_D₁^D₂ G(D) D^k dD`, where `G(D) = D^μ e^{-λD}` as:
    `∫_D₁^∞ G(D) D^k dD - ∫_D₂^∞ G(D) D^k dD`
 with the transformation `x = λD`, and `z = μ+k+1`, each term can be written as:
    `∫_{Dᵢ}^∞ G(D) D^k dD = ∫_{λDᵢ}^∞ x^z e^{-x} dx / λ^z = Γ(z, λDᵢ) / λ^z`
 where `Γ(z, λDᵢ) = q ⋅ Γ(z)` and `q` is the incomplete gamma function ratio given by
    `(_, q) = UT.gamma_inc(z, x)`.
 This means that the integral `∫_{Dᵢ}^∞ G(D) D^k dD` is computed as:
    `Γ(z) ⋅ q / λ^z`
 The full integral from `D₁` to `D₂` is then:
    `Γ(z) ⋅ (q_D₁ - q_D₂) / λ^z`
 In log-space, this is:
    `- z log(λ) + logΓ(z) + log(q_D₁ - q_D₂)`
"""
function loggamma_inc_moment(D₁, D₂, μ, logλ, k = 0, scale = 1)
    FT = UT.promote_typeof(D₁, D₂, μ, logλ)
    D₁ < D₂ || return FT(-Inf)  # an empty segment
    z = k + μ + 1
    # `λ⋅D ≡ xexpy(D, logλ) ≡ D * exp(logλ)` (numerically stable)
    x1 = LogExpFunctions.xexpy(D₁, logλ)
    x2 = LogExpFunctions.xexpy(D₂, logλ)
    (p1, q1) = UT.gamma_inc(z, x1)
    (p2, q2) = UT.gamma_inc(z, x2)
    Δq = x2 < z + 1 ? p2 - p1 : q1 - q2
    # `Δq ≥ 0` analytically but can round below zero. The floor keeps `log(Δq)` and its
    # derivative finite.
    Δq = max(Δq, floatmin(FT))
    return -z * logλ + SF.loggamma(z) + log(Δq) + log(FT(scale))
end

"""
    loggamma_moment(μ, logλ)

Compute `log(∫_0^∞ D^μ e^{-λD} dD)`, which is `log(Ñ / N₀)` for the size distribution `N′(D) = N₀ D^μ e^{-λD}`.

# Arguments
 - `μ`: The PSD shape parameter [`-`]
 - `logλ`: The log of the PSD slope parameter [`log(1/m)`]
"""
loggamma_moment(μ, logλ) = SF.loggamma(μ + 1) - (μ + 1) * logλ

"""
    get_μ(slope, logλ)

Compute the shape parameter μ.

# Arguments
- `slope`: [`CMP.SlopeLaw`](@ref)
- `logλ`: The log of the slope parameter [log(1/m)]
"""
get_μ((; a, b, c, μ_max)::CMP.SlopePowerLaw, logλ) = clamp(a * exp(logλ)^b - c, 0, μ_max)
function get_μ((; a, b, c, μ_max, κ)::CMP.SmoothSlopePowerLaw, logλ)
    p = a * exp(logλ)^b - c
    μ_nonneg = LogExpFunctions.log1pexp(κ * p) / κ  # a smooth `max(p, 0)`
    return μ_max - LogExpFunctions.log1pexp(κ * (μ_max - μ_nonneg)) / κ  # a smooth `min(μ_nonneg, μ_max)`
end
get_μ((; μ)::CMP.SlopeConstant, logλ...) = μ

"""
    logmass_gamma_moment(regimes, μ, logλ; n = 0)

Compute `log(∫_0^∞ Dⁿ m(D) D^μ e^{-λD} dD)` for the particle mass `m(D)` of [`ice_mass`](@ref).

For the size distribution `N′(D) = N₀ D^μ e^{-λD}`, it is
- `log(L / N₀)` for `n = 0`,
- `log(D_m L / N₀)` for `n = 1`, with the mass-weighted mean size of [`D_m`](@ref).

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref)
- `μ`: The shape parameter [`-`]
- `logλ`: The log of the slope parameter [log(1/m)]

# Keyword arguments
- `n`: The order of the moment, default is `0`
"""
function logmass_gamma_moment(regimes, μ, logλ; n = 0)
    bnds = segment_boundaries(regimes)
    moments = UU.unrolled_map(subintervals(bnds)) do (D_lo, D_hi)
        (a, b) = ice_mass_coeffs(regimes, (D_lo + D_hi) / 2)
        loggamma_inc_moment(D_lo, D_hi, μ, logλ, b + n, a)
    end
    return UT.unrolled_logsumexp(moments)
end

"""
    logLdivN(regimes, logλ, μ_law)

Compute `log(m̄) = log(L / Ñ)`, the log of the mean particle mass [log(kg)] of ice with the slope `λ = exp(logλ)`.

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref)
- `logλ`: The log of the slope parameter [log(1/m)]
- `μ_law`: The law of the shape parameter `μ`, a [`CMP.SlopeLaw`](@ref)
"""
function logLdivN(regimes, logλ, μ_law)
    μ = get_μ(μ_law, logλ)
    logLdivN₀ = logmass_gamma_moment(regimes, μ, logλ; n = 0)
    logNdivN₀ = loggamma_moment(μ, logλ)
    return logLdivN₀ - logNdivN₀
end

"""
    FixedIterations{FT}()

A `RootSolvers.AbstractTolerance` whose convergence predicate is always `false`.

The solver stops at the iteration budget instead of at a tolerance. This bounds
the cost of a GPU warp by the budget for every input. `BrentsMethod` still returns
early when the residual is exactly zero, which leaves the result unchanged. A tighter
initial bracket improves accuracy but not the budget. Each caller sets its own budget.
"""
struct FixedIterations{FT} <: RS.AbstractTolerance{FT} end
@inline (::FixedIterations)(x1, x2, y) = false

"""
    logλ_bounds(μ_law, D_eq)
    logλ_bounds(category)

Return the smallest and the largest `logλ` [log(1/m)] between which [`solve_shape`](@ref) searches for the slope of the ice.

- The smallest is 2.
  With the default slope law, unrimed ice of this slope has a mean mass of 5e-4 kg,
  above the default largest mean mass `m_max` of 1e-4 kg.
  For a state with a mean mass above that of this slope, the search returns this bound.
- The largest is that of solid ice spheres, `λ = ((μ + 1) (μ + 2) (μ + 3))^(1/3) / D_eq`,
  with the largest shape parameter `μ` of the law.
  Ice of the same mean mass has at most this slope, because it is at most as dense as solid ice.

For a category, `D_eq` is that of its smallest mean mass, which gives the largest slope.

# Arguments
- `μ_law`: The law of the shape parameter `μ`, a [`CMP.SlopeLaw`](@ref)
- `D_eq`: [`SD.equivalent_diameter`](@ref) of the mean particle mass [m]
- `category`: [`CMP.ParticleCategory`](@ref) of the ice
"""
@inline function logλ_bounds(μ_law, D_eq)
    μ = _largest_μ(μ_law)
    return (2 * one(D_eq), log(cbrt((μ + 1) * (μ + 2) * (μ + 3)) / D_eq))
end
logλ_bounds((; particle, shape, limits)) = logλ_bounds(shape.μ_law, SD.equivalent_diameter(particle, limits.m_min))

@inline _largest_μ((; μ_max)::Union{CMP.SlopePowerLaw, CMP.SmoothSlopePowerLaw}) = μ_max
@inline _largest_μ((; μ)::CMP.SlopeConstant) = μ

# The `logλ` in `[lo, hi]` at which the log of the mean particle mass is `logm̄`.
# If `logm̄` is not between its values at `lo` and `hi`, the result is the bound with the nearer value.
function _solve_logλ(regimes, μ_law, logm̄::FT, lo::FT, hi::FT) where {FT}
    shape_problem(logλ) = logLdivN(regimes, logλ, μ_law) - logm̄
    f_lo, f_hi = shape_problem(lo), shape_problem(hi)
    if !isfinite(f_lo) || !isfinite(f_hi) || f_lo * f_hi > 0
        return abs(f_lo) ≤ abs(f_hi) ? lo : hi
    end

    # A fixed budget instead of a tolerance bounds the GPU cost. 18 iterations reach the rounding
    # floor of `logLdivN` in both precisions, including the flat stretch and the knee of the
    # `μ` ramp; `test/microphysics/p3_tests.jl` asserts the residual.
    maxiters = 18
    sol = RS.find_zero(
        shape_problem,
        RS.BrentsMethod(lo, hi),
        RS.CompactSolution(),
        FixedIterations{FT}(),
        maxiters,
    )
    return sol.root  # logλ
end
