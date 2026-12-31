
# Quadrature rules (`QuadratureRule`, `ChebyshevGauss`, `GaussLegendre`,
# `integrate`, `subintervals`, and the `node`/`weight`/`inv_weight_fun`
# accessors) live in the `Quadrature` module. It is included before
# `Parameters` so a constructed rule can be stored on a parameter struct and
# shipped to GPU kernels rather than rebuilt in-kernel. The names are imported
# and re-exported in `P3.jl`.

"""
    integral_bounds(regimes, d; p, moment_order = 0)

Compute the integration bounds for the moments of the P3 size distribution.

The moments are

    Mⁿ = ∫_a^b Dⁿ * N′(D) dD = N₀ * ∫_a^b Dⁿ D^μ * exp(-λ * D) dD

 where `Mⁿ` is the `n`-th moment of the size distribution.
 Here `n ≡ moment_order` and `a` and `b` are the integration bounds.
 For a proper moment, `a=0` and `b=∞`. For the numerical integration, `a` and `b`
 are determined by this function.

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref)
- `d`: `IceDistribution` built with a quadrature rule
- `p`: The integration bounds are set to the `p`-th and `1-p`-th quantiles of the size distribution.
- `moment_order`: For integrands proportional to moments of the size distribution,
    `moment_order` can be used to indicate the order of the moment.
    May provide more accurate bounds; thus more accurate integration.
    Default: `moment_order = 0`.

# Returns
- `bnds`: The integration bounds (a `Tuple`), for use in numerical integration (c.f. [`integrate`](@ref)).
"""
@inline function integral_bounds(regimes, d; p, moment_order = 0)
    FT = eltype(regimes)
    (; μ) = SD.normalized_distribution(d)
    # Get reduced lower and upper bounds from quantiles
    k = μ + moment_order
    λ = FD.value(SD.slope(d))
    # quantiles of the gamma distribution `D^k exp(-λ D)`
    D_min = UT.gamma_inc_inv(k + 1, FT(p), 1 - FT(p)) / λ
    D_max = UT.gamma_inc_inv(k + 1, FT(1 - p), 1 - FT(1 - p)) / λ

    # Only integrate up to the maximum diameter, `D_max`, including intermediate thresholds
    # If `F_rim` is very close to 1, `D_cr` may be greater than `D_max`, in which case it is disregarded.
    bnds = segment_boundaries(regimes, D_min, D_max)
    # A breakpoint at the decay scale of the size distribution keeps each subinterval resolvable
    # at low order
    D_e = clamp(3 / λ, D_min, D_max)
    return insert_breakpoints(bnds, (D_e,))
end

"""
    insert_breakpoints(bnds, Ds)

Return the integration bounds `bnds` with the diameters `Ds` inserted, in ascending order.

Each diameter in `Ds` must lie in `[first(bnds), last(bnds)]`.
"""
@inline insert_breakpoints(bnds, Ds) = Tuple(SA.sort(SA.SVector(bnds..., Ds...)))

"""
    velocity_integral_bounds(regimes, d, v_term; p)

Compute the integration bounds for a velocity-weighted P3 integral.

This function returns the same integration bounds as [`integral_bounds`](@ref),
  but with additional breakpoints that a terminal-velocity closure `v_term` may introduce,
  see [`velocity_breakpoints`](@ref).

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref)
- `d`: `IceDistribution` built with a quadrature rule
- `v_term`: terminal-velocity closure, see [`ice_particle_terminal_velocity`](@ref)

See [`integral_bounds`](@ref) for the keyword argument `p` and the return value.
"""
function velocity_integral_bounds(regimes, d, v_term::V; p) where {V}
    bnds = integral_bounds(regimes, d; p)
    D_min, D_max = first(bnds), last(bnds)
    breaks = map(D -> clamp(oftype(D_min, D), D_min, D_max), velocity_breakpoints(v_term))
    return insert_breakpoints(bnds, breaks)
end

"""
    ice_integral_quantile(FT)

Return the fraction `p` of the ice particles that the fall speed and ventilation integrals leave out at each end of the size distribution.

The bounds follow from `p` with [`velocity_integral_bounds`](@ref).
The quadrature and the tables of these integrals use the same `p`.
"""
ice_integral_quantile(::Type{FT}) where {FT} = UT.real_float_type(FT)(1e-6)

"""
    D_m(d::IceDistribution)

Return the mass-weighted mean size `∫ D m(D) N′(D) dD / ∫ m(D) N′(D) dD` [m] of the ice, or zero without ice.

`d` must be built with a quadrature rule, because a distribution built for lookup tables does not have the slope.
"""
function D_m(d::IceDistribution)
    regimes = size_regimes(d.particle)
    (; μ) = SD.normalized_distribution(d)
    logλ = log(FD.value(SD.slope(d)))
    log_∫DmN′ = logmass_gamma_moment(regimes, μ, logλ; n = 1)  # log(∫ D m(D) N′(D) dD / N₀)
    log_∫mN′ = logmass_gamma_moment(regimes, μ, logλ; n = 0)   # log(∫ m(D) N′(D) dD / N₀)
    D = exp(log_∫DmN′ - log_∫mN′)
    return ifelse(UT.is_absent(d), zero(D), D)
end
