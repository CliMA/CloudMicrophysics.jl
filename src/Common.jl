"""
    Common

Module for functions shared by different parameterizations.
"""
module Common

import SpecialFunctions as SF
import LogExpFunctions as LEF
using UnrolledUtilities

import ..Parameters as CMP
import ..ThermodynamicsInterface as TDI
import ..Utilities as UT
const HPS = CMP.H2SO4SolutionParameters

export G_func_liquid
export G_func_ice
export H2SO4_soln_saturation_vapor_pressure
export a_w_xT
export a_w_eT
export a_w_ice
export Chen2022_vel_coeffs
export Chen2022_monodisperse_pdf
export Chen2022_exponential_pdf
export ventilation_factor
export ventilation_coefficients
export KK2000_autoconversion
export KK2000_accretion

"""
    G_func_liquid(air_props, tps, T, p_vs = TDI.saturation_vapor_pressure_over_liquid(tps, T))

Utility function combining thermal conductivity and vapor diffusivity effects
for vapor to liquid phase change.

Includes guards against division by zero using ϵ_numerics thresholds for
numerical robustness.

# Arguments
- `air_props`: air parameters struct (contains `K_therm`, `D_vapor`)
- `tps`: thermodynamics parameters struct
- `T`: air temperature [K]
- `p_vs`: saturation vapor pressure over liquid at `T` [Pa]

# Returns
- G function for liquid [kg/m/s]

# Notes
- Division by `K_therm`, `D_vapor`, and `p_vs` are guarded with `max(value, UT.ϵ_numerics(FT))`
- This prevents NaN/Inf propagation from near-zero denominators
"""
@inline function G_func_liquid(
    (; K_therm, D_vapor)::CMP.AirProperties{FT},
    tps::TDI.PS,
    T,
    p_vs = TDI.saturation_vapor_pressure_over_liquid(tps, T),
) where {FT}
    R_v = TDI.Rᵥ(tps)
    L = TDI.Lᵥ(tps, T)

    # Guard against division by zero
    p_vs_safe = max(p_vs, UT.ϵ_numerics(FT))
    D_vapor_safe = max(D_vapor, UT.ϵ_numerics(FT))
    K_therm_safe = max(K_therm, UT.ϵ_numerics(FT))

    return 1 /
           (L / K_therm_safe / T * (L / R_v / T - 1) + R_v * T / D_vapor_safe / p_vs_safe)
end

"""
    G_func_ice(air_props, tps, T, p_vs = TDI.saturation_vapor_pressure_over_ice(tps, T))

Utility function combining thermal conductivity and vapor diffusivity effects
for vapor to ice phase change.

Includes guards against division by zero using ϵ_numerics thresholds for
numerical robustness.

# Arguments
- `air_props`: air parameters struct (contains `K_therm`, `D_vapor`)
- `tps`: thermodynamics parameters struct
- `T`: air temperature [K]
- `p_vs`: saturation vapor pressure over ice at `T` [Pa]

# Returns
- G function for ice [kg/m/s]

# Notes
- Division by `K_therm`, `D_vapor`, `p_vs`, and `T` is guarded with
  `max(value, UT.ϵ_numerics(...))` using the promoted real float type
- This prevents NaN/Inf propagation from near-zero denominators
"""
@inline function G_func_ice(
    (; K_therm, D_vapor)::CMP.AirProperties,
    tps::TDI.PS,
    T,
    p_vs = TDI.saturation_vapor_pressure_over_ice(tps, T),
)
    return _G_func_ice_local(K_therm, D_vapor, tps, T, p_vs)
end

"""
    air_transport_properties(exch, tps, ρ, T)

Return local dry-air transport properties
`(; K_therm, D_vapor, μ_air, ν_air, v_rho_scale)` at air density `ρ` [kg/m³] and
temperature `T` [K].

Uses the dry-air ideal-gas approximation to total pressure, `p = ρ R_d T`,
Hall and Pruppacher (1976) water-vapor diffusivity
`D_vapor = D_v0 (T / T_0)^α_Dv (p_0 / p)`, Sutherland's law (Sutherland 1893)
for dynamic viscosity `μ_air` and thermal conductivity `K_therm` (with
`ν_air = μ_air / ρ`), and the bulk fall-speed density factor
`v_rho_scale = sqrt(ρ_0 / ρ)`. Floors `ρ` and `T` at `UT.ϵ_numerics` before
division and `sqrt` so outputs and `ForwardDiff` partials stay finite at
non-positive inputs.

# Arguments
- `exch`: snow vapor-exchange and melting parameter struct (`SnowExchange`)
- `tps`: thermodynamics parameters struct
- `ρ`: air density [kg/m³]
- `T`: air temperature [K]

# Returns
NamedTuple `(; K_therm, D_vapor, μ_air, ν_air, v_rho_scale)`:
- `K_therm`: dry-air thermal conductivity [W/m/K]
- `D_vapor`: water-vapor diffusivity in air [m²/s]
- `μ_air`: dry-air dynamic viscosity [Pa s]
- `ν_air`: dry-air kinematic viscosity [m²/s]
- `v_rho_scale`: bulk fall-speed density factor `sqrt(ρ_0 / ρ)` [-]
"""
@inline function air_transport_properties(exch, tps::TDI.PS, ρ, T)
    (; D_v0, α_Dv, μ_0, S_μ, K_0, S_K, p_0, T_0, ρ_0) = exch
    ϵ = UT.ϵ_numerics(UT.real_float_type(UT.promote_typeof(T_0, ρ, T)))
    ρ_safe = max(ρ, ϵ)
    T_safe = max(T, ϵ)
    rT = T_safe / T_0
    rT_32 = rT * sqrt(rT)
    μ_air = μ_0 * rT_32 * (T_0 + S_μ) / (T_safe + S_μ)
    K_therm = K_0 * rT_32 * (T_0 + S_K) / (T_safe + S_K)
    # Cancel T_safe against ideal-gas p_dry = ρ_safe R_d T_safe so no
    # denominator is O(ϵ²) and ForwardDiff partials stay finite at ρ, T ≤ 0.
    D_vapor = D_v0 * (p_0 / (TDI.Rd(tps) * T_0)) * rT^(α_Dv - 1) / ρ_safe
    ν_air = μ_air / ρ_safe
    v_rho_scale = sqrt(ρ_0 / ρ_safe)
    return (; K_therm, D_vapor, μ_air, ν_air, v_rho_scale)
end

# Thermodynamic growth factor G_ice [kg/m/s] evaluated from local scalar
# K_therm and D_vapor, avoiding runtime @params construction in type mode.
@inline function _G_func_ice_local(K_therm, D_vapor, tps::TDI.PS, T, p_vs)
    R_v = TDI.Rᵥ(tps)
    ϵ = UT.ϵ_numerics(UT.real_float_type(UT.promote_typeof(K_therm, D_vapor, T, p_vs)))
    p_vs_safe = max(p_vs, ϵ)
    D_vapor_safe = max(D_vapor, ϵ)
    K_therm_safe = max(K_therm, ϵ)
    T_safe = max(T, ϵ)
    L = TDI.Lₛ(tps, T_safe)
    return 1 /
           (L / K_therm_safe / T_safe * (L / R_v / T_safe - 1) + R_v * T_safe / D_vapor_safe / p_vs_safe)
end

"""
    heaviside(x)

Return the Heaviside step function of `x`: `1` for `x > 0`, `0` otherwise.
"""
@inline heaviside(x::FT) where {FT} = FT(x > 0)

"""
    logistic_function(x, x_0, k)

Returns the value of the logistic function for smooth transitioning at thresholds.
This is a normalized curve changing from 0 to 1 while x varies from 0 to Inf (for positive k).

For x < 0 the value at x = 0 is returned. For x_0 = 0, H(x) is returned.

# Arguments
- `x`: independent variable
- `x_0`: threshold value for x
- `k`: growth rate of the curve, characterizing steepness of the transition

# Returns
- Logistic function value (dimensionless, range [0,1])
"""
@inline function logistic_function(x::FT, x_0::FT, k::FT) where {FT}
    # GPU-compatible implementation with edge case handling
    x = max(FT(0), x)

    # Edge cases: x ≈ 0 → return 0, x_0 ≈ 0 → return 1 (if x > 0)
    x_safe = max(x, UT.ϵ_numerics(FT))
    x_0_safe = max(x_0, UT.ϵ_numerics(FT))

    # σ(z) = 1 / (1 + exp(-z)) = exp(-log1pexp(-z))
    z = k * (x_safe / x_0_safe - x_0_safe / x_safe)
    result = exp(-LEF.log1pexp(-z))

    # Handle edge cases with ifelse (branchless)
    return ifelse(x < UT.ϵ_numerics(FT), FT(0), ifelse(x_0 < UT.ϵ_numerics(FT), FT(1), result))
end

"""
    logistic_function_integral(x, x_0, k, trnslt = logistic_translation(k))

Returns the value of the indefinite integral of the logistic function, for smooth transitioning
of piecewise linear profiles at thresholds.

This curve smoothly transitions from y = 0 for 0 < x < x_0 to y = x - x_0 for x_0 < x.

# Arguments
- `x`: independent variable
- `x_0`: threshold value for x
- `k`: growth rate of the logistic function, characterizing steepness of the transition
- `trnslt`: translation of the curve that enforces zero at x = 0, which depends only on `k`

# Returns
- Integral of logistic function (same units as x)
"""
@inline function logistic_function_integral(x, x_0, k, trnslt = logistic_translation(k))
    FT = UT.promote_typeof(x, x_0, k, trnslt)
    x = max(FT(0), x)
    x_0_safe = max(x_0, UT.ϵ_numerics(FT))
    # The translation makes the integral zero at x = 0, log1pexp(k (trnslt - 1)) = k trnslt.
    # Below the threshold, `below` is the integral as its difference from x = 0,
    #     x_0 / k log1p(y),    y = σ expm1(k x / x_0),    σ = logistic(k (trnslt - 1)),
    # which is proportional to x for small x. For k x / x_0 ≥ 1, `y` is exp(k x / x_0 + log σ) - σ,
    # whose exponent is at most zero below the threshold. At and above the threshold, `above` is the definition.
    kx = k * x / x_0_safe
    log_σ = LEF.loglogistic(k * (trnslt - 1))
    # The limits on `kx` act only where `y` is not used; `k + 1` is above every `kx` below the threshold, also after rounding.
    y = ifelse(kx < 1, expm1(min(kx, 1)) * exp(log_σ), exp(min(kx, k + 1) + log_σ) - exp(log_σ))
    below = x_0_safe / k * log1p(y)
    above = (LEF.log1pexp(kx + k * (trnslt - 1)) / k - trnslt) * x_0_safe
    result = ifelse(x < x_0_safe, below, above)
    # without a threshold, the integral is x
    return ifelse(x_0 < UT.ϵ_numerics(FT), x, result)
end

# The translation of the curve of `logistic_function_integral` in x and y that
# enforces zero at x = 0, using log1mexp for numerical stability:
# log1mexp(x) = log(1 - exp(x))
@inline logistic_translation(k) = -LEF.log1mexp(-k) / k

"""
    H2SO4_soln_saturation_vapor_pressure(prs, x, T)

Returns the saturation vapor pressure above a sulphuric acid solution droplet.

# Arguments
- `prs`: H2SO4 solution free parameters struct
- `x`: weight percent sulphuric acid (dimensionless, e.g., 0.1 for 10%)
- `T`: air temperature [K]

# Returns
- Saturation vapor pressure [Pa]
"""
function H2SO4_soln_saturation_vapor_pressure(
    (;
        T_max,
        T_min,
        w_2,
        c1,
        c2,
        c3,
        c4,
        c5,
        c6,
        c7,
    )::CMP.H2SO4SolutionParameters{FT},
    x::FT,
    T::FT,
) where {FT}

    w_h = w_2 * x
    p_sol =
        exp(
            c1 - c2 * x + c3 * x * w_h - c4 * x * w_h^2 +
            (c5 + c6 * x - c7 * x * w_h) / T,
        ) * 100 # * 100 converts mbar --> Pa
    return p_sol
end

"""
    a_w_xT(H2SO4_prs, tps, x, T)

Returns water activity of H2SO4 containing droplet.

# Arguments
- `H2SO4_prs`: H2SO4 solution free parameters struct
- `tps`: thermodynamics parameters struct
- `x`: weight percent sulphuric acid (dimensionless, e.g., 0.1 for 10%)
- `T`: air temperature [K]

# Returns
- Water activity (dimensionless)
"""
function a_w_xT(H2SO4_prs::HPS, tps::TDI.PS, x::FT, T::FT) where {FT}

    p_sol = H2SO4_soln_saturation_vapor_pressure(H2SO4_prs, x, T)
    p_sat = TDI.saturation_vapor_pressure_over_liquid(tps, T)

    return p_sol / p_sat
end

"""
    a_w_eT(tps, e, T)

Returns water activity of pure water droplet.
Valid when droplet is in equilibrium with surroundings.

# Arguments
- `tps`: thermodynamics parameters struct
- `e`: partial pressure of water [Pa]
- `T`: air temperature [K]

# Returns
- Water activity (dimensionless, equivalent to relative humidity)
"""
function a_w_eT(tps::TDI.PS, e::FT, T::FT) where {FT}
    # RH
    return e / TDI.saturation_vapor_pressure_over_liquid(tps, T)
end

"""
    a_w_ice(tps, T)

Returns water activity of ice.

# Arguments
- `tps`: thermodynamics parameters struct
- `T`: air temperature [K]

# Returns
- Water activity of ice (dimensionless)
"""
function a_w_ice(tps::TDI.PS, T::FT) where {FT}

    return TDI.saturation_vapor_pressure_over_ice(tps, T) /
           TDI.saturation_vapor_pressure_over_liquid(tps, T)
end

@inline function chen2022_coeffs_si(ai, bi, ci)
    aiu = map((a, b) -> a * 1000^b, ai, bi)
    ciu = map(c -> c * 1000, ci)
    return (aiu, bi, ciu)
end

"""
    Chen2022_vel_coeffs(coeffs, ρₐ)
    Chen2022_vel_coeffs(coeffs, ρₐ, ρᵢ)
    Chen2022_vel_coeffs(coeffs::CMP.Chen2022VelTypeLargeIce, ρₐ, ρᵢ, table)

Compute the coefficients for the Chen 2022 terminal velocity parametrization.

# Arguments
 - `coeffs`: a struct with terminal velocity free parameters
    - [`CMP.Chen2022VelTypeRain`](@ref): Fetch from Table B1
    - [`CMP.Chen2022VelTypeSmallIce`](@ref): Fetch from Table B3
    - [`CMP.Chen2022VelTypeLargeIce`](@ref): Fetch from Table B5
 - `ρₐ`: air density [kg/m³]
 - `ρᵢ`: density of the spheroid that represents the ice particle [kg/m³] (the apparent density in Tables B3 and B5),
    only used for [`CMP.Chen2022VelTypeSmallIce`](@ref) and [`CMP.Chen2022VelTypeLargeIce`](@ref)
 - `table`: the coefficients of [`CMP.Chen2022VelTypeLargeIce`](@ref) that depend only on `ρᵢ`
   ([`Chen2022_large_ice_table`](@ref)), for a caller that precomputes them

# Returns
 - A tuple `(aiu, bi, ciu)` of coefficient tuples, with `aiu` and `ciu`
   converted to SI units.

See [Chen2022](@cite) for more details.
"""
@inline function Chen2022_vel_coeffs(coeffs::CMP.Chen2022VelTypeRain, ρₐ)
    (; ρ0, a, a3_pow, b, b_ρ, c) = coeffs
    ρₐ = max(ρₐ, UT.ϵ_numerics(ρₐ))
    # Table B1
    q = exp(ρ0 * ρₐ)
    ai = (a[1] * q, a[2] * q, a[3] * q * ρₐ^a3_pow)
    bi = (b[1] - b_ρ * ρₐ, b[2] - b_ρ * ρₐ, b[3] - b_ρ * ρₐ)
    ci = (c[1], c[2], c[3])
    return chen2022_coeffs_si(ai, bi, ci)
end

@inline function Chen2022_vel_coeffs(coeffs::CMP.Chen2022VelTypeSmallIce, ρₐ, ρᵢ)
    FT = eltype(coeffs)
    (; A, B, C, E, F, G) = coeffs
    ρₐ = max(ρₐ, UT.ϵ_numerics(ρₐ))
    # Table B3 - cache sqrt for reuse
    log_ρᵢ = log(ρᵢ)
    sqrt_ρᵢ = sqrt(ρᵢ)
    As = A[2] * log_ρᵢ^2−A[3] * log_ρᵢ + A[1]
    Bs = 1 / (B[1] + B[2] * log_ρᵢ + B[3] / sqrt_ρᵢ)
    Cs = C[1] + C[2] * exp(C[3] * ρᵢ) + C[4] * sqrt_ρᵢ
    Es = E[1] - E[2] * log_ρᵢ^2 + E[3] * sqrt_ρᵢ
    Fs = -exp(F[1] - F[2] * log_ρᵢ^2 + F[3] * log_ρᵢ)
    Gs = 1 / (G[1] + G[2] / log_ρᵢ - G[3] * log_ρᵢ / ρᵢ)
    # Table B3
    ai = (Es * ρₐ^As, Fs * ρₐ^As)
    bi = (Bs + ρₐ * Cs, Bs + ρₐ * Cs)
    ci = (FT(0), Gs)
    return chen2022_coeffs_si(ai, bi, ci)
end

@inline function Chen2022_vel_coeffs(
    coeffs::CMP.Chen2022VelTypeLargeIce, ρₐ, ρᵢ, table = Chen2022_large_ice_table(coeffs, ρᵢ),
)
    (; Al, Bl, El, Hl, bi, ciu, scale) = table
    ρₐ = max(ρₐ, UT.ϵ_numerics(ρₐ))
    # Table B5
    ρₐ_Al = ρₐ^Al
    aiu = (Bl * ρₐ_Al * scale[1], El * ρₐ_Al * exp(Hl * ρₐ) * scale[2])
    return (aiu, bi, ciu)
end

"""
    Chen2022_large_ice_table(coeffs, ρᵢ)

Compute the coefficients of [`CMP.Chen2022VelTypeLargeIce`](@ref) that depend only on `ρᵢ`.

# Arguments
- `coeffs`: [`CMP.Chen2022VelTypeLargeIce`](@ref), with the values of Table B5 of Chen et al. (2022)
- `ρᵢ`: density of the spheroid that represents the ice particle [kg/m³] (the apparent density in Table B5)

# Returns
- `(; Al, Bl, El, Hl, bi, ciu, scale)`, with the exponents `bi`, the rates `ciu` in SI units,
   and the factors `scale = 1000 .^ bi` of the prefactors in SI units.
"""
@inline function Chen2022_large_ice_table(coeffs::CMP.Chen2022VelTypeLargeIce, ρᵢ)
    FT = eltype(coeffs)
    (; A, B, C, E, F, G, H) = coeffs
    # Table B5 - cache sqrt for reuse
    log_ρᵢ = log(ρᵢ)
    sqrt_ρᵢ = sqrt(ρᵢ)
    Al = A[1] + A[2] * log_ρᵢ + A[3] / (ρᵢ * sqrt_ρᵢ)  # ρᵢ^(-3/2) = 1/(ρᵢ * sqrt(ρᵢ))
    Bl = exp(B[1] + B[2] * log_ρᵢ^2 + B[3] * log_ρᵢ)
    Cl = exp(C[1] + C[2] / log_ρᵢ + C[3] / ρᵢ)
    El = E[1] + E[2] * log_ρᵢ * sqrt_ρᵢ + E[3] * sqrt_ρᵢ
    # In `Fl` and `Hl`, the terms with `exp(-ρᵢ)` are below the rounding error for `ρᵢ > 85` kg/m³.
    exp_ρᵢ = exp(-ρᵢ)
    Fl = F[1] + F[2] * log_ρᵢ + F[3] * exp_ρᵢ
    Gl = 1 / (G[1] + G[2] * log_ρᵢ * sqrt_ρᵢ + G[3] / sqrt_ρᵢ)
    Hl = H[1] + H[2] * ρᵢ^2 * sqrt_ρᵢ + H[3] * exp_ρᵢ  # ρᵢ^(5/2) = ρᵢ^2 * sqrt(ρᵢ)
    bi = (Cl, Fl)
    return (; Al, Bl, El, Hl, bi, ciu = (FT(0), Gl * 1000), scale = map(b -> 1000^b, bi))
end

"""
    Chen2022VelocityCurve(velocity_params, ρₐ)
    Chen2022VelocityCurve(velocity_params, ρₐ, ρᵢ)
    Chen2022VelocityCurve(ai, bi, ci)

Callable holding the Chen 2022 terminal-velocity coefficients `(ai, bi, ci)`,
from [`Chen2022_vel_coeffs`](@ref) evaluated at air density `ρₐ` (and the density
`ρᵢ` of the spheroid that represents the ice particle, for the small/large-ice tables).
Evaluating it at a volume-equivalent diameter `D` returns `∑ₖ aₖ D^bₖ exp(-cₖ D)` [m/s].
"""
struct Chen2022VelocityCurve{N, FT}
    ai::NTuple{N, FT}
    bi::NTuple{N, FT}
    ci::NTuple{N, FT}
    # The implicit constructor leaves `FT` unbound for empty coefficient tuples
    Chen2022VelocityCurve{N, FT}(ai, bi, ci) where {N, FT} = new{N, FT}(ai, bi, ci)
end
function Chen2022VelocityCurve(velocity_params::CMP.TerminalVelocityType, ρₐ)
    (ai, bi, ci) = Chen2022_vel_coeffs(velocity_params, ρₐ)
    return Chen2022VelocityCurve(ai, bi, ci)
end
@inline function Chen2022VelocityCurve(velocity_params::CMP.TerminalVelocityType, ρₐ, ρᵢ)
    (ai, bi, ci) = Chen2022_vel_coeffs(velocity_params, ρₐ, ρᵢ)
    return Chen2022VelocityCurve(ai, bi, ci)
end
function Chen2022VelocityCurve(ai::NTuple{N, Any}, bi::NTuple{N, Any}, ci::NTuple{N, Any}) where {N}
    FT = promote_type(map(typeof, ai)..., map(typeof, bi)..., map(typeof, ci)...)
    return Chen2022VelocityCurve{N, FT}(map(FT, ai), map(FT, bi), map(FT, ci))
end
@inline function (v::Chen2022VelocityCurve)(D)
    # One `exp` per term, D^b exp(-cD) = exp(b log(D) - cD)
    logD = log(D)
    return unrolled_sum(abc -> abc[1] * exp(muladd(abc[2], logD, -abc[3] * D)), map(tuple, v.ai, v.bi, v.ci))
end

"""
    Chen2022_monodisperse_pdf(a, b, c)

Return the Chen et al. (2022) terminal velocity term for a single particle.

# Arguments
 - `a`, `b`, `c`: free parameters defined in [Chen2022](@cite)

# Returns
 - `pdf(D)`: a function of diameter `D` returning `a Dᵇ exp(-cD)`,
   one addend of the particle terminal velocity [m/s].
"""
@inline function Chen2022_monodisperse_pdf(a, b, c)
    # Fuse D^b * exp(-c*D) = exp(b*log(D) - c*D) into a single exp (D^b alone is a
    # pow = log+exp for runtime-float b, so this drops one exp per term). Evaluated
    # per quadrature node in the P3 velocity integrands, the hottest GPU path.
    return pdf(D) = a * exp(muladd(b, log(D), -c * D))
end

"""
    Chen2022_exponential_pdf(a, b, c, λ_inv, k)

Returns the addends of the bulk fall speed of rain or ice particles
following Chen et al. (2022), https://doi.org/10.1016/j.atmosres.2022.106171.
Assumes exponential size distribution (μ=0).

# Arguments
 - `a`, `b`, `c`: free parameters defined in Chen et al. (2022)
 - `λ_inv`: inverse of the size distribution parameter [m]
 - `k`: size distribution moment for which we compute the bulk fall speed

# Returns
- Bulk fall speed component [m/s]
"""
@inline function Chen2022_exponential_pdf(a, b, c, λ_inv, k::Int)
    FT = UT.promote_typeof(a, b, c, λ_inv)
    # μ = 0 for exponential distribution, δ = k + 1
    δ = FT(k + 1)
    # Γ(δ) = k! for integer δ = k + 1. `UT.fac` computes the product directly;
    # `Base.factorial` reads a host-memory table, which is not GPU-compatible.
    gamma_delta = FT(UT.fac(k))
    return a * exp(-δ * log(λ_inv) - (b + δ) * log(1 / λ_inv + c)) * SF.gamma(b + δ) / gamma_delta
end

"""
    Chen2022_log_inv(c, log_λ_inv, λ_inv)

`log(1 / λ_inv + c)`, where `log_λ_inv = log(λ_inv)`. When `c` is zero it is
computed as `c λ_inv - log_λ_inv`, its first-order expansion in `c`, which
equals `-log_λ_inv` and has the derivatives and the type of `log(1 / λ_inv + c)`
at `c = 0`.
"""
@inline Chen2022_log_inv(c, log_λ_inv, λ_inv) =
    iszero(c) ? c * λ_inv - log_λ_inv : log(1 / λ_inv + c)

"""
    Chen2022_exponential_pdf_k3(a, b, log_λ_inv, log_inv, gamma_b_δ)

[`Chen2022_exponential_pdf`](@ref) for `k = 3`, given the logarithms and gamma
function value that it would otherwise recompute, so that terms of a velocity
curve can share them:

- `log_λ_inv`: `log(λ_inv)`
- `log_inv`: `log(1 / λ_inv + c)` ([`Chen2022_log_inv`](@ref))
- `gamma_b_δ`: `gamma(b + 4)`
"""
@inline Chen2022_exponential_pdf_k3(a, b, log_λ_inv, log_inv, gamma_b_δ) =
    a * exp(-4 * log_λ_inv - (b + 4) * log_inv) * gamma_b_δ / 6

"""
    bounded_fall_speed(w, w_max)

Smooth upper bound on a terminal velocity `w ≥ 0`:

    w_bounded = w / √(1 + (w / w_max)²) = w / hypot(1, w / w_max)

It increases monotonically with `w`, equals `w (1 - (w / w_max)² / 2)` to leading
order for `w ≪ w_max`, and approaches `w_max` as `w → ∞`.

The bulk terminal velocities of rain, snow, and cloud ice use this bound. For rain,
`w_max` represents the fall speed of the largest drops that are stable against
hydrodynamic breakup (Gunn and Kinzer, 1949); for snow, it represents the breakup
of aggregates.
"""
@inline bounded_fall_speed(w, w_max) = w / hypot(one(w), w / w_max)

"""
    particle_terminal_velocity(velocity_params, ρₐ)
    particle_terminal_velocity(velocity_params, ρₐ, ρᵢ)

Return a function `v_term(D)` that computes the particle terminal velocity

# Arguments
- `velocity_params`: a struct with terminal velocity parameters from Chen 2022
- `ρₐ`: air density [kg/m³]
- `ρᵢ`: density of the spheroid that represents the ice particle [kg/m³] (the apparent density in Tables B3 and B5),
    only used for [`CMP.Chen2022VelTypeSmallIce`](@ref) and [`CMP.Chen2022VelTypeLargeIce`](@ref)

# Returns
- `v_term(D)`: The terminal velocity of a particle as a function of its size (diameter, `D`)

Needed for numerical integrals in the P3 scheme.

!!! note
    We use the same terminal velocity parametrization for cloud and rain water.
"""
@inline particle_terminal_velocity(velocity_params::CMP.TerminalVelocityType, ρs...) =
    Chen2022VelocityCurve(velocity_params, ρs...)

"""
    particle_terminal_velocity(velocity_params::CMP.StokesRegimeVelType, ρ)

Return a function `v_term(D)` that computes the analytical fall speed of a
cloud droplet as a function of its size (diameter, `D`) in the Stokes
regime (Re < 1).

# Arguments
 - `velocity_params`: set with free parameters
 - `ρ`: air density
"""
function particle_terminal_velocity(velocity_params::CMP.StokesRegimeVelType, ρ)
    (; ρw, grav, ν_air) = velocity_params
    FT = eltype(ρ)
    ρ_safe = max(ρ, UT.ϵ_numerics(ρ))
    terminal_velocity_prefactor = FT(1 / 18) * max(ρw / ρ_safe - 1, zero(FT)) * grav / ν_air
    v_term(D) = terminal_velocity_prefactor * D^2
    return v_term
end

"""
    volume_sphere_D(D)

Calculate the volume of a sphere with diameter D.

```math
V = D^3 * π / 6
```

See also [`volume_sphere_R`](@ref).
"""
@inline volume_sphere_D(D) = D^3 * π / 6

"""
    volume_sphere_R(R)

Calculate the volume of a sphere with radius R.

```math
V = (2R)^3 * π / 6
```

See also [`volume_sphere_D`](@ref).
"""
@inline volume_sphere_R(R) = volume_sphere_D(2R)

"""
    ventilation_coefficients(vent, aps)

Return the coefficients `(a, b)` of the ventilation factor `F_v(D) = a + b √(D v(D))` of [`ventilation_factor`](@ref).

The coefficients are `a = aᵥ` and `b = bᵥ Sc^(1/3) / √ν`, with the Schmidt number `Sc = ν / D_v`.

# Arguments
- `vent`: ventilation parameterization constants (contains `aᵥ`, `bᵥ`)
- `aps`: air properties parameters (contains `ν_air`, `D_vapor`)
"""
@inline function ventilation_coefficients((; aᵥ, bᵥ), (; ν_air, D_vapor))
    N_sc = ν_air / D_vapor  # Schmidt number
    return (aᵥ, bᵥ * cbrt(N_sc) / sqrt(ν_air))
end

"""
    ventilation_factor(vent, aps, v_term)

Returns a function that computes the ventilation factor for a particle as a function of its diameter.

The ventilation factor parameterizes the increase in the mass and heat exchange for falling particles.
See e.g., Seifert and Beheng (2006), https://doi.org/10.1007/s00703-005-0112-4, Eq. (24).
The factor is `F_v(D) = a + b √(D v(D))`, with the coefficients of [`ventilation_coefficients`](@ref).

# Arguments
- `vent`: ventilation parameterization constants (contains `aᵥ`, `bᵥ`)
- `aps`: air properties parameters (contains `ν_air`, `D_vapor`)
- `v_term`: function `v_term(D)` that returns terminal velocity [m/s] for diameter D [m]

# Returns
- `F_v(D)`: ventilation factor function (dimensionless)
"""
@inline function ventilation_factor(vent, aps, v_term)
    (; aᵥ, bᵥ) = vent
    (; ν_air, D_vapor) = aps
    N_sc = ν_air / D_vapor           # Schmidt number
    cbrt_N_sc = cbrt(N_sc)           # loop-invariant over D; hoist out of F_v
    N_Re(D) = D * v_term(D) / ν_air  # Reynolds number
    F_v(D) = aᵥ + bᵥ * cbrt_N_sc * sqrt(N_Re(D))  # Ventilation factor
    return F_v
end

"""
    KK2000_autoconversion(acnv, A_N, q_lcl, ρ)

Khairoutdinov and Kogan (2000) autoconversion rate of cloud liquid to rain,
`A_N max(0, q_lcl)^a (ρ / ρ_ref)^c`, with `A_N = A (N_d / N_ref)^b` from
[`CMP.KK2000_autoconversion_coefficient`](@ref), a separate argument so that a prescribed
`N_d` lets it be evaluated once per parameter set. The fit is from Khairoutdinov and Kogan (2000),
https://doi.org/10.1175/1520-0493(2000)128<0229:ANCPPI>2.0.CO;2, with the air-density
dependence of Wood (2005), Table 1, https://doi.org/10.1175/JAS3530.1. Shared by the
1-moment scheme (prescribed `N_d`) and the 2-moment scheme (prognostic `N_d`).

# Arguments
- `acnv`: `AcnvKK2000` parameters (`a`, `c`, `ρ_ref`)
- `A_N`: rate coefficient [1/s]
- `q_lcl`: cloud liquid water specific content [kg/kg]
- `ρ`: air density [kg/m³]

# Returns
- Rain autoconversion rate [kg/kg/s]
"""
@inline function KK2000_autoconversion(acnv, A_N, q_lcl, ρ)
    (; a, c, ρ_ref) = acnv
    return A_N * max(0, q_lcl)^a * (ρ / ρ_ref)^c
end

"""
    KK2000_accretion(accr, q_lcl, q_rai, ρ)

Khairoutdinov and Kogan (2000) accretion rate of cloud liquid by rain,
`A (max(0, q_lcl) max(0, q_rai))^a (ρ / ρ_ref)^b`, with the air-density dependence of
Wood (2005), Table 1. Shared by the 1-moment and 2-moment schemes.

# Arguments
- `accr`: `AccrKK2000` parameters (`A`, `a`, `b`, `ρ_ref`)
- `q_lcl`: cloud liquid water specific content [kg/kg]
- `q_rai`: rain water specific content [kg/kg]
- `ρ`: air density [kg/m³]

# Returns
- Rain accretion rate [kg/kg/s]
"""
@inline function KK2000_accretion(accr, q_lcl, q_rai, ρ)
    (; A, a, b, ρ_ref) = accr
    return A * (max(0, q_lcl) * max(0, q_rai))^a * (ρ / ρ_ref)^b
end

end # module end
