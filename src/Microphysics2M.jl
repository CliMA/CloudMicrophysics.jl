"""
    Microphysics2M

Double-moment bulk microphysics parametrizations including:
 - autoconversion, accretion, self-collection, breakup, mean terminal velocity of raindrops,
   and rain evaporation rates from Seifert and Beheng 2006.
 - number concentration adjustment from Horn 2012.
 - additional double-moment bulk microphysics autoconversion and accretion rates
   from: Khairoutdinov and Kogan 2000, Beheng 1994, Tripoli and Cotton 1980, and
   Liu and Daum 2004.

See also: [`CloudMicrophysics.MicrophysicsSolvers`](@ref) for the coupled 2-moment warm-rain
cell solver.
"""
module Microphysics2M

import SpecialFunctions as SF
import RootSolvers as RS

import ..ThermodynamicsInterface as TDI
import ..Common as CO
import ..Parameters as CMP
import ..DistributionTools as DT
import ..Utilities as UT

import ..DistributionTools: size_distribution

export autoconversion,
    accretion,
    cloud_liquid_self_collection,
    autoconversion_and_cloud_liquid_self_collection,
    rain_terminal_velocity,
    conv_q_lcl_to_q_rai,
    rain_evaporation,
    ∂rain_evaporation_∂N_rai_∂q_rai,
    rain_self_collection,
    rain_breakup,
    rain_self_collection_and_breakup,
    size_distribution,
    get_size_distribution_bounds,
    number_tendency_from_mass_limits

"""
    bounded_mean_mass(L, N, x_min, x_max)

Compute the mean particle mass bounded to `[x_min, x_max]` and the number of a distribution with that mean mass.

The number is `L / x̄`, so that the distribution holds the mass content `L`.

# Arguments
 - `L`: mass content [kg/m³], positive
 - `N`: number concentration [1/m³], positive
 - `x_min`, `x_max`: bounds of the mean particle mass [kg]

# Returns
 - `(x̄, N̄)`: the bounded mean particle mass [kg] and the number concentration [1/m³]
"""
@inline function bounded_mean_mass(L, N, x_min, x_max)
    x̄ = clamp(L / N, x_min, x_max)
    return (x̄, L / x̄)
end

"""
    mean_mass_bounds(pdf)

Return the bounds `(x_min, x_max)` [kg] of the mean particle mass of a cloud or rain size distribution.
"""
@inline mean_mass_bounds((; xc_min, xc_max)::CMP.CloudParticlePDF_SB2006) = (xc_min, xc_max)
@inline mean_mass_bounds((; xr_min, xr_max)::CMP.RainParticlePDF_SB2006) = (xr_min, xr_max)

"""
    bounded_number(pdf, q, ρₐ, N)

Compute the number concentration [1/m³] of a cloud or rain size distribution with the bounded mean particle mass.

The number is `ρₐ q / x̄`,
where `x̄` is the mean particle mass bounded to [`mean_mass_bounds`](@ref).
It equals `N` where `ρₐ q / N` lies within the bounds.

# Arguments
 - `pdf`: [`CMP.CloudParticlePDF_SB2006`](@ref) or [`CMP.RainParticlePDF_SB2006`](@ref)
 - `q`: liquid specific content [kg/kg]
 - `ρₐ`: air density [kg/m³]
 - `N`: number concentration [1/m³]
"""
@inline function bounded_number(pdf, q, ρₐ, N)
    ϵ = UT.ϵ_numerics(UT.promote_typeof(q, ρₐ, N))
    return last(bounded_mean_mass(ρₐ * max(q, ϵ), max(N, ϵ), mean_mass_bounds(pdf)...))
end

# The exponents `(ν, μ)` of the exponential raindrop distribution in diameter,
# written in mass as `f(x) = A x^ν exp(-B x^μ)`
@inline _exponential_mass_exponents(::Type{FT}) where {FT} = (FT(-2) / 3, FT(1) / 3)

"""
    pdf_rain_parameters(pdf_r, qᵣ, ρₐ, Nᵣ)

Return the parameters of the rain drop diameter distribution

    n_r(D) = N_0 * exp(- D / Dr_mean)

 where
 - `D` is the diameter of the raindrop,
 - `N_0` [1/m⁴] is the intercept parameter of the distribution,
 - `Dr_mean` [m] is the mean diameter of the raindrops.

 Note: in SB2006, Eq. (83) the distribution is given as:

    f(D) = N_0 * exp(- λ_r D)

 where `λ_r ≡ 1 / Dr_mean` [1/m] is the inverse of the mean diameter of the raindrops.

# Arguments
 - `pdf_r`: size distribution parameters for rain, [`CMP.RainParticlePDF_SB2006`](@ref).
   The mean drop mass is bounded to `[xr_min, xr_max]`,
   and the number of the distribution is the rain mass over the bounded mean mass.
 - `qᵣ`: rain water specific content [kg/kg]
 - `ρₐ`: air density [kg/m³]
 - `Nᵣ`: number of rain drops [1/m³]

# Returns
 - A `NamedTuple` with the fields `(; N₀r, Dr_mean, xr_mean)`
"""
function pdf_rain_parameters(pdf_r::CMP.RainParticlePDF_SB2006, qᵣ, ρₐ, Nᵣ)
    FT = UT.promote_typeof(qᵣ, ρₐ, Nᵣ)
    (; ρw) = pdf_r
    ϵ = UT.ϵ_numerics(FT)
    (xr_mean, Nᵣ_bounded) = bounded_mean_mass(ρₐ * max(qᵣ, ϵ), max(Nᵣ, ϵ), mean_mass_bounds(pdf_r)...)
    λr = cbrt(π * ρw / xr_mean)
    N₀r = λr * Nᵣ_bounded

    Dr_mean = 1 / λr  # The inverse of λr is the mean diameter of the raindrops (units: `m`)
    cond = qᵣ < ϵ
    return (;
        N₀r = ifelse(cond, zero(N₀r), N₀r),
        Dr_mean = ifelse(cond, zero(Dr_mean), Dr_mean),
        xr_mean = ifelse(cond, zero(xr_mean), xr_mean),
    )
end

"""
    pdf_rain_parameters_mass(pdf_r::CMP.RainParticlePDF_SB2006, qᵣ, ρₐ, Nᵣ)

Return the parameters of the rain drop diameter distribution in terms of mass.

As a function of diameter, the size distribution is given by:

    n(D) = N₀r * exp(-D / Dr_mean)

In terms of mass (`x`), the size distribution is given by:

    f(x) = n(D(x)) * ∂D∂x(x)
         = N₀ * exp(-D(x) / Dr_mean) * (6 / (π * ρw))^(1/3) / 3 * x^(-2/3)
         = N₀ / 3 * (6 / (π * ρw))^(1/3) * x^(-2/3) * exp(- (6 / (π * ρw))^(1/3) / Dr_mean * x^(1/3))

 where
 - `D(x) = (6x / (π * ρw))^(1/3)` is the diameter of a raindrop of mass `x`.
 - `∂D∂x(x) = (6 / (π * ρw))^(1/3) / 3 * x^(-2/3)` is the derivative of the diameter with respect to the mass.

If we write the general form of the size distribution as:

    f(x) = A * x^ν * exp(-B * x^μ)

 then we have that:
 - `A = N₀ / 3 * (6 / (π * ρw))^(1/3)`
 - `B = (6 / (π * ρw))^(1/3) / Dr_mean`
 - `ν = -2/3`
 - `μ = 1/3`

# Returns
 - A `NamedTuple` with the fields `(; Ar, Br)`, where `Ar = A` and `Br = B`
   expressed via the mean raindrop mass:
   `Ar = N̄ᵣ * (6 / xr_mean)^(1/3) / 3` and `Br = (6 / xr_mean)^(1/3)`,
   with the bounded mean drop mass `xr_mean` and the number `N̄ᵣ` of [`bounded_number`](@ref).
"""
function pdf_rain_parameters_mass(pdf_r::CMP.RainParticlePDF_SB2006, qᵣ, ρₐ, Nᵣ)
    (; xr_mean) = pdf_rain_parameters(pdf_r, qᵣ, ρₐ, Nᵣ)
    Br = cbrt(6 / xr_mean)
    Ar = bounded_number(pdf_r, qᵣ, ρₐ, Nᵣ) * Br / 3
    return (; Ar, Br)
end

"""
    log_pdf_cloud_parameters_mass(pdf_c, q, ρₐ, N)

Return the log of the parameters of the generalized gamma distribution of the form

    f(x) = A * x^ν * exp(-B * x^μ),  [Eq. (79) in Seifert and Beheng 2006, but using the symbol `B` instead of `λ`]

where

    B = [  x̄ Γ(z₁) / Γ(z₂) ]^(-μ)
    A = μ N B^(z₁) / Γ(z₁)
    z₁ = (ν + 1) / μ
    z₂ = (ν + 2) / μ

That is,

    log(B) = - μ [ log(x̄) + logΓ(z₁) - logΓ(z₂) ]
    log(A) = log(μ) + log(N) + z₁ * log(B) - logΓ(z₁)

The mean droplet mass `x̄` is bounded to `[xc_min, xc_max]`,
and the number `N` of the distribution is the cloud mass over the bounded mean mass;
see [`bounded_mean_mass`](@ref).

# Arguments
 - `pdf_c`: Size distribution parameters for cloud droplets, [`CMP.CloudParticlePDF_SB2006`](@ref)
 - `q`: Liquid mass content [kg/kg]
 - `ρₐ`: Air density [kg/m³]
 - `N`: Number concentration of the particle [1/m³]

# Returns
 - `(logA, logB)`: Log of the parameters of the generalized gamma distribution
"""
function log_pdf_cloud_parameters_mass(pdf_c, q, ρₐ, N)
    FT = UT.promote_typeof(q, ρₐ, N)
    ϵ = UT.ϵ_numerics(FT)
    safe_q = max(q, ϵ)
    safe_N = max(N, ϵ)
    L = ρₐ * safe_q
    (; νc, μc, loggamma_z1, loggamma_z2) = pdf_c
    (x̄, N̄) = bounded_mean_mass(L, safe_N, mean_mass_bounds(pdf_c)...)
    z1 = (νc + 1) / μc
    # loggamma_z1 = SF.loggamma(z1) (pre-computed in pdf_c)
    # loggamma_z2 = SF.loggamma(z2) (pre-computed in pdf_c)
    logB = -μc * (log(x̄) + loggamma_z1 - loggamma_z2)
    logA = log(μc) + log(N̄) + z1 * logB - loggamma_z1

    cond = q < ϵ
    return (ifelse(cond, oftype(logA, -Inf), logA), ifelse(cond, oftype(logB, Inf), logB))
end

"""
    pdf_cloud_parameters_mass(pdf_c, q, ρₐ, N)

Return the parameters of the size distribution of cloud particles in terms of mass.

See [`log_pdf_cloud_parameters_mass`](@ref) for more details.
"""
function pdf_cloud_parameters_mass(pdf_c, q, ρₐ, N)
    logA, logB = log_pdf_cloud_parameters_mass(pdf_c, q, ρₐ, N)
    return (; Ac = exp(logA), Bc = exp(logB))
end

"""
    pdf_cloud_parameters(pdf_c, q, ρₐ, N)

Return the parameters of the size distribution of cloud particles in terms of diameter.

The size distribution is given by:

    n(D) = N₀c * D^νcD * exp(-λc * D^μcD)

where
- `νcD = 3νc + 2`
- `μcD = 3μc`

# Arguments
 - `pdf_c`: Size distribution parameters for cloud droplets, [`CMP.CloudParticlePDF_SB2006`](@ref)
 - `q`: Liquid mass content [kg/kg]
 - `ρₐ`: Air density [kg/m³]
 - `N`: Number concentration of the particle [1/m³]

# Returns
 - A `NamedTuple` with the fields `(; logN₀c, λc, νcD, μcD)`:
   Parameters of the generalized gamma distribution in terms of diameter
"""
function pdf_cloud_parameters(pdf_c, q, ρₐ, N)
    FT = UT.promote_typeof(q, ρₐ, N)
    logAc, logBc = log_pdf_cloud_parameters_mass(pdf_c, q, ρₐ, N)
    (; νc, μc, ρw) = pdf_c
    k_m = ρw * π / 6
    # Convert from mass-based to diameter-based distribution
    logN₀c = logAc + log(FT(3)) + (νc + 1) * log(k_m)
    λc = exp(logBc) * k_m^μc
    return (; logN₀c, λc, νcD = 3νc + 2, μcD = 3μc)
end

"""
    log_size_distribution_mass(pdf::CMP.CloudParticlePDF_SB2006, q_c, ρₐ, N_c)

Return the log of the size distribution, as a function of mass, of the form

    f(x) = A * x^ν * exp(-B * x^μ)

that is, the function

    log(f(x)) = log(A) + ν * log(x) - B * x^μ

"""
function log_size_distribution_mass(pdf::CMP.CloudParticlePDF_SB2006, q_c, ρₐ, N_c)
    (; νc, μc) = pdf
    logA, logB = log_pdf_cloud_parameters_mass(pdf, q_c, ρₐ, N_c)
    B = exp(logB)
    logpsd(x) = logA + νc * log(x) - B * x^μc
    return logpsd
end
size_distribution_mass(pdf, q_c, ρₐ, N_c) = exp ∘ log_size_distribution_mass(pdf, q_c, ρₐ, N_c)

"""
    size_distribution(pdf::CMP.RainParticlePDF_SB2006, q, ρₐ, N)

Return `n(D)`, a function that computes the size distribution for rain particles at diameter `D`

# Arguments
- `pdf`: Rain size distribution parameters, [`CMP.RainParticlePDF_SB2006`](@ref)
- `q`: Rain water specific content [kg/kg]
- `ρₐ`: Density of air [kg/m³]
- `N`: Rain water number concentration [1/m³]
"""
function DT.size_distribution(pdf::CMP.RainParticlePDF_SB2006, q, ρₐ, N)
    (; N₀r, Dr_mean) = pdf_rain_parameters(pdf, q, ρₐ, N)
    function n(D)
        v = N₀r * exp(-D / Dr_mean)
        return ifelse(iszero(N₀r), zero(v), v)
    end
    return n
end

"""
    size_distribution(pdf::CMP.CloudParticlePDF_SB2006, q, ρₐ, N)

Return `n(D)`, a function that computes the size distribution for cloud particles at diameter `D`

The size distribution is given by:

    n(D) = N₀c * D^(3νc + 2) * exp(-λc * D^(3μc))

# Arguments
 - `pdf`: Cloud size distribution parameters, [`CMP.CloudParticlePDF_SB2006`](@ref)
 - `q`: Cloud water specific content [kg/kg]
 - `ρₐ`: Density of air [kg/m³]
 - `N`: Cloud water number concentration [1/m³]

"""
function DT.size_distribution(pdf::CMP.CloudParticlePDF_SB2006, q, ρₐ, N)
    (; logN₀c, λc, νcD, μcD) = pdf_cloud_parameters(pdf, q, ρₐ, N)
    # zero the active value (not logN₀c) so the closure is type-concrete under mixed Dual/plain D
    function n(D)
        v = exp(logN₀c + νcD * log(D) - λc * D^μcD)
        return ifelse(logN₀c == -Inf, zero(v), v)
    end
    return n
end

"""
    size_distribution_value(pdf, q, ρₐ, N, D)

Return the size distribution value for a cloud or rain particle of diameter `D`.

See [`size_distribution`](@ref) for more details.
"""
function size_distribution_value(pdf, q, ρₐ, N, D)
    n = size_distribution(pdf, q, ρₐ, N)
    return n(D)
end

"""
    get_size_distribution_bounds(pdf, q, ρₐ, N, p = eps(eltype(q)))

Return the minimum and maximum diameters of a cloud or rain particle,
set at the `p`-th and `(1 - p)`-th quantiles of the size distribution.

# Arguments
 - `pdf`: Size distribution parameters for cloud or rain,
    [`CMP.RainParticlePDF_SB2006`](@ref) or [`CMP.CloudParticlePDF_SB2006`](@ref)
 - `q`: specific content of cloud or rain water [kg/kg]
 - `ρₐ`: density of air
 - `N`: number concentration of cloud or rain drops [1/m³]
 - `p`: probability level (0 ≤ p ≤ 1), default is `eps(eltype(q))`

# Returns
 - `D_min, D_max`: minimum and maximum diameters of a cloud or rain particle,
    at the `p`-th and `(1 - p)`-th quantiles of the size distribution.
    All inputs and output diameters are in base SI units.
    The bounds are calculated through quantile functions of the size distribution.
"""
function get_size_distribution_bounds(
    pdf::CMP.RainParticlePDF_SB2006, q, ρₐ, N, p = eps(eltype(q)),
)
    FT = UT.promote_typeof(q, ρₐ, N)
    (; Dr_mean) = pdf_rain_parameters(pdf, q, ρₐ, N)
    iszero(Dr_mean) && return (FT(0), FT(0))
    D_min = DT.exponential_quantile(Dr_mean, p)
    D_max = DT.exponential_quantile(Dr_mean, 1 - p)
    return D_min, D_max
end
function get_size_distribution_bounds(
    pdf::CMP.CloudParticlePDF_SB2006, q, ρₐ, N, p = eps(eltype(q)),
)
    FT = UT.promote_typeof(q, ρₐ, N)
    (; λc, νcD, μcD) = pdf_cloud_parameters(pdf, q, ρₐ, N)
    D_min = FT(DT.generalized_gamma_quantile(νcD, μcD, λc, p))
    D_max = FT(DT.generalized_gamma_quantile(νcD, μcD, λc, 1 - p))
    return D_min, D_max
end


### ----- ###
### RATES ###
### ----- ###

"""
A structure containing the rates of change of the specific contents and number
densities of cloud liquid water and rain water.
"""
@kwdef struct LclRaiRates{FT}
    "Rate of change of the cloud liquid water specific content"
    dq_lcl_dt::FT = FT(0)
    "Rate of change of the cloud liquid water number density"
    dN_lcl_dt::FT = FT(0)
    "Rate of change of the rain water specific content"
    dq_rai_dt::FT = FT(0)
    "Rate of change of the rain water number density"
    dN_rai_dt::FT = FT(0)
end
LclRaiRates(dq_lcl_dt, dN_lcl_dt, dq_rai_dt, dN_rai_dt) =
    LclRaiRates(promote(dq_lcl_dt, dN_lcl_dt, dq_rai_dt, dN_rai_dt)...)

"""
    autoconversion(acnv, pdf_c, q_lcl, q_rai, ρ, N_lcl)

Compute autoconversion rates

# Arguments
 - `acnv`: Autoconversion parameters, [`CMP.AcnvSB2006`](@ref)
 - `pdf_c`: Cloud size distribution parameters, [`CMP.CloudParticlePDF_SB2006`](@ref)
 - `q_lcl`: Cloud liquid water specific content [kg/kg]
 - `q_rai`: Rain water specific content [kg/kg]
 - `ρ`: Air density [kg/m³]
 - `N_lcl`: Cloud droplet number density [1/m³]

# Returns
 - [`LclRaiRates`](@ref) with `q_lcl`, `N_lcl`, `q_rai`, `N_rai` tendencies due to
    collisions between cloud droplets (autoconversion)
"""
function autoconversion(
    acnv::CMP.AcnvSB2006, pdf_c::CMP.CloudParticlePDF_SB2006, q_lcl, q_rai, ρ, N_lcl,
)
    FT = UT.promote_typeof(q_lcl, q_rai, ρ, N_lcl)
    (; kcc, x_star, ρ0, A, a, b) = acnv
    (; νc) = pdf_c
    ϵ = UT.ϵ_numerics(FT)
    safe_q_lcl = max(q_lcl, ϵ)
    L_lcl = ρ * safe_q_lcl
    N̄_lcl = bounded_number(pdf_c, safe_q_lcl, ρ, N_lcl)
    x_lcl = min(x_star, L_lcl / N̄_lcl)
    safe_q_rai = max(0, q_rai)
    # τ and 1 - τ are each computed from their own ratio,
    # so that 1 - τ is not rounded to zero when q_lcl ≪ q_rai
    τ = safe_q_rai / (safe_q_lcl + safe_q_rai)  # Eq. (5) from SB2006
    one_minus_τ = safe_q_lcl / (safe_q_lcl + safe_q_rai)
    # τ^a has a vertical tangent at τ = 0; the ifelse keeps the ForwardDiff
    # derivative w.r.t. q_rai finite at q_rai = 0 (and the code branch-free)
    ϕ_au = ifelse(q_rai < ϵ, zero(τ), A * τ^a * (1 - τ^a)^b)

    dL_rai_dt =
        kcc / 20 / x_star * (νc + 2) * (νc + 4) / (νc + 1)^2 *
        L_lcl^2 * x_lcl^2 * (1 + ϕ_au / one_minus_τ^2) * ρ0 / ρ  # Eq. (4) from SB2006
    # Each new raindrop has the mass x*, and two droplets of the bounded distribution make one raindrop.
    # The loss of droplets applies to the droplets of the state:
    #   ∂N_r/∂t = (∂L_r/∂t) / x*,   ∂N_c/∂t = -(N_c / N̄_c) * 2 ∂N_r/∂t
    dN_rai_dt = dL_rai_dt / x_star
    dL_lcl_dt = -dL_rai_dt
    dN_lcl_dt = -(max(N_lcl, zero(FT)) / N̄_lcl) * 2 * dN_rai_dt

    cond = q_lcl < ϵ
    return LclRaiRates(
        dq_lcl_dt = ifelse(cond, zero(FT), dL_lcl_dt / ρ),
        dN_lcl_dt = ifelse(cond, zero(FT), dN_lcl_dt),
        dq_rai_dt = ifelse(cond, zero(FT), dL_rai_dt / ρ),
        dN_rai_dt = ifelse(cond, zero(FT), dN_rai_dt),
    )
end

"""
    accretion(scheme::CMP.SB2006, q_lcl, q_rai, ρ, N_lcl)

Compute accretion rate

# Arguments
 - `scheme`: [`CMP.SB2006`](@ref) 2-moment scheme parameters
   (the accretion parameters [`CMP.AccrSB2006`](@ref) are taken from its `accr` field)
 - `q_lcl`: Cloud liquid water specific content [kg/kg]
 - `q_rai`: Rain water specific content [kg/kg]
 - `ρ`: Air density [kg/m³]
 - `N_lcl`: Cloud droplet number density [1/m³]

# Returns
 - [`LclRaiRates`](@ref) with `q_lcl`, `N_lcl`, `q_rai`, `N_rai` tendencies due to
    collisions between raindrops and cloud droplets (accretion)
"""
function accretion((; accr, pdf_c)::CMP.SB2006, q_lcl, q_rai, ρ, N_lcl)
    FT = UT.promote_typeof(q_lcl, q_rai, ρ, N_lcl)
    (; kcr, τ0, ρ0, c) = accr
    ϵ = UT.ϵ_numerics(FT)
    safe_q_lcl = max(q_lcl, ϵ)
    safe_q_rai = max(q_rai, ϵ)

    L_lcl = ρ * safe_q_lcl
    L_rai = ρ * safe_q_rai
    τ = safe_q_rai / (safe_q_lcl + safe_q_rai)  # Eq. (5) from SB2006
    ϕ_ac = (τ / (τ + τ0))^c          # Eq. (8) from SB2006

    dL_rai_dt = kcr * L_lcl * L_rai * ϕ_ac * sqrt(ρ0 / ρ)  # Eq. (7) from SB2006
    dN_rai_dt = zero(FT)
    dL_lcl_dt = -dL_rai_dt
    # The rain collects droplets of the bounded mean mass x̄_c = L_c / N̄_c,
    # and the loss of droplets applies to the droplets of the state:
    #   ∂N_c/∂t = (N_c / N̄_c) * (∂L_c/∂t) / x̄_c
    N̄_lcl = bounded_number(pdf_c, safe_q_lcl, ρ, N_lcl)
    x_lcl = L_lcl / N̄_lcl
    dN_lcl_dt = (max(N_lcl, zero(FT)) / N̄_lcl) * dL_lcl_dt / x_lcl

    cond = (q_lcl < ϵ) | (q_rai < ϵ)
    return LclRaiRates(
        dq_lcl_dt = ifelse(cond, zero(FT), dL_lcl_dt / ρ),
        dN_lcl_dt = ifelse(cond, zero(FT), dN_lcl_dt),
        dq_rai_dt = ifelse(cond, zero(FT), dL_rai_dt / ρ),
        dN_rai_dt = ifelse(cond, zero(FT), dN_rai_dt),
    )
end

"""
    cloud_liquid_self_collection(acnv, pdf_c, q_lcl, ρ, N_lcl, dN_lcl_dt_au)

Compute cloud liquid self-collection rate

# Arguments
 - `acnv`: 2-moment autoconversion parameterization, [`CMP.AcnvSB2006`](@ref)
 - `pdf_c`: Cloud size distribution parameters, [`CMP.CloudParticlePDF_SB2006`](@ref)
 - `q_lcl`: Cloud liquid water specific content [kg/kg]
 - `ρ`: Air density [kg/m³]
 - `N_lcl`: Cloud droplet number density [1/m³]
 - `dN_lcl_dt_au`: Rate of change of cloud droplets number density due to autoconversion [1/m³/s]

# Returns
 - The cloud droplets number density tendency due to collisions of cloud droplets
    that produce larger cloud droplets (self-collection)
"""
function cloud_liquid_self_collection(
    acnv::CMP.AcnvSB2006, pdf_c::CMP.CloudParticlePDF_SB2006, q_lcl, ρ, N_lcl, dN_lcl_dt_au,
)
    FT = UT.promote_typeof(q_lcl, ρ, N_lcl, dN_lcl_dt_au)
    (; kcc, ρ0) = acnv
    (; νc) = pdf_c
    ϵ = UT.ϵ_numerics(FT)

    L_lcl = ρ * q_lcl
    N̄_lcl = bounded_number(pdf_c, max(q_lcl, ϵ), ρ, N_lcl)
    # Eq. (9) from SB2006 for the bounded distribution, net of autoconversion,
    # with the loss of droplets applied to the droplets of the state:
    #   ∂N_c/∂t = -(N_c / N̄_c) * k_cc (ν_c + 2) / (ν_c + 1) (ρ₀ / ρ) L_c² - ∂N_c/∂t|_au
    dN_lcl_dt_sc = -(max(N_lcl, zero(FT)) / N̄_lcl) * kcc * (νc + 2) / (νc + 1) * (ρ0 / ρ) * L_lcl^2 - dN_lcl_dt_au

    cond = q_lcl < UT.ϵ_numerics(FT)
    return ifelse(cond, FT(0), dN_lcl_dt_sc)
end

"""
    autoconversion_and_cloud_liquid_self_collection(scheme, q_lcl, q_rai, ρ, N_lcl)

Compute autoconversion and cloud liquid self-collection rates

# Arguments
 - `scheme`: 2-moment rain autoconversion parameterization, [`CMP.SB2006`](@ref)
 - `q_lcl`: Cloud liquid water specific content [kg/kg]
 - `q_rai`: Rain water specific content [kg/kg]
 - `ρ`: Air density [kg/m³]
 - `N_lcl`: Cloud droplet number density [1/m³]

# Returns
 - `(au, sc)`: A `NamedTuple` containing the autoconversion rate and the
    cloud liquid self-collection rate.
"""
function autoconversion_and_cloud_liquid_self_collection(
    (; acnv, pdf_c)::CMP.SB2006, q_lcl, q_rai, ρ, N_lcl,
)

    au = autoconversion(acnv, pdf_c, q_lcl, q_rai, ρ, N_lcl)
    sc = cloud_liquid_self_collection(acnv, pdf_c, q_lcl, ρ, N_lcl, au.dN_lcl_dt)

    return (; au, sc)
end

"""
    rain_self_collection(pdf, self, q_rai, ρ, N_rai)

Compute the rain self-collection rate

# Arguments
 - `pdf`: Rain size distribution parameters, [`CMP.RainParticlePDF_SB2006`](@ref)
 - `self`: Rain self-collection parameters, [`CMP.SelfColSB2006`](@ref)
 - `q_rai`: Rain water specific content [kg/kg]
 - `ρ`: Air density [kg/m³]
 - `N_rai`: Raindrops number density [1/m³]

# Returns
 - The raindrops number density tendency due to collisions of raindrops that
    produce larger raindrops (self-collection).
"""
function rain_self_collection(
    pdf::CMP.RainParticlePDF_SB2006, self::CMP.SelfColSB2006, q_rai, ρ, N_rai,
)
    FT = UT.promote_typeof(q_rai, ρ, N_rai)
    (; krr, κrr, d) = self
    (; ρ0) = pdf
    ϵ = UT.ϵ_numerics(FT)

    safe_q_rai = max(q_rai, ϵ)
    safe_N_rai = max(N_rai, ϵ)
    L_rai = ρ * safe_q_rai
    (; Br) = pdf_rain_parameters_mass(pdf, safe_q_rai, ρ, safe_N_rai)
    N̄_rai = bounded_number(pdf, safe_q_rai, ρ, safe_N_rai)
    # Eq. (11) from SB2006 for the bounded distribution with the number N̄_r,
    # with the loss of drops applied to the drops of the state:
    #   ∂N_r/∂t = -(N_r / N̄_r) * k_rr N̄_r L_r √(ρ₀ / ρ) (1 + κ_rr / B_r)^d
    dN_rai_dt_sc = -(max(N_rai, zero(FT)) / N̄_rai) * krr * N̄_rai * L_rai * √(ρ0 / ρ) * (1 + κrr / Br)^d

    cond = q_rai < ϵ
    return ifelse(cond, FT(0), dN_rai_dt_sc)
end

"""
    rain_breakup(pdf, brek, q_rai, ρ, N_rai, dN_rai_dt_sc)

Compute the raindrops number density tendency due to breakup of raindrops

# Arguments
 - `pdf`: Rain size distribution parameters, [`CMP.RainParticlePDF_SB2006`](@ref)
 - `brek`: Rain breakup parameters, [`CMP.BreakupSB2006`](@ref)
 - `q_rai`: Rain water specific content
 - `ρ`: Air density
 - `N_rai`: Raindrops number density
 - `dN_rai_dt_sc`: Rate of change of raindrops number density due to self-collection

# Returns
 - The raindrops number density tendency due to breakup of raindrops that produce
    smaller raindrops
"""
function rain_breakup(
    pdf::CMP.RainParticlePDF_SB2006, brek::CMP.BreakupSB2006, q_rai, ρ, N_rai, dN_rai_dt_sc,
)
    FT = UT.promote_typeof(q_rai, ρ, N_rai, dN_rai_dt_sc)
    (; Deq, Dr_th, kbr, κbr) = brek
    (; ρw) = pdf
    ϵ = UT.ϵ_numerics(FT)

    safe_q_rai = max(q_rai, ϵ)
    safe_N_rai = max(N_rai, ϵ)

    (; xr_mean) = pdf_rain_parameters(pdf, safe_q_rai, ρ, safe_N_rai)
    Dr = cbrt(xr_mean * 6 / (π * ρw))  # mean volume raindrop diameter
    ΔD = Dr - Deq

    # Dr < Dr_th:  below the threshold diameter, breakup is neglected
    # Dr ≤ Deq:    below the equilibrium diameter, breakup is a linear function
    # Dr > Deq:    above the equilibrium diameter, breakup is an exponential function
    # TODO: the exponential branch disagrees with the docs. SB2006 Eq. (13)
    # prints 2 exp(κbr ΔD) - 1, which is discontinuous at ΔD = 0;
    # docs/src/Microphysics2M.md reads it as 2 (exp(κbr ΔD) - 1), while the
    # code uses exp(κbr ΔD) - 1. Both amended forms are continuous but
    # differ by a factor of 2. Decide which is intended and align the docs.
    Φ_br = ifelse(Dr < Dr_th, FT(-1), ifelse(Dr ≤ Deq, kbr * ΔD, exp(κbr * ΔD) - 1))
    dN_rai_dt_br = -(Φ_br + 1) * dN_rai_dt_sc  # Eq. (13) from SB2006

    cond = q_rai < ϵ
    return ifelse(cond, FT(0), dN_rai_dt_br)
end

"""
    rain_self_collection_and_breakup(params, q_rai, ρ, N_rai)

Compute the raindrops self-collection and breakup rates.

# Arguments
 - `params`: 2-moment rain size distribution parameters, [`CMP.SB2006`](@ref)
    including raindrop size distribution, self collection, and breakup parameters
 - `q_rai`: Rain water specific content
 - `ρ`: Air density
 - `N_rai`: Raindrops number density

# Returns
- `(sc, br)`: A `NamedTuple` containing the raindrops self-collection and breakup rates, respectively.
"""
function rain_self_collection_and_breakup(
    (; pdf_r, self, brek)::CMP.SB2006, q_rai, ρ, N_rai,
)

    sc = rain_self_collection(pdf_r, self, q_rai, ρ, N_rai)
    br = rain_breakup(pdf_r, brek, q_rai, ρ, N_rai, sc)

    return (; sc, br)
end

"""
    cloud_terminal_velocity(pdf_c, vel_params, q_liq, ρₐ, N_liq)

Compute the number-averaged and mass-averaged terminal velocities of cloud droplets
assuming a gamma size distribution for droplet mass and the analytical Stokes-regime terminal
velocity of spherical particles.

# Arguments
- `pdf_c`: Cloud droplet size distribution parameters, [`CMP.CloudParticlePDF_SB2006`](@ref).
- `vel_params`: Terminal velocity parameters, [`CMP.StokesRegimeVelType`](@ref).
- `q_liq`: Cloud liquid water specific content [kg kg⁻¹].
- `ρₐ`: Air density [kg m⁻³].
- `N_liq`: Cloud droplet number concentration [m⁻³].

# Returns
A tuple containing the number- and mass-weighted mean fall velocities of cloud droplets in [m/s].
Individual droplet terminal velocities follow v_{term}(D) = (1/18) (ρw - ρₐ) g D^2 / μ_air with
μ_air = ρₐ * ν_air and assuming constant ν_air.
"""
function cloud_terminal_velocity(
    pdf_c::CMP.CloudParticlePDF_SB2006,
    (; ρw, grav, ν_air)::CMP.StokesRegimeVelType,
    q_liq, ρₐ, N_liq,
)
    FT = UT.promote_typeof(q_liq, ρₐ, N_liq)
    ϵ = UT.ϵ_numerics(FT)
    (; νc, μc) = pdf_c
    safe_q_liq = max(q_liq, ϵ)
    safe_N_liq = max(N_liq, ϵ)
    (; Bc) = pdf_cloud_parameters_mass(pdf_c, safe_q_liq, ρₐ, safe_N_liq)
    N̄_liq = bounded_number(pdf_c, safe_q_liq, ρₐ, safe_N_liq)

    terminal_velocity_prefactor = FT(1 / 18) * cbrt((FT(6) / ρw / FT(π))^2) * (ρw / ρₐ - 1) * grav / ν_air
    vt0 = terminal_velocity_prefactor * DT.generalized_gamma_Mⁿ(νc, μc, Bc, N̄_liq, FT(2 / 3)) / N̄_liq
    vt1 = terminal_velocity_prefactor * DT.generalized_gamma_Mⁿ(νc, μc, Bc, N̄_liq, FT(5 / 3)) / ρₐ / safe_q_liq

    cond = q_liq < ϵ
    return (ifelse(cond, FT(0), vt0), ifelse(cond, FT(0), vt1))
end

"""
    rain_terminal_velocity(scheme::CMP.SB2006, vel, q_rai, ρ, N_rai)

Compute the raindrops terminal velocity.

# Arguments
 - `scheme`: [`CMP.SB2006`](@ref) 2-moment scheme parameters
   (the rain size distribution parameters are taken from its `pdf_r` field)
 - `vel`: Terminal velocity parameters,
   [`CMP.SB2006VelType`](@ref) or [`CMP.Chen2022VelTypeRain`](@ref)
 - `q_rai`: Rain water specific content
 - `ρ`: Air density
 - `N_rai`: Raindrops number density

# Returns
A tuple containing the number and mass weighted mean fall velocities of raindrops in [m/s],
assuming an exponential size distribution from Seifert and Beheng 2006.
The fall velocity of individual rain drops is parameterized:
 - assuming an empirical relation similar to Rogers (1993) for `vel::CMP.SB2006VelType`,
 - following Chen et. al 2022, DOI: 10.1016/j.atmosres.2022.106171 for `vel::CMP.Chen2022VelTypeRain`.
"""
function rain_terminal_velocity(
    (; pdf_r)::CMP.SB2006, (; ρ0, aR, bR, cR)::CMP.SB2006VelType, q_rai, ρ, N_rai,
)
    FT = UT.promote_typeof(q_rai, ρ, N_rai)
    ϵ = UT.ϵ_numerics(FT)
    safe_q_rai = max(q_rai, ϵ)
    safe_N_rai = max(N_rai, ϵ)

    (; Dr_mean) = pdf_rain_parameters(pdf_r, safe_q_rai, ρ, safe_N_rai)
    _pa0, _pb0, _pa1, _pb1 =
        _sb_rain_terminal_velocity_helper(1 / Dr_mean, aR, bR, cR)

    vt0 = max(0, sqrt(ρ0 / ρ) * (aR * _pa0 - bR * _pb0 / (1 + cR * Dr_mean)))
    vt1 = max(0, sqrt(ρ0 / ρ) * (aR * _pa1 - bR * _pb1 / (1 + cR * Dr_mean)^4))

    cond = q_rai < ϵ
    return (ifelse(cond, FT(0), vt0), ifelse(cond, FT(0), vt1))
end
function rain_terminal_velocity(
    (; pdf_r)::CMP.SB2006, vel::CMP.Chen2022VelTypeRain, q_rai, ρ, N_rai,
)
    FT = UT.promote_typeof(q_rai, ρ, N_rai)
    aiu, bi, ciu = CO.Chen2022_vel_coeffs(vel, ρ)
    ϵ = UT.ϵ_numerics(FT)
    safe_q_rai = max(q_rai, ϵ)
    safe_N_rai = max(N_rai, ϵ)
    (; Dr_mean) = pdf_rain_parameters(pdf_r, safe_q_rai, ρ, safe_N_rai)

    # It should be (ϕ^κ * vt0, ϕ^κ * vt3), but for rain drops ϕ = 1 and κ = 0
    vt0 = sum(map((a, b, c) -> CO.Chen2022_exponential_pdf(a, b, c, Dr_mean, 0), aiu, bi, ciu))
    vt3 = sum(map((a, b, c) -> CO.Chen2022_exponential_pdf(a, b, c, Dr_mean, 3), aiu, bi, ciu))

    cond = q_rai < ϵ
    return (ifelse(cond, FT(0), max(0, vt0)), ifelse(cond, FT(0), max(0, vt3)))
end
function _sb_rain_terminal_velocity_helper(λr, aR, bR, cR)
    # Integrate velocity of particles over a range of r with
    # positive terminal velocity (v = aR - bR exp(-lambda D))
    _rc = -1 / (2 * cR) * log(aR / bR)
    _Γ_1(t) = exp(-t)
    _Γ_4(t) = (t^3 + 3 * t^2 + 6 * t + 6) * exp(-t)
    _pa0 = _Γ_1(2 * _rc * λr)
    _pb0 = _Γ_1(2 * _rc * (λr + cR))
    _pa1 = _Γ_4(2 * _rc * λr) / 6
    _pb1 = _Γ_4(2 * _rc * (λr + cR)) / 6
    return (_pa0, _pb0, _pa1, _pb1)
end

"""
    Γ_incl(a, x)

Returns the approximation of an incomplete gamma function for a ∈ {-1.0, -0.101}, and x in [0.067 1.82]
"""
function Γ_incl(a, x)
    FT = UT.promote_typeof(a, x)
    #return exp(-x) / ((FT(1.5) - FT(0.54) * a) * x^(FT(0.46) - FT(0.75) * a))
    return exp(-x) / (
        (FT(0.33) - FT(0.7) * a) * x^(FT(0.08) - FT(0.93) * a) +
        (FT(1.34) - FT(0.1) * a) * x^(FT(0.8) - a)
    )
end

"""
    rain_evaporation(scheme, aps, tps, q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, N_rai, T)

Compute the evaporation of raindrop number and mass.

# Arguments
  - `scheme`: precipitation formation scheme, [`CMP.SB2006`](@ref). Notably, need the fields:
    + `pdf_r`: Raindrop size distribution parameters, [`CMP.RainParticlePDF_SB2006`](@ref)
    + `evap`: evaporation parameterization scheme, [`CMP.EvaporationSB2006`](@ref)
  - `aps`: air properties, [`CMP.AirProperties`](@ref)
  - `tps`: thermodynamics parameters, [`ThermodynamicsParameters`](@extref Thermodynamics.Parameters.ThermodynamicsParameters)
  - `q_tot`, `q_lcl`, `q_icl`, `q_rai`, `q_sno`: total water,
     cloud liquid water, cloud ice, rain and snow specific contents, [kg kg⁻¹]
  - `ρ`: air density [kg m⁻³]
  - `ρn_rai`: raindrops number density [m⁻³]
  - `T`: air temperature [K]

# Returns
  - A NamedTuple `(; ∂ₜρn_rai, ∂ₜq_rai)` with
    + `∂ₜρn_rai`: tendency of raindrops number density [m⁻³ s⁻¹]
    + `∂ₜq_rai`: tendency of rain water specific content [kg kg⁻¹ s⁻¹]

These are computed assuming a power law velocity relation for the
fall velocity of individual drops and an exponential drop size distribution.
"""
function rain_evaporation(
    (; pdf_r, evap)::CMP.SB2006, aps::CMP.AirProperties, tps::TDI.PS,
    q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, ρn_rai, T,
)
    # the early return below must match the main path's type for any mix of
    # plain-float and Dual arguments
    FT = UT.promote_typeof(q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, ρn_rai, T)
    ϵ = UT.ϵ_numerics(FT)

    S = TDI.supersaturation_over_liquid(tps, q_tot, q_lcl + q_rai, q_icl + q_sno, ρ, T)

    (; ν_air, D_vapor) = aps
    (; α, β, ρ0) = evap
    ρw = pdf_r.ρw
    x_star = pdf_r.xr_min
    G = CO.G_func_liquid(aps, tps, T)

    safe_q_rai = max(q_rai, ϵ)
    safe_N_rai = max(ρn_rai, ϵ)

    (; xr_mean) = pdf_rain_parameters(pdf_r, safe_q_rai, ρ, safe_N_rai)
    Dr = cbrt(6 * xr_mean / (π * ρw))

    t_star = cbrt(FT(6) * x_star / xr_mean)
    a_vent_0 = evap.a_vent_0_coeff * Γ_incl(FT(-1), t_star)
    b_vent_0 = evap.b_vent_0_coeff * Γ_incl(evap.β_vent_0, t_star)

    a_vent_1 = evap.a_vent_1
    b_vent_1 = evap.b_vent_1

    N_Re = α * xr_mean^β * sqrt(ρ0 / ρ) * Dr / ν_air
    # cbrt(Schmidt) and sqrt(Reynolds) are identical for both ventilation moments, so compute once
    # (libm cbrt is not reliably CSE'd across the two uses).
    cbrt_Sc = cbrt(ν_air / max(D_vapor, UT.ϵ_numerics(FT)))
    sqrt_N_Re = sqrt(N_Re)
    Fv0 = a_vent_0 + b_vent_0 * cbrt_Sc * sqrt_N_Re
    Fv1 = a_vent_1 + b_vent_1 * cbrt_Sc * sqrt_N_Re

    # Rates of the bounded distribution with the number N̄_r,
    # with the loss of drops applied to the drops of the state:
    #   ∂q_r/∂t = 2π G S N̄_r D̄_r F_v1 / ρ,   ∂N_r/∂t = (N_r / N̄_r) * 2π G S N̄_r D̄_r F_v0 / x̄_r
    N̄_rai = bounded_number(pdf_r, safe_q_rai, ρ, safe_N_rai)
    ∂ₜq_rai = min(zero(FT), 2 * FT(π) * G * S * N̄_rai * Dr * Fv1 / ρ)
    ∂ₜρn_rai = min(zero(FT), (max(ρn_rai, zero(FT)) / N̄_rai) * 2 * FT(π) * G * S * N̄_rai * Dr * Fv0 / xr_mean)

    cond = (q_rai < ϵ) | (S ≥ 0)
    ∂ₜρn_rai = ifelse(cond, FT(0), ∂ₜρn_rai)
    ∂ₜq_rai = ifelse(cond, FT(0), ∂ₜq_rai)

    return (; ∂ₜρn_rai, ∂ₜq_rai)
end

"""
    ∂rain_evaporation_∂N_rai_∂q_rai(sb, aps, tps, q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, N_rai, T)

Returns the leading-order derivatives of the rain evaporation tendencies with
respect to rain specific content `q_rai` and rain number concentration N_rai.

Uses a donor-based leading-order approximation:
- ∂(∂ₜρn_rai/ρ)/∂N_rai ≈ ∂ₜρn_rai / N_rai  (number tendency, first)
- ∂(∂ₜq_rai)/∂q_rai ≈ ∂ₜq_rai / q_rai  (mass tendency, second)

# Returns
`NamedTuple` with fields `(; ∂N_rai, ∂q_rai)`.
"""
@inline function ∂rain_evaporation_∂N_rai_∂q_rai(
    sb::CMP.SB2006, aps::CMP.AirProperties, tps::TDI.PS,
    q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, N_rai, T,
)
    FT = eltype(q_tot)
    ϵ = UT.ϵ_numerics(FT)
    result = rain_evaporation(sb, aps, tps, q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, N_rai, T)
    ∂N_rai = ifelse(N_rai > ϵ, result.∂ₜρn_rai / N_rai, zero(result.∂ₜρn_rai))
    ∂q_rai = ifelse(q_rai > ϵ, result.∂ₜq_rai / q_rai, zero(result.∂ₜq_rai))
    return (; ∂N_rai, ∂q_rai)
end

"""
    number_tendency_from_mass_limits(params, q, n)

Compute the specific number tendency (rate of change) to relax the mean
particle mass, `x = q / n` [kg], towards the physical bounds `[x_min, x_max]`
[kg].

The relaxation tendency is given by

    ∂n/∂t = (n_target - n) / τ

where `n_target` is the specific number that corresponds to the nearest
valid mean particle mass,

    n_target = q / clamp(x, x_min, x_max)

# Arguments
  - `params`: Number concentration adjustment parameters, a `NamedTuple` with fields:
    + `x_min`: Minimum allowed mean particle mass [kg]
    + `x_max`: Maximum allowed mean particle mass [kg]
    + `τ`: Relaxation timescale [s]
  - `q`: Specific mass (mass mixing ratio) [kg/kg]
  - `n`: Specific number (number mixing ratio) [1/kg]

# Returns
- The rate of change of specific number [1/(kg·s)] needed to bring the mean mass within the valid bounds.
"""
function number_tendency_from_mass_limits((; x_min, x_max, τ), q, n)
    # The mean particle mass is x = q / n.
    # When q == 0, the target n is zero (no mass -> no particles).
    # Otherwise, n_target is bounded between q / x_max and q / x_min.
    # This also naturally handles x_min == 0 (where q / x_min yields Inf).
    FT = UT.promote_typeof(q, n)
    ϵ = UT.ϵ_numerics(FT)
    n_target = ifelse(q < ϵ, zero(FT), clamp(n, q / x_max, q / x_min))
    return (n_target - n) / τ
end

# Additional double moment autoconversion and accretion parametrizations:
# - Khairoutdinov and Kogan (2000)
# - Beheng (1994)
# - Tripoli and Cotton (1980)
# - Liu and Daum (2004)

"""
    conv_q_lcl_to_q_rai(scheme, q_lcl, ρ, N_d, smooth_transition = false)

Compute the `q_rai` tendency due to collisions between cloud droplets
(autoconversion).

# Arguments
 - `scheme` - autoconversion scheme parameters
   (the autoconversion parameters are taken from its `acnv` field):
   - Khairoutdinov and Kogan (2000) for `scheme::CMP.KK2000`
   - Beheng (1994) for `scheme::CMP.B1994`
   - Tripoli and Cotton (1980) for `scheme::CMP.TC1980`
   - Liu and Daum (2004) for `scheme::CMP.LD2004`
 - `q_lcl` - cloud liquid water specific content
 - `ρ` - air density
 - `N_d` - prescribed cloud droplet number concentration
 - `smooth_transition` - for the `CMP.B1994`, `CMP.TC1980` and `CMP.LD2004`
   schemes, an optional flag that smoothes their threshold behavior if set
   to `true`. The default value is `false`.
"""
function conv_q_lcl_to_q_rai((; acnv)::CMP.KK2000, q_lcl, ρ, N_d)
    A_N = CMP.KK2000_autoconversion_coefficient(acnv, N_d)
    return CO.KK2000_autoconversion(acnv, A_N, q_lcl, ρ)
end
function conv_q_lcl_to_q_rai((; acnv)::CMP.B1994, q_lcl, ρ, N_d, smooth_transition = false)
    q_lcl = max(0, q_lcl)
    (; C, a, b, c, N_0, k, d_low, d_high) = acnv
    d = zero(q_lcl)
    if smooth_transition
        d_low_acnv_fraction = CO.logistic_function(N_d, N_0, k)
        d_high_acnv_fraction = 1 - d_low_acnv_fraction
        d = d_low_acnv_fraction * d_low + d_high_acnv_fraction * d_high
    else
        d = N_d >= N_0 ? d_low : d_high
    end
    return C * d^a * (q_lcl * ρ)^b * N_d^c / ρ
end
function conv_q_lcl_to_q_rai((; acnv)::CMP.TC1980, q_lcl, ρ, N_d, smooth_transition = false)
    #TODO - The original paper is actually formulated for mixing ratios, not specific contents
    q_lcl = max(0, q_lcl)
    (; m0_liq_coeff, me_liq, D, a, b, r_0, k) = acnv
    q_liq_threshold = m0_liq_coeff * N_d / ρ * r_0^me_liq
    output =
        smooth_transition ? CO.logistic_function(q_lcl, q_liq_threshold, k) :
        CO.heaviside(q_lcl - q_liq_threshold)
    return D * q_lcl^a * N_d^b * output
end
function conv_q_lcl_to_q_rai(
    (; ρ_w, R_6C_0, E_0, k)::CMP.LD2004, q_lcl, ρ, N_d, smooth_transition = false,
)
    if q_lcl <= UT.ϵ_numerics(q_lcl)
        return zero(UT.promote_typeof(q_lcl, ρ, N_d))
    else
        # Mean volume radius in microns (assuming spherical cloud droplets)
        r_vol = cbrt(3 * q_lcl * ρ / 4 / π / ρ_w / N_d) * 1_000_000

        # Assumed size distribution: modified gamma distribution
        β_6 = cbrt((r_vol + 3) / r_vol)
        E = E_0 * β_6^6
        R_6 = β_6 * r_vol
        R_6C = R_6C_0 / cbrt(sqrt(q_lcl * ρ)) / sqrt(R_6)  # cbrt(sqrt(x)) = x^(1/6)

        output =
            smooth_transition ? CO.logistic_function(R_6, R_6C, k) :
            CO.heaviside(R_6 - R_6C)
        return E * (q_lcl * ρ)^3 / N_d / ρ * output
    end
end
"""
    accretion(scheme::CMP.KK2000, q_lcl, q_rai, ρ)
    accretion(scheme::CMP.B1994, q_lcl, q_rai, ρ)
    accretion(scheme::CMP.TC1980, q_lcl, q_rai)

Compute the accretion rate of rain.

# Arguments
 - `scheme` - accretion scheme parameters
   (the accretion parameters are taken from its `accr` field):
   - Khairoutdinov and Kogan (2000) for `scheme::CMP.KK2000`
   - Beheng (1994) for `scheme::CMP.B1994`
   - Tripoli and Cotton (1980) for `scheme::CMP.TC1980`
 - `q_lcl` - cloud liquid water specific content
 - `q_rai` - rain water specific content
 - `ρ` - air density (for `CMP.KK2000` and `CMP.B1994` only)
"""
accretion((; accr)::CMP.KK2000, q_lcl, q_rai, ρ) = CO.KK2000_accretion(accr, q_lcl, q_rai, ρ)

function accretion((; accr)::CMP.B1994, q_lcl, q_rai, ρ)
    q_lcl = max(0, q_lcl)
    q_rai = max(0, q_rai)
    (; A) = accr
    return A * q_lcl * ρ * q_rai
end

function accretion((; accr)::CMP.TC1980, q_lcl, q_rai)
    #TODO - The original paper is actually formulated for mixing ratios, not specific contents
    q_lcl = max(0, q_lcl)
    q_rai = max(0, q_rai)
    (; A) = accr
    return A * q_lcl * q_rai
end

end # module
