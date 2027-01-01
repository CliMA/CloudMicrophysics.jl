"""
Double-moment bulk microphysics parametrizations including:
 - autoconversion, accretion, self-collection, breakup and rain evaporation rates from Seifert and Beheng 2006.
 - bounds of the number by the limits of the mean particle mass.
 - additional double-moment bulk microphysics autoconversion and accretion rates
   from: Khairoutdinov and Kogan 2000, Beheng 1994, Tripoli and Cotton 1980, and
   Liu and Daum 2004.
"""
module Microphysics2M

import ..ThermodynamicsInterface as TDI
import ..Common as CO
import ..Parameters as CMP
import ..Utilities as UT
import ..SizeDistributions as SD

export autoconversion,
    accretion,
    cloud_liquid_self_collection,
    autoconversion_and_cloud_liquid_self_collection,
    conv_q_lcl_to_q_rai,
    rain_evaporation,
    rain_self_collection,
    rain_breakup,
    rain_self_collection_and_breakup,
    number_bounded_by_mass_limits

### ----- ###
### RATES ###
### ----- ###

"""
    autoconversion(acnv, d_lcl, d_rai, ρ)

Compute the rates of the autoconversion, the formation of raindrops by collisions between cloud droplets.

The equation is in the section [The Seifert and Beheng (2006) parameterization](@ref).

# Arguments
 - `acnv`: Autoconversion parameters, [`CMP.AcnvSB2006`](@ref)
 - `d_lcl`: Size distribution of the cloud droplets, [`SD.SizeDistribution`](@ref)
 - `d_rai`: Size distribution of the raindrops, [`SD.SizeDistribution`](@ref)
 - `ρ`: Air density [kg/m³]

# Returns
 - `(; dL_lcl_dt, dN_lcl_dt, dL_rai_dt, dN_rai_dt)`:
   rates of change of the mass `L` [kg/m³/s] and the number `N` [1/m³/s]
   of the cloud droplets (`lcl`) and the raindrops (`rai`), negative for a loss
"""
function autoconversion(acnv::CMP.AcnvSB2006, d_lcl, d_rai, ρ)
    (; kcc, m_star, ρ0, A, a, b) = acnv
    (L_lcl, L_rai) = (d_lcl.L, d_rai.L)
    m_lcl = min(m_star, d_lcl.m̄)
    L_liq = L_lcl + L_rai
    # Eq. (6) from SB2006, ϕ_au = A τ^a (1 - τ^a)^b with τ = L_r / (L_c + L_r).
    # The code evaluates it from log(τ^a) = -a log(1 + L_c / L_r),
    # so that the difference 1 - τ^a keeps its accuracy where most of the liquid is rain.
    # τ^a has a vertical tangent at τ = 0; the ifelse keeps the derivative with respect to the rain finite there.
    log_τᵃ = -a * log1p(L_lcl / L_rai)
    ϕ_au = A * exp(log_τᵃ) * (-expm1(log_τᵃ))^b
    ϕ_au = ifelse(UT.is_absent(d_rai), zero(ϕ_au), ϕ_au)

    # Eq. (4) from SB2006, with L_c / (1 - τ) = L_c + L_r,
    # the ratios rₙ of the moments M⁽ⁿ⁾ = rₙ Ñ m̄ⁿ of the drop mass, and m̄_c limited to at most m*:
    #   ∂L_r/∂t = k_cc / (r₂ʳ m*) (2 r₃ - r₂²) m̄_c² (L_c² + ϕ_au (L_c + L_r)²) ρ₀ / ρ,   r₂ʳ = 20 for the raindrops
    # Each new raindrop has the mass m*, so that ∂N_r/∂t = (∂L_r/∂t) / m*.
    # The code evaluates this number rate first, with s = m̄_c / m*:
    #   ∂N_r/∂t = k_cc (2 r₃ - r₂²) / r₂ʳ ((L_c s)² + ϕ_au ((L_c + L_r) s)²) ρ₀ / ρ
    # The squares (L s)² stay in the range of `Float32`, while L_c² m̄_c² can be below it.
    (r₂, r₃) = (SD.mass_moment_ratio(d_lcl, 2), SD.mass_moment_ratio(d_lcl, 3))
    r₂ʳ = SD.mass_moment_ratio(d_rai, 2)
    s = m_lcl / m_star
    dN_rai_dt = kcc * (2 * r₃ - r₂^2) / r₂ʳ * ((L_lcl * s)^2 + ϕ_au * (L_liq * s)^2) * ρ0 / ρ
    dN_rai_dt = ifelse(UT.is_absent(d_lcl), zero(dN_rai_dt), dN_rai_dt)
    dL_rai_dt = m_star * dN_rai_dt
    # Two droplets of the bounded distribution make one raindrop.
    # The loss of droplets applies to the droplets of the state:
    #   ∂N_c/∂t = -(N_c / Ñ_c) * 2 ∂N_r/∂t
    dN_lcl_dt = -SD.number_ratio(d_lcl) * 2 * dN_rai_dt

    return (; dL_lcl_dt = -dL_rai_dt, dN_lcl_dt, dL_rai_dt, dN_rai_dt)
end

"""
    accretion(accr::CMP.AccrSB2006, d_lcl, d_rai, ρ)

Compute the rates of the accretion, the collection of cloud droplets by raindrops.

The equation is in the section [The Seifert and Beheng (2006) parameterization](@ref).

# Arguments
 - `accr`: accretion parameters, [`CMP.AccrSB2006`](@ref)
 - `d_lcl`: Size distribution of the cloud droplets, [`SD.SizeDistribution`](@ref)
 - `d_rai`: Size distribution of the raindrops, [`SD.SizeDistribution`](@ref)
 - `ρ`: Air density [kg/m³]

# Returns
 - `(; dL_lcl_dt, dN_lcl_dt, dL_rai_dt, dN_rai_dt)`:
   rates of change of the mass `L` [kg/m³/s] and the number `N` [1/m³/s]
   of the cloud droplets (`lcl`) and the raindrops (`rai`), negative for a loss.
   `dN_rai_dt` is zero.
"""
function accretion(accr::CMP.AccrSB2006, d_lcl, d_rai, ρ)
    (; kcr, τ0, ρ0, c) = accr
    (L_lcl, L_rai) = (d_lcl.L, d_rai.L)
    # Eq. (8) from SB2006, (τ / (τ + τ₀))^c with τ = L_r / (L_c + L_r)
    ϕ_ac = (L_rai / (L_rai + τ0 * (L_lcl + L_rai)))^c

    # The rain collects the same fraction of the mass and of the number of the cloud droplets per second [1/s]:
    #   ∂L_c/∂t / L_c = ∂N_c/∂t / N_c = -k_cr L_r ϕ_ac √(ρ₀ / ρ)   (Eq. 7 from SB2006)
    collected = kcr * L_rai * ϕ_ac * sqrt(ρ0 / ρ)
    collected = ifelse(UT.is_absent(d_lcl) | UT.is_absent(d_rai), zero(collected), collected)
    dL_rai_dt = collected * L_lcl
    dN_lcl_dt = -collected * d_lcl.N

    return (; dL_lcl_dt = -dL_rai_dt, dN_lcl_dt, dL_rai_dt, dN_rai_dt = zero(dN_lcl_dt))
end

"""
    cloud_liquid_self_collection(acnv, d_lcl, ρ, dN_lcl_dt_au)

Compute the rate of change of the cloud droplet number by self-collection [1/m³/s].

It is the rate of change by all collisions between cloud droplets, minus that by autoconversion, `dN_lcl_dt_au`.
It is positive where the autoconversion removes more droplets than all collisions do.
The sum of this rate and `dN_lcl_dt_au` is never positive.
The equation is in the section [Cloud droplet self-collection](@ref).

# Arguments
 - `acnv`: 2-moment autoconversion parameterization, [`CMP.AcnvSB2006`](@ref)
 - `d_lcl`: Size distribution of the cloud droplets, [`SD.SizeDistribution`](@ref)
 - `ρ`: Air density [kg/m³]
 - `dN_lcl_dt_au`: Rate of change of cloud droplets number density due to autoconversion [1/m³/s]
"""
function cloud_liquid_self_collection(acnv::CMP.AcnvSB2006, d_lcl, ρ, dN_lcl_dt_au)
    (; kcc, ρ0) = acnv
    # Eq. (9) from SB2006, with the kernel k_cc (m₁² + m₂²).
    # The collisions in the bounded distribution remove droplets at the rate k_cc Ñ_c M⁽²⁾ ρ₀ / ρ.
    # This loss applies to the droplets of the state, and the autoconversion is subtracted:
    #   ∂N_c/∂t = -(N_c / Ñ_c) * k_cc Ñ_c M⁽²⁾ ρ₀ / ρ - ∂N_c/∂t|_au
    dN_lcl_dt_sc = -kcc * d_lcl.N * SD.mass_moment(d_lcl, 2) * (ρ0 / ρ) - dN_lcl_dt_au
    return ifelse(UT.is_absent(d_lcl), zero(dN_lcl_dt_sc), dN_lcl_dt_sc)
end

"""
    autoconversion_and_cloud_liquid_self_collection(acnv, d_lcl, d_rai, ρ)

Compute autoconversion and cloud liquid self-collection rates.

# Arguments
 - `acnv`: autoconversion parameters, [`CMP.AcnvSB2006`](@ref)
 - `d_lcl`: Size distribution of the cloud droplets, [`SD.SizeDistribution`](@ref)
 - `d_rai`: Size distribution of the raindrops, [`SD.SizeDistribution`](@ref)
 - `ρ`: Air density [kg/m³]

# Returns
 - `(; au, sc)`: the rates `au` of [`autoconversion`](@ref), a `NamedTuple`,
   and the rate `sc` of [`cloud_liquid_self_collection`](@ref) [1/m³/s]
"""
function autoconversion_and_cloud_liquid_self_collection(acnv::CMP.AcnvSB2006, d_lcl, d_rai, ρ)
    au = autoconversion(acnv, d_lcl, d_rai, ρ)
    sc = cloud_liquid_self_collection(acnv, d_lcl, ρ, au.dN_lcl_dt)

    return (; au, sc)
end

"""
    rain_self_collection(self, d_rai, ρ)

Compute the rate of change of the raindrop number by self-collection [1/m³/s].

Two raindrops that collide form one larger raindrop, so the rate is at most zero.
The equation is in the section [Raindrop self-collection](@ref).

# Arguments
 - `self`: Rain self-collection parameters, [`CMP.SelfColSB2006`](@ref)
 - `d_rai`: Size distribution of the raindrops, [`SD.ExponentialDistribution`](@ref)
 - `ρ`: Air density [kg/m³]
"""
function rain_self_collection(self::CMP.SelfColSB2006, d_rai::SD.ExponentialDistribution, ρ)
    (; krr, κrr, d, ρ0) = self
    # ⟨m^(1/3)⟩ = m̄^(1/3) ⟨D̂⟩ = (m̄ / 6)^(1/3), because m = m̄ D̂³,
    # and the mean of D̂ over the exponential distribution is 6^(-1/3)
    m_cbrt = cbrt(d_rai.m̄ / 6)
    # Eq. (11) from SB2006 for the bounded distribution, with the loss of drops applied to the drops of the state:
    #   ∂N_r/∂t = -(N_r / Ñ_r) * k_rr Ñ_r L_r √(ρ₀ / ρ) (1 + κ_rr ⟨m^(1/3)⟩)^d
    dN_rai_dt_sc = -krr * d_rai.N * d_rai.L * √(ρ0 / ρ) * (1 + κrr * m_cbrt)^d
    return ifelse(UT.is_absent(d_rai), zero(dN_rai_dt_sc), dN_rai_dt_sc)
end

"""
    rain_breakup(brek, d_rai, dN_rai_dt_sc)

Compute the rate of change of the raindrop number by breakup [1/m³/s].

Breakup forms smaller raindrops, so the rate is at least zero.
It is zero where the diameter of a drop of the mean mass is below the threshold `Dr_th` of `brek`.
The equation is in the section [Raindrops breakup](@ref).

# Arguments
 - `brek`: Rain breakup parameters, [`CMP.BreakupSB2006`](@ref)
 - `d_rai`: Size distribution of the raindrops, [`SD.ExponentialDistribution`](@ref)
 - `dN_rai_dt_sc`: Rate of change of raindrops number density due to self-collection [1/m³/s]
"""
function rain_breakup(brek::CMP.BreakupSB2006, d_rai::SD.ExponentialDistribution, dN_rai_dt_sc)
    (; D_br, Dr_th, kbr, κbr) = brek

    D_eq = SD.equivalent_diameter(d_rai)  # diameter of a drop of the mean mass
    ΔD = D_eq - D_br

    # SB2006 print 2 exp(κ_br ΔD) - 1 above the equilibrium diameter, which is discontinuous at ΔD = 0.
    Φ_with_breakup = ifelse(D_eq ≤ D_br, kbr * ΔD, exp(κbr * ΔD) - 1)
    Φ_br = ifelse(D_eq < Dr_th, -one(ΔD), Φ_with_breakup)  # no breakup below the threshold diameter
    dN_rai_dt_br = -(Φ_br + 1) * dN_rai_dt_sc  # Eq. (13) from SB2006

    return ifelse(UT.is_absent(d_rai), zero(dN_rai_dt_br), dN_rai_dt_br)
end

"""
    rain_self_collection_and_breakup(self, brek, d_rai, ρ)

Compute the raindrops self-collection and breakup rates.

# Arguments
 - `self`: raindrop self-collection parameters, [`CMP.SelfColSB2006`](@ref)
 - `brek`: raindrop breakup parameters, [`CMP.BreakupSB2006`](@ref)
 - `d_rai`: Size distribution of the raindrops, [`SD.ExponentialDistribution`](@ref)
 - `ρ`: Air density [kg/m³]

# Returns
- `(; sc, br)`: the rates of change of the raindrop number [1/m³/s]
  by [`rain_self_collection`](@ref) and by [`rain_breakup`](@ref)
"""
function rain_self_collection_and_breakup(
    self::CMP.SelfColSB2006, brek::CMP.BreakupSB2006, d_rai::SD.ExponentialDistribution, ρ,
)
    sc = rain_self_collection(self, d_rai, ρ)
    br = rain_breakup(brek, d_rai, sc)

    return (; sc, br)
end


"""
    rain_evaporation(evap, d_rai, aps, tps, q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, T)

Compute the rates of change of the mass and the number of the raindrops by evaporation.

Both rates are at most zero.
They are zero without rain, and where the air is saturated or supersaturated over liquid.
The mass rate assumes an exponential size distribution and a power law for the fall speed of a drop,
see [Rain evaporation](@ref).
The number rate keeps the mean drop mass `L / N` of the state: `dN_rai_dt / N = dL_rai_dt / L`.

# Arguments
  - `evap`: evaporation parameters, [`CMP.EvaporationSB2006`](@ref)
  - `d_rai`: Size distribution of the raindrops, [`SD.ExponentialDistribution`](@ref)
  - `aps`: air properties, [`CMP.AirProperties`](@ref)
  - `tps`: thermodynamics parameters, [`ThermodynamicsParameters`](@extref Thermodynamics.Parameters.ThermodynamicsParameters)
  - `q_tot`, `q_lcl`, `q_icl`, `q_rai`, `q_sno`: total water,
     cloud liquid water, cloud ice, rain and snow specific contents [kg kg⁻¹], which set the supersaturation
  - `ρ`: air density [kg m⁻³]
  - `T`: air temperature [K]

# Returns
  - `(; dL_rai_dt, dN_rai_dt)`: the rates of change of the mass [kg/m³/s] and the number [1/m³/s] of the raindrops
"""
function rain_evaporation(
    evap::CMP.EvaporationSB2006, d_rai::SD.ExponentialDistribution, aps::CMP.AirProperties, tps::TDI.PS,
    q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, T,
)
    # the early returns have the type of the rates
    FT = UT.promote_typeof(
        q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, d_rai.N, T, evap.α, aps.ν_air, TDI.Rᵥ(tps), d_rai.particle.ρ,
    )
    none = (; dL_rai_dt = zero(FT), dN_rai_dt = zero(FT))
    UT.is_absent(d_rai) && return none
    S = TDI.supersaturation_over_liquid(tps, q_tot, q_lcl + q_rai, q_icl + q_sno, ρ, T)
    S ≥ 0 && return none

    G = CO.G_func_liquid(aps, tps, T)
    (; D_eq, F̄_v) = rain_ventilation(evap, d_rai, aps, ρ)

    # Mass rate of the bounded distribution with the number Ñ_r, and number rate at the mean drop mass of the state:
    #   ∂L_r/∂t = 2π G S ∫ D F_v(D) N′(D) dD = 2π G S Ñ_r D_eq F̄_v,   ∂N_r/∂t = (N_r / L_r) ∂L_r/∂t
    dL_rai_dt = 2 * (π * G * S * d_rai.Ñ * D_eq * F̄_v)  # `2π * G` would be a `Float64` also in `Float32`
    dN_rai_dt = d_rai.N / d_rai.L * dL_rai_dt
    return (; dL_rai_dt, dN_rai_dt)
end

"""
    rain_ventilation(evap, d_rai, aps, ρ)

Return the factors `(; D_eq, F̄_v)` of the ventilation integral of the raindrops, `∫ D F_v(D) N′(D) dD = Ñ_r D_eq F̄_v`.

The heat and the vapor that the raindrops exchange with the air are proportional to this integral.
`F_v(D)` is the ventilation factor of a drop of the diameter `D`, and `Ñ_r` is the number of the size distribution.
The factors are

  - `D_eq`: diameter of a drop of the mean mass [m].
  - `F̄_v`: mean of `F_v(D)` over the drops, weighted with their diameter,
    times the ratio `6^(-1/3)` of the mean diameter to `D_eq` [-].

`F̄_v` assumes a power law of the drop mass for the fall speed, see [Rain evaporation](@ref).

# Arguments
  - `evap`: evaporation parameters, [`CMP.EvaporationSB2006`](@ref)
  - `d_rai`: Size distribution of the raindrops, [`SD.ExponentialDistribution`](@ref)
  - `aps`: air properties, [`CMP.AirProperties`](@ref)
  - `ρ`: air density [kg m⁻³]
"""
@inline function rain_ventilation(
    evap::CMP.EvaporationSB2006, d_rai::SD.ExponentialDistribution, aps::CMP.AirProperties, ρ,
)
    (; α, β, ρ0, a_vent_1, b_vent_1) = evap
    (; ν_air, D_vapor) = aps
    (; m̄) = d_rai
    D_eq = SD.equivalent_diameter(d_rai)
    N_Re = α * m̄^β * sqrt(ρ0 / ρ) * D_eq / ν_air
    N_Sc = ν_air / D_vapor
    F̄_v = a_vent_1 + b_vent_1 * cbrt(N_Sc) * sqrt(N_Re)
    return (; D_eq, F̄_v)
end

"""
    number_bounded_by_mass_limits(d, sat_excess = 0)

Return the number [1/m³] of the particles of the state, bounded by the limits `[m_min, m_max]` of the mean particle mass.

A host can replace the number `N` of its state by this number.
The mean particle mass is then within the limits, if the particles have mass.

- With mass (`L ≥ ϵ_numerics`, see [`UT.is_absent`](@ref)), it is the number `Ñ` of the size distribution,
  `clamp(N, L / m_max, L / m_min)`.
  Mass without number gets `L / m_max`. With `m_min = 0`, there is no upper limit.
- Without mass, it is `N` where the vapor exceeds saturation (`sat_excess > 0`),
  because these particles can still gain mass. Otherwise it is zero.

The reasons are in [Numbers outside the limits of the mean mass](@ref).

# Arguments
- `d`: size distribution of the particles, [`SD.SizeDistribution`](@ref)
- `sat_excess`: vapor in excess of saturation [kg/kg]
"""
@inline function number_bounded_by_mass_limits(d::SD.SizeDistribution, sat_excess = 0)
    N_without_mass = ifelse(sat_excess > 0, d.N, zero(d.N))
    return ifelse(UT.is_absent(d), N_without_mass, d.Ñ)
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
