"""
    MicrophysicsNonEq

Non-equilibrium bulk microphysics scheme for cloud condensate formation.

Implements relaxation-to-equilibrium approach for:
- Condensation and evaporation of cloud liquid water
- Deposition and sublimation of cloud ice

See also: [`CloudMicrophysics.Microphysics1M`](@ref) for precipitating hydrometeor processes
and [`CloudMicrophysics.MicrophysicsSolvers`](@ref) for coupled cell time integration with
joint vapor relaxation.
"""
module MicrophysicsNonEq

import ..Parameters as CMP
import ..ThermodynamicsInterface as TDI
import ..Common as CO
import ..Utilities as UT
import ..HetIceNucleation as IN

export τ_relax
export conv_q_vap_to_q_lcl
export conv_q_vap_to_q_icl
export τ_vap_to_q_lcl
export τ_vap_to_q_icl
export τ_reverse_vap_to_q_icl
export relaxation_q_vap_to_q_lcl
export relaxation_q_vap_to_q_icl
export INP_limiter
export ice_deposition_limits
export ice_deposition_blocked
export dqcld_dT
export gamma_helper

"""
    τ_relax(ice, air_properties, q_icl, ρ)
    τ_relax(ice, air_properties, frostenberg, q_icl, T, ρ)
    τ_relax(ice, air_properties, fit, q_icl, T, ρ)

Computes the deposition/sublimation relaxation timescale.

The first method uses the prescribed cloud-ice number concentration
`N_0` from `CloudIce`; the second derives the ice-crystal
number from the Frostenberg et al. (2023) INP parameterization
(see DOI: 10.5194/acp-23-10883-2023); the third uses the prescribed
temperature fit `N_ice(T)` of [`ice_number_concentration`](@ref).

Arguments:
  - cloud microphysics and air parameters
  - q_icl [kg/kg] - cloud ice specific humidity
  - T [K] - air temperature (Frostenberg and temperature-fit methods only)
  - ρ [kg/m³] - air density
"""
@inline function τ_relax(
    (; ρᵢ, N_0)::CMP.CloudIce, (; D_vapor)::CMP.AirProperties, q_icl, ρ,
)
    return _τ_relax(ρᵢ, D_vapor, N_0, q_icl, ρ)
end
@inline function τ_relax(
    (; ρᵢ)::CMP.CloudIce, (; D_vapor)::CMP.AirProperties,
    fit::CMP.IceNumberTemperatureFit, q_icl, T, ρ,
)
    return _τ_relax(ρᵢ, D_vapor, ice_number_concentration(fit, T), q_icl, ρ)
end

# Kernel shared by the prescribed and the temperature-dependent ice number:
# relaxation timescale for a given ice number concentration `N` [1/m³]
@inline function _τ_relax(ρᵢ, D_vapor, N, q_icl, ρ)
    FT = UT.promote_typeof(q_icl, N, ρᵢ)

    # Convert N from 1/m³ to 1/kg for the radius computation
    N_specific = N / ρ

    # Compute the radius assuming spherical particles and
    # mono-modal distribution (q in kg/kg, N in 1/kg)
    r = cbrt((3 * q_icl) / (4 * FT(π) * max(N_specific, UT.ϵ_numerics(FT)) * ρᵢ))
    r0 = FT(1e-6) # TODO - make a parameter
    r_safe = max(r, r0)

    # Compute the relaxation timescale (D_vapor in m²/s, N in 1/m³, r in m → τ in s)
    τ = (4 * FT(π) * D_vapor * N * r_safe)^(-1)
    return τ
end

"""
    ice_number_concentration(fit::IceNumberTemperatureFit, T)

Cloud ice number concentration [1/m³] prescribed as a function of temperature
`T` [K]: `N_ice(T) = min(N_ref exp(a + b ΔT), N_max)` with `ΔT = max(T_freeze - T, 0)`,
i.e. the fit is held at its freezing-point value above `T_freeze` and capped at
`N_max` at cold temperatures. With the default parameters (`N_ref = 1000 m⁻³`,
`a = -2.80`, `b = 0.262 K⁻¹`, `N_max = 1e7 m⁻³`) this gives about 6e1 m⁻³ at 0 °C,
8e2 at -10 °C, 1e4 at -20 °C, 2e6 at -40 °C and the cap below about -46 °C.
"""
@inline function ice_number_concentration(
    (; N_ref, a, b, N_max, T_freeze)::CMP.IceNumberTemperatureFit, T,
)
    ΔT = max(T_freeze - T, zero(T))
    return min(N_ref * exp(a + b * ΔT), N_max)
end
@inline function τ_relax(
    (; ρᵢ)::CMP.CloudIce, (; D_vapor)::CMP.AirProperties,
    ip::CMP.Frostenberg2023, q_icl, T, ρ,
)
    FT = UT.promote_typeof(q_icl, T, ρᵢ, ρ)
    # Get the estimated number of INPs in 1/m³
    N_vol = exp(IN.INP_concentration_mean(ip, T))
    # Convert to 1/kg for the radius computation
    N_icl = N_vol / ρ

    # Compute the radius assuming spherical particles and
    # mono-modal distribution (q in kg/kg, N in 1/kg)
    safe_N_icl = max(N_icl, UT.ϵ_numerics(FT))
    r = ifelse(N_icl > UT.ϵ_numerics(FT), cbrt((3 * q_icl) / (4 * FT(π) * safe_N_icl * ρᵢ)), zero(FT))
    r0 = FT(1e-6) # TODO - make a parameter
    r_safe = max(r, r0)

    # Compute the relaxation timescale (D_vapor in m²/s, N in 1/m³, r in m → τ in s)
    τ = (4 * FT(π) * D_vapor * N_vol * r_safe)^(-1)
    return τ
end

"""
    INP_limiter(tendency, tps, T; q_lcl = 0, T_dep_max = T_freeze, T_vap_nuc = T_dep_max)

Returns `true` when ice deposition should be suppressed: positive tendency (deposition)
at `T > T_dep_max`, or at `T > T_vap_nuc` where there is no cloud liquid (`q_lcl` [kg/kg] at most
the specific humidity minimum of `tps`).
"""
@inline function INP_limiter(tendency, tps, T; q_lcl = zero(T), T_dep_max = TDI.T_freeze(tps), T_vap_nuc = T_dep_max)
    no_liquid = q_lcl <= TDI.TD.Parameters.q_min(tps)
    return ((T > T_dep_max) | ((T > T_vap_nuc) & no_liquid)) & (tendency > zero(tendency))
end

"""
    ice_deposition_limits(opt, mp, tps)

Return `(; T_dep_max, T_vap_nuc)` [K] for the cloud ice formation option `opt`
(used by [`INP_limiter`](@ref) and [`ice_deposition_blocked`](@ref)): above `T_dep_max`,
cloud ice does not form by vapor deposition, and above `T_vap_nuc` it forms by deposition
only in the presence of cloud liquid. For `TemperatureDependentIceNumber` these come from
its `IceNumberTemperatureFit` parameters; for all other options both equal the freezing
temperature of `tps`.
"""
@inline function ice_deposition_limits(opt::CMP.TemperatureDependentIceNumber, mp, tps)
    fit = CMP.process_params(mp, opt)
    return (; fit.T_dep_max, fit.T_vap_nuc)
end
@inline function ice_deposition_limits(opt, mp, tps)
    T_freeze = TDI.T_freeze(tps)
    return (; T_dep_max = T_freeze, T_vap_nuc = T_freeze)
end

"""
    ice_deposition_blocked(opt, mp, tps, T, q_lcl = zero(T))

Return `true` when vapor deposition onto cloud ice is suppressed at temperature `T` [K]
and cloud liquid specific content `q_lcl` [kg/kg]: always `true` when `opt === nothing`
(cloud ice formation disabled), and otherwise given by [`INP_limiter`](@ref) with the
temperature thresholds of [`ice_deposition_limits`](@ref).
"""
@inline ice_deposition_blocked(::Nothing, mp, tps, T, q_lcl = zero(T)) = true
@inline ice_deposition_blocked(opt, mp, tps, T, q_lcl = zero(T)) =
    INP_limiter(one(T), tps, T; q_lcl, ice_deposition_limits(opt, mp, tps)...)

"""
    homogeneous_limiter(tendency, T, T_hom)

Returns `true` when liquid condensation should be suppressed:
positive tendency (condensation) at T < T_hom (all liquid freezes
homogeneously below this temperature).
"""
@inline function homogeneous_limiter(tendency, T, T_hom)
    return T < T_hom && tendency > zero(tendency)
end

"""
    dqcld_dT(qᵥ_sat, L, Rᵥ, T)

Computes the derivative of the saturation specific humidity with respect to
temperature for a given phase of water.

# Arguments
- `qᵥ_sat` - saturation specific humidity [kg/kg]
- `L` - latent heat [J/kg]
- `Rᵥ` - gas constant for water vapor [J/kg/K]
- `T` - temperature [K]
"""
@inline function dqcld_dT(qᵥ_sat, L, Rᵥ, T)
    return qᵥ_sat * (L / (Rᵥ * T^2) - 1 / T)
end

"""
    gamma_helper(L, cₚ_air, dqcld_dT)

Computes the thermodynamic adjustment factor Γ.

# Arguments
- `L` - latent heat [J/kg]
- `cₚ_air` - specific heat capacity of air [J/kg/K]
- `dqcld_dT` - derivative of saturation specific humidity with respect to temperature [kg/kg/K]
"""
@inline function gamma_helper(L, cₚ_air, dqcld_dT)
    return 1 + (L / cₚ_air) * dqcld_dT
end

@inline _state_type(micro, thermo) =
    UT.promote_typeof(thermo.ρ, thermo.T, micro.q_tot, micro.q_lcl, micro.q_icl, micro.q_rai, micro.q_sno)

"""
    conv_q_vap_to_q_lcl(opt::CloudLiquidFormation, mp, tps, micro, thermo)
    conv_q_vap_to_q_lcl(::Nothing, mp, tps, micro, thermo)
    conv_q_vap_to_q_lcl(condevap::CondEvap2M, tps, micro, thermo)
    conv_q_vap_to_q_lcl(τ::Real, tps, micro, thermo; T_hom = -Inf)

Computes cloud liquid tendency from condensation and evaporation using the formulation from
Morrison & Grabowski (2008), https://doi.org/10.1175/2007JAS2374.1, and
Morrison & Milbrandt (2015), https://doi.org/10.1175/JAS-D-14-0065.1.

The 5-argument methods dispatch on the 1-moment `CloudLiquidFormation` option (or `nothing`
when disabled); the 4-argument methods evaluate the relaxation directly for 2-moment
`CondEvap2M` parameters or an explicit relaxation timescale `τ` [s], excluding `Γ`, with
optional homogeneous-freezing temperature cutoff `T_hom` [K].

# Arguments
- `opt`: `CloudLiquidFormation()` or `nothing` (disabled)
- `mp`: 1-moment microphysics parameters
- `condevap` / `τ`: 2-moment `CondEvap2M` parameters or constant relaxation timescale [s]
- `tps`: thermodynamics parameters
- `micro`: microphysics state `(; q_tot, q_lcl, q_icl, q_rai, q_sno)`
- `thermo`: thermodynamic state `(; ρ, T)`

# Returns
- Cloud condensate tendency [kg/kg/s]
"""
@inline conv_q_vap_to_q_lcl(::Nothing, mp, tps, micro, thermo) = zero(_state_type(micro, thermo))
@inline function conv_q_vap_to_q_lcl(
    opt::CMP.CloudLiquidFormation, mp, tps::TDI.PS, micro, thermo)
    (; τ_relax, T_hom) = CMP.process_params(mp, opt)
    return conv_q_vap_to_q_lcl(τ_relax, tps, micro, thermo; T_hom)
end
@inline conv_q_vap_to_q_lcl((; τ_relax)::CMP.CondEvap2M, tps::TDI.PS, micro, thermo) =
    conv_q_vap_to_q_lcl(τ_relax, tps, micro, thermo)
@inline function conv_q_vap_to_q_lcl(τ::Real, tps::TDI.PS, micro, thermo; T_hom = typeof(τ)(-Inf))
    (; q_tot, q_lcl, q_icl, q_rai, q_sno) = micro
    (; ρ, T) = thermo

    Rᵥ = TDI.Rᵥ(tps)
    Lᵥ = TDI.Lᵥ(tps, T)
    cₚ_air = TDI.cpₘ(tps, q_tot, q_lcl + q_rai, q_icl + q_sno)
    qᵥ = TDI.q_vap(q_tot, q_lcl + q_rai, q_icl + q_sno)

    qᵥ_sat_liq = TDI.saturation_vapor_specific_content_over_liquid(tps, thermo)

    dqsl_dT = dqcld_dT(qᵥ_sat_liq, Lᵥ, Rᵥ, T)
    Γₗ = gamma_helper(Lᵥ, cₚ_air, dqsl_dT)

    sat_excess = qᵥ - qᵥ_sat_liq
    timescale = τ * Γₗ

    # compute the tendency; the evaporation branch is bounded so that the relaxation
    # target q + S τ = q - min(-sat_excess/Γ, q) never removes more liquid than exists
    # and never more than closes the vapor deficit (Γ accounts for the cooling)
    tendency = ifelse(
        sat_excess < 0,
        -min(-sat_excess, Γₗ * max(0, q_lcl)) / timescale,
        sat_excess / timescale,
    )
    limiter = homogeneous_limiter(tendency, T, T_hom)
    return ifelse(limiter, zero(tendency), tendency)
end

"""
    relaxation_q_vap_to_q_lcl(opt, mp, tps, micro, thermo)

Return `(; S, τ, condensation_blocked)` for 1-moment cloud liquid condensation and
evaporation in one pass:
- `S`: tendency [kg/kg/s] of [`conv_q_vap_to_q_lcl`](@ref) (positive from vapor to liquid).
- `τ`: relaxation timescale without `Γ` [s] of [`τ_vap_to_q_lcl`](@ref), `Inf` when disabled.
- `condensation_blocked`: `true` when `opt === nothing` or `thermo.T < T_hom` (homogeneous
  freezing suppresses condensation).
"""
@inline function relaxation_q_vap_to_q_lcl(::Nothing, mp, tps, micro, thermo)
    FT = _state_type(micro, thermo)
    return (; S = zero(FT), τ = FT(Inf), condensation_blocked = true)
end
@inline function relaxation_q_vap_to_q_lcl(
    opt::CMP.CloudLiquidFormation, mp, tps::TDI.PS, micro, thermo,
)
    (; τ_relax, T_hom) = CMP.process_params(mp, opt)
    S = conv_q_vap_to_q_lcl(τ_relax, tps, micro, thermo; T_hom)
    return (; S, τ = oftype(S, τ_relax), condensation_blocked = thermo.T < T_hom)
end

"""
    conv_q_vap_to_q_icl(opt::ConstantTimescale, mp, tps, micro, thermo)
    conv_q_vap_to_q_icl(opt::PrescribedIceNumber, mp, tps, micro, thermo)
    conv_q_vap_to_q_icl(opt::TemperatureDependent, mp, tps, micro, thermo)
    conv_q_vap_to_q_icl(opt::TemperatureDependentIceNumber, mp, tps, micro, thermo)
    conv_q_vap_to_q_icl(::Nothing, mp, tps, micro, thermo)
    conv_q_vap_to_q_icl(subdep::SubDep2M, tps, micro, thermo)
    conv_q_vap_to_q_icl(τ::Real, tps, micro, thermo; limits...)

Computes cloud ice tendency from deposition and sublimation using the formulation from
Morrison & Grabowski (2008), https://doi.org/10.1175/2007JAS2374.1, and
Morrison & Milbrandt (2015), https://doi.org/10.1175/JAS-D-14-0065.1.

The 5-argument methods dispatch on the 1-moment `CloudIceFormation` option (or `nothing`
when disabled); the 4-argument methods evaluate the relaxation directly for 2-moment
`SubDep2M` parameters or an explicit relaxation timescale `τ` [s], excluding `Γ`, with
optional keyword thresholds `T_dep_max` and `T_vap_nuc` forwarded to [`INP_limiter`](@ref).

# Arguments
- `opt`: `ConstantTimescale()`, `PrescribedIceNumber()`, `TemperatureDependent()`,
  `TemperatureDependentIceNumber()`, or `nothing` (disabled)
- `mp`: 1-moment microphysics parameters
- `subdep` / `τ`: 2-moment `SubDep2M` parameters or constant relaxation timescale [s]
- `tps`: thermodynamics parameters
- `micro`: microphysics state `(; q_tot, q_lcl, q_icl, q_rai, q_sno)`
- `thermo`: thermodynamic state `(; ρ, T)`

# Returns
- Cloud condensate tendency [kg/kg/s]
"""
@inline conv_q_vap_to_q_icl(::Nothing, mp, tps, micro, thermo) = zero(_state_type(micro, thermo))
@inline function conv_q_vap_to_q_icl(
    opt::CMP.ConstantTimescale, mp, tps::TDI.PS, micro, thermo)
    (; τ_relax) = CMP.process_params(mp, opt)
    return conv_q_vap_to_q_icl(τ_relax, tps, micro, thermo)
end
@inline conv_q_vap_to_q_icl(
    opt::Union{CMP.PrescribedIceNumber, CMP.TemperatureDependent, CMP.TemperatureDependentIceNumber},
    mp, tps::TDI.PS, micro, thermo,
) = relaxation_q_vap_to_q_icl(opt, mp, tps, micro, thermo).S
@inline conv_q_vap_to_q_icl((; τ_relax)::CMP.SubDep2M, tps::TDI.PS, micro, thermo) =
    conv_q_vap_to_q_icl(τ_relax, tps, micro, thermo)
@inline function conv_q_vap_to_q_icl(τ::Real, tps::TDI.PS, micro, thermo; limits...)
    (; q_tot, q_lcl, q_icl, q_rai, q_sno) = micro
    (; ρ, T) = thermo

    Rᵥ = TDI.Rᵥ(tps)
    Lₛ = TDI.Lₛ(tps, T)
    cₚ_air = TDI.cpₘ(tps, q_tot, q_lcl + q_rai, q_icl + q_sno)
    qᵥ = TDI.q_vap(q_tot, q_lcl + q_rai, q_icl + q_sno)

    qᵥ_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, thermo)

    dqsi_dT = dqcld_dT(qᵥ_sat_ice, Lₛ, Rᵥ, T)
    Γᵢ = gamma_helper(Lₛ, cₚ_air, dqsi_dT)

    sat_excess = qᵥ - qᵥ_sat_ice
    timescale = τ * Γᵢ

    # compute the tendency; the sublimation branch is bounded so that the relaxation
    # target q + S τ = q - min(-sat_excess/Γ, q) never removes more ice than exists
    # and never more than closes the vapor deficit (Γ accounts for the cooling)
    tendency = ifelse(
        sat_excess < 0,
        -min(-sat_excess, Γᵢ * max(0, q_icl)) / timescale,
        sat_excess / timescale,
    )
    limiter = INP_limiter(tendency, tps, T; q_lcl, limits...)
    return ifelse(limiter, zero(tendency), tendency)
end

"""
    relaxation_q_vap_to_q_icl(opt, mp, tps, micro, thermo)

Return `(; S, τ, τ_reverse, deposition_blocked)` for 1-moment cloud ice deposition and
sublimation in one pass, evaluating `τ_relax` and saturation once per state:
- `S`: tendency [kg/kg/s] of [`conv_q_vap_to_q_icl`](@ref) (positive from vapor to ice).
- `τ`: relaxation timescale in the direction of `S` without `Γ` [s], from
  [`τ_vap_to_q_icl`](@ref); `Inf` when disabled or when deposition is suppressed in
  supersaturated air under `TemperatureDependentIceNumber`.
- `τ_reverse`: relaxation timescale in the opposite direction without `Γ` [s], from
  [`τ_reverse_vap_to_q_icl`](@ref), differing from `τ` for `TemperatureDependent`.
- `deposition_blocked`: `Bool` of [`ice_deposition_blocked`](@ref), `true` where vapor
  deposition onto cloud ice is suppressed.
"""
@inline function relaxation_q_vap_to_q_icl(::Nothing, mp, tps, micro, thermo)
    FT = _state_type(micro, thermo)
    return (; S = zero(FT), τ = FT(Inf), τ_reverse = FT(Inf), deposition_blocked = true)
end
@inline function relaxation_q_vap_to_q_icl(
    opt::CMP.ConstantTimescale, mp, tps::TDI.PS, micro, thermo,
)
    (; τ_relax) = CMP.process_params(mp, opt)
    S = conv_q_vap_to_q_icl(τ_relax, tps, micro, thermo)
    τ = oftype(S, τ_relax)
    deposition_blocked = ice_deposition_blocked(opt, mp, tps, thermo.T, micro.q_lcl)
    return (; S, τ, τ_reverse = τ, deposition_blocked)
end
@inline function relaxation_q_vap_to_q_icl(
    opt::CMP.PrescribedIceNumber, mp, tps::TDI.PS, micro, thermo,
)
    τ_raw = τ_relax(mp.cloud.ice, mp.air_properties, micro.q_icl, thermo.ρ)
    S = conv_q_vap_to_q_icl(τ_raw, tps, micro, thermo)
    τ = oftype(S, τ_raw)
    deposition_blocked = ice_deposition_blocked(opt, mp, tps, thermo.T, micro.q_lcl)
    return (; S, τ, τ_reverse = τ, deposition_blocked)
end
@inline function relaxation_q_vap_to_q_icl(
    opt::CMP.TemperatureDependentIceNumber, mp, tps::TDI.PS, micro, thermo,
)
    (; q_tot, q_lcl, q_icl, q_rai, q_sno) = micro
    (; ρ, T) = thermo
    limits = ice_deposition_limits(opt, mp, tps)
    τ_raw = τ_relax(mp.cloud.ice, mp.air_properties, CMP.process_params(mp, opt), q_icl, T, ρ)
    S = conv_q_vap_to_q_icl(τ_raw, tps, micro, thermo; limits...)
    sat_excess =
        TDI.q_vap(q_tot, q_lcl + q_rai, q_icl + q_sno) - TDI.saturation_vapor_specific_content_over_ice(tps, thermo)
    deposition_blocked = ice_deposition_blocked(opt, mp, tps, T, q_lcl)
    blocked = deposition_blocked & (sat_excess > zero(sat_excess))
    τ = oftype(S, ifelse(blocked, oftype(τ_raw, Inf), τ_raw))
    return (; S, τ, τ_reverse = τ, deposition_blocked)
end
@inline function relaxation_q_vap_to_q_icl(
    opt::CMP.TemperatureDependent, mp, tps::TDI.PS, micro, thermo,
)
    (; q_tot, q_lcl, q_icl, q_rai, q_sno) = micro
    (; ρ, T) = thermo
    pp = CMP.process_params(mp, opt)
    τ_dep = τ_relax(mp.cloud.ice, mp.air_properties, pp.frostenberg, q_icl, T, ρ)
    τ_sub = oftype(τ_dep, pp.τ_relax)

    Rᵥ = TDI.Rᵥ(tps)
    Lₛ = TDI.Lₛ(tps, T)
    cₚ_air = TDI.cpₘ(tps, q_tot, q_lcl + q_rai, q_icl + q_sno)
    qᵥ = TDI.q_vap(q_tot, q_lcl + q_rai, q_icl + q_sno)
    qᵥ_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, thermo)

    dqsi_dT = dqcld_dT(qᵥ_sat_ice, Lₛ, Rᵥ, T)
    Γᵢ = gamma_helper(Lₛ, cₚ_air, dqsi_dT)

    sat_excess = qᵥ - qᵥ_sat_ice
    is_subsat = sat_excess < 0
    # Sublimation is bounded as in `conv_q_vap_to_q_icl(τ, ...)`.
    tendency = ifelse(
        is_subsat,
        -min(-sat_excess, Γᵢ * max(0, q_icl)) / (τ_sub * Γᵢ),
        sat_excess / (τ_dep * Γᵢ),
    )
    deposition_blocked = ice_deposition_blocked(opt, mp, tps, T, q_lcl)
    S = ifelse(deposition_blocked & (tendency > zero(tendency)), zero(tendency), tendency)
    τ = oftype(S, ifelse(is_subsat, τ_sub, τ_dep))
    τ_reverse = oftype(S, ifelse(is_subsat, τ_dep, τ_sub))
    return (; S, τ, τ_reverse, deposition_blocked)
end

"""
    conv_and_τ_vap_to_q_icl(opt, mp, tps, micro, thermo)

The rate of `conv_q_vap_to_q_icl` and the timescale of `τ_vap_to_q_icl` at one
state, `(S, τ)` [kg/kg/s, s]; see [`relaxation_q_vap_to_q_icl`](@ref) for the full
relaxation descriptor including `τ_reverse` and `deposition_blocked`.
"""
@inline function conv_and_τ_vap_to_q_icl(opt, mp, tps::TDI.PS, micro, thermo)
    (; S, τ) = relaxation_q_vap_to_q_icl(opt, mp, tps, micro, thermo)
    return (S, τ)
end

"""
    τ_vap_to_q_lcl(opt, mp, tps, micro, thermo)

Return the relaxation timescale τ [s] used by the matching `conv_q_vap_to_q_lcl`
method for the given state, excluding the thermodynamic factor Γ (which is already
contained in the returned tendency), or `Inf` when the process is disabled
(`opt === nothing`).

Together with the tendency `S` this defines the equilibrium condensate
`q* = q + S τ` toward which the phase change relaxes at rate `1/τ`, so that a
caller can use the time average of the exact relaxation over a step,
`Δq = S τ (1 - exp(-Δt/τ))` (Morrison & Milbrandt 2015, Appendix C),
instead of treating `S` as a constant. This matters when τ is much shorter than
the step, e.g. for `PrescribedIceNumber` with a large prescribed ice number
concentration (τ of a few seconds).

# Arguments
- `opt`: `CloudLiquidFormation()` or `nothing`
- `mp`: 1-moment microphysics parameters
- `tps`: thermodynamics parameters
- `micro`: microphysics state `(; q_tot, q_lcl, q_icl, q_rai, q_sno)`
- `thermo`: thermodynamic state `(; ρ, T)`
"""
@inline τ_vap_to_q_lcl(::Nothing, mp, tps::TDI.PS, micro, thermo) = _state_type(micro, thermo)(Inf)
@inline τ_vap_to_q_lcl(opt::CMP.CloudLiquidFormation, mp, tps::TDI.PS, micro, thermo) =
    CMP.process_params(mp, opt).τ_relax

"""
    τ_vap_to_q_icl(opt, mp, tps, micro, thermo)

Return the relaxation timescale τ [s] used by the matching `conv_q_vap_to_q_icl`
method for the given state, excluding the thermodynamic factor Γ, or `Inf` when the
process is disabled (`opt === nothing`). For `TemperatureDependent` this is the
sublimation timescale when the air is subsaturated over ice and the Frostenberg
deposition timescale otherwise, matching the tendency. See [`τ_vap_to_q_lcl`](@ref)
for how the timescale is used.

# Arguments
- `opt`: `ConstantTimescale()`, `PrescribedIceNumber()`, `TemperatureDependent()`,
  `TemperatureDependentIceNumber()`, or `nothing`
- `mp`: 1-moment microphysics parameters
- `tps`: thermodynamics parameters
- `micro`: microphysics state `(; q_tot, q_lcl, q_icl, q_rai, q_sno)`
- `thermo`: thermodynamic state `(; ρ, T)`
"""
@inline τ_vap_to_q_icl(::Nothing, mp, tps::TDI.PS, micro, thermo) = _state_type(micro, thermo)(Inf)
@inline τ_vap_to_q_icl(opt::CMP.ConstantTimescale, mp, tps::TDI.PS, micro, thermo) =
    CMP.process_params(mp, opt).τ_relax
@inline τ_vap_to_q_icl(::CMP.PrescribedIceNumber, mp, tps::TDI.PS, micro, thermo) =
    τ_relax(mp.cloud.ice, mp.air_properties, micro.q_icl, thermo.ρ)
@inline τ_vap_to_q_icl(opt::CMP.TemperatureDependentIceNumber, mp, tps::TDI.PS, micro, thermo) =
    last(conv_and_τ_vap_to_q_icl(opt, mp, tps, micro, thermo))
# Forward and reverse relaxation timescales `(τ_fwd, τ_rev)` [s] for `TemperatureDependent`.
@inline function _τ_vap_to_q_icl_pair(opt::CMP.TemperatureDependent, mp, tps::TDI.PS, micro, thermo)
    (; q_tot, q_lcl, q_icl, q_rai, q_sno) = micro
    (; ρ, T) = thermo
    pp = CMP.process_params(mp, opt)
    qᵥ = TDI.q_vap(q_tot, q_lcl + q_rai, q_icl + q_sno)
    qᵥ_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, thermo)
    τ_dep = τ_relax(mp.cloud.ice, mp.air_properties, pp.frostenberg, q_icl, T, ρ)
    # Promote the constant branch to the state type so that `ifelse` is type-stable.
    τ_sub = oftype(τ_dep, pp.τ_relax)
    is_subsat = qᵥ - qᵥ_sat_ice < 0
    return (ifelse(is_subsat, τ_sub, τ_dep), ifelse(is_subsat, τ_dep, τ_sub))
end

@inline τ_vap_to_q_icl(opt::CMP.TemperatureDependent, mp, tps::TDI.PS, micro, thermo) =
    first(_τ_vap_to_q_icl_pair(opt, mp, tps, micro, thermo))

"""
    τ_reverse_vap_to_q_icl(opt, mp, tps, micro, thermo)

Return the relaxation timescale τ [s] of the direction opposite to that of
[`τ_vap_to_q_icl`](@ref) at the given state: the timescale of sublimation where the vapor is
supersaturated over ice, and that of deposition where it is subsaturated.

The two timescales differ for `TemperatureDependent`, whose sublimation relaxes with a
constant timescale and whose deposition with the timescale of the ice number at the
temperature. The vapor excess over ice can change sign within a step, for example where cloud
liquid evaporates into air that is subsaturated over ice; the phase change then continues with
this timescale. For the other options, it is the timescale of `τ_vap_to_q_icl`.
"""
@inline τ_reverse_vap_to_q_icl(opt, mp, tps::TDI.PS, micro, thermo) = τ_vap_to_q_icl(opt, mp, tps, micro, thermo)
@inline τ_reverse_vap_to_q_icl(opt::CMP.TemperatureDependent, mp, tps::TDI.PS, micro, thermo) =
    last(_τ_vap_to_q_icl_pair(opt, mp, tps, micro, thermo))

### -------------------------- ###
### 1-moment terminal velocity ###
### -------------------------- ###

"""
    terminal_velocity(sediment::CloudLiquid, vel::StokesRegimeVelType, ρₐ, q)
    terminal_velocity(sediment::CloudIce, vel::Chen2022VelTypeSmallIce, ρₐ, q)

Computes mass-weighted average terminal velocity for cloud droplets or ice crystals
assuming a monodisperse size distribution.

- **Cloud Liquid**: Uses Stokes Law (v ∝ D²), valid for small droplets (Re < 1).
- **Cloud Ice**: Uses Chen et al. (2022) parameterization,
  [DOI: 10.1016/j.atmosres.2022.106171](https://doi.org/10.1016/j.atmosres.2022.106171),
  with the smooth upper bound `vel.v_max` of [`CO.bounded_fall_speed`](@ref)

# Arguments
- `sediment` - cloud liquid or ice parameters struct (provides density and N_0)
- `vel` - velocity parameters (StokesRegimeVelType for liquid, Chen2022VelTypeSmallIce for ice)
- `ρₐ` - air density [kg/m³]
- `q` - cloud liquid water or ice specific content [kg/kg]

# Returns
- Mass-weighted terminal velocity [m/s]
"""
function terminal_velocity(
    (; ρw, N_0)::CMP.CloudLiquid{FT},
    vel::CMP.StokesRegimeVelType{FT},
    ρₐ::FT,
    q::FT,
) where {FT}
    # Stokes law: v(D) = C * D^2, valid for D < ~80 μm (Re < 1)
    v_term = CO.particle_terminal_velocity(vel, ρₐ)
    # `clamp_to_nonneg` is domain sanitization for the cbrt below (keeps the discarded
    # ifelse branch finite); the physical threshold is the `q > ϵ_numerics` gate.
    safe_ρ = UT.clamp_to_nonneg(ρₐ)
    safe_q = UT.clamp_to_nonneg(q)
    # Mean volume diameter from assumed number concentration
    D = cbrt(FT(6 / π) * safe_ρ * safe_q / N_0 / ρw)
    fall_w = v_term(D)
    return ifelse(q > UT.ϵ_numerics(FT), fall_w, zero(FT))
end

function terminal_velocity(
    (; ρᵢ, N_0)::CMP.CloudIce{FT},
    vel::CMP.Chen2022VelTypeSmallIce{FT},
    ρₐ::FT,
    q::FT,
) where {FT}
    v_term = CO.particle_terminal_velocity(vel, ρₐ, ρᵢ)
    # `clamp_to_nonneg` is domain sanitization for the cbrt below (keeps the discarded
    # ifelse branch finite); the physical threshold is the `q > ϵ_numerics` gate.
    safe_ρ = UT.clamp_to_nonneg(ρₐ)
    safe_q = UT.clamp_to_nonneg(q)
    # Mean volume diameter from assumed number concentration
    D = cbrt(FT(6 / π) * safe_ρ * safe_q / N_0 / ρᵢ)
    fall_w = CO.bounded_fall_speed(max(FT(0), v_term(D)), vel.v_max)
    return ifelse(q > UT.ϵ_numerics(FT), fall_w, zero(FT))
end

end #module MicrophysicsNonEq.jl
