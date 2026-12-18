#####
##### Thermodynamic constraints of a microphysics step and the temperature change of its phase changes
#####

"""
    ThermodynamicConstraint

Abstract type specifying the two thermodynamic state variables held fixed during a
microphysics cell step while phase changes alter the temperature:
[`FixedDensityEnergy`](@ref) or [`FixedPressureEnthalpy`](@ref).

The constraint determines:
1. The moist heat capacity `c`, heat-capacity shifts `Δc_l`, `Δc_i`, and latent heats
   `L_vl`, `L_vi` in [`PhaseChangeHeating`](@ref) and [`phase_change_ΔT`](@ref).
2. The temperature derivative of saturation specific humidity `∂q_sat/∂T` and the resulting
   psychrometric factors `Γ` and `κ` in the joint vapor relaxation (`_saturation_state`),
   ensuring that vapor relaxation approaches the post-heating saturation consistent with the
   host model's conserved variables without overshoot.
"""
abstract type ThermodynamicConstraint end
Base.broadcastable(x::ThermodynamicConstraint) = tuple(x)

"""
    FixedDensityEnergy <: ThermodynamicConstraint

Thermodynamic constraint holding air density `ρ` and specific internal energy `e` fixed
(`dρ = 0`, `de = 0`), matching an Eulerian grid cell or EDMF environment cell whose
prognostic variables are density `ρ` and total energy `ρe`:
- Moist heat capacity: isochoric `c_vm(q_tot, q_liq, q_ice)`, with phase shifts
  `Δc_l = c_{v,l} - c_{v,v}` and `Δc_i = c_{v,i} - c_{v,v}`.
- Latent heats: internal-energy differences `L_vl = e_vap(T) - e_liq(T) = L_v(T) - R_v T`
  and `L_vi = e_vap(T) - e_ice(T) = L_s(T) - R_v T`.
- Saturation derivative at fixed density: `(∂q_sat/∂T)_ρ = q_sat (L / (R_v T²) - 1 / T)`.
"""
struct FixedDensityEnergy <: ThermodynamicConstraint end

"""
    FixedPressureEnthalpy <: ThermodynamicConstraint

Thermodynamic constraint holding ambient pressure `p` and specific enthalpy `h` fixed
(`dp = 0`, `dh = 0`), matching an adiabatic parcel or an EDMF updraft subdomain in pressure
equilibrium with its environment:
- Moist heat capacity: isobaric `c_pm(q_tot, q_liq, q_ice)`, with phase shifts
  `Δc_l = c_{p,l} - c_{p,v}` and `Δc_i = c_{p,i} - c_{p,v}`.
- Latent heats: enthalpy differences `L_vl = h_vap(T) - h_liq(T) = L_v(T)` and
  `L_vi = h_vap(T) - h_ice(T) = L_s(T)`.
- Saturation derivative at fixed pressure: `(∂q_sat/∂T)_p = q_sat L / (R_v T²)`.
"""
struct FixedPressureEnthalpy <: ThermodynamicConstraint end

"""
    PhaseChangeHeating{FT}
    PhaseChangeHeating(constraint, tps, T, q_tot, q_liq, q_ice)

Coefficients of the temperature change of a state by phase changes under the
[`ThermodynamicConstraint`](@ref) `constraint`, for [`phase_change_ΔT`](@ref): the state has
the temperature `T` [K] and the specific contents of total water, liquid and ice `q_tot`,
`q_liq` and `q_ice` [kg/kg] before the phase changes.

# Fields
- `L_vl`, `L_vi`: latent heats of the vapor against liquid and against ice at `T` [J/kg]:
  differences of the specific internal energies for `FixedDensityEnergy`, and of the specific
  enthalpies (`L_v` and `L_s`) for `FixedPressureEnthalpy`.
- `c`: specific heat capacity of the moist air before the phase changes [J/kg/K], isochoric
  or isobaric.
- `Δc_l`, `Δc_i`: specific heat capacities of liquid and of ice minus that of the vapor
  [J/kg/K], the change of the heat capacity of the air per unit mass of vapor that condenses
  or deposits.
"""
struct PhaseChangeHeating{FT}
    L_vl::FT
    L_vi::FT
    c::FT
    Δc_l::FT
    Δc_i::FT
end
# coefficients of different number types, such as a `ForwardDiff.Dual` heat capacity
@inline PhaseChangeHeating(L_vl, L_vi, c, Δc_l, Δc_i) = PhaseChangeHeating(promote(L_vl, L_vi, c, Δc_l, Δc_i)...)
@inline function PhaseChangeHeating(::FixedDensityEnergy, tps, T, q_tot, q_liq, q_ice)
    TD = TDI.TD
    e_vap = TD.internal_energy_vapor(tps, T)
    cv_v = TD.Parameters.cv_v(tps)
    return PhaseChangeHeating(
        e_vap - TD.internal_energy_liquid(tps, T),
        e_vap - TD.internal_energy_ice(tps, T),
        TD.cv_m(tps, q_tot, q_liq, q_ice),
        TD.Parameters.cv_l(tps) - cv_v,
        TD.Parameters.cv_i(tps) - cv_v,
    )
end
@inline function PhaseChangeHeating(::FixedPressureEnthalpy, tps, T, q_tot, q_liq, q_ice)
    TD = TDI.TD
    cp_v = TD.Parameters.cp_v(tps)
    return PhaseChangeHeating(
        TDI.Lᵥ(tps, T),
        TDI.Lₛ(tps, T),
        TDI.cpₘ(tps, q_tot, q_liq, q_ice),
        TD.Parameters.cp_l(tps) - cp_v,
        TD.Parameters.cp_i(tps) - cp_v,
    )
end

"""
    phase_change_ΔT(heating, Δq_liq, Δq_ice)
    phase_change_ΔT(heating, Δq::Condensates1M)

Return the temperature change [K] of a state for phase changes `Δq_liq` and `Δq_ice` [kg/kg]
using the coefficients of [`PhaseChangeHeating`](@ref) `heating`. Gains come from the vapor
and from each other, and a [`Condensates1M`](@ref) `Δq` provides the summed liquid and ice
changes:

    ΔT = (L_vl Δq_liq + L_vi Δq_ice) / (c + Δc_l Δq_liq + Δc_i Δq_ice).

The denominator is the heat capacity after the phase changes. The specific internal energies
and enthalpies of the water phases are linear in the temperature, so `ΔT` is the temperature
change at fixed internal energy and density with `FixedDensityEnergy`, and at fixed enthalpy
and pressure with `FixedPressureEnthalpy`, for any `Δq_liq` and `Δq_ice`. Freezing moves mass
from liquid to ice and enters with `L_vi - L_vl`, the latent heat of fusion; melting enters
with the opposite sign.
"""
@inline phase_change_ΔT((; L_vl, L_vi, c, Δc_l, Δc_i)::PhaseChangeHeating, Δq_liq, Δq_ice) =
    (L_vl * Δq_liq + L_vi * Δq_ice) / (c + Δc_l * Δq_liq + Δc_i * Δq_ice)
@inline phase_change_ΔT(heating::PhaseChangeHeating, Δq::Condensates1M) =
    phase_change_ΔT(heating, Δq.q_lcl + Δq.q_rai, Δq.q_icl + Δq.q_sno)

# Fraction of `x` within the bound `x_max ≥ 0`; 1 if `x ≤ x_max`.
@inline _bounded_fraction(x, x_max) = ifelse(x > x_max, x_max / max(x, floatmin(typeof(x))), one(x))

"""
    _heating_factor(heating, Δq, ΔT_max)

Factor `f ≤ 1` such that the phase changes `f Δq` change the temperature by at most `ΔT_max`
[K] in magnitude, with `Δq` a [`Condensates1M`](@ref) of species changes; 1 if `Δq` is within
the bound.

For a [`PhaseChangeHeating`](@ref), `|ΔT(f Δq)| = f |A| / (c + f B)` with the numerator `A` and
the change of the heat capacity `B` of [`phase_change_ΔT`](@ref), and the factor that meets
the bound is `f = ΔT_max c / (|A| - ΔT_max B)`.
"""
@inline function _heating_factor(heating::PhaseChangeHeating, Δq::Condensates1M, ΔT_max)
    FT = eltype(Δq)
    (; L_vl, L_vi, c, Δc_l, Δc_i) = heating
    Δq_liq, Δq_ice = Δq.q_lcl + Δq.q_rai, Δq.q_icl + Δq.q_sno
    A = abs(L_vl * Δq_liq + L_vi * Δq_ice)
    B = Δc_l * Δq_liq + Δc_i * Δq_ice
    exceeds = A > ΔT_max * (c + B)
    # Where the bound is exceeded, A - ΔT_max B > ΔT_max c > 0. The test and the quotient round
    # independently, so the quotient can exceed 1 by an ulp where A exceeds the bound by an ulp.
    return ifelse(exceeds, min(ΔT_max * c / ifelse(exceeds, A - ΔT_max * B, one(FT)), one(FT)), one(FT))
end

# temperature change [K] by the species changes `Δq` to first order in `Δq`, with the heat capacity before the change
@inline _initial_phase_change_ΔT((; L_vl, L_vi, c)::PhaseChangeHeating, Δq::Condensates1M) =
    (L_vl * (Δq.q_lcl + Δq.q_rai) + L_vi * (Δq.q_icl + Δq.q_sno)) / c

# cooling [K] by the melting of the mass `m` [kg/kg] of ice, to first order in `m`, and the mass of ice whose
# melting cools by `ΔT` [K]
@inline _fusion_cooling((; L_vl, L_vi, c)::PhaseChangeHeating, m) = (L_vi - L_vl) / c * m
@inline _melt_mass((; L_vl, L_vi, c)::PhaseChangeHeating, ΔT) = c / (L_vi - L_vl) * ΔT

# temperature derivative of the saturation specific content `q_sat` [kg/kg/K] under a constraint, with the
# latent heat `L` of the Clausius-Clapeyron relation: at fixed density, and at fixed pressure
@inline _dq_sat_dT(::ThermodynamicConstraint, q_sat, L, Rᵥ, T) = CMNonEq.dqcld_dT(q_sat, L, Rᵥ, T)
@inline _dq_sat_dT(::FixedPressureEnthalpy, q_sat, L, Rᵥ, T) = q_sat * L / (Rᵥ * T * T)
