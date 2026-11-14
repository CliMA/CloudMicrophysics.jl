#####
##### Thermodynamic constraints of a microphysics step and the temperature change of its phase changes
#####

"""
    ThermodynamicConstraint

Abstract type of the quantities that a microphysics step holds fixed while its phase changes
change the temperature: [`FixedDensityEnergy`](@ref), [`FixedPressureEnthalpy`](@ref), or the
internal `SubstepThermodynamics`.

The constraint sets the heat capacity and the latent heats of the temperature change
([`PhaseChangeHeating`](@ref)) and the temperature derivative of the saturation specific
content in the latent-heat feedback of the vapor-driven phase changes (`_saturation_state`).
"""
abstract type ThermodynamicConstraint end
Base.broadcastable(x::ThermodynamicConstraint) = tuple(x)

"""
    FixedDensityEnergy <: ThermodynamicConstraint

The step holds the air density and the internal energy fixed, as a grid cell of a model with
density and total energy as prognostic variables does: the isochoric heat capacity, the
latent heats of the internal energies, and `dq_sat/dT` at fixed density.
"""
struct FixedDensityEnergy <: ThermodynamicConstraint end

"""
    FixedPressureEnthalpy <: ThermodynamicConstraint

The step holds the pressure and the enthalpy fixed, as a parcel or a subdomain at the pressure
of its environment does: the isobaric heat capacity, the latent heats of the enthalpies, and
`dq_sat/dT` at fixed pressure.
"""
struct FixedPressureEnthalpy <: ThermodynamicConstraint end

"""
    SubstepThermodynamics <: ThermodynamicConstraint

The thermodynamics of the substep of `linearized_step_1m`: the reference latent heats and
the isobaric heat capacity of dry air for the temperature change (`_latent_heating`), and
`L(T)`, the moist isobaric heat capacity and `dq_sat/dT` at fixed density for the latent-heat
feedback of the vapor-driven phase changes.
"""
struct SubstepThermodynamics <: ThermodynamicConstraint end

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
UT.@approx_ops @inline phase_change_ΔT((; L_vl, L_vi, c, Δc_l, Δc_i)::PhaseChangeHeating, Δq_liq, Δq_ice) =
    (L_vl * Δq_liq + L_vi * Δq_ice) / (c + Δc_l * Δq_liq + Δc_i * Δq_ice)
@inline phase_change_ΔT(heating::PhaseChangeHeating, Δq::Condensates1M) =
    phase_change_ΔT(heating, Δq.q_lcl + Δq.q_rai, Δq.q_icl + Δq.q_sno)

"""
    ReferenceHeating{TPS}

Temperature change of the substep of `linearized_step_1m` by phase changes, with the
reference latent heats and the isobaric heat capacity of dry air of the thermodynamics
parameters `tps` (`_latent_heating`); the heating of [`SubstepThermodynamics`](@ref).
"""
struct ReferenceHeating{TPS}
    tps::TPS
end
@inline phase_change_ΔT(heating::ReferenceHeating, Δq::Condensates1M) = _latent_heating(Δq, heating.tps)

# heating of a constraint at the state of a cell step
@inline _heating(::SubstepThermodynamics, tps, T, q_tot, q_liq, q_ice) = ReferenceHeating(tps)
@inline _heating(constraint::ThermodynamicConstraint, tps, T, q_tot, q_liq, q_ice) =
    PhaseChangeHeating(constraint, tps, T, q_tot, q_liq, q_ice)

# Fraction of `x` within the bound `x_max ≥ 0`; 1 if `x ≤ x_max`.
UT.@approx_ops @inline _bounded_fraction(x, x_max) = ifelse(x > x_max, x_max / max(x, floatmin(typeof(x))), one(x))

"""
    _heating_factor(heating, Δq, ΔT_max)

Factor `f ≤ 1` such that the phase changes `f Δq` change the temperature by at most `ΔT_max`
[K] in magnitude, with `Δq` a [`Condensates1M`](@ref) of species changes; 1 if `Δq` is within
the bound.

For a [`PhaseChangeHeating`](@ref), `|ΔT(f Δq)| = f |A| / (c + f B)` with the numerator `A` and
the change of the heat capacity `B` of [`phase_change_ΔT`](@ref), and the factor that meets
the bound is `f = ΔT_max c / (|A| - ΔT_max B)`. For the [`ReferenceHeating`](@ref), the
temperature change is linear in `f`.
"""
UT.@approx_ops @inline function _heating_factor(heating::PhaseChangeHeating, Δq::Condensates1M, ΔT_max)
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
@inline function _heating_factor(heating::ReferenceHeating, Δq::Condensates1M, ΔT_max)
    return _bounded_fraction(abs(phase_change_ΔT(heating, Δq)), ΔT_max)
end

# temperature change [K] by the species changes `Δq` to first order in `Δq`, with the heat capacity before the change
UT.@approx_ops @inline _initial_phase_change_ΔT((; L_vl, L_vi, c)::PhaseChangeHeating, Δq::Condensates1M) =
    (L_vl * (Δq.q_lcl + Δq.q_rai) + L_vi * (Δq.q_icl + Δq.q_sno)) / c

# cooling [K] by the melting of the mass `m` [kg/kg] of ice, to first order in `m`, and the mass of ice whose
# melting cools by `ΔT` [K]
UT.@approx_ops @inline _fusion_cooling((; L_vl, L_vi, c)::PhaseChangeHeating, m) = (L_vi - L_vl) / c * m
UT.@approx_ops @inline _melt_mass((; L_vl, L_vi, c)::PhaseChangeHeating, ΔT) = c / (L_vi - L_vl) * ΔT

# temperature derivative of the saturation specific content `q_sat` [kg/kg/K] under a constraint, with the
# latent heat `L` of the Clausius-Clapeyron relation: at fixed density, and at fixed pressure
@inline _dq_sat_dT(::ThermodynamicConstraint, q_sat, L, Rᵥ, T) = CMNonEq.dqcld_dT(q_sat, L, Rᵥ, T)
UT.@approx_ops @inline _dq_sat_dT(::FixedPressureEnthalpy, q_sat, L, Rᵥ, T) = q_sat * L / (Rᵥ * T * T)
