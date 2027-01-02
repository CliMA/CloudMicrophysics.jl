"""
    het_ice_nucleation(aerosol, d_lcl, tps, RH, T)

Compute the rates of change `(; ∂ₜN_ice, ∂ₜL_ice)` of the ice number and the ice mass by immersion freezing of cloud droplets.

`∂ₜN_ice` [1/m³/s] and `∂ₜL_ice` [kg/m³/s] are at least zero.
They are the number and the mass of the droplets that freeze per unit time, which the cloud water loses:

    ∂ₜN_ice = J A N,    ∂ₜL_ice = J A L

- `J` is the nucleation rate coefficient of the `aerosol`, [`CM_HetIce.ABIFM_J`](@ref) [1/m²/s].
  It depends on the difference between the water activity of the droplets, taken as `RH`, and that of ice at `T`.
  Where it is not finite, both rates are zero.
- `A = 10⁻¹⁰ m²` is the surface area of the aerosol in each droplet.
- `N` and `L` are the number and the mass of the cloud droplets of the state.

The rates are not zero above the freezing temperature, so the caller must apply them only below it.

# Arguments
- `aerosol`: aerosol parameters, [`CMP.DesertDust`](@ref), [`CMP.Illite`](@ref) or [`CMP.Kaolinite`](@ref)
- `d_lcl`: size distribution of the cloud droplets, [`SD.SizeDistribution`](@ref)
- `tps`: thermodynamics parameters
- `RH`: relative humidity over liquid water, as a fraction [-]
- `T`: temperature [K]
"""
function het_ice_nucleation(
    aerosol::Union{CMP.DesertDust, CMP.Illite, CMP.Kaolinite},
    d_lcl, tps::TDI.PS, RH, T,
)
    FT = eltype(tps)
    #TODO - Also consider rain freezing

    # Immersion freezing nucleation rate coefficient
    J = CM_HetIce.ABIFM_J(aerosol, RH - CO.a_w_ice(tps, T))

    # Assumed erosol surface area
    # TODO - Make it a parameter of ABIFM scheme
    # We could consider making it a function of the droplet size distribution
    A_aer = FT(1e-10)

    # NaN guard: if ABIFM returns a non-finite J for a degenerate input,
    # treat non-finite J as "no nucleation" (0 rate), consistent with
    # the physical limit of an unresolvable state.
    JA_aer = ifelse(isfinite(J), J * A_aer, zero(J))

    ∂ₜN_ice = max(0, JA_aer * d_lcl.N)
    ∂ₜL_ice = max(0, JA_aer * d_lcl.L)

    return (; ∂ₜN_ice, ∂ₜL_ice)
end

"""
    ice_ventilation_integral(velocity_params, aps, state, ρₐ)

Return the ventilation integral `∫ D F_v(D) N′(D) dD` of the ice size distribution [m⁻²], with the ventilation factor `F_v` of [`CO.ventilation_factor`](@ref).

# Arguments
- `velocity_params`: [`CMP.Chen2022VelType`](@ref)
- `aps`: [`CMP.AirProperties`](@ref)
- `state`: [`P3State`](@ref)
- `ρₐ`: air density [kg/m³]
"""
@inline function ice_ventilation_integral(velocity_params, aps, state, ρₐ)
    (; particles, integration, dist) = state
    v_term = ice_particle_terminal_velocity(velocity_params, particles, ρₐ)
    F_v = CO.ventilation_factor(particles.params.vent, aps, v_term)
    N′ = size_distribution(dist)
    bnds = velocity_integral_bounds(particles, dist, v_term; p = eltype(state)(1e-6))
    return integrate(D -> D * F_v(D) * N′(D), bnds, integration)
end

"""
    ice_melt(velocity_params, aps, tps, state, ρₐ, Tₐ)

Compute the melting rates of ice content and number concentration.

The rates are QIMLT in [MorrisonMilbrandt2015](@cite).

# Arguments
 - `velocity_params`: [`CMP.Chen2022VelType`](@ref)
 - `aps`: [`CMP.AirProperties`](@ref)
 - `tps`: thermodynamics parameters
 - `state`: a [`P3State`](@ref) object
 - `ρₐ`: air density
 - `Tₐ`: temperature (K)

# Returns
A `NamedTuple` `(; dNdt, dLdt)` with the melting rates of ice number
  concentration [1/m³/s] and ice content [kg/m³/s].

A particle melts by heat conduction at `dm/dt = 2π D K_therm (Tₐ - T_freeze) F_v(D) / L_f`,
for capacitance ``C = D/2`` and without the vapor diffusion contribution in subsaturated air,
with `L_f` at `T_freeze`, the temperature of the particle surface.
Mass and number melt at the same fractional rate, that of the size distribution,

```math
f = \\frac{∫ \\frac{dm}{dt} N'(D) \\, dD}{∫ m(D) N'(D) \\, dD}, \\qquad
\\frac{dL}{dt} = L f, \\qquad \\frac{dN}{dt} = N f,
```
with `N` the prognostic ice number.
"""
@inline function ice_melt(velocity_params, aps, tps, state, ρₐ, Tₐ)
    FT = eltype(state)
    (; particles, dist) = state
    # Note: process not dependent on `F_liq`
    # (we want ice core shape params)
    # Get constants
    (; K_therm) = aps
    (; ρq_ice) = state
    (; T_freeze) = particles.params
    L_f = TDI.Lf(tps, T_freeze)  # at the particle surface

    ∫DFvN = ice_ventilation_integral(velocity_params, aps, state, ρₐ)

    # only consider melting (not fusion)
    ΔT = max(Tₐ - T_freeze, 0)
    distribution_melt_rate = 2 * FT(π) * K_therm * ΔT / L_f * ∫DFvN  # ∫ dm/dt N′ dD
    distribution_mass = dist.ρn * exp(logLdivN(particles, dist.logλ))  # ∫ m N′ dD
    melt_frac = UT.guarded_quotient(distribution_melt_rate, distribution_mass)
    return (; dNdt = state.ρn_ice * melt_frac, dLdt = ρq_ice * melt_frac)
end
