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
See [Immersion freezing](@ref P3-immersion-freezing).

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
    ice_ventilation_integral(vent, d, aps, ρₐ, method)

Return the ventilation integral `∫ D F_v(D) N′(D) dD` of the ice size distribution [m⁻²], with the ventilation factor `F_v` of [`CO.ventilation_factor`](@ref).

# Arguments
- `vent`: [`CMP.VentilationFactor`](@ref) of the ice
- `d`: size distribution of the ice, a [`SD.SizeDistribution`](@ref) built with `method`
- `aps`: [`CMP.AirProperties`](@ref)
- `ρₐ`: air density [kg/m³]
- `method`: how the integral is evaluated, a `QuadratureRule` or [`P3Tables`](@ref)
"""
@inline function ice_ventilation_integral(vent, d, aps, ρₐ, rule::QuadratureRule)
    regimes = size_regimes(d.particle)
    v_term = ice_particle_terminal_velocity(regimes, ρₐ)
    F_v = CO.ventilation_factor(vent, aps, v_term)
    N′ = SD.size_distribution(d)
    bnds = velocity_integral_bounds(regimes, d, v_term; p = ice_integral_quantile(eltype(regimes)))
    return integrate(D -> D * F_v(D) * N′(D), bnds, rule)
end

"""
    ice_melt(vent, d, aps, tps, ρₐ, T, method)

Compute the rates of change `(; ∂ₜN_ice, ∂ₜL_ice)` of the ice number and the ice mass by melting.

`∂ₜN_ice` [1/m³/s] and `∂ₜL_ice` [kg/m³/s] are at most zero.
They are zero without ice, and at and below the freezing temperature `T_freeze`.
The mass of a particle changes by heat conduction at the rate `dm/dt`,
and the number decreases at the same fractional rate as the mass:

    dm/dt = -2π D K_therm (T - T_freeze) F_v(D) / L_f
    ∂ₜL_ice = ∫ dm/dt N′(D) dD
    ∂ₜN_ice = ∂ₜL_ice N / L

- `K_therm` is the thermal conductivity of the air, and `F_v` the ventilation factor of [`CO.ventilation_factor`](@ref).
- `L_f` is the latent heat of fusion at `T_freeze`, the temperature of the particle surface.
- `L` and `N` are the mass and the number of the state.

The heat of the vapor diffusion in subsaturated air is not included.
See [Melting](@ref P3-melting).

# Arguments
- `vent`: [`CMP.VentilationFactor`](@ref) of the ice
- `d`: size distribution of the ice, a [`SD.SizeDistribution`](@ref) built with `method`
- `aps`: [`CMP.AirProperties`](@ref)
- `tps`: thermodynamics parameters
- `ρₐ`: air density [kg/m³]
- `T`: temperature [K]
- `method`: how the ventilation integral is evaluated, a `QuadratureRule` or [`P3Tables`](@ref)
"""
@inline function ice_melt(vent, d, aps, tps, ρₐ, T, method)
    T_frz = TDI.T_freeze(tps)
    ΔT = max(T - T_frz, 0)  # zero at and below the freezing temperature
    ∫DF_v = ice_ventilation_integral(vent, d, aps, ρₐ, method)
    ∂ₜL_ice = -2 * (π * (aps.K_therm * ΔT / TDI.Lf(tps, T_frz) * ∫DF_v))  # `2π` would be a `Float64`
    return (; ∂ₜN_ice = d.N * UT.guarded_quotient(∂ₜL_ice, d.L), ∂ₜL_ice)
end
