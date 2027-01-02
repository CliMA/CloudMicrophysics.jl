# This file contains the `HetIceNucleation` and `HomIceNucleation` modules.

"""
Parameterization for heterogenous cloud ice nucleation.
"""
module HetIceNucleation

import ..Parameters as CMP
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Utilities as UT

export dust_activated_number_fraction
export MohlerDepositionRate
export deposition_J
export ABIFM_J
export P3_deposition_N_i
export P3_het_N_i
export INP_concentration_frequency
export INP_concentration_mean
export liquid_freezing_rate
export immersion_limit_rate
export deposition_rate
export n_active

"""
    dust_activated_number_fraction(dust, ip, Si, T)

Calculate the number fraction of mineral dust particles acting as deposition nuclei,

```n ice nuclei / n dust particles```

# Arguments
  - `dust`: a struct with dust parameters
  - `ip`: a struct with cloud ice nucleation parameters
  - `Si`: ice saturation ratio
  - `T`: air temperature [K]


From [Mohler2006](@cite) Table 2 (averages from different measurements
excluding those where a was not measured), see doi.org/10.5194/acp-6-3007-2006
"""
function dust_activated_number_fraction(
    dust::Union{CMP.DesertDust, CMP.ArizonaTestDust}, ip::CMP.Mohler2006, Si, T,
)
    @assert Si < ip.Sᵢ_max

    S₀ = ifelse(T > ip.T_thr, dust.S₀_warm, dust.S₀_cold)
    a = ifelse(T > ip.T_thr, dust.a_warm, dust.a_cold)
    return max(0, exp(a * (Si - S₀)) - 1)
end

"""
    MohlerDepositionRate(dust, ip, Si, T, dSi_dt, N_aer)

Calculate the cloud ice nucleation rate from deposition.

# Arguments
  - `dust`: a struct with dust parameters
  - `ip`: a struct with cloud ice nucleation parameters
  - `Si`: ice saturation
  - `T`: ambient temperature
  - `dSi_dt`: change in ice saturation over time
  - `N_aer`: number of unactivated aerosols

See [Mohler2006](@cite) Equation 5; doi.org/10.5194/acp-6-3007-2006
"""
function MohlerDepositionRate(
    dust::Union{CMP.DesertDust, CMP.ArizonaTestDust}, ip::CMP.Mohler2006,
    Si, T, dSi_dt, N_aer,
)
    @assert Si < ip.Sᵢ_max

    a = ifelse(T > ip.T_thr, dust.a_warm, dust.a_cold)
    return max(0, N_aer * a * dSi_dt)
end

"""
    deposition_J(dust, Δa_w)

Calculate the deposition nucleation rate coefficient, `J` [m⁻² s⁻¹],
for water vapor deposition onto different dust and mineral aerosol types.

# Arguments
  - `dust`: a struct with dust parameters (supported types: feldspar,
    ferrihydrite, kaolinite, illite, Arizona Test Dust, Saharan dust,
    Asian dust, and generic dust)
  - `Δa_w`: change in water activity [unitless].

# Returns
 - `J` [m⁻² s⁻¹]; zero for unsupported aerosol types.

See [China2017](@cite) for details on the parameterization.
"""
function deposition_J(
    dust::Union{
        CMP.Ferrihydrite, CMP.Feldspar, CMP.Kaolinite, CMP.Illite, CMP.ArizonaTestDust,
        CMP.SaharanDust, CMP.AsianDust, CMP.Dust,
    },
    Δa_w,
)
    logJ = dust.deposition_m * Δa_w + dust.deposition_c
    return 10^(logJ + 4) # converts cm⁻² s⁻¹ to m⁻² s⁻¹
end
deposition_J(::CMP.AerosolType, Δa_w) = zero(eltype(Δa_w))

"""
    ABIFM_J(dust, Δa_w)

Compute the heterogeneous ice nucleation rate coefficient, `J` [m⁻² s⁻¹]
    for the given `dust` type and solution water activity, `Δa_w`,
    using the "a_w based immersion freezing model" (ABIFM)

# Arguments
 - `dust`: The given mineral in liquid solution; currently supports:
    + `DesertDust`, `Illite`, `Kaolinite`, `Dust`, `ArizonaTestDust`,
      `MiddleEasternDust`, `AsianDust`
    + all other `AerosolType`s are not supported and will return zero
 - `Δa_w`: change in water activity [unitless].

# Returns
 - `J`: heterogeneous ice nucleation rate coefficient [m⁻² s⁻¹]

The free parameters `m` and `c` are taken from Knopf & Alpert 2013
see: doi.org/10.1039/C3FD00035D
"""
function ABIFM_J(
    dust::Union{
        CMP.DesertDust, CMP.Illite, CMP.Kaolinite, CMP.Dust,
        CMP.ArizonaTestDust, CMP.MiddleEasternDust, CMP.AsianDust,
    },
    Δa_w,
)
    logJ = dust.ABIFM_m * Δa_w + dust.ABIFM_c
    return 10^(logJ + 4) # `+4` converts cm⁻² s⁻¹ to m⁻² s⁻¹
end
ABIFM_J(::CMP.AerosolType, Δa_w) = zero(eltype(Δa_w))

"""
    P3_deposition_N_i(ip, T)

Calculate the number of ice crystals nucleated via deposition nucleation with units of m⁻³.

# Arguments
 - `ip`: a struct with ice nucleation parameters:
    + `c₁`: constant [L⁻¹]
    + `c₂`: constant [K⁻¹]
    + `T₀`: freezing temperature [K]
    + `T_dep_thres`: lower cutoff temperature [K]
 - `T`: air temperature [K].

# Returns
 - `Nᵢ`: number of ice crystals nucleated via deposition nucleation with units of m⁻³.

From Thompson et al 2004 eqn 2 as used in Morrison & Milbrandt 2015,

```
Nᵢ = c₁ exp(c₂ (T₀ - T))
```

where, in Thompson et al 2004, `c₁ = 0.005`, `c₂ = 0.304`, `T₀ = 273.15 K`,
and `T` is the air temperature [K].
The nucleation number is at most the value at `T = T_dep_thres`, and is zero above `T₀ = 0°C`.
"""
function P3_deposition_N_i((; c₁, c₂, T₀, T_dep_thres)::CMP.MorrisonMilbrandt2014, T)
    T′ = max(T_dep_thres, T)  # clamp T to T_thres ≤ T
    Nᵢ = 1000 * c₁ * exp(c₂ * (T₀ - T′))  # 1000 converts L⁻¹ to m⁻³
    return ifelse(T < T₀, Nᵢ, zero(Nᵢ))  # only allow deposition nucleation below T₀ (0°C)
end

"""
    P3_het_N_i(ip, T, Nₗ, Vₗ, Δt)

Compute number of ice crystals formed from heterogeneous condensation freezing

# Arguments
 - `ip`: The [`CMP.MorrisonMilbrandt2014`](@ref) paramterization, where:
    + `het_a`: empirical parameter [K⁻¹]
    + `het_B`: water-type dependent parameter [m⁻³ s⁻¹]
    + `T₀`: freezing temperature [K]
 - `T`: air temperature [K],
 - `Nₗ`: number of droplets [m⁻³],
 - `Vₗ`: volume of droplets to be frozen [m³],
 - `Δt`: timestep [s].

# Returns
 - `Nᵢ`: number of ice crystals [m⁻³] heterogeneously nucleated
    from cloud droplets in `Δt` seconds.

From Pruppacher & Klett 1997 eqn (9-51) as used in [MorrisonMilbrandt2015](@cite):

```
ln N₀ / Nᵤ(t) = B Vₗ [exp(aTₛ)] t
```

where `N₀=Nᵤ(t=0)` is the initial number of cloud droplets, `a` and `B` are
empirical parameters, `Tₛ` is the temperature difference between the freezing
point and the air temperature, and `Vₗ` is the volume of cloud droplets to be
frozen. Rearranged in terms of `Nᵤ(t)`:

```
Nᵤ(t) = N₀ exp(-B Vₗ [exp(aTₛ)] t)
```
"""
function P3_het_N_i((; het_a, het_B, T₀)::CMP.MorrisonMilbrandt2014, T, Nₗ, Vₗ, Δt)
    Tₛ = T₀ - T
    return Nₗ * (1 - exp(-het_B * Vₗ * Δt * exp(het_a * Tₛ)))
end

"""
    INP_concentration_frequency(params, INPC, T)

Calculate the relative frequency of a given INP concentration as a function of temperature.

# Arguments
 - `params`: a struct with INPC(T) distribution parameters
 - `INPC`: concentration of ice nucleating particles [m^-3]
 - `T`: air temperature [K]

For details see: [Frostenberg2023](@cite), doi.org/10.5194/acp-23-10883-2023
"""
function INP_concentration_frequency(params::CMP.Frostenberg2023, INPC, T)
    (; T_freeze, σ) = params
    T ≥ T_freeze && return zero(INPC)
    μ = INP_concentration_mean(params, T)
    return exp(-(log(INPC) - μ)^2 / 2σ^2) / √(π * 2σ^2)
end

"""
    INP_concentration_mean(params, T)

Calculate the mean log(INPC) as a function of temperature.

# Arguments
  - `params`: The [`CMP.Frostenberg2023`](@ref) INPC(T) distribution parameters, including
    + `T_freeze`: freezing temperature [K]
    + `b`: temperature normalization coefficient [°C⁻¹]
  - `T`: air temperature [K]

Following Eq. (1) of [Frostenberg2023](@cite), the mean log(INPC) is
```
μ(T) = 9 log(-b · T_celsius / 10)
```
with the corresponding INPC obtained by exponentiating. At the default `b = 1`
this is the marine-dataset curve `log((-T_celsius / 10)^9)`.

For details see: [Frostenberg2023](@cite), doi.org/10.5194/acp-23-10883-2023
"""
function INP_concentration_mean((; T_freeze, b)::CMP.Frostenberg2023, T)
    T_celsius = min(T - T_freeze, 0)
    return 9log(-b * T_celsius / 10)  # = log((-b * T_celsius / 10)^9)
end

"""
    liquid_freezing_rate(opt, d, tps, T)

Compute the rates of immersion freezing of liquid drops, with the kinetics of Bigg (1953).

The rates of the mass and of the number are

```
∂ₜL_frz =           J / ρ_p · M⁽²⁾
∂ₜN_frz = (N / Ñ) · J / ρ_p · M⁽¹⁾
```

with

  - `J`: volumetric freezing rate of `opt` at the temperature `T` [m⁻³ s⁻¹].
    A drop of the volume `V` freezes with the probability `J V` per unit time,
    so larger drops are more likely to freeze.
  - `ρ_p`: density of the drops [kg m⁻³].
  - `M⁽ⁿ⁾ = ∫ mⁿ N′(D) dD`: `n`-th moment of the size distribution `N′(D)` in the drop mass `m` [kgⁿ m⁻³].
  - `N`, `Ñ`: number of the drops of the state, and number of the drops of the size distribution [m⁻³].

Both rates are zero without liquid, and at -4 °C and above.

# Arguments
 - `opt`: The [`CMP.RainFreezing`](@ref) parameters, for raindrops and for cloud droplets.
 - `d`: size distribution of the drops, [`SD.SizeDistribution`](@ref)
 - `tps`: Thermodynamics parameters.
 - `T`: Air temperature [K].

# Returns
 - A `NamedTuple` with the fields:
    + `∂ₜN_frz`: number of drops that freeze [m⁻³ s⁻¹].
    + `∂ₜL_frz`: mass of the drops that freeze [kg m⁻³ s⁻¹].
"""
function liquid_freezing_rate(opt::CMP.RainFreezing, d::SD.SizeDistribution, tps, T)
    T_freeze = TDI.TD.Parameters.T_freeze(tps)

    # Bigg (1953) volumetric freezing rate, and the same rate per unit mass of water.
    # A drop of mass m has the volume m / ρ_p, so it freezes with the probability per unit time
    #   J_drop(m) = J_bigg * m / ρ_p = J_mass * m  [s⁻¹].
    J_bigg = opt(T, T_freeze)       # [m⁻³(water) s⁻¹]
    J_mass = J_bigg / d.particle.ρ  # [kg⁻¹(water) s⁻¹]

    # Mass freezing rate: every drop that freezes adds its mass m to the ice,
    #   ∂L/∂t = ∫ m J_drop(m) N′(D) dD = J_mass * ∫ m² N′(D) dD = J_mass * M⁽²⁾
    ∂ₜL_frz = J_mass * SD.mass_moment(d, 2)  # [kg m⁻³(air) s⁻¹]

    # Number freezing rate: the size distribution has the number Ñ,
    # which differs from the number N of the state if the mean mass of the state is outside its limits.
    # The fraction of the Ñ drops that freezes applies to the N drops:
    #   ∂N/∂t = (N / Ñ) * ∫ J_drop(m) N′(D) dD = (N / Ñ) * J_mass * M⁽¹⁾ = J_mass * m̄ * N,   as M⁽¹⁾ = Ñ m̄
    ∂ₜN_frz = J_mass * d.m̄ * d.N  # [m⁻³(air) s⁻¹]

    # Without liquid, and at -4 °C and above, nothing freezes
    cond = !UT.is_absent(d) & (T < T_freeze - 4)  # TODO: Make a parameter.
    return (; ∂ₜN_frz = ifelse(cond, ∂ₜN_frz, zero(∂ₜN_frz)), ∂ₜL_frz = ifelse(cond, ∂ₜL_frz, zero(∂ₜL_frz)))
end

"""
    immersion_limit_rate(opt::CMP.Frostenberg2023, T, ρ; τ, inpc_log_shift, n_active)

Compute the F23-INPC-imposed upper limit on the cloud-droplet immersion freezing number rate.

The Frostenberg 2023 climatology specifies a target INP concentration `INPC(T)`
in air [m⁻³(air)]. Treating that target as a budget that should be activated
on a relaxation timescale `τ`, the maximum number of crystals nucleated per
kg of air per second is

```
∂ₜn_lim = max(0, INPC(T)/ρ - n_active) / τ.
```

`n_active` is the depletion proxy; see [`n_active`](@ref).

# Arguments
 - `opt`: The [`CMP.Frostenberg2023`](@ref) parameters.
 - `T`: Air temperature [K].
 - `ρ`: Air density [kg(air) m⁻³(air)].

# Keyword arguments
 - `τ`: Relaxation timescale `[s]` (default `300`).
 - `inpc_log_shift`: Additive shift to `log(INPC)` (default `0`).
 - `n_active`: Depletion proxy [kg⁻¹(air)].

# Returns
 - A `NamedTuple` `(; ∂ₜn_frz)` — the specific number freezing-rate cap
   [kg⁻¹(air) s⁻¹]. Zero when `T ≥ T_freeze`.
"""
function immersion_limit_rate(
    opt::CMP.Frostenberg2023, T, ρ;
    τ = oftype(T, 300), inpc_log_shift = zero(T),
    n_active = zero(T),
)
    T ≥ opt.T_freeze && return (; ∂ₜn_frz = zero(T))
    log_inpc = INP_concentration_mean(opt, T) + inpc_log_shift
    INPC_per_kg = exp(log_inpc) / ρ                  # [kg⁻¹(air)]
    ∂ₜn_frz = max(zero(T), INPC_per_kg - n_active) / τ # [kg⁻¹(air) s⁻¹]
    return (; ∂ₜn_frz)
end

"""
    deposition_rate(
        opt::CMP.Frostenberg2023, tps, T, ρ, q_tot, q_liq, q_ice, n_ice;
        m_nuc, T_thresh, S_i_thresh, τ_act, inpc_log_shift,
    )

Compute the Frostenberg 2023 deposition nucleation rate

The rate is the Frostenberg 2023 INP concentration (treated as a budget)
relaxed toward depletion at `n_ice` over timescale `τ_act`:

```
∂ₜn_frz = max(0, INPC(T)/ρ - n_ice) / τ_act
```

Each newly nucleated crystal is assigned the starter mass `m_nuc`
(e.g. `(π/6) · ρ_i · D_nuc³ ≈ 4.8e-13` kg for a 10 μm solid-ice crystal).
The mass tendency is the implied mass injection, capped by half the local
vapor excess over ice saturation per relaxation window:

```
q_excess = max(0, q_vap - q_sat_ice)
∂ₜq_frz  = min(m_nuc · ∂ₜn_frz,  ½ q_excess / τ_act)
```

Conditions for activation:

  - `T < T_thresh` (default `T_freeze - 15 K`, i.e. -15 °C): below this
    temperature deposition nucleation is active.
  - `S_i ≡ q_vap/q_sat_ice - 1 > S_i_thresh` (default 5 %): ice
    supersaturation is required for vapor to nucleate onto INPs.

# Arguments
 - `opt`: The [`CMP.Frostenberg2023`](@ref) parameters.
 - `tps`: Thermodynamics parameters (used for the ice-saturation curve).
 - `T`: Air temperature [K].
 - `ρ`: Air density [kg(air) m⁻³(air)].
 - `q_tot`: Total water specific content [kg kg⁻¹(air)].
 - `q_liq`: Liquid water specific content [kg kg⁻¹(air)].
 - `q_ice`: Ice specific content [kg kg⁻¹(air)].
 - `n_ice`: Specific ice-crystal number concentration `[kg⁻¹(air)]` (proxy
   for already-activated INPs).

# Keyword arguments
 - `m_nuc`: Starter mass assigned to each newly nucleated crystal [kg].
 - `T_thresh`: Activation temperature threshold `[K]` (default `opt.T_freeze - 15`).
 - `S_i_thresh`: Activation ice-supersaturation threshold (default `0.05`).
 - `τ_act`: Relaxation timescale `[s]` (default `300`).
 - `inpc_log_shift`: Additive shift to `log(INPC)` (default `0`).

# Returns
 - A `NamedTuple` `(; ∂ₜn_frz, ∂ₜq_frz)` with the specific number rate
   [kg⁻¹(air) s⁻¹] and specific mass rate [kg(ice) kg⁻¹(air) s⁻¹]. Zero
   outside the activation window.
"""
function deposition_rate(
    opt::CMP.Frostenberg2023, tps, T, ρ, q_tot, q_liq, q_ice, n_ice; m_nuc,
    T_thresh = opt.T_freeze - 15, S_i_thresh = oftype(opt.T_freeze, 0.05),
    τ_act = 300, inpc_log_shift = 0,  # TODO: Put these in ClimaParams
)
    q_sat_ice = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
    q_vap = TDI.q_vap(q_tot, q_liq, q_ice)
    S_i = q_vap / q_sat_ice - 1
    # Activation conditions
    cond = (T < T_thresh) & (S_i > S_i_thresh)
    # Nucleation rate, limited by ambient INP availability and relaxation time τ_act.
    log_inpc = INP_concentration_mean(opt, T) + inpc_log_shift
    INPC_per_kg = exp(log_inpc) / ρ
    ∂ₜn_frz = max(0, INPC_per_kg - n_ice) / τ_act
    ∂ₜn_frz = ifelse(cond, ∂ₜn_frz, zero(∂ₜn_frz))
    # Vapor-excess cap on the implied mass injection.
    q_excess = max(0, q_vap - q_sat_ice)
    # Implied mass injection, capped by half the local vapor excess per relaxation window.
    ∂ₜq_frz = min(m_nuc * ∂ₜn_frz, q_excess / (2τ_act))
    return (; ∂ₜn_frz, ∂ₜq_frz)
end

# ---------------------------------------------------------------------------
# F23 INP-activation memory dispatch
# ---------------------------------------------------------------------------

"""
    n_active(model::CMP.NIceProxyDepletion, n_ice)

Return the depletion proxy `n_active` to subtract from the F23 INPC
target in [`deposition_rate`](@ref) and any analogous INPC-budgeted
rate. For `NIceProxyDepletion` (the only model currently provided) this
is the in-cell ice number `n_ice`.
"""
@inline n_active(::CMP.NIceProxyDepletion, n_ice) = n_ice

end # end module

"""
Parameterization for homogeneous cloud ice nucleation
"""
module HomIceNucleation

import ..Parameters as CMP

export homogeneous_J_cubic
export homogeneous_J_linear

"""
    homogeneous_J_cubic(ip, Δa_w)

Calculate the homogeneous freezing nucleation rate coefficient, `J` [m⁻³ s⁻¹],
for sulphuric acid solutions.

# Arguments
  - `ip`: The [`CMP.Koop2000`](@ref) struct with ice nucleation parameters,
    + `c₁`, `c₂`, `c₃`, `c₄`: cubic fit coefficients [-]
    + `Δa_w_min`: minimum change in water activity [-]
    + `Δa_w_max`: maximum change in water activity [-]
  - `Δa_w`: change in water activity [-].

Returns the homogeneous freezing nucleation rate coefficient,
`J`, in m⁻³ s⁻¹ for sulphuric acid solutions.
Parameterization based on [Koop2000](@cite), see doi.org/10.1038/35020537.
"""
function homogeneous_J_cubic((; c₁, c₂, c₃, c₄, Δa_w_min, Δa_w_max)::CMP.Koop2000, Δa_w::FT) where {FT}
    Δa_w_min ≤ Δa_w ≤ Δa_w_max || throw(
        DomainError(Δa_w,
            lazy"Change in water activity must be within the valid range: Δa_w ∈ [$Δa_w_min, $Δa_w_max], but Δa_w = $Δa_w",
        ),
    )
    logJ = c₁ + c₂ * Δa_w - c₃ * Δa_w^2 + c₄ * Δa_w^3
    return 10^(logJ + 6)
end

"""
    homogeneous_J_linear(ip, Δa_w)

Calculate the homogeneous freezing nucleation rate coefficient, `J` [m⁻³ s⁻¹],
for sulphuric acid solutions.

# Arguments
  - `ip`: The [`CMP.Koop2000`](@ref) struct with ice nucleation parameters,
    + `linear_c₁`, `linear_c₂`: linear fit coefficients [-]
  - `Δa_w`: change in water activity [-].

Model is a linear fit of the [Koop2000](@cite) parameterization.
See: doi.org/10.1038/35020537
"""
function homogeneous_J_linear((; linear_c₁, linear_c₂)::CMP.Koop2000, Δa_w)
    logJ = linear_c₂ * Δa_w + linear_c₁
    return 10^(logJ + 6)
end

end # end module
