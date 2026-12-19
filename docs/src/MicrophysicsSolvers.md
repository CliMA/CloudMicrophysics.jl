```@meta
CurrentModule = CloudMicrophysics
```

# [Microphysics Solvers](@id microphysics-solvers)

Bulk microphysics couples processes acting over orders-of-magnitude different timescales: cloud condensation and ice deposition relax on timescales of seconds, melting near $T_{\mathrm{freeze}}$ and evaporation of thin clouds deplete small condensate pools within a fraction of a time step, and rain or snow can fall through a thin vertical grid layer several times per host step ($D_{\mathrm{sed}}\,\Delta t \gg 1$). Evaluating raw instantaneous tendencies explicitly at host time steps of $\Delta t \sim 10\text{–}600\text{ s}$ causes severe saturation overshoot, negative condensate pools, or oscillatory flip-flopping between phases.

The [`MicrophysicsSolvers`](@ref) module provides [`MicrophysicsSolvers.coupled_step`](@ref), an analytical coupled cell solver for the 1-moment mixed-phase scheme ([`MicrophysicsSolvers.Microphysics1Moment`](@ref)) and the 2-moment warm-rain scheme ([`MicrophysicsSolvers.Microphysics2Moment`](@ref)). In a single call over $\Delta t$, `coupled_step` integrates:

1. **Sedimentation** through the cell—inflow $S_{\mathrm{in}}$ from the layer above and fallout decay $D_{\mathrm{sed}} = w_{\mathrm{sed}} / \Delta z$ through the bottom face—together with the microphysical conversions, so arriving precipitation reacts (collects cloud condensate, melts, or evaporates) during the step in which it enters the cell.
2. **Joint $\Gamma$-consistent vapor relaxation** across all active vapor-driven phase changes, accounting for shared vapor competition, Wegener–Bergeron–Findeisen (WBF) mixed-phase transfer, and latent-heat feedback under the host's [`MicrophysicsSolvers.ThermodynamicConstraint`](@ref).
3. **Donor-based linearization** integrated analytically in time via [`ExponentialIntegrators`](@ref), guaranteeing non-negative species for arbitrarily stiff decay and sedimentation rates ($D\,\Delta t \gg 1$) while recovering the exact instantaneous process rates as $\Delta t \to 0$.
4. **Physical limiters** bounding ice melt at $T_{\mathrm{freeze}}$, capping vapor consumption against the post-heating saturation floor, and enforcing total vapor and latent-heating rate bounds while returning exact post-limiter step-mean process rates for budget diagnostics.

---

## Cell-step interface and conservation

For 1-moment microphysics, the condensate state of one cell is [`MicrophysicsSolvers.Condensates1M`](@ref), holding $q = (q_{\mathrm{lcl}}, q_{\mathrm{icl}}, q_{\mathrm{rai}}, q_{\mathrm{sno}})$ [$\text{kg}\,\text{kg}^{-1}$]:

```julia
import CloudMicrophysics.MicrophysicsSolvers as MS

q = MS.Condensates1M(q_lcl, q_icl, q_rai, q_sno)
step = MS.coupled_step(
    MS.Microphysics1Moment(),
    MS.FixedDensityEnergy(),
    mp, tps,
    ρ, T, w, q_tot, q, S_in, D_sed, Δt,
)
(; q_new, q_out, ΔT, rates, limiters) = step
```

For 2-moment warm-rain microphysics, the state is [`MicrophysicsSolvers.WarmRain2M`](@ref), holding $x = (q_{\mathrm{lcl}}, n_{\mathrm{lcl}}, q_{\mathrm{rai}}, n_{\mathrm{rai}})$ (specific masses [$\text{kg}\,\text{kg}^{-1}$] and specific numbers [$\text{kg}^{-1}$]), and `coupled_step` returns `(; x_new, x_out, ΔT, rates, limiters)`.

Each step returns five quantities:

- `q_new` (`x_new` for 2-moment): condensate state at the end of $\Delta t$.
- `q_out` (`x_out` for 2-moment): mass (and number) leaving through the bottom face of the cell over $\Delta t$, equal to $D_{\mathrm{sed}} \odot \bar{q}\,\Delta t$ where $\bar{q}$ is the realized step-mean cell state.
- `ΔT`: cell temperature change [$\text{K}$] produced by all phase changes over $\Delta t$ under `constraint`.
- `rates`: `NamedTuple` of realized post-limiter step-mean process rates [$\text{kg}\,\text{kg}^{-1}\,\text{s}^{-1}$]. Condensate-to-condensate transfers are non-negative from donor to receiver; vapor-exchange entries (`S_phase_change_vap_*` in 1M; `cond` and `evap` in 2M) are signed, positive from vapor to condensate.
- `limiters`: `NamedTuple` of dimensionless limiter factors in $[0, 1]$ (`1` when inactive): `(; α_cap, f_lim, f_melt)` for 1-moment and `(; f_lim)` for 2-moment.

Defining the net microphysical change of the condensates over the step as

```math
\Delta q_{\mathrm{mp}} = q_{\mathrm{new}} - q - S_{\mathrm{in}}\,\Delta t + q_{\mathrm{out}},
```

every call satisfies three exact cell-wise conservation properties (to floating-point round-off):

1. **Species budget:** summing the signed `rates` incident on each condensate species ($\pm\text{rate}$ for receiver/donor) multiplied by $\Delta t$ equals $\Delta q_{\mathrm{mp}}$.
2. **Water mass conservation:** water vapor changes by $\Delta q_{\mathrm{vap}} = -\sum_k \Delta q_{\mathrm{mp},k}$, so total cell water $q_{\mathrm{tot,new}} = q_{\mathrm{vap,new}} + \sum_k q_{\mathrm{new},k} = q_{\mathrm{tot}} + \sum_k (S_{\mathrm{in},k}\,\Delta t - q_{\mathrm{out},k})$ changes solely by net vertical sedimentation.
3. **Thermodynamic consistency:** $\Delta T = \text{phase\_change\_}\Delta T(\text{heating}, \Delta q_{\mathrm{mp}})$ conserves cell internal energy at fixed density ([`MicrophysicsSolvers.FixedDensityEnergy`](@ref)) or specific enthalpy at fixed pressure ([`MicrophysicsSolvers.FixedPressureEnthalpy`](@ref)).

---

## [Host-model coupling: joint environment vs. split-vapor updrafts](@id host-model-coupling)

In a three-dimensional atmospheric model such as `ClimaAtmos`, microphysics and hydrometeor sedimentation are advanced column-by-column in a single **top-down level sweep** over the host step $\Delta t$. At level $k$, the sedimentation fallout $q_{\mathrm{out}}$ from level $k+1$ above (scaled by the ratio of layer air masses $\rho_{k+1}\Delta z_{k+1} / (\rho_k \Delta z_k)$ and divided by $\Delta t$) supplies the inflow rate $S_{\mathrm{in}}$, while the local fall speed $w_{\mathrm{sed},k}$ sets $D_{\mathrm{sed},k} = w_{\mathrm{sed},k} / \Delta z_k$. The bottom level's $q_{\mathrm{out}}$ accumulates the surface rain, snow, and precipitation energy fluxes.

When coupled with an Eddy-Diffusivity Mass-Flux (EDMF) turbulence and convection scheme (`PrognosticEDMFX`), a grid column is partitioned into a **grid-mean / environment** domain and one or more buoyant **convective updraft** subdomains. `MicrophysicsSolvers` supports solving these two regimes differently within the same column sweep:

### 1. Grid-mean and EDMF environment: joint microphysics and sedimentation

In a standard Eulerian grid cell (without EDMF) or in the EDMF environment subdomain:

- **Thermodynamic constraint:** [`MicrophysicsSolvers.FixedDensityEnergy`](@ref) is used because the host's prognostic variables on the grid are air density $\rho$ and total energy $\rho e$; during the microphysics sweep, cell volume, density, and internal energy are held fixed.
- **Process coupling:** **All** active microphysical processes—cloud liquid condensation/evaporation, cloud ice deposition/sublimation, rain evaporation, snow deposition/sublimation, autoconversion, accretion, melting, freezing—and sedimentation are solved **jointly** inside a single `coupled_step` call (or averaged across subgrid temperature/moisture quadrature nodes and a precipitation shaft).
- **Physical role:** Solving all four vapor-driven phase changes together with collisions and sedimentation captures WBF mixed-phase competition between supercooled cloud droplets and ice/snow, as well as the evaporative cooling and moistening of subsaturated environmental air by rain and snow falling through or detrained into the environment.

### 2. EDMF updrafts: split cloud-vapor solve and precipitation/sedimentation solve

In a prognostic EDMF updraft plume, fast cloud condensation and ice deposition drive the buoyancy and vertical acceleration of the plume and interact directly with vertical advection, entrainment, and detrainment. A host model therefore typically **splits** the updraft microphysics into two stages:

1. **Updraft transport + cloud phase relaxation:** Cloud liquid condensation/evaporation and cloud ice deposition/sublimation are coupled directly into the level-parallel updraft scalar transport / Picard solve at the ambient environmental pressure $p$.
2. **Updraft precipitation microphysics + sedimentation (`coupled_step`):** In the subsequent top-down microphysics and sedimentation sweep, `coupled_step` advances the updraft condensates using [`MicrophysicsSolvers.FixedPressureEnthalpy`](@ref) and a parameter set with cloud vapor formation disabled:

```julia
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.MicrophysicsSolvers as MS

# Environment / grid-mean parameters: all 1M processes active
mp_env = CMP.Microphysics1MParams(toml_dict)

# Updraft parameters: cloud condensation/deposition already handled in updraft transport
mp_up = CMP.Microphysics1MParams(
    toml_dict;
    cloud_liquid_formation = nothing,
    cloud_ice_formation = nothing,
)

# Environment cell step (joint solve at fixed density and internal energy)
step_env = MS.coupled_step(
    MS.Microphysics1Moment(), MS.FixedDensityEnergy(),
    mp_env, tps, ρ_env, T_env, w_env, q_tot_env, q_env, S_in_env, D_sed_env, Δt,
)

# Updraft subdomain step (split-vapor solve at fixed environmental pressure and enthalpy)
step_up = MS.coupled_step(
    MS.Microphysics1Moment(), MS.FixedPressureEnthalpy(),
    mp_up, tps, ρ_up, T_up, w_up, q_tot_up, q_up, S_in_up, D_sed_up, Δt,
)
```

With `cloud_liquid_formation = nothing` and `cloud_ice_formation = nothing`:

- Cloud liquid and cloud ice do **not** exchange vapor again in `coupled_step` ($c_l = c_i = 0$ in the joint vapor solver, avoiding double-counting), while still serving as donor and receiver pools for rain/snow autoconversion, accretion/riming, homogeneous and heterogeneous freezing, cloud-ice melting, and cloud sedimentation.
- Rain evaporation and snow deposition/sublimation remain active and still relax the updraft vapor excess jointly under [`MicrophysicsSolvers.FixedPressureEnthalpy`](@ref), so latent heating/cooling from precipitation vapor exchange, riming, freezing, and melting is evaluated at constant pressure and enthalpy, consistent with a buoyant plume in pressure equilibrium with its environment.
- If **all four** vapor-driven phase changes are set to `nothing` (`rain_condensation_evaporation = nothing` and `snow_deposition_sublimation = nothing` as well), `coupled_step` skips saturation vapor pressure evaluations and the vapor limiter altogether and integrates pure condensate conversions, freezing, bounded melting, and sedimentation.

| Feature | Grid-mean / EDMF Environment | EDMF Updraft (split-vapor mode) |
| :--- | :--- | :--- |
| Conserved thermodynamic pair | Density $\rho$, specific internal energy $e$ | Environmental pressure $p$, specific enthalpy $h$ |
| `ThermodynamicConstraint` | [`FixedDensityEnergy()`](@ref MicrophysicsSolvers.FixedDensityEnergy) | [`FixedPressureEnthalpy()`](@ref MicrophysicsSolvers.FixedPressureEnthalpy) |
| Cloud liquid & ice vapor relaxation | Solved inside `coupled_step` | Solved in updraft transport (`nothing` in `mp_up`) |
| Rain & snow vapor exchange | Solved jointly in `coupled_step` | Solved jointly in `coupled_step` |
| Conversions, collisions, melt/freeze & sedimentation | Solved jointly in `coupled_step` | Solved jointly in `coupled_step` |

### Process budget diagnostics

Because `coupled_step` returns `rates`—the realized post-limiter step-mean rate of every individual transfer—a host model can diagnose complete microphysical process budgets without maintaining a separate instantaneous rate path. Re-evaluating `coupled_step` on the cell state (or accumulating `step.rates` during the sweep) yields process tendencies that include the exact effects of sedimentation residence averaging, joint $\Gamma$-relaxation, melting bounds at $T_{\mathrm{freeze}}$, and vapor/heating limiters, and whose sum over processes matches the realized species tendency $\Delta q_{\mathrm{mp}} / \Delta t$.

---

## [Thermodynamic constraints: FixedDensityEnergy vs. FixedPressureEnthalpy](@id thermodynamic-constraints)

When water changes phase inside a step, latent heat warms or cools the air, shifting the saturation specific humidities $q_{\mathrm{sat,liq}}(T, \rho)$ and $q_{\mathrm{sat,ice}}(T, \rho)$ and arresting further condensation, evaporation, deposition, or sublimation. How much the temperature and saturation shift per unit phase change depends on **which two thermodynamic variables the host holds fixed**:

- **Eulerian grid cell ([`MicrophysicsSolvers.FixedDensityEnergy`](@ref)):** In a model whose prognostic state variables are air density $\rho$, total water $\rho q_{\mathrm{tot}}$, and total energy $\rho e_{\mathrm{tot}}$, an isolated cell step at fixed volume and velocity holds $\rho$ and specific internal energy $e$ fixed ($d\rho = 0$, $de = 0$). As latent heat changes $T$ and vapor content $q_{\mathrm{vap}}$, the cell pressure $p = \rho R_m T$ adjusts.
- **Isobaric parcel or EDMF updraft ([`MicrophysicsSolvers.FixedPressureEnthalpy`](@ref)):** An adiabatic parcel or convective updraft plume adjusts mechanically to the hydrostatic pressure $p$ of its surrounding environment ($dp = 0$) and conserves specific enthalpy $h = e + p/\rho$ (or moist static energy $h + \Phi$ at fixed altitude, so $dh = 0$). Because the parcel expands or contracts against the ambient pressure as it warms or cools, part of the latent heat goes into $p\,d(1/\rho)$ expansion work, and the air density $\rho = p / (R_m T)$ varies with $T$ and composition.

`ThermodynamicConstraint` propagates this distinction consistently through both the temperature diagnosis ([`MicrophysicsSolvers.PhaseChangeHeating`](@ref), [`MicrophysicsSolvers.phase_change_ΔT`](@ref)) and the psychrometric feedback of the joint vapor relaxation.

### 1. Exact phase-change temperature update (`PhaseChangeHeating`)

In `Thermodynamics.jl`, the specific internal energies and specific enthalpies of dry air, water vapor, liquid water, and ice are linear in $T$ (constant phase heat capacities $c_{v,\alpha}$ and $c_{p,\alpha}$). Let $q_{\mathrm{liq}} = q_{\mathrm{lcl}} + q_{\mathrm{rai}}$ and $q_{\mathrm{ice}} = q_{\mathrm{icl}} + q_{\mathrm{sno}}$ denote the total liquid and ice specific contents at the start of the step, at temperature $T$, and let $\Delta q_{\mathrm{liq}}$ and $\Delta q_{\mathrm{ice}}$ denote their microphysical changes over the step (with $\Delta q_{\mathrm{vap}} = -\Delta q_{\mathrm{liq}} - \Delta q_{\mathrm{ice}}$ at fixed $q_{\mathrm{tot}}$).

Conserving specific internal energy $e(T + \Delta T, q + \Delta q) = e(T, q)$ or specific enthalpy $h(T + \Delta T, q + \Delta q) = h(T, q)$ yields the **exact** closed-form temperature change for arbitrary finite $\Delta q_{\mathrm{liq}}$ and $\Delta q_{\mathrm{ice}}$:

```math
\Delta T = \frac{L_{vl}(T)\,\Delta q_{\mathrm{liq}} + L_{vi}(T)\,\Delta q_{\mathrm{ice}}}
                {c + \Delta c_l\,\Delta q_{\mathrm{liq}} + \Delta c_i\,\Delta q_{\mathrm{ice}}},
```

where the five coefficients stored in [`MicrophysicsSolvers.PhaseChangeHeating`](@ref) are:

| Quantity | Symbol | [`FixedDensityEnergy`](@ref MicrophysicsSolvers.FixedDensityEnergy) ($d\rho = 0,\, de = 0$) | [`FixedPressureEnthalpy`](@ref MicrophysicsSolvers.FixedPressureEnthalpy) ($dp = 0,\, dh = 0$) |
| :--- | :---: | :--- | :--- |
| Vapor–liquid latent heat | $L_{vl}(T)$ | $e_{\mathrm{vap}}(T) - e_{\mathrm{liq}}(T) = L_v(T) - R_v T$ | $h_{\mathrm{vap}}(T) - h_{\mathrm{liq}}(T) = L_v(T)$ |
| Vapor–ice latent heat | $L_{vi}(T)$ | $e_{\mathrm{vap}}(T) - e_{\mathrm{ice}}(T) = L_s(T) - R_v T$ | $h_{\mathrm{vap}}(T) - h_{\mathrm{ice}}(T) = L_s(T)$ |
| Initial moist heat capacity | $c$ | $c_{vm}(q_{\mathrm{tot}}, q_{\mathrm{liq}}, q_{\mathrm{ice}})$ | $c_{pm}(q_{\mathrm{tot}}, q_{\mathrm{liq}}, q_{\mathrm{ice}})$ |
| Liquid heat-capacity shift | $\Delta c_l$ | $c_{v,l} - c_{v,v}$ | $c_{p,l} - c_{p,v}$ |
| Ice heat-capacity shift | $\Delta c_i$ | $c_{v,i} - c_{v,v}$ | $c_{p,i} - c_{p,v}$ |

Two physical features follow directly from this expression:

- **Post-change heat capacity in the denominator:** Condensing $\Delta q_{\mathrm{liq}} > 0$ replaces water vapor by liquid water of higher specific heat capacity ($\Delta c_l > 0$), shifting the moist heat capacity from $c$ before the step to $c + \Delta c_l\,\Delta q_{\mathrm{liq}} + \Delta c_i\,\Delta q_{\mathrm{ice}}$ after the step. Including $\Delta c_l$ and $\Delta c_i$ makes $\Delta T$ exact rather than first-order in $\Delta q$.
- **Latent heat of fusion:** Freezing transfers mass from liquid to ice ($\Delta q_{\mathrm{ice}} = -\Delta q_{\mathrm{liq}} = m > 0$, $\Delta q_{\mathrm{vap}} = 0$), entering the numerator automatically as $(L_{vi} - L_{vl})\,m = (h_{\mathrm{ice}} - h_{\mathrm{liq}})\,(-m) = L_f(T)\,m$ under both constraints (since liquid and ice are treated as incompressible in `Thermodynamics.jl`, $e_{\mathrm{liq}} - e_{\mathrm{ice}} = h_{\mathrm{liq}} - h_{\mathrm{ice}} = L_f(T)$), while melting enters with $-L_f(T)\,m$.

### 2. Saturation derivative $\partial q_{\mathrm{sat}}/\partial T$ and psychrometric factors $\Gamma, \kappa$

From the ideal-gas law for water vapor, $q_{\mathrm{sat}}(T, \rho) = p_{\mathrm{sat}}(T) / (\rho R_v T)$, combined with the Clausius–Clapeyron relation $\frac{1}{p_{\mathrm{sat}}}\frac{dp_{\mathrm{sat}}}{dT} = \frac{L}{R_v T^2}$ (where $L \in \{L_v(T), L_s(T)\}$ is always the enthalpy latent heat of Clausius–Clapeyron):

- **At fixed density (`FixedDensityEnergy`):** Differentiating $p_{\mathrm{sat}}(T) / (\rho R_v T)$ with $\rho$ held constant retains the $-1/T$ ideal-gas factor:
  ```math
  \left(\frac{\partial q_{\mathrm{sat}}}{\partial T}\right)_\rho
  = q_{\mathrm{sat}}\left(\frac{L}{R_v T^2} - \frac{1}{T}\right).
  ```
- **At fixed pressure (`FixedPressureEnthalpy`):** Writing $\rho = p / (R_m T)$ gives $q_{\mathrm{sat}} = \frac{R_m}{R_v}\frac{p_{\mathrm{sat}}(T)}{p}$, so at fixed ambient pressure $p$ (and fixed composition to leading order in $q_{\mathrm{vap}}$) the $T$ factor cancels:
  ```math
  \left(\frac{\partial q_{\mathrm{sat}}}{\partial T}\right)_p
  = q_{\mathrm{sat}}\,\frac{L}{R_v T^2}.
  ```

Accordingly, as phase changes release latent heat during the step, the own-phase and cross-phase psychrometric feedback factors governing the evolution of the vapor excesses $\delta_l = q_{\mathrm{vap}} - q_{\mathrm{sat,liq}}$ and $\delta_i = q_{\mathrm{vap}} - q_{\mathrm{sat,ice}}$ are

```math
\Gamma_l = 1 + \frac{L_{vl}}{c}\left(\frac{\partial q_{\mathrm{sat,liq}}}{\partial T}\right)_{\mathrm{constraint}}, \qquad
\Gamma_i = 1 + \frac{L_{vi}}{c}\left(\frac{\partial q_{\mathrm{sat,ice}}}{\partial T}\right)_{\mathrm{constraint}},
```

```math
\kappa_{il} = 1 + \frac{L_{vi}}{c}\left(\frac{\partial q_{\mathrm{sat,liq}}}{\partial T}\right)_{\mathrm{constraint}}, \qquad
\kappa_{li} = 1 + \frac{L_{vl}}{c}\left(\frac{\partial q_{\mathrm{sat,ice}}}{\partial T}\right)_{\mathrm{constraint}},
```

where $\kappa_{il}$ measures how latent heat from ice phase changes shifts liquid saturation, and $\kappa_{li}$ measures how latent heat from liquid phase changes shifts ice saturation.

!!! note "Why matching the host's constraint prevents saturation overshoot"
    At $280\text{ K}$, the isochoric heating ratio $L_{vl}/c_{vm} \approx (L_v - R_v T)/c_{vm}$ is roughly $32\%$ larger than the isobaric ratio $L_v/c_{pm}$ (because $c_{pm}/c_{vm} \approx 1.40$ while $(L_v - R_v T)/L_v \approx 0.95$), only partially offset by the $\sim 5\%$ smaller derivative $(\partial q_{\mathrm{sat}}/\partial T)_\rho$ vs. $(\partial q_{\mathrm{sat}}/\partial T)_p$. A fixed-$(\rho, e)$ cell therefore warms substantially more per unit condensed water than an isobaric parcel, closing its supersaturation with less condensed mass ($\Gamma_l^{\rho,e} > \Gamma_l^{p,h}$). Using isobaric $\Gamma$ inside a fixed-$(\rho, e)$ cell would condense too much water over a long step ($\Delta t \gg \tau$) and leave the cell subsaturated after its energy-conserving temperature update, whereas [`MicrophysicsSolvers.FixedDensityEnergy`](@ref) lands on the true fixed-$(\rho, e)$ saturation equilibrium.

    Note that the **instantaneous** non-equilibrium cloud rates in [`MicrophysicsNonEq`](@ref) are defined with their own conventional factor $\Gamma_{\mathrm{rate}} = 1 + (L/c_{pm})(\partial q_{\mathrm{sat}}/\partial T)_\rho$, so `MicrophysicsSolvers` extracts the instantaneous rate per unit excess as $c_k = 1 / (\tau_k \Gamma_{\mathrm{rate},k})$. As $\Delta t / \tau_k \to 0$, $\varphi_1(-\Delta t/\tau) \to 1$ and the solver reproduces the exact instantaneous scheme rate regardless of `constraint`, while for $\Delta t / \tau_k \gg 1$ the constraint's $\Gamma$ governs the equilibrium excess $\Delta q \to \delta_0 / \Gamma$.

---

## 1-moment coupled cell solver

Given `(constraint, mp, tps, ρ, T, w, q_tot, q, S_in, D_sed, Δt)` (with any negative entries of $q$, $S_{\mathrm{in}}$, or $D_{\mathrm{sed}}$ clamped to zero and initial water vapor $q_{\mathrm{vap}} = \max(q_{\mathrm{tot}} - \sum_k q_k, 0)$), `coupled_step(Microphysics1Moment(), ...)` executes five stages:

### 1. Sedimentation residence-mean evaluation state

Under sedimentation alone, each condensate species satisfies $dq_k/dt = S_{\mathrm{in},k} - D_{\mathrm{sed},k}\,q_k$ over $[0, \Delta t]$. Its exact step average is the residence mean

```math
q_{\mathrm{rate},k}
= \varphi_1(-D_{\mathrm{sed},k}\,\Delta t)\,q_k
+ \Delta t\,\varphi_2(-D_{\mathrm{sed},k}\,\Delta t)\,S_{\mathrm{in},k},
```

where

```math
\varphi_1(-x) = \frac{1 - e^{-x}}{x}, \qquad
\varphi_2(-x) = \frac{x - 1 + e^{-x}}{x^2} = \frac{1 - \varphi_1(-x)}{x}
```

are evaluated without cancellation for all $x \ge 0$ by [`ExponentialIntegrators.exp_phi1_phi2_neg`](@ref). Without sedimentation ($S_{\mathrm{in}} = D_{\mathrm{sed}} = 0$), $\varphi_1(0) = 1$ and $q_{\mathrm{rate}} = q$. When rain or snow falls from above into an initially empty cell ($q_k = 0$, $S_{\mathrm{in},k} > 0$), $q_{\mathrm{rate},k} > 0$, so the arriving precipitation immediately participates in accretion, melting, and evaporation within the same step.

All 1-moment process rates and shared Marshall–Palmer size-distribution quantities ($\lambda^{-1}, n_0, v_0$) are evaluated once at $q_{\mathrm{rate}}$ with total water $q_{\mathrm{tot,rate}} = q_{\mathrm{vap}} + \sum_k q_{\mathrm{rate},k}$.

### 2. Joint $\Gamma$-consistent vapor relaxation

In mixed-phase clouds or precipitating shafts, up to four processes exchange water directly with the shared vapor pool:

1. Cloud liquid condensation and evaporation (`S_phase_change_vap_lcl`, timescale $\tau_l$),
2. Rain evaporation (`S_phase_change_vap_rai`, sink only),
3. Cloud ice deposition and sublimation (`S_phase_change_vap_icl`, timescale $\tau_i$, with optional reverse timescale $\tau_{i,\mathrm{rev}}$),
4. Snow deposition and sublimation (`S_phase_change_vap_sno`).

If each process were integrated independently against the initial vapor excess, two stiff processes sharing the same supersaturation would each claim the entire excess (condensing twice the available vapor), while in the mixed-phase WBF regime ($q_{\mathrm{sat,ice}} < q_{\mathrm{vap}} < q_{\mathrm{sat,liq}}$) independent integration cannot see liquid evaporation replenishing vapor for ice deposition within the step.

Following [MorrisonMilbrandt2015](@cite) (Appendix C, extended to include rain evaporation and snow deposition/sublimation), each vapor-driven process $k$ is written as an instantaneous rate $S_k = c_k\,\delta_k$ linear in the vapor excess over its phase's saturation ($\delta_l = q_{\mathrm{vap}} - q_{\mathrm{sat,liq}}$ for $k \in \{\mathrm{lcl}, \mathrm{rai}\}$; $\delta_i = q_{\mathrm{vap}} - q_{\mathrm{sat,ice}}$ for $k \in \{\mathrm{icl}, \mathrm{sno}\}$):

- For cloud liquid and cloud ice, $c_k = 1 / (\tau_k \Gamma_{\mathrm{rate},k})$ (or $0$ if disabled or blocked by a temperature/INP gate at $|\delta_k| > q_{\mathrm{tol}}$).
- For rain and snow, whose Marshall–Palmer ventilation rates are proportional to $\delta_k$ without an explicit relaxation timescale, $c_k = \max(S_k / \delta_k, 0)$ for $|\delta_k| > q_{\mathrm{tol}}$ (and $0$ otherwise).

Let $C_l = c_{\mathrm{lcl}} + c_{\mathrm{rai}}$ and $C_i = c_{\mathrm{icl}} + c_{\mathrm{sno}}$ denote the summed liquid-phase and ice-phase rate coefficients, and $\Delta s = q_{\mathrm{sat,liq}} - q_{\mathrm{sat,ice}} = \delta_i - \delta_l$. Selecting the **primary phase** $p \in \{l, i\}$ with the larger excess-decay rate ($\Gamma_l C_l \ge \Gamma_i C_i$ selects liquid, $\sigma = +1$; otherwise ice, $\sigma = -1$, so every single-phase limit is exact) and denoting the secondary phase by $s$, the secondary excess satisfies $\delta_s = \delta_p + \sigma\,\Delta s$. Holding $\Delta s$, $C_p$, $C_s$, $\Gamma_p$, and $\kappa_{sp}$ over the step yields a scalar linear ODE for $\delta_p$:

```math
\frac{d\delta_p}{dt} = A - \frac{\delta_p}{\tau}, \qquad
\frac{1}{\tau} = \Gamma_p C_p + \kappa_{sp} C_s, \qquad
A = -\sigma\,\Delta s\,\kappa_{sp} C_s.
```

Here $A$ is the WBF mixed-phase drive. Integrating and averaging $\delta_p(t)$ analytically over $[0, \Delta t]$ gives the step-averaged excesses

```math
\bar{\delta}_p = A\tau + (\delta_{p,0} - A\tau)\,\varphi_1(-\Delta t/\tau), \qquad
\bar{\delta}_s = \bar{\delta}_p + \sigma\,\Delta s.
```

Three refinements are then applied before re-evaluating $(\bar{\delta}_l, \bar{\delta}_i)$ once:

- **Pool-bounded thin-cloud sinks:** [`MicrophysicsNonEq`](@ref) bounds subsaturated cloud evaporation/sublimation by available condensate ($|S_k| \le q_{\mathrm{rate},k} / \tau_k$). If phase $k \in \{\mathrm{lcl}, \mathrm{icl}\}$ is subsaturated both initially ($\delta_k < -q_{\mathrm{tol}}$) and on average ($\bar{\delta}_k < 0$), $c_k$ is lowered to $\min(c_k, S_k/\delta_k)$ so a thin cloud evaporates at the scheme's pool-bounded rate for $\Delta t \ll \tau_k$ rather than $|{\delta_k}| / (\tau_k \Gamma_{\mathrm{rate},k})$.
- **Direction-dependent cloud-ice timescale:** When `CloudIceFormation` uses [`Parameters.TemperatureDependent`](@ref) (Frostenberg INP deposition timescale, constant sublimation timescale) and liquid evaporation drives an initially ice-subsaturated cell above ice saturation on average ($\delta_i < 0$ while $\bar{\delta}_i > 0$, or vice versa), $c_{\mathrm{icl}}$ switches to $\tau_{\mathrm{reverse}}$.
- **Deposition blocking (`sink_only`):** If snow (`SublimationOnly`, or `DepositionWithoutCloudCondensate` when cloud condensate is present) or cloud ice (`INP_limiter` / `ice_deposition_blocked`) blocks deposition and $\bar{\delta}_i > 0$, its coefficient is set to zero.

Each species' target vapor transfer over $\Delta t$ is finally clamped below by the total sedimenting pool $q_{\mathrm{pool},k} = q_k + S_{\mathrm{in},k}\,\Delta t$ available in the cell during the step:

```math
\Delta q_k = \max\!\bigl(c_k\,\bar{\delta}_k\,\Delta t,\; -(q_k + S_{\mathrm{in},k}\,\Delta t)\bigr), \qquad
k \in \{\mathrm{lcl}, \mathrm{rai}, \mathrm{icl}, \mathrm{sno}\}.
```

### 3. Melting bound at freezing (`_bound_melt`)

Above freezing ($\theta = \max(T - T_{\mathrm{freeze}}, 0) > 0$), cloud ice melts to cloud liquid, snow melts to rain, and warm collisions thermally melt snow into rain. Physically, melting must cease once fusion cooling brings the cell temperature down to $T_{\mathrm{freeze}}$.

To bound melting without preventing evaporative or sublimative cooling from taking the cell below $T_{\mathrm{freeze}}$, the temperature excess $\theta(t)$ above freezing is modeled over the step by

```math
\frac{d\theta}{dt} = -\nu\,\theta - r,
```

where $\nu\,\theta$ is the fusion cooling rate of all active ice-to-liquid melt terms (whose rates decay proportionally to $\theta$ from their initial value at $T$) and $r \ge 0$ is the evaporative/sublimative cooling rate from the vapor exchanges (acting over the initial fraction $s_{\mathrm{vap}} \in (0, 1]$ of the step until the total cooling of $\Delta q_{\mathrm{vap}}$ is reached; vapor exchanges that warm the cell enter with $r = 0$ so the melt bound remains valid even if later limiters scale their warming). Integrating $d\theta/dt$ analytically via $\varphi_1$ and $\varphi_2$ up to the freeze-out fraction $s_{\mathrm{freeze}} = \ln(1 + \nu\theta/r)/\nu$ yields the maximum cooling attributable to melting and the corresponding maximum meltable ice mass $m_{\mathrm{melt},\max}$.

If the unscaled melt decays $x_k = (S_{\mathrm{melt},k} / \max(q_{\mathrm{rate},k}, q_{\min}))\,\Delta t$ of cloud ice and snow would melt a combined mass $P = \sum_{k \in \{\mathrm{icl},\mathrm{sno}\}} q_{\mathrm{rate},k}(1 - e^{-x_k}) > m_{\mathrm{melt},\max}$, the fraction $f_{\mathrm{melt}} = m_{\mathrm{melt},\max} / P \in [0, 1)$ is recorded and each ice donor's melt rates are pre-scaled so that its exponential decay removes exactly $f_{\mathrm{melt}}(1 - e^{-x_k})$:

```math
D_{\mathrm{melt},k}^{\mathrm{bounded}}\,\Delta t = -\ln\!\bigl(1 - f_{\mathrm{melt}}(1 - e^{-x_k})\bigr).
```

### 4. Process table, donor linearization, and $4 \times 4$ Metzler exponential solve

The 19 process terms assembled by `_foldl_source_terms` represent every pathway between vapor and the four condensate categories:

| Key in `step.rates` | Pathway | Kind | Temperature / regime behavior |
| :--- | :--- | :--- | :--- |
| `S_phase_change_vap_lcl` | $\mathrm{vap} \leftrightarrow q_{\mathrm{lcl}}$ | `JointVaporTransfer` | Bidirectional; condensation suppressed for $T < T_{\mathrm{hom}}$ |
| `S_phase_change_vap_icl` | $\mathrm{vap} \leftrightarrow q_{\mathrm{icl}}$ | `JointVaporTransfer` | Bidirectional; deposition gated by INP / $T$ limits |
| `S_phase_change_vap_rai` | $\mathrm{vap} \leftarrow q_{\mathrm{rai}}$ | `JointVaporTransfer` | Evaporation only ($\delta_l < 0$) |
| `S_phase_change_vap_sno` | $\mathrm{vap} \leftrightarrow q_{\mathrm{sno}}$ | `JointVaporTransfer` | Sublimation & deposition (or sublimation only per option) |
| `S_acnv_lcl_rai` | $q_{\mathrm{lcl}} \to q_{\mathrm{rai}}$ | `Transfer` (same phase) | `Kessler1M` ($w$-dependent), `PrescribedNd`, or `KK2000Autoconversion` |
| `S_acnv_icl_sno` | $q_{\mathrm{icl}} \to q_{\mathrm{sno}}$ | `Transfer` (same phase) | `NoSupersaturation` or `WithSupersaturation` |
| `S_accr_lcl_rai` | $q_{\mathrm{lcl}} \to q_{\mathrm{rai}}$ | `Transfer` (same phase) | `CloudLiquidRainAccretion` or `KK2000Accretion` |
| `S_accr_lcl_sno_cold` | $q_{\mathrm{lcl}} \to q_{\mathrm{sno}}$ | `Transfer` (phase change) | Riming for $T < T_{\mathrm{freeze}}$ ($0$ when warm) |
| `S_accr_lcl_sno_warm` | $q_{\mathrm{lcl}} \to q_{\mathrm{rai}}$ | `Transfer` (same phase) | Collected liquid shed as rain for $T \ge T_{\mathrm{freeze}}$ ($0$ when cold) |
| `S_accr_melt_lcl_sno` | $q_{\mathrm{sno}} \to q_{\mathrm{rai}}$ | `Transfer` (phase change) | Thermal snow melt by collected warm cloud liquid ($T \ge T_{\mathrm{freeze}}$) |
| `S_accr_icl_rai` | $q_{\mathrm{icl}} \to q_{\mathrm{sno}}$ | `Transfer` (same phase) | Collected cloud ice forms snow for $T < T_{\mathrm{freeze}}$ |
| `S_accr_melt_icl_rai` | $q_{\mathrm{icl}} \to q_{\mathrm{rai}}$ | `Transfer` (phase change) | Collected cloud ice melts into rain for $T \ge T_{\mathrm{freeze}}$ |
| `S_accr_freeze_icl_rai` | $q_{\mathrm{rai}} \to q_{\mathrm{sno}}$ | `Transfer` (phase change) | $(1 - f_{\mathrm{liq}})$ of rain collected by cloud ice freezes ($T < T_{\mathrm{freeze}}$) |
| `S_accr_icl_sno` | $q_{\mathrm{icl}} \to q_{\mathrm{sno}}$ | `Transfer` (same phase) | Cloud ice + snow aggregation |
| `S_accr_rai_sno_cold` | $q_{\mathrm{rai}} \to q_{\mathrm{sno}}$ | `Transfer` (phase change) | $(1 - f_{\mathrm{liq}})$ of rain collected by snow freezes ($T < T_{\mathrm{freeze}}$) |
| `S_accr_melt_rai_sno` | $q_{\mathrm{sno}} \to q_{\mathrm{rai}}$ | `Transfer` (phase change) | Thermal snow melt by collected warm rain ($T \ge T_{\mathrm{freeze}}$) |
| `S_melt_icl_lcl` | $q_{\mathrm{icl}} \to q_{\mathrm{lcl}}$ | `Transfer` (phase change) | Cloud ice melting ($T > T_{\mathrm{freeze}}$) |
| `S_melt_sno_rai` | $q_{\mathrm{sno}} \to q_{\mathrm{rai}}$ | `Transfer` (phase change) | Snow melting ($T > T_{\mathrm{freeze}}$) |
| `S_freeze_lcl_icl` | $q_{\mathrm{lcl}} \to q_{\mathrm{icl}}$ | `Transfer` (phase change) | `Homogeneous`, `Heterogeneous`, or `HomogeneousAndHeterogeneous` |

In cold rain–ice and rain–snow collisions ($T < T_{\mathrm{freeze}}$), the liquid fraction $f_{\mathrm{liq}}$ of collected rain that remains rain is $0$ for $T \le T_{\mathrm{snow}}$ (`temperature_rain_collision_snow`) and ramps linearly to $1$ at $T_{\mathrm{freeze}}$, while $(1 - f_{\mathrm{liq}})$ freezes into snow.

Each process term is converted into donor-linearized coefficients $(s, D)$ acting on the condensate state $q$, assembling a linear system $dq/dt = (M - \operatorname{diag}(D_{\mathrm{sed}}))\,q + e + S_{\mathrm{in}}$:

- **Condensate-to-condensate `Transfer(:Donor => :Receiver, S)`:** $s = 0$ and $D = S / \max(q_{\min}, q_{\mathrm{rate,Donor}})$, subtracting $D$ from $M_{\mathrm{Donor},\mathrm{Donor}}$ and adding $D$ to $M_{\mathrm{Receiver},\mathrm{Donor}}$.
- **Vapor-to-condensate source (`JointVaporTransfer` with $\Delta q \ge 0$):** constant source $s = \Delta q / \Delta t$ added to $e_{\mathrm{Condensate}}$, $D = 0$.
- **Condensate-to-vapor sink (`JointVaporTransfer` with $\Delta q < 0$):** $s = 0$, and $D$ is the **sedimenting-pool matched decay** subtracted from $M_{\mathrm{Condensate},\mathrm{Condensate}}$:
  ```math
  D\,\Delta t
  = \frac{q_{\mathrm{total}}}{q_{\mathrm{rate}}}
    \ln\!\left(1 + \frac{-\Delta q}{\max(q_{\mathrm{total}} + \Delta q,\; q_{\min})}\right), \qquad
  q_{\mathrm{total}} = q_{\mathrm{start}} + S_{\mathrm{in}}\,\Delta t,
  ```
  capped by $D_{\max}$ ($\frac{5}{4}|c_k\bar{\delta}_k| / \max(q_{\mathrm{rate},k}, q_{\min})$ for rain/snow and $|c_k\bar{\delta}_k| / \max(q_{\mathrm{rate},k}, q_{\min})$ for pool-bounded cloud sinks) so that $D$ remains independent of $q_{\min}$ when $\Delta q = -q_{\mathrm{total}}$. Multiplying the box decay $\ln(1 + r)$ by $q_{\mathrm{total}} / q_{\mathrm{rate}} \ge 1$ accounts for the shorter residence time of fast-falling precipitation: in a steady rain shaft with $D_{\mathrm{sed}}\,\Delta t \gg 1$ and $|\Delta q| \ll q_{\mathrm{total}}$, $D \to -\Delta q / (q_{\mathrm{rate}}\,\Delta t)$, recovering the exact evaporation rate of the shaft.

Ordering the state into the **cloud block** $c = (q_{\mathrm{lcl}}, q_{\mathrm{icl}})$ and the **precipitation block** $p = (q_{\mathrm{rai}}, q_{\mathrm{sno}})$ reveals a **block-lower-triangular $4 \times 4$ Metzler structure**—no microphysical process converts rain or snow directly back into cloud droplets or cloud ice ($M_{cp} = 0$):

```math
\begin{pmatrix} \dot{c} \\ \dot{p} \end{pmatrix}
=
\begin{pmatrix}
M_{cc} - \operatorname{diag}(D_{\mathrm{sed},c}) & 0 \\
M_{pc} & M_{pp} - \operatorname{diag}(D_{\mathrm{sed},p})
\end{pmatrix}
\begin{pmatrix} c \\ p \end{pmatrix}
+
\begin{pmatrix} b_c \\ b_p \end{pmatrix}.
```

Both $2 \times 2$ diagonal blocks $\tilde{M}_{cc} = M_{cc} - \operatorname{diag}(D_{\mathrm{sed},c})$ and $\tilde{M}_{pp} = M_{pp} - \operatorname{diag}(D_{\mathrm{sed},p})$ are Metzler matrices with non-negative off-diagonal entries ($q_{\mathrm{lcl}} \leftrightarrow q_{\mathrm{icl}}$ freezing/melting in $\tilde{M}_{cc}$; $q_{\mathrm{rai}} \leftrightarrow q_{\mathrm{sno}}$ collision freezing/melting in $\tilde{M}_{pp}$) bounded by their donor diagonal decays, so their eigenvalues are real and non-positive. [`ExponentialIntegrators.metzler_2x2_exp_phi1_phi2`](@ref) evaluates $(e^{\Delta t \tilde{M}}, \varphi_1(\Delta t \tilde{M}), \varphi_2(\Delta t \tilde{M}))$ in closed form without cancellation (even at repeated eigenvalues or $\Delta t \|\tilde{M}\| \gg 1$):

1. The cloud pair is integrated exactly over $\Delta t$:
   ```math
   c_{\mathrm{new}} = e^{\Delta t \tilde{M}_{cc}}\,c + \Delta t\,\varphi_1(\Delta t \tilde{M}_{cc})\,b_c, \qquad
   \bar{c} = \varphi_1(\Delta t \tilde{M}_{cc})\,c + \Delta t\,\varphi_2(\Delta t \tilde{M}_{cc})\,b_c.
   ```
2. The cloud-to-precipitation conversions feed the precipitation block through their exact step-mean rate $M_{pc}\,\bar{c}$:
   ```math
   p_{\mathrm{new}} = e^{\Delta t \tilde{M}_{pp}}\,p + \Delta t\,\varphi_1(\Delta t \tilde{M}_{pp})\,(b_p + M_{pc}\bar{c}), \qquad
   \bar{p} = \varphi_1(\Delta t \tilde{M}_{pp})\,p + \Delta t\,\varphi_2(\Delta t \tilde{M}_{pp})\,(b_p + M_{pc}\bar{c}).
   ```

Because every entry of $e^{\Delta t \tilde{M}}$, $\varphi_1(\Delta t \tilde{M})$, and $\varphi_2(\Delta t \tilde{M})$ is non-negative, $(c_{\mathrm{new}}, p_{\mathrm{new}})$ and $(\bar{c}, \bar{p})$ are guaranteed non-negative for any $q \ge 0$, $b \ge 0$, and $\Delta t > 0$, and satisfy $q_{\mathrm{new}} - q = \Delta t\bigl((M - \operatorname{diag}(D_{\mathrm{sed}}))\,\bar{q} + b\bigr)$ identically.

### 5. Vapor-sink caps, limiters (`α_cap`, `f_lim`), and within-phase blending

`_exponential_cell_solve` enforces four physical bounds while preserving positivity and exact rate conservation, exploiting the linearity of the exponential propagator in the source vector $b = \alpha e + S_{\mathrm{in}}$:

1. **Per-species vapor-sink cap (`_vapor_sink_limits`, `_bounded_sinks`):** When a species with a small initial pool evaporates completely (giving a large matched decay $D$) while simultaneously receiving new mass from another species during the step (e.g., autoconversion creating rain in subsaturated air), the linear decay $D\,\bar{q}_k\,\Delta t$ could otherwise evaporate the newly formed rain past saturation. Each species' loss to the vapor is therefore capped at its box-matched joint transfer bound $(q_k + S_{\mathrm{in},k}\Delta t)(1 - e^{-x_{\mathrm{box},k}})$, returning any excess loss to $q_k$ and scaling its vapor-sink rate by the realized fraction.
2. **$\Gamma$-consistent vapor-floor limiter ($\alpha_{\mathrm{cap}} \in [0, 1]$):** A first solve with unscaled vapor sources ($\alpha = 1$, $b = e + S_{\mathrm{in}}$) gives provisional microphysical changes $\Delta q_1$, temperature change $\Delta T_1 = \text{phase\_change\_}\Delta T(\text{heating}, \Delta q_1)$, and remaining vapor $q_{v,1} = q_{\mathrm{vap}} - \sum_k \Delta q_{1,k}$. If an evaporating donor pool (e.g., supercooled liquid during WBF glaciation, simultaneously depleted by riming) ran out early in the step, unscaled ice deposition $e$ could leave $q_{v,1}$ below the lower saturation at $T + \Delta T_1$, linearized as $q_{s,\min} + \lambda_{\min}\Delta T_1$ where $q_{s,\min} = \min(q_{\mathrm{sat,liq}}, q_{\mathrm{sat,ice}})$. Scaling $e$ by $\alpha_{\mathrm{cap}}$ raises the final vapor while lowering $q_{s,\min}(T + \Delta T)$ via reduced latent heating, giving
   ```math
   \alpha_{\mathrm{cap}}
   = \max\!\left(0,\; 1 - \frac{\max(0,\; q_{s,\min} + \lambda_{\min}\Delta T_1 - q_{v,1})}{\Gamma_{\min}\sum_k e_k\,\Delta t}\right)
   ```
   (or $1$ when $\sum_k e_k\,\Delta t \le q_{\mathrm{tol}}$). Re-evaluating `exponential_solve` with $b = \alpha_{\mathrm{cap}} e + S_{\mathrm{in}}$ produces $(q_\alpha, \bar{q}_\alpha)$ and its microphysical change $\Delta q_\alpha$.
3. **Phase-change, melt, and total-vapor factor ($f_{\mathrm{lim}} \in [0, 1]$):** Three bounds are checked on $\Delta q_\alpha$:
   - **Latent-heating rate cap:** $|\Delta T(f\,\Delta q_\alpha)| \le \Delta T_{\max} = \text{max\_latent\_heating\_rate} \cdot \Delta t$, solved exactly with the heat-capacity shift $B = \Delta c_l\Delta q_{\mathrm{liq},\alpha} + \Delta c_i\Delta q_{\mathrm{ice},\alpha}$ and $A = |L_{vl}\Delta q_{\mathrm{liq},\alpha} + L_{vi}\Delta q_{\mathrm{ice},\alpha}|$ via $f_{\mathrm{heat}} = \min\bigl(\Delta T_{\max}\,c / (A - \Delta T_{\max}\,B),\, 1\bigr)$ when $A > \Delta T_{\max}(c + B)$.
   - **Realized melt cap:** total ice melted across the step (including ice formed within the step) may not exceed $m_{\mathrm{melt},\max}$ from `_bound_melt`.
   - **Total vapor supply:** net condensate gain $\sum_k \Delta q_{\alpha,k}$ may not exceed $q_{\mathrm{vap}}$.

   Taking $f_{\mathrm{lim}}$ as the minimum of these three fractions, the solver forms a **zero-heating within-phase state** $(q_0, \bar{q}_0)$ via `exponential_solve_within_phase`—which integrates only sedimentation ($S_{\mathrm{in}}, D_{\mathrm{sed}}$) and same-phase cloud-to-precipitation transfers ($q_{\mathrm{lcl}} \to q_{\mathrm{rai}}$, $q_{\mathrm{icl}} \to q_{\mathrm{sno}}$), with zero latent heating and zero vapor exchange—and blends the two non-negative states convexly:
   ```math
   q_{\mathrm{new}} = f_{\mathrm{lim}}\,q_\alpha + (1 - f_{\mathrm{lim}})\,q_0, \qquad
   \bar{q} = f_{\mathrm{lim}}\,\bar{q}_\alpha + (1 - f_{\mathrm{lim}})\,\bar{q}_0.
   ```
   Because $q_0$ has zero phase change, **every** phase-changing transfer (vapor exchange, freezing, melting, cold riming) is scaled uniformly by $f_{\mathrm{lim}}$—even across coupled donor chains—so $\Delta q_{\mathrm{liq}}$ and $\Delta q_{\mathrm{ice}}$ scale by $f_{\mathrm{lim}}$ exactly while warm rain/snow collection and sedimentation continue unthrottled.

---

## 2-moment warm-rain coupled cell solver

!!! warning "Experimental"
    [`MicrophysicsSolvers.WarmRain2M`](@ref) and `coupled_step(Microphysics2Moment(), ...)` currently cover 2-moment warm-rain microphysics ([SeifertBeheng2006](@cite)) only. Their interface and numerics will change without deprecation when extended to coupled P3 ice.

`coupled_step(Microphysics2Moment(), constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt, passes = 1)` advances the four-component state $x = (q_{\mathrm{lcl}}, n_{\mathrm{lcl}}, q_{\mathrm{rai}}, n_{\mathrm{rai}})$ of [`MicrophysicsSolvers.WarmRain2M`](@ref) over $\Delta t$:

- **Residence-mean rate evaluation and optional second pass (`passes`):** On the first pass, the Seifert–Beheng rates (`_warm_rain_rates_2m`: non-equilibrium cloud condensation/evaporation, autoconversion, accretion, cloud and rain self-collection, rain breakup, and rain evaporation) are evaluated at the sedimentation-only residence means $x_{\mathrm{sed}} = x\,\varphi_1(-D_{\mathrm{sed}}\Delta t) + S_{\mathrm{in}}\Delta t\,\varphi_2(-D_{\mathrm{sed}}\Delta t)$. With `passes = 2`, the step is re-integrated from the same initial state $x$ using the full step-mean state $\bar{x}$ of the first pass (capturing within-step changes such as rapid drop-number loss during evaporation).
- **Mass solve:** Cloud liquid and rain masses $(q_{\mathrm{lcl}}, q_{\mathrm{rai}})$ use the exact same joint vapor relaxation (`_joint_vapor_transfers`, with ice channels inactive) and exponential cell solve (`_exponential_cell_solve`) as the 1-moment solver under `constraint`. Because liquid cloud and rain share a single saturation value $q_{\mathrm{sat,liq}}$, the mixed-phase vapor-floor limiter $\alpha_{\mathrm{cap}}$ is unnecessary and `limiters` returns `(; f_lim)`. `rates` returns `(; cond, acnv, accr, evap)` [$\text{kg}\,\text{kg}^{-1}\,\text{s}^{-1}$].
- **Number equations and droplet activation:** Cloud droplet and raindrop specific numbers [$\text{kg}^{-1}$] each satisfy a constant-coefficient linear decay equation over $\Delta t$:
  ```math
  \frac{dn_k}{dt} = S_{n,k} - (D_{\mathrm{sed},n_k} + \lambda_k)\,n_k, \qquad k \in \{\mathrm{lcl}, \mathrm{rai}\},
  ```
  integrated analytically via `exp_phi1_phi2_neg`:
  - For **cloud droplets** ($n_{\mathrm{lcl}}$), $\lambda_{\mathrm{lcl}}$ sums the number sinks from autoconversion, cloud self-collection, and accretion divided by $x_{\mathrm{rate}}.n_{\mathrm{lcl}}$, while $S_{n,\mathrm{lcl}} = S_{\mathrm{in}}.n_{\mathrm{lcl}}$. Because number inflows act as a uniform source over the step, a host model passes its **aerosol/CCN droplet activation rate** [$\text{kg}^{-1}\,\text{s}^{-1}$] by adding it to `S_in.n_lcl`.
  - For **raindrops** ($n_{\mathrm{rai}}$), $\lambda_{\mathrm{rai}}$ combines net self-collection/breakup decay with an evaporation number decay proportional to the **realized** mass evaporation decay ($-\text{rates.evap} / \bar{q}_{\mathrm{rai}}$ times the ratio of relative number-to-mass evaporation rates of the scheme), while $S_{n,\mathrm{rai}}$ combines `S_in.n_rai`, net breakup source, and the autoconversion drop source scaled by the realized mass autoconversion fraction.
  - At the end of the step, both $n_{\mathrm{lcl}}$ and $n_{\mathrm{rai}}$ are relaxed analytically over $\Delta t$ toward the admissible mean-particle-mass bounds $[x_{\min}, x_{\max}]$ at the end-of-step masses $q_{\mathrm{new}}$ ([Horn2012](@cite), `n_target + (n - n_target) exp(-Δt / τ_numadj)`).

---

## Convergence and accuracy benchmarks

### Multi-step trajectory convergence vs. explicit integration

```@example
include("plots/MicrophysicsSolvers_plots.jl")
```

![](microphysics_solvers_convergence.svg)

The figure above integrates a mixed-phase 1-moment box state ($T_0 = T_{\mathrm{freeze}} + 5\text{ K}$, $\rho = 1\text{ kg}\,\text{m}^{-3}$, $q_{\mathrm{lcl},0} = q_{\mathrm{rai},0} = 1\text{ g}\,\text{kg}^{-1}$, $q_{\mathrm{icl},0} = q_{\mathrm{sno},0} = 0.5\text{ g}\,\text{kg}^{-1}$, $q_{\mathrm{vap},0} = 10\text{ g}\,\text{kg}^{-1}$) over $60\text{ s}$ under [`MicrophysicsSolvers.FixedDensityEnergy`](@ref) (with `max_latent_heating_rate = Inf` so both methods solve the same unthrottled ODE):

- **Nonlinear reference (`dt = 0.1 s`):** 600-step explicit integration of the raw instantaneous rates.
- **Explicit Euler (`N = 1` and `N = 10`):** A single $60\text{ s}$ explicit Euler update overshoots cloud depletion and drives species negative; even $N = 10$ explicit steps ($\Delta t = 6\text{ s}$, dash-dotted curve) exhibit severe oscillatory instability in cloud liquid and cloud ice because $\Delta t$ exceeds the cloud relaxation and melting stiffness limit.
- **`coupled_step` (`N = 1, 2, 5, 10`):** A single $60\text{ s}$ call ($N = 1$, $\Delta t = 60\text{ s}$) remains smooth, positive, and physically bounded; $N = 2$ ($\Delta t = 30\text{ s}$) already tracks the nonlinear reference closely across all four species, and increasing $N$ converges monotonically as the donor linearization and thermodynamic state are refreshed more frequently.

!!! details "1-moment cell-step accuracy benchmarks"

    Test cases (`test/microphysics_solvers/cell_step_1m_tests.jl`): 27 cells (seven mixed-phase box states and two states of snow melting $0.5\text{ K}$ above freezing, each without sedimentation, with inflow and fallout of a deep cell, and with fallout of a shallow cell), over intervals of $10\text{ s}$, $60\text{ s}$, and $300\text{ s}$ divided into $n$ steps of `coupled_step`, compared against a 4000-step reference. The error is the largest error across species or outflows normalized by the largest species change or outflow; each cell entry lists `(median, mean, max)` across the 81 cases:

    | $n$ | `FixedDensityEnergy` | `FixedPressureEnthalpy` |
    |:--- |:--- |:--- |
    | 1 | 0.054, 0.101, 0.919 | 0.033, 0.089, 0.855 |
    | 2 | 0.018, 0.033, 0.226 | 0.018, 0.029, 0.171 |
    | 4 | 0.009, 0.016, 0.090 | 0.009, 0.014, 0.090 |

    The largest single-step errors occur when snow melts at $70\%$ relative humidity $0.5\text{ K}$ above freezing over $\Delta t \ge 60\text{ s}$: evaporative cooling takes the reference trajectory below freezing mid-step (switching rain–snow collisions from melting to freezing), whereas one step holds the start-of-step warm/cold gate.

    Across 200 randomized physical cells spanning $\rho \in [0.3, 1.3]\text{ kg}\,\text{m}^{-3}$, $T \in [235, 300]\text{ K}$, $\mathrm{RH} \in [50\%, 110\%]$, species contents $10^{-7}\text{–}10^{-3}\text{ kg}\,\text{kg}^{-1}$, rain/snow sedimentation decays $10^{-4}\text{–}4\times 10^{-2}\text{ s}^{-1}$ (a hundredth of that for cloud species), inflows $10^{-8}\text{–}10^{-6}\text{ kg}\,\text{kg}^{-1}\,\text{s}^{-1}$, and step widths $\Delta t \in [10, 600]\text{ s}$:

    | $n$ | `FixedDensityEnergy` | `FixedPressureEnthalpy` |
    |:--- |:--- |:--- |
    | 1 | 0.144, 0.244, 3.19 | 0.128, 0.244, 3.39 |
    | 2 | 0.045, 0.112, 2.33 | 0.044, 0.112, 2.16 |
    | 4 | 0.019, 0.058, 1.00 | 0.019, 0.055, 0.98 |

    **Steady rain shaft:** Rain falls through a $150\text{ m}$ cell at $10\text{ m}\,\text{s}^{-1}$ ($D_{\mathrm{sed}} = 1/15\text{ s}^{-1}$) in air at $50\%$ relative humidity and $283\text{ K}$, with inflow balancing fallout plus scheme evaporation $E$, tested for $\Delta t \in [1, 600]\text{ s}$ (up to $40$ fall-through times). With $x$ the ratio of $E\,\Delta t$ to the vapor deficit that saturates the cell under evaporative cooling:
    - For light rain ($0.01\text{ g}\,\text{kg}^{-1}$, $x \le 0.08$), `coupled_step` evaporates $E\,\Delta t$ within $4\%$.
    - For heavy rain ($1\text{ g}\,\text{kg}^{-1}$, $x = 1.5$ at $600\text{ s}$), the joint relaxation evaporates $E\,\Delta t\,\varphi_1(-x)$ within $1\%$ ($0.53\,E\,\Delta t$ at $600\text{ s}$), smoothly approaching saturation ($82\%$ RH) without overshooting.

!!! details "2-moment warm-rain cell-step accuracy benchmarks"

    Test cases (`test/microphysics_solvers/cell_step_2m_tests.jl`): 30 warm-rain cells (cloud with/without rain, subsaturated clear air with/without rain, saturated and $2\%$-supersaturated cells, and evaporating cloud/rain mixtures, each without sedimentation and with deep- or shallow-cell rain inflow and fallout) over $30\text{ s}$, $60\text{ s}$, $300\text{ s}$, and $600\text{ s}$ in $n$ steps against a classical fourth-order Runge–Kutta reference ($\Delta t = 0.05\text{ s}$), listing `(median, mean, max)` across the 120 cases:

    | `passes` | $n$ | Quantity | `FixedDensityEnergy` | `FixedPressureEnthalpy` |
    |:--- |:--- |:--- |:--- |:--- |
    | 1 | 1 | masses | 0.014, 0.090, 0.854 | 0.025, 0.093, 0.854 |
    | 1 | 4 | masses | 0.004, 0.035, 0.628 | 0.005, 0.036, 0.628 |
    | 2 | 1 | masses | 0.005, 0.032, 0.676 | 0.007, 0.036, 0.676 |
    | 2 | 4 | masses | 0.0006, 0.005, 0.219 | 0.0009, 0.006, 0.219 |
    | 1 | 1 | numbers | 0.058, 0.234, 1.91 | 0.056, 0.225, 1.79 |
    | 1 | 4 | numbers | 0.016, 0.055, 0.597 | 0.016, 0.054, 0.597 |
    | 2 | 1 | numbers | 0.015, 0.080, 1.57 | 0.015, 0.080, 1.58 |
    | 2 | 4 | numbers | 0.0015, 0.014, 0.254 | 0.0018, 0.014, 0.258 |

    One step with `passes = 2` achieves roughly the accuracy of four single-pass steps in half the runtime, because the second pass evaluates the drop-number-sensitive Seifert–Beheng evaporation and collection rates at the first pass's step-mean masses and numbers.

---

## Scope and other schemes

- **0-moment microphysics ([`Microphysics0M`](@ref)):** Does not carry prognostic condensate tracers; hosts call `Microphysics0M.remove_precipitation` and `Microphysics0M.evaporate_precipitation` directly in their top-down moisture/energy column scan.
- **1-moment mixed-phase microphysics ([`Microphysics1M`](@ref), [`MicrophysicsNonEq`](@ref)):** Fully supported by `coupled_step(Microphysics1Moment(), ...)` across all process option variants in [`Parameters.Microphysics1MOptions`](@ref).
- **2-moment microphysics ([`Microphysics2M`](@ref), [`P3Scheme`](@ref)):** `coupled_step(Microphysics2Moment(), ...)` currently covers Seifert–Beheng warm-rain processes (experimental); P3 ice process rates and lookup tables are provided in [`P3Scheme`](@ref) and not yet coupled into `coupled_step`.
