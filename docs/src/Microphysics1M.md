# Microphysics 1M

The `Microphysics1M.jl` module describes a 1-moment bulk parameterization of
  cloud microphysical processes.
The module is based on the ideas of
  [Kessler1995](@cite),
  [Grabowski1998](@cite)
  and [Kaul2015](@cite).

The cloud microphysics variables are expressed as specific contents:

- `q_tot` - total water specific content,
- `q_vap` - water vapor specific content (i.e., specific humidity),
- `q_lcl` - cloud water specific content,
- `q_icl` - cloud ice specific content,
- `q_rai` - rain specific content,
- `q_sno` - snow specific content.

## Assumed particle size relationships

Particles are assumed to follow power-law relationships involving the mass(radius),
denoted by ``m(r)``, the cross section(radius), denoted by ``a(r)``, and the
terminal velocity(radius), denoted by ``v_\text{term}(r)``, respectively.
See terminal velocity section for more details on the available terminal velocity options.
The coefficients are defined in the
  [ClimaParams.jl](https://github.com/CliMA/ClimaParams.jl) package
  and are shown in the table below.
For rain and ice they correspond to spherical liquid water drops
  and spherical ice particles, respectively.
There is no assumed particle shape for snow, and the relationships are
  empirical.

```math
m(r) = \chi_m \, m_0 \left(\frac{r}{r_0}\right)^{m_e + \Delta_m}
```

```math
a(r) = \chi_a \, a_0 \left(\frac{r}{r_0}\right)^{a_e + \Delta_a}
```

where:

- ``r`` is the particle radius,
- ``r_0`` is the typical particle radius used to nondimensionalize,
- ``m_0, \, m_e, \, a_0, \, a_e`` are the default
   coefficients,
- ``\chi_m``, ``\Delta_m``, ``\chi_a``, ``\Delta_a``
   are the coefficients that can be used during model calibration to expand
   around the default values.
   Without calibration all ``\chi`` parameters are set to 1
   and all ``\Delta`` parameters are set to 0.

The above coefficients, similarly to all other microphysics parameters,
  are not hardcoded in the final microphysics parameterizations.
The goal is to allow easy flexibility when calibrating the scheme.
With that said, the assumption about the shape of the particles is used three
  times when deriving the microphysics formulae:

- The mass transfer equation (\ref{eq:mass_rate}) assumes spherical particles
   for snow autoconversion and rain evaporation. Snow vapor deposition,
   sublimation, and melting scale the spherical rate by the aggregate
   capacitance factor ``2 C / D_{\max}`` [Westbrook2008](@cite).
- The geometric collision kernel used for deriving rain-snow accretion rate
   assumes that both colliding particles are spherical.
   It does not take into account the reduced cross-section of snow particles
   that is used when modeling snow - cloud liquid water
   and snow - cloud ice accretion.
- In the definition of the Reynolds number that is used when computing
   ventilation factors.

|    symbol     |         definition                      | units           | default value                                        | reference |
|---------------|-----------------------------------------|-----------------|------------------------------------------------------|-----------|
|``r_0^{rai}``  | typical rain drop radius                | ``m``           | ``10^{-3}``                                          |           |
|``m_0^{rai}``  | coefficient in ``m(r)`` for rain        | ``kg``          | ``\frac{4}{3} \, \pi \, \rho_\text{water} \, r_0^3`` |           |
|``m_e^{rai}``  | exponent in ``m(r)`` for rain           | -               | ``3``                                                |           |
|``a_0^{rai}``  | coefficient in ``a(r)`` for rain        | ``m^2``         | ``\pi \, r_0^2``                                     |           |
|``a_e^{rai}``  | exponent in ``a(r)`` for rain           | -               | ``2``                                                |           |
|               |                                         |                 |                                                      |           |
|``r_0^{ice}``  | typical ice crystal radius              | ``m``           | ``10^{-5}``                                          |           |
|``m_0^{ice}``  | coefficient in ``m(r)`` for ice         | ``kg``          | ``\frac{4}{3} \, \pi \, \rho_{ice} \, r_0^3``        |           |
|``m_e^{ice}``  | exponent in ``m(r)`` for ice            | -               | ``3``                                                |           |
|               |                                         |                 |                                                      |           |
|``r_0^{sno}``  | typical snow crystal radius             | ``m``           | ``10^{-3}``                                          |           |
|``m_0^{sno}``  | coefficient in ``m(r)`` for snow        | ``kg``          | ``0.1 \,  r_0^2``                                    | eq (6b) [Grabowski1998](@cite) |
|``m_e^{sno}``  | exponent in ``m(r)`` for snow           | -               | ``2``                                                | eq (6b) [Grabowski1998](@cite) |
|``a_0^{sno}``  | coefficient in ``a(r)`` for snow        | ``m^2``         | ``0.3 \pi \, r_0^2``                                 | ``\alpha`` in eq(16b) [Grabowski1998](@cite).|
|``a_e^{sno}``  | exponent in ``a(r)`` for snow           | -               | ``2``                                                |           |

where:

- ``\rho_{water}`` is the density of water,
- ``\rho_{ice}`` is the density of ice.

## Assumed particle size distributions

The particle size distributions are assumed to follow
  Marshall-Palmer distribution
  [Marshall1948](@cite)
  eq. 1:

```math
\begin{equation}
  n(r) = n_{0} \exp\left(- \lambda \, r \right)
\end{equation}
```

where:

- ``n_{0}`` and ``\lambda`` are the Marshall-Palmer distribution parameters.

The ``n_0`` for rain and ice is assumed constant.
The ``n_0`` for snow is defined as

```math
\begin{equation}
  n_0^{sno} = \mu^{sno} \left(\frac{\rho}{\rho_0} q_{sno}\right)^{\nu^{sno}}
\end{equation}
```

where:

- ``\mu^{sno}`` and ``\nu^{sno}`` are the coefficients
- ``\rho_0`` is the typical air density used to nondimensionalize the equation
   and is equal to ``1 \, kg/m^3``

The coefficients are defined in
  [ClimaParams.jl](https://github.com/CliMA/ClimaParams.jl)
package and are shown in the table below.

|    symbol       |         definition                           | units              | default value                             | reference  |
|-----------------|----------------------------------------------|--------------------|-------------------------------------------|------------|
|``n_{0}^{rai}``  | rain drop size distribution parameter        | ``\frac{1}{m^4}``  | ``16 \cdot 10^6``                         | eq (2) [Marshall1948](@cite) |
|``n_{0}^{ice}``  | cloud ice size distribution parameter        | ``\frac{1}{m^4}``  | ``2 \cdot 10^7``                          | bottom of page 4396 [Kaul2015](@cite) |
|``\mu^{sno}``    | snow size distribution parameter coefficient | ``\frac{1}{m^4}``  | ``4.36 \cdot 10^9 \, \rho_0^{\nu^{sno}}`` | eq (A1) [Kaul2015](@cite) |
|``\nu^{sno}``    | snow size distribution parameter exponent    | ``-``              | ``0.63``                                  | eq (A1) [Kaul2015](@cite) |

The ``\lambda`` parameter is defined as

```math
\begin{equation}
\lambda =
  \left(
    \frac{ \Gamma(m_e + \Delta_m + 1) \, \chi_m \, m_0 \, n_0}
         {q \, \rho \, (r_0)^{m_e + \Delta_m}}
  \right)^{\frac{1}{m_e + \Delta_m + 1}}
\end{equation}
```

where:

- ``q`` is rain, snow or ice specific content
- ``\chi_m``, ``m_0``, ``m_e``, ``\Delta_m``, ``r_0``, and ``n_0``
   are the corresponding mass(radius) and size distribution parameters
- ``\Gamma(\cdot)`` is the gamma function

The cloud-ice size distribution is used
  when computing snow autoconversion rate and rain sink due to accretion.
In other derivations cloud ice, similar to cloud liquid water,
  is treated as continuous.

!!! note
     - Do we want to keep the ``n_0`` for rain constant
       and ``n_0`` for snow empirical?

     - Do we want to test different size distributions?

Here we plot the Marshall-Palmer particle size distribution for 4 different values for the rain specific content (q_rai).

```@example
include("plots/MarshallPalmer_distribution.jl")
```

![](MarshallPalmer_distribution.svg)

## Parameterized processes

Parameterized processes include:

- autoconversion of rain and snow,
- accretion,
- evaporation of rain water,
- sublimation, vapor deposition and melting of snow,
- melting of cloud ice,
- sedimentation of rain and snow with mass weighted average terminal velocity
    (within the 1-moment scheme, cloud water and cloud ice are part of the
    working fluid and do not sediment; see the non-equilibrium cloud
    formation scheme for cloud condensate sedimentation).

Parameters used in the parameterization are defined in
  [ClimaParams.jl](https://github.com/CliMA/ClimaParams.jl) package.
They consist of:

|    symbol                  |         definition                                          | units                    | default value          | reference                        |
|----------------------------|-------------------------------------------------------------|--------------------------|------------------------|----------------------------------|
|``\tau_\text{acnv_rain}``   | cloud liquid to rain water autoconversion timescale         | ``s``                    | ``10^3``               | eq (5a) [Grabowski1996](@cite)   |
|``\tau_\text{acnv_snow}``   | cloud ice to snow autoconversion timescale                  | ``s``                    | ``10^2``               |                                  |
|``q_\text{lcl_threshold}``  | cloud liquid to rain water autoconversion threshold         | -                        | ``5 \cdot 10^{-4}``    | eq (5a) [Grabowski1996](@cite)   |
|``q_\text{icl_threshold}``  | cloud ice snow autoconversion threshold                     | -                        | ``1 \cdot 10^{-6}``    |                                  |
|``k``                       | threshold smoothing steepness for autoconversion            | -                        | ``10``                 |                                  |
|``r_{is}``                  | threshold particle radius between ice and snow              | ``m``                    | ``62.5 \cdot 10^{-6}`` | abstract [Harrington1995](@cite) |
|``E_{lr}``                  | collision efficiency between rain drops and cloud droplets  | -                        | ``0.8``                | eq (16a) [Grabowski1998](@cite)  |
|``E_{ls}``                  | collision efficiency between snow and cloud droplets        | -                        | ``0.1``                | Appendix B [Rutledge1983](@cite) |
|``E_{ir}``                  | collision efficiency between rain drops and cloud ice       | -                        | ``1``                  | Appendix B [Rutledge1984](@cite)    |
|``E_{is}``                  | collision efficiency between snow and cloud ice             | -                        | ``0.1``                | bottom page 3649 [Morrison2008](@cite) |
|``E_{rs}``                  | collision efficiency between rain drops and snow            | -                        | ``1``                  | top page 3650 [Morrison2008](@cite)    |
|``a_\text{vent}^{rai}, b_\text{vent}^{rai}``  | rain drop ventilation factor coefficients | -                        | ``1.5 \;``,``\; 0.53`` | chosen such that at ``q_{tot}=15 \, g/kg`` and ``T=288 \, K`` the evap. rate is close to empirical evap. rate in [Grabowski1996](@cite) |
|``a_\text{vent}^{sno}, b_\text{vent}^{sno}``  | snow ventilation factor coefficients      | -                        | ``0.65 \;``,``\; 0.44``| eq (A19) [Kaul2015](@cite)       |
|``K_\text{thermo}``         | thermal conductivity of air                                 | ``\frac{J}{m \; s \; K}``| ``2.4 \cdot 10^{-2}``  |                                  |
|``\nu_\text{air}``          | kinematic viscosity of air                                  | ``\frac{m^2}{s}``        | ``1.6 \cdot 10^{-5}``  |                                  |
|``D_\text{vapor}``          | diffusivity of water vapor                                  | ``\frac{m^2}{s}``        | ``2.26 \cdot 10^{-5}`` |                                  |
|``C / D_{\max}``            | snow aggregate capacitance to maximum-dimension ratio       | -                               | ``0.25``                           | [Westbrook2008](@cite)                                        |
|``D_{v0}, \alpha_{D_v}``    | reference vapor diffusivity and exponent at ``T_0, p_0``    | ``\frac{m^2}{s}``, -            | ``2.11 \cdot 10^{-5}``, ``1.94``   | [HallPruppacher1976](@cite)                                   |
|``\mu_0, S_\mu``            | dry-air viscosity and Sutherland constant at ``T_0``        | ``\text{Pa s}``, ``K``          | ``1.716 \cdot 10^{-5}``, ``110.4`` | [Sutherland1893](@cite), [USStandardAtmosphere1976](@cite)    |
|``K_0, S_K``                | dry-air conductivity and Sutherland constant at ``T_0``     | ``\frac{J}{m \; s \; K}``, ``K``| ``0.0241``, ``194.0``              | [White2006](@cite)                                            |
|``\rho_\text{ref}``         | reference air density for snow ventilation fall speed       | ``\frac{kg}{m^3}``              | ``1.225``                          | [USStandardAtmosphere1976](@cite)                             |

Here ``T_0 = 273.15\,\text{K}`` and ``p_0 = 101325\,\text{Pa}`` (see snow vapor
  deposition and sublimation below).

## Ventilation factor

The ventilation factor parameterizes the increase in the mass and heat exchange
  for falling particles.
Following [SeifertBeheng2006](@cite)
  eq. 24  the ventilation factor is defined as:

```math
\begin{equation}
  F(r) = a_\text{vent} + b_\text{vent}  N_{Sc}^{1/3} N_{Re}(r)^{1/2}
\label{eq:ventil_factor}
\end{equation}
```

where:

- ``a_\text{vent}``, ``b_\text{vent}`` are coefficients,
- ``N_{Sc}`` is the Schmidt number,
- ``N_{Re}`` is the Reynolds number of a falling particle.

The Schmidt number is

```math
N_{Sc} = \frac{\nu_\text{air}}{D_\text{vapor}}
```

where ``\nu_\text{air}`` is the kinematic viscosity of air and
``D_\text{vapor}`` is the diffusivity of water vapor. Rain evaporation uses the
constant reference values in `AirProperties`, whereas snow vapor deposition and
sublimation evaluate ``\nu_\text{air}(T, \rho)`` and ``D_\text{vapor}(T, p)``
locally, and snow melting uses the local dry-air Prandtl number
``N_{Pr} = c_{p,d} \mu_\text{air} / K_\text{thermo}`` as described below.

The Reynolds number of a spherical drop is defined as:

```math
N_{Re} = \frac{2 \, r \, v_\text{term}(r)}{\nu_\text{air}}
```

Applying the terminal velocity(radius) relationship results in

```math
\begin{equation}
F(r) = a_\text{vent} +
       b_\text{vent} \,
       \left(\frac{\nu_\text{air}}{D_\text{vapor}}\right)^{\frac{1}{3}} \,
       \left(\frac{2 \, \chi_v \, v_0}
                  {r_0^{v_e + \Delta_v} \, \nu_\text{air}}\right)^{\frac{1}{2}} \,
       r^{\frac{v_e + \Delta_v + 1}{2}}
\label{eq:vent_factor}
\end{equation}
```

## Terminal velocity

The mass weighted terminal velocity ``v_t`` (following [Ogura1971](@cite)) is:

```math
\begin{equation}
  v_t = \frac{\int_0^\infty n(r) \, m(r) \, v_\text{term}(r) \, dr}
             {\int_0^\infty n(r) \, m(r) \, dr}
\end{equation}
```

See [here](https://clima.github.io/CloudMicrophysics.jl/dev/TerminalVelocity.html)
  for discussion of the different parameterizations of ``v_\text{term}``.
Integrating the 1-moment ``m(r)`` and power-law ``v_\text{term}(r)`` relationships
    over the assumed Marshall-Palmer distribution results in group terminal velocity:

```math
\begin{equation}
  v_t = \chi_v \, v_0 \, \left(\frac{1}{r_0 \, \lambda}\right)^{v_e + \Delta_v}
        \frac{\Gamma(m_e + v_e + \Delta_m + \Delta_v + 1)}
             {\Gamma(m_e + \Delta_m + 1)}
\end{equation}
```

Integrating the Chen et al. [Chen2022](@cite) formulae over the assumed Marshall-Palmer size distribution
  results in the group terminal velocity (eq. 20 in [Chen2022](@cite)):

```math
\begin{equation}
  v_\text{Chen} = \phi_\text{avg}^\kappa \sum_{i=1}^{j} \frac{a_i \lambda_D^{\delta} \Gamma(b_i + \delta)}{(\lambda_D + c_i)^{b_i + \delta} \; \Gamma(\delta)},
\end{equation}
```

where:

- the slope ``\lambda_D = \lambda / 2`` is that of the size distribution as a function
  of the particle diameter ``D = 2r``, the size variable of the [Chen2022](@cite) formulae,
- the exponent ``\delta = 4`` corresponds to an exponential size distribution weighted by ``D^3``.

The weight ``D^3`` gives the mass-weighted mean for rain.
The same weight is used for snow, whose mass scales as ``r^2`` by default.

The sedimentation velocity is ``v_\text{Chen}`` with a smooth upper bound ``v_{max}``:

```math
\begin{equation}
  v_t = \frac{v_\text{Chen}}{\sqrt{1 + (v_\text{Chen} / v_{max})^2}}.
\end{equation}
```

By default, ``v_{max}`` is ``10 \, m/s`` for rain and ``3 \, m/s`` for snow.
For rain, it represents the fall speed of the largest drops that are stable against
  hydrodynamic breakup [Gunn1949](@cite); for snow, it represents the breakup of aggregates.
The velocity ``v_t`` approaches ``v_{max}`` for ``v_\text{Chen} \gg v_{max}``,
  and the bound also lowers smaller velocities:
  with the default parameters and an air density of ``1.2 \, kg/m^3``,
  ``v_t`` is 7% (rain) and 3% (snow) below ``v_\text{Chen}`` for ``q = 0.1 \, g/kg``,
  and 14% (rain) and 4% (snow) below it for ``q = 1 \, g/kg``.

For snow, ``\phi_\text{avg}`` is prescribed (``0.15`` by default).
With the optional oblate or prolate snow shape, it is the ``D^3``-weighted mean aspect ratio
  over the size distribution of particles,
  which is then treated as constant when computing the group terminal velocity.
The aspect ratio is obtained by inverting the assumed mass and area laws for
  the particle thickness at the bulk ice density, as in the P3 scheme.
Because the mass and area laws are independent parameterizations,
  ``\phi_\text{avg}`` is an effective parameter of the [Chen2022](@cite)
  velocity correction rather than a true geometric aspect ratio.

!!! note
    For snow, we only use the B5 coefficients from [Chen2022](@cite).
    We should switch to doing partial integrals and include also the B3 coefficients.

## Rain autoconversion

Rain autoconversion defines the rate of conversion form cloud liquid water
  to rain water due to collisions between cloud droplets.
It is parameterized following
  [Kessler1995](@cite), with the hard threshold replaced by its smooth
  logistic-integral approximation ``f`` described in
  [Smooth transition at thresholds](@ref):

```math
\begin{equation}
  \left. \frac{d \, q_\text{rai}}{dt} \right|_\text{acnv} =
    \frac{f(q_\text{lcl}, q_\text{lcl_threshold}(w), k)}{\tau_\text{acnv_rain}(w)}
    \approx
    \frac{max(0, q_\text{lcl} - q_\text{lcl_threshold}(w))}{\tau_\text{acnv_rain}(w)}
\end{equation}
```

where:

- ``q_\text{lcl}`` - cloud liquid water specific content,
- ``\tau_\text{acnv_rain}(w)`` - timescale,
- ``q_\text{lcl_threshold}(w)`` - autoconversion threshold,
- ``k`` - threshold smoothing steepness,
- ``w`` - vertical velocity of the subdomain in which the parameterization is evaluated.

The timescale and the threshold may each depend on the vertical velocity.
Both transition smoothly between a quiescent (stratiform) regime and a convective
regime as a function of the *ascent* ``w_+ = \max(w, 0)``, with the blending factor

```math
\begin{equation}
  f(w) = \frac{w_+^2}{w_+^2 + w_0^2}
\end{equation}
```
where ``w_0`` is the blending velocity scale. The blending factor equals 0 in
still or descending air, 1/2 at ``w = w_0``, and approaches 1 for ``w \gg w_0``.
The effective timescale and threshold are

```math
\begin{align}
  \tau_\text{acnv_rain}(w) &= \tau_\text{slow} + (\tau_\text{fast} - \tau_\text{slow}) \, f(w) \\
  q_\text{lcl_threshold}(w) &= q_\text{threshold,slow} + (q_\text{threshold,fast} - q_\text{threshold,slow}) \, f(w)
\end{align}
```

The behaviour is selected through the parameter values alone (the option is `Kessler1M`
in all cases):

- ``\tau_\text{fast} = \tau_\text{slow}`` and ``q_\text{threshold,fast} = q_\text{threshold,slow}``
  (the default values) give the classic velocity-independent Kessler scheme,
- ``\tau_\text{fast} \neq \tau_\text{slow}`` gives a velocity-dependent timescale,
- ``q_\text{threshold,fast} \neq q_\text{threshold,slow}`` gives a velocity-dependent threshold,
- setting both pairs apart makes both velocity-dependent.

An alternative rain autoconversion option with a prescribed cloud droplet
  number concentration ``N_c`` is also available
  (`PrescribedNd`, following Azimi et al. (2023)):

```math
\begin{equation}
  \left. \frac{d \, q_\text{rai}}{dt} \right|_\text{acnv} =
    \frac{max(0, q_\text{lcl})}{\tau_\text{acnv_rain} \, (N_c / 10^8)^{\alpha}}
\end{equation}
```

!!! note
    This is the simplest possible autoconversion parameterization.
    See for example [Wood2005](@cite) Table 1 for other simple choices.

The [KhairoutdinovKogan2000](@cite) autoconversion, in the form tabulated in
  [Wood2005](@cite) Table 1 and shared with the 2-moment scheme, is also available as a
  1-moment option (`KK2000Autoconversion`), with the cloud droplet number concentration
  ``N_c`` (in m``^{-3}``) prescribed (ClimaParams `prescribed_cloud_droplet_number_concentration`):

```math
\begin{equation}
  \left. \frac{d \, q_\text{rai}}{dt} \right|_\text{acnv} =
    A \; \max(0, q_\text{lcl})^a
    \left( \frac{N_c}{N_\text{ref}} \right)^b
    \left( \frac{\rho}{\rho_\text{ref}} \right)^c
\end{equation}
```

The coefficient ``A`` [s``^{-1}``], the exponents ``a``, ``b`` and ``c``, and the reference
  values ``N_\text{ref}`` and ``\rho_\text{ref}`` that make the fractional powers dimensionless
  are those of the 2-moment scheme (see [2-moment microphysics](Microphysics2M.md) for their
  default values). Since ``N_c`` is fixed, the factor ``A (N_c / N_\text{ref})^b`` is evaluated
  once when the parameters are constructed.

## Snow autoconversion

Snow autoconversion defines the rate of conversion form cloud ice to snow due
  the growth of cloud ice by water vapor deposition.
It is defined as the change of mass of cloud ice for cloud ice particles
  larger than threshold ``r_{is}``.
See [Harrington1995](@cite)
  for derivation.

```math
\begin{equation}
  \left. \frac{d \, q_{sno}}{dt} \right|_\text{acnv} =
  \frac{1}{\rho} \frac{d}{dt}
    \left( \int_{r_{is}}^{\infty} m(r) n(r) dr \right) =
    \left. \frac{1}{\rho} \frac{dr}{dt} \right|_{r=r_{is}} m(r_{is}) n(r_{is})
    + \frac{1}{\rho} \int_{r_{is}}^{\infty} \frac{dm}{dt} n(r) dr
\end{equation}
```

The ``\frac{dm}{dt}`` is obtained by solving the water vapor diffusion equation
  in spherical coordinates and linking the changes in temperature at the drop
  surface to the changes in saturated vapor pressure via the Clausius-Clapeyron
  equation, following
  [Mason2010](@cite).

For the simplest case of spherical particles and not taking into account
  ventilation effects:

```math
\begin{equation}
\frac{dm}{dt} = 4 \pi \, r \, (S - 1) \, G(T)
\label{eq:mass_rate}
\end{equation}
```

where:

- ``S(q_{vap}, q_{vap}^{sat}) = \frac{q_{vap}}{q_{vap}^{sat}}`` is saturation,
- ``q_{vap}^{sat}``
     is the saturation vapor specific humidity (over ice in this case),
- ``G(T) = \left(\frac{L_s}{KT} \left(\frac{L_s}{R_v T} - 1 \right) + \frac{R_v T}{p_\text{vap}^\text{sat} D} \right)^{-1}``
     combines the effects of thermal conductivity and water diffusivity.
- ``L_s`` is the latent heat of sublimation,
- ``K_\text{thermo}`` is the thermal conductivity of air,
- ``R_v`` is the gas constant of water vapor,
- ``D_\text{vapor}`` is the diffusivity of water vapor

Using eq. (\ref{eq:mass_rate}) and the assumed ``m(r)`` relationship we obtain

```math
\begin{equation}
\frac{dr}{dt} = \frac{4 \pi \, (S - 1)}{\chi_m \, (m_e + \Delta_m)}
  \, \left( \frac{r_0}{r} \right)^{m_e + \Delta_m}
  \, \frac{G(T) \, r^2}{m_0}
\label{eq:r_rate}
\end{equation}
```

Finally the snow autoconversion rate is computed as

```math
\begin{equation}
  \left. \frac{d \, q_{sno}}{dt} \right|_\text{acnv} =
   \frac{1}{\rho} 4 \pi \, (S-1) \, G(T) \,
   n_0^{ice} \, \exp(-\lambda_\text{ice} r_{is})
   \left( \frac{r_{is}^2}{m_e^\text{ice} + \Delta_m^\text{ice}} +
   \frac{r_{is} \lambda_\text{ice} +1}{\lambda_\text{ice}^2} \right)
\end{equation}
```

!!! note
    We should include ventilation effects.

    For non-spherical particles the mass rate of growth
    should be multiplied by a function depending on the particle aspect ratio.
    For functions proposed for different crystal habitats see
    [Harrington1995](@cite) Appendix B.

The deposition-driven autoconversion rate is applied only when cloud ice
  is present, the air is supersaturated over ice (``S > 1``), and the
  temperature is below freezing; otherwise the rate is zero.

We also have a simplified version of snow autoconversion rate,
  to be used in modeling configurations that
  don't allow supersaturation to be present in the computational domain.
It is formulated similarly to the rain autoconversion,
  again using the smooth logistic-integral approximation ``f`` of the
  hard threshold (see [Smooth transition at thresholds](@ref)):

```math
\begin{equation}
  \left. \frac{d \, q_{sno}}{dt} \right|_\text{acnv} =
    \frac{f(q_\text{icl}, q_\text{icl_threshold}, k)}{\tau_\text{acnv_snow}}
    \approx
    \frac{max(0, q_{icl} - q_\text{icl_threshold})}{\tau_\text{acnv_snow}}
\end{equation}
```

where:

- ``q_{icl}`` - cloud ice specific content,
- ``\tau_\text{acnv_snow}`` - timescale,
- ``q_\text{icl_threshold}`` - autoconversion threshold,
- ``k`` - threshold smoothing steepness.

## Accretion

Accretion defines the rates of conversion between different categories due to
  collisions between particles.

For the case of collisions between cloud water (liquid water or ice)
  and precipitation (rain or snow) the sink of cloud water is defined as:

```math
\begin{equation}
\left. \frac{d \, q_c}{dt} \right|_\text{accr} =
  - \int_0^\infty n_p(r) \, a^p(r) \, v_\text{term}(r) \, E_{cp} \, q_{c} \, dr
\end{equation}
```

where:

- ``c`` subscript indicates cloud water category (cloud liquid water or ice)
- ``p`` subscript indicates precipitation category (rain or snow)
- ``E_{cp}`` is the collision efficiency.

Integrating over the distribution yields:

```math
\begin{equation}
\left. \frac{d \, q_c}{dt} \right|_\text{accr} =
  - n_{0}^p \, \Pi_{a, v}^p \, q_c \, E_{cp} \,
    \Gamma(\Sigma_{a, v}^p + 1) \,
    \frac{1}{\lambda^p} \,
    \left( \frac{1}{r_0^p \lambda^p}
    \right)^{\Sigma_{a, v}^p}
\label{eq:accrfin}
\end{equation}
```

where:

- ``\Pi_{a, v}^p = a_0^p \, v_0^p \, \chi_a^p \, \chi_v^p``
- ``\Sigma_{a, v}^p = a_e^p + v_e^p + \Delta_a^p + \Delta_v^p``

For the case of cloud liquid water and rain and cloud ice and snow collisions,
  the sink of cloud water becomes simply the source for precipitation.
For cloud liquid water and rain, the [KhairoutdinovKogan2000](@cite) accretion rate
  in the form tabulated in [Wood2005](@cite) Table 1, shared with the 2-moment scheme,
  can be used instead of eq. (\ref{eq:accrfin}) (option `KK2000Accretion`):

```math
\begin{equation}
  \left. \frac{d \, q_\text{rai}}{dt} \right|_\text{accr} =
    A \; \left( \max(0, q_\text{lcl}) \, \max(0, q_\text{rai}) \right)^a
    \left( \frac{\rho}{\rho_\text{ref}} \right)^b
\end{equation}
```

with the coefficient ``A`` [s``^{-1}``], the exponents ``a`` and ``b``, and the reference
  density ``\rho_\text{ref}`` of the 2-moment scheme.
For the case of cloud liquid water and snow collisions
  for temperatures below freezing, the sink of cloud liquid water is
  a source for snow.
For temperatures above freezing, the accreted cloud droplets
  along with some melted snow are converted to rain.
In this case eq. (\ref{eq:accrfin}) describes the sink of cloud liquid water.
The sink of snow is proportional to the sink of cloud liquid water with
  the coefficient ``\frac{c_{vl}}{L_f}(T - T_\text{freeze})``,
  where ``c_{vl}`` is the isochoric specific heat of liquid water,
 ``L_f`` is the latent heat of freezing,
  and ``T_\text{freeze}`` is the freezing temperature.

In collisions between cloud ice and rain, the collected cloud ice forms snow below freezing
  and melts into rain at and above freezing.
The sink of cloud ice is defined by eq. (\ref{eq:accrfin}).
Below freezing, the collected rain freezes into snow, except for the liquid fraction ``f_\text{liq}`` defined below;
  the collected-rain rate is defined as:

```math
\begin{equation}
\left. \frac{d \, q_{rai}}{dt} \right|_\text{accr_ri} =
  - \int_0^\infty \int_0^\infty
  \frac{1}{\rho} \, E_{ir} \, n_i(r_i) \, n_r(r_r) \, a_r(r_r) \, m_r(r_r)
  \, v_\text{term}(r_r) \, d r_i d r_r
\label{eq:accr_ir}
\end{equation}
```

where:

- ``E_{ir}`` is the collision efficiency between rain and cloud ice
- ``n_i`` and ``n_r`` are the cloud ice and rain size distributions
- ``m_r``, ``a_r`` and ``v_\text{term}`` are the mass(radius),
     cross section(radius) and terminal velocity(radius) relations for rain
- ``r_i`` and ``r_r`` mark integration over cloud ice and rain size
     distributions

Integrating eq.(\ref{eq:accr_ir}) yields:

```math
\begin{equation}
\left. \frac{d \, q_{rai}}{dt} \right|_\text{accr_ri} =
  - \frac{1}{\rho} \, E_{ir} \, n_0^{rai} \, n_0^{ice} \,
  \Pi_{m, a, v}^{rai}
  \Gamma(\Sigma_{m, a, v}^{rai} + 1) \,
  \frac{1}{\lambda^{ice} \, \lambda^{rai}} \,
  \left( \frac{1}{r_0^{rai} \, \lambda^{rai}}
  \right)^{\Sigma_{m, a, v}^{rai}}
\end{equation}
```

where:

- ``\Pi_{m, a, v}^{rai} =  m_0^{rai} \, a_0^{rai} \, v_0^{rai} \, \chi_m^{rai} \, \chi_a^{rai} \, \chi_v^{rai}``
- ``\Sigma_{m, a, v}^{rai} = m_e^{rai} + a_e^{rai} + v_e^{rai} + \Delta_m^{rai} + \Delta_a^{rai} + \Delta_v^{rai}``

For collisions between rain and snow, the rate at which species ``i`` collects species ``j`` is:

```math
\begin{equation}
\left. \frac{d \, q_i}{dt} \right|_\text{accr} =
    \int_0^\infty \int_0^\infty \frac{1}{\rho}
    n_i(r_i) \, n_j(r_j) \, a(r_i, r_j) \, m_j(r_j) \, E_{ij} \,
    \left|v_\text{term}(r_i) - v_\text{term}(r_j)\right| \, dr_i dr_j
\label{eq:accr_sr1}
\end{equation}
```

where

- ``i`` stands for snow and ``j`` stands for rain for the rain collected by snow (``S_\text{rai,sno}``)
- ``a(r_i, r_j)`` is the crossection of the two colliding particles

There are two additional assumptions that we make to integrate
  eq.(\ref{eq:accr_sr1}):

- We approximate the terminal velocity difference for each particle pair with
  a velocity dispersion correction that accounts for the distribution of fall velocities:

  ```math
  \Delta v_{eff} = \sqrt{(v_{ti} - v_{tj})^2 + c_\text{disp} (v_{ti}^2 + v_{tj}^2)}
  ```

  where ``v_{ti}`` and ``v_{tj}`` are the mass-weighted mean terminal velocities,
  and ``c_\text{disp}`` is the velocity dispersion coefficient (default 0.2).
  This formulation assumes that fall velocity standard deviations are proportional
  to the mean fall velocities.
  The effective velocity difference ``\Delta v_{eff}`` is then moved outside of the integral.
  See the discussion in [Ikawa and Saito (1991)](https://www.mri-jma.go.jp/Publish/Technical/DATA/VOL_28/28_005.pdf)[^1]
  on page 88.

- We assume that ``a(r_i, r_j) = \pi (r_i + r_j)^2``.
  This corresponds to a geometric formulation of the collision kernel,
  aka cylindrical formulation, see
  [Wang2006](@cite)
  for discussion.

[^1]: [Ikawa and Saito (1991)](https://www.mri-jma.go.jp/Publish/Technical/DATA/VOL_28/28_005.pdf)
       is section B of a [full technical report](https://www.mri-jma.go.jp/Publish/Technical/DATA/VOL_28/28_en.html)
       called "Description of a Nonhydrostatic Model Developed at the Forecast Research Department of the MRI".

The eq.(\ref{eq:accr_sr1}) can then be integrated as:

```math
\begin{align}
\left. \frac{d \, q_i}{dt} \right|_{accr} & =
    \frac{1}{\rho} \, \pi \, n_0^{i} \, n_0^{j} \,
    m_0^j \, \chi_m^j \, \left(\frac{1}{r_0^j}\right)^{m_e^j + \Delta_m^j}
    \, E_{ij} \Delta v_{eff}
    \int_0^\infty \int_0^\infty
    (r_i + r_j)^2
    r_{j}^{m_e^j + \Delta_m^j} \,
    \exp(- \lambda_j r_j) \,
    \exp(- \lambda_i r_i) \,
    dr_i dr_j \\
    & =
    \frac{1}{\rho} \, \pi \, n_0^{i} \, n_0^{j} \, m_0^j \, \chi_m^j \,
    E_{ij} \Delta v_{eff} \,
    \left( \frac{1}{r_0^j} \right)^{m_e^j + \Delta_m^j}
    \left(
        \frac{2 \Gamma(m_e^j + \Delta_m^j + 1)}{\lambda_i^3 \lambda_j^{m_e^j + \Delta_m^j + 1}}
        + \frac{2 \Gamma(m_e^j + \Delta_m^j + 2)}{ \lambda_i^2 \lambda_j^{m_e^j + \Delta_m^j + 2}}
        + \frac{\Gamma(m_e^j + \Delta_m^j + 3)}{\lambda_i \lambda_j^{m_e^j + \Delta_m^j + 3}}
    \right)
\end{align}
```

!!! note
    The two assumptions used to integrate the snow-rain accretion rate could be revisited:

    The velocity dispersion correction (with coefficient ``c_{disp}``) provides a simple
    approximation for the distribution of fall velocities. More sophisticated treatments
    could account for the full velocity distribution. The discussion on page 88 in
    [Ikawa and Saito (1991)](https://www.mri-jma.go.jp/Publish/Technical/DATA/VOL_28/28_005.pdf)
    suggests alternative approximations. See also [Mizuno1990](@citet).

    The ``(r_i + r_j)^2`` assumption for the crossection is inconsistent
    with the snow crossection used when modelling collisions with cloud water
    and cloud ice.

Similarly to cloud liquid and snow collisions, there is a thermal melting term
   when snow collides with rain at temperatures warmer than freezing,
   proportional to ``\frac{c_{vl}}{L_f}(T - T_\text{freeze})`` times the collected-rain rate.

In `MicrophysicsSolvers`, ice and snow melt in rain collisions only at and above freezing:
  the collected cloud ice melts into rain, and snow melts only by the heat of the collected rain.
Below freezing, all collected cloud ice forms snow, while the rain collected by cloud ice or snow
  freezes into snow at a rate limited by conductive removal of latent heat, approximated by the
  frozen fraction ``1 - f_\text{liq}(T)``, where the liquid fraction of the collected rain is

```math
\begin{equation}
  f_\text{liq}(T) =
  \begin{cases}
    1 & T \geq T_\text{freeze}, \\
    0 & T < T_\text{freeze}, \; T \leq T_\text{snow}, \\
    \dfrac{T - T_\text{snow}}{T_\text{freeze} - T_\text{snow}} & T_\text{snow} < T < T_\text{freeze}.
  \end{cases}
\end{equation}
```

``T_\text{snow}`` is the parameter `temperature_rain_collision_snow`.
With ``T_\text{snow}`` at or above freezing, all collected rain freezes below freezing;
  a lower ``T_\text{snow}`` ramps the freezing of collected rain linearly to zero at freezing.

## Rain evaporation and snow sublimation

We start from a similar equation as when computing snow autoconversion rate
but integrate it from ``0`` to ``\infty``.

```math
\begin{equation}
  \left. \frac{dq}{dt} \right|_\text{evap_subl} =
    \frac{1}{\rho} \int_{0}^{\infty} \frac{dm(r)}{dt} n(r) dr
\end{equation}
```

In contrast to eq.(\ref{eq:mass_rate}), now we are taking into account
  ventilation effects:

```math
\begin{equation}
  \frac{dm}{dt} = 4 \pi \, r \, (S - 1) \, G(T) \, F(r)
\label{eq:mass_rate2}
\end{equation}
```

where:

- ``F(r)`` is the rain drop ventilation factor
   defined in (\ref{eq:ventil_factor})
- saturation S is computed over water or ice

For snow, both deposition (``S > 1``) and sublimation (``S < 1``) are
  allowed by default, except that deposition is suppressed above freezing,
  where ice does not grow by vapor deposition.
A `SublimationOnly` option
  clamps the rate to be non-positive (sublimation only) at all temperatures.
A `DepositionWithoutCloudCondensate` option suppresses
  deposition where cloud liquid or cloud ice is present,
  while keeping the sublimation unchanged.

The final integral is:

```math
\begin{align}
\left. \frac{dq}{dt} \right|_\text{evap_subl} & =
    \frac{4 \pi n_0}{\rho} (S - 1) G(T)
    \int_0^\infty
    \left(
       a_\text{vent} +
       b_\text{vent} \,
         \left(\frac{\nu_\text{air}}{D_\text{vapor}} \right)^{\frac{1}{3}} \,
         \left(\frac{r}{r_0} \right)^{\frac{v_e + \Delta_v}{2}} \,
         \left(\frac{2 \, \chi_v \, v_0 \, r}{\nu_\text{air}} \right)^{\frac{1}{2}}
    \right)
    r \, \exp(-\lambda r) dr \\
    & =
    \frac{4 \pi n_0}{\rho} (S - 1) G(T) \lambda^{-2}
    \left(
       a_\text{vent} +
       b_\text{vent} \,
         \left(\frac{\nu_\text{air}}{D_\text{vapor}} \right)^{\frac{1}{3}} \,
         \left(\frac{1}{r_0 \, \lambda} \right)^{\frac{v_e + \Delta_v}{2}} \,
         \left(\frac{2 \, \chi_v \, v_0}{\nu_\text{air} \, \lambda} \right)^{\frac{1}{2}} \,
         \Gamma\left( \frac{v_e + \Delta_v + 5}{2} \right)
    \right)
\end{align}
```

For rain, we consider only evaporation (``S - 1 < 0``) and evaluate the
  shared constant `AirProperties` values (``K_\text{thermo}``,
  ``D_\text{vapor}``, ``\nu_\text{air}``) with spherical capacitance.

For snow, we consider both vapor deposition (``S - 1 > 0``) and sublimation
  (``S - 1 < 0``) symmetrically, replacing the spherical radius ``r`` in the
  diffusive prefactor with the aggregate electrostatic capacitance
  ``C = (C / D_{\max}) D_{\max} = (2 C / D_{\max}) r``
  (`cap_ratio = 0.25`, giving ``2 C / D_{\max} = 0.5``; a sphere has
  `cap_ratio = 0.5`) [Westbrook2008](@cite). Because snow exchange spans both
  the warm boundary layer and the cold, low-pressure upper troposphere, it
  evaluates local dry-air transport properties using the dry-air ideal-gas
  approximation to total pressure, ``p = \rho R_d T``, with
  ``T_0 = 273.15\,\text{K}`` and ``p_0 = 101325\,\text{Pa}`` (read from
  `mean_sea_level_pressure`; pair any override with ``D_{v0}``):

```math
\begin{align}
  D_\text{vapor}(T, p) &= D_{v0} \left(\frac{T}{T_0}\right)^{\alpha_{D_v}}
    \frac{p_0}{p}, \\
  \mu_\text{air}(T) &= \mu_0 \left(\frac{T}{T_0}\right)^{3/2}
    \frac{T_0 + S_\mu}{T + S_\mu}, \qquad
    \nu_\text{air} = \frac{\mu_\text{air}}{\rho}, \\
  K_\text{thermo}(T) &= K_0 \left(\frac{T}{T_0}\right)^{3/2}
    \frac{T_0 + S_K}{T + S_K}, \qquad
    v_{0,\text{eff}} = v_0 \left(\frac{\rho_\text{ref}}{\rho}\right)^{1/2}.
\end{align}
```

The vapor diffusivity follows [HallPruppacher1976](@cite), dynamic viscosity
  and thermal conductivity follow Sutherland's law
  [Sutherland1893](@cite), [USStandardAtmosphere1976](@cite), and
  [White2006](@cite). The bulk snow ventilation fall speed ``v_0`` is scaled by
  ``(\rho_\text{ref} / \rho)^{1/2}`` inside the snow vapor-exchange and melting
  kernels only, keeping the shared constant `AirProperties` struct and accretion
  separate. Density and temperature inputs are floored at `Utilities.ϵ_numerics`
  before division and square root inside `air_transport_properties` and ``G``.

!!! note "Scope"
    Rain evaporation, cloud-ice autoconversion with supersaturation, and
    cloud-ice melt use the constant reference transport properties in
    `AirProperties` and spherical capacitance. Both snow vapor exchange and snow
    melting share the aggregate capacitance ``2 C / D_{\max}``, local dry-air
    transport properties, density-scaled ventilation fall speed
    ``v_{0,\text{eff}}``, and ventilation coefficients
    ``(a_\text{vent}^{sno}, b_\text{vent}^{sno})``.

## Snow melt

If snow occurs in temperatures above freezing it is melting into rain.
The sink for snow is parameterized again as

```math
\begin{equation}
  \left. \frac{dq}{dt} \right|_\text{melt} =
    \frac{1}{\rho} \int_{0}^{\infty} \frac{dm(r)}{dt} n(r) dr
  \label{eq:snow_melt}
\end{equation}
```

For snow melt

```math
\begin{equation}
  \frac{dm(r)}{dt} = 4 \pi \left(\frac{2 C}{D_{\max}}\right) r \,
    \frac{K_\text{thermo}}{L_f} (T - T_\text{freeze}) \, F_h(r)
\end{equation}
```

where ``L_f`` is the latent heat of freezing and ``F_h(r)`` is the thermal
ventilation factor obtained by replacing the Schmidt number in
(\ref{eq:ventil_factor}) with the local dry-air Prandtl number
``N_{Pr} = c_{p,d} \mu_\text{air} / K_\text{thermo}``, using the same local
``(K_\text{thermo}, \mu_\text{air}, \nu_\text{air})`` and ``v_{0,\text{eff}}``
as snow vapor exchange.

If ``T > T_\text{freeze}``, we integrate (\ref{eq:snow_melt}) from ``0`` to ``\infty`` and find:

```math
\begin{equation}
\left. \frac{dq}{dt} \right|_\text{melt} =
    \left(\frac{2 C}{D_{\max}}\right)
    \frac{4 \pi \, n_0 \, K_\text{thermo}}{\rho \, L_f} (T - T_\text{freeze}) \lambda^{-2}
    \left(
       a_\text{vent} +
       b_\text{vent} \,
         \left( \frac{c_{p,d} \, \mu_\text{air}}{K_\text{thermo}} \right)^{\frac{1}{3}} \,
         \left( \frac{1}{r_0 \, \lambda} \right)^{\frac{v_e + \Delta_v}{2}} \,
         \left( \frac{2 \, \chi_v \, v_{0,\text{eff}}}{\nu_\text{air} \, \lambda} \right)^{\frac{1}{2}} \,
         \Gamma \left( \frac{v_e + \Delta_v + 5}{2} \right)
    \right)
\end{equation}
```
## Cloud liquid freezing

Cloud liquid droplets can freeze to cloud ice through
homogeneous or heterogeneous (involving aerosol particles) pathways.

### Homogeneous freezing (``T < T_{hom}``)

Below the homogeneous nucleation temperature (``T_{hom} \approx 233\,\text{K}``),
all remaining cloud liquid freezes rapidly on a short relaxation timescale
``\tau_{hom}``:

```math
\begin{equation}
  \left. \frac{dq_{lcl}}{dt} \right|_\text{hom} = -\frac{q_{lcl}}{\tau_{hom}}
\end{equation}
```
### Heterogeneous (immersion) freezing (``T < T_{freeze}``)

Below the freezing temperature, cloud droplets freeze via
[Bigg1953](@cite) immersion freezing kinetics following the
[Reisner1998](@cite) eq. A22 parameterization.
The freezing rate depends on droplet volume and supercooling:

```math
\begin{equation}
  \left. \frac{dq_{lcl}}{dt} \right|_\text{het} =
    -B \left[\exp\!\bigl(A\,(T_\text{freeze} - T)\bigr) - 1\right]
    \cdot V_\text{drop} \cdot q_{lcl}
\end{equation}
```

where the free parameters are:
- ``A = 0.66\,\text{K}^{-1}`` (`Reisner_et_al_A_parameter`)
- ``B = 100\,\text{m}^{-3}\,\text{s}^{-1}`` (`Reisner_et_al_B_parameter`)

Since the 1-moment scheme does not track droplet number, a prescribed cloud
droplet number concentration ``N_0`` defines the mean droplet volume:

```math
\begin{equation}
  V_\text{drop} = \frac{q_{lcl} \, \rho}{\rho_w \, N_0}
\end{equation}
```

## Derivative of the tendency

For implicit time integration, the process rates are linearized with respect
  to the water categories using a donor-based approximation
  ``\partial S / \partial q \approx S / q``,
  where ``S`` is the tendency and ``q`` is the specific content of the
  category the process depletes.
This linearization is implemented in the bulk tendencies module;
  see the Bulk tendencies documentation page for details.

## Example figures

```@example
include("plots/Microphysics1M_plots.jl")
```

![](autoconversion_rate.svg)
![](velocity_dependent_autoconversion.svg)
![](accretion_rate.svg)
![](accretion_rain_sink_rate.svg)
![](accretion_snow_rain_below_freeze.svg)
![](accretion_snow_rain_above_freeze.svg)
![](rain_evaporation_rate.svg)
![](snow_sublimation_deposition_rate.svg)
![](snow_melt_rate.svg)
![](het_freezing_rate.svg)
![](het_freezing_rate_vs_T.svg)
