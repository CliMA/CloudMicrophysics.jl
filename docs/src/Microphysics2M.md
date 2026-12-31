# Microphysics 2M

The `Microphysics2M.jl` module provides 2-moment warm rain bulk parameterization of cloud microphysical processes
including autoconversion, accretion, cloud droplets and raindrops self-collection, raindrops breakup and rain evaporation.
Autoconversion defines the rate of transfer from cloud liquid water to rain water due to collisions between cloud droplets.
Accretion defines the rate of transfer from cloud liquid water to rain water due to collisions
between cloud droplets and rain drops.
Cloud self-collection defines the rate of change of cloud droplets number density due to collisions between cloud droplets,
and similarly, rain self-collection defines the rate of change of raindrops number density due to collisions
between raindrops.
Rain drops breakup defines the rate of new raindrops production due to the disintegration of larger raindrops.
Rain evaporation describes the rate of the transformation of rainwater to water vapor.
The function [`TerminalVelocities.terminal_velocity`](@ref CloudMicrophysics.TerminalVelocities.terminal_velocity)
computes the mean terminal velocities of the cloud droplets and the raindrops.
Specifically, `Microphysics2M.jl` implements:
 - the double-moment [SeifertBeheng2006](@cite) parameterization,
   which includes autoconversion, accretion, cloud and rain self-collection rates, breakup and evaporation;
 - and other double-moment autoconversion and accretions schemes from [Wood2005](@cite) based on the works of [KhairoutdinovKogan2000](@cite), [Beheng1994](@cite), [TripoliCotton1980](@cite) and [LiuDaum2004](@cite).

The microphysics variables are expressed as specific contents [kg substance / kg air] and number densities [1 / m$^3$ air]:
  - `q_lcl` - cloud water specific content,
  - `q_rai` - rain specific content,
  - `N_lcl` - cloud droplets number density,
  - `N_rai` - raindrops number density.

The subscripts ``c`` and ``r`` have the same meaning as ``lcl`` and ``rai``.

The superscript of a rate names the process.
For example, ``∂_t q_{rai}^\text{accretion}`` is the rate of change of the rain specific content by accretion.

The default values of free parameters are defined in
  [ClimaParams](https://github.com/CliMA/ClimaParams.jl)
  and can be overwritten using the `toml` files.

## The Seifert and Beheng (2006) parameterization

The [SeifertBeheng2006](@cite) parameterization provides process rates for autoconversion, accretion, self-collection of cloud droplets and raindrops, raindrops breakup, raindrops mean fall speed, and rain evaporation. This parameterization is directly derived from the stochastic collection equation (SCE) with a piecewise polynomial collision kernel.
It assumes
- a generalized gamma distribution for cloud droplets
- an exponential distribution for raindrops

The piece-wise polynomial collection kernel, used for the derivation of the parameterization, is given by:
```math
\begin{align}
    K(m_1, m_2) =
    \begin{cases}
    k_{cc}(m_1^2 + m_2^2), \quad & m_1 \wedge m_2 < m^*,\\
    k_{cr}(m_1 + m_2), \quad & m_1 \oplus m_2 \geq m^*,\\
    k_{rr}(m_1 + m_2)\exp[-\kappa_{rr} (m_1^{1/3} + m_2^{1/3})], \quad & m_1 \wedge m_2 \geq m^*,
    \end{cases}
\end{align}
```
where ``m_1`` [kg] and ``m_2`` [kg] are the masses of two drops
and ``m^*`` [kg] is the mass threshold chosen to separate the cloud and rain portions of the mass distribution.
``K`` has units of m$^3$ s$^{-1}$, and the constants are:

|   symbol      | default value                                  |
|---------------|------------------------------------------------|
|``k_{cc}``     | ``4.44 × 10^9`` m$^3$ kg$^{-2}$ s$^{-1}$       |
|``k_{cr}``     | ``5.25`` m$^3$ kg$^{-1}$ s$^{-1}$              |
|``k_{rr}``     | ``7.12`` m$^3$ kg$^{-1}$ s$^{-1}$              |
|``κ_{rr}``     | ``60.7`` kg$^{-1/3}$                           |
|``m^*``        | ``2.6 × 10^{-10}`` kg                          |

A drop of the diameter ``D`` has the mass ``m = \frac{π}{6} ρ_w D^3``, with the density ``ρ_w`` of liquid water.
The default value of ``m^*`` therefore corresponds to a diameter of about 80 μm.

!!! note
    The original [SeifertBeheng2006](@cite) paper uses ``m^* = 6.54\times 10^{-11}`` kg,
    a diameter of about 50 μm.
    This value is provided in the `SB2006_paper.toml` override file,
    which the tests that compare against the paper use.

### Assumed size distributions

The size distribution ``N'(D)`` [1/m⁴] is the number of drops per volume of air and per interval of the diameter ``D`` [m].
For the cloud droplets and the raindrops, it is a generalized gamma distribution,
```math
\begin{align}
    N'(D) = N \, \frac{γ \, λ}{Γ\left(\frac{μ + 1}{γ}\right)} \, (λ D)^{μ} \exp\left(-(λ D)^{γ}\right),
\end{align}
```
with the gamma function ``Γ``, the number ``N`` [1/m³] of the drops and three parameters:
- the power exponent ``μ`` sets the number of small drops,
- the tail exponent ``γ`` sets how fast the number of large drops decreases,
- the slope ``λ`` [1/m] sets the diameter where this decrease starts.

The symbols ``μ`` and ``γ`` are those of [PettyHuang2011](@cite).
Both exponents are constants of a category of drops:

| Category       | ``μ`` | ``γ`` | Distribution      |
|:---------------|:------|:------|:------------------|
| cloud droplets | ``5`` | ``3`` | generalized gamma |
| raindrops      | ``0`` | ``1`` | exponential       |

!!! note "Exponents of Seifert and Beheng (2006)"
    [SeifertBeheng2006](@cite) write the distribution of the cloud droplets per interval of the drop mass ``m``.
    It is proportional to ``m^{ν_c} \exp(-B_c \, m^{μ_c})`` (their Eq. 79),
    with a coefficient ``B_c`` that follows from the mean mass.
    Their symbols are ``x`` for the drop mass and ``λ`` for ``B_c``.
    The same distribution per interval of the diameter has the exponents ``μ = 3 ν_c + 2`` and ``γ = 3 μ_c``.
    The default values in `ClimaParams`, ``ν_c = 1`` and ``μ_c = 1``, give the exponents of the cloud droplets in the table.

The slope follows from the mean mass of the drops, ``\overline{m} = L / N`` [kg],
with the mass ``L`` [kg/m³] of the drops per volume of air:
```math
\begin{align}
    λ = \left(\frac{π ρ_w}{6 \, \overline{m}} \; \frac{Γ\left(\frac{μ + 4}{γ}\right)}{Γ\left(\frac{μ + 1}{γ}\right)}\right)^{1/3}.
\end{align}
```
The inverse of the slope of the raindrops is their mean diameter ``\overline{D}_r``, so that
```math
\begin{align}
    N'_r(D) = \frac{N_r}{\overline{D}_r} \exp\left(-\frac{D}{\overline{D}_r}\right), \qquad
    \overline{D}_r = \frac{1}{λ_r} = \left(\frac{\overline{m}_r}{π ρ_w}\right)^{1/3}.
\end{align}
```

!!! details "Derivation of the slope"
    With ``t = (λ D)^γ``, the moments of the size distribution are
    ```math
    M_k = ∫_0^∞ D^k N'(D) \, \mathrm{d}D
        = \frac{N \, λ^{-k}}{Γ\left(\frac{μ + 1}{γ}\right)} ∫_0^∞ t^{\frac{μ + k + 1}{γ} - 1} e^{-t} \, \mathrm{d}t
        = N \, λ^{-k} \, \frac{Γ\left(\frac{μ + k + 1}{γ}\right)}{Γ\left(\frac{μ + 1}{γ}\right)}.
    ```
    The mass of the drops is ``L = \tfrac{π}{6} ρ_w M_3``, which gives ``λ`` for the mean mass ``L / N``.

!!! note "Undeveloped cloud droplet spectrum"
    The derivation of the parameterization assumes that
    - few cloud droplets have a mass close to ``m^*`` or above, which is called an undeveloped cloud droplet spectrum,
    - few raindrops have a mass close to ``m^*`` or below.

    The moments of both distributions are therefore integrals over all diameters.

#### Bounding the mean particle mass

[WackerSeifert2001](@cite) showed that every one- or two-moment scheme may experience numerical artifacts,
especially as ``N → 0`` and ``L → 0``, where the mean mass ``L_r / N_r`` is ill-defined.
The ill-defined mean mass affects, for example, the bulk rates for sedimentation and evaporation.
[SeifertBeheng2006](@cite) therefore limit the mean mass ``\overline{m}_r``,
and then the intercept ``N_0 = N_r λ_r`` and the slope ``λ_r`` of the raindrop distribution,
each within its own bounds (their Eqs. 94 to 97).
Where one of the limits on ``N_0`` and ``λ_r`` is active,
the limited distribution holds a rain water content and a number
that differ from ``L_r`` and ``N_r``.
With their default values, these limits also exclude physical rain:
``λ_r ≤ 10^4`` m``^{-1}`` excludes drizzle
with a mean drop diameter ``\overline{D}_r = 1 / λ_r`` below 0.1 mm,
and ``N_0 ≤ 2 \times 10^7`` m``^{-4}`` excludes many small drops at a given rain water content.

CloudMicrophysics therefore bounds only the mean mass, for raindrops and cloud droplets alike.
The bounds exclude only mean masses outside the range of the category:
for rain, ``\overline{D}_r`` ranges
from 0.044 mm at the separation mass ``m^*`` between cloud and rain
to 1.2 mm at the largest mean drop mass ``m_{r, max}``.
The distribution always holds the mass of the state:
```math
\begin{align}
    \overline{m} &= \min\left(m_{max}, \max\left(m_{min}, \frac{L}{N}\right)\right), \\
    \tilde{N} &= \frac{L}{\overline{m}}.
\end{align}
```
The parameters of the distribution follow from ``\overline{m}`` and the bounded number ``\tilde{N}``.
The distribution ``N'(D)`` of [Assumed size distributions](@ref) then has the number ``\tilde{N}`` in place of ``N``,
and ``\overline{m}`` is the mean mass of its drops.
Where the mean mass lies within its bounds, ``\tilde{N} = N``.
The shape of the distribution depends only on ``q / n``,
the specific content over the specific number, and not on the air density.
For raindrops, ``\overline{D}_r = (\overline{m}_r / (π ρ_w))^{1/3}``
and ``N_0 = \tilde{N}_r / \overline{D}_r``.

The bounded number ``\tilde{N}`` scales the distribution,
and the mass rates of the processes are those of the bounded distribution.
A number sink of the process ``p`` is its fractional loss rate on the bounded distribution,
times the number ``N`` of the state,
```math
\begin{align}
    ∂_t N^p = \frac{N}{\tilde{N}} \, ∂_t \tilde{N}^p,
\end{align}
```
so that a sink removes only particles that exist and vanishes with ``N``.
Number gains that follow from a mass, such as the new raindrops of autoconversion, are not scaled.
Raindrop breakup is a multiple of the self-collection rate ([Raindrops breakup](@ref)),
so it has the factor ``N / \tilde{N}`` of the collisions among the drops of the state,
also where it adds drops.

A species is present where its mass ``L`` is at least the threshold [`ϵ_numerics`](@ref CloudMicrophysics.Utilities.ϵ_numerics),
about ``2 \times 10^{-13}`` kg/m³ in `Float32`, whatever its number.
Where a species is absent, its size distribution ``N'(D)`` is zero.
A state with mass and without number has the mean mass ``m_{max}`` and the bounded number ``\tilde{N} = L / m_{max}``.
Its mass rates are therefore continuous as ``N`` goes to zero, and its number sinks vanish.

#### [Categories of particles](@id drop-categories)

A [`ParticleCategory`](@ref CloudMicrophysics.Parameters.ParticleCategory) describes the cloud droplets or the raindrops.
It has three parts, none of which depends on the state:
- the particle: its density and its terminal velocity law,
- the shape of the size distribution,
- the limits of the mean particle mass.

A [`SizeDistribution`](@ref CloudMicrophysics.SizeDistributions.SizeDistribution) is the distribution of a category for given moments,
with the bounded mean mass ``\overline{m}`` and the bounded number ``\tilde{N}`` of [Bounding the mean particle mass](@ref).
It is built from named moments, such as ``L`` and ``N``.
Capital letters are amounts per volume of air, such as ``L`` [kg/m³], ``N`` [1/m³] and ``N'(D)`` [1/m⁴].
The same amounts per kilogram of air have lower case letters, such as ``q = L / ρ_a`` and ``n = N / ρ_a``,
with the air density ``ρ_a``.
The equations of the process rates write the air density as ``ρ``.

Scaled with the number ``\tilde{N}`` and the diameter ``D_{eq}`` of a drop of the mean mass,
the size distribution of a category of drops is the same for all states.
A hat marks a scaled quantity:
```math
\begin{align}
    \hat{D} = \frac{D}{D_{eq}}, \qquad
    \hat{λ} = λ \, D_{eq}, \qquad
    \hat{N}'(\hat{D}) = \frac{D_{eq}}{\tilde{N}} \, N'(D), \qquad
    D_{eq} = \left(\frac{6 \overline{m}}{π ρ_w}\right)^{1/3}.
\end{align}
```
``\hat{N}'(\hat{D}) \, \mathrm{d}\hat{D}`` is the fraction of the drops in an interval of ``\hat{D}``,
```math
\begin{align}
    \hat{N}'(\hat{D}) = \frac{γ \, \hat{λ}}{Γ\left(\frac{μ + 1}{γ}\right)} \, (\hat{λ} \hat{D})^{μ} \exp\left(-(\hat{λ} \hat{D})^{γ}\right), \qquad
    \hat{λ} = \left(\frac{Γ\left(\frac{μ + 4}{γ}\right)}{Γ\left(\frac{μ + 1}{γ}\right)}\right)^{1/3}.
\end{align}
```
A drop has the mass ``\overline{m} \, \hat{D}^3``, so the mean of ``\hat{D}^3`` over the drops is one.
This condition sets the scaled slope ``\hat{λ}``, a constant of the category:
``2^{1/3}`` for the cloud droplets and ``6^{1/3}`` for the raindrops.

With the mean ``⟨\hat{D}^k⟩`` of ``\hat{D}^k`` over the drops, the moments of the distribution are
```math
\begin{align}
    M_k = ∫_0^∞ D^k N'(D) \, \mathrm{d}D = \tilde{N} \, D_{eq}^k \, ⟨\hat{D}^k⟩, \qquad
    ⟨\hat{D}^k⟩ = \frac{Γ\left(\frac{μ + k + 1}{γ}\right)}{Γ\left(\frac{μ + 1}{γ}\right)} \, \hat{λ}^{-k}.
\end{align}
```
The means ``⟨\hat{D}^k⟩`` are constants of the category.
They are 1 for ``k = 0`` and ``k = 3``, and ``k! / 6^{k/3}`` for the raindrops.

```@example categories
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.TerminalVelocities as TV

rain = CMP.ParticleCategory(CMP.Rain, Float64)

L, N, ρₐ = 1.2e-4, 1e3, 1.2  # mass [kg/m³] and number [1/m³] per volume of air, air density [kg/m³]
d = SD.SizeDistribution(rain, (; L, N))
N′ = SD.size_distribution(d)  # N′(D) [1/m⁴]
(;
    N′_1mm = N′(1e-3),  # size distribution at D = 1 mm [1/m⁴]
    M₆ = SD.diameter_moment(d, 6),  # sixth moment in the diameter [m⁶/m³]
    v = TV.terminal_velocity(d, ρₐ),  # number-weighted and mass-weighted mean terminal velocities [m/s]
)
```

A broadcast expression cannot contain the `NamedTuple` of the moments,
so a host model that broadcasts over fields calls a function of the scalar moments:

```@example categories
fall_speed(category, L, N, ρₐ) = TV.terminal_velocity(SD.SizeDistribution(category, (; L, N)), ρₐ).v_m

L_field, N_field = [1e-5, 1.2e-4], [1e3, 1e3]  # masses [kg/m³] and numbers [1/m³] per volume of air
v_m = @. fall_speed(rain, L_field, N_field, ρₐ)  # mass-weighted mean terminal velocities [m/s]
```

P3 ice is also a category of particles, see [P3 ice as a category of particles](@ref P3-category).

### Autoconversion

The autoconversion rate can be estimated by looking at variations in the second moment of the particle mass spectrum. Specifically, the sum of variations in the second moment of the cloud droplets and raindrops spectrum equals the variations in the second moment of the particle mass spectrum:
```math
\begin{align}
\frac{\partial Z}{\partial t} = \frac{\partial Z_c}{\partial t} + \frac{\partial Z_r}{\partial t},
\end{align}
```
where ``Z`` represents the second moment, and ``c`` and ``r`` subscripts denote cloud and rain categories respectively.
In the early stages of rain evolution,
an estimate of the variations in the second moment of the particle mass spectrum is obtained
from the stochastic collection equation: ``\tfrac{∂Z}{∂t} ≈ 2k_{cc} L_c M_c^{(3)}``,
where ``M_c^{(3)}`` is the third moment of the cloud droplet spectrum in the drop mass.
Using these equations, along with computing ``Z_c``, ``M_c^{(3)}``, ``Z_r`` directly by integrating the distribution functions,
allows us to derive an equation for the autoconversion rate.
To simplify the derivation,
we assume that in the initial stage of the rain evolution raindrops have masses of the order of ``m^*``
and the mean mass of the cloud droplets is much less than ``m^*``.
This approach yields an approximation of the autoconversion rate in the early stages of rain evolution.
The early stage rain evolution assumption is then relaxed
by means of a universal function that depends on a process time scale.

The rate of change of rain specific content by autoconversion is finally expressed as
``` math
\begin{equation}
  ∂_t q_{rai}^\text{autoconversion}
  = \frac{k_{cc}}{20 \; m^* \; ρ} \left(2 ⟨\hat{D}^9⟩ - ⟨\hat{D}^6⟩^2\right) (q_{lcl} ρ)^2 \overline{m}_c^2 \left(1+\frac{ϕ_{au}(τ)}{(1-τ)^2}\right)\frac{ρ_0}{ρ},
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0 = 1.225`` [kg / m$^3$] is the air density at surface conditions,
  - ``k_{cc}`` is the cloud-cloud collection kernel constant,
  - ``⟨\hat{D}^6⟩`` and ``⟨\hat{D}^9⟩`` are constants of the droplet distribution,
    the means of ``(m / \overline{m}_c)^2`` and ``(m / \overline{m}_c)^3`` over the droplets.
    For ``γ = 3``, ``2 ⟨\hat{D}^9⟩ - ⟨\hat{D}^6⟩^2 = \frac{(μ+4)(μ+10)}{(μ+1)^2}`` and ``⟨\hat{D}^6⟩ = \frac{μ+4}{μ+1}``,
  - the factor ``20 = 6! / 6^2`` is the value of ``⟨\hat{D}^6⟩`` for the exponential distribution of the raindrops,
    the mean of ``(m / \overline{m}_r)^2`` over them,
  - ``m^*`` is the drop mass separating the cloud and rain categories
  - ``\overline{m}_c`` is the mean mass of the cloud droplets.
    It is ``q_{lcl} ρ / N_{lcl}``, limited as in [Bounding the mean particle mass](@ref), and at most ``m^*``.

The function ``ϕ_{au}(τ)`` is used to correct the autoconversion rate
for the undeveloped cloud droplet spectrum and the early stage rain evolution assumptions.
This is a universal function which is obtained by fitting to numerical results of the SCE:
```math
\begin{equation}
  ϕ_{au}(τ) = A τ^a(1-τ^a)^b,
\end{equation}
```
where
  - ``τ = 1 - \tfrac{q_{lcl}}{q_{lcl} + q_{rai}}`` is a dimensionless internal time scale with ``q_{rai}`` being the rain water specific content.

The default free parameter values are:

|   symbol   | default value |
|------------|---------------|
|``A``       | ``400``       |
|``a``       | ``0.7``       |
|``b``       | ``3``         |

The rate of change of raindrops number density is
``` math
\begin{equation}
  ∂_t N_{rai}^\text{autoconversion}
  = \frac{ρ}{m^*} ∂_t q_{rai}^\text{autoconversion},
\end{equation}
```
and the rate of change of liquid water specific content and cloud droplets number density are
``` math
\begin{align}
  ∂_t q_{lcl}^\text{autoconversion}
    = - ∂_t q_{rai}^\text{autoconversion},\\
  ∂_t N_{lcl}^\text{autoconversion}
    = -\frac{N_{lcl}}{\tilde{N}_{lcl}} \, 2 ∂_t N_{rai}^\text{autoconversion},
\end{align}
```
where ``\tilde{N}_{lcl}`` is the number of the bounded droplet distribution
([Bounding the mean particle mass](@ref)).
!!! note
    The Seifert and Beheng parameterization is formulated for the rate of change of liquid water content ``L = ρ q``.
    Here, we assume constant ``ρ`` and divide the rates by ``ρ``
    to derive the equations for the rate of change of specific contents.
    The functions of this parameterization in `Microphysics2M.jl` return the rates of ``L`` and ``N``.

### Accretion
An approximation for the accretion rate is obtained by directly evaluating the integral:
```math
\begin{align}
    ∂_t q_{rai}^\text{accretion} = \frac{1}{ρ} ∫_0^∞ ∫_0^∞ m_1 K(m_1, m_2) N'_c(D_1) N'_r(D_2) \, \mathrm{d}D_2 \, \mathrm{d}D_1,
\end{align}
```
with the masses ``m_1`` and ``m_2`` of drops of the diameters ``D_1`` and ``D_2``.
Similar to the autoconversion rate, the accretion rate is modified by a universal function. Thus, the rate of change of rain specific content by accretion becomes
```math
\begin{align}
  ∂_t q_{rai}^\text{accretion} = & \frac{k_{cr}}{ρ} (q_{lcl} ρ) (q_{rai} ρ) ϕ_{ac}(τ) \left(\frac{ρ_0}{ρ}\right)^{1/2},\nonumber\\
   = & k_{cr} ρ q_{lcl} q_{rai} ϕ_{ac}(τ) \left(\frac{ρ_0}{ρ}\right)^{1/2},
\end{align}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``q_{rai}`` is the rain liquid water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0`` is the air density at surface conditions,
  - ``k_{cr}`` is the cloud-rain collection kernel constant.

The universal function ``ϕ_{ac}(τ)`` is used to correct the accretion rate
for the assumption of collision efficiency being one.
Fitting to numerical solutions of the SCE obtains:
```math
\begin{equation}
  ϕ_{ac}(τ) = \left(\frac{τ}{τ+τ_0}\right)^c,
\end{equation}
```
where
  - ``τ = 1 - \tfrac{q_{lcl}}{q_{lcl} + q_{rai}}`` is a dimensionless internal time scale.

The default free parameter values are:

|   symbol   | default value   |
|------------|-----------------|
|``τ_0``     | ``5 × 10^{-5}`` |
|``c``       | ``4``           |

The rate of change of raindrops number density by accretion is zero, and the rate of change of liquid water specific content and cloud droplets number density are
``` math
\begin{align}
  ∂_t q_{lcl}^\text{accretion} = - ∂_t q_{rai}^\text{accretion},\\
  ∂_t N_{lcl}^\text{accretion} = \frac{N_{lcl}}{\tilde{N}_{lcl}} \frac{ρ}{\overline{m}_c} ∂_t q_{lcl}^\text{accretion},
\end{align}
```
where ``\overline{m}_c`` is the bounded cloud droplet mean mass
and ``\tilde{N}_{lcl} = q_{lcl} ρ / \overline{m}_c`` the number of the bounded distribution,
so that accretion removes droplets of the state,
as described in [Bounding the mean particle mass](@ref).

### Cloud droplet self-collection

An approximation for the self-collection rate of cloud droplets is obtained by the following equation:
```math
\begin{align}
   ∂_t N_{lcl}^\text{self-collection}
     = - \frac{1}{2} ∫_0^∞ ∫_0^∞ K(m_1, m_2) N'_c(D_1) N'_c(D_2) \, \mathrm{d}D_2 \, \mathrm{d}D_1
        - ∂_t N_{lcl}^\text{autoconversion}.
\end{align}
```
Direct evaluation of the integral results in the following approximation of the rate of change of cloud droplets number density due to self-collection
``` math
\begin{equation}
  ∂_t N_{lcl}^\text{self-collection}
    = -\frac{N_{lcl}}{\tilde{N}_{lcl}} \, k_{cc} \, ⟨\hat{D}^6⟩ \frac{ρ_0}{ρ} (q_{lcl} ρ)^2
    - ∂_t N_{lcl}^\text{autoconversion},
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0`` is the air density at surface conditions,
  - ``k_{cc}`` is the Long's collection kernel constant,
  - ``⟨\hat{D}^6⟩`` is the constant of the droplet distribution as in the autoconversion rate,
  - ``∂_t N_{lcl}^\text{autoconversion}`` is the rate of change of cloud droplets number density by autoconversion.

### Raindrop self-collection

An approximation for rate of change of raindrops number density due to self-collection is obtained by directly evaluating the integral:
```math
\begin{align}
    ∂_t N_{rai}^\text{self-collection}= -\frac{1}{2} ∫_0^∞ ∫_0^∞ K(m_1, m_2) N'_r(D_1) N'_r(D_2) \, \mathrm{d}D_2 \, \mathrm{d}D_1.
\end{align}
```
This yields,
```math
\begin{equation}
  ∂_t N_{rai}^\text{self-collection} = -k_{rr} N_{rai} (q_{rai} ρ) \left(1 + κ_{rr} ⟨m^{1/3}⟩\right)^d \left(\frac{ρ_0}{ρ}\right)^{1/2},
\end{equation}
```
where:
  - ``q_{rai}`` is the rain water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0`` is the air density at surface conditions,
  - ``N_{rai}`` is the raindrops number density,
  - ``k_{rr}`` and ``κ_{rr}`` are the rain-rain collection kernel constants.
  - ``⟨m^{1/3}⟩ = \left(\frac{\overline{m}_r}{6}\right)^{1/3}`` is the mean of ``m^{1/3}`` over the raindrops.

The default constant value is:

|   symbol   | default value                       |
|------------|-------------------------------------|
|``d``       | ``-5``                              |

!!! note
    In the paper ``d=-9``, which appears to be a typographical error. Evaluating the integral for deriving the self-collection rate results in ``d=-5``.

!!! note
    The mean drop mass ``\overline{m}_r`` is bounded as described in [Bounding the mean particle mass](@ref),
    and the number sink follows the rule of that section.

### Raindrops breakup

Raindrops breakup is modeled by assuming that in a precipitation event coalescence and breakup ultimately reach an equilibrium with a self-similar equilibrium size distribution. As a result, the breakup process can be coupled to raindrops self-collection by the following parameterization

```math
\begin{equation}
  ∂_t N_{rai}^\text{breakup} = -[\Phi_{br}(ΔD) + 1] ∂_t N_{rai}^\text{self-collection},
\end{equation}
```
where ``ΔD = D_{eq} - D_{br}``, with the diameter ``D_{eq}`` of a raindrop of the mean mass
and the equilibrium diameter ``D_{br}``, at which coalescence and breakup balance.
The function ``\Phi_{br}(ΔD)`` is given by
```math
  \begin{align}
    \Phi_{br}(ΔD) =
    \begin{cases}
    -1, \quad & D_{eq} < D_{threshold},\\
    k_{br} ΔD, \quad & D_{threshold} < D_{eq} < D_{br},\\
    \exp(\kappa_{br} ΔD) - 1, \quad & D_{br} < D_{eq}.
    \end{cases}
  \end{align}
```

The default free parameter values are:

|   symbol                   | default value                       |
|----------------------------|-------------------------------------|
|``k_{br}``                  | ``1000 \, m^{-1}``                  |
|``\kappa_{br}``             | ``2300 \, m^{-1}``                  |
|``D_{threshold}``           | ``0.35 \times 10^{-3}  \, m``       |
|``D_{br}``                  | ``0.9 \times 10^{-3}  \, m``        |

!!! note
    [SeifertBeheng2006](@citet) print ``\Phi_{br}(ΔD) = 2 \exp(\kappa_{br} ΔD) - 1`` for ``D_{br} < D_{eq}``.
    This form jumps from 0 to 1 at ``ΔD = 0``, although their Fig. 2 shows a continuous function.
    The implementation omits the factor of 2, so that the function is continuous.

### Rain evaporation

The mass of a raindrop of the diameter ``D`` changes by evaporation at the rate
```math
\begin{equation}
  \frac{dm}{dt} = 2 \pi G_{lv}(T, p) S D F_v(D),
\end{equation}
```
where
```math
\begin{equation}
  G_{lv}(T, p) = \left[\frac{R_v T}{p_{lv}(T) D_v} + \frac{L_{lv}}{K_T T} \left(\frac{L_{lv}}{R_v T}-1\right)\right]^{-1}
\end{equation}
```
with supersaturation ``S`` over liquid water, temperature ``T``, thermal conductivity ``K_T``,
diffusivity of water vapor ``D_v``, specific gas constant for water vapor ``R_v``,
latent heat of evaporation ``L_{lv}`` and liquid-vapor saturation pressure ``p_{lv}``.
The ventilation factor is given by ``F_v(D) = a_v + b_v N_{Sc}^{1/3} N_{Re}(D)^{1/2}``,
where ``N_{Sc} = \nu_{air} / D_v`` is the Schmidt number
and ``N_{Re}(D) = \frac{v_r(D) D}{\nu_{air}}`` is the Reynolds number with kinematic viscosity of air ``\nu_{air}``.
The evaporation rate of the rain mass is the integral of the rate of a drop over the distribution:
```math
\begin{equation}
  ∂_t L_{rai}^\text{evaporation} = \int_0^\infty \frac{dm}{dt} N'_r(D) \, \mathrm{d}D = 2 \pi G_{lv}(T, p) S \int_0^\infty D F_v(D) N'_r(D) \, \mathrm{d}D.
\end{equation}
```
Here in the computation of the evaporation rate, a power-law fall speed is assumed:
``v_r \cong \alpha_r m^{\beta_r} \left(\frac{\rho_0}{\rho}\right)^{\frac{1}{2}}``.
Evaluating the integral results in:
```math
\begin{equation}
  ∂_t L_{rai}^\text{evaporation} = 2 \pi G_{lv}(T, p) S \tilde{N}_{rai} D_{eq} \overline{F}_v,
\end{equation}
```
for the bounded distribution with the number ``\tilde{N}_{rai}``
and the diameter ``D_{eq}`` of a raindrop of the mean mass ``\overline{m}_r``.
The ventilation integral defines the ventilation factor ``\overline{F}_v`` of the distribution,
``∫_0^∞ D F_v(D) N'_r(D) \, \mathrm{d}D = \tilde{N}_{rai} D_{eq} \overline{F}_v``, which gives
```math
\begin{equation}
\overline{F}_v = a_{vent} + b_{vent} N_{Sc}^{1/3} N_{Re}(D_{eq})^{1/2},
\end{equation}
```
with
```math
\begin{align}
  a_{vent} &= a_v 6^{-1/3} \Gamma(2),\\
  b_{vent} &= b_v 6^{-1/2-\beta_r/2} \Gamma(5/2+3\beta_r/2).
\end{align}
```
The ventilation integral also sets the heat that the raindrops lose while they freeze on ice,
see [Collisions with liquid droplets](@ref P3-collisions).

Evaporation removes raindrops in proportion to the rain mass, so the mean drop mass of the state stays the same:
```math
\begin{equation}
  ∂_t N_{rai}^\text{evaporation} = \frac{N_{rai}}{L_{rai}} ∂_t L_{rai}^\text{evaporation}.
\end{equation}
```
For the number rate, [SeifertBeheng2006](@cite) instead integrate ``N'_r(D)`` divided by the evaporation time ``m / (dm/dt)`` of a drop.
For an exponential size distribution that integral diverges at small drops,
so its value depends on the smallest drop that counts as rain.
The proportional loss suits the exponential distribution:
the small drops of a broad distribution evaporate completely while the large drops only shrink.
[NaumannSeifert2016](@cite) use the ratio ``\exp(-0.1 μ)`` of the relative losses of number and mass
for a gamma distribution of the diameter with the shape parameter ``μ``, which is one for ``μ = 0``.
[KhairoutdinovKogan2000](@cite) find a ratio close to one with a bin model for drizzle
with mean volume radii of about 35 to 120 μm.
Rain with a narrower distribution loses fewer drops, so the proportional loss then leaves drops that are too large.
[Seifert2008](@cite) expects this in strong convective rain,
and [Paukert2019](@cite) find it in light rain, with a 3-moment scheme compared to a bin model.

The evaporation rate uses the mean raindrop mass,
bounded as described in [Bounding the mean particle mass](@ref).

The default free parameter values are:

|   symbol                   | default value                                   |
|----------------------------|-------------------------------------------------|
|``a_v``                     | ``0.78``                                        |
|``b_v``                     | ``0.308``                                       |
|``\alpha_r``                | ``159 \, m \cdot s^{-1} \cdot kg^{-\beta_r}``   |
|``\beta_r``                 | ``0.266``                                       |

### Terminal velocity

The mean terminal velocity of a category of drops, weighted with the ``k``-th power of the diameter, is
```math
\begin{equation}
  \overline{v}_k = \frac{1}{M_k} \int_0^\infty D^k v(D) N'(D) \, \mathrm{d}D.
\end{equation}
```
The number-weighted velocity is ``v_n = \overline{v}_0`` and the mass-weighted velocity is ``v_m = \overline{v}_3``.

For the raindrops, [SeifertBeheng2006](@cite) approximate the terminal velocity of a drop by
```math
v(D) = \left(\rho_0/\rho\right)^{\frac{1}{2}} \left[a_R - b_R \exp(-c_R D)\right]
```
where ``a_R``, ``b_R`` and ``c_R`` are free parameters.
Evaluating the integral results in
```math
\begin{equation}
  \overline{v}_k = \left(\frac{\rho_0}{\rho}\right)^{\frac{1}{2}}\left[a_R - b_R \left(1+\frac{c_R}{\lambda_r}\right)^{-(k+1)}\right],
\label{eq:SBTerminalVelocity}
\end{equation}
```
where ``\lambda_r = (\pi \rho_w/\overline{m}_r)^{1/3}`` is the slope of the raindrop size distribution.
The mean drop mass ``\overline{m}_r`` is bounded
as described in [Bounding the mean particle mass](@ref).

The terminal velocity given by eq. (\ref{eq:SBTerminalVelocity}) can become negative
for small mean diameters.
The equation for the terminal velocity of a single drop predicts negative values for small drops.
To avoid negative terminal velocities,
or a jump to zero velocity where negative values are replaced by zero,
the integrals run from the diameter ``D_0`` at which the terminal velocity of a drop is zero to infinity,
which gives the terminal velocity:
```math
\begin{align}
  \overline{v}_k &= \frac{1}{M_k} \int_{D_0}^\infty D^k v(D) N'_r(D) \, \mathrm{d}D \nonumber\\
  &= \left(\frac{\rho_0}{\rho}\right)^{\frac{1}{2}}\left[a_R \frac{\Gamma(k+1, D_0 \lambda_r)}{\Gamma(k+1)} - b_R \frac{\Gamma(k+1, D_0 (\lambda_r + c_R))}{\Gamma(k+1)} \left(1+\frac{c_R}{\lambda_r}\right)^{-(k+1)}\right],
\label{eq:SBModifiedTerminalVelocity}
\end{align}
```
where ``D_0 = \ln(b_R / a_R) / c_R``.

The default parameter values are:

|   symbol                   | default value                       |
|----------------------------|-------------------------------------|
|``a_R``                     | ``9.65 \, m \cdot s^{-1}``          |
|``b_R``                     | ``10.3 \, m \cdot s^{-1}``          |
|``c_R``                     | ``600 \, m^{-1}``                   |
|``m_{r, min}``              | ``2.6 \times 10^{-10} \, kg``       |
|``m_{r, max}``              | ``5 \times 10^{-6}  \, kg``         |

!!! note
    The `SB2006_paper.toml` override file sets ``m_{r, min} = 6.54 \times 10^{-11}`` kg,
    the value of [SeifertBeheng2006](@cite),
    for the tests that compare against the paper.

Below are the number-weighted (left) and mass-weighted (right) terminal velocities
  of eq. (\ref{eq:SBModifiedTerminalVelocity}) for random rain contents and numbers.
```@example
include("plots/TerminalVelocity2M.jl")
```
![](2M_terminal_velocity_comparisons.svg)

The cloud droplets fall with the terminal velocity of a sphere in the Stokes regime,
```math
v(D) = \frac{1}{18} \left(\frac{ρ_w}{ρ_a} - 1\right) \frac{g}{ν_{air}} D^2,
```
with the gravitational acceleration ``g`` and a constant kinematic viscosity ``ν_{air}`` of the air.
This law is proportional to ``D^2``,
so the mean terminal velocities follow from the velocity ``v(D_{eq})`` of a droplet of the mean mass
and from the constants ``⟨\hat{D}^k⟩`` of the [droplet distribution](@ref drop-categories):
```math
v_n = v(D_{eq}) \, ⟨\hat{D}^2⟩, \qquad v_m = v(D_{eq}) \, ⟨\hat{D}^5⟩.
```

For the Chen et al. [Chen2022](@cite) terminal velocity parameterization,
  the number- and mass-weighted group terminal velocities are:
```math
\begin{equation}
  \overline{v}_k = ϕ^{κ} \sum_i \frac{a_i \, λ^{k + 1} \, Γ(b_i + k + 1)}
             {(λ + c_i)^{b_i + k + 1} \; k!},
\end{equation}
```
with the slope ``λ`` of an exponential size distribution, the coefficients ``a_i``, ``b_i``, ``c_i`` and ``κ`` of the velocity law,
and the aspect ratio ``ϕ`` of the particles, which is 1 for raindrops.
The raindrops fall with this law by default.
To use the law of [SeifertBeheng2006](@cite) instead, pass it to the category of the raindrops:

```@example categories
rain_SB2006 = CMP.ParticleCategory(CMP.Rain, Float64; terminal_velocity = CMP.SB2006VelType(Float64))
TV.terminal_velocity(SD.SizeDistribution(rain_SB2006, (; L, N)), ρₐ)  # mean terminal velocities [m/s]
```

#### Table of the mean terminal velocities

The mean terminal velocities ``v_n`` and ``v_m`` of a category of drops depend only on two quantities:
the mean particle mass ``\overline{m}``, which is within its limits, and the air density ``ρ_a``.
For the raindrops, a [`VelocityTable`](@ref CloudMicrophysics.TerminalVelocities.VelocityTable)
replaces the powers and exponentials of the closed form by one bilinear interpolation.
It stores
```math
\begin{align}
    \left(v_n \sqrt{ρ_a}, \; v_m \sqrt{ρ_a}\right)
    \quad \text{on a uniform grid of} \quad \left(\ln \overline{m}, \; ρ_a^{1/4}\right).
\end{align}
```
The factor ``\sqrt{ρ_a}`` removes most of the dependence on the air density.
The fourth root places more points at low densities, where the velocities change fastest.
Outside the density range of the table, the velocities are those at the nearest edge ``ρ_e``,
times ``\sqrt{ρ_e / ρ_a}``.

The keyword `points` sets the numbers of points in ``\overline{m}`` and ``ρ_a``, by default 64 × 24.
The largest relative difference from the closed form decreases with the square of the point spacing.
For all mean masses within the limits and ``ρ_a`` from 0.005 to 1.7 kg/m³, it is:

| Points | Law of [Chen2022](@cite) | Law of [SeifertBeheng2006](@cite) |
|:---------|:-------|:-------|
| 32 × 12  | 0.53 % | 1.24 % |
| 64 × 24  | 0.13 % | 0.31 % |
| 128 × 48 | 0.03 % | 0.08 % |

For the cloud droplets, use the closed form of the Stokes law, which has no power or exponential to replace.

```@example categories
table = TV.VelocityTable(rain)
(; closed_form = TV.terminal_velocity(d, ρₐ), table = TV.terminal_velocity(d, ρₐ, table))
```

## Additional 2-moment microphysics options

The other autoconversion and accretion rates in the `Microphysics2M.jl` module
  are implemented after Table 1 from [Wood2005](@cite) and are based on the works of
  [KhairoutdinovKogan2000](@cite),
  [Beheng1994](@cite),
  [TripoliCotton1980](@cite) and
  [LiuDaum2004](@cite) respectively.
From the above works:
  (i) the [KhairoutdinovKogan2000](@cite) parameterization is based
  on a fit to drop spectrum resolving scheme and designed to work
  for stratocumulus topped boundary layers,
  (ii) the [Beheng1994](@cite) parameterization is based on a fit
  to stochastic collection equation,
  (iii) the [TripoliCotton1980](@cite) parameterization is developed
  for a deep convective case, and
  (iv) the [LiuDaum2004](@cite) parameterization is derived to
  include the effects of relative dispersion
  of the cloud droplet size distribution on precipitation formation rates
  and assumes a modified gamma distribution.

### Autoconversion

#### Khairoutdinov and Kogan (2000)

``` math
\begin{equation}
  ∂_t q_{rai}^\text{autoconversion} =
    A \; q_{lcl}^a \; \left( \frac{N_d}{N_{ref}} \right)^b \; \left( \frac{\rho}{\rho_{ref}} \right)^c
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``N_d`` is the cloud droplet number concentration [m``^{-3}``],
  - ``\rho`` is the air density,
  - ``N_{ref}`` and ``\rho_{ref}`` are reference values that make the fractional powers
    dimensionless; ``N_{ref} = 1`` cm``^{-3}`` is the unit of ``N_d`` in the original fit,
    so that ``A`` is the coefficient published by [KhairoutdinovKogan2000](@cite),

and the default free parameter values are:

|   symbol       | default value             |
|----------------|---------------------------|
|``A``           | ``1350`` s``^{-1}``       |
|``a``           | ``2.47``                  |
|``b``           | ``-1.79``                 |
|``c``           | ``-1.47``                 |
|``N_{ref}``     | ``10^6`` m``^{-3}``       |
|``\rho_{ref}``  | ``1`` kg m``^{-3}``       |


#### Beheng (1994)

``` math
\begin{equation}
  ∂_t q_{rai}^\text{autoconversion} = \frac{C \; d^a \; (q_{lcl} \rho)^b \; N_d^c}{\rho}
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``N_d`` is the cloud droplet number concentration,

and the default free parameter values are:

|   symbol   | default value             |
|------------|---------------------------|
|``C``       | ``3 \times 10^{34} ``     |
|``a``       | ``-1.7``                  |
|``b``       | ``4.7``                   |
|``c``       | ``-3.3``                  |
|``d``       | ``9.9`` for ``N_d < 200 cm^{-3}``,  ``3.9`` for ``N_d > 200 cm ^{-3}`` |


#### Tripoli and Cotton (1980)

```math
\begin{equation}
  ∂_t q_{rai}^\text{autoconversion} =
    D \; q_{lcl}^a \; N_d^b \; \mathrm{H}(q_{lcl} - q_{lcl\_threshold})
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``q_{lcl_threshold}`` is the cloud liquid to rain water threshold,
  - ``N_d`` is the cloud droplet number concentration,
  - ``\mathrm{H}(x)`` is the Heaviside step function.

The cloud liquid to rain water autoconversion threshold is defined
  assuming spherical liquid water drops of radius equal to ``7 \mu m``:
```math
\begin{equation}
  q_{lcl\_threshold} = \frac{4}{3} \pi \frac{\rho_w}{\rho} N_d r_{cm}^3
\end{equation}
```
where:
  - ``\rho_w`` is the liquid water density,
  - ``\rho`` is the air density,

and the default free parameter values are:

|   symbol   | default value             |
|------------|---------------------------|
|``D``       | ``3268 ``                 |
|``a``       | ``\frac{7}{3}``           |
|``b``       | ``\frac{-1}{3}``          |
|``r_{cm}``  | ``7 \times 10^{-6} m``    |

#### Liu and Daum (2004)

```math
\begin{equation}
  ∂_t q_{rai}^\text{autoconversion} =
    \frac{E \; (q_{lcl} \; \rho)^3 \; \mathrm{H}(R_6 - R_{6C})}{N_d \; \rho}
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``N_d`` is the cloud droplet number concentration,
  - ``\rho`` is the air density.

The parameterization is formulated using mean volume radius
  ``r_{vol}`` expressed in ``\mu m`` which we compute as
```math
\begin{equation}
    r_{vol} = \left(\frac{\rho q_{lcl}}{4/3 \pi \; \rho_w \; N_d}\right)^{1/3} 10^6
\end{equation}
```
where:
  - ``\rho_w`` is the liquid water density.

Then the ``R_6`` and ``R_{6C}`` are defined as
  - ``R_6 = \beta_6 \; r_{vol}``
  - ``R_{6C} = \frac{R_{C0}}{(q_{lcl} \rho)^{1/6} R_6^{1/2}}``
  - ``\beta_6 = \left( \frac{r_{vol} + 3}{r_{vol}} \right)^{1/3}``
  - ``E = E_0 \beta_6^6``

|   symbol   | default value             |
|------------|---------------------------|
|``R_{C0}``  | ``7.5 ``                  |
|``E_0``     | ``1.08 \times 10^{10}``   |

#### Auto-conversion with time scale depending on number density

This scheme is implemented in the `Microphysics1M` module
  (option `PrescribedNd`), as it prescribes the cloud droplet number
  concentration rather than treating it prognostically.

```math
\begin{equation}
  ∂_t q_{rai}^\text{autoconversion} =
    \frac{q_{lcl}}{\tau \left(\frac{N_d}{100\, cm^{-3}}\right)^{\alpha}}
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``N_d`` is the cloud droplet number concentration,
  - ``\tau`` is the autoconversion time scale at ``N_d = 100 cm^{-3}``.

The default free parameter values are:

|   symbol             | default value             |
|----------------------|---------------------------|
|``\tau``              | ``1000\ s``               |
|``\alpha``            | ``1``                     |

### Accretion

#### Khairoutdinov and Kogan (2000)

```math
\begin{equation}
  ∂_t q_{rai}^\text{accretion} =
    A \; (q_{lcl} q_{rai})^a \; \left( \frac{\rho}{\rho_{ref}} \right)^b
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``q_{rai}`` is the rain water specific content,
  - ``\rho``    is the air density,
  - ``\rho_{ref}`` is the reference air density that makes the fractional power dimensionless,

and the default free parameter values are:

|   symbol       | default value             |
|----------------|---------------------------|
|``A``           | ``67`` s``^{-1}``         |
|``a``           | ``1.15``                  |
|``b``           | ``-1.3``                  |
|``\rho_{ref}``  | ``1`` kg m``^{-3}``       |


#### Beheng (1994)

```math
\begin{equation}
  ∂_t q_{rai}^\text{accretion} = A \; q_{lcl} \; q_{rai} \; \rho
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``q_{rai}`` is the rain specific content,
  - ``\rho``    is the air density,

and the default free parameter values are:

|   symbol   | default value             |
|------------|---------------------------|
|``A``       | ``6 ``                    |


#### Tripoli and Cotton (1980)

```math
\begin{equation}
  ∂_t q_{rai}^\text{accretion} = A \; q_{lcl} \; q_{rai}
\end{equation}
```
where:
  - ``q_{lcl}`` is cloud liquid water specific content
  - ``q_{rai}`` is rain specific content

and the default free parameter values are:

|   symbol   | default value             |
|------------|---------------------------|
|``A``       | ``4.7``                   |

## Numbers outside the limits of the mean mass

[`CloudMicrophysics.Microphysics2M.number_bounded_by_mass_limits`](@ref)
bounds the number ``N`` of a species with the mass ``L``, both per volume of air,
by the limits ``[m_{min}, m_{max}]`` of its mean particle mass.
The 2-moment cell step applies it to the state at the start of the step
([2-moment cell step with sedimentation](@ref)),
without an upper limit and with the vapor excess over liquid saturation for cloud droplets,
and with both limits for raindrops.
A species with a mass below [`ϵ_numerics`](@ref CloudMicrophysics.Utilities.ϵ_numerics),
about ``2 \times 10^{-13}`` kg/m³ in `Float32`, counts as without mass, as in the rates:

| State | Cloud droplets | Raindrops |
|:------|:---------------|:----------|
| mass with fewer particles than ``L / m_{max}``, also without number | ``N = L / m_{c, max}`` | ``N = L / m_{r, max}`` |
| more particles than ``L / m_{min}`` | ``N`` kept | ``N = L / m_{r, min}`` |
| number without mass | ``N`` kept in supersaturated air, else ``0`` | ``0`` |

This bound changes the number of the state.
It differs from the number ``\tilde{N}`` of the distribution in [Bounding the mean particle mass](@ref),
which the rates use and which leaves the state unchanged:
the two agree for a species with mass,
except for cloud droplets with more particles than ``L / m_{c, min}``,
whose state number has no upper limit while the distribution keeps its mean mass at least ``m_{c, min}``.

The bounded number is continuous where the number goes to zero:
mass without number takes ``L / m_{max}``, the limit of the bounded number as the number goes to zero.
Where the mass falls below `ϵ_numerics`, it is continuous for cloud droplets in supersaturated air,
which keep their number with and without mass.
Below saturation, cloud droplets without mass are removed, while droplets with a small mass keep their number.
Raindrops without mass are removed as well.
At the threshold ``ϵ`` of the mass, their bounded number is at most ``ϵ / m_{r, min}``,
about ``10^{-3}`` per m³ of air in `Float32`, so the jump to zero is small.

The rule has the following reasons.

- Mass without number takes the fewest particles that the distribution admits.
  The rates already read mass without number as particles of the largest mean mass
  ([Bounding the mean particle mass](@ref)),
  and the bound gives the state the number that the rates assume,
  so that the number sinks of the step act on these particles.
- Cloud droplets with less than the smallest mean mass are a population that activation forms
  and evaporation removes.
  Activation forms droplets with little or no mass,
  and transport can separate the droplets of a cloud base from their mass.
  At a cloud base, where the vapor varies around saturation,
  an upper limit of the number would remove such droplets in one step,
  only for activation to form them again from the same aerosol.
  Evaporation removes them with their mass instead, at the rate that the vapor deficit sets.
- Cloud droplets without mass are kept in supersaturated air, where they gain mass,
  and removed below saturation, where evaporation has no mass to remove them with.
- For raindrops, the upper limit holds the mean mass of the distribution
  within the range that its rates represent.
  The number rates grow with ``N / L``,
  so a number far above the mass can overflow them in single precision.

The scheme does not relax the numbers toward the limits, unlike [Horn2012](@cite).
The relaxation was a regularization with a free timescale:
it left droplets without mass after evaporation for the length of that timescale,
which suppresses activation where a cloud forms again.
Autoconversion, rain breakup and sedimentation limit the mean mass of a heavy population.
The bound at the start of each step brings a state outside the limits back within them.

The end state of a step can lie outside the limits:
self-collection raises the mean mass of a cloud whose mean mass is close to ``m_{c, max}``.
The bound at the start of the next step then changes the number,
by an amount that depends on the step width.
Evaporation keeps the mean mass of cloud droplets and of raindrops.

The rule has the following consequences for applications:

- The bound creates particles where transport separates mass from number,
  and where the processes of the previous step left the mean mass at a limit.
  Where the mean mass is not at a limit,
  a number created by the bound that is large compared with activation or autoconversion
  points to a transport defect of the host.
- The cloud droplet number is not bounded from above by the mass,
  so droplets with less than the smallest mean mass persist until their mass evaporates.
  The relaxation toward saturation has a fixed timescale,
  so it does not evaporate small droplets faster than large ones.
- Rain mass without number evaporates as the largest drops, slowly,
  and so lingers longer in dry air than rain with a typical number.

## Example figures

```@example
include("plots/Microphysics2M_plots.jl")
```
![](Autoconversion_accretion.svg)
