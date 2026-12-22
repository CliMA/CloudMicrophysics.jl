# Microphysics 2M

The `Microphysics2M.jl` module provides 2-moment warm rain bulk parameterization of cloud microphysical processes including autoconversion, accretion, cloud droplets and raindrops self-collection, raindrops breakup, mean terminal velocity and rain evaporation. Autoconversion defines the rate of transfer from cloud liquid water to rain water due to collisions between cloud droplets. Accretion defines the rate of transfer from cloud liquid water to rain water due to collisions between cloud droplets and rain drops. Cloud self-collection defines the rate of change of cloud droplets number density due to collisions between cloud droplets, and similarly, rain self-collection defines the rate of change of raindrops number density due to collisions between raindrops. Rain drops breakup defines the rate of new raindrops production due to the disintegration of larger raindrops. Mean terminal velocity represents the mean fall speed of raindrops, and rain evaporation describes the rate of the transformation of rainwater to water vapor. Specifically, `Microphysics2M.jl` implements:
 - the double-moment [SeifertBeheng2006](@cite) parameterization, which includes autoconversion, accretion, cloud and rain self-collection rates, breakup, terminal velocity and evaporation;
 - and other double-moment autoconversion and accretions schemes from [Wood2005](@cite) based on the works of [KhairoutdinovKogan2000](@cite), [Beheng1994](@cite), [TripoliCotton1980](@cite) and [LiuDaum2004](@cite).

The microphysics variables are expressed as specific contents [kg substance / kg air] and number densities [1 / m$^3$ air]:
  - `q_lcl` - cloud water specific content,
  - `q_rai` - rain specific content,
  - `N_lcl` - cloud droplets number density,
  - `N_rai` - raindrops number density.
The default values of free parameters are defined in
  [ClimaParams](https://github.com/CliMA/ClimaParams.jl)
  and can be overwritten using the `toml` files.

## The Seifert and Beheng (2006) parameterization

The [SeifertBeheng2006](@cite) parameterization provides process rates for autoconversion, accretion, self-collection of cloud droplets and raindrops, raindrops breakup, raindrops mean fall speed, and rain evaporation. This parameterization is directly derived from the stochastic collection equation (SCE) with a piecewise polynomial collision kernel.
It assumes
- a generalized gamma distribution for cloud droplets (as a function of mass)
- an exponential distribution for raindrops (as a function of diameter)

The piece-wise polynomial collection kernel, used for the derivation of the parameterization, is given by:
```math
\begin{align}
    K(x,y) =
    \begin{cases}
    k_{cc}(x^2+y^2), \quad & x\wedge y < x^*\\
    k_{cr}(x+y), \quad & x\oplus y \geq x^*,\\
    k_{rr}(x+y)\exp[-\kappa_{rr} (x^{1/3} + y^{1/3})], \quad & x\wedge y \geq x^*,
    \end{cases}
\end{align}
```
where ``x`` [kg] and ``y`` [kg] are drop masses and ``x^*`` [kg] is the mass threshold chosen to separate the cloud and rain portions of the mass distribution. ``K`` has units of m$^3$ s$^{-1}$, and the constants are:

|   symbol      | default value                                  |
|---------------|------------------------------------------------|
|``k_{cc}``     | ``4.44 × 10^9`` m$^3$ kg$^{-2}$ s$^{-1}$       |
|``k_{cr}``     | ``5.25`` m$^3$ kg$^{-1}$ s$^{-1}$              |
|``k_{rr}``     | ``7.12`` m$^3$ kg$^{-1}$ s$^{-1}$              |
|``κ_{rr}``     | ``60.7`` kg$^{-1/3}$                           |
|``x^*``        | ``2.6 × 10^{-10}`` kg                          |

Assuming spherical raindrops, the mass ``x`` is related to the drop radius ``r`` by ``x = \frac{4π}{3}ρ_w r^3``, then the default value of ``x^*=2.6\times 10^{-10}`` kg corresponds to the drop radius ``r^* ≈ 40`` μm.

!!! note
    The original [SeifertBeheng2006](@cite) paper uses
    ``x^* = 6.54\times 10^{-11}`` kg (``r^* ≈ 25`` μm).
    This value is provided in the `SB2006_paper.toml` override file,
    which the tests that compare against the paper use.

### Assumed size distributions

In this section, we describe the assumed size distributions for cloud droplets and raindrops. We use the symbol ``f`` to denote the number distribution as a function of mass, ``x`` [kg], and the symbol ``n`` to denote the number distribution as a function of diameter, ``D`` [m]. We will show how to convert between the two representations. Symbols related to cloud droplets and raindrops are denoted with the subscript ``c`` and ``r``, respectively (e.g. ``f_c(x)`` and ``f_r(D)``).

#### Cloud droplets

The cloud droplet number distribution, as a function of mass ``x`` [kg], is assumed to follow a generalized Gamma distribution[^1]

[^1]: c.f. Eq. (79) in [SeifertBeheng2006](@cite), but using the symbol `B` instead of `λ`

!!! todo "Form of size distribution parameters"
    It would simplify math (and intuition?) if we instead defined the size distribution parameters in the form:

    ```math
    f(x) = \frac{N}{x̄} ⋅ \left(\frac{x}{x̄}\right)^ν ⋅ A ⋅ \exp\left(- \left(B\frac{x}{x̄}\right)^μ\right)
    ```
    where
    ```math
    A = \frac{μ ⋅ B^{ν+1}}{Γ(\frac{ν + 1}{μ})}, \qquad
    B = \frac{Γ(\frac{ν + 2}{μ})}{Γ(\frac{ν + 1}{μ})}
    ```

    At least, it would imply that ``x`` is always normalized by ``x̄``, and that ``A`` and ``B`` are non-dimensional.

```math
\begin{align}
    f_c(x) = A_c x^{ν_c} \exp\left(-B_c x^{μ_c} \right),
\end{align}
```
We assume that ``ν_c`` and ``μ_c`` are fixed constants. Our default choice for these parameters are ``ν_c = 1`` and ``μ_c = 1``.

The free parameters for cloud droplets (``A_c``, ``B_c``) can be found analytically by integrating over the assumed
mass distribution to find the prognostic variables
```math
\begin{align}
    N_c = ∫_0^∞ f_c(x) dx, \quad  L_c = ρ_a q_c = ∫_0^∞ x \; f_c(x) dx
\end{align}
```
where ``L_c = ρ_a q_c`` [kg / m$^3$] is the cloud liquid water content, ``ρ_a`` [kg / m$^3$] is the air density, and ``\overline{x}_c = \tfrac{L_c}{N_c}`` [kg] is the mean droplet mass.

!!! details "Derivation of the expressions for ``A_c`` and ``B_c``"

    TODO: Add derivation

Then[^2],
```math
\begin{align}
    B_c = \left(\overline{x}_c \; \frac{Γ\left(\frac{ν_c+1}{μ_c}\right)}{Γ\left(\frac{ν_c+2}{μ_c}\right)}\right)^{-μ_c}, \qquad
    A_c = \frac{μ_c \, N_c \, }{Γ\left(\frac{ν_c+1}{μ_c}\right)} \; B_c^{\frac{ν_c+1}{μ_c}}.
\end{align}
```

[^2]: c.f. Eq. (80) in [SeifertBeheng2006](@cite)

The mean droplet mass is bounded to
``\overline{x}_{c, \text{min}} ≤ \overline{x}_c ≤ \overline{x}_{c, \text{max}}``,
and the number of the distribution is ``N_c = L_c / \overline{x}_c`` with the bounded mean mass,
so that the distribution holds the cloud liquid water content ``L_c``;
see [Bounding the mean particle mass](@ref).

##### Interactions with the P3 scheme
For interactions (e.g. collisions) with frozen particles, as parameterized in the P3 scheme,
bulk rates are computed by integrating over diameter instead of mass.

!!! details "Change of variables between mass (x) and diameter (D)"
    Assuming spherical raindrops, the raindrop mass ``x`` is related to the raindrop diameter ``D`` by
    ```math
    x = k_m D^3= \frac{π}{6} ρ_w D^3,
    ```
    where ``k_m = \tfrac{ρ_w π}{6}``, and ``ρ_w`` is the density of water. In terms of ``x``, we have ``D = k_m^{-1/3} x^{1/3}``. To do a change of variable
    from ``x`` to ``D``, we need to consider the transformation of ``dx`` to ``dD``, which would appear in an integral against ``f``.
    We can calculate ``\tfrac{dx}{dD} = 3k_m D^2`` and thus ``dx = 3k_m D^2 dD``.
    Thus, an integral expression with ``f(x)dx`` becomes
    ```math
    f(x)dx \rightarrow f(x(D)) 3k_m D^2 dD
    ```
    Similarly, starting from an integral expression ``n(D)dD``, in terms of ``x`` we have
    ``dD = \tfrac{1}{3} k_m^{-1/3} x^{-2/3} dx``, so
    ```math
    n(D)dD \rightarrow n(D(x)) \frac{1}{3} k_m^{-1/3} x^{-2/3} dx
    ```

    We remark that if the integration bounds are at ``0`` and ``∞``,  then they remain unchanged by the
    change of variable. For any other bounds, we would need to consider the transformation of the bounds.

The resulting cloud droplet distribution in terms of diameter is
```math
\begin{align}
    n_c(D)
    = f_c(x(D)) \frac{ρ_w π}{2} D^2
    = A_c x(D)^{\nu_c} \exp\left(-B_c x(D)^{\mu_c} \right) 3k_m D^2
\end{align}
```
where ``x(D) = k_m D^3 = \tfrac{π}{6} ρ_w D^3``, and ``ρ_w`` is the density of water. Explicitly written out, we have
```math
\begin{align}
    n_c(D) = 3 A_c k_m^{ν_c + 1} D^{3ν_c + 2} \exp\left(-B_c k_m^{μ_c} D^{3μ_c} \right)
\end{align}
```

!!! note "Undeveloped cloud droplet spectrum"
    In the derivation of the parameterization, it is assumed that the cloud droplet distribution
    ``f_c(x)`` does not contain a significant number of droplets with masses almost equal
    or larger than ``x^*``. This is reffered to as the undeveloped cloud droplet spectrum assumption.
    Similarly the raindrop distribution does not contain a significant number of rain drops
    with masses almost equal or smaller than ``x^*``. These assumptions allow us
    to simplify the calculation of moments of the distributions by integrating from zero to infinity.

#### Raindrops

!!! todo "Notation fixes"
    This section describes the psd in terms of `λ_r`. In the code, we use `D_mean ≡ 1/λ_r`.
    Once this change has percolated through the code, we should use `D_mean` consistently, including in the equations below.

The raindrop number distribution, as a function of diameter ``D`` [m], is assumed to follow an exponential distribution
```math
\begin{align}
    n_r(D) = N_0 \exp\left(- \frac{D}{\overline{D}_r} \right).
\end{align}
```

To find the free parameters ``N_0`` and ``\overline{D}_r``, we write the expressions for the raindrop number density and the raindrop liquid water content:
```math
\begin{align}
    N_r = ∫_0^∞ n_r(D) dD, \quad
    L_r = ρ_a q_r = k_m ∫_0^∞ D^3 \; n_r(D) dD
\end{align}
```
where ``L_r`` [kg / m$^3$] is the raindrop content. The second expression comes from integrating the raindrop distribution against the raindrop mass ``x(D) = k_m D^3 = \tfrac{ρ_w π}{6} D^3``.

!!! details "Derivation of the expressions for N₀ and D̄ᵣ"

    The moments of the exponential distribution are given by
    ```math
    M^k =∫_0^∞ D^k n_r(D) dD = N_0 ∫_0^∞ D^k \exp\left(- \frac{D}{\overline{D}_r} \right) dD = N_0 Γ(k+1) \overline{D}_r^{k+1}.
    ```
    for any ``k>-1``, ``\overline{D}_r > 0``.
    This allows us to solve the integrals above for ``N_0`` and ``\overline{D}_r``:
    ```math
    N_r = N_0 \overline{D}_r, \quad
    L_r = k_m N_0 Γ(4) \overline{D}_r^4
        = 6 k_m N_r \overline{D}_r^3
    ```
    where the last equality uses ``N_0 = N_r / \overline{D}_r``.
    This implies that
    ```math
        N_0            = \frac{N_r}{\overline{D}_r}, \quad
        \overline{D}_r = \left( \frac{L_r}{6 k_m N_r} \right)^{1/3}
                       = \left( \frac{\overline{x}_r}{6 k_m} \right)^{1/3}
                       = \left( \frac{\overline{x}_r}{ρ_w π} \right)^{1/3}
    ```

we find
```math
\begin{align}
    \overline{D}_r
      = \left( \frac{\overline{x}_r}{6 k_m} \right)^{1/3}
      = \left( \frac{\overline{x}_r}{π ρ_w} \right)^\frac{1}{3}, \qquad
    N_0 = \frac{\overline{N}_r}{\overline{D}_r}.
\end{align}
```
where ``\overline{x}_r = L_r / N_r`` is the mean raindrop mass,
bounded as described in [Bounding the mean particle mass](@ref),
and ``\overline{N}_r = L_r / \overline{x}_r`` is the number of the distribution.
This implies a relation between the mean mass and mean diameter
```math
\begin{align}
    \overline{x}_r = 6 k_m \overline{D}_r^3 = ρ_w π \overline{D}_r^3.
\end{align}
```

!!! details "Raindrop distribution in terms of mass"
    To express the raindrop distribution in terms of mass, we use the change of variable machinery from the previous section, noting in particular ``D = k_m^{-1/3} x^{1/3}`` where ``k_m = \tfrac{ρ_w π}{6}``, and ``dD = \tfrac{1}{3} k_m^{-1/3} x^{-2/3} dx``.
    In terms of mass, the distribution is given by
    ```math
    \begin{align*}
        f_r(x)
        &= n(D(x)) \frac{1}{3} k_m^{-1/3} x^{-2/3} \\
        &= \frac{N_0 k_m^{-1/3}}{3} x^{-2/3} \exp\left(- \frac{k_m^{-1/3} x^{1/3}}{\overline{D}_r}\right) \\
        &= \frac{N_r k_m^{-1/3}}{3\overline{D}_r} x^{-2/3} \exp\left(- \frac{k_m^{-1/3} x^{1/3}}{\overline{D}_r}\right) \\
    \end{align*}
    ```
    We identify ``B_r`` by
    ``B_r = \tfrac{k_m^{-1/3}}{\overline{D}_r} = \left(\tfrac{\overline{x}_r}{6}\right)^{-1/3}``.
    This implies that ``A_r = \frac{\overline{N}_r}{3}B_r``.

#### Bounding the mean particle mass

[WackerSeifert2001](@cite) showed that every one- or two-moment scheme
may experience numerical artifacts, especially as ``N → 0`` and ``L → 0``,
which results in ``\overline{x}_r = L_r / N_r`` being ill-defined.
The ill-defined mean mass affects, for example, the bulk rates for sedimentation and evaporation.
[SeifertBeheng2006](@cite) therefore limit the mean mass ``\overline{x}_r``,
and then the intercept ``N_0`` and the slope ``λ_r`` of the raindrop distribution,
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
from 0.044 mm at the separation mass ``x^*`` between cloud and rain
to 1.2 mm at the largest mean drop mass ``\overline{x}_{r, \text{max}}``.
The distribution always holds the mass of the state:
```math
\begin{align}
    \overline{x} &= \min\left(\overline{x}_{\text{max}}, \max\left(\overline{x}_{\text{min}}, \frac{L}{N}\right)\right), \\
    \overline{N} &= \frac{L}{\overline{x}}.
\end{align}
```
The parameters of the distribution follow from ``\overline{x}``
and the bounded number ``\overline{N}``,
so the distribution always holds the water content ``L``.
Where the mean mass lies within its bounds, ``\overline{N} = N``.
The shape of the distribution depends only on ``q / n``,
the specific content over the specific number, and not on the air density.
For raindrops, ``\overline{D}_r = (\overline{x}_r / (π ρ_w))^{1/3}``
and ``N_0 = L_r / (\overline{x}_r \overline{D}_r)``.

The bounded number ``\overline{N}`` scales the distribution,
and the mass rates of the processes are those of the bounded distribution.
A number sink of a process is its fractional loss rate on the bounded distribution
times the number ``N`` of the state,
```math
\begin{align}
    \left. \frac{∂N}{∂t} \right|_p = \frac{N}{\overline{N}} \left. \frac{∂\overline{N}}{∂t} \right|_p,
\end{align}
```
so that a sink removes only particles that exist and vanishes with ``N``.
Number gains that follow from a mass, such as the new raindrops of autoconversion, are not scaled.
Raindrop breakup is a multiple of the self-collection rate ([Raindrops breakup](@ref)),
so it carries the factor ``N / \overline{N}`` of the collisions among the drops of the state,
also where it adds drops.

A species is present where its specific content ``q`` is at least the threshold `ϵ_numerics`,
whatever its number.
Mass without number has the bounded number ``\overline{N} = L / \overline{x}_{max}``,
the particles of the largest mean mass:
its mass rates are continuous as ``N`` goes to zero, and its number sinks vanish.

### Autoconversion

The autoconversion rate can be estimated by looking at variations in the second moment of the particle mass spectrum. Specifically, the sum of variations in the second moment of the cloud droplets and raindrops spectrum equals the variations in the second moment of the particle mass spectrum:
```math
\begin{align}
\frac{\partial Z}{\partial t} = \frac{\partial Z_c}{\partial t} + \frac{\partial Z_r}{\partial t},
\end{align}
```
where ``Z`` represents the second moment, and ``c`` and ``r`` subscripts denote cloud and rain categories respectively. In the early stages of rain evolution, an estimate of the variations in the second moment of the particle mass spectrum is obtained from the stochastic collection equation: ``\tfrac{∂Z}{∂t} ≈ 2k_c L_c M_c^{(3)}``, where ``M_c^{(3)}`` is the third moment of the cloud droplets spectrum. Using these equations, along with computing ``Z_c``, ``M_c^{(3)}``, ``Z_r`` directly by integrating the distribution functions, allows us to derive an equation for the autoconversion rate. To simplify the derivation, we assume that in the initial stage of the rain evolution raindrops have sizes of the order of ``x^*`` and the mean radius of cloud droplets is much less than ``x^*``. This approach yields an approximation of the autoconversion rate in the early stages of rain evolution. The early stage rain evolution assumption is then relaxed by means of a universal function that depends on a process time scale.

The rate of change of rain specific content by autoconversion is finally expressed as
``` math
\begin{equation}
  \left. \frac{∂q_{rai}}{∂t} \right|_\text{acnv}
  = \frac{k_{cc}}{20 \; x^* \; ρ} \frac{(ν+2)(ν+4)}{(ν+1)^2} (q_{lcl} ρ)^2 \overline{x}_c^2 \left(1+\frac{ϕ_\text{acnv}(τ)}{1-τ^2}\right)\frac{ρ_0}{ρ},
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0 = 1.225`` [kg / m$^3$] is the air density at surface conditions,
  - ``k_{cc}`` is the cloud-cloud collection kernel constant,
  - ``ν`` is the cloud droplet gamma distribution parameter,
  - ``x^*`` is the drop mass separating the cloud and rain categories
  - ``\overline{x}_c`` is the cloud droplet mean mass ``q_{lcl} ρ / N_{lcl}``,
    with ``N_{lcl}`` the cloud droplet number density,
    bounded as described in [Bounding the mean particle mass](@ref) and at most ``x^*``.

The function ``ϕ_\text{acnv}(τ)`` is used to correct the autoconversion rate for the undeveloped cloud droplet spectrum and the early stage rain evolution assumptions. This is a universal function which is obtained by fitting to numerical results of the SCE:
```math
\begin{equation}
  ϕ_\text{acnv}(τ) = A τ^a(1-τ^a)^b,
\end{equation}
```
where
  - ``τ = 1 - \tfrac{q_{lcl}}{q_{lcl} + q_{rai}}`` is a dimensionless internal time scale with ``q_{rai}`` being the rain water specific content.

The default free parameter values are:

|   symbol   | default value |
|------------|---------------|
|``ν``       | ``1``         |
|``A``       | ``400``       |
|``a``       | ``0.7``       |
|``b``       | ``3``         |

The rate of change of raindrops number density is
``` math
\begin{equation}
  \left. \frac{∂N_{rai}}{∂t} \right|_\text{acnv}
  = \frac{ρ}{x^*} \left. \frac{d \, q_{rai}}{dt} \right|_\text{acnv},
\end{equation}
```
and the rate of change of liquid water specific content and cloud droplets number density are
``` math
\begin{align}
  \left. \frac{∂q_{lcl}}{∂t} \right|_{acnv}
    = - \left. \frac{∂q_{rai}}{∂t} \right|_{acnv},\\
  \left. \frac{∂N_{lcl}}{∂t} \right|_{acnv}
    = -\frac{N_{lcl}}{\overline{N}_{lcl}} \, 2 \left. \frac{∂N_{rai}}{∂t} \right|_{acnv},
\end{align}
```
where ``\overline{N}_{lcl}`` is the number of the bounded droplet distribution
([Bounding the mean particle mass](@ref)).
!!! note
    The Seifert and Beheng parameterization is formulated for the rate of change of liquid water content ``L = ρ q``. Here, we assume constant ``ρ`` and divide the rates by ``ρ`` to derive the equations for the rate of change of specific contents.

### Accretion
An approximation for the accretion rate is obtained by directly evaluating the integral:
```math
\begin{align}
    \left. \frac{∂q_{rai}}{∂t} \right|_\text{accr} = \frac{1}{ρ} ∫_{x=0}^∞ ∫_{y=0}^∞ f_c(x) f_r(y) K(x,y) x dy dx.
\end{align}
```
Similar to the autoconversion rate, the accretion rate is modified by a universal function. Thus, the rate of change of rain specific content by accretion becomes
```math
\begin{align}
  \left. \frac{∂ q_{rai}}{∂t} \right|_\text{accr} = & \frac{k_{cr}}{ρ} (q_{lcl} ρ) (q_{rai} ρ) ϕ_\text{accr}(τ) \left(\frac{ρ_0}{ρ}\right)^{1/2},\nonumber\\
   = & k_r ρ q_{lcl} q_{rai} ϕ_\text{accr}(τ) \left(\frac{ρ_0}{ρ}\right)^{1/2},
\end{align}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``q_{rai}`` is the rain liquid water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0`` is the air density at surface conditions,
  - ``k_{cr}`` is the cloud-rain collection kernel constant.

The universal function ``ϕ_\text{accr}(τ)`` is used to correct the accretion rate for the assumption of collision efficiency being one. Fitting to numerical solutions of the SCE obtains:
```math
\begin{equation}
  ϕ_\text{accr}(τ) = \left(\frac{τ}{τ+τ_0}\right)^c,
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
  \left. \frac{∂q_{lcl}}{∂t} \right|_\text{accr} = - \left. \frac{∂q_{rai}}{∂t} \right|_\text{accr},\\
  \left. \frac{∂N_{lcl}}{∂t} \right|_\text{accr} = \frac{N_{lcl}}{\overline{N}_{lcl}} \frac{ρ}{\overline{x}_c} \left. \frac{∂q_{lcl}}{∂t} \right|_\text{accr},
\end{align}
```
where ``\overline{x}_c`` is the bounded cloud droplet mean mass
and ``\overline{N}_{lcl} = q_{lcl} ρ / \overline{x}_c`` the number of the bounded distribution,
so that accretion removes droplets of the state,
as described in [Bounding the mean particle mass](@ref).

### Cloud droplet self-collection

An approximation for the self-collection rate of cloud droplets is obtained by the following equation:
```math
\begin{align}
   \left. \frac{∂N_{lcl}}{∂t} \right|_\text{sc}
     &= \left. \frac{∂N_{lcl}}{∂t} \right|_\text{acnv, sc}
      - \left. \frac{∂N_{lcl}}{∂t} \right|_\text{acnv}\nonumber\\
     &= - \frac{1}{2}∫_{x=0}^{∞}∫_{y=0}^{∞} f_c(x) f_c(y) K(x,y) dy dx
        - \left. \frac{∂N_{lcl}}{∂t} \right|_\text{acnv}.
\end{align}
```
Direct evaluation of the integral results in the following approximation of the rate of change of cloud droplets number density due to self-collection
``` math
\begin{equation}
  \left. \frac{∂N_{lcl}}{∂t} \right|_\text{sc}
    = -\frac{N_{lcl}}{\overline{N}_{lcl}} \, k_{cc} \frac{ν + 2}{ν + 1} \frac{ρ_0}{ρ} (q_{lcl} ρ)^2
    - \left. \frac{∂N_{lcl}}{∂t} \right|_\text{acnv},
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0`` is the air density at surface conditions,
  - ``k_{cc}`` is the Long's collection kernel constant,
  - ``ν`` is the cloud droplet gamma distribution parameter,
  - ``\left. \frac{d \, N_{lcl}}{dt} \right|_\text{acnv}`` is the rate of change of cloud droplets number density by autoconversion.

### Raindrop self-collection

An approximation for rate of change of raindrops number density due to self-collection is obtained by directly evaluating the integral:
```math
\begin{align}
    \left. \frac{∂N_{rai}}{∂t} \right|_\text{sc}= -\frac{1}{2} ∫_{x=0}^∞ ∫_{y=0}^∞ f_r(x) f_r(y) K(x,y) dy dx.
\end{align}
```
This yields,
```math
\begin{equation}
  \left. \frac{∂N_{rai}}{∂t} \right|_\text{sc} = -k_{rr} N_{rai} (q_{rai} ρ) \left(1+\frac{κ_{rr}}{B_r} \right)^d \left(\frac{ρ_0}{ρ}\right)^{1/2},
\end{equation}
```
where:
  - ``q_{rai}`` is the rain water specific content,
  - ``ρ`` is the moist air density,
  - ``ρ_0`` is the air density at surface conditions,
  - ``N_{rai}`` is the raindrops number density,
  - ``k_{rr}`` and ``κ_{rr}`` are the rain-rain collection kernel constants.
  - ``B_r`` is the raindrops mass distribution parameter ``B_r = \left(\frac{6}{\overline{x}_r}\right)^{1/3}``.

The default constant value is:

|   symbol   | default value                       |
|------------|-------------------------------------|
|``d``       | ``-5``                              |

!!! note
    In the paper ``d=-9``, which appears to be a typographical error. Evaluating the integral for deriving the self-collection rate results in ``d=-5``.

!!! note
    ``\lambda_r`` follows from the mean drop mass,
    bounded as described in [Bounding the mean particle mass](@ref),
    and the number sink follows the rule of that section.

### Raindrops breakup

Raindrops breakup is modeled by assuming that in a precipitation event coalescence and breakup ultimately reach an equilibrium with a self-similar equilibrium size distribution. As a result, the breakup process can be coupled to raindrops self-collection by the following parameterization

```math
\begin{equation}
  \left. \frac{\partial N_{rai}}{\partial t} \right|_{br} = -[\Phi_{br}(\Delta \overline{D}_r) + 1] \left. \frac{\partial N_{rai}}{\partial t} \right|_{sc},
\end{equation}
```
where ``\Delta \overline{D}_r = \overline{D}_r - \overline{D}_{eq}`` with ``\overline{D}_r`` denoting the mean volume raindrop diameter and ``\overline{D}_{eq}`` being the equilibrium mean diameter. The function ``\Phi_{br}(\Delta \overline{D}_r)`` is given by
```math
  \begin{align}
    \Phi_{br}(\Delta \overline{D}_r) =
    \begin{cases}
    -1, \quad & \overline{D}_r < \overline{D}_{threshold},\\
    k_{br} \Delta \overline{D}_r, \quad & \overline{D}_{threshold} < \overline{D}_r < \overline{D}_{eq},\\
    2 (exp(\kappa_{br} \Delta \overline{D}_r) -1), \quad & \overline{D}_{eq} < \overline{D}_r.
    \end{cases}
  \end{align}
```

The default free parameter values are:

|   symbol                   | default value                       |
|----------------------------|-------------------------------------|
|``k_{br}``                  | ``1000 \, m^{-1}``                  |
|``\kappa_{br}``             | ``2300 \, m^{-1}``                  |
|``\overline{D}_{threshold}``| ``0.35 \times 10^{-3}  \, m``       |
|``\overline{D}_{eq}``       | ``0.9 \times 10^{-3}  \, m``        |

!!! note
    In the paper for ``\overline{D}_{eq} < \overline{D}_r`` the equation ``\Phi_{br}(\Delta \overline{D}_r) = 2 exp(\kappa_{br} \Delta \overline{D}_r) -1`` is given. This equation seems to be missing parentheses, as the equation must be continuous at ``\Delta \overline{D}_r = 0`` as shown in Fig. 2 of the paper.
    TODO: the implementation currently uses ``exp(\kappa_{br} \Delta \overline{D}_r) - 1``, without the factor of 2. Both forms are continuous at ``\Delta \overline{D}_r = 0`` but differ by a factor of 2 in the breakup rate; this discrepancy between the docs and the code remains to be resolved.

### Rain evaporation

The parameterization of rain evaporation is obtained by considering the time scale of evaporation of individual raindrops:
```math
\begin{equation}
  \tau_{eva} = \frac{x_r}{\frac{dx_r}{dt}\bigg|_{eva}} = \frac{x_r}{2 \pi G_{lv}(T, p) S D_r(x_r) F_v(x_r)},
\end{equation}
```
where
```math
\begin{equation}
  G_{lv}(T, p) = \left[\frac{R_v T}{p_{lv}(T) D_v} + \frac{L_{lv}}{K_T T} \left(\frac{L_{lv}}{R_v T}-1\right)\right]^{-1}
\end{equation}
```
with temperature ``T``, thermal conductivity ``K_T``, diffucivity of water vapor ``D_v``, specific gas constant for water vapor ``R_v``, latent heat of evaporation ``L_{lv}`` and liquid-vapor saturation pressure ``p_{lv}``. The ventilation factor is given by ``F_v(x_r) = a_v + b_v N_{Sc}^{1/3} N_{Re}(x_r)^{1/2}`` where ``N_{Sc} = \nu_{air} / D_v`` is the Schmidt number and ``N_{Re}(x_r) = \frac{v_r (x_r) D_r (x_r)}{\nu_{air}}`` is the Reynolds number with kinematic viscosity of air ``\nu_{air}``. The average evaporation rates are obtained from the following integral:
```math
\begin{equation}
  \frac{\partial M_r^k}{\partial t}\bigg|_{eva} = \int_0^\infty \frac{x^k f_r(x)}{\tau_{eva}} dx = 2 \pi G_{lv}(T, p) S \int_0^\infty D_r(x) F_v(x) f_r(x) x^{k-1} dx.
\end{equation}
```
where the superscript ``k`` indicates the moment number, ``k=0`` for number-weighted and ``k=1`` for mass-weighted average. Here in the computation of the evaporation rate, a power-law fall speed is assumed: ``v_r(x) \cong \alpha_r x^{\beta_r} \left(\frac{\rho_0}{\rho}\right)^{\frac{1}{2}}``. Evaluating the integral results in:
```math
\begin{equation}
  \frac{\partial M_r^k}{\partial t}\bigg|_{eva} = 2 \pi G_{lv}(T, p) S \overline{N}_{rai} D_r(\overline{x}_r) \overline{F}_{v,\, k}(\overline{x}_r) \overline{x}_r^{k-1},
\end{equation}
```
for the bounded distribution with the number ``\overline{N}_{rai}``.
The mass rate (``k = 1``) is that of the bounded distribution,
and the number rate (``k = 0``) applies its loss to the drops of the state:
it is ``N_{rai} / \overline{N}_{rai}`` times the rate of the bounded distribution,
which is the expression above with ``N_{rai}`` in place of ``\overline{N}_{rai}``.
where ``\overline{F}_{v,\, k}`` is an average ventilation factor for the ``k``-th moment:
```math
\begin{equation}
\overline{F}_{v,\, k}(\overline{x}_r) = a_{vent,\, k} + b_{vent,\, k} N_{Sc}^{1/3} N_{Re}(\overline{x}_r)^{1/2},
\end{equation}
```
with
```math
\begin{align}
  a_{vent,\, k} &= a_v 6^{2/3-k} \Gamma(3k-1),\\
  b_{vent,\, k} &= b_v 6^{1/2-\beta_r/2-k} \Gamma(3k-1/2+3\beta_r/2).
\end{align}
```

!!! note
    For ``k = 0`` the integral for computing the mean evaporation rate does not converge. In this case it is reasonable to change the lower bound of the integral to ``x=x^*``. The results remain the same except that the Gamma functions in the equations for ``a_{vent,\, 0}`` and ``b_{vent,\, 0}``, which are ``\Gamma(-1)`` and ``\Gamma(-1/2+3\beta_r/2)``, are replaced by the upper incomplete gamma function ``\Gamma(-1, (6 x^* / \overline{x}_r)^{1/3})`` and ``\Gamma(-1/2+3\beta_r/2, (6 x^* / \overline{x}_r)^{1/3})``, respectively. This issue and the suggested workaround are not mentioned in the paper.

The evaporation rate uses the mean raindrop mass,
bounded as described in [Bounding the mean particle mass](@ref).

The default free parameter values are:

|   symbol                   | default value                                   |
|----------------------------|-------------------------------------------------|
|``a_v``                     | ``0.78``                                        |
|``b_v``                     | ``0.308``                                       |
|``\alpha_r``                | ``159 \, m \cdot s^{-1} \cdot kg^{-\beta_r}``   |
|``\beta_r``                 | ``0.266``                                       |

!!! note
    In our implementation we approximate the incomplete gamma function in order to get good
    performance on the GPU. Below we show the evaporation rates for the number concnetration
    and mass using both the exact and approximated gamma function

```@example
include("plots/RainEvaporationSB2006.jl")
```
![](SB2006_rain_evaporation.svg)

### Terminal velocity

The number- and mass-weighted terminal velocities for rain water are obtained by calculating the following integral:
```math
\begin{equation}
  \overline{v}_{r,\, k} = \frac{1}{M_r^k} \int_0^\infty x^k f_r(x) v(x) dx,
\end{equation}
```
where the superscript ``k`` indicates the moment number,  with ``k=0`` for number density and ``k=1`` for mass.

The individual terminal velocity of particles is approximated by
```math
v(D) = \left(\rho_0/\rho\right)^{\frac{1}{2}} [a_R - b_R exp(-c_R D)]
```
where ``a_R``, ``b_R`` and ``c_R`` are free parameters and ``D`` is the particle diameter.
Evaluating the integral results in
```math
\begin{equation}
  \overline{v}_{r,\, k} = \left(\frac{\rho_0}{\rho}\right)^{\frac{1}{2}}\left[a_R - b_R \left(1+\frac{c_R}{\lambda_r}\right)^{-(3k+1)}\right],
\label{eq:SBTerminalVelocity}
\end{equation}
```
where ``\lambda_r`` is the raindrop size distribution parameter (based on diameter):
``\lambda_r = (\pi \rho_w/\overline{x}_r)^{1/3}``.
The mean drop mass ``\overline{x}_r`` is bounded
as described in [Bounding the mean particle mass](@ref).

The terminal velocity given by eq. (\ref{eq:SBTerminalVelocity}) can become negative
for small mean radius values.
The equation for the terminal velocity of a single drop predicts negative values for small drops.
To avoid negative terminal velocities,
or a jump to zero velocity where negative values are replaced by zero,
the integrals run from the radius at which the terminal velocity of a drop is zero to infinity,
which gives the terminal velocity:
```math
\begin{align}
  \overline{v}_{r,\, k} &= \frac{1}{M_r^k} \int_{r_c}^\infty x^k f_r(x) v(x) dx \nonumber\\
  &= \left(\frac{\rho_0}{\rho}\right)^{\frac{1}{2}}\left[a_R \frac{\Gamma(3k+1, 2r_c\lambda_r)}{\Gamma(3k+1)} - b_R \frac{\Gamma(3k+1, 2r_c(\lambda_r + c_R))}{\Gamma(3k+1)} \left(1+\frac{c_R}{\lambda_r}\right)^{-(3k+1)}\right],
\label{eq:SBModifiedTerminalVelocity}
\end{align}
```
where ``r_c = -\ln(a_R / b_R)/(2c_R)``.

The default parameter values are:

|   symbol                   | default value                       |
|----------------------------|-------------------------------------|
|``a_R``                     | ``9.65 \, m \cdot s^{-1}``          |
|``b_R``                     | ``10.3 \, m \cdot s^{-1}``          |
|``c_R``                     | ``600 \, m^{-1}``                   |
|``\overline{x}_{r,\, \min}`` | ``2.6 \times 10^{-10} \, kg``       |
|``\overline{x}_{r,\, \max}`` | ``5 \times 10^{-6}  \, kg``         |

!!! note
    The `SB2006_paper.toml` override file sets ``\overline{x}_{r,\,\min} = 6.54 \times 10^{-11}`` kg,
    the value of [SeifertBeheng2006](@cite),
    for the tests that compare against the paper.

Below are the number-weighted (left) and mass-weighted (right) terminal velocities
  of eq. (\ref{eq:SBModifiedTerminalVelocity}) for random rain contents and numbers.
```@example
include("plots/TerminalVelocity2M.jl")
```
![](2M_terminal_velocity_comparisons.svg)

For cloud liquid droplets in two-moment microphysics schemes, we use the analytical Stokes-regime expression for the terminal velocity of an individual spherical particle:
```math
v(r) = \frac{2}{9} \frac{(\rho_{water} - \rho_{air}) g}{\mu_{air}} r^2
```
with ``\mu_{air} = \rho_{air} \, \nu_{air}`` and assuming constant kinematic viscosity ``\nu_{air}`` in our parameterization.
When droplet sizes follow a gamma distribution (as in Seifert & Beheng 2006), integrating this equation over the size spectrum yields the number- and mass-weighted mean terminal velocities:
```math
\begin{align*}
  \overline{v}_{c,\, k} = \frac{2}{9}\, \left(\frac{3}{4\, \pi\, \rho_{water}}\right)^{2/3}\, \left(\frac{\rho_{water}}{\rho_{air}}-1\right)\, \frac{g}{\nu_{air}}\, \frac{M_{k+2/3}}{M_k}
\end{align*}
```
where
- ``M_i`` is the ``i``-th moment of the droplet size distribution.
- ``k`` is the weighting moment: ``k=0`` for number-mean velocity, ``k=1`` for mass-mean velocity.

For a gamma distribution with shape parameters ``\nu_c`` and ``\mu_c``, the mean terminal velocities can be written analytically as:
```math
\begin{align*}
  \overline{v}_{c,\, k} = \frac{\Gamma(\frac{k+2/3+\nu_c+1}{\mu_c})}{\Gamma(\frac{k+\nu_c+1}{\mu_c})}\left[\frac{\Gamma(\frac{\nu_c+1}{\mu_c})}{\Gamma(\frac{\nu_c+2}{\mu_c})}\right]^{2/3} v_{c,\, k}(\overline{r})
\end{align*}
```
where ``v_{c,\, k}(\overline{r})`` is the fall speed of a particle with mean radius ``\overline{r}``.

For the Chen et al. [Chen2022](@cite) terminal velocity parameterization,
  the number- and mass-weighted group terminal velocities are:
```math
\begin{equation}
  \overline{v_k} = \frac{\int_0^\infty v(D) \, D^k \, n(D) \, dD}
             {\int_0^\infty D^k \, n(D) \, dD}
             = (\phi)^{\kappa} \Sigma_{i} \frac{a_i \lambda^\delta \Gamma(b_i + \delta)}
             {(\lambda + c_i)^{b_i + \delta} \; \Gamma(\delta)},
\end{equation}
```
where $\Gamma$ is the gamma function, $\delta = k + 1$, and
$\lambda$ is the size distribution parameter.
The velocity $\overline{v_k}$ is the number-weighted mean terminal velocity when k = 0,
and the mass-weighted mean terminal velocity when k = 3.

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
  \left. \frac{d \, q_{rai}}{dt} \right|_{acnv} =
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
  \left. \frac{d \, q_{rai}}{dt} \right|_{acnv} = \frac{C \; d^a \; (q_{lcl} \rho)^b \; N_d^c}{\rho}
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
  \left. \frac{d \, q_{rai}}{dt} \right|_{acnv} =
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
  \left. \frac{d \, q_{rai}}{dt} \right|_{acnv} =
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
  \left. \frac{d \, q_{rai}}{dt} \right|_{acnv} =
    \frac{q_{lcl}}{\tau_{acnv,\, 0} \left(\frac{N_d}{100\, cm^{-3}}\right)^{\alpha_{acnv}}}
\end{equation}
```
where:
  - ``q_{lcl}`` is the cloud liquid water specific content,
  - ``N_d`` is the cloud droplet number concentration,
  - ``\tau_{acnv,\, 0}`` is the auto-conversion time scale at ``N_d = 100 cm^{-3}``.

The default free parameter values are:

|   symbol             | default value             |
|----------------------|---------------------------|
|``\tau_{acnv,\, 0}``  | ``1000\ s``               |
|``\alpha_{acnv}``     | ``1``                     |

### Accretion

#### Khairoutdinov and Kogan (2000)

```math
\begin{equation}
  \left. \frac{d \, q_{rai}}{dt} \right|_{accr} =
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
  \left. \frac{d \, q_{rai}}{dt} \right|_{accr} = A \; q_{lcl} \; q_{rai} \; \rho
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
  \left. \frac{d \, q_{rai}}{dt} \right|_{accr} = A \; q_{lcl} \; q_{rai}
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
bounds the specific number ``n`` of a species with the specific content ``q``
by the limits ``[x_{min}, x_{max}]`` of its mean particle mass.
The 2-moment cell step applies it to the state at the start of the step
([2-moment cell step with sedimentation](@ref)),
without an upper limit and with the vapor excess over liquid saturation for cloud droplets,
and with both limits for raindrops.
A species with a content below [`ϵ_numerics`](@ref CloudMicrophysics.Utilities.ϵ_numerics),
about ``2 \times 10^{-13}`` kg/kg in `Float32`, counts as without mass, as in the rates:

| State | Cloud droplets | Raindrops |
|:------|:---------------|:----------|
| mass with fewer particles than ``q / x_{max}``, also without number | ``n = q / x_{c, max}`` | ``n = q / x_{r, max}`` |
| more particles than ``q / x_{min}`` | ``n`` kept | ``n = q / x_{r, min}`` |
| number without mass | ``n`` kept in supersaturated air, else ``0`` | ``0`` |

This bound changes the number of the state.
It differs from the number ``\overline{N}`` of the distribution in [Bounding the mean particle mass](@ref),
which the rates use and which leaves the state unchanged:
the two agree for a species with mass,
except for cloud droplets with more particles than ``q / x_{c, min}``,
whose state number has no upper limit while the distribution keeps its mean mass at least ``x_{c, min}``.

The bounded number is continuous where the number goes to zero:
mass without number takes ``q / x_{max}``, the limit of the bounded number as the number goes to zero.
Where the mass falls below `ϵ_numerics`, it is continuous for cloud droplets in supersaturated air,
which keep their number with and without mass.
Below saturation, cloud droplets without mass are removed, while droplets with a small mass keep their number.
Raindrops without mass are removed as well, at most ``ϵ / x_{r, min}`` of them, about ``10^{-3}`` per kg of air in `Float32`.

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
  The number rates grow with ``n / q``,
  so a number far above the mass can overflow them in single precision.

The scheme does not relax the numbers toward the limits, unlike [Horn2012](@cite).
The relaxation was a regularization with a free timescale:
it left droplets without mass after evaporation for the length of that timescale,
which suppresses activation where a cloud forms again.
Autoconversion, rain breakup and sedimentation limit the mean mass of a heavy population.
The bound at the start of each step brings a state outside the limits back within them.

The end state of a step can lie outside the limits:
self-collection raises the mean mass of a cloud whose mean mass is close to ``x_{c, max}``,
and rain evaporation, which removes drops and mass at different relative rates,
moves the mean drop mass across a limit:
above ``x_{r, max}`` where it removes large drops faster than their mass,
or below ``x_{r, min}`` where it removes small drops more slowly than their mass.
The bound at the start of the next step then changes the number,
by an amount that depends on the step width.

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
