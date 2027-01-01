# P3 Scheme

The `P3Scheme.jl` module implements the predicted particle properties (P3) scheme for ice-phase microphysics developed by
  [MorrisonMilbrandt2015](@cite). The P3 scheme is a 2-moment, bulk scheme involving a single ice-phase category with 4
  degrees of freedom: total ice content, rime content, rime volume, and number concentration. Traditionally, cloud ice
  microphysics schemes use various predefined categories (such as ice, graupel, or hail) to represent ice modes, but the
  P3 scheme sidesteps the problem of prescribing transitions between ice categories by adopting a single ice category and
  evolving its properties. This simplification aids in attempts to constrain the scheme's free parameters.

The prognostic variables are:

| Variable            | Units         | Description                                        |
|:--------------------|:--------------|:---------------------------------------------------|
| $N_\mathrm{ice}$    | m$^{-3}$      | number concentration                               |
| $L_\mathrm{ice}$    | kg m$^{-3}$   | total ice particle mass content                    |
| $L_\mathrm{rim}$    | kg m$^{-3}$   | rime mass content                                  |
| $B_\mathrm{rim}$    | m$^3$ m$^{-3}$ | rime volume (volume of rime per total air volume) |

From these, we derive the following rime quantities:
 -  $F_{rim} = \frac{L_{rim}}{L_{ice}}$, the rime mass fraction,
 -  $ρ_{rim} = \frac{L_{rim}}{B_{rim}}$, the rime density.

!!! note "Change of symbol convention"
    The original paper [MorrisonMilbrandt2015](@cite) uses the symbol ``q`` to denote the mass of a tracer per volume of air
    (named mass mixing ratio). In our documentation of the 1-moment and 2-moment schemes we used ``q`` to denote the mass
    of a tracer per mass of air (specific content). To keep the notation consistent between the 1,2-moment schemes
    and P3, and to highlight the difference between normalizing by air mass or volume, we denote the mass of a tracer per
    volume of air as ``L`` (named content).

## [Assumed particle size relationships](@id P3-assumed-particle-size-relationships)

The mass ``m`` and projected area ``A`` of particles as a function of maximum particle dimension ``D`` are piecewise
  functions with variable thresholds described by the following table,

| Particle properties                  | Size condition        | Rime condition | m(D) relation                         |    A(D) relation                                 |
|:-------------------------------------|:----------------------|:------------------------|:-----------------------------|:-------------------------------------------------|
|small, spherical ice                  | $D < D_{th}$          |                | $\frac{π}{6} ρ_i D^3$                 | $\frac{π}{4} D^2$                                |
|large, unrimed ice                    | $D_{th} < D$          | $L_{rim} = 0$  | $α_{va} D^{β_{va}}$                   | $γ D^{σ}$                                        |
|dense nonspherical ice                | $D_{th} < D < D_{gr}$ | $L_{rim} > 0$  | $α_{va} D^{β_{va}}$                   | $γ D^{σ}$                                        |
|graupel (completely rimed, spherical) | $D_{gr} < D < D_{cr}$ | $L_{rim} > 0$  | $\frac{π}{6} ρ_g D^3$                 | $\frac{π}{4} D^2$                                |
|partially rimed ice                   | $D_{cr} < D$          | $L_{rim} > 0$  | $\frac{α_{va}}{1-F_{rim}} D^{β_{va}}$ | $w \frac{π}{4} D^2 + (1-w) \, γ D^{σ}$           |

where $D_{th}$, $D_{gr}$, $D_{cr}$, and $ρ_g$ are determined by relations below; $ρ_i$, $β_{va}$, $α_{va}$, $γ$, and $σ$ are fixed.

The weight ``w`` of the area of graupel for partially rimed ice is the position of the mass of the particle between the masses of unrimed ice and of graupel with the same ``D``:
```math
w = \frac{\frac{α_{va}}{1-F_{rim}} D^{β_{va}} - α_{va} D^{β_{va}}}{\frac{π}{6} ρ_g D^3 - α_{va} D^{β_{va}}}.
```
It is 1 at ``D_{cr}``, where the particle has the mass of graupel, and decreases with ``D``.
The P3 Fortran code uses the same weight, while [MorrisonMilbrandt2015](@cite) use the rime fraction.
With the weight ``w``, the area is continuous at ``D_{cr}``, as the mass is.

!!! details "Symbol definitions"
    | Symbol    | Value                                   | Units                    | Description                                                                                                                                                        |
    |:----------|:----------------------------------------|:-------------------------|:-------------------------------------------------------------------------------------------------------------------------------------------------------------------|
    | $D_{th}$  |                                         | $\text{m}$               | small, spherical ice threshold                                                                                                                                     |
    | $D_{gr}$  |                                         | $\text{m}$               | graupel threshold                                                                                                                                                  |
    | $D_{cr}$  |                                         | $\text{m}$               | partially rimed ice threshold                                                                                                                                      |
    | $ρ_i$     | 916.7                                   | $\text{kg m}^{-3}$       | cloud ice density                                                                                                                                                  |
    | $ρ_g$     |                                         | $\text{kg m}^{-3}$       | bulk density of graupel                                                                                                                                            |
    | $ρ_{rim}$ |                                         | $\text{kg m}^{-3}$       | rime density                                                                                                                                                       |
    | $ρ_d$     |                                         | $\text{kg m}^{-3}$       | bulk density of unrimed ice                                                                                                                                        |
    | $F_{rim}$ |                                         | --                       | rime mass fraction                                                                                                                                                 |
    | $β_{va}$  | 1.9                                     | --                       | dimensionless parameter from [BrownFrancis1995](@cite) (based on measurements of vapor diffusion and aggregation in midlatitude cirrus)                            |
    | $α_{va}$  | 0.0121                                  | $\text{kg m}^{-β_{va}}$  | coefficient of the mass law of [BrownFrancis1995](@cite) for the maximum dimension, converted from that for the mean dimension (0.0185) by [Hogan2012](@cite) |
    | $γ$       | $0.2285 \; 10^{2σ - 4}$                 | $\text{m}^{2-σ}$         | parameter modified for units, fit from aggregates of side planes, columns, bullets, and planar polycrystals; see Table 1 in [Mitchell1996](@cite)                  |
    | $σ$       | 1.88                                    | --                       | dimensionless parameter fit from aggregates of side planes, columns, bullets, and planar polycrystals; see Table 1 in [Mitchell1996](@cite)                        |


The first threshold, $D_{th}$, is solely determined by the free parameters:
```math
D_{th} = \left( \frac{π ρ_i}{6α_{va}} \right)^{\frac{1}{β_{va} - 3}}
```
The remaining thresholds: $D_{gr}$, $D_{cr}$, as well as the bulk density of graupel $ρ_g$, and the bulk density of the unrimed part $ρ_d$ form a system of equations:

```math
\begin{align*}
  D_{gr}  &= \left( \frac{6α_{va}}{π ρ_g} \right)^{\frac{1}{3 - β_{va}}} \\
  D_{cr}  &= \left[ \left(\frac{1}{1-F_{rim}} \right) \frac{6 α_{va}}{π ρ_g} \right]^{\frac{1}{3 - β_{va}}} \\
  ρ_g     &= ρ_{rim} F_{rim} + (1 - F_{rim}) ρ_d \\
  ρ_d     &= \frac{6α_{va}(D_{cr}^{β_{va} - 2} - D_{gr}^{β_{va} - 2})}{π \ (β_{va} - 2)(D_{cr}-D_{gr})}
\end{align*}
```

Unlike (REFS), which solve the system of equations with iterative methods, we here derive an analytical solution for $ρ_d$ in terms of $ρ_{rim}$ and $F_{rim}$.

!!! details "Click here to see the derivation"
    To derive the expression for $ρ_d$ we first observe that $D_{cr}$ is proportional to $D_{gr}$,

    ```math
    D_{cr}
      = (1 - F_{rim})^{-1/(3 - β_{va})} \left( \frac{6 α_{va}}{π ρ_g} \right)^{1/(3 - β_{va})}
      = (1 - F_{rim})^{-1/(3 - β_{va})} D_{gr}
      ≡ k D_{gr},
    ```
    where we define $k ≡ (1 - F_{rim})^{-1/(3 - β_{va})}$. This implies $k^{β_{va} - 2} = (1 - F_{rim})k$.
    It can also be shown that
    ```math
    \frac{6α_{va}}{π}D_{gr}^{β_{va} - 2} = ρ_g D_{gr}.
    ```
    We now rewrite terms in the numerator and denominator of the expression for $ρ_d$,

    ```math
    \begin{align*}
    D_{cr} - D_{gr} &= (k - 1) D_{gr} \\
    %
    \frac{6α_{va}}{π} \left[ D_{cr}^{β_{va} - 2} - D_{gr}^{β_{va} - 2} \right]
      &= \frac{6α_{va}}{π} \left[ (k^{β_{va} - 2} - 1) D_{gr}^{β_{va} - 2} \right]
       = ((1 - F_{rim})k - 1) ρ_g D_{gr}.
    \end{align*}
    ```
    Then, we substitute these expressions into the equation for $ρ_d$ (above), to obtain,
    ```math
    \begin{align*}
    ρ_d &= \frac{((1 - F_{rim}) k - 1) ρ_g D_{gr}}{(β_{va} - 2)(k - 1)D_{gr}} \\
      &= \frac{((1 - F_{rim}) k - 1)}{(β_{va} - 2)(k - 1)} ( ρ_{rim} F_{rim} + (1 - F_{rim}) ρ_d )
    \end{align*}
    ```
    and rearrange to obtain the expression for $ρ_d$ below.

We obtain the following expression for $ρ_d$
```math
ρ_d = \frac{
  ρ_{rim} F_{rim}
}{
  \frac{(β_{va} - 2)(k - 1)}{(1 - F_{rim}) k - 1} - (1 - F_{rim})
}
```

!!! details "Click here to see a numerically stable form"
    Evaluated directly, this expression loses accuracy as ``F_{rim} → 0``. In that limit ``k → 1`` and
    ``(1 - F_{rim}) k → 1``, so the ratio ``(k - 1) / ((1 - F_{rim}) k - 1)`` is ``0/0``. In `Float32` the
    resulting cancellation drives the computed ``ρ_d``, and therefore ``ρ_g``, negative. We rewrite the
    expression so that the cancellation is removed.

    Let ``F_u = 1 - F_{rim}`` be the unrimed fraction, let ``ℓ = \log F_u``, and let ``p = 1 / (3 - β_{va})``,
    so that ``k = F_u^{-p}`` and ``(1 - F_{rim}) k = F_u^{1 - p}``.
    Every power of the form ``F_u^a - 1`` is equal to ``e^{aℓ} - 1``.
    We write these powers through the relative exponential functions

    ```math
    E_1(a) = \frac{e^{aℓ} - 1}{aℓ} = \mathrm{exprel}_1(aℓ), \qquad
    E_2(a) = \frac{e^{aℓ} - 1 - aℓ}{(aℓ)^2} = \mathrm{exprel}_2(aℓ),
    ```

    both of which stay finite and accurate as ``ℓ → 0``.
    Using ``β_{va} - 2 = -(1 - p) / p``, the denominator of ``ρ_d`` becomes ``E_1(-p) / E_1(1 - p) - F_u``.
    Both the numerator ``ρ_{rim} F_{rim}`` and the denominator are proportional to ``ℓ`` as ``F_{rim} → 0``,
    so we factor ``ℓ`` out of each.
    With ``F_{rim} = -ℓ\,E_1(1)`` and ``E_1(-p) - E_1(1 - p) = ℓ\,[-p\,E_2(-p) - (1 - p)\,E_2(1 - p)]``,
    the denominator is ``ℓ\,G / E_1(1 - p)`` with

    ```math
    G = \big[-p\,E_2(-p) - (1 - p)\,E_2(1 - p)\big] - E_1(1 - p)\,E_1(1),
    ```

    which tends to ``-3/2`` as ``F_{rim} → 0``. The factor ``ℓ`` cancels, and we are left with

    ```math
    ρ_d = -\frac{ρ_{rim}\,E_1(1)\,E_1(1 - p)}{G}.
    ```

    This form has no subtraction of nearly equal numbers, so it stays accurate in `Float32`, and ``ρ_g``
    stays positive for every physical input without any clipping. The functions ``\mathrm{exprel}_1`` and
    ``\mathrm{exprel}_2`` (implemented by the internal `exprel` function) use a Taylor series at small
    arguments, where the closed forms would themselves cancel.

    The figure below shows the relative error of ``ρ_g`` in `Float32`, against a reference computed in
    `BigFloat`, for both the direct evaluation and this rewrite. The direct form is order-one wrong at small
    rime fractions and only reaches `Float32` precision near ``F_{rim} = 0.35``, while the rewrite stays at
    the precision floor across the whole range.

    ```@example
    include("plots/P3RhoDStability.jl")

    nothing # hide
    ```
    ![](P3RhoDStability.svg)

Given $ρ_d$, we can obtain $ρ_g$, $D_{gr}$, and $D_{cr}$ using the expressions above. Depending on the value of $ρ_{rim}$ and $F_{rim}$,
  these thresholds and densities obtain a range of values, as shown in the plot below.

```@example
include("plots/P3Thresholds.jl")

nothing # hide
```
![](P3Thresholds.svg)

Below we show the ``m(D)`` and ``A(D)`` regimes, as Figures 1 (a) and (b) of [MorrisonMilbrandt2015](@cite) do.
The values differ from theirs because of the coefficient ``α_{va}`` and the weight ``w`` of the area of partially rimed ice.
We also show the density as a function of ``D``.
Note that because graupel is completely filled with rime, the density (``ρ_g``) is independent of ``D`` between ``D_{gr}`` and ``D_{cr}``.
Following [MorrisonMilbrandt2015](@cite), for nonspherical particles ``ρ_{ice}`` is assumed to be equal to the mass of the particle
  divided by the volume of a sphere with the same particle size.

```@example
include("plots/P3SchemePlots.jl")

nothing # hide
```
![](P3Scheme_relations.svg)

## Assumed particle size distribution

Following [MorrisonMilbrandt2015](@cite), the scheme assumes a gamma distribution for the concentration of ice particles
 per unit volume based on particle size measurements obtained by [Heymsfield2003](@cite) in tropical and midlatitude
 ice clouds and implemented by [MorrisonGrabowski2008](@cite):

```math
N'(D) = N_{0} D^μ e^{-λ D}
```
with

| Symbol | Units | Description |
|:-------|:------|:------------|
| $N'$ | m$^{-4}$ | number concentration per diameter interval |
| $D$ | m | maximum particle dimension |
| $N_0$ | m$^{-4 - μ}$ | intercept parameter |
| $μ$ | - | shape parameter |
| $λ$ | m$^{-1}$ | slope parameter |

The model predicted ice number concentration, $N_\mathrm{ice}$, and ice content, $L_\mathrm{ice}$, are defined as
```math
\begin{align*}
N_\mathrm{ice} &= \int_{0}^{∞}      N'(D) \mathrm{d}D \\
L_\mathrm{ice} &= \int_{0}^{∞} m(D) N'(D) \mathrm{d}D
\end{align*}
```

To close the system of equations, it has been customary (e.g. [MorrisonMilbrandt2015](@cite)) to assume $μ$ to be a function of $λ$, $μ = μ(λ)$.

## [Calculating shape parameters](@id P3-shape-parameters)

Given the system

```math
\begin{cases}
    N_\mathrm{ice} &= N_0 ∫_{0}^{∞}      D^μ e^{-λD}\ \mathrm{d}D \\
    L_\mathrm{ice} &= N_0 ∫_{0}^{∞} m(D) D^μ e^{-λD}\ \mathrm{d}D \\
    % μ &= 0.00191 λ^{0.8} - 2 \\
\end{cases}
```

we seek to solve for $N_0$ and $λ$. This is most conveniently achieved by first solving for $λ$, then obtain $N_0$ by
  rewriting the first equation. For numerical stability, we compute $\log \left( L_\mathrm{ice} \big/ N_\mathrm{ice} \right)$
  and solve for $λ$ using a root-finding algorithm for the expression:

```math
0
% = \log\left(\frac
%     {∫_{0}^{∞} m(D) D^μ e^{-λD}\ \mathrm{d}D}
%     {∫_{0}^{∞} D^μ e^{-λD}\ \mathrm{d}D}
% \right)
% - \log\left(\frac{L_\mathrm{ice}}{N_\mathrm{ice}}\right)
= \log\left( ∫_{0}^{∞} m(D) D^μ e^{-λD}\ \mathrm{d}D \right)
- \log\left( ∫_{0}^{∞} D^μ e^{-λD}\ \mathrm{d}D \right)
- \log\left(\frac{L_\mathrm{ice}}{N_\mathrm{ice}}\right)
```

The construction of the size distribution limits the mean particle mass before the solve.
The limited mean mass replaces $L_\mathrm{ice} / N_\mathrm{ice}$ in this equation,
and the number of the distribution can then differ from $N_\mathrm{ice}$,
see [P3 ice as a category of particles](@ref P3-category).
The limits are
- the mass of a newly nucleated crystal, a solid ice sphere of diameter $D_\mathrm{nuc}$,
- a largest mean mass, by default $10^{-4}$ kg.

The solve searches from $\log λ = 2$ to the slope of solid spheres with the same mean mass and the largest $μ$.
With the default parameters, the root lies in this interval:
- Unrimed ice with $\log λ = 2$ has a mean mass of about $5 × 10^{-4}$ kg,
  above the largest one, and rimed ice has more.
- A slope above the interval would need ice that is denser than solid ice.

Some of the gamma functions used to evaluate $\log λ$ do not have analytical derivatives, so $\log λ$ is treated as a constant with respect to the state when using automatic differentiation.
With a quadrature rule, the slope is solved for once, when the [size distribution](@ref P3-category) is built.
[Lookup tables](@ref P3-lookup-tables) need no slope.

!!! details "Computing Distribution Integrals Using Gamma Functions"
    The integrals presented above can be evaluated analytically using the Gamma function family. Here we present the key
      formulas and their numerical implementation.

    ##### Core Definitions
    The Gamma function is defined as
    ```math
    Γ(a) = ∫_0^∞ t^{a-1} e^{-t}\ \mathrm{d}t.
    ```
    For partial intervals, we use the upper incomplete Gamma function,
    ```math
    Γ(a,x) = ∫_x^∞ t^{a-1} e^{-t}\ \mathrm{d}t
    ```

    ##### Analytical Solutions
    Given a power law mass-diameter relationship $m(D)$, the key integrals resolve to
    ```math
    \begin{align*}
    ∫_0^∞ D^μ e^{-λD}\ \mathrm{d}D &= \frac{Γ(μ+1)}{λ^{μ+1}} \\
    ∫_0^∞ (aD^b) D^μ e^{-λD}\ \mathrm{d}D &= a \frac{Γ(b+μ+1)}{λ^{b+μ+1}} \\
    ∫_{D_1}^{D_2} (aD^b) D^μ e^{-λD}\ \mathrm{d}D &= \frac{a}{λ^{b+μ+1}} \Big( Γ(b+μ+1,λD_1) - Γ(b+μ+1,λD_2) \Big)
    \end{align*}
    ```

    ##### Numerical Implementation
    For numerical stability, we compute these integrals in log space. The regularized Gamma functions
      $p(a,x)=\frac{1}{Γ(a)}\int_0^x t^{a-1} e^{-t}\ \mathrm{d}t$ and $q(a,x)=1-p(a,x)$ help us evaluate the incomplete Gamma functions:
    ```math
    \begin{align*}
    \log\left( ∫_{0}^{∞} D^μ e^{-λD}\ \mathrm{d}D \right) &= \log\Big( Γ(μ+1,λx) \Big) - (μ+1)\log(λ) \\
    \log\left( ∫_{D_1}^{D_2} (aD^b) D^μ e^{-λD}\ \mathrm{d}D \right) &= \log(a) - (b+μ+1)\log(λ) + \log\Big(Γ(b+μ+1)\Big) \\
    &\quad + \log\Big( q(b+μ+1,λD_1) - q(b+μ+1,λD_2) \Big)
    \end{align*}
    ```
    We define this latter integral as
    ```math
    G(D_1,D_2,a,b,μ,λ) ≡ \log\left( ∫_{D_1}^{D_2} (aD^b) D^μ e^{-λD}\ \mathrm{d}D \right),
    ```

    The integral of $m(D) N'(D)$ can be computed using the following function definitions, $G_i$:

    | Particle properties                  | Size condition        | Rime condition | m(D) relation                         | $G_i$ definition                                                    |
    |:-------------------------------------|:----------------------|:---------------|:--------------------------------------|:--------------------------------------------------------------------|
    |small, spherical ice                  | $D < D_{th}$          |                | $\frac{π}{6} ρ_i D^3$                 | $G_1 = G\left(0,D_{th},\frac{π}{6} ρ_i,3,μ,λ\right)$                |
    |large, unrimed ice                    | $D_{th} < D$          | $L_{rim} = 0$  | $α_{va} D^{β_{va}}$                   | $G_2 = G\left(D_{th},∞,α_{va},β_{va},μ,λ\right)$                    |
    |dense nonspherical ice                | $D_{th} < D < D_{gr}$ | $L_{rim} > 0$  | $α_{va} D^{β_{va}}$                   | $G_3 = G\left(D_{th},D_{gr},α_{va},β_{va},μ,λ\right)$               |
    |graupel (completely rimed, spherical) | $D_{gr} < D < D_{cr}$ | $L_{rim} > 0$  | $\frac{π}{6} ρ_g D^3$                 | $G_4 = G\left(D_{gr},D_{cr},\frac{π}{6} ρ_g,3,μ,λ\right)$           |
    |partially rimed ice                   | $D_{cr} < D$          | $L_{rim} > 0$  | $\frac{α_{va}}{1-F_{rim}} D^{β_{va}}$ | $G_5 = G\left(D_{cr},∞,\frac{α_{va}}{1-F_{rim}},β_{va},μ,λ\right)$  |

    Let LSE denote the log-sum-exp operation: $\mathrm{LSE}(x_1,\ldots,x_n) = \log\sum_{i=1}^n \exp(x_i)$. Then,

    - If $L_\mathrm{rim} = 0$:

    ```math
    \log ∫_{0}^{∞} m(D) D^μ e^{-λD}\ \mathrm{d}D = \mathrm{LSE}(G_1, G_2)
    ```

    -  If $L_\mathrm{rim} > 0$:

    ```math
    \log ∫_{0}^{∞} m(D) D^μ e^{-λD}\ \mathrm{d}D = \mathrm{LSE}(G_1, G_3, G_4, G_5)
    ```

    The LSE operation is computed in a numerically stable manner using the `logsumexp` function from the `LogExpFunctions.jl` package.


### Parameterizations for the slope parameter $μ$

#### $μ$ as a power law in $λ$

The de-facto standard parameterization for $μ$ as a function of $λ$ is a power law on the form

```math
μ = a λ^b - c
```

typically with lower and upper limiters. In [MorrisonMilbrandt2015](@cite), the following coefficients and limiting behavior are used:

```math
μ = \begin{cases}
    0 & \text{if } μ < 0 \\
    0.00191 λ^{0.8} - 2 & \text{if } 0 ≤ μ ≤ 6 \\
    6 & \text{if } μ > 6
\end{cases}
```
This hard-limited form is compared here with the smooth form, `SmoothSlopePowerLaw`, which `ParametersP3` uses by default:

```@example
include("plots/P3SlopeParameterizations.jl")

nothing # hide
```
![](P3SlopeParameterizations_slope_laws.svg)

The vertical lines mark the transitions in the hard-limited relation.

For the ice state shown here, the hard limits give three solutions for $\lambda$ at the same $\log(L/N)$.
The smooth form gives one solution.
The left panel marks the roots of each shape residual, and the right panel shows the corresponding number distributions $N'(D)$.

![](P3SlopeParameterizations_multiple_solutions.svg)

The smooth form replaces the hard limits with smooth transitions, because the lower limit can make $\log(L/N)$ nonmonotonic in $\lambda$.

#### $μ$ as a constant

An alternative parameterization for $μ$ is a constant value:

```math
μ = μ_{const}
```

## [P3 ice as a category of particles](@id P3-category)

P3 describes all ice with one [`ParticleCategory`](@ref CloudMicrophysics.Parameters.ParticleCategory), as the 2-moment scheme does for the cloud droplets and the raindrops:

| | Cloud droplets and raindrops | P3 ice |
| :--- | :--- | :--- |
| Particle of the category | [`SphericalParticle`](@ref CloudMicrophysics.Parameters.SphericalParticle) | [`IceParticleLaw`](@ref CloudMicrophysics.Parameters.IceParticleLaw) |
| Particle for given moments | the same | [`IceParticle`](@ref CloudMicrophysics.P3Scheme.IceParticle), with the rime mass fraction and the rime density |
| Shape | constant power exponent, tail exponent and scaled slope | [`GammaShape`](@ref CloudMicrophysics.Parameters.GammaShape) with the tail exponent 1, and the power exponent ``μ`` and the scaled slope from the state |
| Moments | ``L``, ``N`` | ``L``, ``N``, ``L_{rim}``, ``B_{rim}`` |
| Slope ``λ`` from the mean mass | in closed form | from a solve |

A [`SizeDistribution`](@ref CloudMicrophysics.SizeDistributions.SizeDistribution) has the mean particle mass ``\overline{m}``,
which is ``L / N`` within the limits of the category, and the number ``\tilde{N} = L / \overline{m}``.
``D`` is the maximum dimension of a particle.
A solid ice sphere of the mass ``m`` has the diameter
```math
D_{eq}(m) = \left(\frac{6 m}{π ρ_i}\right)^{1/3},
```
and ``D_{eq}``, without an argument, is the diameter for the mean particle mass ``\overline{m}``.
It follows from the moments without a solve.

The number ``\tilde{N}`` and the diameter ``D_{eq}`` are the scales of the distribution,
as for the [drops](@ref drop-categories):
```math
N'(D) = \frac{\tilde{N}}{D_{eq}} \, \hat{N}'(\hat{D}),
\qquad
\hat{D} = \frac{D}{D_{eq}}.
```
The normalized distribution ``\hat{N}'`` has the scaled slope ``\hat{λ} = λ D_{eq}`` and the power exponent ``μ(λ)``.
The function [`normalized_distribution`](@ref CloudMicrophysics.SizeDistributions.normalized_distribution) returns ``\hat{N}'``.
``\hat{λ}`` follows from the condition that the average mass of the particles is ``\overline{m}``.
It depends on ``D_{eq} / D_{th}``, ``F_{rim}`` and ``ρ_{rim} / ρ_i``.
The size threshold ``D_{th}`` is a constant of the category,
while ``D_{gr}`` and ``D_{cr}`` depend on the rime of the state.
Where ``D_{eq}`` is far below ``D_{th}``,
all particles are solid spheres and ``\hat{N}'`` does not depend on the state, as for drops.

The multi-category version of P3 has several populations of this one category, called "free categories" in the literature.
Each population has its own `SizeDistribution`.

```@example P3-category
import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.SizeDistributions as SD

toml_dict = CP.create_toml_dict(Float64)
mp = CMP.Microphysics2MParams(toml_dict; with_ice = true)  # 2-moment scheme with P3 ice
rule = mp.integration  # quadrature rule for the integrals over the ice

# mass [kg/m³], number [1/m³], rime mass [kg/m³] and rime volume [m³/m³] per volume of air
moments = (; L = 3e-4, N = 2e4, L_rim = 1.5e-4, B_rim = 5e-7)
d = SD.SizeDistribution(mp.ice, moments, rule)
N̂′ = SD.normalized_distribution(d)
(; D_eq = SD.equivalent_diameter(d), N̂′.μ, N̂′.λ̂, D_mean = SD.mean_diameter_power(d, 1))
```

With a quadrature rule as its last argument, `SizeDistribution` solves for the slope once and stores ``\hat{N}'``.
The rates take the distribution and the rule:

```@example P3-category
ρₐ = 1.0  # air density [kg/m³]
P3.ice_terminal_velocities(d, ρₐ, rule)  # mean fall speeds [m/s]
```

A size distribution that is built with [lookup tables](@ref P3-lookup-tables) in place of the rule has no slope,
because the tables need only its number, its mean mass and its rime.
For ice mass without number, the particles have the largest mean mass, as for liquid.

## [Terminal Velocity](@id P3-terminal-velocity)

By default, we use the Chen et al. [Chen2022](@cite) velocity parameterization,
  see [here](https://clima.github.io/CloudMicrophysics.jl/dev/TerminalVelocity.html#Chen-et.-al.-2022) for details.
It describes a spheroid by its volume-equivalent diameter, its density and its aspect ratio.
A P3 particle is described by its maximum dimension ``D``, its mass ``m_i(D)`` and its projected area ``a_i(D)``.
The functions `ice_mass(regimes, D)` and `ice_area(regimes, D)` return the mass and the area,
with the size thresholds `regimes` of the ice from [`size_regimes`](@ref CloudMicrophysics.P3Scheme.size_regimes).

The particle falls as an oblate spheroid of solid ice, of density ``ρ_i``, with the same mass and the same projected area.
[Chen2022](@cite) define the density as the mass of the particle divided by the volume of the spheroid that encloses it.
The mass and the projected area do not give the thickness of that spheroid, while they determine the spheroid of solid ice completely.
Its volume-equivalent diameter is ``D_{eq}(m_i)``, the diameter of the solid ice sphere with the mass of the particle,
which `solid_ice_diameter(regimes, D)` returns.
With the fall speed ``v_\mathrm{Chen}`` of [Chen2022](@cite) and the aspect ratio ``ϕ`` of the spheroid, the fall speed of the particle is
```math
v(D) = ϕ^{1/3} \, v_\mathrm{Chen}\big(D_{eq}(m_i), ρ_i, ρ_a\big).
```
``D_{eq}(m_i)`` equals ``D`` for small spherical ice only.
Unrimed ice of ``D = 3`` mm has ``D_{eq}(m_i) ≈ 0.74`` mm and falls at about 1.0 m/s at ``ρ_a = 1`` kg/m³.

### Aspect ratio

The spheroid has the equatorial diameter ``2\sqrt{a_i/π}`` and the polar diameter ``2ϕ\sqrt{a_i/π}``.
Its mass ``ρ_i \frac{π}{6} D_{eq}(m_i)^3 = \frac{4}{3} ρ_i ϕ \, a_i^{3/2} / \sqrt{π}`` equals ``m_i``, which gives the aspect ratio
```math
ϕ = \frac{3 \sqrt{π}\, m_i}{4\, ρ_i\, a_i^{3/2}}.
```

Small spherical ice (``D < D_{th}``) has ``ϕ = 1``.
Graupel (``D_{gr} ≤ D < D_{cr}``) has the area of a sphere and the density ``ρ_g``, so that ``ϕ = ρ_g / ρ_i``.
For unrimed ice above ``D_{th}``, ``ϕ`` decreases with ``D``.
It is below 1 for ice larger than about 0.2 mm, whose fall speed the factor ``ϕ^{1/3}`` reduces.

!!! note "Sizes with ``ϕ > 1`` above ``D_{th}``"
    ``ϕ`` exceeds 1 from ``D_{th}`` (about 0.07 mm), where it is largest (about 2.6), to about 0.2 mm.
    The projected area drops at ``D_{th}`` from the spherical law ``(π/4) D^2`` to the nonspherical law ``γ D^σ``, while the mass is continuous.
    An area law that is continuous at ``D_{th}`` would remove these sizes.

The figure below shows the aspect ratio for different particle size regimes.
```@example
include("plots/P3AspectRatioPlot.jl")

nothing # hide
```
![](P3Scheme_aspect_ratio.svg)

### Fall speed from the Best number

The P3 scheme of [MorrisonMilbrandt2015](@cite) uses the ice fall speed of [MitchellHeymsfield2005](@cite).
This fall speed follows from the mass ``m_i(D)`` and the projected area ``a_i(D)`` through the Best number ``X``:
```math
X = \frac{2\, m_i\, g\, D^2}{a_i\, ρ_a\, ν^2},
\qquad
\mathrm{Re} = \frac{δ_0^2}{4} \left( \sqrt{1 + \frac{4 \sqrt{X}}{δ_0^2 \sqrt{C_0}}} - 1 \right)^2,
\qquad
v(D) = \frac{ν\, \mathrm{Re}}{D},
```
with ``δ_0 = 5.83``, ``C_0 = 0.6`` and the kinematic viscosity ``ν = η / ρ_a``.
The dynamic viscosity ``η`` is constant, with its value of ``1.615 × 10^{-5}`` Pa s at 253.15 K, so that the lookup tables need no temperature axis.
By the formula of Sutherland, ``η ∝ T^{3/2} / (T + 110.4 \, \mathrm{K})``, this value is 6% too small at 273.15 K, 7% too large at 233.15 K and 15% too large at 213.15 K.
At a given air density, the fall speed is then at most 7% too high at 273.15 K, at most 7% too low at 233.15 K and at most 14% too low at 213.15 K.
The error is largest for the smallest particles, where the fall speed is proportional to ``1/η``.
The correction of [MitchellHeymsfield2005](@cite) for turbulent flow is not included, because it makes the Reynolds number of the smallest particles negative.
The rain fall speed remains that of [Chen2022](@cite).
To select this law for the ice, pass the keyword `terminal_velocity = CMP.MitchellHeymsfield2005VelType(toml_dict)`
to [`Microphysics2MParams`](@ref CloudMicrophysics.Parameters.Microphysics2MParams), the parameters of the 2-moment scheme with ice.

### Mean fall speeds

The mass-weighted fall speed (``v_m``) and the number-weighted fall speed (``v_n``) are calculated as
```math
\begin{align*}
v_m &= \frac{\int_0^∞ v(D) m(D) N'(D) \mathrm{d}D}{\int_0^∞ m(D) N'(D) \mathrm{d}D} \\
v_n &= \frac{\int_0^∞ v(D)      N'(D) \mathrm{d}D}{\int_0^∞      N'(D) \mathrm{d}D}
\end{align*}
```

We also plot the mass-weighted mean particle size ``D_m`` which is given by:
```math
D_m = \frac{\int_0^∞ D m(D) N'(D) \mathrm{d}D}{\int_0^∞ m(D) N'(D) \mathrm{d}D}
```

Below we provide plots of these relationships for small, medium, and large ``D_m``:
  the first row highlights the particle size regime,
  the second displays ``D_m`` of the particles,
  the third shows the aspect ratio ``ϕ (D_m)``,
  the fourth shows ``v_m`` without using aspect ratio in the computation (i.e. ``ϕ = 1``),
  and the final row exhibits ``v_m``, computed using ``ϕ(D)``.
They can be compared with Figure 2 from [MorrisonMilbrandt2015](@cite).
```@example
include("plots/P3TerminalVelocityPlots.jl")

nothing # hide
```
![](MorrisonandMilbrandtFig2.svg)

## Liquid Fraction

!!! todo "TODO: Update code to include liquid fraction"
  Currently, the code doesn't work with liquid fraction. So ignore the following section.

To allow for the modeling of mixed-phase particles with P3, a new prognostic variable can be introduced:
  ``L_{liq}``, the content of liquid on mixed-phase particles. As described in [Choletteetal2019](@cite),
  this addition to the framework of P3 opens the door to tracking the gradual melting (and refreezing) of a
  particle population. Here, we describe the characteristics of the scheme with the addition of ``L_{liq}``.

Liquid fraction, analogous to ``F_{rim}`` for rime, is defined ``F_{liq} = \frac{L_{liq}}{L_{p3, tot}}``
  where ``L_{p3, tot} = L_{ice} + L_{liq}`` and where ``L_{ice}`` is the solid ice mass content which includes
  rime mass content and mass grown by vapor deposition. This is important notably for
  ``F_{rim} = \frac{L_{rim}}{L_{ice}}``, which differs from ``F_{rim} = \frac{L_{rim}}{L_{p3, tot}}``
  because we want to normalize only by solid ice mass content for ``F_{rim}``.

Based on Fig. 1 from [Choletteetal2019](@cite), we can expect the accumulation of liquid on an ice core to increase
  velocities of small particles for all ``F_{rim}`` values. Below, we reproduce this figure with ``\rho_{r} = 900 kg m^{-3}``,
  and, notably, we continue to use the terminal velocity parameterizations from [Chen2022](@cite)
  (described [here](https://clima.github.io/CloudMicrophysics.jl/dev/Microphysics2M/#Terminal-Velocity) for rain),
  whereas [Choletteetal2019](@cite) uses [MitchellHeymsfield2005](@cite) for snow and ice and [Simmeletal2002](@cite)
  for rain. Despite these different choices, we reproduce similar behavior with, and we include a dashed line for the
  velocity computed without aspect ratio. This dashed line mimics velocity with ``F_{rim} = 1``, since both ``\phi = 1``
  and ``F_{rim} = 1`` shift us into a spherical particle regime.

```@example
nothing
# include("plots/Cholette2019_fig1.jl")
# ![](Choletteetal2019_fig1.svg)
```

The addition of the liquid fraction does not change the thresholds ``D_{th}``, ``D_{gr}``, ``D_{cr}``,
  since the threshold regime depends only on ice core properties.

However, the assumed particle properties become ``F_{liq}``-weighted averages of particles' solid and liquid components:

```math
\begin{align*}
m(D, F_{liq}) &= (1 - F_{liq}) m(D, F_{liq} = 0) + F_{liq} m_{liq}(D) \\
A(D, F_{liq}) &= (1 - F_liq) A(D, F_{liq} = 0) + F_{liq} A_{liq}(D)
\end{align*}
```

where ``m_{liq}(D) = \frac{π}{6} ρ_{liq} D^3`` and ``A_{liq}(D) = \frac{π}{4} D^2``.

When calculating shape parameters and integrating over the particle size distribution (PSD), it is important to
  keep in mind whether the desired moment of the PSD is tied only to ice (in which case we concern ourselves with the
  ice core diameter ``D_{core}``) or to the whole mixed-phase particle (in which case we need ``D_p``). If calculating
  the ice core parameters, ``F_{liq} = 0`` is passed into the solver framework as indicated in the code.

For the above particle properties and for terminal velocity, we use the PSD corresponding to the whole mixed-phase particle,
  so our terminal velocity of a mixed-phase particle is:

```math
v(D_{p}, F_{liq}) = (1 - F_{liq}) v_{ice}(D_{p}) + F_{liq} v_{rain}(D_{p})
```

To continue with the same plotting format as we see above for terminal velocity, below,
  we show terminal velocity with ``F_{liq} = 0.0, 0.5, 0.9`` using the mass-weighted terminal velocity with aspect ratio.
  Clearly, the velocity increases with ``F_{liq}``
  and becomes decreasingly dependent on ``F_{rim}`` and ``\rho_{r}`` as we shrink the size of the ice core.
  Of note relating to our calculation of terminal velocity with liquid fraction,
  we let ``F_{liq} = 0`` in our calculation of ``ϕ``.
  This is because we want ``v_{ice}(D_{p})``
  (velocity of a mixed-phase particle treating it as an ice particle with the same D).

Visualizing mass-weighted terminal velocity as a function of ``F_{liq}``, ``F_{rim}`` with ``ρ_{rim} = 900 kg m^{-3}``
  for small, medium, and large particles, we have mostly graupel (``D_{gr} < D < D_{cr}``) for small ``D_m``
  and mostly partially rimed ice (``D > D_{cr}``) for medium and large ``D_m``.
  Thus, we can attribute the non-monotonic behavior of velocity with ``F_liq``
  in the medium and large ``D_m`` plots to the variations in ``ϕ`` caused by nonspherical particle shape,
  whereas the small ``D_m`` plot confirms a more monotonic change in ``v_m`` for spherical ice.
  The ``L`` and ``N`` values used to generate small, medium, and large ``D_{m}`` are the same as in the plot above.

When modifying process rates, we now need to consider whether they are concerned with the ice core or the whole particle,
  in addition to whether they become sources and sinks of different prognostic variables with the inclusion of ``F_{liq}``.
  With the addition of liquid fraction, too, come new process rates.

## Microphysical Process Rates

The rate at which the microphysics changes a prognostic variable ``x`` is a sum over the processes:
```math
∂_t x = \sum_\text{process} ∂_t x^\text{process},
\qquad x ∈ \{L_c, N_c, L_r, N_r, L_{ice}, N_{ice}, L_{rim}, B_{rim}\}.
```
The superscript names the process, and a term is negative if the process removes ``x``.
For example, ``∂_t L_r^\text{melting}`` is the rate at which melting changes the rain mass ``L_r``.
The masses ``L_c`` and ``L_r`` and the numbers ``N_c`` and ``N_r``, all per volume of air,
are those of the cloud droplets and the raindrops of the [2-moment warm rain](@ref drop-categories).

The table shows which variables each process increases (+), decreases (-), or changes in either direction (±):

| Process | Transfer | ``L_c`` | ``N_c`` | ``L_r`` | ``N_r`` | ``L_{ice}`` | ``N_{ice}`` | ``L_{rim}`` | ``B_{rim}`` |
|:--------|:---------|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| [Riming](@ref P3-collisions) of cloud droplets | cloud to ice | - | - | | | + | | + | + |
| [Riming](@ref P3-collisions) of raindrops | rain to ice | | | - | - | + | | + | + |
| [Shedding](@ref P3-collisions) | cloud to rain | - | - | + | + | | | | |
| [Densification](@ref P3-collisions) | within the ice | | | | | | | + | ± |
| [Immersion freezing](@ref P3-immersion-freezing) | cloud to ice | - | - | | | + | + | + | + |
| [Melting](@ref P3-melting) | ice to rain | | | + | + | - | - | - | - |
| Deposition | vapor to ice | | | | | + | | | |
| Sublimation | ice to vapor | | | | | - | - | - | - |
| [Self-collection](@ref P3-self-collection) | within the ice | | | | | | - | | |

Melting and sublimation remove the rime in proportion to the ice mass,
so the rime mass fraction ``F_{rim}`` and the rime density ``ρ_{rim}`` stay the same:
```math
∂_t L_{rim}^\text{melting} = F_{rim} \, ∂_t L_{ice}^\text{melting},
\qquad
∂_t B_{rim}^\text{melting} = \frac{F_{rim}}{ρ_{rim}} \, ∂_t L_{ice}^\text{melting}.
```

The `P3Scheme` module has functions for all of these processes except deposition and sublimation:

| Function | Processes | Returned rates of change |
|:---------|:----------|:---------------|
| [`bulk_liquid_ice_collision_sources`](@ref CloudMicrophysics.P3Scheme.bulk_liquid_ice_collision_sources) | riming, shedding and densification | all variables except ``N_{ice}``, summed over these processes, and parts of these sums |
| [`het_ice_nucleation`](@ref CloudMicrophysics.P3Scheme.het_ice_nucleation) | immersion freezing | ``N_{ice}`` and ``L_{ice}`` |
| [`ice_melt`](@ref CloudMicrophysics.P3Scheme.ice_melt) | melting | ``N_{ice}`` and ``L_{ice}`` |
| [`ice_self_collection`](@ref CloudMicrophysics.P3Scheme.ice_self_collection) | self-collection | ``N_{ice}`` |

All of these functions return a loss as a negative rate.
A host model applies the rates to its prognostic variables.
It also derives the rates that these functions do not return:
- Immersion freezing removes the droplets that freeze,
  ``∂_t L_c^\text{immersion freezing} = -∂_t L_{ice}^\text{immersion freezing}``, and the same for the number.
  The frozen mass is rime, and the host model chooses its density.
- Melting forms rain, ``∂_t L_r^\text{melting} = -∂_t L_{ice}^\text{melting}``.
  If each ice particle melts into one raindrop, the same holds for the number.
  Melting also removes rime in proportion to the ice mass.

The parameters of the 2-moment scheme with ice, [`Microphysics2MParams`](@ref CloudMicrophysics.Parameters.Microphysics2MParams),
have the categories, the parameters of the processes, the air properties and the quadrature rule.
With the thermodynamics parameters, they are all the parameters that the rates in this example need.
The function `het_ice_nucleation` also takes the parameters of the aerosol.

```@example P3-category
import CloudMicrophysics.ThermodynamicsInterface as TDI

mp = CMP.Microphysics2MParams(toml_dict; with_ice = true)
tps = TDI.TD.Parameters.ThermodynamicsParameters(toml_dict)
(; processes, integration) = mp
aps = mp.air_properties

ρₐ = 1.0  # air density [kg/m³]
T_cold, T_warm = 265.0, 275.0  # temperatures below and above freezing [K]
# ice: mass [kg/m³], number [1/m³], rime mass [kg/m³] and rime volume [m³/m³]
moments = (; L = 3e-4, N = 2e4, L_rim = 1.5e-4, B_rim = 5e-7)
d_i = SD.SizeDistribution(mp.ice, moments, integration)
d_c = SD.SizeDistribution(mp.cloud, (; L = 5e-4, N = 1e8))
d_r = SD.SizeDistribution(mp.rain, (; L = 1e-4, N = 1e4))

self_collection = P3.ice_self_collection(d_i, ρₐ, integration)
melting = P3.ice_melt(processes.ice_ventilation, d_i, aps, tps, ρₐ, T_warm, integration)
collisions = P3.bulk_liquid_ice_collision_sources(
    processes, d_c, d_r, d_i, aps, tps, ρₐ, T_cold, integration,
)
# rates of change of the ice, negative for a loss
(;
    ∂ₜN_ice_self_collection = self_collection.∂ₜN_ice,
    ∂ₜL_ice_melting = melting.∂ₜL_ice,
    ∂ₜL_ice_riming = collisions.∂ₜL_ice,
)
```

### [Collisions with liquid droplets](@id P3-collisions)

Ice collects cloud droplets and raindrops, which leads to three processes:
- Riming: the collected liquid that freezes becomes rime.
- Shedding: the collected cloud water that does not freeze becomes raindrops.
- Densification: below the freezing temperature, the rime of ice that sheds cloud water becomes denser.

The collected rain that does not freeze stays rain.
The three processes change the variables at the rates
```math
\begin{align*}
  ∂_t L_c &= ∂_t L_c^\text{riming} + ∂_t L_c^\text{shedding} = -∂_t L_{\text{col},c},
  \\
  ∂_t N_c &= -\frac{N_c}{\tilde{N}_c} \, ∂_t N_{\text{col},c},
  \\
  ∂_t L_r &= ∂_t L_r^\text{riming} + ∂_t L_r^\text{shedding},
  \\
  ∂_t N_r &= ∂_t N_r^\text{riming} + ∂_t N_r^\text{shedding},
  \\
  ∂_t L_{ice} &= ∂_t L_{ice}^\text{riming} = -∂_t L_c^\text{riming} - ∂_t L_r^\text{riming},
  \\
  ∂_t L_{rim} &= ∂_t L_{ice}^\text{riming} + ∂_t L_{rim}^\text{densification},
  \\
  ∂_t B_{rim} &= ∂_t B_{rim}^\text{riming} + ∂_t B_{rim}^\text{densification}.
\end{align*}
```
The number of ice particles does not change.
The collected mass ``∂_t L_{\text{col},l}`` and the collected number ``∂_t N_{\text{col},l}`` of the liquid ``l ∈ \{c, r\}`` are positive.
All collected cloud droplets leave the cloud water, whether they freeze or are shed.
The factor ``N_c / \tilde{N}_c`` converts their number from that of the size distribution to that of the state,
see [Bounding the mean particle mass](@ref).

#### Collected liquid

The collected mass and number are integrals of the volumetric collision rate ``∂_t\mathcal{V}_l`` [m³/s] over the size distributions.
An ice particle of the diameter ``D_i`` and a drop of the diameter ``D_l`` have the rate
```math
∂_t\mathcal{V}_l(D_i, D_l) = E(D_i, D_l) \, K(D_i, D_l) \, |v_i(D_i) - v_l(D_l)|,
```
with
- the collision efficiency ``E``, which is 1,
- the collision cross section ``K(D_i, D_l) = π (r_i + D_l/2)^2``,
  where ``r_i`` is the radius of a circle with the projected area of the ice particle,
- the terminal velocities ``v_i(D_i)`` of the ice particle and ``v_l(D_l)`` of the drop.
  Here, cloud droplets and raindrops have the same law, the rain law that belongs to the terminal velocity law of the ice,
  and not the laws of their own categories.

An ice particle of the diameter ``D_i`` collects the number ``∂_t\mathcal{N}_{\text{col},l}`` [1/s]
and the mass ``∂_t\mathcal{M}_{\text{col},l}`` [kg/s] of drops per unit time:
```math
\begin{align*}
  ∂_t\mathcal{N}_{\text{col},l}(D_i) &= ∫_0^∞ ∂_t\mathcal{V}_l(D_i, D_l) \, N'_l(D_l) \, \mathrm{d}D_l,
  \\
  ∂_t\mathcal{M}_{\text{col},l}(D_i) &= ∫_0^∞ ∂_t\mathcal{V}_l(D_i, D_l) \, m_l(D_l) \, N'_l(D_l) \, \mathrm{d}D_l,
\end{align*}
```
with the mass ``m_l(D_l)`` of a drop and the size distribution ``N'_l`` of the liquid.
All ice particles in a volume of air collect
```math
∂_t N_{\text{col},l} = ∫_0^∞ ∂_t\mathcal{N}_{\text{col},l}(D_i) \, N'_i(D_i) \, \mathrm{d}D_i,
\qquad
∂_t L_{\text{col},l} = ∫_0^∞ ∂_t\mathcal{M}_{\text{col},l}(D_i) \, N'_i(D_i) \, \mathrm{d}D_i.
```

The collected liquid freezes only as fast as it loses its latent heat to the air.
At and above the freezing temperature, it does not freeze.

#### Heat budget of the freezing

The maximum freezing rate of one particle follows Musil (1970) [Musil1970](@cite),
who considers the heat transfer from a spherical wet hailstone with its surface at the freezing temperature.
A particle of diameter $D$ freezes at most the mass
```math
\frac{2π \left( K_t ΔT + L_v D_v Δρ_{v,\text{sat}} \right)}{L_f - C_p ΔT} \, D F_v(D)
```
per unit time.
The ventilation factor ``F_v(D)`` is the heat and vapor exchange of a falling particle with the air,
relative to that of a particle at rest.
The numerator is the heat that the particle loses to the air,
by conduction in the first term and by evaporation in the second.
The denominator is the heat that one kilogram of the collected liquid releases:
the latent heat of fusion, less the heat that warms the liquid to the freezing temperature.
The latent heats ``L_v`` and ``L_f`` are evaluated at the freezing temperature, the temperature of the particle surface.

The evaporation term holds for air that is saturated with respect to ice.
In drier air, the evaporation removes more heat,
so the scheme freezes too little within a few degrees of the freezing temperature.
At half of this saturation, the heat loss is 1.15 times that of the formula at -10 °C, and 3.8 times at -1 °C.

!!! details "Symbol definitions"
    | Symbol     | Units | Description |
    |:-----------|:------|:------------|
    | $D$        | $\text{m}$       | diameter of the particle |
    | $F_v(D)$   | $-$              | ventilation factor |
    | $K_t$      | $\text{W/(m K)}$ | thermal conductivity |
    | $ΔT$       | $\text{K}$       | temperature difference between the surface of the particle and the surrounding air |
    | $L_v$      | $\text{J/kg}$    | latent heat of vaporization |
    | $D_v$      | $\text{m}^2/\text{s}$    | vapor diffusivity |
    | $Δρ_{v,\text{sat}}$  | $\text{kg}/\text{m}^3$ | difference in saturation vapor density over ice, between the surface of the particle and the surrounding air |
    | $L_f$      | $\text{J/kg}$     | latent heat of fusion |
    | $C_p$      | $\text{J/(kg K)}$ | specific heat capacity of water |

Only ``D F_v(D)`` depends on the particle.
A population of particles therefore freezes at most the rate
```math
C = \frac{2π \left( K_t ΔT + L_v D_v Δρ_{v,\text{sat}} \right)}{L_f - C_p ΔT} ∫_0^∞ D F_v(D) N'(D) \mathrm{d}D,
```
which is its freezing capacity [kg/m³/s].
The ice has the capacity ``C_i``, and its integral also sets the rate of [melting](@ref P3-melting).
The raindrops have the capacity ``C_r``, and the section [Rain evaporation](@ref) gives the closed form of their integral.

Both capacities decrease to zero at the freezing temperature.
They are infinite for ``ΔT ≥ L_f / C_p ≈ 80 \text{ K}``, where the warming of the liquid absorbs all of its latent heat.

#### Wet growth of the ice

An ice particle freezes all the liquid that it collects if it loses the latent heat in less time than it takes to collect the liquid.
This regime is dry growth, and the opposite regime is wet growth.
The ratio of the two times is the wetness ``W`` of the ice.
For cloud water alone, it is ``W = ∂_t L_{\text{col},c} / C_i``, and the fraction of the collected cloud water that freezes is
```math
f_c = \frac{1}{\left(1 + W^4\right)^{1/4}}.
```
The denominator is a smooth maximum of 1 and ``W``,
so the frozen mass ``f_c \, ∂_t L_{\text{col},c}`` is a smooth minimum of the collected mass ``∂_t L_{\text{col},c}`` and of the capacity ``C_i``.

!!! details "Derivation from the limit of each ice particle"
    An ice particle of diameter ``D_i`` collects the mass ``u(D_i)`` of cloud water per unit time, and freezes at most the mass ``c(D_i)``.
    With its wetness ``W(D_i) = u / c``, it freezes the fraction ``\min(1, 1/W(D_i))``.
    The fraction for all ice is the mean of this fraction over the collected mass,
    ```math
    f_c = \left\langle \min\big(1, 1/W(D_i)\big) \right\rangle,
    \qquad
    \langle g \rangle = \frac{∫_0^∞ g \, u N'_i \, \mathrm{d}D_i}{∫_0^∞ u N'_i \, \mathrm{d}D_i}.
    ```
    The mean of ``1/W(D_i)`` is exactly ``1/W``, so ``y = W/W(D_i)`` has the mean 1, and its distribution does not depend on ``W``.
    With the probability ``P(y > t)`` that ``y`` exceeds ``t``, the fraction is
    ```math
    f_c = \frac{1}{W} \left\langle \min(W, y) \right\rangle = \frac{1}{W} ∫_0^W P(y > t) \, \mathrm{d}t.
    ```
    The form ``f_c = (1 + W^p)^{-1/p}`` is the exact result for
    ```math
    P(y > t) = \left(1 + t^p\right)^{-(1 + 1/p)},
    ```
    a Burr distribution of type XII with the mean 1.
    The standard deviation ``s`` of ``\log W(D_i)`` over the collected mass gives the exponent, with the trigamma function ``ψ_1``:
    ```math
    p^2 s^2 = ψ_1(1) + ψ_1(1 + 1/p).
    ```
    The minimum ``\min(1, 1/W)`` is the limit ``s → 0``, in which all particles have the same wetness.
    For an area ``A ∝ D^σ``, a fall speed ``v ∝ D^β`` and large Reynolds numbers, the wetness is ``W(D_i) ∝ D_i^{σ - 3/2 + β/2}``.
    The collected cloud mass then has a gamma distribution in ``D_i`` with the shape parameter ``1 + μ + σ + β``, so
    ```math
    s = \left(σ - \frac{3}{2} + \frac{β}{2}\right) \sqrt{ψ_1(1 + μ + σ + β)}.
    ```
    An exponential size distribution, ``μ = 0``, with ``σ = 2`` and ``β = 1/2`` gives ``s = 0.43`` and ``p = 3.9``.
    Ice with a mean mass above 1 mg has a flatter fall speed and a smaller spread.
    The best exponent is then about 6 for a rime mass fraction up to 0.8, and between 3 and 14 for graupel and hail.
    The scheme uses ``p = 4`` for all ice, which needs two square roots.
    The fraction ``f_c`` then differs from the mean of ``\min(1, 1/W(D_i))`` by at most 0.11
    for the three populations of the figure in [Cloud water and rain together](@ref),
    and by up to 0.22 for rimed ice of a few micrograms and a low rime density.

#### Freezing of the raindrops

A raindrop freezes after two steps: ice has to touch it, and it has to lose its latent heat.

The first step takes the mean time ``1/k``, with the rate ``k = ∂_t L_{\text{col},r} / L_r``.

In the second step, ice first grows through the supercooled drop within a short time,
until the latent heat has warmed the drop to the freezing temperature, see Section 16.1.4 of [PruppacherKlett2010](@cite).
Only the fraction ``C_p ΔT / L_f`` of the drop, about ``ΔT / 80 \text{ K}``, freezes in this time.
The rest freezes as fast as the drop loses heat to the air.
A drop of 1 mm needs about 12 s at -10 °C and 120 s at -1 °C.
The rain mass ``L_r`` needs the time ``τ = L_r / C_r``,
which is about 1.7 times that of a drop of the mean mass, because large drops need more time.

The two steps follow each other, so the fraction of the rain that freezes per unit time is
```math
\frac{1}{1/k + τ} = \frac{k}{1 + kτ}, \qquad kτ = \frac{∂_t L_{\text{col},r}}{C_r}.
```
The ice takes up part of the latent heat of the drops that touch it.
In wet growth it cannot lose this heat fast enough,
and only the fraction ``(1 + W^4)^{-1/4}`` of the liquid that touches the ice freezes on it.
The mean time until a drop touches ice that can freeze it is then ``(1 + W^4)^{1/4} / k`` instead of ``1/k``,
and the fraction of the collected rain that freezes is
```math
f_r = \frac{1}{\left(1 + W^4\right)^{1/4} + ∂_t L_{\text{col},r} / C_r}.
```

#### Cloud water and rain together

Cloud droplets and raindrops share the heat loss of the ice, but they meet a different wetness.
The fraction ``f_c`` has ``W_c`` in place of ``W``, and the fraction ``f_r`` has ``W_r``:
```math
W_c = \frac{1}{C_i} \left( ∂_t L_{\text{col},c} + \frac{∂_t L_{\text{col},r}}{1 + ∂_t L_{\text{col},r} / C_r} \right),
\qquad
W_r = \frac{∂_t L_{\text{col},c}}{C_i} + \frac{∂_t L_{\text{col},r}}{C_i + \tilde{N}_i C_r / \tilde{N}_r}.
```
Here, ``\tilde{N}_i`` and ``\tilde{N}_r`` are the numbers of the size distributions of the ice and of the raindrops.
- In ``W_c``, the rain counts with the rate at which it would freeze in dry growth,
  ``∂_t L_{\text{col},r} / (1 + ∂_t L_{\text{col},r} / C_r)``, which is at most ``C_r``.
  Rain then takes from the cloud water at most the heat loss that its own freezing needs,
  and never lowers the total freezing rate below its value without rain.
- In ``W_r``, the capacity of each ice particle for rain includes the capacity ``C_r / \tilde{N}_r`` of one raindrop,
  because a particle that has collected a raindrop loses at least the heat that the drop would lose.

Together, the ice and the raindrops freeze at most the rate ``C_i + C_r``.

The figure shows each liquid alone, for three populations of ice.
The left panel compares ``f_c`` for cloud water without rain with the limit of each ice particle.
The right panel shows ``f_r`` for rain without cloud water against the temperature,
for 1 g/m³ of rain whose mean mass is that of a drop of 1 mm.
The crystals of the figure touch each raindrop many times while it freezes, so ``f_r`` is small, and the time ``τ`` sets the rate.
A hailstone collects its liquid from a small part of the raindrops, and its wetness sets the rate close to the freezing temperature.

```@example
include("plots/P3FrozenFractions.jl") # hide
nothing # hide
```
![](P3FrozenFractions.svg)

Riming removes the mass and the number of the drops that freeze:
```math
∂_t L_c^\text{riming} = -f_c \, ∂_t L_{\text{col},c},
\qquad
∂_t L_r^\text{riming} = -f_r \, ∂_t L_{\text{col},r},
\qquad
∂_t N_r^\text{riming} = -f_r \, \frac{N_r}{\tilde{N}_r} \, ∂_t N_{\text{col},r}.
```

#### Liquid that does not freeze

P3 has no liquid on the ice, so the liquid that does not freeze is rain:

- The cloud water is shed as raindrops of a fixed diameter $D_\text{shd}$.
  Following [MorrisonMilbrandt2015](@cite), we set $D_\text{shd} = 1 \text{ mm}$.
- A raindrop that has touched ice and is not frozen yet stays rain, with its mass, number and size.
  It falls as rain, and it freezes later or arrives at the melting level as liquid.

The shed cloud water adds the mass and the number
```math
∂_t L_r^\text{shedding} = -∂_t L_c^\text{shedding} = (1 - f_c) \, ∂_t L_{\text{col},c},
\qquad
∂_t N_r^\text{shedding} = \frac{∂_t L_r^\text{shedding}}{m_r(D_\text{shd})}
```
to the rain, with the mass ``m_r(D_\text{shd})`` of a raindrop of the diameter ``D_\text{shd}``.

At and above the freezing temperature, ``f_c = f_r = 0``,
so the ice sheds all the cloud water that it collects, and the collected rain does not change.
The reference implementation of P3 instead removes the collected raindrops above freezing and keeps their mass in the rain,
so the mean drop mass grows as long as the ice collects rain.

#### Rime volume

Riming adds the volume of the frozen liquid at its local rime density,
which depends on the diameters of the ice particle and of the drop.

!!! note "Local rime density parameterization"
    Following [MorrisonMilbrandt2015](@cite), we apply the Cober & List (1993) [CoberList1993](@cite) parameterization to calculate the local rime density for each collision pair.
    For an ice particle of size $D_i$ colliding with a liquid droplet of size $D_l$ (where $l ∈ \{c, r\}$ for cloud or rain), the rime density is given by
    ```math
    \begin{align}
    Δv(D_i, D_l) &= |v_i(D_i) - v_l(D_l)|,
    \\
    R_i(D_i, D_l) &= \frac{D_l \, Δv(D_i, D_l)}{2 |T - T_\text{freeze}|},
    \\
    ρ'_{rim}(R_i) &=
    \begin{cases}
      a_\text{CL} + b_\text{CL} R_i + c_\text{CL} R_i^2         & \text{if }\, 1 ≤ R_i ≤ 8,
      \\
      (1 - \frac{R_i-8}{12-8}) ρ'_{rim}(8) + \frac{R_i-8}{12-8} ρ_i & \text{if }\, 8 < R_i ≤ 12,
    \end{cases}
    \end{align}
    ```
    where $ρ_i = 916.7$ kg/m³ is the density of solid bulk ice, and $a_\text{CL}, b_\text{CL}, c_\text{CL}$ are the coefficients for the Cober & List (1993) parameterization [CoberList1993](@cite).
    Their values are $a_\text{CL} = 51$, $b_\text{CL} = 114$, and $c_\text{CL} = -5.5$.
    The $R_i$ quantity has $D_l$ in μm, $Δv$ in m/s and the temperature difference in K, and is limited to the range $1 ≤ R_i ≤ 12$.

    The ratio $R_i$ depends on the temperature of the particle surface, for which the scheme takes the temperature $T$ of the air.
    In nature the surface is warmer, because the freezing liquid releases latent heat,
    and in wet growth it is at the freezing temperature.
    In the simulations of [MilbrandtMorrison2013](@cite), a surface 2 °C warmer than the air had very little effect.

    The parameterization applies here to all drops.
    The range extends to $R_i = 12$,
    as in the [P3 Fortran code](https://github.com/P3-microphysics/P3-microphysics/blob/v5.3.15/src/microphy_p3.f90#L3197-L3206),
    which has 900 kg/m³ there instead of $ρ_i$.

The change in rime volume at some diameter $D_i$ is then given by
```math
∂_t\mathcal{B}_{\text{rim},l}(D_i)
  = ∫_0^∞ \frac{∂_t\mathcal{V}_l(D_i, D_l) m_l(D_l)}{ρ'_{rim}(R_i(D_i, D_l))} N'_l(D_l) \mathrm{d}D_l
```

The frozen part of the cloud water and of the rain has the mean local rime density of its collected mass,
so riming adds the rime volume
```math
∂_t B_{rim}^\text{riming} = \sum_{l ∈ \{c, r\}} f_l ∫_0^∞ ∂_t\mathcal{B}_{\text{rim},l}(D_i) N'_i(D_i) \mathrm{d}D_i.
```

In the wet growth regime, the rime compacts, rapidly relaxing towards the solid bulk ice density of $916.7$ kg/m³.
Because the P3 scheme only tracks the bulk rime volume $B_\text{rim}$, the densification rate is applied to the bulk rime volume.
The intensity of wet growth is measured by
```math
f_\text{wet} = 1 - f_c,
```
the fraction of the collected cloud water that does not freeze.
It is about ``W_c^4 / 4`` if the wetness ``W_c`` is small, and approaches one if ``W_c`` is large.
Rain adds at most ``C_r / C_i`` to ``W_c``, by the heat that it releases.
Densification requires freezing, so $f_\text{wet}$ is zero at and above the freezing temperature.

The rime mass and volume relax toward those of solid ice of the density ``ρ_i`` with the time scale ``τ_\text{wet}``:
```math
∂_t L_{rim}^\text{densification} = f_\text{wet} \, \frac{L_{ice} - L_{rim}}{τ_\text{wet}},
\qquad
∂_t B_{rim}^\text{densification} = \frac{f_\text{wet}}{τ_\text{wet}} \left(\frac{L_{ice}}{ρ_i} - B_{rim}\right).
```

!!! note "Differences with Morrison & Milbrandt (2015)"
    The collisions of this package differ from those of [MorrisonMilbrandt2015](@cite):
    - The collected liquid that freezes is a smooth minimum of the collected mass and of the maximum freezing rate of all ice,
      instead of the minimum of the two.
      The rate for rain also includes the time that a raindrop needs to freeze.
    - The collected rain that does not freeze keeps its number and size, instead of becoming drops of 1 mm.
    - The rime volume follows from a local rime density for each pair of an ice particle and a drop, also for raindrops.
      [MorrisonMilbrandt2015](@cite) use this density only for cloud droplets, and 900 kg/m³ for raindrops.
    - In wet growth, the densification is a fast relaxation of the bulk rime, instead of an instantaneous change of each particle.
      It is proportional to the fraction of the collected cloud water that does not freeze.

### [Immersion freezing](@id P3-immersion-freezing)

Immersion freezing is parameterized based on water activity and follows the ABIFM
  parameterization from [KnopfAlpert2013](@cite).
See also the derivation notes about different
  [ice nucleation parameterizations](https://clima.github.io/CloudMicrophysics.jl/dev/IceNucleation/).
The immersion freezing nucleation rates for ice number and ice content are
  computed from the available cloud droplet number concentration and
  cloud water content:
```math
∂_t N_{ice}^\text{immersion freezing} = J_\textrm{ABIFM} \, A_a \, N_c,
\qquad
∂_t L_{ice}^\text{immersion freezing} = J_\textrm{ABIFM} \, A_a \, L_c
```
with
- the nucleation rate coefficient ``J_\textrm{ABIFM}`` of immersion freezing [1/m²/s],
- the assumed surface area ``A_a`` of the insoluble ice nucleating particles in each droplet,
  currently a constant ``10^{-10}`` m``^2``,
- the number ``N_c`` and the mass ``L_c`` of the cloud droplets per volume of air.

The rates are not zero above the freezing temperature, so a host model must apply them only below it.

```@example
include("plots/P3ImmersionFreezing.jl")
```
![](P3_het_ice_nucleation.svg)

### [Melting](@id P3-melting)

Melting follows from heat conduction to the particles,
  as in the [1-moment scheme](https://clima.github.io/CloudMicrophysics.jl/dev/Microphysics1M/#Snow-melt).
Above the freezing temperature, the mass of a particle of diameter ``D`` changes at the rate
```math
\frac{dm}{dt} = -\frac{2 \pi D \, K_t}{L_f} \left(T - T_\mathrm{freeze}\right) F_v(D),
```
with the thermal conductivity ``K_t`` of the air,
the latent heat of fusion ``L_f`` at the temperature ``T_\mathrm{freeze}`` of the particle surface,
and the ventilation factor ``F_v`` of [SeifertBeheng2006](@cite)
with the selected [terminal velocity](@ref P3-terminal-velocity) of the ice.
The mass rate is the integral over the size distribution,
and melting removes the same fraction of the ice number as of the ice mass:
```math
∂_t L_{ice}^\text{melting} = ∫_0^∞ \frac{dm}{dt} N'(D) \, \mathrm{d}D, \qquad
∂_t N_{ice}^\text{melting} = \frac{N_{ice}}{L_{ice}} \, ∂_t L_{ice}^\text{melting}.
```
``N_{ice}`` is the prognostic ice number.
The number of the size distribution can differ from it, because the mean particle mass of the distribution is limited.

```@example
include("plots/P3Melting.jl")
```
![](P3_ice_melt.svg)

### [Self-collection](@id P3-self-collection)

Two ice particles that collide stick together.
This decreases the ice number, and leaves the ice mass, the rime mass and the rime volume unchanged:
```math
∂_t N_{ice}^\text{self-collection} = -\frac{N_{ice}}{\tilde{N}}
  ∫_0^∞ ∫_{D_1}^∞ π (r_1 + r_2)^2 \, |v_i(D_1) - v_i(D_2)| \, N'(D_2) \, N'(D_1) \, \mathrm{d}D_2 \, \mathrm{d}D_1,
```
with the radii ``r_1`` and ``r_2`` of circles with the projected areas of the two particles, and a collision efficiency of 1.
The inner integral starts at ``D_1``, so that each pair of particles counts once.
The factor ``N_{ice} / \tilde{N}`` converts the loss of the size distribution to that of the state,
see [Bounding the mean particle mass](@ref).

## [Lookup tables](@id P3-lookup-tables)

By default, the P3 scheme evaluates the integrals over the ice size distribution of the sections above by quadrature at every call.
Lookup tables replace these integrals by interpolation in tables that are computed once.
[`CloudMicrophysics.P3Scheme.with_tables`](@ref) builds the tables from a complete set of parameters and returns a copy of the parameters that uses them:

```julia
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.P3Scheme as P3

mp = CMP.Microphysics2MParams(Float32; with_ice = true)
mp = P3.with_tables(mp)
```

The field `mp.integration` then has the tables in place of the quadrature rule.
The size distribution of the ice and the process rates take either of the two, so the calls do not change.

!!! warning "Rebuild the tables after a change of the parameters"
    The tables hold only for the parameters they were built from.
    After a change of a parameter that is listed in [When to rebuild the tables](@ref P3-tables-rebuild), build new tables.

!!! note "Tables on a GPU"
    To build the tables on a GPU and store them there, pass the array type of the device:
    ```julia
    mp = P3.with_tables(mp, ClimaComms.array_type(device))
    ```

### Speed and memory

The speedups in the following table were measured in December 2026 for rimed ice in `Float32`,
on one thread of an Apple M4 Max.
They vary with the machine and the states.
Each tabulated process is faster by the following factor:

| Process | Speedup |
|:--------|--------:|
| construction of the size distribution | 1000 |
| melting | 270 |
| mean fall speeds | 350 |
| self-collection | 18000 |
| liquid-ice collisions | 1100 |

On the default grid, the tables take 73 MB in `Float32` and 145 MB in `Float64`.
They build in about 50 s on 16 CPU threads, and in a few seconds on a GPU after the first call, which compiles the build.
The times behind these factors are in [Cost of the tables](@ref P3-cost-of-the-tables).

### What is tabulated

Each table stores integrals over the ice size distribution ``N'(D)`` divided by the number ``\tilde{N}`` of the distribution,
or means over it, so that it depends only on the shape of the distribution.
The shape follows from the mean particle mass ``\textcolor{blue}{\bar{m}} = L/\tilde{N}``
and the rime state ``\textcolor{red}{F_{rim}}`` and ``\textcolor{red}{ρ_{rim}}``.
The [slope](@ref P3-shape-parameters) ``λ`` is a function of these three quantities, so reading a table needs no solve for the slope.
The fall speeds in the integrands depend on the air density ``\textcolor{orange}{ρ_a}``.
The collision integrals depend also on the shape of the liquid size distribution,
which follows from its mean mass ``\textcolor{green}{\bar{m}_l}`` for cloud or rain, ``l ∈ \{c, r\}``.
At run time, the tabulated integrals are multiplied by the number ``\tilde{N}`` of the ice.
The self-collection also has the factor ``N_{ice}``, the number of the state,
and the collisions have the number ``\tilde{N}_l`` or the mass ``L_l`` of the liquid.

The [fall speeds](@ref P3-terminal-velocity) ``v_n`` and ``v_m`` are tabulated
as functions of ``\big(\textcolor{blue}{\bar{m}}, \textcolor{red}{F_{rim}}, \textcolor{red}{ρ_{rim}}, \textcolor{orange}{ρ_a}\big)``,
and so are the moments of [melting](@ref P3-melting)
and of [self-collection](@ref P3-self-collection):
```math
\begin{aligned}
M_v &= \frac{1}{\tilde{N}} ∫_0^∞ D^{3/2} v(D)^{1/2} N'(D) \mathrm{d}D,
\\
K_{ii} &= \frac{1}{\tilde{N}^2} ∫_0^∞ ∫_{D_1}^∞ π (r_1 + r_2)^2 |v(D_1) - v(D_2)| N'(D_2) N'(D_1) \mathrm{d}D_2 \mathrm{d}D_1.
\end{aligned}
```
With the ventilation factor ``F_v(D) = a + b \sqrt{D v(D)}``,
the melting integral is ``∫ D F_v(D) N'(D) \mathrm{d}D = a M_1 + b \tilde{N} M_v``
with the first moment ``M_1 = ∫ D N'(D) \mathrm{d}D``.
For ``M_1``, the tables also have the ratio of the mean diameter ``\overline{D} = M_1 / \tilde{N}``
to the [equivalent diameter](@ref P3-category) ``D_{eq}``.
The coefficients ``a`` and ``b`` depend on the air, and enter at run time.

The [collisions with liquid droplets](@ref P3-collisions) have tables of the collected number and mass of cloud and rain,
which give ``∂_t N_{\text{col},l}`` and ``∂_t L_{\text{col},l}``:
```math
\frac{1}{\tilde{N} \tilde{N}_l} ∫_0^∞ ∂_t\mathcal{N}_{\text{col},l}(D) N'(D) \mathrm{d}D,
\qquad
\frac{1}{\tilde{N} L_l} ∫_0^∞ ∂_t\mathcal{M}_{\text{col},l}(D) N'(D) \mathrm{d}D,
```
as functions of ``\big(\textcolor{blue}{\bar{m}}, \textcolor{red}{F_{rim}}, \textcolor{red}{ρ_{rim}}, \textcolor{orange}{ρ_a}, \textcolor{green}{\bar{m}_l}\big)``.
A further table of each liquid has the mean local rime density of the collected mass.
The local rime density depends on the temperature only through ``R_i ∝ 1 / |T - T_\text{freeze}|``.
With the impact scale ``κ = D_l \, Δv / 2`` of a drop, and its geometric mean ``\bar{κ}`` over the collected mass,
the table has a coordinate for the ratio ``\textcolor{purple}{R} = \bar{κ} / |T - T_\text{freeze}|``, which covers every temperature below freezing.
At a given ratio, the mean rime density depends little on ``ρ_{rim}`` and ``ρ_a``, so the table is evaluated at one value of each.
Its other coordinates are that of ``\textcolor{blue}{\bar{m}}``, ``\textcolor{red}{F_{rim}}`` and ``\textcolor{green}{\bar{m}_l}``.

The fractions of the collected cloud and rain that freeze need no further table,
because they follow from the collected masses and from the ventilation integrals of the ice and the raindrops.

The temperature, the air properties other than the air density, and the ice and liquid number and mass enter at run time and are not tabulated.
The values between the grid points follow from multilinear interpolation.
The coordinates, the grids and the evaluation at run time are described
in [the lookup tables of the P3 internals](@ref P3-internals-lookup-tables).

### [When to rebuild the tables](@id P3-tables-rebuild)

The tables are valid only for the parameters they were built from:
- the mass, area and slope laws of the ice, and the ice density,
- the nucleated crystal size and the largest mean particle mass,
- the local rime density,
- the terminal velocities, and the treatment of the aspect ratio of the ice,
- the cloud and rain size distributions, with the limits of their mean mass.

After a change to any of these parameters, build new tables with `with_tables`.
The constructors of [`Microphysics2MParams`](@ref CloudMicrophysics.Parameters.Microphysics2MParams) throw an `ArgumentError` for tables built from other parameters.
The tables support the categories of cloud droplets and raindrops of the 2-moment scheme.
The mean mass axis of each liquid species spans the bounds of its mean particle mass.

### Range and derivatives

The tables cover air densities from 0.005 to 1.7 kg/m³.
The axes of the mean masses of ice and liquid span the limits of the mean mass of the size distributions.
A coordinate outside a table reads the nearest edge of the table, and the derivative along that coordinate is zero there.
All coordinates keep their derivatives through the interpolation,
so the derivatives with respect to the state include the change of the size distribution.
The quadrature holds the slope constant under differentiation instead.

### Accuracy

The 99th percentile of the relative error on the default grid, against Gauss-Legendre quadrature of order 16, depends on the law of the fall speed:
- With [Chen2022](@cite), it is below 1.5% for the fall speeds, the melting and the self-collection.
  For the collisions, it is between 1.5% and 5%, and largest for the rime volume collected from rain.
- With [MitchellHeymsfield2005](@cite), it is below 2% for the mean fall speeds.
  For the collisions, it is up to 9%, and largest in thin air.

For the fractions of the collected cloud and rain that freeze, the 99th percentile of the absolute error is 0.002,
and the largest error on 2000 random states is 0.013.
The script `test/microphysics/p3_tables_accuracy.jl` measures and prints the errors of every rate, for the default grid or for any other grid.

## Acknowledgments

The reference Fortran implementation of the P3 scheme, developed by the authors
  of [MorrisonMilbrandt2015](@cite) and others, is available in the
  [P3-microphysics repository](https://github.com/P3-microphysics/P3-microphysics).
