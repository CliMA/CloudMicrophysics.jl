# Diagnostics

`CloudMicrophysics.jl` offers a couple of options to compute cloud and precipitation
radiative properties based on different available parameterizations and their
underlying assumptions about the size distribution and properties of particles.

Available diagnostics are:
 - Radar reflectivity
 - Effective radius

The 2-moment diagnostics use the moments of the size distribution ``N'(D)`` in the diameter ``D``,
```math
\begin{equation}
M_k = ∫_0^∞ D^k N'(D) \, \mathrm{d}D,
\end{equation}
```
which have a closed form for the cloud droplets and the raindrops, see [Categories of particles](@ref drop-categories).

## Radar reflectivity

The radar reflectivity factor ``Z`` is used to measure the power returned
  by a radar signal when it encounters particles (cloud, rain droplets, etc),
  and is defined as the sixth moment of the particle size distribution ``N'(D)`` in diameter [Marshall1948](@cite):

```math
\begin{equation}
Z = {\int_0^\infty D^{6} \, N'(D) \, dD}.
\label{eq:Z}
\end{equation}
```

``Z`` is typically normalized by radar reflectivity factor ``Z_0``
of a drop of diameter ``1 mm`` in a volume of ``1 m^3``, and is reported
as a decimal logarithm to obtain the normalized
logarithmic rain radar reflectivity ``L_Z``.
```math
\begin{equation}
L_Z = {10 \, \log_{10} \left( \frac{Z}{Z_0} \right)}.
\end{equation}
```
The resulting logarithmic dimensionless unit is decibel relative to ``Z_0``, or ``dBZ``.

### 1-moment microphysics

For the [1-moment scheme](https://clima.github.io/CloudMicrophysics.jl/dev/Microphysics1M/)
  we only consider the rain drop size distribution.
Integrating over the assumed Marshall-Palmer distribution leads to
```math
\begin{equation}
Z = {\frac{6! \, n_{0}^{rai}}{\lambda^7}},
\end{equation}
```
where:
 - ``n_{0}^{rai}`` and ``\lambda`` - rain drop size distribution parameters.

### 2-moment microphysics

For the [2-moment scheme](https://clima.github.io/CloudMicrophysics.jl/dev/Microphysics2M/)
  we take into consideration the effect of both cloud and rain droplets.
The radar reflectivity factor is the sum of the sixth moments ``M_{6,c}`` of the cloud droplets
and ``M_{6,r}`` of the raindrops,
```math
\begin{equation}
Z = M_{6,c} + M_{6,r}.
\end{equation}
```

## Effective radius

The effective radius of hydrometeors (``r_\text{eff}``) is defined
as the area weighted radius of the population of particles.
It is the ratio of the third to the second moment of the size distribution in the radius,
which is half of that ratio in the diameter.

### 2-moment microphysics

Each moment is the sum of the moments of the cloud droplets and the raindrops.
With the moments in the diameter,
```math
\begin{equation}
r_{eff} = \frac{1}{2} \, \frac{M_{3,c} + M_{3,r}}{M_{2,c} + M_{2,r}}.
\label{eq:reff}
\end{equation}
```

### Liu and Hallett 1997

For 1-moment microphysics scheme the effective radius
is parameterized following [Liu1997](@cite):

```math
\begin{equation}
  r_{eff} = \frac{r_{vol}}{k^{\frac{1}{3}}},
\end{equation}
```
where:
  - ``r_{vol}`` represents the volume-averaged radius,
  - ``k = 0.8``.

Where the volume-averaged radius is computed using
```math
\begin{equation}
  r_{vol} = \left(\frac{3}{4 \pi \rho_w}\right)^{\frac{1}{3}} \, \left(\frac{L}{N}\right)^{\frac{1}{3}} = \left(\frac{3  \rho (q_{lcl} + q_{rai})}{4 \pi \rho_w (N_{lcl} + N_{rai})}\right)^{\frac{1}{3}},
\end{equation}
```
where:
  - ``L = \rho q``, is the liquid water content (cloud water and rain),
  - ``N = N_{lcl} + N_{rai}``.

By default for the 1-moment scheme we don't consider precipitation and assume
a constant cloud droplet number concentration of 100 $cm^{-3}$.

### Constant

For testing purposes we also provide a constant effective radius option.
The default values are 14 $\mu m$ for liquid clouds and 25 $\mu m$ for ice clouds,
and can be easily overwritten via `ClimaParams.jl`.

## Example figures

Below we show effective radius and radar reflecivity plots as a function of cloud water and rain water.
The effective radius is computed
  with a constant cloud droplet number concentration of 100 or 1000 per cubic centimeter.
The radar reflectivity is computed
  with a constant rain drop number concentration of 10 or 100 per cubic centimeter.
At small rain contents,
the mean drop mass of the SB2006 rain distribution is at its lower limit ``m_{r, min}``, see [Bounding the mean particle mass](@ref),
which determines the radar reflectivity there.

```@example
include("plots/CloudDiagnostics.jl")
```
![](CloudDiagnostics.svg)
