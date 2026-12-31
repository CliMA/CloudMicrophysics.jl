```@meta
CurrentModule = CloudMicrophysics
```

# P3 internals

This page describes how the P3 functions on the [API](API.md) page work inside,
for a change or an extension of the scheme.
The functions here can change in any release, so a host model should call those on the API page instead.
Smaller helper functions have a docstring in the source only.

## Mass relation

[`P3Scheme.size_regimes`](@ref) computes the limits of the regimes of the [mass relation](@ref P3-assumed-particle-size-relationships) and the graupel density,
from the rime mass fraction and the rime density of a particle.
Each function that integrates by quadrature calls it once, before the integration.
The density of the unrimed part comes from [`P3Scheme.get_ρ_d`](@ref),
in the form that the [P3 page](@ref P3-assumed-particle-size-relationships) derives.
The graupel density follows from the density of the unrimed part, and the size thresholds of the mass regimes follow from the densities.
The fall speed of [Chen2022](@cite) uses the diameter of the solid ice sphere with the mass of the particle.

```@docs
P3Scheme.get_ρ_d
P3Scheme.solid_ice_diameter
P3Scheme.maximum_dimension
```

## Slope solve

[`P3Scheme.solve_shape`](@ref) solves for the slope of the ice size distribution.
It finds the slope at which the mean particle mass from [`P3Scheme.logLdivN`](@ref) equals the mean mass ``\bar{m}`` of the distribution.
The search runs between the bounds of [`P3Scheme.logλ_bounds`](@ref),
and the exponent ``μ`` follows from the slope with [`P3Scheme.get_μ`](@ref).
A new slope law needs a method of `get_μ`, and of the helper functions `_largest_μ` and `transition_logλ`.

```@docs
P3Scheme.solve_shape
P3Scheme.logLdivN
P3Scheme.get_μ
P3Scheme.logλ_bounds
```

## Ventilation

[`P3Scheme.ice_melt`](@ref) and [`P3Scheme.bulk_liquid_ice_collision_sources`](@ref) evaluate the ventilation integral of the ice with `ice_ventilation_integral`.
A caller that has the integral can pass it to the collisions.
The ventilation integral of the raindrops follows from [`Microphysics2M.rain_ventilation`](@ref).

```@docs
P3Scheme.ice_ventilation_integral
Microphysics2M.rain_ventilation
```

## Liquid-ice collisions

[`P3Scheme.bulk_liquid_ice_collision_sources`](@ref) takes the collected number, mass and rime volume of cloud and rain from [`P3Scheme.collected_liquid`](@ref),
and the fractions that freeze from [`P3Scheme.frozen_fractions`](@ref).

With a quadrature rule, `collected_liquid` evaluates the integrals in three steps:

1. It builds the collision kernel with [`P3Scheme.volumetric_collision_rate_integrand`](@ref),
   and the local rime density with [`P3Scheme.compute_local_rime_density`](@ref).
2. For each ice diameter, it integrates the kernel over the liquid size distribution.
   The integral is split at the diameter at which a drop falls as fast as the ice particle.
3. It integrates the result over the ice size distribution.

With [`P3Scheme.P3Tables`](@ref), it reads the tables instead.

```@docs
P3Scheme.volumetric_collision_rate_integrand
P3Scheme.compute_local_rime_density
P3Scheme.collected_liquid
P3Scheme.freezing_heat_budget
P3Scheme.frozen_fractions
```

## Quadrature

The P3 integrals split the integration range at the limits of the size regimes and at the kinks of the integrand,
and sum a quadrature over each subinterval.
[`P3Scheme.integral_bounds`](@ref) gives the range between two quantiles of the size distribution,
with the limits of the size regimes and the diameter ``3/λ`` inside it.
[`P3Scheme.velocity_integral_bounds`](@ref) adds the diameters where the formula of the fall speed changes.
A new fall speed law needs a method of [`P3Scheme.velocity_breakpoints`](@ref),
which returns `()` if the formula is the same at all diameters.

```@docs
P3Scheme.integrate
P3Scheme.integral_bounds
P3Scheme.velocity_integral_bounds
P3Scheme.velocity_breakpoints
```

## [Lookup tables](@id P3-internals-lookup-tables)

The quantities in the tables and their use are described in [Lookup tables](@ref P3-lookup-tables).
This section describes how the tables are built and read, the conventions that every table follows, and the steps to add a table.

### Building the tables

The module [`LookupTables`](@ref CloudMicrophysics.LookupTables) evaluates, stores and reads tables of any function.
The P3 scheme gives the axes and the functions, and [`P3Scheme.with_tables`](@ref) builds the tables in four steps:

1. [`P3Scheme.P3TableGrid`](@ref) gives the axes of each table group, a tuple of [`LookupTables.TableAxis`](@ref).
   The bounds of the rime density and of the mean masses of the liquid follow from the parameters,
   and the keyword `ρₐ_bounds` sets those of the air density.
   The other axes have fixed bounds.
   The numbers of points come from [`P3Scheme.TABLE_POINTS`](@ref).
2. [`P3Scheme.table_groups`](@ref) gives the point function of each group,
   which maps the coordinates of one grid point to the values of the group there by quadrature,
   and the storage options `logs` and `inner` of the group.
3. [`LookupTables.UniformTable`](@ref) evaluates the point function at every point of the axes of the group,
   and stores the values in the float type of the parameters.
   An `Array` is evaluated on all threads,
   and any other array type by a broadcast where it places its elements, such as on a GPU.
4. [`P3Scheme.P3Tables`](@ref) has the tables of all groups, the constants of the mean mass coordinate,
   and a hash of the parameters they were built from.
   `with_tables` returns a copy of the parameters with the tables as their `integration`.

Each group is stored before the next one is evaluated, so the build holds the values of one group at a time.

```@docs
P3Scheme.TABLE_POINTS
P3Scheme.table_groups
```

### Reading the tables

The functions in the following table dispatch on their last argument, `method`.
With a `QuadratureRule`, they evaluate their integrals by quadrature.
With a `P3Tables`, they do the following:

1. They compute the coordinates of the size distribution.
2. They read the values with [`LookupTables.lookup`](@ref).
3. They multiply an integral by the number of the ice, and by the number or the mass of the liquid.
   A mean fall speed needs no factor.

The rates that call these functions have one method for both.

| Function | Groups |
|:-------|:-------|
| [`P3Scheme.ice_terminal_velocities`](@ref) | `ice` |
| [`P3Scheme.ice_self_collection`](@ref) | `ice` |
| [`P3Scheme.ice_ventilation_integral`](@ref), in [`P3Scheme.ice_melt`](@ref) and [`P3Scheme.bulk_liquid_ice_collision_sources`](@ref) | `ice` |
| [`P3Scheme.collected_liquid`](@ref), in [`P3Scheme.bulk_liquid_ice_collision_sources`](@ref) | `cloud_collision`, `rain_collision`, `cloud_rime_density`, `rain_rime_density` |

[`P3Scheme.ice_table_key`](@ref) gives the coordinates `(s, w, ρ_rim, ρₐ^(1/4))` of a size distribution of the ice.
The ice table has these four axes.
The collision tables have them and the log mean mass `logm̄` of the liquid,
and the rime density tables have `logR`, `s`, `w` and `logm̄`.
The coordinates `s` of the mean mass and `w` of the rime mass fraction are in the section [Conventions](@ref P3-table-conventions),
and `logR`, which replaces the temperature, is in the section [Liquid-ice tables](@ref).

### [Conventions](@id P3-table-conventions)

- The tables are uniform in each coordinate, and are read by multilinear interpolation.
- A point function takes a tuple of the coordinates of one point, in the order of the axes of its group,
  and returns a number or an `SVector` of components.
- The values are per unit ice number, and per unit liquid number or mass,
  so that a table depends only on the shapes of the size distributions.
- A component that scales as a power of the coordinates is stored as its logarithm, with `logs`,
  so that the interpolation is accurate and the value stays positive.
- With `inner = true`, the point function evaluates every point of the first axis at once
  and returns their values as an `SVector`, so that the points share the expensive part of the integral.
  The rime density tables evaluate the points of `logR` in this way.
- A quantity that varies over orders of magnitude has its logarithm as the coordinate,
  such as `logm̄` of the liquid and `logR`.
- The coordinate `s` of the mean mass of the ice is linear in `logm̄` on three segments,
  see [Mean mass coordinate](@ref P3-mean-mass-coordinate).
- The coordinate of the air density is `ρₐ^(1/4)`,
  and the tables have the fall speeds and the collected rates times `√ρₐ`.
  In thin air, the fall speeds of [Chen2022](@cite) are nearly proportional to `1 / √ρₐ`.
  With this law, the products therefore change much less over the range of the axis than the fall speeds.
  With the law of [MitchellHeymsfield2005](@cite), this holds only for large ice particles.
- The rime coordinate `w = 1 - √(1 - F_rim)` of [`P3Scheme.rime_coordinate`](@ref) replaces `F_rim`,
  because the particle properties change fastest near `F_rim = 1`.
- Every coordinate keeps the partials of a `ForwardDiff.Dual` state.
  The derivatives of the tabulated rates therefore include the change of the slope and of `μ` with the state,
  which are constant in the quadrature.
- [`LookupTables.lookup`](@ref) moves a coordinate outside an axis to the nearest end of the axis.
- The tables are in the float type of the parameters, and `Adapt` moves them to a device with the parameters.
- The axes and the constants of the mean mass coordinate are part of the type of the tables,
  like the values of the parameters.
  The compiler therefore knows them where a table is read, and the rates compile again for tables on another grid.
- The fingerprint of `P3Tables` hashes the three categories and the local rime density,
  which include all parameters that the tables depend on.
  It also covers the fall speed laws of the cloud droplets and the raindrops, which the tables do not use.
  The constructors of [`Parameters.Microphysics2MParams`](@ref) check it.

```@docs
P3Scheme.rime_coordinate
```

### Adding a table

A new table group needs

1. a family of numbers of points in [`P3Scheme.TABLE_POINTS`](@ref), and the axes of the group in the constructor of `P3TableGrid`,
2. a point function, and its entry in [`P3Scheme.table_groups`](@ref) with `logs` and `inner`,
3. a method of the process function for [`P3Scheme.P3Tables`](@ref) that reads the group with [`LookupTables.lookup`](@ref),
4. the parameters of the new integrals in `table_fingerprint`, if the existing ones do not cover them,
5. a test against the quadrature in `test/microphysics/p3_tables_tests.jl`,
   and the errors of the new quantities in `test/microphysics/p3_tables_accuracy.jl`.

`test/microphysics/p3_tables_accuracy.jl` also measures the errors of a proposed grid, which helps to choose the numbers of points.

### [Mean mass coordinate](@id P3-mean-mass-coordinate)

The tables have the mean particle mass ``\bar{m} = L/\tilde{N}`` of the ice as a coordinate, as they do for cloud and rain.
Their axis covers the limits of the mean mass of the category.
The size distribution gives ``\bar{m}`` directly, so reading a table needs no solve for the slope ``λ``.
The left panel shows the slope at the rime density 400 kg/m³, which decreases with the mean mass.
The right panel shows the shape parameter ``μ``.
The gray range is that in which ``μ`` of unrimed ice changes fastest:
the magnitude of its derivative with respect to ``\log \bar{m}`` exceeds half of the largest value.
Both ``λ`` and ``μ`` change steeply there.

```@example
include("plots/P3SlopeTable.jl")
nothing # hide
```
![](P3SlopeTable.svg)

Every axis `ice_mass` therefore has a quarter of its cells in a segment of width 1.2 in ``\log \bar{m}`` around this range,
and the other cells in the two segments below and above it.
The range moves toward larger masses with the rime, because rimed ice of the same size has more mass.
The segment follows it with an offset proportional to ``F_{rim}\, ρ_{rim}``.
With the default parameters, ``-\mathrm{d}\log λ / \mathrm{d}\log \bar{m}`` of unrimed ice is 1/3 for small ice,
and at most about 12 in this segment.
[`P3Scheme.ice_mass_coordinate`](@ref) gives the coordinate `s` in closed form.
The limits of the segments are grid points, because each axis has ``8k + 1`` points.
Between two grid points, the change of the spacing would add an error of first order in the spacing.

The mean mass determines the slope only if it decreases with the slope.
A larger slope decreases the diameters of the particles, but it also increases ``μ``,
which moves the mass of the distribution to larger diameters.
For the default slope law, `SmoothSlopePowerLaw`, the mean mass decreases everywhere.
For `SlopePowerLaw`, unrimed ice has three slopes in a narrow range of mean masses.
The solve then returns one of them, and the tables interpolate across the jump between them.
[`P3Scheme.with_tables`](@ref) warns about such a slope law.

```@docs
P3Scheme.ice_mass_coordinate
P3Scheme.check_slope_law
```

### Ice tables

[`P3Scheme.ice_point`](@ref) evaluates the mean fall speeds ``v_n`` and ``v_m``,
the mean diameter ``\bar{D}``, the ventilation moment ``M_v`` per particle,
and the self-collection rate ``K_{ii}`` per unit number squared.
With the [equivalent diameter](@ref P3-category) ``D_{eq}`` of the mean particle,
the table stores the logarithm of ``v_n \sqrt{ρ_a}`` and four ratios,
```math
\frac{v_m}{v_n}, \qquad \frac{M_v}{\bar{D}^{3/2} v_n^{1/2}}, \qquad \frac{K_{ii}}{\bar{D}^2 (v_m - v_n)}, \qquad \frac{\bar{D}}{D_{eq}},
```
so one exponential recovers all of them.
The self-collection rate is a double integral.
The fall speed, the effective radius and the size distribution are evaluated once at each node of the outer integral.
The inner integral uses these values again on each subinterval above that of the outer diameter.

```@docs
P3Scheme.ice_point
P3Scheme.ice_table_key
```

### Liquid-ice tables

[`P3Scheme.collision_point`](@ref) evaluates the collected number and mass of cloud or rain,
on the four ice axes and the liquid mean mass.
The values are per ice particle and per unit liquid number or mass.
They depend on the liquid only through `logm̄`,
because a liquid size distribution is its number times a shape that depends only on its mean mass.

The local rime density depends on the temperature only through the ratio ``R_i`` of the impact scale of a drop to the degrees below freezing.
The impact scale ``κ = D_l Δv / 2`` is the radius of the drop times its impact speed [μm m/s].
[`P3Scheme.rime_density_point`](@ref) therefore evaluates the mean rime density of the collected mass as a function of `logR`,
the log of this ratio for the mean impact scale.

- The collision table is read before the rime density table,
  because its third value gives the coordinate `logR = log κ̄ - log(T_freeze - T)`.
  This value, `log κ̄`, is the mean of the log of the impact scale over the collected mass.
- At and above freezing, `logR` is at the upper end of its axis, where the rime density is that of solid ice.
- At a given ratio, the mean rime density depends little on the rime density of the ice and on the air density.
  The tables therefore have no axis for these two,
  and are evaluated at the values `rime_table_densities` of the [`P3Scheme.P3TableGrid`](@ref).
- The tables are read at the coordinate `s` of the actual rime density.
  For rimed ice, the mean mass of the table therefore differs from that of the state,
  with the default parameters by at most a factor of about 2.

```@docs
P3Scheme.collision_point
P3Scheme.rime_density_point
```

### [Cost of the tables](@id P3-cost-of-the-tables)

Most of the build time is spent on double integrals,
those of the liquid-ice collisions at 4.6 million points and that of the self-collection at 0.8 million points:

| Group | Points | Size in `Float32` |
|:------|-------:|------------------:|
| ice | 817344 | 16.3 MB |
| cloud collisions | 2532864 | 30.4 MB |
| rain collisions | 2059200 | 24.7 MB |
| rime density | 266112 | 1.1 MB |

On 16 threads of an Apple M4 Max with 12 performance and 4 efficiency cores, the build takes about 52 s in `Float32`.
On one thread of the same machine, the rates of ice with a rime mass fraction of 0.5 take

| Function | Quadrature | Tables |
|:---------|-----------:|-------:|
| construction of the `SizeDistribution` | 4.1 μs | 0.004 μs |
| `ice_terminal_velocities` | 11 μs | 0.03 μs |
| `ice_self_collection` | 630 μs | 0.03 μs |
| `ice_melt` | 11 μs | 0.04 μs |
| `bulk_liquid_ice_collision_sources` | 190 μs | 0.17 μs |

These are `Float32` times, measured in December 2026.
For unrimed ice, which has fewer size regimes, the quadrature takes about half of the time
for the self-collection, and 70 % for the other rates.
