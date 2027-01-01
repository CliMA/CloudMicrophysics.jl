```@meta
CurrentModule = CloudMicrophysics
```

# Size distributions and tables

This page describes the parts of the size distributions and of the lookup tables
that a change or an extension of the package involves.
Its functions and types can change in any release, so a host model should call those on the [API](API.md) page instead.

## Adding a category of particles

A category of spheres needs no new code if it meets two conditions:

- Its shape is an [`ExponentialShape`](@ref Parameters.ExponentialShape)
  or a [`GeneralizedGammaShape`](@ref Parameters.GeneralizedGammaShape).
- The mean terminal velocities have a closed form for its terminal velocity law and its shape.
  The Stokes law has one for both shapes.
  The laws of [Chen2022](@cite) and [SeifertBeheng2006](@cite) for raindrops have one for the exponential shape only.
  For one of these two shapes with another law, add a method of `TerminalVelocities._terminal_velocity`.

Build its [`ParticleCategory`](@ref Parameters.ParticleCategory) from the particle, the shape and the limits of the mean mass.

Another type of particle needs methods of these functions:

| Function | Needed for |
|:---------|:-----------|
| [`SizeDistributions.equivalent_density`](@ref) | the diameter ``D_{eq}``, which scales the size distribution |
| [`SizeDistributions.particle_mass`](@ref) | the mass of a particle of the diameter ``D`` |
| [`SizeDistributions.particle_from_moments`](@ref) | properties that depend on further moments, such as the rime of the ice |
| `SizeDistribution(category, moments, method)` | a shape that depends on the state |

The function `particle_from_moments` takes the particle of the category, and `particle_mass` takes the particle that it returns.
If these two have different types, `equivalent_density` needs a method for each.

A size distribution with one of the two shapes for spheres has the mass ``L`` of the state
only if the mass of a particle is proportional to ``D^3``.
Any other particle therefore needs the last method, which solves for the slope.

The P3 ice has all four, in `src/P3_category.jl`.

Some rates have a closed form for one shape only, such as the evaporation of the raindrops.
They take an [`ExponentialDistribution`](@ref SizeDistributions.ExponentialDistribution),
so that a category of another shape gives an error instead of a wrong rate.

```@docs
SizeDistributions.equivalent_density
SizeDistributions.particle_from_moments
SizeDistributions.ExponentialDistribution
```

## Number sinks of a process

A rate integrates over the size distribution.
The number ``\tilde{N}`` of the distribution differs from the number ``N`` of the state
where the mean mass of the state is outside its limits, see [Bounding the mean particle mass](@ref).
A new process follows three rules:

- A mass rate is the integral over the distribution, because the distribution has the mass of the state.
- A number sink is the integral times ``N / \tilde{N}``, so that it removes only particles that exist.
- A number gain that follows from a mass, such as the number of new raindrops in the autoconversion, has no such factor.

```@docs
SizeDistributions.number_ratio
```

## [Lookup tables](@id internals-lookup-tables)

The module `LookupTables` evaluates a function at the points of a grid, stores the values and interpolates between them.
The module of a parameterization owns the axes of its tables and the functions on them.
`TerminalVelocities` and `P3Scheme` have such tables.
The conventions of the P3 tables are in [P3 internals](@ref P3-internals-lookup-tables).

A table needs an axis for each coordinate and a function of the tuple of the coordinates.
[`LookupTables.lookup`](@ref) returns a vector with one element for each component of the function, here one:

```@example tables
import CloudMicrophysics.LookupTables as LT

axes = (LT.table_axis(0.0, 1.0, 33), LT.table_axis(1.0, 2.0, 17))
table = LT.UniformTable(((x, y),) -> exp(-x * y), axes)
(; from_table = LT.lookup(table, 0.3, 1.4)[1], exact = exp(-0.3 * 1.4))
```

```@docs
LookupTables
LookupTables.UniformTable
LookupTables.TableAxis
LookupTables.table_axis
LookupTables.lookup
LookupTables.lookup_or
```
