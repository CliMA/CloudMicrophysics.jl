```@meta
CurrentModule = CloudMicrophysics
```

# Size distributions

This page describes the parts of the size distributions that a change or an extension of the package involves.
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

The function `particle_from_moments` takes the particle of the category, and `particle_mass` takes the particle that it returns.
If these two have different types, `equivalent_density` needs a method for each.

A size distribution with one of the two shapes for spheres has the mass ``L`` of the state
only if the mass of a particle is proportional to ``D^3``.
Any other particle needs a solve for the slope.
`SizeDistributions.size_distribution` and `SizeDistributions.slope` take its result,
a [`NormalizedDistribution`](@ref SizeDistributions.NormalizedDistribution), as their second argument.

The P3 ice has the methods of `equivalent_density` and `particle_from_moments` in `src/P3_category.jl`,
and [`P3State`](@ref P3Scheme.P3State) solves for its slope.

Some functions have a closed form for one shape only,
such as the mean terminal velocities with the laws of [Chen2022](@cite) and [SeifertBeheng2006](@cite) for raindrops.
They take an [`ExponentialDistribution`](@ref SizeDistributions.ExponentialDistribution),
so that a category of another shape gives an error instead of a wrong value.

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
