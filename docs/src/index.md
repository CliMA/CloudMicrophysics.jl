# CloudMicrophysics.jl

`CloudMicrophysics.jl` is a library of bulk cloud microphysics and aerosol schemes:
  -  `library` means that `CloudMicrophysics.jl` provides a variety of parameterizations
     that can be used to define tendencies in different numerical models.
  - `cloud microphysics and aerosol schemes` mean that the parameterizations represent
     small-scale processes leading to the formation of clouds on aerosol particles and
     the formation of precipitation.
  - `bulk schemes` mean that the schemes parameterize behavior of populations
     of particles (aerosol, cloud and precipitation), instead of tracking the evolution
     of individual cloud droplets or ice crystals. Bulk schemes typically consider different
     somewhat arbitrary water categories such as cloud water, cloud ice, rain and snow.
     They predict total mass and (optionally) number concentration of particles in each category.

## Features

`CloudMicrophysics.jl` is designed to allow data-driven parameter calibrations.
All free parameters are passed as inputs to the functions and can be easily overwritten by the user.
The package is tested on Linux, macOS, and Windows.
The package can be used on both CPUs and GPUs.

Available parameterizations:
 - 0-moment scheme that removes precipitable cloud condensate with optional below-cloud evaporation,
 - [1-moment scheme](Glossary.md#1-moment-scheme)
   for warm rain and mixed-phase clouds (cloud water and ice, rain and snow (aggregate)),
 - [2-moment scheme](Glossary.md#2-moment-scheme)
   for warm rain clouds (cloud water and rain),
 - collection of different 2-moment autoconversion and accretion functions,
 - non-equilibrium cloud formation scheme (liquid condensation/evaporation and ice deposition/sublimation),
 - [coupled microphysics cell solvers](@ref microphysics-solvers) (`MicrophysicsSolvers.coupled_step`)
   integrating 1-moment and 2-moment warm-rain processes analytically with sedimentation,
 - a collection of logistic functions for smooth transitions at thresholds,
 - [P3 scheme](https://clima.github.io/CloudMicrophysics.jl/dev/P3Scheme/)
   with predicted particle properties for ice,
 - [aerosol activation scheme](Glossary.md#Aerosol-activation-scheme),
 - [ice nucleation scheme](Glossary.md#Ice-nucleation-scheme)
   via water vapor deposition on dust aerosol, heterogeneous and homogeneous freezing of droplets,
 - aerosol nucleation scheme for sulfuric acid and organic nucleation pathways,
 - cloud diagnostics (effective radius, radar reflectivity),
 - precipitation susceptibility diagnostics.

## Documentation outline

  - `Parameterizations` provide notes on the derivations and assumptions behind each of the implemented schemes.
     The scripts that generate different plots in the documentation are stored in `docs/src/plots` folder,
     and can serve as usage examples of the schemes.
  - `How to guides` provide simple examples on how to get started using the package.
  - `Models` discuss two 0-dimensional models that are built using the package and are focused on
     testing different ice nucleation schemes.
  - `API` provides package interface documentation.
  - `Developer's Guide` offers some hints for beginner contributors.
  - `Glossary` explains some basic terminology.
  - `References` provide links to the publications on which we based our implementations.

## Contributing and license

`CloudMicrophysics.jl` is developed by the [Climate Modeling Alliance](https://clima.caltech.edu/) and
is released under the Apache License Version 2.0. Please check
[contributing](https://github.com/CliMA/CloudMicrophysics.jl?tab=readme-ov-file#contributing)
section if you would like to contribute to the project and are looking for ideas.
Please open an issue or reach out to us if you have any questions or comments.

![Clima logo](assets/Clima_logo.png)
