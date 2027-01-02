# # Getting started

# This guide shows how to call a function from `CloudMicrophysics.jl` package.
# Please consult our [README](https://github.com/CliMA/CloudMicrophysics.jl?tab=readme-ov-file#installation)
# for the CloudMicrophysics.jl installation instructions.

# In this guide we call the `accretion` function that parameterizes the growth of rain drops
# through collisions with cloud droplets.
# Check the [API documentation](https://clima.github.io/CloudMicrophysics.jl/dev/API/#CloudMicrophysics.Microphysics2M.accretion)
# and the [parameterization documentation](https://clima.github.io/CloudMicrophysics.jl/dev/Microphysics2M/#Accretion)
# for more details.

# We start by defining the single precision floating point type
# that will be used in the computations.
# We import the `Microphysics2M` module in which the `accretion` function is defined,
# the `SizeDistributions` module for the size distributions that this function takes,
# and the `Parameters` module in which we store the default values of free parameters.
FT = Float32

import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Parameters as CMP

nothing #hide

# We grab the parameters needed by the accretion function from the parameters module
# and define the example input values.
# Note that both the free parameters and the input values are of the same floating point type.
# All values are defined in base SI units.
const mp = CMP.Microphysics2MParams(FT)
const accr = mp.processes.accretion  # accretion parameters of Seifert and Beheng (2006)
const cloud = mp.cloud               # cloud droplets
const rain = mp.rain                 # raindrops
qₗ = FT(1e-3)  # Cloud liquid water specific content
qᵣ = FT(5e-4)  # Rain water specific content
ρₐ = FT(1)     # Air density
Nₗ = FT(1e8)   # Cloud droplet number concentration
Nᵣ = FT(1e4)   # Raindrop number concentration

nothing #hide

# Finally, we build the size distributions of the cloud droplets and the raindrops
# from their mass `L` and their number `N` per volume of air, and call `accretion`.
# It returns the rates of change of the mass `L` and the number `N` by accretion,
# for the cloud droplets (`lcl`) and the raindrops (`rai`), also per volume of air.
d_lcl = SD.SizeDistribution(cloud, (; L = ρₐ * qₗ, N = Nₗ))  # size distribution of the cloud droplets
d_rai = SD.SizeDistribution(rain, (; L = ρₐ * qᵣ, N = Nᵣ))   # size distribution of the raindrops
(; dL_rai_dt, dL_lcl_dt, dN_rai_dt, dN_lcl_dt) = CM2.accretion(accr, d_lcl, d_rai, ρₐ)
@info("Accretion rates: ", dL_rai_dt, dL_lcl_dt, dN_rai_dt, dN_lcl_dt)
