module PrecipitationSusceptibility

import ..Microphysics2M as CM2
import ..Parameters as CMP
import ..SizeDistributions as SD

using ForwardDiff
import StaticArrays as SA

export precipitation_susceptibility_autoconversion
export precipitation_susceptibility_accretion

"""
    precip_susceptibility_rates{FT}

A structure containing the logarithmic derivatives of the production of
precipitation with respect to the specific contents and number
densities of cloud liquid water and rain water.
"""
@kwdef struct precip_susceptibility_rates{FT}
    d_ln_pp_d_ln_q_lcl::FT = FT(0)
    d_ln_pp_d_ln_q_rai::FT = FT(0)
    d_ln_pp_d_ln_N_lcl::FT = FT(0)
    d_ln_pp_d_ln_N_rai::FT = FT(0)
end

"""
    precipitation_susceptibility_autoconversion(acnv, d_lcl, d_rai, ρ)

Compute the precipitation susceptibilities of the autoconversion, as a [`precip_susceptibility_rates`](@ref).

They are the derivatives `∂ log(r) / ∂ log(X)` of the rate `r` at which the autoconversion produces rain mass,
where `X` is the mass or the number of the cloud droplets or of the raindrops.
They are NaN where the rate is zero, as it is without cloud droplets.

# Arguments
- `acnv`: autoconversion parameters, [`CMP.AcnvSB2006`](@ref)
- `d_lcl`, `d_rai`: size distributions of the cloud droplets and the raindrops, [`SD.SizeDistribution`](@ref)
- `ρ`: air density [kg/m³]
"""
precipitation_susceptibility_autoconversion(acnv::CMP.AcnvSB2006, d_lcl, d_rai, ρ) =
    logarithmic_derivatives((d_lcl, d_rai) -> CM2.autoconversion(acnv, d_lcl, d_rai, ρ).dL_rai_dt, d_lcl, d_rai)

"""
    precipitation_susceptibility_accretion(accr, d_lcl, d_rai, ρ)

Compute the precipitation susceptibilities of the accretion, as a [`precip_susceptibility_rates`](@ref).

They are the derivatives `∂ log(r) / ∂ log(X)` of the rate `r` at which the accretion produces rain mass,
where `X` is the mass or the number of the cloud droplets or of the raindrops.
They are NaN where the rate is zero, as it is without cloud droplets or without raindrops.

# Arguments
- `accr`: accretion parameters, [`CMP.AccrSB2006`](@ref)
- `d_lcl`, `d_rai`: size distributions of the cloud droplets and the raindrops, [`SD.SizeDistribution`](@ref)
- `ρ`: air density [kg/m³]
"""
precipitation_susceptibility_accretion(accr::CMP.AccrSB2006, d_lcl, d_rai, ρ) =
    logarithmic_derivatives((d_lcl, d_rai) -> CM2.accretion(accr, d_lcl, d_rai, ρ).dL_rai_dt, d_lcl, d_rai)

# The derivatives of `log(rate(d_lcl, d_rai))` with respect to the logarithms of the masses and the numbers.
# The masses are multiplied by the factors `a` and the numbers by the factors `b`,
# and the gradient is taken with respect to the logarithms of these factors, at factors of one.
function logarithmic_derivatives(rate, d_lcl, d_rai)
    FT = Base.promote_typeof(d_lcl.L, d_rai.L)
    log_rate((log_a_lcl, log_a_rai, log_b_lcl, log_b_rai)) =
        log(rate(scaled(d_lcl, exp(log_a_lcl), exp(log_b_lcl)), scaled(d_rai, exp(log_a_rai), exp(log_b_rai))))
    grad = ForwardDiff.gradient(log_rate, zero(SA.SVector{4, FT}))
    return precip_susceptibility_rates(;
        d_ln_pp_d_ln_q_lcl = grad[1],
        d_ln_pp_d_ln_q_rai = grad[2],
        d_ln_pp_d_ln_N_lcl = grad[3],
        d_ln_pp_d_ln_N_rai = grad[4],
    )
end

# The size distribution `d` with its mass times `a` and its number times `b`.
# - Where the mean mass is within its limits (`Ñ == N`), it is multiplied by `a / b`, and `Ñ` by `b`.
# - Where a limit sets the mean mass, it stays at that limit, and `Ñ` is multiplied by `a`.
# The factor `one(a)` gives `m̄` the number type of `a`.
function scaled((; particle, shape, L, N, Ñ, m̄)::SD.SizeDistribution, a, b)
    (Ñ, m̄) = Ñ == N ? (Ñ * b, m̄ * a / b) : (Ñ * a, m̄ * one(a))
    return SD.SizeDistribution(particle, shape, L * a, N * b, Ñ, m̄)
end

end # module
