import Test as TT

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.PrecipitationSusceptibility as CMPS
import CloudMicrophysics.SizeDistributions as SD

"""
Logarithmic derivative of universal function for autoconversion as described
    in Glassmeier & Lohmann, which is (1 + Phi(τ)/(1 - τ^2)) for Phi(τ)
    from SB2006.
"""
d_ln_phi_au_d_ln_τ(
    (; A, a, b)::CMP.AcnvSB2006{FT},
    τ::FT,
) where {FT <: AbstractFloat} =
    -(
        A *
        τ^a *
        (1 - τ^a)^(b - 1) *
        (a * (τ - 1) * ((b + 1) * τ^a - 1) - 2 * τ * (τ^a - 1))
    ) / (A * (τ - 1) * τ^a * (1 - τ^a)^b + (τ - 1)^3)

"""
Logarithmic derivative of universal function for accretion as described
    in Glassmeier & Lohmann
"""
d_ln_phi_acc_d_ln_τ(
    (; τ0, c)::CMP.AccrSB2006{FT},
    τ::FT,
) where {FT <: AbstractFloat} = (c * τ0) / (τ + τ0)


TT.@testset "precipitation_susceptibility_SB2006 ($FT)" for FT in (Float64, Float32)
    (; cloud, rain, processes) = CMP.Microphysics2MParams(FT)

    q_lcl = FT(0.5e-3)
    N_lcl = FT(1e8)
    q_rai = FT(1e-5)
    N_rai = FT(1e4)
    ρ = FT(1)

    τ = q_rai / (q_lcl + q_rai)

    d_lcl(N) = SD.SizeDistribution(cloud, (; L = ρ * q_lcl, N))
    d_rai(q_rai) = SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai))

    aut_rates = TT.@inferred CMPS.precipitation_susceptibility_autoconversion(
        processes.autoconversion, d_lcl(N_lcl), d_rai(q_rai), ρ,
    )
    acc_rates = TT.@inferred CMPS.precipitation_susceptibility_accretion(
        processes.accretion, d_lcl(N_lcl), d_rai(q_rai), ρ,
    )

    TT.@test aut_rates.d_ln_pp_d_ln_q_lcl isa FT
    TT.@test acc_rates.d_ln_pp_d_ln_q_lcl isa FT
    TT.@test aut_rates.d_ln_pp_d_ln_N_lcl ≈ FT(-2)
    TT.@test aut_rates.d_ln_pp_d_ln_N_rai == zero(FT)
    TT.@test aut_rates.d_ln_pp_d_ln_q_lcl ≈
             4 - (1 - τ) * d_ln_phi_au_d_ln_τ(processes.autoconversion, τ)
    TT.@test aut_rates.d_ln_pp_d_ln_q_rai ≈
             (1 - τ) * d_ln_phi_au_d_ln_τ(processes.autoconversion, τ)

    TT.@test acc_rates.d_ln_pp_d_ln_N_lcl == zero(FT)
    TT.@test acc_rates.d_ln_pp_d_ln_N_rai == zero(FT)
    TT.@test acc_rates.d_ln_pp_d_ln_q_lcl ≈
             1 - (1 - τ) * d_ln_phi_acc_d_ln_τ(processes.accretion, τ)
    TT.@test acc_rates.d_ln_pp_d_ln_q_rai ≈
             1 + (1 - τ) * d_ln_phi_acc_d_ln_τ(processes.accretion, τ)

    # Trace-rain initiation limit (`τ -> 0`, `q_rai << q_lcl`) and saturated mean droplet mass (`ρ q_lcl / N_lcl > m_star`)
    q_rai_trace = FT(1e-10)
    N_lcl_sparse = FT(1e6) # ρ q_lcl / N_lcl = 5e-10 > m_star = 2.6e-10 -> m̄_c clamped at m_star
    τ_trace = q_rai_trace / (q_lcl + q_rai_trace)
    aut_sat = TT.@inferred CMPS.precipitation_susceptibility_autoconversion(
        processes.autoconversion, d_lcl(N_lcl_sparse), d_rai(q_rai_trace), ρ,
    )
    TT.@test aut_sat.d_ln_pp_d_ln_N_lcl == zero(FT)
    TT.@test aut_sat.d_ln_pp_d_ln_q_lcl ≈ 2 - (1 - τ_trace) * d_ln_phi_au_d_ln_τ(processes.autoconversion, τ_trace)

    # Below its lower limit, the mean droplet mass is set to m_min, so the rate does not depend on the number
    aut_small =
        CMPS.precipitation_susceptibility_autoconversion(processes.autoconversion, d_lcl(FT(1e13)), d_rai(q_rai), ρ)
    TT.@test aut_small.d_ln_pp_d_ln_N_lcl == zero(FT)
    TT.@test aut_small.d_ln_pp_d_ln_q_lcl ≈ 2 - (1 - τ) * d_ln_phi_au_d_ln_τ(processes.autoconversion, τ)
end
nothing
