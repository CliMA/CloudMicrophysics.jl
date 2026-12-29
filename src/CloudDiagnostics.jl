"""
    CloudDiagnostics

 - radar reflectivity (1-moment and 2-moment)
 - effective radius  (1-moment and 2-moment)
"""
module CloudDiagnostics

import SpecialFunctions as SF

import ..Parameters as CMP
import ..Microphysics1M as CM1
import ..Microphysics2M as CM2
import ..DistributionTools as DT
import ..Common as CO
import ..Utilities as UT

"""
    radar_reflectivity_1M(precip, q, ρ)

  - `precip` - struct with 1-moment microphysics rain free parameters
  - `q` - specific content of rain
  - `ρ` - air density

Returns logarithmic radar reflectivity for the 1-moment microphysics
based on the assumed rain particle size distribution.
Normalized by the reflectivity of a 1 millimeter drop in a volume of 1 m³.
The values are clipped at -150 dBZ.
"""
function radar_reflectivity_1M(
    (; pdf, mass)::CMP.Rain,
    q::FT,
    ρ::FT,
) where {FT}

    # change units for accuracy
    n0 = CM1.get_n0(pdf) * FT(1e-12)
    λ_inv = CM1.lambda_inverse(pdf, mass, q, ρ) / FT(1e-3)

    Z = 720 * n0 * λ_inv^7
    log_10_Z₀ = FT(-18)
    log_Z = FT(10) * (log10(Z) - log_10_Z₀ - FT(9))

    return max(FT(-150), log_Z)
end

"""
    radar_reflectivity_2M(structs, q_lcl, q_rai, N_lcl, N_rai, ρ_air)

 - `structs` - structs microphysics 2-moment with SB2006 cloud droplets
   and raindrops size distributions parameters
 - `q_lcl` - cloud liquid water specific content
 - `q_rai` - rain water specific content
 - `N_lcl` - cloud droplet number density
 - `N_rai` - rain droplet number density
 - `ρ_air` - air density

Returns logarithmic radar reflectivity for the 2-moment microphysics SB2006,
the 6th moment in diameter of the assumed cloud and rain particle size distributions,
normalized by the reflectivity of a drop of 1 millimeter diameter in a volume of 1 m³.
The values are clipped at -150 dBZ.
"""
function radar_reflectivity_2M((; pdf_c, pdf_r)::CMP.SB2006, q_lcl, q_rai, N_lcl, N_rai, ρ_air)
    FT = eltype(q_lcl)
    # free parameters
    (; νc, μc) = pdf_c
    (; ρw) = pdf_r
    (νr, μr) = CM2._exponential_mass_exponents(FT)
    C = ρw * π / 6  # x = C D³
    log_10_Z₀ = -18

    notvalid(B) = iszero(B) || !isfinite(B)  # TODO: Verify that this is the right limit

    # Rain and cloud size distributions with the bounded mean mass, which hold the mass of the state
    (; Br) = CM2.pdf_rain_parameters_mass(pdf_r, q_rai, ρ_air, N_rai)
    (; Bc) = CM2.pdf_cloud_parameters_mass(pdf_c, q_lcl, ρ_air, N_lcl)
    N̄_rai = CM2.bounded_number(pdf_r, q_rai, ρ_air, N_rai)
    N̄_lcl = CM2.bounded_number(pdf_c, q_lcl, ρ_air, N_lcl)

    # 2nd moment in mass = C² times the 6th moment in diameter
    n_mass = 2
    Zc = notvalid(Bc) ? FT(0) : DT.generalized_gamma_Mⁿ(νc, μc, Bc, N̄_lcl, n_mass) / C^n_mass
    Zr = notvalid(Br) ? FT(0) : DT.generalized_gamma_Mⁿ(νr, μr, Br, N̄_rai, n_mass) / C^n_mass

    return max(FT(-150), 10 * (log10(max(FT(0), Zc + Zr)) - log_10_Z₀))
end

"""
    effective_radius_2M(structs, q_lcl, q_rai, N_lcl, N_rai, ρ_air)

 - `structs` - structs with SB2006 cloud droplets and raindrops
   size distribution parameters
 - `q_lcl` - cloud liquid water specific content
 - `q_rai` - rain water specific content
 - `N_lcl` - cloud droplet number density
 - `N_rai` - rain droplet number density
 - `ρ_air` - air density

Returns effective radius for the 2-moment microphysics scheme.
Computed based on the assumed cloud and rain particle size distributions.
"""
function effective_radius_2M((; pdf_c, pdf_r)::CMP.SB2006, q_lcl, q_rai, N_lcl, N_rai, ρ_air)
    FT = eltype(q_lcl)
    # free parameters
    (; νc, μc) = pdf_c
    (; ρw) = pdf_r
    (νr, μr) = CM2._exponential_mass_exponents(FT)
    C = FT(4 / 3 * π * ρw)
    # Rain and cloud size distributions with the bounded mean mass, which hold the mass of the state
    (; Br) = CM2.pdf_rain_parameters_mass(pdf_r, q_rai, ρ_air, N_rai)
    (; Bc) = CM2.pdf_cloud_parameters_mass(pdf_c, q_lcl, ρ_air, N_lcl)
    N̄_rai = CM2.bounded_number(pdf_r, q_rai, ρ_air, N_rai)
    N̄_lcl = CM2.bounded_number(pdf_c, q_lcl, ρ_air, N_lcl)

    notvalid(B) = iszero(B) || !isfinite(B)
    # 3rd moment in radius = 1st moment in mass
    n_mass = 1
    M3_c = notvalid(Bc) ? FT(0) : DT.generalized_gamma_Mⁿ(νc, μc, Bc, N̄_lcl, n_mass) / C
    M3_r = notvalid(Br) ? FT(0) : DT.generalized_gamma_Mⁿ(νr, μr, Br, N̄_rai, n_mass) / C

    # 2nd moment in radius = (2/3)rd moment in mass
    # (use a Float, not a Rational: a rational exponent forces a runtime
    #  Rational{Int64}/gcd construction in GPU kernels)
    n_mass = FT(2) / 3
    M2_c = notvalid(Bc) ? FT(0) : DT.generalized_gamma_Mⁿ(νc, μc, Bc, N̄_lcl, n_mass) / C^(n_mass)
    M2_r = notvalid(Br) ? FT(0) : DT.generalized_gamma_Mⁿ(νr, μr, Br, N̄_rai, n_mass) / C^(n_mass)

    return M2_c + M2_r <= UT.ϵ_numerics(FT) ? FT(0) : (M3_c + M3_r) / (M2_c + M2_r)
end

"""
    effective_radius_Liu_Hallet_97(wtr, ρ_air, q_lcl, N_lcl, q_rai, N_rai)
    effective_radius_Liu_Hallet_97(wtr, ρ_air, q_lcl)

 - `wtr` - a struct with water properties (contains the water density `ρw`)
 - `ρ_air` - air density
 - `q_lcl` - cloud water specific content
 - `N_lcl` - cloud droplet number density
 - `q_rai` - rain water specific content
 - `N_rai` - rain droplet number density

Returns effective radius using the "1/3" power law from Liu and Hallett (1997).
If not provided by the user, it is assumed that there is no rain present and that
the cloud droplet number concentration is 1e8 1/m3 (100 1/cm3).
"""
function effective_radius_Liu_Hallet_97(
    (; ρw)::Union{CMP.WaterProperties{FT}, CMP.CloudLiquid{FT}},
    ρ_air::FT,
    q_lcl::FT,
    N_lcl::FT,
    q_rai::FT,
    N_rai::FT,
) where {FT}

    k = FT(0.8)
    r_vol =
        ((N_lcl + N_rai) < UT.ϵ_numerics(FT)) ? FT(0) :
        (
            (FT(3) * (q_lcl + q_rai) * ρ_air) /
            (FT(4) * π * ρw * (N_lcl + N_rai))
        )^FT(1 / 3)

    return r_vol / k^FT(1 / 3)
end
function effective_radius_Liu_Hallet_97(
    wtr::Union{CMP.WaterProperties{FT}, CMP.CloudLiquid{FT}},
    ρ_air::FT,
    q_lcl::FT,
) where {FT}
    return effective_radius_Liu_Hallet_97(
        wtr::Union{CMP.WaterProperties{FT}, CMP.CloudLiquid{FT}},
        ρ_air::FT,
        q_lcl::FT,
        FT(1e8),
        FT(0),
        FT(0),
    )
end

"""
    effective_radius_const(cloud_params)

  - `cloud_params` - a struct with cloud liquid or cloud ice parameters

Returns a constant assumed effective radius for clouds
"""
function effective_radius_const(cloud_params::CMP.CloudLiquid{FT}) where {FT}
    return cloud_params.r_eff
end
function effective_radius_const(cloud_params::CMP.CloudIce{FT}) where {FT}
    return cloud_params.r_eff
end

end # end module
