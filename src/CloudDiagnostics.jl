"""
    CloudDiagnostics

Radar reflectivity and effective radius of clouds and precipitation:

 - `radar_reflectivity` and `effective_radius`, from the size distributions of cloud droplets and raindrops
 - `radar_reflectivity_1M`, of the 1-moment rain
 - `effective_radius_Liu_Hallet_97`, from the specific contents and the numbers of cloud droplets and raindrops
 - `effective_radius_const`, a constant of the parameters
"""
module CloudDiagnostics

import ..Parameters as CMP
import ..Microphysics1M as CM1
import ..SizeDistributions as SD
import ..Utilities as UT

const SphereDistribution = SD.SizeDistribution{<:CMP.SphericalParticle}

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
    radar_reflectivity(d, ds...)

Return the logarithmic radar reflectivity [dBZ] of all liquid drops with the size distributions `d, ds...`.

It is `10 log₁₀(Z / Z₀)`, and at least -150 dBZ.
`Z = ∫ D⁶ N′(D) dD` is the sum of the sixth moments of the distributions in the diameter `D`,
and `Z₀` is the value for one drop of 1 mm in diameter per m³.

# Arguments
- `d, ds...`: one [`SD.SizeDistribution`](@ref) for each category of drops,
  such as the cloud droplets and the raindrops
"""
function radar_reflectivity(d::SphereDistribution, ds::SphereDistribution...)
    Z = sum(d -> SD.diameter_moment(d, 6), (d, ds...))  # ∫ D⁶ N′(D) dD [m⁶/m³]
    log10_Z₀ = -18  # Z₀ = (1e-3 m)⁶ / m³, one drop of 1 mm per m³
    return max(10 * (log10(Z) - log10_Z₀), -150)
end

"""
    effective_radius(d, ds...)

Return the effective radius [m] of all spheres with the size distributions `d, ds...`.

It is the ratio of the third to the second moment in the radius, each summed over the distributions.
It is zero without particles.

# Arguments
- `d, ds...`: one [`SD.SizeDistribution`](@ref) for each category of spheres,
  such as the cloud droplets and the raindrops
"""
function effective_radius(d::SphereDistribution, ds::SphereDistribution...)
    M₃ = sum(d -> SD.diameter_moment(d, 3), (d, ds...))
    M₂ = sum(d -> SD.diameter_moment(d, 2), (d, ds...))
    # r_eff = ∫ r³ N′(D) dD / ∫ r² N′(D) dD = M₃ / (2 M₂), with the radius r = D / 2
    return UT.guarded_quotient(M₃, M₂) / 2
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
