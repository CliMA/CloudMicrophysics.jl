import Test as TT

import CloudMicrophysics as CM
import ClimaParams as CP

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Utilities as UT
import CloudMicrophysics.CloudDiagnostics as CMD

function test_cloud_diagnostics(FT)

    # Seifert and Beheng 2006 parameters
    override_file = joinpath(
        pkgdir(CM),
        "src",
        "parameters",
        "toml",
        "SB2006_paper.toml",
    )
    toml_dict = CP.create_toml_dict(FT; override_file)
    cloud_2m = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain_2m = CMP.ParticleCategory(CMP.Rain, toml_dict)

    # Water parameters
    wtr = CMP.WaterProperties(FT)
    rain = CMP.Rain(FT)
    cloud_liquid = CMP.CloudLiquid(FT)
    cloud_ice = CMP.CloudIce(FT)

    TT.@testset "1M microphysics RadarReflectivity" begin

        # some example values
        ρ_air = FT(1)
        q_rai = FT(0.18e-3)

        TT.@test CMD.radar_reflectivity_1M(rain, q_rai, ρ_air) ≈ FT(12.17) atol =
            0.2

        q_rai = FT(0.89e-4)

        TT.@test CMD.radar_reflectivity_1M(rain, q_rai, ρ_air) ≈ FT(6.68) atol =
            0.2

    end

    TT.@testset "2M microphysics - Seifert and Beheng 2006 effective radius and reflectivity" begin
        #setup
        ρₐ = FT(1)
        distributions(qₗ, qᵣ, Nₗ, Nᵣ) =
            (
                SD.SizeDistribution(cloud_2m, (; L = ρₐ * qₗ, N = Nₗ)),
                SD.SizeDistribution(rain_2m, (; L = ρₐ * qᵣ, N = Nᵣ)),
            )

        q_lcl = [FT(2.128e-4), FT(2.128e-20), FT(1.6e-12), FT(0)]
        N_lcl = [FT(15053529), FT(3), FT(5512), FT(0)]
        q_rai = [FT(1.573e-4), FT(1.573e-4), FT(1.9e-15), FT(0)]
        N_rai = [FT(510859), FT(510859), FT(0), FT(0)]

        # Reference values. In the third case:
        # - The mean droplet mass is below m_min, so the droplets have the mean mass m_min.
        # - The rain has no number, so its drops have the largest mean mass.
        # - In Float32, the rain mass is below the presence threshold `ϵ_numerics`.
        rr = [FT(5.5020744), FT(5.4819007), FT == Float32 ? FT(-134.3453) : FT(-61.592436), FT(-150)]
        reff = [FT(2.3541444e-5), FT(6.91594e-5), FT(1.0559894e-6), FT(0)]

        for (qₗ, Nₗ, qᵣ, Nᵣ, rₑ, Z) in zip(q_lcl, N_lcl, q_rai, N_rai, reff, rr)
            #action
            Z_val = CMD.radar_reflectivity(distributions(qₗ, qᵣ, Nₗ, Nᵣ)...)
            rₑ_val = CMD.effective_radius(distributions(qₗ, qᵣ, Nₗ, Nᵣ)...)
            #test
            TT.@test rₑ_val ≈ rₑ atol = FT(1e-6)
            TT.@test Z_val ≈ Z atol = FT(1e-4)
        end

        # Marshall and Palmer (1948), Table 1: Z = 296 mm⁶/m³ for N′(D) = N₀ exp(-λ D) at a rain rate of 1 mm/h
        N₀, λ = FT(8e6), FT(4100)
        Nᵣ = N₀ / λ
        qᵣ = FT(π) * rain_2m.particle.ρ * Nᵣ / λ^3 / ρₐ
        TT.@test CMD.radar_reflectivity(distributions(FT(0), qᵣ, FT(0), Nᵣ)...) ≈ 10 * log10(FT(296)) atol =
            0.01

        # the distribution of the rain alone gives the same as with an empty cloud distribution
        d_rai = SD.SizeDistribution(rain_2m, (; L = ρₐ * qᵣ, N = Nᵣ))
        TT.@test CMD.radar_reflectivity(d_rai) == CMD.radar_reflectivity(distributions(FT(0), qᵣ, FT(0), Nᵣ)...)
        TT.@test CMD.effective_radius(d_rai) == CMD.effective_radius(distributions(FT(0), qᵣ, FT(0), Nᵣ)...)
        # the effective radius of an exponential distribution is M₃ / (2 M₂) = 3 / (2 λ)
        TT.@test CMD.effective_radius(d_rai) ≈ 3 / (2 * SD.slope(d_rai))

        # outside the bounds of the mean mass, the diagnostics integrate the bounded distribution, which holds the
        # mass of the state: they are those of the bounded number
        for (qₗ, Nₗ, qᵣ, Nᵣ) in ((FT(1e-3), FT(1e5), FT(1e-4), FT(1e8)), (FT(1e-4), FT(1e12), FT(1e-6), FT(1e-1)))
            Ñₗ = SD.SizeDistribution(cloud_2m, (; L = ρₐ * qₗ, N = Nₗ)).Ñ
            Ñᵣ = SD.SizeDistribution(rain_2m, (; L = ρₐ * qᵣ, N = Nᵣ)).Ñ
            TT.@test CMD.radar_reflectivity(distributions(qₗ, qᵣ, Nₗ, Nᵣ)...) ≈
                     CMD.radar_reflectivity(distributions(qₗ, qᵣ, Ñₗ, Ñᵣ)...) rtol = 1e-5
            TT.@test CMD.effective_radius(distributions(qₗ, qᵣ, Nₗ, Nᵣ)...) ≈
                     CMD.effective_radius(distributions(qₗ, qᵣ, Ñₗ, Ñᵣ)...) rtol = 1e-5
        end

        # Rain with a mass just above `ϵ_numerics` has the effective radius of its drops
        d_trace = SD.SizeDistribution(rain_2m, (; L = 2 * UT.ϵ_numerics(FT), N = FT(0)))
        TT.@test CMD.effective_radius(d_trace) ≈ 3 / (2 * SD.slope(d_trace))

        # Trace masses, which are below the threshold `ϵ_numerics` in Float32 but not in Float64
        qₗ = FT(1.037e-25)
        Nₗ = FT(5.225e-12)
        qᵣ = FT(2.448e-27)
        Nᵣ = FT(5.136e-18)
        Z_val = CMD.radar_reflectivity(distributions(qₗ, qᵣ, Nₗ, Nᵣ)...)
        rₑ_val = CMD.effective_radius(distributions(qₗ, qᵣ, Nₗ, Nᵣ)...)
        TT.@test isfinite(rₑ_val) && rₑ_val >= FT(0)
        FT == Float32 && TT.@test rₑ_val == FT(0)
        TT.@test Z_val ≈ FT(-150) atol = FT(1e-4)
    end

    TT.@testset "Effective radius - '1/3' power law from Liu and Hallett (1997)" begin
        #setup
        ρ_air = FT(1)
        q_lcl = FT(2.128e-4)
        N_lcl = FT(15053529)
        q_rai = FT(1.573e-4)
        N_rai = FT(510859)

        #action
        reff = CMD.effective_radius_Liu_Hallet_97(
            wtr,
            ρ_air,
            q_lcl,
            N_lcl,
            q_rai,
            N_rai,
        )
        #test
        TT.@test reff ≈ FT(2.66e-05) atol = FT(8e-6)

        TT.@test CMD.effective_radius_Liu_Hallet_97(
            wtr,
            ρ_air,
            q_lcl,
            FT(1e8),
            FT(0),
            FT(0),
        ) == CMD.effective_radius_Liu_Hallet_97(wtr, ρ_air, q_lcl)

        TT.@test CMD.effective_radius_Liu_Hallet_97(wtr, ρ_air, q_lcl) ==
                 CMD.effective_radius_Liu_Hallet_97(cloud_liquid, ρ_air, q_lcl)
    end

    TT.@testset "Constant effective radius" begin
        TT.@test CMD.effective_radius_const(cloud_liquid) == FT(14e-6)
        TT.@test CMD.effective_radius_const(cloud_ice) == FT(25e-6)
    end
end

TT.@testset "Cloud Diagnostics Tests ($FT)" for FT in (Float64, Float32)
    test_cloud_diagnostics(FT)
end
nothing
