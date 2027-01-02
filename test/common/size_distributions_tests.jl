import Test as TT
import ClimaParams as CP
import ForwardDiff as FD
import QuadGK as QGK

import CloudMicrophysics.Common as CO
import CloudMicrophysics.DistributionTools as DT
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.TerminalVelocities as TV
import CloudMicrophysics.Utilities as UT

# The moments of the size distributions against integrals over the diameter,
# and the distributions against those of `Microphysics2M`
function test_size_distributions(::Type{FT}) where {FT}
    toml_dict = CP.create_toml_dict(FT)
    cloud = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain = CMP.ParticleCategory(CMP.Rain, toml_dict)
    (pdf_c, pdf_r) = (CMP.CloudParticlePDF_SB2006(toml_dict), CMP.RainParticlePDF_SB2006(toml_dict))
    ρₐ = FT(1.2)
    k_m = FT(π) / 6 * rain.particle.ρ
    function integral(f, d)
        (D_min, D_max) = SD.diameter_bounds(d, FT(1e-6))
        return QGK.quadgk(f, FT(0), D_min, D_max, 3D_max; rtol = 1e-6)[1]
    end
    # contents and numbers within and outside the limits of the mean mass
    cases = (
        (cloud, FT[1e-8, 1e-5, 1e-3], FT[1e2, 1e6, 1e8, 1e12]),
        (rain, FT[1e-6, 1e-4, 1e-2], FT[1e-2, 1e1, 1e3, 1e5, 1e8]),
    )

    TT.@testset "parameters of the categories ($FT)" begin
        TT.@test eltype(cloud) == eltype(rain) == FT
        TT.@test isbits(cloud) && isbits(rain)
        TT.@test cloud.limits.m_min < cloud.limits.m_max == rain.limits.m_min < rain.limits.m_max
        # a generalized gamma shape with the exponents of the exponential one gives the same distribution
        gamma_rain =
            CMP.ParticleCategory(rain.particle, CMP.GeneralizedGammaShape(; μ = FT(0), γ = FT(1)), rain.limits)
        (d, d_gamma) = map(c -> SD.SizeDistribution(c, (; L = ρₐ * FT(1e-4), N = FT(1e3))), (rain, gamma_rain))
        TT.@test SD.slope(d) ≈ SD.slope(d_gamma) rtol = 32eps(FT)
        TT.@test SD.size_distribution(d)(FT(1e-3)) ≈ SD.size_distribution(d_gamma)(FT(1e-3)) rtol = 1000eps(FT)
    end

    TT.@testset "size distributions ($FT)" begin
        for (category, qs, Ns) in cases, q in qs, N in Ns
            d = SD.SizeDistribution(category, (; L = ρₐ * q, N))
            (; m_min, m_max) = category.limits
            m̄ = clamp(ρₐ * q / N, m_min, m_max)
            TT.@test d.m̄ ≈ m̄ rtol = 16eps(FT)
            TT.@test d.Ñ ≈ ρₐ * q / m̄ rtol = 16eps(FT)
            TT.@test SD.number_ratio(d) ≈ N * m̄ / (ρₐ * q) rtol = 16eps(FT)
            D_eq = SD.equivalent_diameter(d)
            TT.@test D_eq ≈ SD.equivalent_diameter(category.particle, d.m̄) rtol = 16eps(FT)
            TT.@test SD.particle_mass(category.particle, D_eq) ≈ d.m̄ rtol = 16eps(FT)
            # the quantiles bound the fraction `1 - 2p` of the particles
            p = FT(1e-2)
            (D_min, D_max) = SD.diameter_bounds(d, p)
            N′ = SD.size_distribution(d)
            TT.@test QGK.quadgk(N′, D_min, D_eq, D_max; rtol = 1e-6)[1] ≈ (1 - 2p) * d.Ñ rtol = 1e-5
            N̂′ = SD.normalized_distribution(d)
            for D in D_eq .* FT[0.3, 1, 1.5]
                TT.@test N′(D) ≈ d.Ñ / D_eq * N̂′(D / D_eq) rtol = 100eps(FT)
            end
        end
    end

    TT.@testset "size distributions against Microphysics2M ($FT)" begin
        for ((category, qs, Ns), pdf) in zip(cases, (pdf_c, pdf_r)), q in qs, N in Ns
            d = SD.SizeDistribution(category, (; L = ρₐ * q, N))
            TT.@test d.Ñ ≈ CM2.bounded_number(pdf, q, ρₐ, N) rtol = 16eps(FT)
            (N′, N′_ref) = (SD.size_distribution(d), DT.size_distribution(pdf, q, ρₐ, N))
            for D in SD.equivalent_diameter(d) .* FT[0.3, 1, 1.5]
                TT.@test N′(D) ≈ N′_ref(D) rtol = 1000eps(FT)
            end
            p = FT(1e-6)
            bounds = CM2.get_size_distribution_bounds(pdf, q, ρₐ, N, p)
            # for the cloud droplets, the upper bound takes the fraction `p`,
            # where `Microphysics2M` takes the rounded `1 - (1 - p)`
            TT.@test all(isapprox.(SD.diameter_bounds(d, p), bounds; rtol = 1e-3))
        end
    end

    TT.@testset "normalized distributions ($FT)" begin
        TT.@test cloud.shape.λ̂ ≈ cbrt(FT(2)) && rain.shape.λ̂ ≈ cbrt(FT(6))
        for category in (cloud, rain)
            N̂′ = SD.normalized_distribution(SD.SizeDistribution(category, (; L = FT(1e-4), N = FT(1e4))))
            # the fractions of the number and of the mass are one
            TT.@test QGK.quadgk(N̂′, FT(0), FT(1), FT(30))[1] ≈ 1 rtol = 1e-5
            TT.@test SD.moment(N̂′, 0) == 1
            TT.@test SD.moment(N̂′, 3) ≈ 1 rtol = 64eps(FT)
            # the shape stores the moments
            TT.@test all(k -> isapprox(category.shape.moment_ratios[k + 1], SD.moment(N̂′, k); rtol = 100eps(FT)), 0:9)
            for k in 1:6
                TT.@test SD.moment(N̂′, k) ≈ QGK.quadgk(D̂ -> D̂^k * N̂′(D̂), FT(0), FT(1), FT(30))[1] rtol = 1e-5
            end
        end
    end

    TT.@testset "moments ($FT)" begin
        for (category, qs, Ns) in cases, q in qs, N in Ns
            d = SD.SizeDistribution(category, (; L = ρₐ * q, N))
            TT.@test SD.diameter_moment(d, 0) ≈ d.Ñ rtol = 16eps(FT)
            TT.@test k_m * SD.diameter_moment(d, 3) ≈ ρₐ * q rtol = 64eps(FT)
            TT.@test SD.mass_moment(d, 1) ≈ ρₐ * q rtol = 64eps(FT)
            N′ = SD.size_distribution(d)
            for k in 1:6
                M = integral(D -> D^k * N′(D), d)
                TT.@test SD.diameter_moment(d, k) ≈ M rtol = 1e-5
                TT.@test SD.mean_diameter_power(d, k) ≈ M / d.Ñ rtol = 1e-5
            end
            TT.@test SD.mass_moment(d, 2) ≈ k_m^2 * SD.diameter_moment(d, 6) rtol = 64eps(FT)
        end
        # the ratios in closed form: (3n)! / 6ⁿ for the raindrops, and (n + 1)! / 2ⁿ for the cloud droplets
        (d_cloud, d_rain) = map(c -> SD.SizeDistribution(c, (; L = FT(1e-4), N = FT(0))), (cloud, rain))
        TT.@test SD.mass_moment_ratio(d_rain, 2) ≈ 20 rtol = 64eps(FT)
        TT.@test SD.mass_moment_ratio(d_rain, 3) ≈ 1680 rtol = 64eps(FT)
        TT.@test SD.mass_moment_ratio(d_cloud, 2) ≈ 1.5 rtol = 64eps(FT)
        TT.@test SD.mass_moment_ratio(d_cloud, 3) ≈ 3 rtol = 64eps(FT)
        d = SD.SizeDistribution(rain, (; L = ρₐ * FT(1e-4), N = FT(1e3)))
        TT.@test SD.diameter_moment.(d, 0:3) == [SD.diameter_moment(d, k) for k in 0:3]
        TT.@test SD.mass_moment(d, 3) ≈ 1680 * d.Ñ * d.m̄^3 rtol = 64eps(FT)
    end

    TT.@testset "mean terminal velocities ($FT)" begin
        # the mean velocities weighted by number and by mass are integrals over the distribution
        for (category, qs, Ns) in cases, q in qs, N in Ns
            d = SD.SizeDistribution(category, (; L = ρₐ * q, N))
            N′ = SD.size_distribution(d)
            v = CO.particle_terminal_velocity(category.particle.terminal_velocity, ρₐ)
            (; v_n, v_m) = TV.terminal_velocity(d, ρₐ)
            TT.@test v_n ≈ integral(D -> v(D) * N′(D), d) / d.Ñ rtol = 1e-5
            TT.@test v_m ≈ integral(D -> v(D) * D^3 * N′(D), d) / SD.diameter_moment(d, 3) rtol = 1e-5
        end
        # the law of Seifert and Beheng (2006) for raindrops, which is zero below the diameter D₀
        law = CMP.SB2006VelType(toml_dict)
        (; ρ0, aR, bR, cR) = law
        D₀ = log(bR / aR) / cR
        v_SB(D) = max(0, sqrt(ρ0 / ρₐ) * (aR - bR * exp(-cR * D)))
        rain_SB = CMP.ParticleCategory(CMP.Rain, toml_dict; terminal_velocity = law)
        for m̄ in FT[3e-10, 1e-8, 1e-6, 4e-6]
            d = SD.SizeDistribution(rain_SB, (; L = FT(1e-4), N = FT(1e-4) / m̄))
            N′ = SD.size_distribution(d)
            above(f) = QGK.quadgk(f, D₀, D₀ + 60 / SD.slope(d); rtol = 1e-8)[1]
            (; v_n, v_m) = TV.terminal_velocity(d, ρₐ)
            TT.@test v_n ≈ above(D -> v_SB(D) * N′(D)) / d.Ñ rtol = 1e-3
            TT.@test v_m ≈ above(D -> v_SB(D) * D^3 * N′(D)) / SD.diameter_moment(d, 3) rtol = 1e-3
        end
    end

    TT.@testset "absent particles ($FT)" begin
        for category in (cloud, rain), N in FT[0, 1e8]
            d = SD.SizeDistribution(category, (; L = FT(0), N))
            TT.@test UT.is_absent(d)
            TT.@test all(isfinite, (d.Ñ, d.m̄, SD.slope(d)))
            TT.@test all(iszero, SD.size_distribution(d).(FT[0, 0.1, Inf]))
            TT.@test all(k -> iszero(SD.diameter_moment(d, k)), 0:6)
            TT.@test all(iszero, TV.terminal_velocity(d, ρₐ))
        end
        # the limit applies to the mass per volume of air
        ϵ = UT.ϵ_numerics(FT)
        TT.@test UT.is_absent(SD.SizeDistribution(rain, (; L = prevfloat(ϵ), N = FT(1))))
        TT.@test !UT.is_absent(SD.SizeDistribution(rain, (; L = ϵ, N = FT(1))))
        # mass without number has particles of the largest mean mass
        d = SD.SizeDistribution(rain, (; L = ρₐ * FT(1e-4), N = FT(0)))
        TT.@test !UT.is_absent(d) && d.m̄ == rain.limits.m_max && iszero(SD.number_ratio(d))
    end

    TT.@testset "inference and derivatives ($FT)" begin
        for category in (cloud, rain)
            d = TT.@inferred SD.SizeDistribution(category, (; L = ρₐ * FT(1e-4), N = FT(1e4)))
            TT.@test (TT.@inferred TV.terminal_velocity(d, ρₐ)) isa @NamedTuple{v_n::FT, v_m::FT}
            TT.@test (TT.@inferred SD.diameter_moment(d, 2)) isa FT
            TT.@test (TT.@inferred SD.mass_moment(d, 2)) isa FT
            TT.@test (TT.@inferred SD.diameter_bounds(d, 0.1)) isa NTuple{2, Float64}
            # within the limits of the mean mass, M₆ ∝ q² / N
            (q, N) = category === cloud ? (FT(1e-4), FT(1e8)) : (FT(1e-4), FT(1e4))
            log_M₆(q, N) = log(SD.diameter_moment(SD.SizeDistribution(category, (; L = ρₐ * q, N)), 6))
            TT.@test q * FD.derivative(q -> log_M₆(q, N), q) ≈ 2 rtol = 1e-4
            TT.@test N * FD.derivative(N -> log_M₆(q, N), N) ≈ -1 rtol = 1e-4
            TT.@test isfinite(
                FD.derivative(
                    N -> TV.terminal_velocity(SD.SizeDistribution(category, (; L = ρₐ * q, N)), ρₐ).v_m,
                    FT(0),
                ),
            )
            for q in FT[0, 1e-4]
                v_m(q) = TV.terminal_velocity(SD.SizeDistribution(category, (; L = ρₐ * q, N = FT(1e4))), ρₐ).v_m
                M₆(q) = SD.diameter_moment(SD.SizeDistribution(category, (; L = ρₐ * q, N = FT(1e4))), 6)
                TT.@test isfinite(FD.derivative(v_m, q)) && isfinite(FD.derivative(M₆, q))
            end
        end
    end
end

# Parameters and a state of different float types give the distribution of the wider type
function test_mixed_precision(::Type{FT_params}, ::Type{FT}) where {FT_params, FT}
    toml_dict = CP.create_toml_dict(FT_params)
    TT.@testset "mixed precision (parameters $FT_params, state $FT)" begin
        for (type, N) in ((CMP.CloudLiquid, FT(1e8)), (CMP.Rain, FT(1e4)))
            category = CMP.ParticleCategory(type, toml_dict)
            # masses below the threshold of `Float32`, and mean masses within and outside the limits
            for L in FT[1e-14, 1e-8, 1e-4, 1e2]
                d = TT.@inferred SD.SizeDistribution(category, (; L, N))
                TT.@test d.m̄ isa Float64
                TT.@test !UT.is_absent(d) && d.Ñ * d.m̄ ≈ L
                TT.@test (TT.@inferred SD.size_distribution(d))(FT(1e-4)) isa Float64
            end
            L = FT(1e-4)
            m̄(L, N) = SD.SizeDistribution(category, (; L, N)).m̄
            TT.@test FD.derivative(L -> m̄(L, N), L) ≈ 1 / N
            TT.@test FD.derivative(N -> m̄(L, N), N) ≈ -L / N^2
        end
    end
end

TT.@testset "Categories from a float type ($FT)" for FT in (Float64, Float32)
    toml_dict = CP.create_toml_dict(FT)
    terminal_velocity = CMP.SB2006VelType(toml_dict)
    TT.@test CMP.ParticleCategory(CMP.CloudLiquid, FT) === CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    TT.@test CMP.ParticleCategory(CMP.Rain, FT; terminal_velocity) ===
             CMP.ParticleCategory(CMP.Rain, toml_dict; terminal_velocity)
end

TT.@testset "Quantiles of the exponential distribution" begin
    D_mean = 2.0
    for Y in (0.1, 0.25, 0.5, 0.75, 0.9)
        D = SD.exponential_quantile(D_mean, Y)
        TT.@test 1 - exp(-D / D_mean) ≈ Y rtol = 1e-10
    end
    TT.@test isnan(SD.exponential_quantile(D_mean, -0.1))  # Y < 0
    TT.@test isnan(SD.exponential_quantile(D_mean, 1.1))   # Y > 1
    TT.@test isnan(SD.exponential_quantile(-1, 0.5))       # D_mean < 0
end

TT.@testset "Size distributions" begin
    test_size_distributions(Float64)
    test_size_distributions(Float32)
    test_mixed_precision(Float64, Float32)
    test_mixed_precision(Float32, Float64)
end
nothing
