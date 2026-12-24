import Test as TT
import ClimaParams as CP
import ForwardDiff as FD
import QuadGK as QGK

import CloudMicrophysics.DistributionTools as DT
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Utilities as UT

# The categories against the size distributions of `Microphysics2M`
function test_size_distributions(::Type{FT}) where {FT}
    toml_dict = CP.create_toml_dict(FT)
    sb = CMP.SB2006(toml_dict)
    (; pdf_c, pdf_r) = sb
    cloud = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain = CMP.ParticleCategory(CMP.Rain, toml_dict)
    ρₐ = FT(1.2)
    k_m = FT(π) / 6 * pdf_r.ρw
    # contents and numbers within and outside the limits of the mean mass
    cases = (
        (cloud, pdf_c, FT[1e-8, 1e-5, 1e-3], FT[1e2, 1e6, 1e8, 1e12]),
        (rain, pdf_r, FT[1e-6, 1e-4, 1e-2], FT[1e-2, 1e1, 1e3, 1e5, 1e8]),
    )

    TT.@testset "parameters of the categories ($FT)" begin
        TT.@test eltype(cloud) == eltype(rain) == FT
        TT.@test isbits(cloud) && isbits(rain)
        TT.@test (cloud.limits.x_min, cloud.limits.x_max) == (pdf_c.xc_min, pdf_c.xc_max)
        TT.@test (rain.limits.x_min, rain.limits.x_max) == (pdf_r.xr_min, pdf_r.xr_max)
        TT.@test cloud.particle.ρ == pdf_c.ρw && rain.particle.ρ == pdf_r.ρw
        # a generalized gamma shape with the exponents of the exponential one gives the same distribution
        gamma_rain =
            CMP.ParticleCategory(rain.particle, CMP.GeneralizedGammaShape(; μ = FT(0), γ = FT(1)), rain.limits)
        (d, d_gamma) = map(c -> SD.SizeDistribution(c, (; L = ρₐ * FT(1e-4), N = FT(1e3))), (rain, gamma_rain))
        TT.@test SD.slope(d) ≈ SD.slope(d_gamma) rtol = 32eps(FT)
        TT.@test SD.size_distribution(d)(FT(1e-3)) ≈ SD.size_distribution(d_gamma)(FT(1e-3)) rtol = 1000eps(FT)
    end

    TT.@testset "size distributions ($FT)" begin
        for (category, pdf, qs, Ns) in cases, q in qs, N in Ns
            d = SD.SizeDistribution(category, (; L = ρₐ * q, N))
            N̄ = CM2.bounded_number(pdf, q, ρₐ, N)
            TT.@test d.N̄ ≈ N̄ rtol = 16eps(FT)
            TT.@test d.x̄ ≈ ρₐ * q / N̄ rtol = 16eps(FT)
            TT.@test SD.number_ratio(d) ≈ N / N̄ rtol = 16eps(FT)
            # n(D) around the diameter of a drop of the mean mass
            (n, n_ref) = (SD.size_distribution(d), DT.size_distribution(pdf, q, ρₐ, N))
            Dₓ = SD.equivalent_diameter(d)
            TT.@test k_m * Dₓ^3 ≈ d.x̄ rtol = 16eps(FT)
            φ = SD.normalized_distribution(d)
            for D in Dₓ .* FT[0.3, 1, 1.5]
                TT.@test n(D) ≈ n_ref(D) rtol = 1000eps(FT)
                TT.@test n(D) ≈ d.N̄ / Dₓ * φ(D / Dₓ) rtol = 100eps(FT)
            end
        end
    end

    TT.@testset "normalized distributions ($FT)" begin
        TT.@test cloud.shape.Λ ≈ cbrt(FT(2)) && rain.shape.Λ ≈ cbrt(FT(6))
        for category in (cloud, rain)
            φ = SD.normalized_distribution(SD.SizeDistribution(category, (; L = FT(1e-4), N = FT(1e4))))
            # the fractions of the number and of the mass are one
            TT.@test QGK.quadgk(φ, FT(0), FT(1), FT(30))[1] ≈ 1 rtol = 1e-5
            TT.@test SD.moment(φ, 0) == 1
            TT.@test SD.moment(φ, 3) ≈ 1 rtol = 64eps(FT)
            # the shape stores the moments
            TT.@test all(k -> isapprox(category.shape.moment_ratios[k + 1], SD.moment(φ, k); rtol = 100eps(FT)), 0:9)
            for k in 1:6
                TT.@test SD.moment(φ, k) ≈ QGK.quadgk(δ -> δ^k * φ(δ), FT(0), FT(1), FT(30))[1] rtol = 1e-5
            end
        end
    end

    TT.@testset "absent particles ($FT)" begin
        for category in (cloud, rain), N in FT[0, 1e8]
            d = SD.SizeDistribution(category, (; L = FT(0), N))
            TT.@test UT.is_absent(d)
            TT.@test all(isfinite, (d.N̄, d.x̄, SD.slope(d)))
            TT.@test all(iszero, SD.size_distribution(d).(FT[0, 0.1, Inf]))
        end
        # the limit applies to the mass per volume of air
        ϵ = UT.ϵ_numerics(FT)
        TT.@test UT.is_absent(SD.SizeDistribution(rain, (; L = prevfloat(ϵ), N = FT(1))))
        TT.@test !UT.is_absent(SD.SizeDistribution(rain, (; L = ϵ, N = FT(1))))
        # mass without number has particles of the largest mean mass
        d = SD.SizeDistribution(rain, (; L = ρₐ * FT(1e-4), N = FT(0)))
        TT.@test !UT.is_absent(d) && d.x̄ == rain.limits.x_max && iszero(SD.number_ratio(d))
    end

    TT.@testset "inference and derivatives ($FT)" begin
        for (category, N) in ((cloud, FT(1e8)), (rain, FT(1e4)))
            L = FT(1e-4)
            d = TT.@inferred SD.SizeDistribution(category, (; L, N))
            TT.@test (TT.@inferred SD.slope(d)) isa FT
            TT.@test (TT.@inferred SD.normalized_distribution(d)) isa SD.NormalizedDistribution
            # within the limits of the mean mass, Dₓ ∝ (L / N)^(1/3)
            log_Dₓ(L, N) = log(SD.equivalent_diameter(SD.SizeDistribution(category, (; L, N))))
            TT.@test L * FD.derivative(L -> log_Dₓ(L, N), L) ≈ 1 // 3 rtol = 1e-4
            TT.@test N * FD.derivative(N -> log_Dₓ(L, N), N) ≈ -1 // 3 rtol = 1e-4
            TT.@test isfinite(FD.derivative(L -> log_Dₓ(L, N), FT(0)))
            TT.@test isfinite(FD.derivative(N -> log_Dₓ(L, N), FT(0)))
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
                TT.@test d.x̄ isa Float64
                TT.@test !UT.is_absent(d) && d.N̄ * d.x̄ ≈ L
                TT.@test (TT.@inferred SD.size_distribution(d))(FT(1e-4)) isa Float64
            end
            L = FT(1e-4)
            x̄(L, N) = SD.SizeDistribution(category, (; L, N)).x̄
            TT.@test FD.derivative(L -> x̄(L, N), L) ≈ 1 / N
            TT.@test FD.derivative(N -> x̄(L, N), N) ≈ -L / N^2
        end
    end
end

TT.@testset "Size distributions" begin
    test_size_distributions(Float64)
    test_size_distributions(Float32)
    test_mixed_precision(Float64, Float32)
    test_mixed_precision(Float32, Float64)
end
nothing
