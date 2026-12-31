import Test as TT
import ClimaParams as CP
import ForwardDiff as FD

import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Utilities as UT

# The P3 ice as a `ParticleCategory`
function test_p3_category(::Type{FT}) where {FT}
    toml_dict = CP.create_toml_dict(FT)
    params = CMP.ParametersP3(toml_dict)
    vel = CMP.Chen2022VelType(toml_dict)
    ice = CMP.ParticleCategory(params; terminal_velocity = vel)
    rule = P3.GaussLegendre(FT, 12)
    moments(L, N, F_rim, ρ_rim) = (; L, N, L_rim = F_rim * L, B_rim = F_rim * L / ρ_rim)
    # rime densities and mean masses within and outside their limits
    cases = [
        moments(L, L / m̄, F_rim, ρ_rim) for L in FT[1e-7, 1e-3], m̄ in FT[1e-16, 1e-12, 1e-9, 1e-6, 1e-3],
        F_rim in FT[0, 0.5, 0.95, 1], ρ_rim in FT[20, 400, 1200]
    ]

    TT.@testset "parameters of the ice category ($FT)" begin
        TT.@test eltype(ice) == FT && isbits(ice)
        # the smallest mean mass is that of a newly nucleated crystal
        TT.@test ice.limits.m_min ≈ params.ρ_i * FT(π) / 6 * params.D_nuc^3
        TT.@test ice.limits.m_max == params.m_max
        TT.@test P3.rime_density_bounds(ice.particle) == (params.ρ_rim_local(1), params.ρ_i)
        TT.@test ice.shape.μ_law == params.slope
    end

    TT.@testset "size distribution of the ice ($FT)" begin
        for state_moments in cases
            d = SD.SizeDistribution(ice, state_moments, rule)
            regimes = P3.size_regimes(d.particle)
            N̂′ = SD.normalized_distribution(d)
            λ = SD.slope(d)
            # ice is at most as dense as solid ice
            TT.@test N̂′.λ̂ <= cbrt((N̂′.μ + 1) * (N̂′.μ + 2) * (N̂′.μ + 3)) * (1 + 64eps(FT))
            # the exponent `μ` follows the law of the category, and ice of the solved slope has the mean mass `m̄`
            TT.@test N̂′.μ ≈ P3.get_μ(ice.shape.μ_law, log(λ)) atol = 1000eps(FT)
            TT.@test exp(P3.logLdivN(regimes, log(λ), ice.shape.μ_law)) ≈ d.m̄ rtol = 1000eps(FT)
            for D in FT[0.5, 1, 3] ./ λ
                TT.@test SD.particle_mass(d.particle, D) == P3.ice_mass(regimes, D)
            end
            TT.@test SD.mean_diameter_power(d, 1) ≈ (N̂′.μ + 1) / λ rtol = 1000eps(FT)
        end
    end

    TT.@testset "limits of the ice ($FT)" begin
        state_moments = moments(FT(1e-4), FT(1e4), FT(0.5), FT(400))
        for N in FT[0, 1e4]
            d = SD.SizeDistribution(ice, (; map(zero, state_moments)..., N), rule)
            TT.@test UT.is_absent(d)
            TT.@test all(iszero, SD.size_distribution(d).(FT[1e-5, 1e-3]))
        end
        # mass without number has particles of the largest mean mass
        d = SD.SizeDistribution(ice, (; state_moments..., N = FT(0)))
        TT.@test !UT.is_absent(d) && d.m̄ == ice.limits.m_max && iszero(SD.number_ratio(d))
        # rounding below zero counts as zero
        d = SD.SizeDistribution(ice, (; state_moments..., L_rim = -eps(FT), B_rim = -eps(FT)))
        TT.@test iszero(d.particle.F_rim)
    end

    TT.@testset "inference and derivatives of the ice ($FT)" begin
        state_moments = moments(FT(1e-4), FT(1e4), FT(0.5), FT(400))
        d = TT.@inferred SD.SizeDistribution(ice, state_moments, rule)
        TT.@test (TT.@inferred SD.slope(d)) isa FT
        TT.@test (TT.@inferred SD.diameter_bounds(d, FT(0.1))) isa NTuple{2, FT}
        for name in keys(state_moments)
            f(x) = SD.SizeDistribution(ice, (; state_moments..., name => x), rule)
            x = getproperty(state_moments, name)
            TT.@test isfinite(FD.derivative(x -> SD.size_distribution(f(x))(FT(1e-3)), x))
            # the slope is constant under differentiation
            TT.@test abs(FD.derivative(x -> log(SD.slope(f(x))), x) * x) < 64eps(FT)
        end
        # the moments in diameter, and the error for a distribution that was built without a quadrature rule
        (; μ) = SD.normalized_distribution(d)
        for (k, ratio) in ((0, 1), (1, μ + 1), (3, (μ + 1) * (μ + 2) * (μ + 3)))
            TT.@test SD.diameter_moment(d, k) ≈ d.Ñ * ratio / SD.slope(d)^k rtol = 1000eps(FT)
        end
        for f in
            (SD.normalized_distribution, SD.slope, d -> SD.diameter_moment(d, 1), d -> SD.diameter_bounds(d, FT(0.1)))
            TT.@test_throws ArgumentError f(SD.SizeDistribution(ice, state_moments))
        end
        # a state in the other float type gives the distribution of the wider type
        d_other = TT.@inferred SD.SizeDistribution(ice, map(FT == Float64 ? Float32 : Float64, state_moments))
        TT.@test d_other.m̄ isa Float64
        TT.@test d_other.m̄ ≈ d.m̄ rtol = 4eps(Float32)
        TT.@test d_other.particle.ρ_rim ≈ d.particle.ρ_rim rtol = 4eps(Float32)
        # the solve for the slope is inferred, also if only the rime has another float type
        OT = FT == Float64 ? Float32 : Float64
        for other_moments in (map(OT, state_moments), (; state_moments..., L_rim = OT(state_moments.L_rim)))
            d_mixed = TT.@inferred SD.SizeDistribution(ice, other_moments, rule)
            TT.@test SD.slope(d_mixed) ≈ SD.slope(d) rtol = 1000eps(Float32)
        end
    end
end

TT.@testset "P3 ice as a particle category" begin
    test_p3_category(Float64)
    test_p3_category(Float32)
end
nothing
