import Test as TT
import ClimaParams as CP
import ForwardDiff as FD

import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.Utilities as UT

# The P3 ice as a `ParticleCategory` against `P3State`
function test_p3_category(::Type{FT}) where {FT}
    toml_dict = CP.create_toml_dict(FT)
    params = CMP.ParametersP3(toml_dict)
    vel = CMP.Chen2022VelType(toml_dict)
    ice = CMP.ParticleCategory(params; terminal_velocity = vel)
    rule = P3.GaussLegendre(FT, 12)
    solver = P3.SlopeSolve()
    moments(L, N, F_rim, ρ_rim) = (; L, N, L_rim = F_rim * L, B_rim = F_rim * L / ρ_rim)
    state((; L, N, L_rim, B_rim)) = P3.P3State(params, rule, L, N, L_rim, B_rim)
    # rime densities and mean masses within and outside their limits
    cases = [
        moments(L, L / m̄, F_rim, ρ_rim) for L in FT[1e-7, 1e-3], m̄ in FT[1e-16, 1e-12, 1e-9, 1e-6, 1e-3],
        F_rim in FT[0, 0.5, 0.95, 1], ρ_rim in FT[20, 400, 1200]
    ]

    TT.@testset "parameters of the ice category ($FT)" begin
        TT.@test eltype(ice) == FT && isbits(ice)
        TT.@test ice.limits.m_min == P3.ice_mean_particle_mass_min(params)
        TT.@test ice.limits.m_max == P3.ice_mean_particle_mass_max(params)
        TT.@test (ice.particle.ρ_rim_min, ice.particle.ρ_i) == P3.rime_density_bounds(params)
        TT.@test ice.shape.μ_law == params.slope
    end

    TT.@testset "size distribution of the ice ($FT)" begin
        for state_moments in cases
            (d, s) = (SD.SizeDistribution(ice, state_moments), state(state_moments))
            particles = P3.P3Particles(d.particle)
            N̂′ = SD.normalized_distribution(d, solver)
            λ = SD.slope(d, N̂′)
            for name in (:F_rim, :ρ_rim, :ρ_g, :D_th, :D_gr, :D_cr)
                TT.@test getproperty(particles, name) === getproperty(s.particles, name)
            end
            TT.@test d.particle.law.D_th === s.particles.D_th
            TT.@test d.Ñ ≈ s.dist.ρn rtol = 16eps(FT)
            TT.@test log(λ) ≈ s.dist.logλ rtol = 64eps(FT)
            TT.@test N̂′.μ ≈ s.dist.μ atol = 1000eps(FT)
            # ice is at most as dense as solid ice
            TT.@test N̂′.λ̂ <= cbrt((N̂′.μ + 1) * (N̂′.μ + 2) * (N̂′.μ + 3)) * (1 + 64eps(FT))
            # the mean mass of the distribution is that of the category
            TT.@test exp(P3.logLdivN(particles, log(λ), d.shape.μ_law)) ≈ d.m̄ rtol = 1000eps(FT)
            (N′, N′_ref) = (SD.size_distribution(d, N̂′), SD.size_distribution(s.dist))
            for D in FT[0.5, 1, 3] ./ λ
                TT.@test N′(D) ≈ N′_ref(D) rtol = 1000eps(FT)
                TT.@test SD.particle_mass(d.particle, D) == P3.ice_mass(s.particles, D)
            end
            TT.@test SD.mean_diameter_power(d, 1, N̂′) ≈ (s.dist.μ + 1) / exp(s.dist.logλ) rtol = 1000eps(FT)
        end
    end

    TT.@testset "limits of the ice ($FT)" begin
        state_moments = moments(FT(1e-4), FT(1e4), FT(0.5), FT(400))
        for N in FT[0, 1e4]
            d = SD.SizeDistribution(ice, (; map(zero, state_moments)..., N))
            TT.@test UT.is_absent(d)
            N̂′ = SD.normalized_distribution(d, solver)
            TT.@test all(iszero, SD.size_distribution(d, N̂′).(FT[1e-5, 1e-3]))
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
        d = TT.@inferred SD.SizeDistribution(ice, state_moments)
        N̂′ = TT.@inferred SD.normalized_distribution(d, solver)
        TT.@test (TT.@inferred SD.slope(d, N̂′)) isa FT
        for name in keys(state_moments)
            f(x) = SD.SizeDistribution(ice, (; state_moments..., name => x))
            x = getproperty(state_moments, name)
            solved(d) = SD.normalized_distribution(d, solver)
            TT.@test isfinite(FD.derivative(x -> SD.size_distribution(f(x), solved(f(x)))(FT(1e-3)), x))
            # the slope is constant under differentiation, as in `P3State`
            TT.@test abs(FD.derivative(x -> log(SD.slope(f(x), solved(f(x)))), x) * x) < 64eps(FT)
        end
        # a state in the other float type gives the distribution of the wider type
        d_other = TT.@inferred SD.SizeDistribution(ice, map(FT == Float64 ? Float32 : Float64, state_moments))
        TT.@test d_other.m̄ isa Float64
        TT.@test d_other.m̄ ≈ d.m̄ rtol = 4eps(Float32)
        TT.@test d_other.particle.ρ_rim ≈ d.particle.ρ_rim rtol = 4eps(Float32)
    end
end

TT.@testset "P3 ice as a particle category" begin
    test_p3_category(Float64)
    test_p3_category(Float32)
end
nothing
