import Test as TT
import ClimaParams as CP
import ForwardDiff as FD
import SpecialFunctions as SF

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
    moments(L, N, F_rim, ρ_rim) = (; L, N, L_rim = F_rim * L, B_rim = F_rim * L / ρ_rim)
    state((; L, N, L_rim, B_rim)) = P3.P3State(params, rule, L, N, L_rim, B_rim)
    function normalized(d, (; dist))
        (; μ, logλ) = dist
        return SD.NormalizedDistribution(μ, 1, exp(logλ) * SD.equivalent_diameter(d), 1 / SF.gamma(μ + 1))
    end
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
        for m in cases
            (d, s) = (SD.SizeDistribution(ice, m), state(m))
            TT.@test d.particle.F_rim === s.particles.F_rim
            TT.@test d.particle.ρ_rim === s.particles.ρ_rim
            TT.@test d.particle.law.D_th === s.particles.D_th
            TT.@test d.Ñ ≈ s.dist.ρn rtol = 16eps(FT)
            TT.@test SD.equivalent_diameter(ice.particle, d.m̄) == SD.equivalent_diameter(d)
            # with `λ̂` and `μ` of `P3State`, the common form is the size distribution of P3
            N̂′ = normalized(d, s)
            TT.@test SD.slope(d, N̂′) ≈ exp(s.dist.logλ) rtol = 16eps(FT)
            # ice is at most as dense as solid ice
            TT.@test N̂′.λ̂ <= cbrt((N̂′.μ + 1) * (N̂′.μ + 2) * (N̂′.μ + 3)) * (1 + 1000eps(FT))
            (N′, N′_ref) = (SD.size_distribution(d, N̂′), SD.size_distribution(s.dist))
            for D in FT[0.5, 1, 3] ./ exp(s.dist.logλ)
                TT.@test N′(D) ≈ N′_ref(D) rtol = 1000eps(FT)
            end
            TT.@test SD.moment(N̂′, 1) * SD.equivalent_diameter(d) ≈ (s.dist.μ + 1) / exp(s.dist.logλ) rtol = 1000eps(FT)
        end
    end

    TT.@testset "limits of the ice ($FT)" begin
        m = moments(FT(1e-4), FT(1e4), FT(0.5), FT(400))
        for N in FT[0, 1e4]
            d = SD.SizeDistribution(ice, (; map(zero, m)..., N))
            TT.@test UT.is_absent(d)
            N̂′ = SD.NormalizedDistribution(FT(0), 1, FT(1), FT(1))
            TT.@test all(iszero, SD.size_distribution(d, N̂′).(FT[1e-5, 1e-3]))
        end
        # mass without number has particles of the largest mean mass
        d = SD.SizeDistribution(ice, (; m..., N = FT(0)))
        TT.@test !UT.is_absent(d) && d.m̄ == ice.limits.m_max && iszero(SD.number_ratio(d))
        # rounding below zero counts as zero
        d = SD.SizeDistribution(ice, (; m..., L_rim = -eps(FT), B_rim = -eps(FT)))
        TT.@test iszero(d.particle.F_rim)
    end

    TT.@testset "inference and derivatives of the ice ($FT)" begin
        m = moments(FT(1e-4), FT(1e4), FT(0.5), FT(400))
        d = TT.@inferred SD.SizeDistribution(ice, m)
        TT.@test (TT.@inferred SD.equivalent_diameter(d)) isa FT
        for name in keys(m),
            f in (d -> SD.equivalent_diameter(d), d -> d.Ñ, d -> d.particle.F_rim, d -> d.particle.ρ_rim)

            derivative = FD.derivative(x -> f(SD.SizeDistribution(ice, (; m..., name => x))), getproperty(m, name))
            TT.@test isfinite(derivative)
        end
        # a state in the other float type gives the distribution of the wider type
        d_other = TT.@inferred SD.SizeDistribution(ice, map(FT == Float64 ? Float32 : Float64, m))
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
