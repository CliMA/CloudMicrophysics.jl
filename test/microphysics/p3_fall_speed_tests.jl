using Test: @testset, @test, @inferred
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import ClimaParams as CP

# Ice whose mass-weighted mean size is `D_m` [m], by bisection on the mean particle mass
function ice_at_D_m(category, rule, F_rim, ρ_rim, D_m)
    function ice(logm̄)
        (L, N) = (1, exp(-logm̄))
        return SD.SizeDistribution(category, (; L, N, L_rim = F_rim * L, B_rim = F_rim * L / ρ_rim), rule)
    end
    lo, hi = log(1e-13), log(1e-2)
    for _ in 1:60
        mid = (lo + hi) / 2
        P3.D_m(ice(mid)) < D_m ? (lo = mid) : (hi = mid)
    end
    return ice((lo + hi) / 2)
end

function test_p3_fall_speeds(FT)
    toml = CP.create_toml_dict(FT)
    params = CMP.ParametersP3(toml)
    chen = CMP.Chen2022VelType(toml)
    mh = CMP.MitchellHeymsfield2005VelType(toml)
    law(terminal_velocity) = CMP.IceParticleLaw(params; terminal_velocity)
    v(vel, F_rim, ρₐ = FT(1.135)) =
        P3.ice_particle_terminal_velocity(P3.size_regimes(P3.IceParticle(law(vel), FT(F_rim), FT(400))), ρₐ)

    @testset "Limits of the Mitchell and Heymsfield (2005) velocity" begin
        @test (@inferred v(mh, 0)(FT(1e-3))) isa FT
        @test iszero(v(mh, 0)(FT(0)))
        # For small X, Re = X / (δ₀² C₀), which is 72 / (3 δ₀² C₀) = 1.18 times the Stokes velocity
        (; η_air, grav, δ₀, C₀) = mh
        for D in FT.((0.3e-6, 1e-6, 3e-6))
            v_stokes = params.ρ_i * grav * D^2 / (18 * η_air)
            @test v(mh, 0)(D) / v_stokes ≈ 72 / (3 * δ₀^2 * C₀) rtol = 0.01
        end
    end

    @testset "Single particles against Locatelli and Hobbs (1974)" begin
        # Rime fraction, relation V = a D^b (m/s, mm) of their Table 1, size range [mm], and bounds of the ratio
        for (F_rim, a, b, d0, d1, lo, hi) in (
            (0.0, 0.69, 0.41, 0.2, 3.0, 0.90, 1.85),   # unrimed aggregates of plates and columns
            (0.0, 0.80, 0.16, 2.0, 10.0, 0.95, 1.55),  # unrimed aggregates of dendrites
            (0.0, 0.82, 0.12, 0.5, 4.0, 0.75, 1.60),   # unrimed aggregates of side planes
            (0.5, 0.79, 0.27, 2.0, 12.0, 0.85, 1.90),  # aggregates of densely rimed dendrites
            (0.8, 1.30, 0.66, 0.5, 3.0, 0.70, 1.40),   # lump graupel, 100 to 200 kg/m³
            (0.8, 1.50, 0.37, 0.6, 1.0, 0.80, 1.20),   # lump graupel, 200 to 450 kg/m³
        )
            @test all(D -> lo < v(mh, F_rim)(D / 1000) / (a * D^b) < hi, range(FT(d0), FT(d1), 50))
        end
    end

    @testset "The two ice velocities agree" begin
        for F_rim in (0, 0.5, 0.95), ρₐ in FT.((0.4, 0.7, 1.1)), D in FT.((5e-5, 1e-4, 2e-4, 5e-4, 1e-3, 3e-3, 1e-2))
            @test 0.7 < v(chen, F_rim, ρₐ)(D) / v(mh, F_rim, ρₐ)(D) < 1.3
        end
    end

    @testset "Mean fall speeds and parameters" begin
        @test occursin("η_air = $(mh.η_air)", sprint(show, MIME("text/plain"), mh))
        mp = CMP.Microphysics2MParams(toml; with_ice = true, terminal_velocity = mh)
        @test mp.ice.particle.terminal_velocity === mh
        (; integration) = mp
        moments = (; L = FT(1e-4), N = FT(1e4), L_rim = FT(2e-5), B_rim = FT(2e-5 / 500))
        ice = SD.SizeDistribution(mp.ice, moments, integration)
        (; v_n, v_m) = @inferred P3.ice_terminal_velocities(ice, FT(1), integration)
        @test 0 < v_n < v_m < 3
        # the raindrops have the rain law of `terminal_velocity`, which the collisions with ice also use
        override_file = Dict("Chen2022_table_B1_ai" => Dict("value" => toml["Chen2022_table_B1_ai"] ./ 2))
        slow_rain = CMP.Chen2022VelType(CP.create_toml_dict(FT; override_file))
        for with_ice in (false, true)
            (; rain) = CMP.Microphysics2MParams(toml; with_ice, terminal_velocity = slow_rain)
            @test rain.particle.terminal_velocity === slow_rain.rain !== chen.rain
        end
    end
end

function test_p3_mean_fall_speeds_mm2015()
    toml = CP.create_toml_dict(Float64)
    # their coefficient of the mass law
    params = CMP.ParametersP3(toml; mass = CMP.MassPowerLaw(toml; α_va = 0.018538))
    quad = P3.GaussLegendre(Float64, 16)
    ρ = 60000 / (287.05 * 253.15)
    @testset "Mean fall speeds against Morrison and Milbrandt (2015)" for vel in
                                                                          (
        CMP.MitchellHeymsfield2005VelType(toml),
        CMP.Chen2022VelType(toml),
    )
        category = CMP.ParticleCategory(params; terminal_velocity = vel)
        v_m(F_rim, ρ_rim, D_m) =
            P3.ice_terminal_velocities(ice_at_D_m(category, quad, F_rim, ρ_rim, D_m), ρ, quad).v_m
        # The ranges of their p. 294 at 600 hPa and -20 °C, with a margin of 20 percent
        @test all(D -> 0.8 * 1.5 < v_m(0.2, 400.0, D) < 1.2 * 2, (2e-3, 3.5e-3, 5e-3, 7e-3))  # rimed snow
        @test all(F -> all(D -> 0.8 * 1.5 < v_m(F, 400.0, D) < 1.2 * 3, (2e-3, 5e-3, 7e-3)), (0.5, 0.7))  # graupel
        @test all(D -> v_m(0.99, 900.0, D) > 0.8 * 8, (5e-3, 7e-3))  # hail
        @test all(D -> issorted([v_m(F, 400.0, D) for F in (0.0, 0.2, 0.5, 0.7, 0.99)]), (2e-3, 5e-3))
    end
end

@testset "P3 fall speeds" begin
    foreach(test_p3_fall_speeds, (Float64, Float32))
    test_p3_mean_fall_speeds_mm2015()
end
nothing
