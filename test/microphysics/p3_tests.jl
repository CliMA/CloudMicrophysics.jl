using Test: @testset, @test, @test_throws, @test_broken, @inferred
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Common as CO
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Utilities as UT
import ClimaParams as CP
import SpecialFunctions as SF
import QuadGK as QGK
import ForwardDiff as FD

# The rule of the ice integrals in these tests
quadrature(FT, order = 12) = P3.GaussLegendre(FT, order)

ice_category(params) =
    CMP.ParticleCategory(params; terminal_velocity = CMP.Chen2022VelType(typeof(params.ρ_i)))

# Size distribution of P3 ice from its moments, and from the rime mass fraction and the rime density
ice_distribution(params, L, N, L_rim, B_rim; rule = quadrature(typeof(params.ρ_i))) =
    SD.SizeDistribution(ice_category(params), (; L, N, L_rim, B_rim), rule)
rimed_ice(params, L, N, F_rim, ρ_rim; kwargs...) =
    ice_distribution(params, L, N, F_rim * L, F_rim * L / ρ_rim; kwargs...)

regimes_of(ice) = P3.size_regimes(ice.particle)
rimed_regimes(params, F_rim, ρ_rim) = P3.size_regimes(P3.IceParticle(CMP.IceParticleLaw(params), F_rim, ρ_rim))
log_slope(ice) = log(SD.slope(ice))

# Number- and mass-weighted means of `f(D)` over the size distribution `ice` on `bnds`,
# by adaptive quadrature
function adaptive_weighted_means(f, ice, bnds)
    N′ = SD.size_distribution(ice)
    regimes = regimes_of(ice)
    m(D) = P3.ice_mass(regimes, D)
    ∫(g) = QGK.quadgk(g, bnds...)[1]
    return (∫(D -> N′(D) * f(D)) / ∫(N′), ∫(D -> N′(D) * m(D) * f(D)) / ∫(D -> N′(D) * m(D)))
end

function test_p3_particles(FT)
    @testset "Size regimes from the rime mass fraction and the rime density" begin
        params = CMP.ParametersP3(FT)
        ρ_rim = FT(400)
        # Unrimed ice has no graupel regime
        unrimed = rimed_regimes(params, FT(0), ρ_rim)
        @test P3.isunrimed(unrimed.particle)
        @test isfinite(unrimed.D_th) && unrimed.D_gr == unrimed.D_cr == Inf
        rimed = rimed_regimes(params, FT(0.5), ρ_rim)
        @test !P3.isunrimed(rimed.particle) && isbits(rimed)
        @test rimed.D_th < rimed.D_gr < rimed.D_cr
        # The distribution has the same particle and size regimes from its rime moments
        regimes = regimes_of(rimed_ice(params, FT(0.22), FT(1e6), FT(0.5), ρ_rim))
        @test all(f -> getfield(regimes, f) ≈ getfield(rimed, f), (:ρ_g, :D_th, :D_gr, :D_cr))
        @test all(f -> getfield(regimes.particle, f) ≈ getfield(rimed.particle, f), (:F_rim, :ρ_rim))
    end
end

function test_ice_distribution(FT)
    @testset "The rime pair moves to the admissible densities" begin
        params = CMP.ParametersP3(FT)
        ρ_min, ρ_max = params.ρ_rim_local(one(FT)), params.ρ_i
        L_ice, N_ice = FT(1e-3), FT(1e5)
        # (L_rim, B_rim): admissible, too dense, too soft, mass without volume,
        # negative volume, volume without mass, negative mass, no rime
        rime_pairs = (
            (FT(3e-4), FT(1e-6)), (FT(3e-4), FT(1e-8)), (FT(3e-4), FT(1e-5)), (FT(3e-4), FT(0)),
            (FT(3e-4), FT(-1e-6)), (FT(0), FT(1e-6)), (FT(-3e-4), FT(1e-6)), (FT(0), FT(0)),
        )
        for (L_rim, B_rim) in rime_pairs
            ice = ice_distribution(params, L_ice, N_ice, L_rim, B_rim)
            if L_rim > 0
                # The rime mass is kept, and the volume moves to the nearest admissible value
                @test ice.particle.F_rim ≈ L_rim / L_ice
                @test ice.particle.ρ_rim ≈ (B_rim > 0 ? clamp(L_rim / B_rim, ρ_min, ρ_max) : ρ_max)
            else
                @test ice.particle.F_rim == 0 && ice.particle.ρ_rim == 0
            end
            f_q(q) = ice_distribution(params, L_ice, N_ice, q, B_rim).particle.ρ_rim
            f_b(b) = ice_distribution(params, L_ice, N_ice, L_rim, b).particle.ρ_rim
            @test isfinite(FD.derivative(f_q, L_rim))
            @test isfinite(FD.derivative(f_b, B_rim))
        end

        # Negative ice mass and number are clamped to zero
        ice = ice_distribution(params, -L_ice, -N_ice, FT(0), FT(0))
        @test ice.L == 0 && ice.N == 0
    end

    @testset "the distribution bounds the mean ice mass and has a consistent slope" begin
        params = CMP.ParametersP3(FT)
        quad = P3.GaussLegendre(FT, 64)
        (; m_min, m_max) = ice_category(params).limits
        L_ice = FT(1e-4)
        # (N_ice, bounded N_ice): too few particles, too many particles, within bounds
        cases = ((FT(1e-2), L_ice / m_max), (FT(1e14), L_ice / m_min), (FT(1e5), FT(1e5)))
        for (N_ice, N_bounded) in cases, (L_rim, B_rim) in ((FT(0), FT(0)), (FT(5e-5), FT(1e-7)))
            ice = ice_distribution(params, L_ice, N_ice, L_rim, B_rim; rule = quad)
            @test ice.N == N_ice
            @test ice.Ñ ≈ N_bounded rtol = 4 * eps(FT)
            # The size distribution integrates back to the bounded moments
            N′ = SD.size_distribution(ice)
            regimes = regimes_of(ice)
            N = P3.integrate(N′, P3.integral_bounds(regimes, ice; p = 1e-6), quad)
            bnds_L = P3.integral_bounds(regimes, ice; p = 1e-6, moment_order = 2)
            L = P3.integrate(D -> N′(D) * P3.ice_mass(regimes, D), bnds_L, quad)
            rtol = FT === Float64 ? 1e-5 : 1e-3
            @test N ≈ ice.Ñ rtol = rtol
            @test L ≈ L_ice rtol = rtol
        end
        # Ice mass without ice number has the largest mean mass, as for liquid
        @test ice_distribution(params, L_ice, FT(0), FT(0), FT(0)).m̄ == m_max
        @test isbits(ice_distribution(params, L_ice, FT(1e5), FT(0), FT(0)))
        # Without ice mass, the distribution is zero
        @test iszero(SD.size_distribution(ice_distribution(params, FT(0), FT(1e5), FT(0), FT(0)))(FT(1e-4)))
    end

    @testset "admissibility of the ice moments and the rime density bounds" begin
        params = CMP.ParametersP3(FT)
        category = ice_category(params)
        (; m_min, m_max) = category.limits
        @test m_max == params.m_max
        L_ice = FT(1e-4)
        @test P3.ice_moments_are_admissible(category, L_ice, FT(1e5))
        @test P3.ice_moments_are_admissible(category, L_ice, L_ice / m_max)
        @test P3.ice_moments_are_admissible(category, L_ice, L_ice / m_min)
        @test !P3.ice_moments_are_admissible(category, L_ice, L_ice / m_max / 2)
        @test !P3.ice_moments_are_admissible(category, L_ice, 2 * L_ice / m_min)
        @test !P3.ice_moments_are_admissible(category, FT(0), FT(1e5))
        @test !P3.ice_moments_are_admissible(category, L_ice, FT(0))
        # Admissible moments are the moments the distribution leaves unchanged
        for N_ice in (FT(1e-2), FT(1e5), FT(1e14))
            ice = ice_distribution(params, L_ice, N_ice, FT(0), FT(0))
            @test P3.ice_moments_are_admissible(category, L_ice, N_ice) == isapprox(ice.Ñ, N_ice)
        end
        (ρ_rim_min, ρ_rim_max) = P3.rime_density_bounds(CMP.IceParticleLaw(params))
        @test ρ_rim_min == params.ρ_rim_local(1)
        @test ρ_rim_max == params.ρ_i
        # The construction moves the rime density into the bounds
        for B_rim in (FT(1e-9), FT(1e-6), FT(1e-3))
            ice = ice_distribution(params, L_ice, FT(1e5), FT(5e-5), B_rim)
            @test ρ_rim_min * (1 - 4eps(FT)) <= ice.particle.ρ_rim <= ρ_rim_max * (1 + 4eps(FT))
        end
    end
end

function test_velocities_from_nonphysical_prognostic(FT)
    @testset "Mean fall speeds from nonphysical prognostic input" begin
        params = CMP.ParametersP3(FT)
        # (L_ice, N_ice, L_rim, B_rim) with negative moments,
        # a rime mass above the ice mass, and a rime density above solid ice
        nonphysical = (
            (FT(1e-3), FT(1e5), FT(-3e-4), FT(1e-6)),
            (FT(-1e-3), FT(1e5), FT(3e-4), FT(1e-6)),
            (FT(1e-3), FT(-2e4), FT(3e-4), FT(1e-6)),
            (FT(1e-10), FT(1e5), FT(1e-2), FT(1e-6)),
            (FT(1e-3), FT(1e5), FT(1e-2), FT(1e-8)),
            (FT(-1e-3), FT(-2e4), FT(-3e-4), FT(-1e-6)),
        )
        for prognostic in nonphysical
            ice = ice_distribution(params, prognostic...)
            @test all(v -> isfinite(v) && v ≥ 0, P3.ice_terminal_velocities(ice, FT(1), quadrature(FT)))
        end
    end
end

function test_thresholds_solver(FT)

    params = CMP.ParametersP3(FT)

    @testset "Thresholds - exact solution" begin

        # initialize test values:
        ρ_rim = FT(400)
        F_rim = FT(0.8)
        L_ice = FT(0.22)
        N_ice = FT(1e6)
        ρ_rim_good = (FT(200), FT(400), FT(800)) # representative ρ_rim values
        F_rim_good = (FT(0.5), FT(0.8), FT(0.95)) # representative F_rim values

        # Test if the P3 scheme solution satisifies the conditions
        # from eqs. 14-17 in Morrison and Milbrandt 2015
        function get_ρ_d_paper((; α_va, β_va)::CMP.MassPowerLaw; D_cr, D_gr)
            # This is Eq. 17 in Morrison and Milbrandt 2015
            βm2 = β_va - 2
            num = 6 * α_va * (D_cr^βm2 - D_gr^βm2)
            den = π * βm2 * (D_cr - D_gr)
            return num / den
        end

        (; mass, ρ_i) = params
        D_th = P3.get_D_th(mass, ρ_i)
        for F_rim in F_rim_good
            for ρ_rim in ρ_rim_good
                ρ_d = P3.get_ρ_d(mass, F_rim, ρ_rim)
                ρ_g = P3.get_ρ_g(mass, F_rim, ρ_rim)
                D_gr = P3.get_D_gr(mass, ρ_g)
                D_cr = P3.get_D_cr(mass, F_rim, ρ_g)
                @test D_th < D_gr < D_cr
                @test get_ρ_d_paper(mass; D_cr, D_gr) ≈ ρ_d
            end
        end

        # A rime density above solid ice can invert the thresholds, D_gr < D_th.
        # The size distribution bounds ρ_rim by ρ_i, which keeps them ordered.
        F_rim_bad = FT(0.93)
        @test P3.get_D_gr(mass, P3.get_ρ_g(mass, F_rim_bad, FT(975))) < D_th
        for ρ_rim in (FT(50), FT(400), ρ_i, FT(975), 2 * ρ_i)
            ice = rimed_ice(params, FT(1e-4), FT(1e6), F_rim_bad, ρ_rim)
            @test ice.particle.ρ_rim ≈ clamp(ρ_rim, P3.rime_density_bounds(CMP.IceParticleLaw(params))...)
            @test regimes_of(ice).D_th ≤ regimes_of(ice).D_gr ≤ regimes_of(ice).D_cr
        end

        # Check that the P3 scheme solution matches the published values
        # D_cr and D_gr vs Fig. 1a Morrison and Milbrandt 2015, with their coefficient of the mass law
        mass_mm2015 = CMP.MassPowerLaw(CP.create_toml_dict(FT); α_va = 0.018538)
        D_cr_fig_1a_ref = FT[0.4946323381999426, 1.0170979628696817]
        D_gr_fig_1a_ref = FT[0.26151186272014415, 0.23392868352755775]
        for i in 1:2
            ρ_g = P3.get_ρ_g(mass_mm2015, F_rim_good[i], ρ_rim_good[2])
            D_gr = P3.get_D_gr(mass_mm2015, ρ_g)
            D_cr = P3.get_D_cr(mass_mm2015, F_rim_good[i], ρ_g)
            @test 1000 * D_cr ≈ D_cr_fig_1a_ref[i] rtol = 2e-2
            @test 1000 * D_gr ≈ D_gr_fig_1a_ref[i] rtol = 2e-2
        end
        # D_cr and D_gr vs Fig. 1b Morrison and Milbrandt 2015
        # D_cr_fig_1b_ref = FT[6.152144691917768, 3.2718818175768405, 1.7400778369620664]
        # D_gr_fig_1b_ref = FT[0.39875043123651077, 0.2147085163169669, 0.11516682512848]
        # for val in 1:3
        #     # TODO: fix this. Where do the reference values come from? They are close to one digit only.
        #     D_cr = P3.get_D_cr(mass, F_rim_good[3], ρ_rim_good[val])
        #     D_gr = P3.get_D_gr(mass, ρ_g)
        #     @test 1000 * D_cr ≈ D_cr_fig_1b_ref[val] rtol = 2e-2
        #     @test 1000 * D_gr ≈ D_gr_fig_1b_ref[val] rtol = 2e-2
        # end
    end

    @testset "Thresholds - mass, area, density, aspect ratio" begin
        # values
        ρ_rim = FT(500)
        F_rim = FT(0.5)
        L_ice = FT(0.22)
        N_ice = FT(1e6)

        (; area, mass, ρ_i) = params

        # get thresholds
        ρ_g = P3.get_ρ_g(mass, F_rim, ρ_rim)
        D_th = P3.get_D_th(mass, ρ_i)
        D_gr = P3.get_D_gr(mass, ρ_g)
        D_cr = P3.get_D_cr(mass, F_rim, ρ_g)
        ice = rimed_ice(params, L_ice, N_ice, F_rim, ρ_rim)

        # define in between values
        D_1 = D_th / 2
        D_2 = (D_th + D_gr) / 2
        D_3 = (D_gr + D_cr) / 2

        # test area
        spherical_area(D) = D^2 * π / 4
        nonspherical_area(D) = area.γ * D^area.σ
        @test P3.ice_area(regimes_of(ice), D_1) == spherical_area(D_1)
        @test P3.ice_area(regimes_of(ice), D_2) == nonspherical_area(D_2)
        @test P3.ice_area(regimes_of(ice), D_3) == spherical_area(D_3)
        @test P3.ice_area(regimes_of(ice), D_cr) ≈ spherical_area(D_cr)  # partially rimed: continuous at D_cr
        @test all(
            D -> nonspherical_area(D) < P3.ice_area(regimes_of(ice), D) < spherical_area(D),
            D_cr .* FT.((1.5, 3, 10)),
        )

        # test mass
        spherical_mass(ρ, D) = ρ * π / 6 * D^3
        nonspherical_mass(D) = mass.α_va * D^mass.β_va
        @test P3.ice_mass(regimes_of(ice), D_1) == spherical_mass(ρ_i, D_1)
        @test P3.ice_mass(regimes_of(ice), D_2) == nonspherical_mass(D_2)
        @test P3.ice_mass(regimes_of(ice), D_3) == spherical_mass(ρ_g, D_3)
        @test P3.ice_mass(regimes_of(ice), D_cr) == nonspherical_mass(D_cr) / (1 - F_rim)

        # test density
        @test P3.ice_density(regimes_of(ice), D_1) ≈ ρ_i
        @test P3.ice_density(regimes_of(ice), D_2) ≈ 544.916989830
        @test P3.ice_density(regimes_of(ice), D_3) ≈ ρ_g
        @test P3.ice_density(regimes_of(ice), D_cr) ≈ 383.33480937

        # test aspect ratio of the solid ice spheroid (oblate ϕ = 3√π m / (4 ρ_i A^{3/2}))
        aspect_ratio_closed(D) =
            3 * sqrt(FT(π)) * P3.ice_mass(regimes_of(ice), D) /
            (4 * ρ_i * P3.ice_area(regimes_of(ice), D)^FT(1.5))
        @test P3.ϕᵢ(regimes_of(ice), D_1) ≈ 1                              # D < D_th: spherical
        @test P3.ϕᵢ(regimes_of(ice), D_2) ≈ aspect_ratio_closed(D_2)  # dense nonspherical
        @test P3.ϕᵢ(regimes_of(ice), D_2) > 1                              # area below that of a sphere of the same mass
        @test P3.ϕᵢ(regimes_of(ice), D_3) ≈ ρ_g / ρ_i                      # graupel: area of a sphere
        @test P3.ϕᵢ(regimes_of(ice), D_cr) ≈ aspect_ratio_closed(D_cr)  # partially rimed
        @test P3.ϕᵢ(regimes_of(ice), D_cr) < 1                             # oblate
        # largest ϕ, just above D_th (area discontinuity, see `P3.ϕᵢ`)
        @test 1 < P3.ϕᵢ(regimes_of(ice), D_th * FT(1.001)) < FT(2.8)

        # test the diameter of the solid ice sphere with the same mass, and its inverse
        for F in FT.((0, 0.3, 0.8, 0.95)), ρ in FT.((100, 400, 900))
            regimes = rimed_regimes(params, F, ρ)
            for D in FT.((1e-5, 1e-4, 2e-4, 5e-4, 1e-3, 3e-3, 1e-2))
                D_eq = P3.solid_ice_diameter(regimes, D)
                @test ρ_i * FT(π) / 6 * D_eq^3 ≈ P3.ice_mass(regimes, D)
                @test P3.maximum_dimension(regimes, D_eq) ≈ D rtol = 1e-3
            end
        end

        # test F_rim = 0 and D > D_th
        ice′ = rimed_ice(params, L_ice, N_ice, FT(0), ρ_rim)
        @test P3.ice_area(regimes_of(ice′), D_2) == nonspherical_area(D_2)
        @test P3.ice_mass(regimes_of(ice′), D_2) == nonspherical_mass(D_2)
        @test P3.ϕᵢ(regimes_of(ice′), FT(5e-4)) < 1                        # oblate

        # TODO: Add tests for F_liq != 0
    end
end

function test_shape_solver(FT)

    slope_laws = (CMP.SlopeConstant(FT), CMP.SlopePowerLaw(FT), CMP.SmoothSlopePowerLaw(FT))
    for slope in slope_laws
        params = CMP.ParametersP3(FT; slope)

        # `logLdivN` is not monotone at the corners of `SlopePowerLaw`, so several slopes have the same mean mass
        slope isa CMP.SlopePowerLaw || @testset "Shape parameters - nonlinear solver" begin
            # initialize test values:
            ep = 1e-5
            (; m_min, m_max) = ice_category(params).limits
            N_test = (FT(1e7), FT(1e8), FT(1e9), FT(1e10))                         # N values
            λ_test = (FT(1e1), FT(1e2), FT(1e3), FT(1e4), FT(1e5), FT(1e6))        # test λ values in range also do 15000, 20000
            ρ_rim_test = (FT(200), FT(400), FT(600), FT(800))                        # representative ρ_rim values
            F_rim_test = (FT(0), FT(0.5), FT(0.8), FT(0.95))                       # representative F_rim values

            # TODO: Add tests for F_liq != 0
            # F_liq_test = (FT(0), FT(0.33), FT(0.67), FT(1))                        # representative F_rim values

            # check that the shape solution solves to give correct values
            for N_ice in N_test
                for λ_ex in λ_test
                    for ρ_rim in ρ_rim_test
                        for F_rim in F_rim_test
                            # for F_liq in F_liq_test

                            regimes = regimes_of(rimed_ice(params, FT(1e-4), FT(1e5), F_rim, ρ_rim))
                            # Compute the shape parameters that correspond to the input test values
                            logλ_ex = log(λ_ex)
                            # Compute mass density based on input shape parameters
                            L_calc = exp(log(N_ice) + P3.logLdivN(regimes, logλ_ex, params.slope))

                            if m_min ≤ L_calc / N_ice ≤ m_max
                                # Solve for shape parameters
                                logλ = log_slope(rimed_ice(params, L_calc, N_ice, F_rim, ρ_rim))

                                # Compare solved values with the input expected values
                                @test logλ ≈ logλ_ex rtol = ep
                            end
                        end
                    end
                end
            end
        end

        @testset "Shape solver - robustness across physical inputs" begin
            # Regression test: this specific `(L_ice, N_ice, F_rim, ρ_rim)`
            # triggered a NaN return under the previous `SecantMethod`-based
            # solver because a secant step extrapolated outside the search
            # interval into a region where `logLdivN` is not finite. The
            # bracketing `BrentsMethod` must return a finite, positive
            # `logλ` strictly inside the search bounds.
            ice = rimed_ice(params, FT(2.366e-5), FT(16461.6), FT(0.2), FT(800))
            (logλ_min, logλ_max) = P3.logλ_bounds(params.slope, SD.equivalent_diameter(ice))
            @test logλ_min < log_slope(ice) < logλ_max

            # Broader sweep covering typical P3 microphysics inputs.
            # All entries must give a finite `logλ` within the search bounds.
            for L_ice in (FT(1e-6), FT(1e-5), FT(2.366e-5), FT(1e-4), FT(1e-3))
                for N_ice in (FT(1e2), FT(1e3), FT(1e4), FT(1e5), FT(1e6))
                    for F_rim in (FT(0), FT(0.2), FT(0.5), FT(0.8), FT(0.95))
                        for ρ_rim in (FT(200), FT(400), FT(600), FT(800))
                            ice = rimed_ice(params, L_ice, N_ice, F_rim, ρ_rim)
                            (logλ_min, logλ_max) = P3.logλ_bounds(params.slope, SD.equivalent_diameter(ice))
                            @test logλ_min ≤ log_slope(ice) ≤ logλ_max + 16eps(FT)
                        end
                    end
                end
            end
        end
    end

    @testset "Upper bound of the shape solve" begin
        # At the bound, the mean particle mass is that of a newly nucleated crystal
        for slope in (CMP.SlopeConstant(FT), CMP.SlopePowerLaw(FT), CMP.SmoothSlopePowerLaw(FT))
            params = CMP.ParametersP3(FT; slope)
            m_nuc = params.ρ_i * FT(π) / 6 * params.D_nuc^3
            unrimed = rimed_regimes(params, FT(0), FT(500))
            logλ_max = last(P3.logλ_bounds(ice_category(params)))
            @test P3.logLdivN(unrimed, logλ_max, params.slope) ≈ log(m_nuc) rtol = 8 * eps(FT)
        end
    end

    @testset "Shape solver at the limits of the mean mass" begin
        params = CMP.ParametersP3(FT)
        (; m_max) = ice_category(params).limits
        logλ(L, N) = log_slope(rimed_ice(params, L, N, FT(0.5), FT(500)))
        N′(L, N) = SD.size_distribution(rimed_ice(params, L, N, FT(0.5), FT(500)))(FT(1e-4))

        # A mean mass out of bounds moves to the nearer bound, and mass without number has the largest particles
        @test logλ(FT(1e-10), FT(1e14)) ≈ last(P3.logλ_bounds(ice_category(params))) rtol = 16 * eps(FT)
        @test logλ(FT(1e-4), FT(1e-20)) == logλ(FT(1e-4), FT(0)) ≈ logλ(FT(1e-4), FT(1e-4) / m_max)
        # The derivatives are finite without mass and without number
        for f in (logλ, N′)
            @test isfinite(FD.derivative(x -> f(x, FT(1e6)), FT(0)))
            @test isfinite(FD.derivative(x -> f(FT(1e-4), x), FT(0)))
        end
    end

    # The residual is tested directly, because the integrated number is correct for any slope.
    # `logLdivN` is the log of the mean particle mass,
    # so `expm1` of the residual is the relative error of this mass.
    # The states are small, heavily rimed ice from the lowest to a high rime density.
    @testset "Shape solver residual at the hard states" begin
        L_ice = FT(1e-4)
        for slope in (CMP.SlopeConstant(FT), CMP.SlopePowerLaw(FT), CMP.SmoothSlopePowerLaw(FT))
            params = CMP.ParametersP3(FT; slope)
            for m̄ in FT.((1e-9, 1e-10, 1e-8)),
                F_rim in FT.((0.9, 0.99)),
                ρ_rim in (first(P3.rime_density_bounds(CMP.IceParticleLaw(params))), FT(200), FT(900))

                ice = rimed_ice(params, L_ice, L_ice / m̄, F_rim, ρ_rim)
                logλ = log_slope(ice)
                (logλ_min, logλ_max) = P3.logλ_bounds(slope, SD.equivalent_diameter(ice))
                @test logλ_min < logλ < logλ_max
                residual = P3.logLdivN(regimes_of(ice), logλ, slope) - log(ice.m̄)
                @test abs(expm1(residual)) < 256 * eps(FT)
            end
        end
    end

    # Unrimed to lightly rimed ice across the `μ` ramp, where `logLdivN` flattens and then steepens.
    # The hard-clamp `SlopePowerLaw` is left out because `logLdivN` is not monotone at its corner.
    @testset "Shape solver residual across the μ ramp" begin
        L_ice = FT(1e-4)
        # The Float32 rounding floor of `logLdivN` at the knee is close to 256 eps
        rtol = FT === Float32 ? 1024 * eps(FT) : 256 * eps(FT)
        for slope in (CMP.SlopeConstant(FT), CMP.SmoothSlopePowerLaw(FT))
            params = CMP.ParametersP3(FT; slope)
            for F_rim in FT.((0, 0.1, 0.3, 0.5)),
                ρ_rim in FT.((200, 700)),
                logλ_true in FT.(range(9, 11; length = 81))

                logm̄ = P3.logLdivN(rimed_regimes(params, F_rim, ρ_rim), logλ_true, slope)
                N_ice = L_ice / exp(logm̄)
                ice = rimed_ice(params, L_ice, N_ice, F_rim, ρ_rim)
                residual = P3.logLdivN(regimes_of(ice), log_slope(ice), slope) - log(ice.m̄)
                @test abs(expm1(residual)) < rtol
            end
        end
    end

    @testset "loggamma_inc_moment cancellation term" begin
        # For close diameters, `Δq` can round to zero or below
        D₁ = FT(1e-4)
        D₂ = nextfloat(D₁)
        for μ in FT.((0, 2, 6)), logλ in FT.((5, 10, 15)), k in (0, 2)
            val = P3.loggamma_inc_moment(D₁, D₂, μ, logλ, k)
            @test !isnan(val)
            d = FD.derivative(x -> P3.loggamma_inc_moment(D₁, x, μ, logλ, k), D₂)
            @test !isnan(d)
        end

        # An empty segment, such as [D_gr, D_cr] = [Inf, Inf] for unrimed ice, contributes
        # nothing, with zero derivatives
        @test P3.loggamma_inc_moment(D₁, D₁, FT(2), FT(10)) == -Inf
        @test iszero(FD.derivative(x -> P3.loggamma_inc_moment(D₁, D₁, FT(2), x), FT(10)))
    end
end

function test_smooth_slope_law(FT)
    smooth = CMP.SmoothSlopePowerLaw(FT)
    hard = CMP.SlopePowerLaw(FT)
    logλs = FT.(range(2, 17; length = 3001))

    @testset "SmoothSlopePowerLaw: a smooth, nondecreasing approximation of the hard limits" begin
        for logλ in logλs
            μ = P3.get_μ(smooth, logλ)
            @test 0 ≤ μ ≤ smooth.μ_max
            # A softplus corner deviates from the hard limit by at most log(2)/κ
            @test abs(μ - P3.get_μ(hard, logλ)) ≤ log(FT(2)) / smooth.κ
            @test FD.derivative(x -> P3.get_μ(smooth, x), logλ) ≥ 0
        end
    end

    @testset "SmoothSlopePowerLaw: log(L/N) decreases strictly in logλ, so the shape solve has one root" begin
        params = CMP.ParametersP3(FT; slope = smooth)
        for F_rim in FT.((0, 0.2, 0.5, 0.8, 0.95)),
            ρ_rim in (first(P3.rime_density_bounds(CMP.IceParticleLaw(params))), FT(400), FT(800))

            regimes = rimed_regimes(params, F_rim, ρ_rim)
            @test all(<(0), diff(P3.logLdivN.(regimes, logλs, params.slope)))
        end
    end
end

function test_particle_terminal_velocities(FT)

    params = CMP.ParametersP3(FT)
    Chen2022 = CMP.Chen2022VelType(FT)
    ρ_a = FT(1.2)

    @testset "Smoke tests for cloud/rain particle terminal vel from Chen 2022" begin
        Ds = range(FT(1e-6), stop = FT(1e-5), length = 5)  # TODO: Add tests for larger sizes
        expected = [0.002508, 0.009156, 0.01632, 0.02377, 0.03144]
        v_term = CO.particle_terminal_velocity(Chen2022.rain, ρ_a)
        for i in axes(Ds, 1)
            vel = v_term(Ds[i])
            @test vel >= 0
            @test vel ≈ expected[i] rtol = 1e-3
        end
    end

    @testset "Smoke tests for ice particle terminal vel from Chen 2022" begin
        F_rim = FT(0.5)
        ρ_rim = FT(500)
        params_noar = CMP.ParametersP3(FT; aspect_ratio = CMP.NoAspectRatio())
        ice = rimed_ice(params_noar, FT(1e-4), FT(1e5), F_rim, ρ_rim)
        # Allow for a D falling into every regime of the P3 Scheme
        Ds = range(FT(0.5e-4), stop = FT(4.5e-4), length = 5)
        expected = [0.08109, 0.27405, 0.55130, 0.75044, 0.90502]
        v_term = P3.ice_particle_terminal_velocity(regimes_of(ice), ρ_a)
        for i in axes(Ds, 1)
            D = Ds[i]
            vel = v_term(D)
            @test vel >= 0
            @test vel ≈ expected[i] rtol = 1e-3
        end

        ice = rimed_ice(params, FT(1e-4), FT(1e5), F_rim, ρ_rim)  # aspect_ratio = Oblate() default
        # one D per P3 regime
        Ds = range(FT(0.5e-4), stop = FT(4.5e-4), length = 5)
        expected = [0.08109, 0.20493, 0.41226, 0.57931, 0.69561]
        v_term = P3.ice_particle_terminal_velocity(regimes_of(ice), ρ_a)
        for i in axes(Ds, 1)
            D = Ds[i]
            vel = v_term(D)
            @test vel >= 0
            @test vel ≈ expected[i] rtol = 1e-3
        end
    end

    @testset "Unrimed ice from Chen 2022 against Locatelli and Hobbs (1974)" begin
        # Relations V = a D^b (m/s, mm) of their Table 1 for unrimed aggregates, at about 1.135 kg/m³
        law = CMP.IceParticleLaw(params; terminal_velocity = Chen2022)
        v = P3.ice_particle_terminal_velocity(P3.size_regimes(P3.IceParticle(law, FT(0), FT(0))), FT(1.135))
        for (a, b, Ds) in (
            (0.69, 0.41, (0.2, 0.5, 1, 3)),  # plates, side planes, bullets and columns
            (0.80, 0.16, (2, 5, 10)),      # dendrites
            (0.82, 0.12, (1, 2, 4)),       # side planes
        )
            @test all(D -> 0.85 < v(FT(D) / 1000) / (a * D^b) < 1.1, Ds)
        end
    end

    @testset "Smoke tests for mixed phase particle terminal velocity" begin
        F_rim = FT(0.5)
        F_liq = FT(0.5)  # TODO: Broken test since it assumes `F_liq != 0`
        ρ_rim = FT(500)
        ice = rimed_ice(params, FT(1e-4), FT(1e5), F_rim, ρ_rim)  # aspect_ratio = Oblate() default
        # Allow for a D falling into every regime of the P3 Scheme
        Ds = range(FT(0.5e-4), stop = FT(4.5e-4), length = 5)
        expected = [0.13192, 0.50457, 0.90753, 1.3015, 1.6757]
        v_term = P3.ice_particle_terminal_velocity(regimes_of(ice), ρ_a)
        for i in axes(Ds, 1)
            D = Ds[i]
            vel = v_term(D)
            @test vel >= 0
            @test_broken vel ≈ expected[i] rtol = 1e-3  # TODO: Implement `F_liq != 0`
        end
        params_noar = CMP.ParametersP3(FT; aspect_ratio = CMP.NoAspectRatio())
        ice = rimed_ice(params_noar, FT(1e-4), FT(1e5), F_rim, ρ_rim)
        # Allow for a D falling into every regime of the P3 Scheme
        Ds = range(FT(0.5e-4), stop = FT(4.5e-4), length = 5)
        expected = [0.13191, 0.50457, 0.90753, 1.301499, 1.67569]
        v_term = P3.ice_particle_terminal_velocity(regimes_of(ice), ρ_a)
        for i in axes(Ds, 1)
            D = Ds[i]
            vel = v_term(D)
            @test vel >= 0
            @test_broken vel ≈ expected[i] rtol = 1e-3  # TODO: Implement `F_liq != 0`
        end
    end
end

function test_bulk_terminal_velocities(FT)
    params = CMP.ParametersP3(FT)
    L_ice = FT(0.22)
    N_ice = FT(1e6)
    ρ_a = FT(1.2)
    ρ_rim = FT(800)
    F_rims = FT[0, 0.6]

    @testset "Mass and number weighted terminal velocities" begin

        # Without ice mass, both mean velocities vanish
        for N in (N_ice, FT(0))
            ice₀ = rimed_ice(params, FT(0), N, FT(0.5), ρ_rim)
            (; v_n, v_m) = P3.ice_terminal_velocities(ice₀, ρ_a, quadrature(FT))
            @test iszero(v_n)
            @test iszero(v_m)
        end

        # Finite ForwardDiff derivatives with respect to an absent quantity
        function velocities(L, N)
            ice = rimed_ice(params, L, N, FT(0.5), ρ_rim)
            (; v_n, v_m) = P3.ice_terminal_velocities(ice, ρ_a, quadrature(FT))
            return (v_n, v_m)
        end
        for N in (FT(0), N_ice)
            d = FD.derivative(x -> velocities(L_ice, x)[1], N)
            @test !isnan(d)
        end
        for N in (FT(0), N_ice)
            d = FD.derivative(x -> velocities(x, N)[2], FT(0))
            @test !isnan(d)
        end

        # The aspect ratio slows the mean fall speeds
        params_noar = CMP.ParametersP3(FT; aspect_ratio = CMP.NoAspectRatio())
        for F_rim in F_rims
            v_ϕ = P3.ice_terminal_velocities(rimed_ice(params, L_ice, N_ice, F_rim, ρ_rim), ρ_a, quadrature(FT))
            v = P3.ice_terminal_velocities(rimed_ice(params_noar, L_ice, N_ice, F_rim, ρ_rim), ρ_a, quadrature(FT))
            @test v_ϕ.v_n <= v.v_n + eps(v.v_n) && v_ϕ.v_m <= v.v_m + eps(v.v_m)
        end

        # Output of the code at F_rim = 0.6, without and with the aspect ratio, to detect any change
        for (prm, ref) in (
            (params_noar, [1.6480501266828707, 3.03353554477296]),
            (params, [1.086672717673351, 1.5683209307292914]),
        )
            (; v_n, v_m) =
                P3.ice_terminal_velocities(rimed_ice(prm, L_ice, N_ice, F_rims[2], ρ_rim), ρ_a, quadrature(FT))
            @test [v_n, v_m] ≈ ref rtol = 5e-6
        end
    end

    @testset "Mean fall speeds lie between the fall speeds at the integration bounds" begin
        for aspect_ratio in (CMP.Oblate(), CMP.NoAspectRatio())
            params_ar = CMP.ParametersP3(FT; aspect_ratio)
            # (L_ice, N_ice, F_rim, ρ_rim): small and large unrimed ice, rimed ice, near-graupel,
            # and two states with the mean mass out of bounds
            for (L, N, F_rim, ρ_r) in (
                (FT(1e-5), FT(1e6), FT(0), FT(400)),
                (FT(1e-3), FT(1e3), FT(0), FT(400)),
                (FT(1e-4), FT(1e5), FT(0.5), FT(800)),
                (FT(1e-3), FT(1e4), FT(0.9), FT(900)),
                (FT(1e-9), FT(1e10), FT(0.5), FT(400)),
                (FT(1e-4), FT(1e-20), FT(0.5), FT(400)),
            )
                ice = rimed_ice(params_ar, L, N, F_rim, ρ_r)
                v_term = P3.ice_particle_terminal_velocity(regimes_of(ice), ρ_a)
                bnds = P3.velocity_integral_bounds(regimes_of(ice), ice, v_term; p = 1e-6)
                (; v_n, v_m) = P3.ice_terminal_velocities(ice, ρ_a, quadrature(FT))
                @test v_term(first(bnds)) ≤ v_n ≤ v_m ≤ v_term(last(bnds))
            end
        end
    end

    @testset "Mass-weighted mean diameters" begin
        ref_vals = [0.006746101905593258, 0.004163935706761748]
        for (F_rim, ref_val) in zip(F_rims, ref_vals)
            ice = rimed_ice(params, L_ice, N_ice, F_rim, ρ_rim)
            @test P3.D_m(ice) ≈ ref_val
        end
    end

    @testset "D_m without ice" begin
        @test iszero(P3.D_m(rimed_ice(params, FT(0), FT(0), F_rims[1], ρ_rim)))

        # Finite derivatives for unrimed ice, whose segment [D_gr, D_cr] = [Inf, Inf] is empty
        Dm(N) = P3.D_m(rimed_ice(params, L_ice, N, F_rims[1], ρ_rim))
        @test isfinite(FD.derivative(Dm, FT(0)))
        @test isfinite(FD.derivative(Dm, N_ice))
    end
end

function test_numerical_integrals(FT)

    N_ice = FT(1e8)
    L_ices = range(FT(0.001), stop = FT(0.005), length = 5)
    ρ_rim = FT(500)
    F_rims = FT[0, 0.5]
    ρ_a = FT(1.2)

    @testset "Chebyshev-Gauss quadrature" begin
        quad = P3.ChebyshevGauss(10)
        f(x) = x^4
        # test that integration gives the correct result
        num_int = P3.integrate(f, 0, 1, quad)
        @test num_int ≈ 0.2 rtol = 0.1
        # test that increasing the number of points improves the accuracy
        num_int2 = P3.integrate(f, 0, 1, P3.ChebyshevGauss(100))
        @test abs(num_int2 - 0.2) < abs(num_int - 0.2)
    end

    @testset "Gauss-Legendre quadrature" begin
        quad = P3.GaussLegendre(16)
        # exact for polynomials up to degree 2n-1 (here deg 4 ≤ 31)
        @test P3.integrate(x -> x^4, 0, 1, quad) ≈ 0.2 rtol = 1e-12
        @test P3.integrate(x -> x^7, 0.0, 1.0, P3.GaussLegendre(16)) ≈ 0.125 rtol = 1e-12
        # higher order remains spectrally accurate on a non-polynomial integrand
        ref = exp(1) - 1                          # ∫₀¹ eˣ dx
        e_lo = abs(P3.integrate(exp, 0.0, 1.0, P3.GaussLegendre(16)) - ref)
        e_hi = abs(P3.integrate(exp, 0.0, 1.0, P3.GaussLegendre(40)) - ref)
        @test e_lo < 1e-12 && e_hi < 1e-12
        # nested NTuple form (used by the P3 collision integrals)
        @test P3.integrate(x -> x^2, (0.0, 1.0, 2.0), P3.GaussLegendre(32)) ≈ 8 / 3 rtol = 1e-12
        # GPU-safety invariants: the constructed rule is isbits / concrete, so
        # it ships to GPU kernels with no per-call construction.
        @test isbits(P3.GaussLegendre(40))
        @test isconcretetype(typeof(P3.GaussLegendre(40)))
        @test eltype(P3.GaussLegendre(Float32, 32).nodes) == Float32
        @test eltype(P3.GaussLegendre(Float64, 32).nodes) == Float64
        # Arbitrary orders are supported now (no baked tables) — including
        # orders the old table-based design rejected, e.g. 37.
        @test P3.integrate(x -> x^4, 0.0, 1.0, P3.GaussLegendre(37)) ≈ 0.2 rtol = 1e-12
        @test sum(P3.GaussLegendre(37).weights) ≈ 2 rtol = 1e-12
        # The reused-once design: reading nodes/weights in the hot loop is a
        # static SVector lookup, type-stable for a concretely-typed rule.
        let q = P3.GaussLegendre(40)
            @test (@inferred P3.node(q, 1)) isa Float64
            @test (@inferred P3.weight(q, 1)) isa Float64
        end
    end

    @testset "Number, mean fall speeds and D_m match adaptive quadrature" begin
        N_tol = FT == Float32 ? 2e-5 : 1e-5  # native-FT gamma_inc slightly less precise than Float64-backed SF
        for aspect_ratio in (CMP.Oblate(), CMP.NoAspectRatio()),
            (F_rim, L_ice) in Iterators.product(F_rims, L_ices)

            ice = rimed_ice(CMP.ParametersP3(FT; aspect_ratio), L_ice, N_ice, F_rim, ρ_rim)
            regimes = regimes_of(ice)
            bnds = P3.integral_bounds(regimes, ice; p = 1e-6)
            @test QGK.quadgk(SD.size_distribution(ice), bnds...)[1] ≈ N_ice rtol = N_tol

            v_term = P3.ice_particle_terminal_velocity(regimes, ρ_a)
            (; v_n, v_m) = P3.ice_terminal_velocities(ice, ρ_a, quadrature(FT))
            v_bnds = P3.velocity_integral_bounds(regimes, ice, v_term; p = 1e-6)
            @test [v_n, v_m] ≈ collect(adaptive_weighted_means(v_term, ice, v_bnds)) rtol = 2e-4

            @test P3.D_m(ice) ≈ last(adaptive_weighted_means(identity, ice, bnds)) rtol =
                FT == Float32 ? 5e-4 : 1e-4
        end
    end
end

function test_p3_het_freezing(FT)

    @testset "Heterogeneous Freezing Smoke Test" begin
        tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
        aerosol = CMP.Illite(FT)
        cloud = CMP.ParticleCategory(CMP.CloudLiquid, FT)

        N_lcl = FT(1e8)
        T = FT(244)
        p = FT(500 * 1e2)

        # Reference values are output from the code. These are now the *uncapped*
        # instantaneous rates (the availability/dt cap was removed). The `qᵥ` sweep
        # is held below ~RH 1.16 so the raw ABIFM rate stays finite and consistent
        # across Float32/Float64; higher RH overflows `J` in Float32 (→ 0 via the
        # `isfinite` guard) while Float64 explodes to ~1e69. Update if the rate changes.
        expected_freeze_N = [
            1.0473022910416842e-10, 5.925723559806242e-6, 0.33501487392087853,
            18925.187757721098, 1.0682422440661902e9, 6.0249407658238766e13,
        ]
        expected_freeze_L = [
            1.4953923796668527e-22, 8.460745965684499e-18, 4.783166694522096e-13,
            2.701940516414268e-8, 0.0015250690076232267, 86.01153323961839,
        ]
        qᵥ_range = range(FT(0.5e-3), stop = FT(0.8e-3), length = 6)

        for it in range(1, 6)
            q_lcl = FT(2e-4)
            eᵥ_sat = TDI.saturation_vapor_pressure_over_liquid(tps, T)
            ϵ = TDI.Rd_over_Rv(tps)
            eᵥ = p * qᵥ_range[it] / (ϵ + qᵥ_range[it] * (1 - ϵ))
            RH = eᵥ / eᵥ_sat
            ρₐ = TDI.air_density(tps, T, p, qᵥ_range[it] + q_lcl, q_lcl, FT(0))
            rate = P3.het_ice_nucleation(aerosol, SD.SizeDistribution(cloud, (; L = ρₐ * q_lcl, N = N_lcl)), tps, RH, T)

            @test rate.∂ₜN_ice >= 0
            @test rate.∂ₜL_ice >= 0

            @test rate.∂ₜN_ice ≈ expected_freeze_N[it] rtol = 2e-2
            @test rate.∂ₜL_ice ≈ expected_freeze_L[it] rtol = 2e-2
        end
    end
end

function test_p3_melting(FT)
    params = CMP.ParametersP3(FT)
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    quad = P3.GaussLegendre(FT, 12)
    (; T_freeze) = params

    ρₐ = FT(1.2)
    Lᵢ = FT(1e-4) * ρₐ
    Nᵢ = FT(2e5) * ρₐ
    F_rim, ρ_rim = FT(0.8), FT(800)
    ice = rimed_ice(params, Lᵢ, Nᵢ, F_rim, ρ_rim)
    melt(T, ice = ice) = P3.ice_melt(params.vent, ice, aps, tps, ρₐ, T, quadrature(FT))

    @testset "Melting by heat conduction" begin
        # No melting at and below freezing
        @test melt(T_freeze - FT(0.01)) == (; ∂ₜN_ice = FT(0), ∂ₜL_ice = FT(0))
        @test melt(T_freeze) == (; ∂ₜN_ice = FT(0), ∂ₜL_ice = FT(0))

        # The mass rate is -2π K_therm ΔT / L_f ∫ D F_v N′ dD, checked with an independent quadrature
        T = T_freeze + FT(1)
        v_term = P3.ice_particle_terminal_velocity(regimes_of(ice), ρₐ)
        F_v = CO.ventilation_factor(params.vent, aps, v_term)
        N′ = SD.size_distribution(ice)
        ∫DFvN = QGK.quadgk(D -> D * F_v(D) * N′(D), FT(0), 100 / SD.slope(ice))[1]
        @test melt(T).∂ₜL_ice ≈ -2 * FT(π) * aps.K_therm * (T - T_freeze) / TDI.Lf(tps, T_freeze) * ∫DFvN rtol = 1e-3

        # The rate is linear in ΔT
        T₂ = T_freeze + FT(2)
        @test melt(T₂).∂ₜL_ice / melt(T).∂ₜL_ice ≈ 2 rtol = sqrt(eps(FT))
    end

    @testset "Mass and number melt at the fractional rate of the size distribution" begin
        T = T_freeze + FT(1)
        rate = melt(T)
        @test rate.∂ₜN_ice / Nᵢ ≈ rate.∂ₜL_ice / Lᵢ

        # At a fixed mean particle mass, both rates scale with the moments
        rate_2 = melt(T, rimed_ice(params, 2 * Lᵢ, 2 * Nᵢ, F_rim, ρ_rim))
        @test rate_2.∂ₜL_ice ≈ 2 * rate.∂ₜL_ice && rate_2.∂ₜN_ice ≈ 2 * rate.∂ₜN_ice

        # With a mean particle mass below the nucleation mass, the mass and the prognostic number
        # melt at the fractional rate of the bounded distribution
        L_small = FT(1e-12)
        rate = melt(T, rimed_ice(params, L_small, Nᵢ, F_rim, ρ_rim))
        @test rate.∂ₜL_ice / L_small ≈ rate.∂ₜN_ice / Nᵢ

        # Without ice mass, nothing melts, and ice mass without ice number melts without a change of the number
        @test melt(T, rimed_ice(params, FT(0), Nᵢ, F_rim, ρ_rim)) == (; ∂ₜN_ice = FT(0), ∂ₜL_ice = FT(0))
        rate = melt(T, rimed_ice(params, Lᵢ, FT(0), F_rim, ρ_rim))
        @test rate.∂ₜN_ice == 0 && rate.∂ₜL_ice < 0
    end
end

function test_p3_bulk_liquid_ice_collisions(FT)
    params = CMP.ParametersP3(FT)
    aps = CMP.AirProperties(FT)
    processes = CMP.Microphysics2MProcesses(CP.create_toml_dict(FT), params)
    (; evaporation, liquid_ice_collisions) = processes
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)

    (; T_freeze) = params

    ρₐ = FT(1.2)
    qᵢ = FT(1e-4)
    Lᵢ = qᵢ * ρₐ
    Nᵢ = FT(2e5) * ρₐ
    F_rim = FT(0.8)
    ρ_rim = FT(800)

    ice = rimed_ice(params, Lᵢ, Nᵢ, F_rim, ρ_rim)
    D̄ = 1 / SD.slope(ice)
    droplets = CMP.ParticleCategory(CMP.CloudLiquid, FT)
    raindrops = CMP.ParticleCategory(CMP.Rain, FT)

    @testset "heat budget of the freezing" begin
        budget(T) = P3.freezing_heat_budget(aps, tps, ρₐ, T)
        # The maximum freezing rate of one particle, Eq. (A7) in Musil (1970), against a reference value
        F_v = CO.ventilation_factor(
            params.vent, aps, P3.ice_particle_terminal_velocity(regimes_of(ice), ρₐ),
        )
        (; heat_loss, heat_release) = @inferred budget(T_freeze - 1 // 10)
        @test heat_loss isa FT && heat_release isa FT
        @test heat_loss / heat_release * D̄ * F_v(D̄) ≈ FT(9.599238631512519e-13) rtol = 2e-4

        # At and above freezing, the surface loses no heat
        @test iszero(budget(T_freeze).heat_loss)
        @test iszero(budget(T_freeze + 1 // 10).heat_loss)

        # The liquid releases no heat where its warming absorbs the latent heat, ΔT ≥ L_f(T_freeze) / c_l
        ΔT_all = TDI.Lf(tps, T_freeze) / TDI.cp_l(tps)
        @test budget(T_freeze - ΔT_all + 1).heat_release > 0
        @test iszero(budget(T_freeze - ΔT_all - 1).heat_release)
    end

    @testset "frozen fractions of the collected liquid" begin
        # The arguments of `frozen_fractions` after the collected masses; each case changes some of them
        state = (; V_i = 10, Ñ_i = 1e4, V_drop = 4e-3, Ñ_r = 1e3, heat_loss = 2, heat_release = 3e5)
        function arguments(∂ₜL_col_c, ∂ₜL_col_r; changes...)
            inputs = map(FT, merge(state, values(changes)))
            budget = (; inputs.heat_loss, inputs.heat_release)
            return (FT(∂ₜL_col_c), FT(∂ₜL_col_r), inputs.V_i, inputs.Ñ_i, inputs.V_drop, inputs.Ñ_r, budget)
        end
        fractions(∂ₜL_col_c, ∂ₜL_col_r; changes...) =
            P3.frozen_fractions(arguments(∂ₜL_col_c, ∂ₜL_col_r; changes...)...)
        args = arguments(1e-6, 1e-6)
        @test (@inferred P3.frozen_fractions(args...)) isa @NamedTuple{cloud::FT, rain::FT}

        # The limits of the heat budget, and no collected liquid
        @test fractions(1e-6, 1e-6; heat_loss = 0) == (; cloud = 0, rain = 0)
        @test fractions(1e-6, 1e-6; heat_release = 0) == (; cloud = 1, rain = 1)
        @test fractions(0, 0) == (; cloud = 1, rain = 1)
        @test fractions(0, 0; heat_loss = 0) == (; cloud = 0, rain = 0)
        @test fractions(0, 0; V_i = 0, Ñ_i = 0, Ñ_r = 0) == (; cloud = 1, rain = 1)

        # Cloud alone: the wetness is the collected mass over the freezing capacity of the ice
        C_i = state.V_i * state.heat_loss / state.heat_release
        for W in (1e-3, 0.3, 1, 1.7, 50)
            @test fractions(W * C_i, 0).cloud ≈ (1 + W^4)^(-1 / 4) rtol = 8eps(FT)
        end

        # Cloud and rain together, with the wetness `W_c` for the cloud droplets and `W_r` for the raindrops:
        # - `W_c` includes the part of the rain that would freeze in dry growth.
        # - In `W_r`, the rain has the freezing capacity of the ice and of one drop for each ice particle.
        C_drop = state.V_drop * state.heat_loss / state.heat_release  # freezing capacity of one drop
        C_r = state.Ñ_r * C_drop
        for (∂ₜL_col_c, ∂ₜL_col_r) in ((C_i, C_r / 2), (C_i / 2, 3C_r), (3C_i, 10C_r))
            W_c = (∂ₜL_col_c + ∂ₜL_col_r / (1 + ∂ₜL_col_r / C_r)) / C_i
            W_r = ∂ₜL_col_c / C_i + ∂ₜL_col_r / (C_i + state.Ñ_i * C_drop)
            f = fractions(∂ₜL_col_c, ∂ₜL_col_r)
            @test f.cloud ≈ (1 + W_c^4)^(-1 / 4) rtol = 16eps(FT)
            @test f.rain ≈ 1 / ((1 + W_r^4)^(1 / 4) + ∂ₜL_col_r / C_r) rtol = 16eps(FT)
        end

        # Drops of equal mass among many crystals:
        # a drop meets ice after the time `1 / k`, and then freezes in the time `τ`
        (Ñ_r, m, V_drop) = (1e3, 5e-7, 4e-3)  # drops of 1 mm
        τ = m * state.heat_release / (state.heat_loss * V_drop)
        for k in (1e-4, 1e-2, 1, 100)
            rate = fractions(0, k * Ñ_r * m; V_i = 1e8, Ñ_i = 1e6, V_drop, Ñ_r).rain * k
            @test rate ≈ 1 / (1 / k + τ) rtol = 1e-4
        end

        # Rain adds to the freezing rate, which stays below the freezing capacity of the ice and the drops
        for ∂ₜL_col_c in (1e-7, 1e-5, 1e-3), V_i in (0.1, 10, 1e3), Ñ_i in (10, 1e4, 1e6)
            frozen = map((0, 1e-8, 1e-6, 1e-4, 1e-2)) do ∂ₜL_col_r
                f = fractions(∂ₜL_col_c, ∂ₜL_col_r; V_i, Ñ_i)
                return f.cloud * ∂ₜL_col_c + f.rain * ∂ₜL_col_r
            end
            @test all(≥((1 - 8eps(FT)) * first(frozen)), frozen)
            @test all(≤((V_i + state.Ñ_r * state.V_drop) * state.heat_loss / state.heat_release), frozen)
        end

        # Over many orders of magnitude, the fractions are between 0 and 1,
        # and the frozen mass has finite derivatives
        for ∂ₜL_col_c in (0, 1e-20, 1e-9, 1e-3), ∂ₜL_col_r in (0, 1e-20, 1e-9, 1e-3), V_i in (1e-9, 1, 1e6),
            Ñ_r in (1e-7, 1e4),
            heat_loss in (0, 1e-6, 1), heat_release in (0, 1, 3e5)

            f = fractions(∂ₜL_col_c, ∂ₜL_col_r; V_i, Ñ_r, heat_loss, heat_release)
            @test 0 ≤ f.rain ≤ 1 && 0 ≤ f.cloud ≤ 1
            x = FT[∂ₜL_col_c, ∂ₜL_col_r, V_i, state.Ñ_i, state.V_drop, Ñ_r, heat_loss, heat_release]
            rates(x) = begin
                f = P3.frozen_fractions(x[1:6]..., (; heat_loss = x[7], heat_release = x[8]))
                [f.cloud * x[1], f.rain * x[2]]
            end
            @test all(isfinite, FD.jacobian(rates, x))
        end
    end

    @testset "local rime density" begin
        Tₐ = T_freeze - 1 // 10
        ρ′_rim_func = P3.compute_local_rime_density(liquid_ice_collisions, regimes_of(ice), ρₐ, Tₐ)
        # In Float32, `Tₐ - T_freeze` = -0.1 K has a relative rounding error of about 1e-4
        @test ρ′_rim_func(D̄, D̄) ≈ FT(292.86324923660857) rtol = 2e-4

        # Rᵢ > 0 for T < T_freeze, so ρ′_rim densifies toward ρ_ice as T → T_freeze.
        Dₗ = FT(200e-6)
        ρ′_rim(T) =
            P3.compute_local_rime_density(liquid_ice_collisions, regimes_of(ice), ρₐ, FT(T))(D̄, Dₗ)
        @test issorted(ρ′_rim.((240, 250, 260, 265, 270)))
        # At and above T_freeze, the solid-ice (wet-growth) limit
        @test ρ′_rim(T_freeze) ≈ FT(916.7)
        @test ρ′_rim(T_freeze + 5) ≈ FT(916.7)

        a, b, c = 51, 114, -11 // 2 # coeffs for Eq. 17 in Cober and List (1993), converted to [kg / m³]
        ρ′_rim_CL93(Rᵢ) = a + b * Rᵢ + c * Rᵢ^2  # Eq. 17 in Cober and List (1993), in [kg / m³], valid for 1 ≤ Rᵢ ≤ 8
        ρ_ice = FT(916.7)  # density of solid bulk ice

        ρ_rim_local = params.ρ_rim_local

        @test ρ_rim_local(1) == ρ′_rim_CL93(1)
        @test ρ_rim_local(8) == ρ′_rim_CL93(8)
        @test ρ_rim_local(12) == ρ_ice
    end

    @testset "integrals over the liquid size distribution" begin
        # Test liquid_integrals function in isolation
        # Mock simple functions for analytical comparison
        ∂ₜV(Dᵢ, D) = Dᵢ * D  # Simple collision rate
        N′(D) = exp(-D)       # Simple size distribution
        m_l(D) = D^3         # Simple mass function
        ρ′_rim(Dᵢ, D) = 500     # Constant rime density
        liq_bounds = (FT(0), FT(1))
        Dᵢ = FT(2.5)
        liquid_integrals = P3.get_liquid_integrals(N′, ∂ₜV, m_l, ρ′_rim, liq_bounds, P3.GaussLegendre(FT, 12))

        # Test with known analytical result, noting e.g. that:
        # ∫₀¹ Dᵢ * D * exp(-D) * D³ dD = ∫₀¹ D⁴ * exp(-D) dD = γ(5, 1) [lower incomplete gamma function]
        γ(a, x) = SF.gamma_inc(a, x)[1] * SF.gamma(a)

        (∫∂ₜVn, ∫∂ₜVnm, ∫∂ₜVnm_ρ′) = liquid_integrals(Dᵢ)
        @test all(x -> x isa FT, (∫∂ₜVn, ∫∂ₜVnm, ∫∂ₜVnm_ρ′))  # check type stability
        @test ∫∂ₜVn ≈ γ(2, 1) * Dᵢ rtol = 5e-5
        @test ∫∂ₜVnm ≈ γ(5, 1) * Dᵢ rtol = 1e-4
        @test ∫∂ₜVnm_ρ′ ≈ γ(5, 1) * Dᵢ / 500 rtol = 1e-4

        # Test edge cases for liquid_integrals

        # Zero ice diameter
        result = liquid_integrals(FT(0))
        @test all(iszero, result)

        # Zero liquid content (N′(D) = 0)
        N′_zero(D) = zero(D)
        integrals_n0 = P3.get_liquid_integrals(N′_zero, ∂ₜV, m_l, ρ′_rim, liq_bounds, P3.GaussLegendre(FT, 12))
        result = integrals_n0(Dᵢ)
        @test all(iszero, result)
    end

    @testset "Bulk liquid-ice collisions" begin
        # Test the high-level interface with real P3 parameters
        # Test parameters
        L_c = FT(1e-3)  # 1 g/m³ cloud water
        N_c = FT(1e8)   # 100 million cloud droplets per m³
        L_r = FT(1e-4)  # 0.1 g/m³ rain water
        N_r = FT(1e6)   # 1 million raindrops per m³
        T = T_freeze - FT(5)  # 5K below freezing

        d_c = SD.SizeDistribution(droplets, (; L = L_c, N = N_c))
        d_r = SD.SizeDistribution(raindrops, (; L = L_r, N = N_r))
        (; cloud, rain) = @inferred P3.collected_liquid(liquid_ice_collisions, d_c, d_r, ice, ρₐ, T, quadrature(FT))
        @test all(x -> x isa FT, (cloud..., rain...))

        # Smoke tests, aka: Check that rates don't change with new commits.
        # `rtol = 5e-4` admits both Float32 and Float64 against these (Float64)
        # reference values.
        @test cloud.∂ₜN_col ≈ 50580.59737206328 rtol = 5e-4
        @test cloud.∂ₜL_col ≈ 4.883015651972645e-7 rtol = 5e-4
        @test cloud.∂ₜB_col ≈ 2.977689725390471e-9 rtol = 5e-4
        @test rain.∂ₜN_col ≈ 360.65728175353263 rtol = 5e-4
        @test rain.∂ₜL_col ≈ 1.0533779691463757e-6 rtol = 5e-4
        @test rain.∂ₜB_col ≈ 1.3434763598187479e-9 rtol = 5e-4

        ### Test the bulk source function
        function sources(T; ice = ice, liquid = (L_c, N_c, L_r, N_r))
            d_liquid = (
                SD.SizeDistribution(droplets, (; L = liquid[1], N = liquid[2])),
                SD.SizeDistribution(raindrops, (; L = liquid[3], N = liquid[4])),
            )
            return P3.bulk_liquid_ice_collision_sources(
                processes, d_liquid..., ice, aps, tps, ρₐ, T, quadrature(FT),
            )
        end
        s = @inferred P3.bulk_liquid_ice_collision_sources(
            processes, d_c, d_r, ice, aps, tps, ρₐ, T, quadrature(FT),
        )
        @test eltype(s) == FT  # check type stability
        f_c, f_r = s.∂ₜB_rim_riming_c / cloud.∂ₜB_col, s.∂ₜB_rim_riming_r / rain.∂ₜB_col  # the frozen fractions
        @test 0 < f_r < f_c ≤ 1
        # Riming is the frozen fraction of the collected liquid, and the processes sum to the bulk rates
        @test s.∂ₜL_c_riming ≈ -f_c * cloud.∂ₜL_col
        @test s.∂ₜL_r_riming ≈ -f_r * rain.∂ₜL_col
        @test s.∂ₜL_ice ≈ -s.∂ₜL_c_riming - s.∂ₜL_r_riming
        @test s.∂ₜL_r ≈ s.∂ₜL_r_riming + s.∂ₜL_r_shedding
        @test s.∂ₜL_rim ≈ s.∂ₜL_ice + s.∂ₜL_rim_densification
        @test s.∂ₜB_rim ≈ s.∂ₜB_rim_riming_c + s.∂ₜB_rim_riming_r + s.∂ₜB_rim_densification
        # The ice collects cloud droplets, and freezes or sheds them
        @test s.∂ₜL_c ≈ -cloud.∂ₜL_col
        @test s.∂ₜN_c ≈ -cloud.∂ₜN_col * N_c / d_c.Ñ
        # The mass of the three species is conserved
        @test s.∂ₜL_c + s.∂ₜL_r ≈ -s.∂ₜL_ice
        # The drops shed from the cloud water have a diameter of 1 mm.
        # The mean raindrop mass is below m_min, so the loss of raindrops has the factor N_r / Ñ_r.
        @test s.∂ₜN_r_shedding ≈ (1 - f_c) * cloud.∂ₜL_col / SD.particle_mass(raindrops.particle, FT(1e-3)) rtol = 1e-3
        @test !isapprox(N_r / d_r.Ñ, 1; rtol = 0.1)
        @test s.∂ₜN_r_riming ≈ -f_r * rain.∂ₜN_col * N_r / d_r.Ñ
        @test s.∂ₜN_r ≈ s.∂ₜN_r_riming + s.∂ₜN_r_shedding
        # A caller can pass the ventilation integral of the ice
        V_i = P3.ice_ventilation_integral(params.vent, ice, aps, ρₐ, quadrature(FT))
        @test s == P3.bulk_liquid_ice_collision_sources(
            processes, d_c, d_r, ice, aps, tps, ρₐ, T, quadrature(FT), V_i,
        )

        # Without cloud water, the same fraction of the collected rain mass and of the collected raindrops freezes
        no_cloud(T) = sources(T; liquid = (FT(0), FT(0), L_r, N_r))
        s = no_cloud(T)
        @test s.∂ₜN_r_shedding == s.∂ₜN_c == s.∂ₜL_c == 0
        @test s.∂ₜN_r * d_r.Ñ / N_r / rain.∂ₜN_col ≈ s.∂ₜL_r / rain.∂ₜL_col

        # Just below the freezing temperature, the frozen mass is proportional to the temperature difference from it.
        # At and above it, the rain stays unchanged, and the collected cloud water becomes raindrops.
        (s₁, s₂) = (sources(T_freeze - FT(1 / 1024)), sources(T_freeze - FT(1 / 2048)))
        @test 0 < s₂.∂ₜL_ice < 0.02 * (cloud.∂ₜL_col + rain.∂ₜL_col)
        @test s₁.∂ₜL_ice ≈ 2 * s₂.∂ₜL_ice rtol = 0.02
        for T_warm in (T_freeze, T_freeze + 1)
            s = sources(T_warm)
            @test s.∂ₜL_ice == s.∂ₜL_rim == s.∂ₜB_rim == 0
            @test s.∂ₜL_r == -s.∂ₜL_c && s.∂ₜN_r == s.∂ₜN_r_shedding > 0
            @test no_cloud(T_warm).∂ₜL_r == 0 && no_cloud(T_warm).∂ₜN_r == 0
        end

        # Everything freezes where the warming of the liquid absorbs its latent heat
        s = sources(T_freeze - 85)
        cold = P3.collected_liquid(liquid_ice_collisions, d_c, d_r, ice, ρₐ, T_freeze - 85, quadrature(FT))
        @test s.∂ₜL_ice == cold.cloud.∂ₜL_col + cold.rain.∂ₜL_col && s.∂ₜN_r_shedding == s.∂ₜL_rim_densification == 0
        @test s.∂ₜN_r ≈ -cold.rain.∂ₜN_col * N_r / d_r.Ñ

        # Without ice, nothing is collected
        no_ice = rimed_ice(params, FT(0), FT(0), FT(0), ρ_rim)
        @test all(iszero, sources(T; ice = no_ice)) && all(iszero, sources(T_freeze + 1; ice = no_ice))
    end

    # The reference integrates the outer integral adaptively over the same subintervals
    @testset "collected liquid matches an adaptive reference" begin
        # The arguments of `collected_liquid` in the float type `F`, with a quadrature rule of the order `order`
        function collisions(F, order)
            toml_dict = CP.create_toml_dict(F)
            (cloud, rain) = map(c -> CMP.ParticleCategory(c, toml_dict), (CMP.CloudLiquid, CMP.Rain))
            (params_F, rule_F) = (CMP.ParametersP3(F), quadrature(F, order))
            d_i = rimed_ice(params_F, F(1.2e-4), F(2.4e5), F(0.8), F(800); rule = rule_F)
            return (
                CMP.LiquidIceCollisions(params_F),
                SD.SizeDistribution(cloud, (; L = F(1e-3), N = F(1e8))),
                SD.SizeDistribution(rain, (; L = F(3e-4), N = F(1e4))),
                d_i, F(1.2), params_F.T_freeze - 5, rule_F,
            )
        end
        (collisions64, d_c, d_r, ice64, ρₐ64, T, rule64) = collisions(Float64, 32)
        regimes = regimes_of(ice64)
        ∂ₜV = P3.volumetric_collision_rate_integrand(regimes, ρₐ64)
        ρ′_rim = P3.compute_local_rime_density(collisions64, regimes, ρₐ64, T)
        N′_i = SD.size_distribution(ice64)
        ice_bounds = P3.velocity_integral_bounds(regimes, ice64, ∂ₜV.v_i; p = 1e-5)
        rates = P3.collected_liquid(collisions(FT, 16)...)
        for (d, species) in ((d_c, rates.cloud), (d_r, rates.rain))
            m_l(D) = SD.particle_mass(d.particle, D)
            liquid_integrals = P3.get_liquid_integrals(
                SD.size_distribution(d), ∂ₜV, m_l, ρ′_rim, SD.diameter_bounds(d, 1e-5), rule64,
            )
            (∂ₜN_col, ∂ₜL_col, ∂ₜB_col) = QGK.quadgk(D -> N′_i(D) * liquid_integrals(D), ice_bounds...; rtol = 1e-8)[1]
            @test species.∂ₜN_col ≈ ∂ₜN_col rtol = 1e-3
            @test species.∂ₜL_col ≈ ∂ₜL_col rtol = 1e-3
            @test species.∂ₜB_col ≈ ∂ₜB_col rtol = 1e-3
        end
    end

    # The limit of Musil (1970) applied to each diameter:
    # of the cloud water `u(D)` that it collects, a hailstone freezes at most `c(D) = heat_loss / heat_release D F_v(D)`.
    # All hailstones start to shed at a similar amount of cloud water,
    # so this limit has a sharper transition than the frozen fraction `(1 + W⁴)^(-1/4)` at the wetness `W`.
    @testset "frozen cloud water on hail matches the limit of each diameter" begin
        T = T_freeze - FT(10)
        no_rain = SD.SizeDistribution(raindrops, (; L = FT(0), N = FT(0)))
        hail = rimed_ice(params, FT(2e-3), FT(100), FT(0.99), FT(850))
        v_i = P3.ice_particle_terminal_velocity(regimes_of(hail), ρₐ)
        F_v = CO.ventilation_factor(params.vent, aps, v_i)
        (; heat_loss, heat_release) = P3.freezing_heat_budget(aps, tps, ρₐ, T)
        N′_i = SD.size_distribution(hail)
        ice_bounds = P3.velocity_integral_bounds(regimes_of(hail), hail, v_i; p = FT(1e-6))
        ∂ₜV = P3.volumetric_collision_rate_integrand(regimes_of(hail), ρₐ)
        ρ′_rim = P3.compute_local_rime_density(liquid_ice_collisions, regimes_of(hail), ρₐ, T)
        m_liq(D) = SD.particle_mass(droplets.particle, D)
        c(D) = heat_loss / heat_release * D * F_v(D)
        ∫(g) = QGK.quadgk(D -> N′_i(D) * g(D), ice_bounds...; rtol = 1e-4)[1]
        fractions = map(FT[2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3, 8e-3, 1.6e-2]) do L_c
            d_c = SD.SizeDistribution(droplets, (; L = L_c, N = FT(1e8)))
            (N′_c, bounds_c) = (SD.size_distribution(d_c), SD.diameter_bounds(d_c, FT(1e-5)))
            liquid_integrals = P3.get_liquid_integrals(N′_c, ∂ₜV, m_liq, ρ′_rim, bounds_c, quadrature(FT))
            u(D) = liquid_integrals(D)[2]  # the collected mass
            by_diameter = ∫(D -> min(u(D), c(D))) / ∫(u)
            s = P3.bulk_liquid_ice_collision_sources(
                processes, d_c, no_rain, hail, aps, tps, ρₐ, T, quadrature(FT),
            )
            bulk = s.∂ₜL_c_riming / s.∂ₜL_c
            @test bulk ≈ by_diameter atol = 0.1
            bulk
        end
        @test fractions[1] > 0.9 && fractions[end] < 0.5  # from dry to wet growth
    end

    # The freezing capacities follow from the ventilation integrals of the ice and of the bounded rain distribution
    @testset "frozen liquid matches the heat budgets of the ice and of the raindrops" begin
        T = T_freeze - FT(3)
        (L_c, N_c, L_r) = (FT(5e-4), FT(1e8), FT(1e-3))
        d_c = SD.SizeDistribution(droplets, (; L = L_c, N = N_c))
        (; heat_loss, heat_release) = P3.freezing_heat_budget(aps, tps, ρₐ, T)
        # The fall speed of the rain evaporation, a power law of the drop mass
        v_r(D) = evaporation.α * SD.particle_mass(raindrops.particle, D)^evaporation.β * sqrt(evaporation.ρ0 / ρₐ)
        F_r = CO.ventilation_factor((; aᵥ = evaporation.av, bᵥ = evaporation.bv), aps, v_r)
        ∫(g, bounds) = QGK.quadgk(g, bounds...; rtol = 1e-4)[1]
        # The mean mass of the rain is above or below its limits,
        # so the number of its size distribution differs from `N_r`
        for (L_ice, N_ice, N_r) in ((1e-3, 3e3, 20), (1e-3, 3e3, 1e7), (2e-4, 5e4, 20))
            d_i = rimed_ice(params, FT(L_ice), FT(N_ice), FT(0.5), FT(400))
            d_r = SD.SizeDistribution(raindrops, (; L = L_r, N = FT(N_r)))
            @test !isapprox(d_r.Ñ, d_r.N; rtol = 0.5)
            v_i = P3.ice_particle_terminal_velocity(regimes_of(d_i), ρₐ)
            F_i = CO.ventilation_factor(params.vent, aps, v_i)
            (N′_i, N′_r, D̄_r) = (SD.size_distribution(d_i), SD.size_distribution(d_r), 1 / SD.slope(d_r))
            ice_bounds = P3.velocity_integral_bounds(regimes_of(d_i), d_i, v_i; p = FT(1e-6))
            C_i = heat_loss / heat_release * ∫(D -> D * F_i(D) * N′_i(D), ice_bounds)
            C_r = heat_loss / heat_release * ∫(D -> D * F_r(D) * N′_r(D), (0, D̄_r, 5D̄_r, 30D̄_r))

            (; cloud, rain) = P3.collected_liquid(liquid_ice_collisions, d_c, d_r, d_i, ρₐ, T, quadrature(FT))
            at_least_one(W) = (1 + W^4)^(1 / 4)
            f_c = 1 / at_least_one((cloud.∂ₜL_col + rain.∂ₜL_col / (1 + rain.∂ₜL_col / C_r)) / C_i)
            f_r =
                1 / (
                    at_least_one(cloud.∂ₜL_col / C_i + rain.∂ₜL_col / (C_i + FT(N_ice) * C_r / d_r.Ñ)) +
                    rain.∂ₜL_col / C_r
                )
            s = P3.bulk_liquid_ice_collision_sources(
                processes, d_c, d_r, d_i, aps, tps, ρₐ, T, quadrature(FT),
            )
            @test s.∂ₜL_c_riming ≈ -f_c * cloud.∂ₜL_col rtol = 0.01
            @test s.∂ₜL_r_riming ≈ -f_r * rain.∂ₜL_col rtol = 0.01
            @test s.∂ₜN_r_riming ≈ -f_r * rain.∂ₜN_col * FT(N_r) / d_r.Ñ rtol = 0.01
        end
    end

    @testset "wet growth densifies the rime" begin
        # Graupel in much cloud water
        L_ice, N_ice = FT(1e-3), FT(300)
        L_c, N_c, L_r, N_r = FT(3e-3), FT(1e8), FT(3e-4), FT(1e4)
        T = T_freeze - FT(3)
        (; ρ_i, τ_wet) = params
        L_rim = L_ice * F_rim

        d_c = SD.SizeDistribution(droplets, (; L = L_c, N = N_c))
        d_r = SD.SizeDistribution(raindrops, (; L = L_r, N = N_r))
        collide(ice; T = T) =
            P3.bulk_liquid_ice_collision_sources(processes, d_c, d_r, ice, aps, tps, ρₐ, T, quadrature(FT))
        graupel = rimed_ice(params, L_ice, N_ice, F_rim, ρ_rim)
        # The densification acts in proportion to the wet growth, the part of the cloud water that does not freeze
        sources = collide(graupel)
        f_wet = 1 - sources.∂ₜL_c_riming / sources.∂ₜL_c
        @test 0.01 < f_wet < 1
        @test sources.∂ₜL_rim_densification ≈ f_wet * L_ice * (1 - F_rim) / τ_wet rtol = 1e-3
        @test sources.∂ₜB_rim_densification ≈ f_wet * (L_ice / ρ_i - L_rim / ρ_rim) / τ_wet rtol = 1e-3

        # Rime at least as dense as solid ice counts as solid ice, so the added rime has the density of solid ice
        for ρ_rim_high in (ρ_i, FT(1.02) * ρ_i)
            sources = collide(rimed_ice(params, L_ice, N_ice, F_rim, ρ_rim_high))
            @test sources.∂ₜL_rim_densification / sources.∂ₜB_rim_densification ≈ ρ_i rtol = 1e-3
        end

        # Densification needs freezing, so it vanishes at and above the freezing temperature
        for T_warm in (T_freeze, T_freeze + 1)
            warm = collide(graupel; T = T_warm)
            @test warm.∂ₜL_rim_densification == warm.∂ₜB_rim_densification == 0
        end
    end
end

function test_p3_ice_self_collection(FT)
    params = CMP.ParametersP3(FT)

    ρₐ = FT(1.2)
    qᵢ = FT(1e-4)
    Lᵢ = qᵢ * ρₐ
    Nᵢ = FT(2e5) * ρₐ
    F_rim = FT(0.8)
    ρ_rim = FT(800)

    ice = rimed_ice(params, Lᵢ, Nᵢ, F_rim, ρ_rim)

    @testset "ice self-collection rate" begin
        # Call the new ice self-collection parameterization
        rates = P3.ice_self_collection(ice, ρₐ, quadrature(FT))
        @test eltype(rates) == FT  # check type stability

        # Self-collection decreases the ice number
        @test rates.∂ₜN_ice < 0

        # Test edge case with virtually zero L_ice and N_ice
        rates_zero = P3.ice_self_collection(rimed_ice(params, FT(0), FT(0), F_rim, ρ_rim), ρₐ, quadrature(FT))
        @test rates_zero.∂ₜN_ice == 0

        # The triangle equals half the full square, which counts each unordered pair twice
        quad32 = P3.GaussLegendre(FT, 32)
        regimes = regimes_of(ice)
        rates32 = P3.ice_self_collection(ice, ρₐ, quad32)
        N′_i = SD.size_distribution(ice)
        v_i = P3.ice_particle_terminal_velocity(regimes, ρₐ)
        bnds = P3.velocity_integral_bounds(regimes, ice, v_i; p = eps(FT))
        r(D) = sqrt(P3.ice_area(regimes, D) / π)  # effective radius
        square = P3.integrate(
            D₁ -> begin
                v₁ = v_i(D₁)
                collision_rate = D₂ -> π * (r(D₁) + r(D₂))^2 * abs(v₁ - v_i(D₂)) * N′_i(D₂)
                # Split the inner integral at D₂ = D₁, where |v₁ - v(D₂)| is not smooth
                inner =
                    P3.integrate(collision_rate, (first(bnds), D₁), quad32) +
                    P3.integrate(collision_rate, (D₁, last(bnds)), quad32)
                N′_i(D₁) * inner
            end,
            bnds, quad32,
        )
        @test rates32.∂ₜN_ice ≈ -square / 2 rtol = 5e-3
    end
end

function test_p3_number_tendencies_with_bounded_number(FT)
    params = CMP.ParametersP3(FT)
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    quad = P3.GaussLegendre(FT, 12)
    ρₐ = FT(1.2)
    T = params.T_freeze + FT(2)
    Lᵢ = FT(1e-4) * ρₐ
    F_rim, ρ_rim = FT(0.5), FT(500)
    (; m_min, m_max) = ice_category(params).limits

    @testset "Number tendencies scale with the prognostic number ($label)" for (label, Nᵢ) in (
        ("too few particles", Lᵢ / m_max / 10),
        ("too many particles", Lᵢ / m_min * 10),
    )
        ice = rimed_ice(params, Lᵢ, Nᵢ, F_rim, ρ_rim)
        ice_bounded = rimed_ice(params, Lᵢ, ice.Ñ, F_rim, ρ_rim)
        @test ice.Ñ != Nᵢ

        # Melting removes mass and prognostic number at one fractional rate
        melt = P3.ice_melt(params.vent, ice, aps, tps, ρₐ, T, quadrature(FT))
        f_melt = -melt.∂ₜL_ice / Lᵢ
        @test melt.∂ₜN_ice / Nᵢ ≈ -f_melt rtol = 16 * eps(FT)
        Δt = FT(0.99) / f_melt
        @test Nᵢ + Δt * melt.∂ₜN_ice ≥ 0

        # Self-collection removes the prognostic number at the fractional rate of the distribution
        agg = P3.ice_self_collection(ice, ρₐ, quadrature(FT))
        agg_bounded = P3.ice_self_collection(ice_bounded, ρₐ, quadrature(FT))
        f_agg = -agg_bounded.∂ₜN_ice / ice.Ñ
        @test agg.∂ₜN_ice / Nᵢ ≈ -f_agg rtol = 16 * eps(FT)
        Δt = FT(0.99) / f_agg
        @test Nᵢ + Δt * agg.∂ₜN_ice ≥ 0
        # A rate of the bounded number would remove more number than exists
        if Nᵢ < ice.Ñ
            @test Nᵢ + Δt * agg_bounded.∂ₜN_ice < 0
        end
    end
end

function test_p3_rain_inner(FT)
    @testset "P3 rain inner (N, M, B) + cross-section coeffs" begin
        params = CMP.ParametersP3(FT)
        vel = CMP.Chen2022VelType(FT)
        raindrops = CMP.ParticleCategory(CMP.Rain, FT)
        ρₐ = FT(1)
        ρ_w = raindrops.particle.ρ
        p = FT(1e-5)
        m_liq(D) = ρ_w * π / 6 * D^3
        rtol = FT(5e-3)
        qrtol = FT == Float64 ? FT(1e-12) : FT(1e-7)
        Brtol = FT(1e-2)
        v_l = CO.particle_terminal_velocity(vel.rain, ρₐ)
        for (L_ice, N_ice, F_rim, ρ_rim) in (
                (1e-3, 1e6, 0.5, 500),
                (1e-2, 1e8, 0.95, 800),
                (1e-5, 1e4, 0.0, 200),
            ),
            (L_r, N_r) in ((1e-6, 1e4), (1e-4, 1e3), (2e-3, 5e2))

            ice = rimed_ice(params, FT(L_ice), FT(N_ice), FT(F_rim), FT(ρ_rim))
            d_r = SD.SizeDistribution(raindrops, (; L = FT(L_r), N = FT(N_r)))
            N′_r = SD.size_distribution(d_r)
            ∂ₜV = P3.volumetric_collision_rate_integrand(regimes_of(ice), ρₐ)
            ρ′_rim = P3.compute_local_rime_density(CMP.LiquidIceCollisions(params), regimes_of(ice), ρₐ, FT(270))
            D_min, D_max = bnds = SD.diameter_bounds(d_r, p)
            D_max > D_min || continue
            rn = P3.get_liquid_integrals(N′_r, ∂ₜV, m_liq, ρ′_rim, bnds, P3.ChebyshevGauss(FT, 40))
            v_i = P3.ice_particle_terminal_velocity(regimes_of(ice), ρₐ)
            for Dᵢ in FT.(10 .^ range(-5, -2; length = 5))
                vi = v_i(Dᵢ)
                Dstar = P3.crossover_diameter(vi, v_l, D_min, D_max)

                # N, M, B: quadrature split at the crossing vs adaptive reference
                Nc, Mc, Bc = rn(Dᵢ)
                σ(D) = P3.collision_cross_section_ice_liquid(regimes_of(ice), Dᵢ, D)
                gN(D) = σ(D) * abs(vi - v_l(D)) * N′_r(D)
                Nref = QGK.quadgk(gN, D_min, Dstar, D_max; rtol = qrtol)[1]
                Mref = QGK.quadgk(D -> gN(D) * m_liq(D), D_min, Dstar, D_max; rtol = qrtol)[1]
                @test isapprox(Nc, Nref; rtol)
                @test isapprox(Mc, Mref; rtol)
                Bref = QGK.quadgk(D -> gN(D) * m_liq(D) / ρ′_rim(Dᵢ, D), D_min, Dstar, D_max; rtol = qrtol)[1]
                @test isapprox(Bc, Bref; rtol = Brtol)

                # smoke test: collision cross section has form: `π(rᵢ + Dₗ/2)²`, with rᵢ derived from `P3.ice_area`
                rᵢ = sqrt(P3.ice_area(regimes_of(ice), Dᵢ) / FT(π))
                K = P3.collision_cross_section_ice_liquid_coeffs(regimes_of(ice), Dᵢ)
                @test K == P3.collision_cross_section_ice_liquid_coeffs(rᵢ)
                @test evalpoly(Dstar, K) ≈ FT(π) * (rᵢ + Dstar / 2)^2
                @test evalpoly(D_max, K) ≈ FT(π) * (rᵢ + D_max / 2)^2
            end
        end
    end

    @testset "P3 crossover diameter ForwardDiff" begin
        vel = CMP.Chen2022VelType(FT)
        v_l = CO.particle_terminal_velocity(vel.rain, FT(1))
        D_min, D_max = FT(1e-5), FT(5e-3)
        # Check that the crossover diameter is differentiable
        v_tgt = (v_l(D_min) + v_l(D_max)) / 2
        dDstar_bisect = FD.derivative(
            vt -> P3.crossover_diameter(vt, v_l, D_min, D_max), v_tgt,
        )
        @test isfinite(dDstar_bisect)            # frozen-root: == 0
        Dstar = P3.crossover_diameter(v_tgt, v_l, D_min, D_max)
        vlp = FD.derivative(v_l, Dstar)          # v_l′ elementary, AD-clean
        @test isfinite(vlp) && vlp > 0
        # Check that it matches a numerical derivative
        if FT == Float64
            hv = abs(v_tgt) * FT(1e-6)
            dDstar_fd =
                (
                    P3.crossover_diameter(v_tgt + hv, v_l, D_min, D_max) -
                    P3.crossover_diameter(v_tgt - hv, v_l, D_min, D_max)
                ) /
                (2hv)
            @test isapprox(dDstar_fd, inv(vlp); rtol = FT(1e-3))
        end
    end

    @testset "P3 crossover diameter at the bracket ends (v_i outside band)" begin
        vel = CMP.Chen2022VelType(FT)
        v_l = CO.particle_terminal_velocity(vel.rain, FT(1))
        D_min, D_max = FT(1e-5), FT(5e-3)
        # v_i far below v_l(D_min) ⇒ D* = D_min ; far above ⇒ D* = D_max.
        @test P3.crossover_diameter(FT(-1), v_l, D_min, D_max) == D_min
        @test P3.crossover_diameter(FT(1e6), v_l, D_min, D_max) == D_max
        # An interior target lands strictly inside the bracket.
        v_mid = (v_l(D_min) + v_l(D_max)) / 2
        Dstar = P3.crossover_diameter(v_mid, v_l, D_min, D_max)
        @test D_min <= Dstar <= D_max
        @test isapprox(v_l(Dstar), v_mid; rtol = FT(1e-4))
    end
end

function test_local_rime_density_wet_growth_limit(FT)
    params = CMP.ParametersP3(FT)
    ρ_rim_local = params.ρ_rim_local
    T_freeze = FT(params.T_freeze)
    ρ_ice = ρ_rim_local(FT(12))
    ρ_lowest = ρ_rim_local(FT(1))
    # The local rime density at a given velocity difference
    free(T°C, v, Dₗ) =
        P3.rime_density_at(P3.CollisionRimeDensity(ρ_rim_local, T°C, identity, identity), v, Dₗ)

    Dₗs = FT[0, 1e-6, 20e-6, 200e-6, 3e-3]
    vs = FT[0, 1e-2, 1e-1, 1, 5, 20]
    T°Cs = FT[-40, -10, -4.2, -1, -1e-3, -1e-4, 0, 1e-4, 1, 5]

    @testset "local rime density reaches the wet-growth limit" begin
        @testset "finite and inside the parameterization's range everywhere" begin
            for T°C in T°Cs, v in vs, Dₗ in Dₗs
                ρ′ = free(T°C, v, Dₗ)
                @test isfinite(ρ′)
                @test ρ_lowest ≤ ρ′ ≤ ρ_ice
            end
        end

        @testset "the melting point and above return the wet-growth limit" begin
            for T°C in FT[0, 1e-4, 1, 5], v in vs, Dₗ in Dₗs
                @test free(T°C, v, Dₗ) === ρ_ice
            end
        end

        @testset "densifies toward solid ice as the supercooling vanishes" begin
            for v in FT[1e-2, 1, 5], Dₗ in FT[1e-6, 20e-6, 200e-6]
                @test issorted([free(T°C, v, Dₗ) for T°C in FT[-40, -20, -10, -1, -1e-3, 0]])
            end
        end

        # The discarded branch divides by zero at the melting point
        @testset "no non-finite value or partial through ForwardDiff" begin
            for v in vs, Dₗ in Dₗs, Δ in FT[-10, -1, -1e-3, 0, 1]
                f(t) = free(t - T_freeze, v, Dₗ)
                @test isfinite(f(T_freeze + Δ))
                @test isfinite(FD.derivative(f, T_freeze + Δ))
            end
        end
    end
end

@testset "P3 tests ($FT)" for FT in (Float64, Float32)
    # state creation
    test_p3_particles(FT)
    test_ice_distribution(FT)

    # numerics
    test_thresholds_solver(FT)
    test_shape_solver(FT)
    test_smooth_slope_law(FT)
    test_numerical_integrals(FT)

    # velocity
    test_particle_terminal_velocities(FT)
    test_bulk_terminal_velocities(FT)
    test_velocities_from_nonphysical_prognostic(FT)

    # processes
    test_p3_het_freezing(FT)
    test_p3_melting(FT)

    # bulk liquid-ice collisions and related processes
    test_p3_bulk_liquid_ice_collisions(FT)
    test_p3_ice_self_collection(FT)
    test_p3_number_tendencies_with_bounded_number(FT)
    test_p3_rain_inner(FT)
    test_local_rime_density_wet_growth_limit(FT)
end
nothing
