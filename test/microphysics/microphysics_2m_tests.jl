import Test as TT

import ClimaParams as CP

import CloudMicrophysics as CM
import CloudMicrophysics.ThermodynamicsInterface as TDI
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Common as CMC
import CloudMicrophysics.Microphysics2M as CM2
import CloudMicrophysics.P3Scheme as P3
import CloudMicrophysics.DistributionTools as DT
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.TerminalVelocities as TV

import QuadGK as QGK
import SpecialFunctions as SF
import ForwardDiff as FD
import CloudMicrophysics.Utilities as UT

# The `n`-th moment in the drop mass `m` of the number `N` of drops,
# with a distribution `∝ m^ν exp(-B m^μ)` in `m`, Eq. (82) of SB2006
mass_moment(ν, μ, B, N, n) = N * B^(-n / μ) * SF.gamma((ν + 1 + n) / μ) / SF.gamma((ν + 1) / μ)

function test_microphysics2M(FT)

    # Different 2-moment autoconversion and accretion parameters
    KK2000 = CMP.KK2000(FT)
    B1994 = CMP.B1994(FT)
    TC1980 = CMP.TC1980(FT)
    LD2004 = CMP.LD2004(FT)
    VarTSc = CMP.VarTimescaleAcnv(FT)

    # Seifert and Beheng 2006 parameters
    override_file = joinpath(
        pkgdir(CM), "src", "parameters", "toml", "SB2006_paper.toml",
    )
    toml_dict = CP.create_toml_dict(FT; override_file)
    SB2006 = CMP.SB2006(toml_dict)
    cloud = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain = CMP.ParticleCategory(CMP.Rain, toml_dict)
    # raindrops that fall with the terminal velocity law `vel`
    rain_with(vel) = CMP.ParticleCategory(CMP.Rain, toml_dict; terminal_velocity = vel)

    # Thermodynamics and air properties parameters
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)

    # Terminal velocity parameters
    STVel = CMP.StokesRegimeVelType(FT)
    SB2006Vel = CMP.SB2006VelType(FT)
    Chen2022Vel = CMP.Chen2022VelTypeRain(FT)

    TT.@testset "2M_microphysics - unit tests" begin

        ρ = FT(1)

        # no reference data available - checking if callable and not NaN
        q_lcl = FT(0.5e-3)
        q_rai = FT(1e-6)
        N_d = FT(1e8)

        TT.@test !isnan(CM2.accretion(KK2000, q_lcl, q_rai, ρ))
        TT.@test !isnan(CM2.accretion(B1994, q_lcl, q_rai, ρ))
        TT.@test !isnan(CM2.accretion(TC1980, q_lcl, q_rai))

        # output should be zero if either q_liq or q_rai are zero
        q_lcl = FT(0)
        q_rai = FT(1e-6)

        TT.@test CM2.conv_q_lcl_to_q_rai(KK2000, q_lcl, ρ, N_d) == FT(0)
        TT.@test CM2.conv_q_lcl_to_q_rai(B1994, q_lcl, ρ, N_d) == FT(0)
        TT.@test CM2.conv_q_lcl_to_q_rai(TC1980, q_lcl, ρ, N_d) == FT(0)
        TT.@test CM2.conv_q_lcl_to_q_rai(LD2004, q_lcl, ρ, N_d) == FT(0)
        TT.@test CM2.accretion(KK2000, q_lcl, q_rai, ρ) == FT(0)
        TT.@test CM2.accretion(B1994, q_lcl, q_rai, ρ) == FT(0)
        TT.@test CM2.accretion(TC1980, q_lcl, q_rai) == FT(0)

        q_lcl = FT(0.5e-3)
        q_rai = FT(0)
        TT.@test CM2.accretion(KK2000, q_lcl, q_rai, ρ) == FT(0)
        TT.@test CM2.accretion(B1994, q_lcl, q_rai, ρ) == FT(0)
        TT.@test CM2.accretion(TC1980, q_lcl, q_rai) == FT(0)

        # far from threshold points, autoconversion with and without smooth transition should
        # be approximately equal
        q_lcl = FT(0.5e-3)
        TT.@test CM2.conv_q_lcl_to_q_rai(B1994, q_lcl, ρ, N_d, true) ≈
                 CM2.conv_q_lcl_to_q_rai(B1994, q_lcl, ρ, N_d, false) rtol = 0.2
        TT.@test CM2.conv_q_lcl_to_q_rai(TC1980, q_lcl, ρ, N_d, true) ≈
                 CM2.conv_q_lcl_to_q_rai(TC1980, q_lcl, ρ, N_d, false) rtol =
            0.2
        TT.@test CM2.conv_q_lcl_to_q_rai(LD2004, q_lcl, ρ, N_d, true) ≈
                 CM2.conv_q_lcl_to_q_rai(LD2004, q_lcl, ρ, N_d, false) rtol =
            0.2

    end

    TT.@testset "2M_microphysics - compare with Wood_2005" begin

        ρ = FT(1)
        q_lcl = FT(0.5e-3)
        N_d = FT(1e8)

        # compare with Wood 2005 Fig 1 panel a
        function compare(scheme, input, output; eps = 0.1)
            TT.@test CM2.conv_q_lcl_to_q_rai(scheme, input * FT(1e-3), ρ, N_d) ≈
                     output atol = eps * output
        end
        compare(KK2000, FT(0.03138461538461537), FT(2.636846054348105e-12))
        compare(KK2000, FT(0.8738461538461537), FT(9.491665962977648e-9))
        compare(
            B1994,
            FT(0.13999999999999999),
            FT(4.584323122458155e-12),
            eps = 1,
        )
        compare(
            B1994,
            FT(0.9000000000000006),
            FT(5.4940586176564715e-8),
            eps = 1,
        )
        compare(TC1980, FT(0.2700000000000001), FT(3.2768635256661366e-8))
        compare(TC1980, FT(0.9000000000000006), FT(5.340418612468997e-7))
        compare(LD2004, FT(0.3700000000000002), FT(8.697439193234471e-9))
        compare(LD2004, FT(0.9000000000000006), FT(1.1325570516983242e-7))

        # compare with Wood 2005 Fig 1 panel b
        function compare_Nd(scheme, input, output; eps = 0.1)
            TT.@test CM2.conv_q_lcl_to_q_rai(
                scheme,
                q_lcl,
                ρ,
                input * FT(1e6),
            ) ≈ output atol = eps * output
        end
        compare_Nd(KK2000, FT(16.13564081404141), FT(6.457285532394289e-8))
        compare_Nd(KK2000, FT(652.093931356625), FT(8.604011482409198e-11))
        compare_Nd(B1994, FT(14.47851799831075), FT(4.2829062386778675e-7))
        compare_Nd(B1994, FT(693.0425211336465), FT(6.076294746898778e-12))
        compare_Nd(TC1980, FT(13.658073017575544), FT(2.7110779872658386e-7))
        compare_Nd(TC1980, FT(205.0970632305975), FT(1.0928660431622176e-7))
        compare_Nd(LD2004, FT(15.122629721719655), FT(1.1647783461546477e-7))
        compare_Nd(
            LD2004,
            FT(149.01220754857331),
            FT(1.3917890403908125e-8),
            eps = 1,
        )

    end

    # 2M_microphysics - Seifert and Beheng 2006 double moment scheme tests
    TT.@testset "Seifert and Beheng 2006 - PDF parameters limiting behavior" begin
        N = 0.0
        q = 0.0
        ρₐ = 1.2
        # limited rain drop size distribution
        params = CM2.pdf_rain_parameters(SB2006.pdf_r, q, ρₐ, N)
        TT.@test all(iszero, params)
        n = CM2.size_distribution(SB2006.pdf_r, q, ρₐ, N)
        TT.@test all(iszero, (n(0), n(0.1), n(Inf)))
        bnds = CM2.get_size_distribution_bounds(SB2006.pdf_r, q, ρₐ, N)
        TT.@test all(iszero, bnds)
        # cloud drop size distribution
        logA, logB = CM2.log_pdf_cloud_parameters_mass(SB2006.pdf_c, q, ρₐ, N)
        TT.@test logA == -Inf
        TT.@test logB == Inf
        A, B = CM2.pdf_cloud_parameters_mass(SB2006.pdf_c, q, ρₐ, N)
        TT.@test A == 0
        TT.@test B == Inf
        n = CM2.size_distribution(SB2006.pdf_c, q, ρₐ, N)
        TT.@test all(iszero, (n(0), n(0.1), n(Inf)))
    end
    TT.@testset "bounded mean raindrop mass - Seifert and Beheng 2006" begin
        ρ = FT(1.2)
        (; xr_min, xr_max, ρw) = SB2006.pdf_r
        for N_rai in (FT(1e-2), FT(1e1), FT(1e3), FT(1e5), FT(1e8)), q_rai in (FT(1e-6), FT(1e-4), FT(1e-2))
            (; N₀r, Dr_mean, xr_mean) = CM2.pdf_rain_parameters(SB2006.pdf_r, q_rai, ρ, N_rai)
            TT.@test xr_min * (1 - 4eps(FT)) <= xr_mean <= xr_max * (1 + 4eps(FT))
            # the distribution holds the rain mass
            number = N₀r * Dr_mean
            TT.@test FT(π) * ρw * number * Dr_mean^3 ≈ ρ * q_rai rtol = 16eps(FT)
            TT.@test number ≈ ρ * q_rai / xr_mean rtol = 16eps(FT)
            within_bounds = xr_min <= ρ * q_rai / N_rai <= xr_max
            TT.@test !within_bounds || isapprox(number, N_rai; rtol = 16eps(FT))
        end
    end

    TT.@testset "bounded mean cloud droplet mass - Seifert and Beheng 2006" begin
        ρ = FT(1.2)
        (; xc_min, xc_max) = SB2006.pdf_c
        for N_lcl in (FT(1e2), FT(1e6), FT(1e8), FT(1e12)), q_lcl in (FT(1e-8), FT(1e-5), FT(1e-3))
            # the distribution holds the cloud mass
            n = CM2.size_distribution(SB2006.pdf_c, q_lcl, ρ, N_lcl)
            k_m = FT(π) * SB2006.pdf_c.ρw / 6
            x̄ = clamp(ρ * q_lcl / N_lcl, xc_min, xc_max)
            D̄ = cbrt(x̄ / k_m)
            mass = QGK.quadgk(D -> k_m * D^3 * n(D), 0, 100 * D̄)[1]
            TT.@test mass ≈ ρ * q_lcl rtol = 1e-4
            # its number is the bounded number, which is the state number within the bounds
            number = QGK.quadgk(n, 0, 100 * D̄)[1]
            N̄_lcl = CM2.bounded_number(SB2006.pdf_c, q_lcl, ρ, N_lcl)
            TT.@test number ≈ ρ * q_lcl / x̄ rtol = 1e-4
            TT.@test N̄_lcl ≈ ρ * q_lcl / x̄ rtol = 8eps(FT)
            within_bounds = xc_min <= ρ * q_lcl / N_lcl <= xc_max
            TT.@test !within_bounds || isapprox(N̄_lcl, N_lcl; rtol = 8eps(FT))
        end
    end

    # Outside the bounds of the mean mass, the rates of a state are those of the bounded distribution, with its number
    # N̄, except that the number sinks act on the particles of the state: ∂ₜN = (N / N̄) ∂ₜN̄.
    TT.@testset "number rule outside the bounds of the mean mass" begin
        ρ = FT(1)
        (q_lcl, q_rai) = (FT(1e-3), FT(1e-4))
        # cloud droplets above xc_max and below xc_min
        for N_lcl in (FT(1e5), FT(1e12))
            N̄_lcl = CM2.bounded_number(SB2006.pdf_c, q_lcl, ρ, N_lcl)
            f_N = N_lcl / N̄_lcl
            TT.@test !isapprox(f_N, 1; rtol = 0.1)
            au = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, q_lcl, q_rai, ρ, N_lcl)
            au_b = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, q_lcl, q_rai, ρ, N̄_lcl)
            TT.@test au.dq_rai_dt ≈ au_b.dq_rai_dt rtol = 1e-5
            TT.@test au.dN_rai_dt ≈ au_b.dN_rai_dt rtol = 1e-5
            TT.@test au.dN_lcl_dt ≈ f_N * au_b.dN_lcl_dt rtol = 1e-5
            sc = CM2.cloud_liquid_self_collection(SB2006.acnv, SB2006.pdf_c, q_lcl, ρ, N_lcl, au.dN_lcl_dt)
            sc_b = CM2.cloud_liquid_self_collection(SB2006.acnv, SB2006.pdf_c, q_lcl, ρ, N̄_lcl, au_b.dN_lcl_dt)
            TT.@test sc + au.dN_lcl_dt ≈ f_N * (sc_b + au_b.dN_lcl_dt) rtol = 1e-5
            ac = CM2.accretion(SB2006, q_lcl, q_rai, ρ, N_lcl)
            ac_b = CM2.accretion(SB2006, q_lcl, q_rai, ρ, N̄_lcl)
            TT.@test ac.dq_rai_dt ≈ ac_b.dq_rai_dt rtol = 1e-5
            TT.@test ac.dN_lcl_dt ≈ f_N * ac_b.dN_lcl_dt rtol = 1e-5
        end
        # raindrops below xr_min and above xr_max
        (T, q_tot) = (FT(288), FT(5e-3))
        for N_rai in (FT(1e8), FT(1e-1))
            N̄_rai = CM2.bounded_number(SB2006.pdf_r, q_rai, ρ, N_rai)
            f_N = N_rai / N̄_rai
            TT.@test !isapprox(f_N, 1; rtol = 0.1)
            sc = CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, q_rai, ρ, N_rai)
            sc_b = CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, q_rai, ρ, N̄_rai)
            TT.@test sc ≈ f_N * sc_b rtol = 1e-5
            ev = CM2.rain_evaporation(SB2006, aps, tps, q_tot, FT(0), FT(0), q_rai, FT(0), ρ, N_rai, T)
            ev_b = CM2.rain_evaporation(SB2006, aps, tps, q_tot, FT(0), FT(0), q_rai, FT(0), ρ, N̄_rai, T)
            TT.@test ev.∂ₜq_rai < 0
            TT.@test ev.∂ₜq_rai ≈ ev_b.∂ₜq_rai rtol = 1e-5
            TT.@test ev.∂ₜρn_rai ≈ f_N * ev_b.∂ₜρn_rai rtol = 1e-5
        end
    end

    # Mass without number: the rates are those of the bounded distribution with the largest mean mass,
    # continuous as the number goes to zero, and the number sinks vanish with the number.
    TT.@testset "rates without number" begin
        ρ = FT(1)
        (q_lcl, q_rai, q_tot, T) = (FT(1e-3), FT(1e-4), FT(5e-3), FT(288))
        for N in (FT(0), floatmin(FT), FT(1e-20))
            au = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, q_lcl, q_rai, ρ, N)
            au_0 = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, q_lcl, q_rai, ρ, FT(1e-20))
            TT.@test au.dq_rai_dt > 0
            TT.@test au.dq_rai_dt ≈ au_0.dq_rai_dt rtol = 1e-5
            TT.@test au.dN_rai_dt > 0
            TT.@test au.dN_rai_dt ≈ au_0.dN_rai_dt rtol = 1e-5
            TT.@test -1e-10 * au.dN_rai_dt <= au.dN_lcl_dt <= 0
            sc = CM2.cloud_liquid_self_collection(SB2006.acnv, SB2006.pdf_c, q_lcl, ρ, N, au.dN_lcl_dt)
            TT.@test -1e-10 * au.dN_rai_dt <= sc + au.dN_lcl_dt <= 0
            ac = CM2.accretion(SB2006, q_lcl, q_rai, ρ, N)
            TT.@test ac.dq_rai_dt > 0 && -1e-10 * ac.dq_rai_dt / SB2006.pdf_c.xc_min <= ac.dN_lcl_dt <= 0
            TT.@test CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, q_rai, ρ, N) <= 0
            ev = CM2.rain_evaporation(SB2006, aps, tps, q_tot, FT(0), FT(0), q_rai, FT(0), ρ, N, T)
            ev_0 = CM2.rain_evaporation(SB2006, aps, tps, q_tot, FT(0), FT(0), q_rai, FT(0), ρ, FT(1e-20), T)
            TT.@test ev.∂ₜq_rai < 0
            TT.@test ev.∂ₜq_rai ≈ ev_0.∂ₜq_rai rtol = 1e-5
            TT.@test ev.∂ₜρn_rai <= 0 && ev.∂ₜρn_rai ≥ 1e-10 * ev.∂ₜq_rai / SB2006.pdf_r.xr_min
            fall_speeds(category, q, N) = TV.terminal_velocity(SD.SizeDistribution(category, (; L = ρ * q, N)), ρ)
            for (category, q) in ((rain_with(SB2006Vel), q_rai), (cloud, q_lcl))
                (v, v_small) = (fall_speeds(category, q, N), fall_speeds(category, q, FT(1e-20)))
                TT.@test all(>(0), v) && all(isapprox.(values(v), values(v_small); rtol = 1e-5))
            end
        end
        # at a number of zero, the number sinks are zero
        TT.@test CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, q_lcl, q_rai, ρ, FT(0)).dN_lcl_dt == 0
        TT.@test CM2.accretion(SB2006, q_lcl, q_rai, ρ, FT(0)).dN_lcl_dt == 0
        TT.@test CM2.cloud_liquid_self_collection(SB2006.acnv, SB2006.pdf_c, q_lcl, ρ, FT(0), FT(0)) == 0
        TT.@test CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, q_rai, ρ, FT(0)) == 0
        TT.@test CM2.rain_evaporation(SB2006, aps, tps, q_tot, FT(0), FT(0), q_rai, FT(0), ρ, FT(0), T).∂ₜρn_rai == 0
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 autoconversion and cloud liquid self-collection" begin
        #setup
        ρ = FT(1)
        q_lcl = FT(0.5e-3)
        N_lcl = FT(1e8)
        q_rai = FT(1e-6)

        (; kcc, x_star, ρ0) = SB2006.acnv
        (; νc) = SB2006.pdf_c

        #action
        au = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, q_lcl, q_rai, ρ, N_lcl)
        sc = CM2.cloud_liquid_self_collection(SB2006.acnv, SB2006.pdf_c, q_lcl, ρ, N_lcl, au.dN_lcl_dt)
        au_sc = CM2.autoconversion_and_cloud_liquid_self_collection(SB2006, q_lcl, q_rai, ρ, N_lcl)

        Lc = ρ * q_lcl
        Lr = ρ * q_rai
        xc = min(x_star, Lc / N_lcl)
        τ = Lr / (Lc + Lr)
        ϕ_au = 400 * τ^0.7 * (1 - τ^0.7)^3
        dqrdt_au =
            kcc / 20 / x_star * (νc + 2) * (νc + 4) / (νc + 1)^2 *
            Lc^2 *
            xc^2 *
            (1 + ϕ_au / (1 - τ)^2) *
            (ρ0 / ρ) / ρ
        dqcdt_au = -dqrdt_au
        dNcdt_au = 2 / x_star * ρ * dqcdt_au
        dNrdt_au = -0.5 * dNcdt_au
        dNcdt_sc =
            -kcc * (νc + 2) / (νc + 1) * (ρ0 / ρ) * Lc^2 - au.dN_lcl_dt

        #test
        TT.@test au isa CM2.LclRaiRates
        TT.@test au.dq_lcl_dt ≈ dqcdt_au rtol = 1e-6
        TT.@test au.dq_rai_dt ≈ dqrdt_au rtol = 1e-6
        TT.@test au.dN_lcl_dt ≈ dNcdt_au rtol = 1e-6
        TT.@test au.dN_rai_dt ≈ dNrdt_au rtol = 1e-6
        TT.@test sc ≈ dNcdt_sc rtol = 1e-6
        TT.@test au_sc isa NamedTuple
        TT.@test au_sc.au.dq_lcl_dt ≈ dqcdt_au rtol = 1e-6
        TT.@test au_sc.au.dq_rai_dt ≈ dqrdt_au rtol = 1e-6
        TT.@test au_sc.au.dN_lcl_dt ≈ dNcdt_au rtol = 1e-6
        TT.@test au_sc.au.dN_rai_dt ≈ dNrdt_au rtol = 1e-6
        TT.@test au_sc.sc ≈ dNcdt_sc rtol = 1e-6

        #action
        au = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, FT(0), FT(0), ρ, N_lcl)
        sc = CM2.cloud_liquid_self_collection(SB2006.acnv, SB2006.pdf_c, FT(0), ρ, N_lcl, au.dN_lcl_dt)
        au_sc = CM2.autoconversion_and_cloud_liquid_self_collection(SB2006, FT(0), FT(0), ρ, N_lcl)

        #test
        TT.@test au.dq_lcl_dt ≈ FT(0) atol = eps(FT)
        TT.@test au.dq_rai_dt ≈ FT(0) atol = eps(FT)
        TT.@test au.dN_lcl_dt ≈ FT(0) atol = eps(FT)
        TT.@test au.dN_rai_dt ≈ FT(0) atol = eps(FT)
        TT.@test sc ≈ FT(0) atol = eps(FT)
        TT.@test au_sc.au.dq_lcl_dt ≈ FT(0) atol = eps(FT)
        TT.@test au_sc.au.dq_rai_dt ≈ FT(0) atol = eps(FT)
        TT.@test au_sc.au.dN_lcl_dt ≈ FT(0) atol = eps(FT)
        TT.@test au_sc.au.dN_rai_dt ≈ FT(0) atol = eps(FT)
        TT.@test au_sc.sc ≈ FT(0) atol = eps(FT)
    end

    # little cloud in much rain, where τ^a is close to one
    TT.@testset "2M_microphysics - autoconversion where most of the liquid is rain" begin
        (; acnv, pdf_c) = SB2006
        ρ = FT(1.2)
        for q_lcl in FT[1e-9, 1e-7, 1e-5]
            (q_c, q_r, N_lcl) = (q_lcl, FT(1e-2), FT(1e6))
            (L_c, L_r) = ρ .* big.((q_c, q_r))
            τᵃ = (L_r / (L_c + L_r))^big(acnv.a)
            ϕ_au = acnv.A * τᵃ * (1 - τᵃ)^big(acnv.b)
            x̄ = L_c / CM2.bounded_number(pdf_c, q_c, ρ, N_lcl)
            factor = big(acnv.kcc) / 20 * (pdf_c.νc + 2) * (pdf_c.νc + 4) / (pdf_c.νc + 1)^2 * acnv.ρ0 / ρ
            s = min(acnv.x_star, x̄) / big(acnv.x_star)
            au = CM2.autoconversion(acnv, pdf_c, q_c, q_r, ρ, N_lcl)
            TT.@test au.dN_rai_dt ≈ factor * s^2 * (L_c^2 + ϕ_au * (L_c + L_r)^2) rtol = 32eps(FT)
        end
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 accretion" begin
        #setup
        ρ = FT(1.1)
        q_lcl = FT(0.5e-3)
        N_lcl = FT(1e8)
        q_rai = FT(1e-6)
        N_rai = FT(1e4)

        (; kcr, ρ0) = SB2006.accr

        #action
        ac = CM2.accretion(SB2006, q_lcl, q_rai, ρ, N_lcl)

        Lc = ρ * q_lcl
        Lr = ρ * q_rai
        xc = Lc / N_lcl
        τ = Lr / (Lc + Lr)
        ϕ_ac = (τ / (τ + 5e-5))^4

        dqrdt_ac = kcr * Lc * Lr * ϕ_ac * sqrt(ρ0 / ρ) / ρ
        dqcdt_ac = -dqrdt_ac
        dNcdt_ac = 1 / xc * ρ * dqcdt_ac
        dNrdt_ac = FT(0)

        #test
        TT.@test ac isa CM2.LclRaiRates
        TT.@test ac.dq_lcl_dt ≈ dqcdt_ac rtol = FT(1e-6)
        TT.@test ac.dq_rai_dt ≈ dqrdt_ac rtol = FT(1e-6)
        TT.@test ac.dN_lcl_dt ≈ dNcdt_ac rtol = FT(1e-6)
        TT.@test ac.dN_rai_dt ≈ dNrdt_ac rtol = FT(1e-6)

        #action
        ac = CM2.accretion(SB2006, FT(0), FT(0), ρ, N_lcl)

        #test
        TT.@test ac.dq_lcl_dt ≈ FT(0) atol = eps(FT)
        TT.@test ac.dq_rai_dt ≈ FT(0) atol = eps(FT)
        TT.@test ac.dN_lcl_dt ≈ FT(0) atol = eps(FT)
        TT.@test ac.dN_rai_dt ≈ FT(0) atol = eps(FT)
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 rain self-collection and breakup" begin
        # Setup
        ρ = FT(1.1)
        q_rai = FT(1e-6)
        N_rai = FT(1e4)

        (; krr, κrr) = SB2006.self
        (; Deq, kbr, κbr) = SB2006.brek
        ρ0 = SB2006.pdf_r.ρ0

        # Action
        sc_rai = CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, q_rai, ρ, N_rai)
        br_rai = CM2.rain_breakup(SB2006.pdf_r, SB2006.brek, q_rai, ρ, N_rai, sc_rai)
        sc_br_rai = CM2.rain_self_collection_and_breakup(SB2006, q_rai, ρ, N_rai)

        (; xr_mean) = CM2.pdf_rain_parameters(SB2006.pdf_r, q_rai, ρ, N_rai)
        (; Br) = CM2.pdf_rain_parameters_mass(SB2006.pdf_r, q_rai, ρ, N_rai)

        dNrdt_sc = -krr * N_rai * ρ * q_rai * (1 + κrr / Br)^-5 * √(ρ0 / ρ)
        Dr = cbrt(xr_mean / 1000 / FT(π) * 6)
        ΔDr = Dr - Deq
        ϕ_br =
            Dr < 0.35e-3 ? FT(-1) :
            ((Dr < 0.9e-3) ? kbr * ΔDr : 2 * (exp(κbr * ΔDr) - 1))

        dNrdt_br = -(ϕ_br + 1) * sc_rai

        # Test
        TT.@test sc_rai ≈ dNrdt_sc rtol = 1e-6
        TT.@test CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, FT(0), ρ, N_rai) ≈ FT(0) atol = eps(FT)
        TT.@test br_rai ≈ dNrdt_br rtol = 1e-6
        TT.@test sc_br_rai isa NamedTuple
        TT.@test sc_br_rai.sc ≈ dNrdt_sc rtol = 1e-6
        TT.@test sc_br_rai.br ≈ dNrdt_br rtol = 1e-6

        #setup
        q_rai = FT(0)

        #action
        sc_rai = CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, q_rai, ρ, N_rai)
        br_rai = CM2.rain_breakup(SB2006.pdf_r, SB2006.brek, q_rai, ρ, N_rai, sc_rai)
        sc_br_rai = CM2.rain_self_collection_and_breakup(SB2006, q_rai, ρ, N_rai)

        #test
        TT.@test sc_rai ≈ FT(0) atol = eps(FT)
        TT.@test br_rai ≈ FT(0) atol = eps(FT)
        TT.@test sc_br_rai.sc ≈ FT(0) atol = eps(FT)
        TT.@test sc_br_rai.br ≈ FT(0) atol = eps(FT)

        # mean raindrop mass above xr_max
        q_rai = FT(1e-4)
        for N_rai in (FT(1e-6), FT(1e-2), FT(1))
            (; sc, br) = CM2.rain_self_collection_and_breakup(SB2006, q_rai, ρ, N_rai)
            D_max = cbrt(SB2006.pdf_r.xr_max * 6 / (FT(π) * SB2006.pdf_r.ρw))
            TT.@test br ≈ -exp(κbr * (D_max - Deq)) * sc rtol = 1e-5
        end
    end

    TT.@testset "2M_microphysics - cloud terminal velocity" begin
        #setup
        ρ = FT(1.1)
        q_liq = FT(1e-3)
        N_liq = FT(1e7)

        (; ρw, grav, ν_air) = STVel

        #action
        fall_speeds(L, N) = TV.terminal_velocity(SD.SizeDistribution(cloud, (; L, N)), ρ)
        vt_liq = fall_speeds(ρ * q_liq, N_liq)

        # The mean droplet mass of the state, 1.1e-10 kg, is above m_max.
        # With νc = μc = 1, the distribution in the drop mass m is A m exp(-B m) with B = 2 / m̄.
        (νc, μc) = (FT(1), FT(1))
        TT.@test (cloud.shape.μ, cloud.shape.γ) == (3νc + 2, 3μc)
        Ñ_liq = SD.SizeDistribution(cloud, (; L = ρ * q_liq, N = N_liq)).Ñ
        TT.@test Ñ_liq ≈ ρ * q_liq / cloud.limits.m_max
        Bc = 2 / cloud.limits.m_max
        terminal_velocity_prefactor = FT(2 / 9) * (3 / 4 / pi / ρw)^(2 / 3) * (ρw / ρ - 1) * grav / ν_air
        vt0 = terminal_velocity_prefactor * mass_moment(νc, μc, Bc, Ñ_liq, FT(2 / 3)) / Ñ_liq
        vt1 = terminal_velocity_prefactor * mass_moment(νc, μc, Bc, Ñ_liq, FT(5 / 3)) / ρ / q_liq

        #test
        TT.@test vt_liq isa @NamedTuple{v_n::FT, v_m::FT}
        TT.@test vt_liq.v_n ≈ vt0 rtol = max(1e-6, 32eps(FT))
        TT.@test vt_liq.v_m ≈ vt1 rtol = max(1e-6, 32eps(FT))

        # without number, the droplets have the largest mean mass
        TT.@test fall_speeds(ρ * q_liq, FT(0)).v_n ≈ fall_speeds(ρ * q_liq, ρ * q_liq / cloud.limits.m_max).v_n
        # without mass, the fall speeds are zero
        TT.@test all(iszero, fall_speeds(FT(0), N_liq)) && all(iszero, fall_speeds(FT(0), FT(0)))
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 modified rain terminal velocity" begin
        #setup
        ρ = FT(1.1)
        q_rai = FT(1e-6)
        N_rai = FT(1e4)

        (; ρ0, aR, bR, cR) = SB2006Vel

        #action
        fall_speeds(L, N) = TV.terminal_velocity(SD.SizeDistribution(rain_with(SB2006Vel), (; L, N)), ρ)
        vt_rai = fall_speeds(ρ * q_rai, N_rai)

        Dr_mean = 1 / SD.slope(SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai)))
        λr = 1 / Dr_mean
        _rc = -1 / (2 * cR) * log(aR / bR)
        _Γ_1(t) = exp(-t)
        _Γ_4(t) = (t^3 + 3 * t^2 + 6 * t + 6) * exp(-t)
        _pa0 = _Γ_1(2 * _rc * λr)
        _pb0 = _Γ_1(2 * _rc * (λr + cR))
        _pa1 = _Γ_4(2 * _rc * λr) / FT(6)
        _pb1 = _Γ_4(2 * _rc * (λr + cR)) / FT(6)
        vt0 = max(0, sqrt(ρ0 / ρ) * (aR * _pa0 - bR * _pb0 / (1 + cR / λr)))
        vt1 = max(0, sqrt(ρ0 / ρ) * (aR * _pa1 - bR * _pb1 / (1 + cR / λr)^4))

        #test
        TT.@test vt_rai isa @NamedTuple{v_n::FT, v_m::FT}
        TT.@test vt_rai.v_n ≈ vt0 rtol = 1e-5
        TT.@test vt_rai.v_m ≈ vt1 rtol = 1e-5

        # without number, the drops have the largest mean mass
        TT.@test fall_speeds(ρ * q_rai, FT(0)).v_n ≈ fall_speeds(ρ * q_rai, ρ * q_rai / rain.limits.m_max).v_n
        # without mass, the fall speeds are zero
        TT.@test all(iszero, fall_speeds(FT(0), N_rai))
    end

    TT.@testset "2M_microphysics - Chen 2022 rain terminal velocity" begin
        #setup
        ρ = FT(1.1)
        q_rai = FT(5e-4)
        N_rai = FT(1e4)

        #action
        fall_speeds(L, N) = TV.terminal_velocity(SD.SizeDistribution(rain_with(Chen2022Vel), (; L, N)), ρ)
        vt_rai = fall_speeds(ρ * q_rai, N_rai)
        v_bigger = fall_speeds(ρ * q_rai * 2, N_rai)

        #test
        TT.@test vt_rai isa @NamedTuple{v_n::FT, v_m::FT}
        TT.@test vt_rai.v_n ≈ 1.0738503635546666
        TT.@test vt_rai.v_m ≈ 4.00592218028957

        # without number, the drops have the largest mean mass
        TT.@test fall_speeds(ρ * q_rai, FT(0)).v_n ≈ fall_speeds(ρ * q_rai, ρ * q_rai / rain.limits.m_max).v_n
        # without mass, the fall speeds are zero
        TT.@test all(iszero, fall_speeds(FT(0), N_rai))

        TT.@test v_bigger.v_n > vt_rai.v_n
        TT.@test v_bigger.v_m > vt_rai.v_m
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 rain evaporation" begin
        #setup
        ρ = FT(1.1)
        q_rai = FT(1e-6)
        N_rai = FT(1e4)
        T = FT(288.15)
        q_tot = FT(1e-3)
        q_lcl = FT(0)
        q_icl = FT(0)
        q_sno = FT(0)


        (; av, bv, α, β, ρ0) = SB2006.evap
        (; ν_air, D_vapor) = aps

        #action
        evap = CM2.rain_evaporation(SB2006, aps, tps, q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, N_rai, T)

        G = CMC.G_func_liquid(aps, tps, T)
        S = TDI.supersaturation_over_liquid(tps, q_tot, q_lcl + q_rai, q_icl + q_sno, ρ, T)

        (; xr_mean) = CM2.pdf_rain_parameters(SB2006.pdf_r, q_rai, ρ, N_rai)
        Dr = FT(6 / π / 1000.0)^FT(1 / 3) * xr_mean^FT(1 / 3)
        N_Re = α * xr_mean^β * sqrt(ρ0 / ρ) * Dr / ν_air

        a_vent_1 = av * FT(0.5503212081491045)
        b_vent_1 = bv * FT(0.5873135598802672)
        Fv1 = a_vent_1 + b_vent_1 * (ν_air / D_vapor)^FT(1 / 3) * sqrt(N_Re)

        ∂ₜq_rai = 2 * FT(π) * G * S * N_rai * Dr * Fv1 / ρ
        ∂ₜρn_rai = N_rai / q_rai * ∂ₜq_rai  # the mean drop mass stays the same

        #test
        TT.@test evap isa @NamedTuple{∂ₜρn_rai::FT, ∂ₜq_rai::FT}
        TT.@test evap.∂ₜρn_rai ≈ ∂ₜρn_rai rtol = 1e-5
        TT.@test evap.∂ₜq_rai ≈ ∂ₜq_rai rtol = 1e-5
        TT.@test CM2.rain_evaporation(
            SB2006, aps, tps, q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, FT(0), T,
        ).∂ₜρn_rai ≈ 0 atol = eps(FT)
        TT.@test CM2.rain_evaporation(
            SB2006, aps, tps, q_tot, q_lcl, q_icl, FT(0), q_sno, ρ, N_rai, T,
        ).∂ₜq_rai ≈ 0 atol = eps(FT)

        # test limit case: no rain
        TT.@test CM2.rain_evaporation(
            SB2006, aps, tps, q_tot, q_lcl, q_icl, FT(0), q_sno, ρ, N_rai, T,
        ).∂ₜρn_rai ≈ 0 atol = eps(FT)

    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 rain distribution sanity checks" begin

        # air and liquid water densities
        ρₐ = FT(1.2)  # kg/m³
        (; ρw) = SB2006.pdf_r
        (νr, μr) = CM2._exponential_mass_exponents(FT)

        # example number concentration and specific content
        Nᵣ = FT(0.5 * 1e6)   # 0.5 1/cm3
        qᵣ = FT(0.5 * 1e-3)  # 0.5 g/kg

        # distribution parameters for rain
        (; N₀r, Dr_mean) = CM2.pdf_rain_parameters(SB2006.pdf_r, qᵣ, ρₐ, Nᵣ)
        (; Ar, Br) = CM2.pdf_rain_parameters_mass(SB2006.pdf_r, qᵣ, ρₐ, Nᵣ)
        TT.@test all(x -> x isa FT, (N₀r, Dr_mean, Ar, Br))

        # mass of liquid droplet as a function of its diameter
        k_m = π * ρw / 6
        m(D) = k_m * D^3

        ### Write the size distribution functions manually
        # rain drop diameter distribution (eq.(3) from 2M docs)
        f_D(D) = N₀r * exp(-D / Dr_mean)
        # rain drop mass distribution (eq.(4) from 2M docs)
        f_x(x) = iszero(x) ? zero(x) : Ar * x^νr * exp(-Br * x^μr)

        ### Fetch the size distribution functions from the module
        psd = CM2.size_distribution(SB2006.pdf_r, qᵣ, ρₐ, Nᵣ)

        Mⁿ(n, psd) = y -> y^n * psd(y)

        # integral bounds computed based on the size distribution
        p = FT(1e-6)
        D_min, D_max = CM2.get_size_distribution_bounds(SB2006.pdf_r, ρₐ, qᵣ, Nᵣ, p)
        x_min = DT.generalized_gamma_quantile(νr, μr, Br, p)
        x_max = DT.generalized_gamma_quantile(νr, μr, Br, 1 - p)

        # Test that these bounds correspond to the correct probability levels
        TT.@test DT.generalized_gamma_cdf(νr, μr, Br, x_min) ≈ p
        TT.@test DT.generalized_gamma_cdf(νr, μr, Br, x_max) ≈ 1 - p
        TT.@test DT.exponential_cdf(Dr_mean, D_min) ≈ p
        TT.@test DT.exponential_cdf(Dr_mean, D_max) ≈ 1 - p

        # Sanity checks for number concentrations for rain
        ND = P3.integrate(f_D, D_min, D_max, P3.ChebyshevGauss(FT, 1000))
        Nx = P3.integrate(f_x, x_min, x_max, P3.ChebyshevGauss(FT, 100_000))
        ND_psd = P3.integrate(psd, D_min, D_max, P3.ChebyshevGauss(FT, 1000))
        TT.@test ND ≈ Nᵣ rtol = 1e-6
        if FT == Float64
            TT.@test Nx ≈ Nᵣ rtol = 7e-3
        else
            TT.@test Nx ≈ Nᵣ rtol = 4e-2  # TODO: poor convergence for Float32
        end
        TT.@test ND_psd == ND

        # Sanity checks for specific contents for rain
        qD = P3.integrate(Mⁿ(3, f_D), D_min, D_max, P3.ChebyshevGauss(FT, 100)) * k_m / ρₐ
        qx = P3.integrate(Mⁿ(1, f_x), x_min, x_max, P3.ChebyshevGauss(FT, 100)) / ρₐ
        qD_psd = P3.integrate(Mⁿ(3, psd), D_min, D_max, P3.ChebyshevGauss(FT, 100)) * k_m / ρₐ
        TT.@test qD ≈ qᵣ rtol = 6e-4
        TT.@test qx ≈ qᵣ rtol = 5e-4
        TT.@test qD_psd == qD

        # Test relationship between exponential moments in diameter space and generalized gamma moments in mass space
        # For raindrops, we expect:
        # - 0th moment in D (number concentration) = 0th moment in mass
        # - 3rd moment in D (mass) = 1st moment in mass
        # - 6th moment in D (mass^2) = 2nd moment in mass
        M⁰_D = DT.exponential_Mⁿ(Dr_mean, Nᵣ, 0)
        M⁰_x = DT.generalized_gamma_Mⁿ(νr, μr, Br, Nᵣ, 0)
        TT.@test M⁰_D ≈ M⁰_x
        TT.@test M⁰_D ≈ Nᵣ
        TT.@test M⁰_x ≈ Nᵣ

        Lᵣ = qᵣ * ρₐ
        M³_D = DT.exponential_Mⁿ(Dr_mean, Nᵣ, 3) * k_m
        M¹_x = DT.generalized_gamma_Mⁿ(νr, μr, Br, Nᵣ, 1)
        TT.@test M³_D ≈ M¹_x
        TT.@test M³_D ≈ Lᵣ
        TT.@test M¹_x ≈ Lᵣ

        # Proportional to radar reflectivity
        M⁶_D = DT.exponential_Mⁿ(Dr_mean, Nᵣ, 6) * k_m^2
        M²_x = DT.generalized_gamma_Mⁿ(νr, μr, Br, Nᵣ, 2)
        TT.@test M⁶_D ≈ M²_x rtol = 1e-6

    end  # end of testset

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 cloud distribution sanity checks" begin

        # example number concentration and specific content
        Nₗ = FT(1e3 * 1e6) # 1000 1/cm3
        qₗ = FT(1e-3)      # 1 g/kg

        # air and liquid water densities in kg/m3
        ρₐ = FT(1.2)
        (; pdf_c) = SB2006
        (; νc, μc, ρw) = pdf_c
        # distribution parameters for cloud
        (; Ac, Bc) = CM2.pdf_cloud_parameters_mass(pdf_c, qₗ, ρₐ, Nₗ)
        (; logN₀c, λc, νcD, μcD) = CM2.pdf_cloud_parameters(pdf_c, qₗ, ρₐ, Nₗ)

        logAc, logBc = CM2.log_pdf_cloud_parameters_mass(pdf_c, qₗ, ρₐ, Nₗ)
        TT.@test all(x -> x isa FT, (Ac, Bc, logN₀c, λc, νcD, μcD, logAc, logBc))

        # mass of liquid droplet as a function of its diameter
        k_m = π * ρw / 6
        m(D) = k_m * D^3

        # cloud droplet mass distribution (Eq. (2) from 2M docs, but in log space)
        logf_x(x) = logAc + νc * log(x) - Bc * x^μc
        f_x(x) = exp(logf_x(x))

        # cloud droplet diameter distribution (Eq. (6) from 2M docs)
        logf_D(D) = logN₀c + (3νc + 2) * log(D) - λc * D^(3μc)
        f_D(D) = exp(logf_D(D))

        psd = CM2.size_distribution(pdf_c, qₗ, ρₐ, Nₗ)

        Mⁿ(n, psd) = y -> y^n * psd(y)

        # integral bounds guesstimated in meters for the mass distribution
        p = FT(1e-6)
        D_min, D_max = CM2.get_size_distribution_bounds(pdf_c, ρₐ, qₗ, Nₗ, p)
        x_min = DT.generalized_gamma_quantile(νc, μc, Bc, p)
        x_max = DT.generalized_gamma_quantile(νc, μc, Bc, 1 - p)

        # Test that these bounds correspond to the correct probability levels
        TT.@test DT.generalized_gamma_cdf(νc, μc, Bc, x_min) ≈ p
        TT.@test DT.generalized_gamma_cdf(νc, μc, Bc, x_max) ≈ 1 - p
        TT.@test DT.generalized_gamma_cdf(νcD, μcD, λc, D_min) ≈ p
        TT.@test DT.generalized_gamma_cdf(νcD, μcD, λc, D_max) ≈ 1 - p


        # Sanity checks of specific content and number concentration with mass distribution
        Nx = P3.integrate(Mⁿ(0, f_x), x_min, x_max, P3.ChebyshevGauss(FT, 100))
        qx = P3.integrate(Mⁿ(1, f_x), x_min, x_max, P3.ChebyshevGauss(FT, 100)) / ρₐ
        TT.@test qx ≈ qₗ rtol = 2e-5
        TT.@test Nx ≈ Nₗ rtol = 1e-5

        # Sanity checks of specific content and number concentration with diameter distribution
        ND = P3.integrate(Mⁿ(0, f_D), D_min, D_max, P3.ChebyshevGauss(FT, 100))
        ND_psd = P3.integrate(Mⁿ(0, psd), D_min, D_max, P3.ChebyshevGauss(FT, 100))
        qD = P3.integrate(Mⁿ(3, f_D), D_min, D_max, P3.ChebyshevGauss(FT, 100)) * k_m / ρₐ
        qD_psd = P3.integrate(Mⁿ(3, psd), D_min, D_max, P3.ChebyshevGauss(FT, 100)) * k_m / ρₐ
        TT.@test ND ≈ Nₗ rtol = 1e-5
        TT.@test ND_psd ≈ Nₗ rtol = 1e-5
        TT.@test qD ≈ qₗ rtol = 2e-5
        TT.@test qD_psd ≈ qₗ rtol = 2e-5
    end

    TT.@testset "2M_microphysics - number bounded by the limits of the mean mass" begin
        bounds = (; x_min = FT(2.6e-10), x_max = FT(5e-6))
        bound(q, n, sat_excess = FT(0)) = CM2.number_bounded_by_mass_limits(bounds, q, n, sat_excess)
        q = FT(1e-3)
        (dry, moist) = (FT(-1e-5), FT(1e-5))
        # too few, within the limits, too many
        TT.@test bound(q, FT(10)) ≈ q / bounds.x_max
        TT.@test bound(q, FT(1e4)) == FT(1e4)
        TT.@test bound(q, FT(1e9)) ≈ q / bounds.x_min
        TT.@test bound(q, FT(1e9), moist) ≈ q / bounds.x_min
        TT.@test bound(q, FT(10), moist) ≈ q / bounds.x_max
        # without the lower limit of the mean mass, the number is not bounded from above
        unbounded(q, n, sat_excess = FT(0)) =
            CM2.number_bounded_by_mass_limits((; x_min = FT(0), bounds.x_max), q, n, sat_excess)
        TT.@test unbounded(q, FT(1e9)) == FT(1e9)
        TT.@test unbounded(q, FT(1e9), dry) == FT(1e9)
        TT.@test unbounded(q, FT(10)) ≈ q / bounds.x_max
        TT.@test unbounded(FT(0), FT(1e4), moist) == FT(1e4)
        TT.@test unbounded(FT(0), FT(1e4), dry) == 0
        # a content below `ϵ_numerics` counts as no mass
        ϵ = UT.ϵ_numerics(FT)
        TT.@test unbounded(ϵ, FT(1e4), dry) == FT(1e4)
        TT.@test unbounded(prevfloat(ϵ), FT(1e4), dry) == 0
        TT.@test bound(ϵ, FT(1e4), dry) ≈ ϵ / bounds.x_min
        TT.@test bound(prevfloat(ϵ), FT(1e4), dry) == 0
        # mass without number takes the number of the largest mean mass, as a small number does
        TT.@test bound(q, FT(0)) ≈ q / bounds.x_max
        TT.@test bound(q, FT(0)) == bound(q, floatmin(FT))
        # number without mass is kept in supersaturated air,
        # as a number with a small mass is without the lower limit of the mean mass
        TT.@test bound(FT(0), FT(1e4), moist) == FT(1e4)
        TT.@test unbounded(prevfloat(ϵ), FT(1e4), moist) == unbounded(ϵ, FT(1e4), moist) == FT(1e4)
        TT.@test bound(FT(0), FT(1e4)) == 0
        TT.@test bound(FT(0), FT(1e4), dry) == 0
        TT.@test bound(FT(0), FT(0), moist) == 0
        # a negative number counts as no number
        TT.@test bound(q, FT(-1e4)) ≈ q / bounds.x_max
        TT.@test bound(FT(0), FT(-1e4), moist) == 0
        TT.@test bound(FT(0), FT(-1e4), dry) == 0
        # derivatives with respect to the limits of the mean mass
        TT.@test FD.derivative(
            x -> CM2.number_bounded_by_mass_limits((; x_min = x, bounds.x_max), q, FT(1e9)),
            bounds.x_min,
        ) ≈
                 -q / bounds.x_min^2
        TT.@test FD.derivative(
            x -> CM2.number_bounded_by_mass_limits((; bounds.x_min, x_max = x), q, FT(10)),
            bounds.x_max,
        ) ≈
                 -q / bounds.x_max^2
    end
end

TT.@testset "Microphysics 2M Tests ($FT)" for FT in (Float64, Float32)
    test_microphysics2M(FT)
end

function sb2006_float32_float64_rates(FT, q_lcl, q_rai)
    override_file = joinpath(pkgdir(CM), "src", "parameters", "toml", "SB2006_paper.toml")
    toml_dict = CP.create_toml_dict(FT; override_file)
    SB2006 = CMP.SB2006(toml_dict)
    cloud = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain = CMP.ParticleCategory(CMP.Rain, toml_dict; terminal_velocity = CMP.SB2006VelType(FT))
    ρ, N_lcl = FT(1), FT(1e8)
    q_lcl, q_rai = FT(q_lcl), FT(q_rai)
    N_rai = q_rai / FT(1e-9)
    bounds = (; x_min = SB2006.pdf_r.xr_min, x_max = SB2006.pdf_r.xr_max)
    return (;
        acnv = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, q_lcl, q_rai, ρ, N_lcl).dq_rai_dt,
        accr = CM2.accretion(SB2006, q_lcl, q_rai, ρ, N_lcl).dq_rai_dt,
        sc_rai = CM2.rain_self_collection(SB2006.pdf_r, SB2006.self, q_rai, ρ, N_rai),
        bounded_n_rai = CM2.number_bounded_by_mass_limits(bounds, q_rai, N_rai / ρ),
        vt_lcl = TV.terminal_velocity(SD.SizeDistribution(cloud, (; L = ρ * q_lcl, N = N_lcl)), ρ).v_m,
        vt_rai = TV.terminal_velocity(SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai)), ρ).v_m,
    )
end

TT.@testset "Microphysics 2M - Float32 agrees with Float64 at small contents" begin
    for q_lcl in (1e-9, 1e-8, 1e-7, 1e-6, 1e-4), q_rai in (1e-9, 1e-8, 1e-7, 1e-6)
        r32 = sb2006_float32_float64_rates(Float32, q_lcl, q_rai)
        r64 = sb2006_float32_float64_rates(Float64, q_lcl, q_rai)
        for k in keys(r64)
            TT.@test r32[k] ≈ r64[k] rtol = 1e-4
        end
    end
    # q_lcl ≪ q_rai
    override_file = joinpath(pkgdir(CM), "src", "parameters", "toml", "SB2006_paper.toml")
    SB2006 = CMP.SB2006(CP.create_toml_dict(Float32; override_file))
    au = CM2.autoconversion(SB2006.acnv, SB2006.pdf_c, 1.0f-12, 1.0f-2, 1.0f0, 1.0f8)
    TT.@test all(isfinite, (au.dq_lcl_dt, au.dN_lcl_dt, au.dq_rai_dt, au.dN_rai_dt))
    TT.@test au.dq_rai_dt >= 0
end
nothing
