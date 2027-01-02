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
import CloudMicrophysics.Utilities as UT

import QuadGK as QGK
import ForwardDiff as FD
import SpecialFunctions as SF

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
    SB2006 = (; pdf_c = CMP.CloudParticlePDF_SB2006(toml_dict), pdf_r = CMP.RainParticlePDF_SB2006(toml_dict))
    processes = CMP.Microphysics2MProcesses(toml_dict)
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

    TT.@testset "float type of the parameters" begin
        TT.@test eltype(cloud) == eltype(rain) == FT
        TT.@test eltype(CMP.Microphysics2MParams(toml_dict)) == FT
    end

    TT.@testset "numbers outside the limits of the mean mass" begin
        (ρ, T, q_tot, z) = (FT(1), FT(288), FT(5e-3), FT(0))
        (q_lcl, q_rai) = (FT(1e-3), FT(1e-4))
        d_lcl(N) = SD.SizeDistribution(cloud, (; L = ρ * q_lcl, N))
        d_rai(N) = SD.SizeDistribution(rain, (; L = ρ * q_rai, N))
        # the rates as functions of the number of the cloud droplets or of the raindrops
        autoconversion(N) = CM2.autoconversion(processes.autoconversion, d_lcl(N), d_rai(FT(1e4)), ρ)
        cloud_self_collection(N) =
            CM2.cloud_liquid_self_collection(processes.autoconversion, d_lcl(N), ρ, autoconversion(N).dN_lcl_dt)
        accretion(N) = CM2.accretion(processes.accretion, d_lcl(N), d_rai(FT(1e4)), ρ)
        rain_self_collection(N) = CM2.rain_self_collection(processes.rain_self_collection, d_rai(N), ρ)
        evaporation(N) = CM2.rain_evaporation(processes.evaporation, d_rai(N), aps, tps, q_tot, z, z, q_rai, z, ρ, T)

        # The rates of a state are those of the bounded distribution of number Ñ.
        # Only the number sinks differ, because they act on the particles of the state: ∂ₜN = (N / Ñ) ∂ₜÑ.
        TT.@testset "number sinks outside the limits" begin
            # cloud droplets above m_max and below m_min
            for N in (FT(1e5), FT(1e12))
                (; Ñ) = d_lcl(N)
                f_N = N / Ñ
                TT.@test !isapprox(f_N, 1; rtol = 0.1)
                (au, au_b) = (autoconversion(N), autoconversion(Ñ))
                TT.@test au.dL_rai_dt ≈ au_b.dL_rai_dt rtol = 1e-5
                TT.@test au.dN_rai_dt ≈ au_b.dN_rai_dt rtol = 1e-5
                TT.@test au.dN_lcl_dt ≈ f_N * au_b.dN_lcl_dt rtol = 1e-5
                (sc, sc_b) = (cloud_self_collection(N), cloud_self_collection(Ñ))
                TT.@test sc + au.dN_lcl_dt ≈ f_N * (sc_b + au_b.dN_lcl_dt) rtol = 1e-5
                (ac, ac_b) = (accretion(N), accretion(Ñ))
                TT.@test ac.dL_rai_dt ≈ ac_b.dL_rai_dt rtol = 1e-5
                TT.@test ac.dN_lcl_dt ≈ f_N * ac_b.dN_lcl_dt rtol = 1e-5
            end
            # raindrops below m_min and above m_max
            for N in (FT(1e8), FT(1e-1))
                (; Ñ) = d_rai(N)
                f_N = N / Ñ
                TT.@test !isapprox(f_N, 1; rtol = 0.1)
                TT.@test rain_self_collection(N) ≈ f_N * rain_self_collection(Ñ) rtol = 1e-5
                (ev, ev_b) = (evaporation(N), evaporation(Ñ))
                TT.@test ev.dL_rai_dt < 0
                TT.@test ev.dL_rai_dt ≈ ev_b.dL_rai_dt rtol = 1e-5
                TT.@test ev.dN_rai_dt ≈ f_N * ev_b.dN_rai_dt rtol = 1e-5
            end
        end

        # Mass without number: the rates are those of the bounded distribution with the largest mean mass,
        # continuous as the number goes to zero, and the number sinks vanish with the number.
        TT.@testset "rates without number" begin
            fall_speeds_rain(N) =
                TV.terminal_velocity(SD.SizeDistribution(rain_with(SB2006Vel), (; L = ρ * q_rai, N)), ρ)
            fall_speeds_cloud(N) = TV.terminal_velocity(d_lcl(N), ρ)
            N_small = FT(1e-20)
            for N in (FT(0), floatmin(FT), N_small)
                (au, au_small) = (autoconversion(N), autoconversion(N_small))
                TT.@test au.dL_rai_dt > 0
                TT.@test au.dL_rai_dt ≈ au_small.dL_rai_dt rtol = 1e-5
                TT.@test au.dN_rai_dt > 0
                TT.@test au.dN_rai_dt ≈ au_small.dN_rai_dt rtol = 1e-5
                TT.@test -1e-10 * au.dN_rai_dt <= au.dN_lcl_dt <= 0
                TT.@test -1e-10 * au.dN_rai_dt <= cloud_self_collection(N) + au.dN_lcl_dt <= 0
                ac = accretion(N)
                TT.@test ac.dL_rai_dt > 0 && -1e-10 * ac.dL_rai_dt / cloud.limits.m_min <= ac.dN_lcl_dt <= 0
                TT.@test rain_self_collection(N) <= 0
                (ev, ev_small) = (evaporation(N), evaporation(N_small))
                TT.@test ev.dL_rai_dt < 0
                TT.@test ev.dL_rai_dt ≈ ev_small.dL_rai_dt rtol = 1e-5
                TT.@test ev.dN_rai_dt <= 0 && ev.dN_rai_dt ≥ 1e-10 * ev.dL_rai_dt / rain.limits.m_min
                for fall_speeds in (fall_speeds_rain, fall_speeds_cloud)
                    (v, v_small) = (fall_speeds(N), fall_speeds(N_small))
                    TT.@test all(>(0), v) && all(isapprox.(values(v), values(v_small); rtol = 1e-5))
                end
            end
            # at a number of zero, the number sinks are zero
            TT.@test autoconversion(FT(0)).dN_lcl_dt == 0
            TT.@test cloud_self_collection(FT(0)) == 0
            TT.@test accretion(FT(0)).dN_lcl_dt == 0
            TT.@test rain_self_collection(FT(0)) == 0
            TT.@test evaporation(FT(0)).dN_rai_dt == 0
        end
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 autoconversion and cloud liquid self-collection" begin
        #setup
        ρ = FT(1)
        q_lcl = FT(0.5e-3)
        N_lcl = FT(1e8)
        q_rai = FT(1e-6)

        (; kcc, m_star, ρ0) = processes.autoconversion
        νc = (cloud.shape.μ - 2) / 3

        #action
        d_lcl = SD.SizeDistribution(cloud, (; L = ρ * q_lcl, N = N_lcl))
        d_rai = SD.SizeDistribution(rain, (; L = ρ * q_rai, N = FT(1e4)))
        au = CM2.autoconversion(processes.autoconversion, d_lcl, d_rai, ρ)
        sc = CM2.cloud_liquid_self_collection(processes.autoconversion, d_lcl, ρ, au.dN_lcl_dt)
        au_sc = CM2.autoconversion_and_cloud_liquid_self_collection(processes.autoconversion, d_lcl, d_rai, ρ)

        Lc = ρ * q_lcl
        Lr = ρ * q_rai
        m̄_c = min(m_star, Lc / N_lcl)
        τ = Lr / (Lc + Lr)
        ϕ_au = 400 * τ^0.7 * (1 - τ^0.7)^3
        dLrdt_au =
            kcc / 20 / m_star * (νc + 2) * (νc + 4) / (νc + 1)^2 *
            Lc^2 *
            m̄_c^2 *
            (1 + ϕ_au / (1 - τ)^2) *
            (ρ0 / ρ)
        dLcdt_au = -dLrdt_au
        dNcdt_au = 2 / m_star * dLcdt_au
        dNrdt_au = -0.5 * dNcdt_au
        dNcdt_sc =
            -kcc * (νc + 2) / (νc + 1) * (ρ0 / ρ) * Lc^2 - au.dN_lcl_dt

        #test
        TT.@test au isa @NamedTuple{dL_lcl_dt::FT, dN_lcl_dt::FT, dL_rai_dt::FT, dN_rai_dt::FT}
        TT.@test au.dL_lcl_dt ≈ dLcdt_au rtol = 1e-6
        TT.@test au.dL_rai_dt ≈ dLrdt_au rtol = 1e-6
        TT.@test au.dN_lcl_dt ≈ dNcdt_au rtol = 1e-6
        TT.@test au.dN_rai_dt ≈ dNrdt_au rtol = 1e-6
        TT.@test sc ≈ dNcdt_sc rtol = 1e-6
        TT.@test au_sc isa NamedTuple
        TT.@test au_sc.au.dL_lcl_dt ≈ dLcdt_au rtol = 1e-6
        TT.@test au_sc.au.dL_rai_dt ≈ dLrdt_au rtol = 1e-6
        TT.@test au_sc.au.dN_lcl_dt ≈ dNcdt_au rtol = 1e-6
        TT.@test au_sc.au.dN_rai_dt ≈ dNrdt_au rtol = 1e-6
        TT.@test au_sc.sc ≈ dNcdt_sc rtol = 1e-6

        #action
        no_lcl = SD.SizeDistribution(cloud, (; L = FT(0), N = N_lcl))
        no_rai = SD.SizeDistribution(rain, (; L = FT(0), N = FT(1e4)))
        au = CM2.autoconversion(processes.autoconversion, no_lcl, no_rai, ρ)
        sc = CM2.cloud_liquid_self_collection(processes.autoconversion, no_lcl, ρ, au.dN_lcl_dt)
        au_sc = CM2.autoconversion_and_cloud_liquid_self_collection(processes.autoconversion, no_lcl, no_rai, ρ)

        #test
        TT.@test all(iszero, au)
        TT.@test iszero(sc)
        TT.@test all(iszero, au_sc.au)
        TT.@test iszero(au_sc.sc)
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 accretion" begin
        #setup
        ρ = FT(1.1)
        q_lcl = FT(0.5e-3)
        N_lcl = FT(1e8)
        q_rai = FT(1e-6)
        N_rai = FT(1e4)

        (; kcr, ρ0) = processes.accretion

        #action
        d_lcl = SD.SizeDistribution(cloud, (; L = ρ * q_lcl, N = N_lcl))
        d_rai = SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai))
        ac = CM2.accretion(processes.accretion, d_lcl, d_rai, ρ)

        Lc = ρ * q_lcl
        Lr = ρ * q_rai
        m̄_c = Lc / N_lcl
        τ = Lr / (Lc + Lr)
        ϕ_ac = (τ / (τ + 5e-5))^4

        dLrdt_ac = kcr * Lc * Lr * ϕ_ac * sqrt(ρ0 / ρ)
        dLcdt_ac = -dLrdt_ac
        dNcdt_ac = 1 / m̄_c * dLcdt_ac
        dNrdt_ac = FT(0)

        #test
        TT.@test ac isa @NamedTuple{dL_lcl_dt::FT, dN_lcl_dt::FT, dL_rai_dt::FT, dN_rai_dt::FT}
        TT.@test ac.dL_lcl_dt ≈ dLcdt_ac rtol = FT(1e-6)
        TT.@test ac.dL_rai_dt ≈ dLrdt_ac rtol = FT(1e-6)
        TT.@test ac.dN_lcl_dt ≈ dNcdt_ac rtol = FT(1e-6)
        TT.@test ac.dN_rai_dt ≈ dNrdt_ac rtol = FT(1e-6)

        #action
        no_lcl = SD.SizeDistribution(cloud, (; L = FT(0), N = N_lcl))
        no_rai = SD.SizeDistribution(rain, (; L = FT(0), N = N_rai))

        #test
        TT.@test all(iszero, CM2.accretion(processes.accretion, no_lcl, no_rai, ρ))
    end

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 rain self-collection and breakup" begin
        # Setup
        ρ = FT(1.1)
        q_rai = FT(1e-6)
        N_rai = FT(1e4)

        (; krr, κrr) = processes.rain_self_collection
        (; D_br, kbr, κbr) = processes.breakup
        ρ0 = processes.rain_self_collection.ρ0

        # Action
        d_rai = SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai))
        sc_rai = CM2.rain_self_collection(processes.rain_self_collection, d_rai, ρ)
        br_rai = CM2.rain_breakup(processes.breakup, d_rai, sc_rai)
        sc_br_rai = CM2.rain_self_collection_and_breakup(processes.rain_self_collection, processes.breakup, d_rai, ρ)

        (; m̄) = d_rai
        Br = cbrt(6 / m̄)

        dNrdt_sc = -krr * N_rai * ρ * q_rai * (1 + κrr / Br)^-5 * √(ρ0 / ρ)
        Dr = cbrt(m̄ / 1000 / FT(π) * 6)
        ΔDr = Dr - D_br
        ϕ_br =
            Dr < 0.35e-3 ? FT(-1) :
            ((Dr < 0.9e-3) ? kbr * ΔDr : 2 * (exp(κbr * ΔDr) - 1))

        dNrdt_br = -(ϕ_br + 1) * sc_rai

        # Test
        TT.@test sc_rai ≈ dNrdt_sc rtol = 1e-6
        TT.@test br_rai ≈ dNrdt_br rtol = 1e-6
        TT.@test sc_br_rai isa NamedTuple
        TT.@test sc_br_rai.sc ≈ dNrdt_sc rtol = 1e-6
        TT.@test sc_br_rai.br ≈ dNrdt_br rtol = 1e-6

        #action
        no_rai = SD.SizeDistribution(rain, (; L = FT(0), N = N_rai))
        sc_rai = CM2.rain_self_collection(processes.rain_self_collection, no_rai, ρ)
        br_rai = CM2.rain_breakup(processes.breakup, no_rai, sc_rai)
        sc_br_rai = CM2.rain_self_collection_and_breakup(processes.rain_self_collection, processes.breakup, no_rai, ρ)

        #test
        TT.@test iszero(sc_rai)
        TT.@test iszero(br_rai)
        TT.@test all(iszero, sc_br_rai)

        # mean raindrop mass above m_max
        q_rai = FT(1e-4)
        for N_rai in (FT(1e-6), FT(1e-2), FT(1))
            (; sc, br) = CM2.rain_self_collection_and_breakup(
                processes.rain_self_collection,
                processes.breakup,
                SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai)),
                ρ,
            )
            D_max = cbrt(rain.limits.m_max * 6 / (FT(π) * rain.particle.ρ))
            TT.@test br ≈ -exp(κbr * (D_max - D_br)) * sc rtol = 1e-5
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


        (; av, bv, α, β, ρ0) = processes.evaporation
        (; ν_air, D_vapor) = aps

        #action
        d_rai = SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai))
        evaporation(d, q_rai) =
            CM2.rain_evaporation(processes.evaporation, d, aps, tps, q_tot, q_lcl, q_icl, q_rai, q_sno, ρ, T)
        evap = evaporation(d_rai, q_rai)

        G = CMC.G_func_liquid(aps, tps, T)
        S = TDI.supersaturation_over_liquid(tps, q_tot, q_lcl + q_rai, q_icl + q_sno, ρ, T)

        (; m̄) = d_rai
        Dr = FT(6 / π / 1000.0)^FT(1 / 3) * m̄^FT(1 / 3)
        N_Re = α * m̄^β * sqrt(ρ0 / ρ) * Dr / ν_air

        a_vent_1 = av * FT(0.5503212081491045)
        b_vent_1 = bv * FT(0.5873135598802672)
        Fv1 = a_vent_1 + b_vent_1 * (ν_air / D_vapor)^FT(1 / 3) * sqrt(N_Re)

        dL_rai_dt = 2 * FT(π) * G * S * N_rai * Dr * Fv1
        dN_rai_dt = N_rai / (ρ * q_rai) * dL_rai_dt  # the mean drop mass stays the same

        #test
        TT.@test evap isa @NamedTuple{dL_rai_dt::FT, dN_rai_dt::FT}
        TT.@test evap.dN_rai_dt ≈ dN_rai_dt rtol = 1e-5
        TT.@test evap.dL_rai_dt ≈ dL_rai_dt rtol = 1e-5
        # without number, no drops are lost
        TT.@test evaporation(SD.SizeDistribution(rain, (; L = ρ * q_rai, N = FT(0))), q_rai).dN_rai_dt == 0
        # without rain, both rates are zero
        TT.@test all(iszero, evaporation(SD.SizeDistribution(rain, (; L = FT(0), N = N_rai)), FT(0)))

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

    TT.@testset "2M_microphysics - Seifert and Beheng 2006 size distribution sanity checks" begin
        ρₐ = FT(1.2)
        k_m = FT(π) * rain.particle.ρ / 6
        p = FT(1e-6)
        # rain: 0.5 g/kg of 0.5 drops per cm³; cloud: 1 g/kg of 1000 droplets per cm³
        for (category, q, N) in ((rain, FT(0.5e-3), FT(0.5e6)), (cloud, FT(1e-3), FT(1e9)))
            d = SD.SizeDistribution(category, (; L = ρₐ * q, N))
            (; μ, γ) = SD.normalized_distribution(d)
            λ = SD.slope(d)
            TT.@test all(x -> x isa FT, (d.Ñ, d.m̄, λ))
            N′ = SD.size_distribution(d)
            # the bounds are the quantiles of the distribution
            (D_min, D_max) = SD.diameter_bounds(d, p)
            cdf(D) = UT.gamma_inc(FT(μ + 1) / γ, (λ * D)^γ)[1]
            TT.@test cdf(D_min) ≈ p rtol = 1e-3
            TT.@test cdf(D_max) ≈ 1 - p
            # the distribution is N′(D) = Ñ λ γ / Γ((μ + 1) / γ) (λ D)^μ exp(-(λ D)^γ)
            D = (D_min + D_max) / 2
            log_prefactor = log(d.Ñ * λ * γ) - SF.loggamma(FT(μ + 1) / γ)
            TT.@test N′(D) ≈ exp(log_prefactor + μ * log(λ * D) - (λ * D)^γ) rtol = 256eps(FT)
            # number, mass and moments
            M(k) = QGK.quadgk(D -> D^k * N′(D), FT(0), D_min, D_max, 4D_max; rtol = sqrt(eps(FT)))[1]
            TT.@test M(0) ≈ N rtol = 1e-5
            TT.@test k_m * M(3) / ρₐ ≈ q rtol = 1e-5
            for k in 0:6
                TT.@test SD.diameter_moment(d, k) ≈ M(k) rtol = 1e-5
                TT.@test SD.mean_diameter_power(d, k) ≈ M(k) / M(0) rtol = 1e-5
            end
            M_mass(j) = QGK.quadgk(D -> (k_m * D^3)^j * N′(D), FT(0), D_min, D_max, 4D_max; rtol = sqrt(eps(FT)))[1]
            for j in 0:3
                TT.@test SD.mass_moment(d, j) ≈ M_mass(j) rtol = 1e-5
            end
            TT.@test SD.mass_moment(SD.SizeDistribution(category, (; L = FT(0), N)), 2) == 0
        end
        # the moments of small, numerous droplets vary with the number as `N^(1 - k / 3)`
        (q, N) = (FT(2.4e-3), FT(1.8e11))
        for k in 0:6
            M(N) = SD.diameter_moment(SD.SizeDistribution(cloud, (; L = ρₐ * q, N)), k)
            TT.@test FD.derivative(M, N) * N / M(N) ≈ 1 - FT(k) / 3 atol = 16eps(FT)
        end
        # As a function of the drop mass m, the exponential distribution is A m^(-2/3) exp(-B m^(1/3)).
        # Its n-th moment in m is k_m^n times the moment of order 3n in the diameter.
        d = SD.SizeDistribution(rain, (; L = ρₐ * FT(0.5e-3), N = FT(0.5e6)))
        Br = cbrt(6 / d.m̄)
        (νr, μr) = (-FT(2) / 3, FT(1) / 3)
        TT.@test mass_moment(νr, μr, Br, d.Ñ, 1) ≈ k_m * SD.diameter_moment(d, 3)
        TT.@test mass_moment(νr, μr, Br, d.Ñ, 2) ≈ k_m^2 * SD.diameter_moment(d, 6) rtol = 1e-6
    end

    TT.@testset "2M_microphysics - cloud collision rates are integrals of the kernel" begin
        acnv = processes.autoconversion
        (ρₐ, k_m) = (FT(1.2), FT(π) * cloud.particle.ρ / 6)
        no_rain = SD.SizeDistribution(rain, (; L = FT(0), N = FT(0)))
        # the default shape, and one that is ∝ exp(-B m^(2/3)) in the drop mass m
        for shape in (cloud.shape, CMP.GeneralizedGammaShape(; μ = FT(2), γ = FT(2)))
            category = CMP.ParticleCategory(cloud.particle, shape, cloud.limits)
            d = SD.SizeDistribution(category, (; L = ρₐ * FT(1e-3), N = FT(1e9)))
            N′ = SD.size_distribution(d)
            (_, D_max) = SD.diameter_bounds(d, FT(1e-6))
            M(j) = QGK.quadgk(D -> (k_m * D^3)^j * N′(D), FT(0), D_max, 4D_max; rtol = sqrt(eps(FT)))[1]
            # 1/2 ∬ N′(D₁) N′(D₂) (m₁² + m₂²) dD₁ dD₂ = M⁽⁰⁾ M⁽²⁾
            sc = CM2.cloud_liquid_self_collection(acnv, d, ρₐ, FT(0))
            TT.@test sc ≈ -acnv.kcc * M(0) * M(2) * acnv.ρ0 / ρₐ rtol = 1e-4
            au = CM2.autoconversion(acnv, d, no_rain, ρₐ)
            dL_rai_dt = acnv.kcc / 20 / acnv.m_star * (2 * M(1) * M(3) - M(2)^2) * acnv.ρ0 / ρₐ
            TT.@test au.dL_rai_dt ≈ dL_rai_dt rtol = 1e-4
            TT.@test au.dN_rai_dt * acnv.m_star ≈ dL_rai_dt rtol = 1e-4
        end
        # no intermediate leaves the range of `FT` at the smallest content and the smallest mean mass
        (; m_min) = cloud.limits
        L = ρₐ * 2UT.ϵ_numerics(FT)
        d = SD.SizeDistribution(cloud, (; L, N = 10L / m_min))
        factor = big(acnv.kcc) / 20 * 15 / 4 * acnv.ρ0 / ρₐ  # 20 = r₂ of the rain, 15 / 4 = 2 r₃ - r₂² of the cloud
        dN_rai_dt = factor * (big(L) * m_min / acnv.m_star)^2
        au = CM2.autoconversion(acnv, d, no_rain, ρₐ)
        TT.@test au.dN_rai_dt ≈ dN_rai_dt rtol = 32eps(FT)
        TT.@test au.dL_rai_dt ≈ dN_rai_dt * acnv.m_star rtol = 32eps(FT)
        # little cloud in much rain, where τ^a is close to one
        for q_lcl in FT[1e-9, 1e-7, 1e-5]
            d_lcl = SD.SizeDistribution(cloud, (; L = ρₐ * q_lcl, N = FT(1e6)))
            d_rai = SD.SizeDistribution(rain, (; L = ρₐ * FT(1e-2), N = FT(1e4)))
            (L_c, L_r) = big.((d_lcl.L, d_rai.L))
            τᵃ = (L_r / (L_c + L_r))^big(acnv.a)
            ϕ_au = acnv.A * τᵃ * (1 - τᵃ)^big(acnv.b)
            s = min(acnv.m_star, d_lcl.m̄) / big(acnv.m_star)
            au = CM2.autoconversion(acnv, d_lcl, d_rai, ρₐ)
            TT.@test au.dN_rai_dt ≈ factor * s^2 * (L_c^2 + ϕ_au * (L_c + L_r)^2) rtol = 32eps(FT)
        end
    end

    TT.@testset "2M_microphysics - rain rates are integrals over the distribution" begin
        (; krr, κrr, ρ0) = processes.rain_self_collection
        evap = processes.evaporation
        (ρₐ, T) = (FT(1.2), FT(288))
        k_m = FT(π) * rain.particle.ρ / 6
        d = SD.SizeDistribution(rain, (; L = ρₐ * FT(1e-3), N = FT(1e4)))
        N′ = SD.size_distribution(d)
        (_, D_max) = SD.diameter_bounds(d, FT(1e-6))
        integral(f) = QGK.quadgk(D -> f(D) * N′(D), FT(0), D_max, 4D_max; rtol = sqrt(eps(FT)))[1]
        m(D) = k_m * D^3
        # 1/2 ∬ N′(D₁) N′(D₂) (m₁ + m₂) exp(-κ (m₁^(1/3) + m₂^(1/3))) dD₁ dD₂
        kernel = integral(D -> exp(-κrr * cbrt(m(D)))) * integral(D -> m(D) * exp(-κrr * cbrt(m(D))))
        sc = CM2.rain_self_collection(processes.rain_self_collection, d, ρₐ)
        TT.@test sc ≈ -krr * kernel * sqrt(ρ0 / ρₐ) rtol = 1e-4
        # ∫ 2π G S D F_v(D) N′(D) dD, with the ventilation factor F_v of a drop
        (q_tot, z) = (FT(5e-3), FT(0))
        S = TDI.supersaturation_over_liquid(tps, q_tot, d.L / ρₐ, z, ρₐ, T)
        G = CMC.G_func_liquid(aps, tps, T)
        (; ν_air, D_vapor) = aps
        N_Re(D) = evap.α * m(D)^evap.β * sqrt(evap.ρ0 / ρₐ) * D / ν_air
        F_v(D) = evap.av + evap.bv * cbrt(ν_air / D_vapor) * sqrt(N_Re(D))
        ev = CM2.rain_evaporation(evap, d, aps, tps, q_tot, z, z, d.L / ρₐ, z, ρₐ, T)
        TT.@test S < 0
        TT.@test ev.dL_rai_dt ≈ 2 * FT(π) * G * S * integral(D -> D * F_v(D)) rtol = 1e-3
        # the number rate keeps the mean drop mass
        TT.@test ev.dN_rai_dt / d.N ≈ ev.dL_rai_dt / d.L rtol = 16eps(FT)
    end

    TT.@testset "2M_microphysics - number bounded by the limits of the mean mass" begin
        bounds = (; m_min = FT(2.6e-10), m_max = FT(5e-6))
        bounded_number((; m_min, m_max), L, N, sat_excess = FT(0)) = CM2.number_bounded_by_mass_limits(
            SD.SizeDistribution(
                CMP.ParticleCategory(rain.particle, rain.shape, CMP.MeanMassLimits(promote(m_min, m_max)...)),
                (; L, N),
            ),
            sat_excess,
        )
        bound(L, N, sat_excess = FT(0)) = bounded_number(bounds, L, N, sat_excess)
        L = FT(1e-3)
        (dry, moist) = (FT(-1e-5), FT(1e-5))
        # too few, within the limits, too many
        TT.@test bound(L, FT(10)) ≈ L / bounds.m_max
        TT.@test bound(L, FT(1e4)) == FT(1e4)
        TT.@test bound(L, FT(1e9)) ≈ L / bounds.m_min
        TT.@test bound(L, FT(1e9), moist) ≈ L / bounds.m_min
        TT.@test bound(L, FT(10), moist) ≈ L / bounds.m_max
        # without the lower limit of the mean mass, the number is not bounded from above
        unbounded(L, N, sat_excess = FT(0)) = bounded_number((; m_min = FT(0), bounds.m_max), L, N, sat_excess)
        TT.@test unbounded(L, FT(1e9)) == FT(1e9)
        TT.@test unbounded(L, FT(1e9), dry) == FT(1e9)
        TT.@test unbounded(L, FT(10)) ≈ L / bounds.m_max
        TT.@test unbounded(FT(0), FT(1e4), moist) == FT(1e4)
        TT.@test unbounded(FT(0), FT(1e4), dry) == 0
        # a mass below `ϵ_numerics` counts as no mass
        ϵ = UT.ϵ_numerics(FT)
        TT.@test unbounded(ϵ, FT(1e4), dry) == FT(1e4)
        TT.@test unbounded(prevfloat(ϵ), FT(1e4), dry) == 0
        TT.@test bound(ϵ, FT(1e4), dry) ≈ ϵ / bounds.m_min
        TT.@test bound(prevfloat(ϵ), FT(1e4), dry) == 0
        # mass without number takes the number of the largest mean mass, as a small number does
        TT.@test bound(L, FT(0)) ≈ L / bounds.m_max
        TT.@test bound(L, FT(0)) == bound(L, floatmin(FT))
        # number without mass is kept in supersaturated air,
        # as a number with a small mass is without the lower limit of the mean mass
        TT.@test bound(FT(0), FT(1e4), moist) == FT(1e4)
        TT.@test unbounded(prevfloat(ϵ), FT(1e4), moist) == unbounded(ϵ, FT(1e4), moist) == FT(1e4)
        TT.@test bound(FT(0), FT(1e4)) == 0
        TT.@test bound(FT(0), FT(1e4), dry) == 0
        TT.@test bound(FT(0), FT(0), moist) == 0
        # a negative number counts as no number
        TT.@test bound(L, FT(-1e4)) ≈ L / bounds.m_max
        TT.@test bound(FT(0), FT(-1e4), moist) == 0
        TT.@test bound(FT(0), FT(-1e4), dry) == 0
        # derivatives with respect to the limits of the mean mass
        TT.@test FD.derivative(
            x -> bounded_number((; m_min = x, bounds.m_max), L, FT(1e9)),
            bounds.m_min,
        ) ≈
                 -L / bounds.m_min^2
        TT.@test FD.derivative(
            x -> bounded_number((; bounds.m_min, m_max = x), L, FT(10)),
            bounds.m_max,
        ) ≈
                 -L / bounds.m_max^2
    end
end

TT.@testset "Microphysics 2M Tests ($FT)" for FT in (Float64, Float32)
    test_microphysics2M(FT)
end

function sb2006_float32_float64_rates(FT, q_lcl, q_rai)
    override_file = joinpath(pkgdir(CM), "src", "parameters", "toml", "SB2006_paper.toml")
    toml_dict = CP.create_toml_dict(FT; override_file)
    processes = CMP.Microphysics2MProcesses(toml_dict)
    cloud = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain = CMP.ParticleCategory(CMP.Rain, toml_dict; terminal_velocity = CMP.SB2006VelType(FT))
    ρ, N_lcl = FT(1), FT(1e8)
    q_lcl, q_rai = FT(q_lcl), FT(q_rai)
    N_rai = q_rai / FT(1e-9)
    d_lcl = SD.SizeDistribution(cloud, (; L = ρ * q_lcl, N = N_lcl))
    d_rai = SD.SizeDistribution(rain, (; L = ρ * q_rai, N = N_rai))
    return (;
        acnv = CM2.autoconversion(processes.autoconversion, d_lcl, d_rai, ρ).dL_rai_dt,
        accr = CM2.accretion(processes.accretion, d_lcl, d_rai, ρ).dL_rai_dt,
        sc_rai = CM2.rain_self_collection(processes.rain_self_collection, d_rai, ρ),
        bounded_N_rai = CM2.number_bounded_by_mass_limits(d_rai),
        vt_lcl = TV.terminal_velocity(d_lcl, ρ).v_m,
        vt_rai = TV.terminal_velocity(d_rai, ρ).v_m,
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
    toml_dict = CP.create_toml_dict(Float32; override_file)
    processes = CMP.Microphysics2MProcesses(toml_dict)
    cloud = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain = CMP.ParticleCategory(CMP.Rain, toml_dict)
    au = CM2.autoconversion(
        processes.autoconversion,
        SD.SizeDistribution(cloud, (; L = 1.0f-12, N = 1.0f8)),
        SD.SizeDistribution(rain, (; L = 1.0f-2, N = 1.0f4)),
        1.0f0,
    )
    TT.@test all(isfinite, (au.dL_lcl_dt, au.dN_lcl_dt, au.dL_rai_dt, au.dN_rai_dt))
    TT.@test au.dL_rai_dt >= 0
end
nothing
