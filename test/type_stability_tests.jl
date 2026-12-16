using Test
import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
import CloudMicrophysics.ThermodynamicsInterface as TDI



function run_type_stability_tests()

    @testset "BulkMicrophysicsTendencies - Broadcast Type Stability" begin

        for FT in (Float32, Float64)
            println("Testing type stability for $FT...")

            tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
            N = 10

            # --- 0-Moment ---
            mp0 = CMP.Microphysics0MParams(FT)
            T_0M = fill(FT(280), N)
            q_lcl_0M = fill(FT(1e-3), N)
            q_icl_0M = fill(FT(1e-4), N)

            tendencies_0M =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.Microphysics0Moment()),
                    Ref(mp0),
                    Ref(tps),
                    T_0M,
                    q_lcl_0M,
                    q_icl_0M,
                )

            @test tendencies_0M isa Vector
            @test eltype(tendencies_0M) === FT
            val0 = tendencies_0M[1]
            @test val0 isa FT
            @test isfinite(val0)

            # --- 0-Moment (S_0 mode) ---
            ρ_0M = fill(FT(1.2), N)
            q_vap_sat_0M = fill(FT(0.01), N)
            tendencies_0M_S0 =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.Microphysics0Moment()),
                    Ref(mp0),
                    Ref(tps),
                    T_0M,
                    q_lcl_0M,
                    q_icl_0M,
                    q_vap_sat_0M,
                )

            @test tendencies_0M_S0 isa Vector
            @test eltype(tendencies_0M_S0) === FT
            val0s = tendencies_0M_S0[1]
            @test val0s isa FT
            @test isfinite(val0s)

            # --- 1-Moment ---
            mp1 = CMP.Microphysics1MParams(FT)
            ρ = fill(FT(1.2), N)
            T = fill(FT(280), N)
            q_tot = fill(FT(0.012), N)
            q_lcl = fill(FT(1e-3), N)
            q_icl = fill(FT(1e-4), N)
            q_rai = fill(FT(1e-4), N)
            q_sno = fill(FT(1e-4), N)

            w = fill(FT(0), N)

            tendencies_1M =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.Instantaneous()),
                    Ref(BMT.Microphysics1Moment()),
                    Ref(mp1),
                    Ref(tps),
                    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
                )

            @test tendencies_1M isa Vector
            val1 = tendencies_1M[1]
            for k in keys(val1)
                @test getproperty(val1, k) isa FT
            end

            # --- 1-Moment (LinearizedAverage — used by ClimaAtmos) ---
            Δt = fill(FT(1), N)
            tendencies_1M_lin =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.LinearizedAverage()),
                    Ref(BMT.Microphysics1Moment()),
                    Ref(mp1),
                    Ref(tps),
                    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
                )

            @test tendencies_1M_lin isa Vector
            val1_lin = tendencies_1M_lin[1]
            for k in keys(val1_lin)
                @test getproperty(val1_lin, k) isa FT
            end

            # --- 1-Moment (LinearizedAverageVerbose, diagnostics) ---
            val1_lin_v = BMT.bulk_microphysics_tendencies.(
                BMT.LinearizedAverageVerbose(), BMT.Microphysics1Moment(), mp1, tps,
                ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno, Δt,
            )[1]
            @test all(v -> v isa FT, values(val1_lin_v))

            # --- 1-Moment (InstantaneousVerbose — diagnostics) ---
            tendencies_1M_verbose =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.InstantaneousVerbose()),
                    Ref(BMT.Microphysics1Moment()),
                    Ref(mp1),
                    Ref(tps),
                    ρ, T, w, q_tot, q_lcl, q_icl, q_rai, q_sno,
                )

            @test tendencies_1M_verbose isa Vector
            val1_v = tendencies_1M_verbose[1]
            # Must have both aggregated tendencies and individual source terms
            @test haskey(val1_v, :dq_lcl_dt)
            @test haskey(val1_v, :S_phase_change_vap_lcl)
            for k in keys(val1_v)
                v = getproperty(val1_v, k)
                if v isa AbstractFloat
                    @test v isa FT
                end
            end

            # --- 1-Moment (Kessler1M with velocity-dependent regime values) ---
            # τ_slow = 1000 s · 14.4 = 14400 s;  q_slow = 5·10⁻⁴ · 2.0 = 1·10⁻³.
            mp1_vd = CMP.Microphysics1MParams(
                CP.create_toml_dict(FT;
                    override_file = Dict(
                        "rain_autoconversion_timescale_stratiform_scale" =>
                            Dict("value" => 14.4, "type" => "float"),
                        "cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale" =>
                            Dict("value" => 2.0, "type" => "float"),
                    ),
                ),
            )
            w_vd = fill(FT(3), N)

            tendencies_1M_vd =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.Instantaneous()),
                    Ref(BMT.Microphysics1Moment()),
                    Ref(mp1_vd),
                    Ref(tps),
                    ρ, T, w_vd, q_tot, q_lcl, q_icl, q_rai, q_sno,
                )

            @test tendencies_1M_vd isa Vector
            val1_vd = tendencies_1M_vd[1]
            for k in keys(val1_vd)
                @test getproperty(val1_vd, k) isa FT
            end

            # --- 1-Moment (KK2000 autoconversion and accretion, prescribed droplet number) ---
            mp1_kk = CMP.Microphysics1MParams(FT;
                rain_autoconversion = CMP.KK2000Autoconversion(),
                cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
            )
            tendencies_1M_kk =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.Instantaneous()),
                    Ref(BMT.Microphysics1Moment()),
                    Ref(mp1_kk),
                    Ref(tps),
                    ρ, T, w_vd, q_tot, q_lcl, q_icl, q_rai, q_sno,
                )
            @test tendencies_1M_kk isa Vector
            val1_kk = tendencies_1M_kk[1]
            for k in keys(val1_kk)
                @test getproperty(val1_kk, k) isa FT
            end

            # --- 2-Moment (Warm Rain) ---
            # --- 2-Moment (Warm Rain) ---
            mp2_warm = CMP.Microphysics2MParams(FT; with_ice = false)

            n_lcl = fill(FT(1e8), N)
            n_rai = fill(FT(1e4), N)

            tendencies_2M_warm =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.Microphysics2Moment()),
                    Ref(mp2_warm),
                    Ref(tps),
                    ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai,
                )

            @test tendencies_2M_warm isa Vector
            val2w = tendencies_2M_warm[1]
            for k in keys(val2w)
                @test getproperty(val2w, k) isa FT
            end

            # --- 2-Moment (Warm Rain, LinearizedAverage) ---
            Δt_2M = FT(60)
            for args in ((), (2,), (2, BMT.FixedDensityEnergy()), (2, BMT.FixedPressureEnthalpy()))
                avg_2M = @inferred BMT.bulk_microphysics_tendencies(
                    BMT.LinearizedAverage(), BMT.Microphysics2Moment(), mp2_warm, tps,
                    ρ[1], T[1], q_tot[1], q_lcl[1], n_lcl[1], q_rai[1], n_rai[1], Δt_2M, args...,
                )
                @test all(v -> v isa FT, values(avg_2M))
            end
            avg_2M_broadcast = BMT.bulk_microphysics_tendencies.(
                BMT.LinearizedAverage(), BMT.Microphysics2Moment(), Ref(mp2_warm), Ref(tps),
                ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai, Δt_2M,
            )
            @test all(v -> v isa FT, values(avg_2M_broadcast[1]))

            # --- Coupled cell steps (microphysics with sedimentation) ---
            Q = BMT.Condensates1M{FT}
            X = BMT.WarmRain2M{FT}
            q_1M = Q(q_lcl[1], q_icl[1], q_rai[1], q_sno[1])
            S_in_1M = Q(0, 0, 1e-6, 1e-6)
            D_sed_1M = Q(1e-4, 1e-4, 4e-3, 1e-3)
            x_2M = X(q_lcl[1], n_lcl[1], q_rai[1], n_rai[1])
            S_in_2M = X(0, 0, 1e-6, 15)
            D_sed_2M = X(1e-4, 1e-4, 4e-3, 3e-3)
            for constraint in (BMT.FixedDensityEnergy(), BMT.FixedPressureEnthalpy())
                step_1M = @inferred BMT.coupled_step(
                    BMT.Microphysics1Moment(), constraint, mp1, tps, ρ[1], T[1], w[1], q_tot[1], q_1M, S_in_1M,
                    D_sed_1M, Δt_2M,
                )
                @test step_1M.q_new isa Q
                @test (
                    @inferred BMT.coupled_step_1m(
                    constraint, mp1, tps, ρ[1], T[1], w[1], q_tot[1], q_1M, S_in_1M, D_sed_1M, Δt_2M,
                )
                ) === step_1M
                for passes in (1, 2)
                    step_2M = @inferred BMT.coupled_step(
                        BMT.Microphysics2Moment(), constraint, mp2_warm, tps, ρ[1], T[1], q_tot[1], x_2M, S_in_2M,
                        D_sed_2M, Δt_2M, passes,
                    )
                    @test step_2M.x_new isa X
                    @test step_2M.ΔT isa FT
                    @test (
                        @inferred BMT.coupled_step_2m(
                        constraint, mp2_warm, tps, ρ[1], T[1], q_tot[1], x_2M, S_in_2M, D_sed_2M, Δt_2M, passes,
                    )
                    ) === step_2M
                end
            end
            steps_1M = BMT.coupled_step.(
                BMT.Microphysics1Moment(), BMT.FixedDensityEnergy(), Ref(mp1), Ref(tps), ρ, T, w, q_tot,
                Ref(q_1M), Ref(S_in_1M), Ref(D_sed_1M), Δt_2M,
            )
            @test eltype(map(s -> s.q_new, steps_1M)) === Q
            @test BMT.coupled_step_1m.(
                BMT.FixedDensityEnergy(), Ref(mp1), Ref(tps), ρ, T, w, q_tot,
                Ref(q_1M), Ref(S_in_1M), Ref(D_sed_1M), Δt_2M,
            ) == steps_1M
            steps_2M = BMT.coupled_step.(
                BMT.Microphysics2Moment(), BMT.FixedDensityEnergy(), Ref(mp2_warm), Ref(tps), ρ, T, q_tot,
                Ref(x_2M), Ref(S_in_2M), Ref(D_sed_2M), Δt_2M, 2,
            )
            @test eltype(map(s -> s.x_new, steps_2M)) === X
            @test BMT.coupled_step_2m.(
                BMT.FixedDensityEnergy(), Ref(mp2_warm), Ref(tps), ρ, T, q_tot,
                Ref(x_2M), Ref(S_in_2M), Ref(D_sed_2M), Δt_2M, 2,
            ) == steps_2M

            # --- 2-Moment (Warm + Ice P3) ---
            mp2_p3 = CMP.Microphysics2MParams(FT; with_ice = true)
            q_ice = fill(FT(1e-4), N)
            n_ice = fill(FT(1e5), N)
            q_rim = fill(FT(1e-5), N)
            b_rim = fill(FT(1e-7), N)

            tendencies_2M_p3 =
                BMT.bulk_microphysics_tendencies.(
                    Ref(BMT.Microphysics2Moment()),
                    Ref(mp2_p3),
                    Ref(tps),
                    ρ, T, q_tot, q_lcl, n_lcl, q_rai, n_rai,
                    q_ice, n_ice, q_rim, b_rim,
                )

            @test tendencies_2M_p3 isa Vector
            val2p3 = tendencies_2M_p3[1]
            for k in keys(val2p3)
                @test getproperty(val2p3, k) isa FT
            end

        end
    end
end

run_type_stability_tests()
