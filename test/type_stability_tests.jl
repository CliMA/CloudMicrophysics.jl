using Test
import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.ThermodynamicsInterface as TDI

function run_type_stability_tests()
    @testset "MicrophysicsSolvers - Broadcast Type Stability" begin
        for FT in (Float32, Float64)
            println("Testing type stability for $FT...")

            tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
            N = 10

            mp1 = CMP.Microphysics1MParams(FT)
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
            mp1_kk = CMP.Microphysics1MParams(FT;
                rain_autoconversion = CMP.KK2000Autoconversion(),
                cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
            )
            mp2_warm = CMP.Microphysics2MParams(FT; with_ice = false)

            ρ = fill(FT(1.2), N)
            T = fill(FT(280), N)
            w = fill(FT(3), N)
            q_tot = fill(FT(0.012), N)
            Δt = FT(60)

            Q = MS.Condensates1M{FT}
            X = MS.WarmRain2M{FT}
            q_1M = Q(1e-3, 1e-4, 1e-4, 1e-4)
            S_in_1M = Q(0, 0, 1e-6, 1e-6)
            D_sed_1M = Q(1e-4, 1e-4, 4e-3, 1e-3)
            x_2M = X(1e-3, 1e8, 1e-4, 1e4)
            S_in_2M = X(0, 0, 1e-6, 15)
            D_sed_2M = X(1e-4, 1e-4, 4e-3, 3e-3)

            for constraint in (MS.FixedDensityEnergy(), MS.FixedPressureEnthalpy())
                for mp in (mp1, mp1_vd, mp1_kk)
                    step_1M = @inferred MS.coupled_step(
                        MS.Microphysics1Moment(), constraint, mp, tps, ρ[1], T[1], w[1], q_tot[1], q_1M, S_in_1M,
                        D_sed_1M, Δt,
                    )
                    @test step_1M.q_new isa Q && step_1M.q_out isa Q && step_1M.ΔT isa FT
                end
                for passes in (1, 2)
                    step_2M = @inferred MS.coupled_step(
                        MS.Microphysics2Moment(), constraint, mp2_warm, tps, ρ[1], T[1], q_tot[1], x_2M, S_in_2M,
                        D_sed_2M, Δt, passes,
                    )
                    @test step_2M.x_new isa X && step_2M.x_out isa X && step_2M.ΔT isa FT
                end
            end

            steps_1M = MS.coupled_step.(
                MS.Microphysics1Moment(), MS.FixedDensityEnergy(), Ref(mp1), Ref(tps), ρ, T, w, q_tot,
                Ref(q_1M), Ref(S_in_1M), Ref(D_sed_1M), Δt,
            )
            @test eltype(map(s -> s.q_new, steps_1M)) === Q

            steps_2M = MS.coupled_step.(
                MS.Microphysics2Moment(), MS.FixedDensityEnergy(), Ref(mp2_warm), Ref(tps), ρ, T, q_tot,
                Ref(x_2M), Ref(S_in_2M), Ref(D_sed_2M), Δt, 2,
            )
            @test eltype(map(s -> s.x_new, steps_2M)) === X
        end
    end
end

run_type_stability_tests()
