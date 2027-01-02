using Test

import LinearAlgebra  # exponential of a matrix

import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.MicrophysicsNonEq as CMNonEq
import CloudMicrophysics.ThermodynamicsInterface as TDI

# The joint relaxation of the vapor-driven phase changes:
# - cloud ice whose deposition and sublimation have different timescales (`TemperatureDependent`):
#   where the vapor excess over ice changes sign within a step,
#   the cloud ice relaxes with the timescale of the direction of its averaged excess,
# - a phase that forms from zero content, and
# - the averaged excess beside a cloud that decays.

"1-moment parameters with the vapor-driven phase changes only and the latent-heating limiter disabled"
function params_1m_vapor_only(FT; options...)
    override = Dict("microphysics_max_latent_heating_rate" => Dict("value" => Inf, "type" => "float"))
    return CMP.Microphysics1MParams(
        CP.create_toml_dict(FT; override_file = override);
        rain_autoconversion = nothing, snow_autoconversion = nothing, cloud_liquid_rain_accretion = nothing,
        cloud_liquid_snow_accretion = nothing, cloud_ice_rain_accretion = nothing, cloud_ice_snow_accretion = nothing,
        rain_snow_accretion = nothing, cloud_liquid_freezing = nothing, options...,
    )
end

"""
    steps_1m(mp, tps, (; ρ, T, q_tot), q, Δt, n)

Take `n` steps of `coupled_step` of width `Δt / n` from the species `q`, at fixed density and energy
and without sedimentation. Returns the species and the temperature after the steps, `(; q, T)`.
"""
function steps_1m(mp, tps, (; ρ, T, q_tot), q, Δt, n)
    (sm, constraint, z) = (MS.Microphysics1Moment(), MS.FixedDensityEnergy(), zero(q))
    for _ in 1:n
        step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(T), q_tot, q, z, z, oftype(T, Δt) / n)
        q = step.q_new
        T += step.ΔT
    end
    return (; q, T)
end

function test_direction_dependent_ice_timescale(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    ρ = FT(0.8)
    q = MS.Condensates1M{FT}(5e-4, 1e-5, 0, 0)  # cloud liquid of 0.5 g/kg and cloud ice of 0.01 g/kg
    constraint = MS.FixedDensityEnergy()
    sm = MS.Microphysics1Moment()
    state(T, ice_saturation_ratio) = begin
        q_tot = FT(ice_saturation_ratio) * TDI.saturation_vapor_specific_content_over_ice(tps, FT(T), ρ) + sum(q)
        (; ρ, T = FT(T), q_tot, micro = (; q_tot, q_lcl = q.q_lcl, q_icl = q.q_icl, q_rai = FT(0), q_sno = FT(0)))
    end
    species_after(mp, state, Δt, n) = steps_1m(mp, tps, state, q, Δt, n).q

    @testset "timescales of the two directions ($FT)" begin
        mp = params_1m_vapor_only(FT; cloud_ice_formation = CMP.TemperatureDependent())
        opt = mp.processes.cloud_ice_formation
        τ_sub = CMP.process_params(mp, opt).τ_relax
        for T in (238, 248, 258)
            below, above = state(T, 0.97), state(T, 1.03)
            thermo = (; ρ, T = FT(T))
            τ_below = CMNonEq.τ_vap_to_q_icl(opt, mp, tps, below.micro, thermo)
            τ_above = CMNonEq.τ_vap_to_q_icl(opt, mp, tps, above.micro, thermo)
            @test τ_below == τ_sub && τ_above > 100 * τ_sub
            @test CMNonEq.τ_reverse_vap_to_q_icl(opt, mp, tps, below.micro, thermo) == τ_above
            @test CMNonEq.τ_reverse_vap_to_q_icl(opt, mp, tps, above.micro, thermo) == τ_sub
            terms = MS._vapor_source_terms(mp, tps, MS._source_state(mp, tps, ρ, FT(T), zero(FT), below.q_tot, q...))
            @test terms.S_phase_change_vap_icl.τ == τ_sub && terms.S_phase_change_vap_icl.τ_reverse == τ_above
            @test terms.S_phase_change_vap_lcl.τ_reverse == terms.S_phase_change_vap_lcl.τ
        end
        # one timescale for the other options
        for option in (CMP.ConstantTimescale(), CMP.PrescribedIceNumber(), CMP.TemperatureDependentIceNumber())
            mp_k = params_1m_vapor_only(FT; cloud_ice_formation = option)
            s = state(248, 0.97)
            thermo = (; ρ, T = s.T)
            @test CMNonEq.τ_reverse_vap_to_q_icl(option, mp_k, tps, s.micro, thermo) ===
                  CMNonEq.τ_vap_to_q_icl(option, mp_k, tps, s.micro, thermo)
        end
        @test MS.VaporRelaxation(:q_icl, FT(1e-7), FT(30)).τ_reverse == 30
    end

    @testset "liquid evaporating into air subsaturated over ice ($FT)" begin
        # The air starts 3% below ice saturation. The cloud liquid evaporates within its timescale
        # of 10 s and takes the vapor to liquid saturation, above ice saturation, where the cloud
        # ice grows with its deposition timescale of 20 min (238 K) to 2.5 h (248 K). With the
        # sublimation timescale of 10 s for the whole step, the ice would take up all the liquid
        # within one step of 60 s.
        mp = params_1m_vapor_only(FT; cloud_ice_formation = CMP.TemperatureDependent())
        for T in (238, 248)
            s = state(T, 0.97)
            Δt = 60
            one_step = species_after(mp, s, Δt, 1)
            reference = species_after(mp, s, Δt, 600)
            # the liquid evaporates to liquid saturation and stays
            @test one_step.q_lcl - q.q_lcl ≈ reference.q_lcl - q.q_lcl rtol = FT(0.02)
            @test one_step.q_lcl > q.q_lcl / 2
            # the deposition is bounded by that at liquid saturation with the deposition timescale
            opt = mp.processes.cloud_ice_formation
            τ_dep = CMNonEq.τ_vap_to_q_icl(opt, mp, tps, state(T, 1.03).micro, (; ρ, T = FT(T)))
            Δs =
                TDI.saturation_vapor_specific_content_over_liquid(tps, FT(T), ρ) -
                TDI.saturation_vapor_specific_content_over_ice(tps, FT(T), ρ)
            @test 0 < one_step.q_icl - q.q_icl <= Δs * Δt / τ_dep
            # at 238 K the sublimation of the first seconds is small against the deposition
            T == 238 && @test one_step.q_icl - q.q_icl ≈ reference.q_icl - q.q_icl rtol = FT(0.1)
        end
    end

    # Cloud liquid that enters a cell with cloud ice evaporates until the air is saturated.
    # The ice grows on this vapor with its slow deposition timescale, also where the step decides
    # whether the content of the cloud liquid limits its evaporation.
    @testset "inflow of cloud liquid beside cloud ice ($FT)" begin
        mp = params_1m_vapor_only(FT; cloud_ice_formation = CMP.TemperatureDependent())
        (Q, T) = (MS.Condensates1M{FT}, FT(260))
        q_sat(T) = TDI.saturation_vapor_specific_content_over_liquid(tps, T, FT(1))
        (q₀, S_in, q_vap) = (Q(0, 1e-4, 0, 0), Q(1e-6, 0, 0, 0), FT(0.86) * q_sat(T))
        for Δt in FT[60, 180, 240, 300, 600]
            q_tot = q_vap + sum(q₀)
            step = MS.coupled_step(sm, constraint, mp, tps, FT(1), T, zero(T), q_tot, q₀, S_in, zero(Q), Δt)
            # measured: at most 0.9945
            @test q_tot + sum(S_in) * Δt - sum(step.q_new) <= FT(1.001) * q_sat(T + step.ΔT)
        end
    end

    # Cloud liquid and cloud ice that together have more mass than saturates the air do not both evaporate completely.
    @testset "cloud liquid beside cloud ice in subsaturated air ($FT)" begin
        mp = params_1m_vapor_only(FT; cloud_ice_formation = CMP.TemperatureDependent())
        (Q, T, ρ) = (MS.Condensates1M{FT}, FT(263), FT(0.75))
        q_sat(T) = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q₀ = Q(5.5e-4, 5.5e-4, 0, 0)
        q_tot = FT(0.57) * q_sat(T) + sum(q₀)
        for Δt in FT[60, 120, 300, 600]
            step = MS.coupled_step(sm, constraint, mp, tps, ρ, T, zero(T), q_tot, q₀, zero(Q), zero(Q), Δt)
            # measured: at most 0.8806
            @test q_tot - sum(step.q_new) <= FT(1.001) * q_sat(T + step.ΔT)
        end
    end

    @testset "one timescale: unchanged ($FT)" begin
        # with one timescale, the coefficient of the averaged excess is that of the initial one
        for option in (CMP.ConstantTimescale(), CMP.PrescribedIceNumber())
            mp = params_1m_vapor_only(FT; cloud_ice_formation = option)
            s = state(248, 0.97)
            terms = MS._vapor_source_terms(mp, tps, MS._source_state(mp, tps, ρ, s.T, zero(FT), s.q_tot, q...))
            ice = terms.S_phase_change_vap_icl
            swapped =
                merge(terms, (; S_phase_change_vap_icl = MS.VaporRelaxation(:q_icl, ice.S, ice.τ, ice.sink_only)))
            thermo = (; ρ, T = s.T)
            @test MS._joint_vapor_transfers(terms, constraint, tps, ρ, s.T, s.q_tot, q..., FT(60), thermo, q) ===
                  MS._joint_vapor_transfers(swapped, constraint, tps, ρ, s.T, s.q_tot, q..., FT(60), thermo, q)
        end
    end

    @testset "WBF corner cases and sink_only reversal ($FT)" begin
        T = FT(258)
        q_sl = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        q_si = TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ)
        @test q_si < q_sl

        # 1. Classic WBF regime (`q_si < q_vap < q_sl`): liquid evaporates while ice and snow deposit
        mp_wbf = params_1m_vapor_only(FT)
        q_wbf = MS.Condensates1M{FT}(8e-4, 1e-4, 0, 2e-4)
        q_vap_mid = (q_si + q_sl) / 2
        step_wbf = MS.coupled_step(
            sm, constraint, mp_wbf, tps, ρ, T, zero(FT), q_vap_mid + sum(q_wbf), q_wbf, zero(q_wbf), zero(q_wbf),
            FT(60),
        )
        @test step_wbf.rates.S_phase_change_vap_lcl < 0
        @test step_wbf.rates.S_phase_change_vap_icl > 0
        @test step_wbf.rates.S_phase_change_vap_sno > 0

        # 2. Exhausted liquid pool: the vapor from the thin cloud liquid limits the deposition over a long step,
        # so the vapor limiter removes almost nothing, and the vapor ends at ice saturation.
        q_thin_liq = MS.Condensates1M{FT}(5e-6, 3e-4, 0, 3e-4)
        q_vap_near_si = q_si + FT(0.05) * (q_sl - q_si)
        step_cap = MS.coupled_step(
            sm, constraint, mp_wbf, tps, ρ, T, zero(FT), q_vap_near_si + sum(q_thin_liq), q_thin_liq,
            zero(q_thin_liq), zero(q_thin_liq), FT(300),
        )
        @test step_cap.limiters.α_cap > FT(0.999)
        q_vap_after = q_vap_near_si - sum(step_cap.q_new - q_thin_liq)
        q_si_after = TDI.saturation_vapor_specific_content_over_ice(tps, T + step_cap.ΔT, ρ)
        @test q_vap_after >= FT(0.99) * q_si_after

        # 3. `sink_only` snow (`SublimationOnly`) when liquid evaporation lifts `δᵢ < 0` to `δ̄ᵢ > 0`:
        # snow may not deposit even after the step-averaged excess over ice turns positive.
        mp_sub =
            params_1m_vapor_only(FT; snow_deposition_sublimation = CMP.SublimationOnly(), cloud_ice_formation = nothing)
        q_lcl_sno = MS.Condensates1M{FT}(1e-3, 0, 0, 5e-4)
        q_vap_below_si = FT(0.98) * q_si
        step_sub = MS.coupled_step(
            sm, constraint, mp_sub, tps, ρ, T, zero(FT), q_vap_below_si + sum(q_lcl_sno), q_lcl_sno,
            zero(q_lcl_sno), zero(q_lcl_sno), FT(120),
        )
        @test step_sub.rates.S_phase_change_vap_lcl < 0
        @test step_sub.rates.S_phase_change_vap_sno == 0

        # 4. Evaporation that the content limits (`limited_at_start_l` in `_joint_vapor_transfers`):
        # trace cloud liquid in dry air over `Δt ≪ τ` evaporates at the rate `-q_lcl / τ`
        # rather than at the rate `|δₗ| / (τ Γ)` of the vapor deficit.
        q_trace = MS.Condensates1M{FT}(1e-6, 0, 0, 0)
        q_tot_dry = FT(0.3) * q_sl + sum(q_trace)
        st_dry = MS._source_state(mp_wbf, tps, ρ, T, zero(FT), q_tot_dry, q_trace...)
        vsrc = MS._vapor_source_terms(mp_wbf, tps, st_dry)
        jv =
            MS._joint_vapor_transfers(vsrc, constraint, tps, ρ, T, q_tot_dry, q_trace..., FT(1), st_dry.thermo, q_trace)
        τ_lcl = mp_wbf.process_params.cloud_liquid_formation.τ_relax
        @test jv.D_max_lcl ≈ 1 / τ_lcl
        @test -jv.Δq_lcl ≈ q_trace.q_lcl / τ_lcl * FT(1) rtol = FT(0.05)

        # 5. A thin cloud beside trace ice that grows on its vapor over a long step:
        # the averaged excess over liquid changes its sign between the evaluations of the averages,
        # so the cloud both decays and relaxes, which together remove at most its mass.
        q_mixed = MS.Condensates1M{FT}(9.577e-4, 2.29e-5, 0, 0)
        (ρ_mixed, T_mixed, q_tot_mixed) = (FT(0.7396), FT(267.61), FT(2.606e-3) + sum(q_mixed))
        mp_const = params_1m_vapor_only(FT; cloud_ice_formation = CMP.ConstantTimescale())
        st_mixed = MS._source_state(mp_const, tps, ρ_mixed, T_mixed, zero(FT), q_tot_mixed, q_mixed...)
        jv_mixed = MS._joint_vapor_transfers(
            MS._vapor_source_terms(mp_const, tps, st_mixed), constraint, tps, ρ_mixed, T_mixed, q_tot_mixed,
            q_mixed..., FT(370), st_mixed.thermo, q_mixed,
        )
        @test -jv_mixed.Δq_lcl <= q_mixed.q_lcl
        @test 0 < jv_mixed.Δq_icl < q_mixed.q_lcl
    end

    @testset "trace condensate of one phase leaves the other phase unchanged ($FT)" begin
        # In air subsaturated over both phases, the trace is of the phase with the higher saturation:
        # cloud liquid below freezing, cloud ice above. Evaporation at the rate `|δ|/(τ Γ)` would bring
        # the vapor above the saturation of the other phase; the pool of the trace bounds the rate.
        for option in (CMP.ConstantTimescale(), CMP.TemperatureDependent()),
            T in (FT(248), FT(276)),
            Δt in (10, 60, 300)

            mp = params_1m_vapor_only(FT; cloud_ice_formation = option, cloud_ice_melt = nothing, snow_melt = nothing)
            q_cloud = FT(1.5e-4)
            below_freezing = T < TDI.T_freeze(tps)
            with_trace(x) =
                below_freezing ? MS.Condensates1M{FT}(x, q_cloud, 0, 0) : MS.Condensates1M{FT}(q_cloud, x, 0, 0)
            cloud(q) = below_freezing ? q.q_icl : q.q_lcl
            q_sat = min(
                TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ),
                TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ),
            )
            step(q) = MS.coupled_step(
                sm, constraint, mp, tps, ρ, T, zero(FT), FT(0.75) * q_sat + sum(q), q, zero(q), zero(q), FT(Δt),
            )
            q_new = cloud(step(with_trace(0)).q_new)
            @test q_new < q_cloud
            # The change is linear in the trace, which exchanges vapor at the rate `x / τ` over the step.
            τ = mp.process_params.cloud_liquid_formation.τ_relax
            for x in FT.((1e-20, 1e-12, 1e-8))
                @test cloud(step(with_trace(x)).q_new) ≈ q_new atol = Δt / τ * x + 100 * eps(FT) * q_cloud
            end
        end
    end
end

# In air subsaturated over both phases, the cloud evaporates and brings the vapor above the saturation of the other phase.
# That phase has no mass at the start: cloud ice below freezing, cloud liquid above freezing.
function test_formation_from_zero_content(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    ρ = FT(0.8)
    q_sat(T) = min(
        TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ),
        TDI.saturation_vapor_specific_content_over_ice(tps, T, ρ),
    )
    # Above freezing, only these options sublimate the cloud ice fast enough to form cloud liquid within 10 s.
    warm_options = (CMP.ConstantTimescale(), CMP.TemperatureDependent())
    cold_options = (warm_options..., CMP.PrescribedIceNumber(), CMP.TemperatureDependentIceNumber())
    @testset "evaporation of one phase forms the other from zero content ($FT)" begin
        for T in (FT(248), FT(276), FT(290)),
            option in (T < 273 ? cold_options : warm_options),
            Δt in (10, 60, 300, 1800)

            mp = params_1m_vapor_only(FT; cloud_ice_formation = option, cloud_ice_melt = nothing, snow_melt = nothing)
            # mass of the forming phase and saturation ratio after `n` steps, from the mass `q_formed` of that phase
            function formation(q_formed, n)
                (q_lcl, q_icl) = T < 273 ? (3e-4, q_formed) : (q_formed, 3e-4)
                q = MS.Condensates1M{FT}(q_lcl, q_icl, 0, 0)
                q_tot = FT(0.98) * q_sat(T) + sum(q)
                (q_new, T_new) = steps_1m(mp, tps, (; ρ, T, q_tot), q, Δt, n)
                mass = T < 273 ? q_new.q_icl : q_new.q_lcl
                return (; mass, saturation_ratio = (q_tot - sum(q_new)) / q_sat(T_new))
            end
            (; mass, saturation_ratio) = formation(0, 1)
            @test mass > 0
            @test mass ≈ formation(1e-20, 1).mass rtol = sqrt(eps(FT))
            # the forming phase takes the vapor to its saturation at most
            @test saturation_ratio >= 0.999  # measured: at least 0.99986
            if option isa CMP.ConstantTimescale && Δt >= 60
                @test mass ≈ formation(0, 300).mass rtol = 0.15
            end
        end
    end
end

# The averaged excesses beside cloud liquid and cloud ice that decay.
# The excess and the two contents obey linear equations, and the reference is the exponential of their matrix.
# The excess is that of the phase with the larger `Γ c`, as in the joint relaxation.
function test_averaged_excess_beside_decaying_clouds(FT)
    @testset "averaged excess beside decaying clouds ($FT)" begin
        Δt = 60.0
        (Γₗ, Γᵢ, κ_il, κ_li) = (1.9, 1.6, 2.1, 1.5)
        (δₗ, δᵢ) = (-1e-3, -6e-4)
        (pool_l, pool_i) = (3e-4, 1e-4)
        # `x_i = 28.8` is also the decay of the other phase changes for `c_i = 0.3`
        for c_r in (0, 1e-4, 1e-2), c_i in (0, 1e-3, 0.3), x_l in (1e-3, 1.0, 6.0, 300.0), x_i in (0.5, 6.0, 28.8, 28.9)
            averages = MS._joint_averaged_excesses(
                FT.((0, c_r, c_i, 0, Γₗ, Γᵢ, κ_il, κ_li, δₗ, δᵢ, δᵢ - δₗ, Δt))...,
                MS._decaying_cloud(FT(pool_l), FT(x_l)), MS._decaying_cloud(FT(pool_i), FT(x_i)),
            )
            liquid_primary = Γₗ * c_r >= Γᵢ * c_i
            # excess, its decay and its constant source per step, and the factors of the vapor from the two clouds
            (δ, x, source, Γ_l, Γ_i) =
                liquid_primary ?
                (δₗ, (Γₗ * c_r + κ_il * c_i) * Δt, κ_il * c_i * (δₗ - δᵢ) * Δt, Γₗ, κ_il) :
                (δᵢ, (Γᵢ * c_i + κ_li * c_r) * Δt, κ_li * c_r * (δᵢ - δₗ) * Δt, κ_li, Γᵢ)
            # changes per step of (∫δ, δ, content of liquid, content of ice, 1)
            M = [
                0 1 0 0 0
                0 -x Γ_l*x_l Γ_i*x_i source
                0 0 -x_l 0 0
                0 0 0 -x_i 0
                0 0 0 0 0
            ]
            average = (exp(M) * [0, δ, pool_l, pool_i, 1])[1]
            @test averages[liquid_primary ? 1 : 2] ≈ average atol = (FT === Float64 ? 1e-14 : 1e-9)
        end
    end
end

@testset "1M joint relaxation" begin
    for FT in (Float64, Float32)
        test_direction_dependent_ice_timescale(FT)
        test_formation_from_zero_content(FT)
        test_averaged_excess_beside_decaying_clouds(FT)
    end
end
nothing
