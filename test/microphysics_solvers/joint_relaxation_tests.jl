using Test

import ClimaParams as CP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.MicrophysicsNonEq as CMNonEq
import CloudMicrophysics.ThermodynamicsInterface as TDI

# The joint relaxation of the vapor-driven phase changes with cloud ice whose
# deposition and sublimation have different timescales (`TemperatureDependent`):
# where the vapor excess over ice changes sign within a step, the cloud ice
# relaxes with the timescale of the direction of its averaged excess.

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
    function species_after(mp, (; ρ, T, q_tot), Δt, n)
        species = q
        Δt_sub = FT(Δt) / n
        for _ in 1:n
            step = MS.coupled_step(
                sm, constraint, mp, tps, ρ, T, zero(FT), q_tot, species, zero(species), zero(species), Δt_sub,
            )
            species = step.q_new
            T += step.ΔT
        end
        return species
    end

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

    @testset "WBF corner cases, sink_only reversal, and vapor-limiter α_cap ($FT)" begin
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

        # 2. Exhausted liquid pool in WBF: tiny `q_lcl` cannot feed sustained ice deposition over a long step;
        # `_vapor_limiter_α` engages (`α_cap < 1`) so post-step vapor does not drop below ice saturation.
        q_thin_liq = MS.Condensates1M{FT}(5e-6, 3e-4, 0, 3e-4)
        q_vap_near_si = q_si + FT(0.05) * (q_sl - q_si)
        step_cap = MS.coupled_step(
            sm, constraint, mp_wbf, tps, ρ, T, zero(FT), q_vap_near_si + sum(q_thin_liq), q_thin_liq,
            zero(q_thin_liq), zero(q_thin_liq), FT(300),
        )
        @test zero(FT) < step_cap.limiters.α_cap < one(FT)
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

        # 4. Pool-bounded thin-cloud evaporation (`bounded_l` in `_joint_vapor_transfers`):
        # trace cloud liquid in dry air over `Δt ≪ τ` evaporates at the pool-bounded rate `-q_lcl / τ`
        # (setting `D_lcl > 0`) rather than at the unbounded vapor-deficit rate `|δₗ| / (τ Γ)`.
        q_trace = MS.Condensates1M{FT}(1e-6, 0, 0, 0)
        q_tot_dry = FT(0.3) * q_sl + sum(q_trace)
        st_dry = MS._source_state(mp_wbf, tps, ρ, T, zero(FT), q_tot_dry, q_trace...)
        vsrc = MS._vapor_source_terms(mp_wbf, tps, st_dry)
        jv =
            MS._joint_vapor_transfers(vsrc, constraint, tps, ρ, T, q_tot_dry, q_trace..., FT(1), st_dry.thermo, q_trace)
        τ_lcl = mp_wbf.process_params.cloud_liquid_formation.τ_relax
        @test jv.D_lcl > 0
        @test -jv.Δq_lcl ≈ q_trace.q_lcl / τ_lcl * FT(1) rtol = FT(0.05)
    end
end

@testset "1M joint relaxation: direction-dependent cloud ice timescale" begin
    for FT in (Float64, Float32)
        test_direction_dependent_ice_timescale(FT)
    end
end

@testset "Schur complement, β feedback, and bounded sinks ($FT)" for FT in (Float32, Float64)
    z = zero(FT)
    tol = FT == Float64 ? FT(1e-12) : FT(1e-5)
    Δt = FT(90)
    Γ = FT(2.4)
    c_c = FT(0.08)
    c_p = FT(0.03)
    q0 = FT(8e-4)
    q_max = FT(0.02)

    # (a) With `c_p = r_s = 0`, the coefficients are those of the cloud
    # relaxation alone.
    s0 = @inferred MS._cloud_schur(
        q0, z, FT(3e-4), Γ, q_max, c_c, z, z, z, z, Δt,
    )
    @test s0.rate ≈ c_c * Γ atol = tol rtol = tol
    @test s0.source ≈ s0.rate * clamp(q0 + FT(3e-4) / Γ, z, q_max) atol = tol rtol = tol
    @test s0.rate_inactive == s0.rate && s0.source_inactive == s0.source

    # (b) A saturated cell (`δ_tr = 0`) with strong conversion has no net
    # condensation.
    r_acnv = FT(1 / 210)
    q_thr = FT(3.2e-4)
    r_other = FT(0.01)
    s_sat = MS._cloud_schur(
        q0, z, z, Γ, q_max, c_c, c_p, r_acnv, q_thr, r_other, Δt,
    )
    q_new = (q0 + Δt * s_sat.source) / (one(FT) + Δt * s_sat.rate)
    r_s = r_acnv + r_other
    β = one(FT) + Δt * r_s
    D = one(FT) + Δt * Γ * c_p
    δ_next = -Γ * (β * q_new - q0 - Δt * r_acnv * q_thr) / D
    Δq_cond = Δt * c_c * δ_next
    @test abs(δ_next) <= tol
    @test abs(Δq_cond) <= tol

    # The inactive source is the Schur source without autoconversion, and the
    # two differ by the candidate sink with its vapor feedback.
    s_off = MS._cloud_schur(
        q0, z, z, Γ, q_max, c_c, c_p, z, z, r_other, Δt,
    )
    @test s_sat.rate_inactive == s_off.rate == s_off.rate_inactive
    @test s_sat.source_inactive == s_off.source == s_off.source_inactive
    k_c = c_c * Γ / D
    q_test = FT(1e-4)
    @test (s_sat.source - s_sat.rate * q_test) -
          (s_sat.source_inactive - s_sat.rate_inactive * q_test) ≈
          (one(FT) + Δt * k_c) * r_acnv * (q_thr - q_test) rtol = FT == Float64 ? 1e-10 : 1.0f-3

    # (c) A supersaturated cell satisfies both backward-Euler equations of
    # the condensate-vapor system, and the vapor it takes up stays bounded
    # by the initial excess as `Δt` grows.
    δ_sup = FT(1.5e-3)
    s_sup = MS._cloud_schur(
        q0, z, δ_sup, Γ, q_max, c_c, c_p, z, z, r_other, Δt,
    )
    q_sup = (q0 + Δt * s_sup.source) / (one(FT) + Δt * s_sup.rate)
    δ_sup_next = (δ_sup - Γ * ((one(FT) + Δt * r_other) * q_sup - q0)) / D
    dq_cond_sup = Δt * c_c * δ_sup_next
    dq_p_sup = Δt * c_p * δ_sup_next
    res_q = (q_sup - q0) - (dq_cond_sup - Δt * r_other * q_sup)
    res_δ = (δ_sup_next - δ_sup) + Γ * (dq_cond_sup + dq_p_sup)
    @test abs(res_q) <= tol
    @test abs(res_δ) <= tol

    s_stiff = MS._cloud_schur(
        q0, z, δ_sup, Γ, q_max, c_c, c_p, z, z, z, FT(1e5),
    )
    q_stiff = (q0 + FT(1e5) * s_stiff.source) / (one(FT) + FT(1e5) * s_stiff.rate)
    D_stiff = one(FT) + FT(1e5) * Γ * c_p
    δ_stiff_next = (δ_sup - Γ * (q_stiff - q0)) / D_stiff
    @test (q_stiff - q0) + FT(1e5) * c_p * δ_stiff_next <= δ_sup / Γ + tol

    # (d) Zero condensate with default `q_min = 0` stays finite under WBF.
    s_zero_wbf = @inferred MS._cloud_schur(
        z, z, -FT(1e-3), Γ, q_max, c_c, z, z, z, z, Δt, FT(1e-2), -FT(2e-3),
    )
    @test all(isfinite, values(s_zero_wbf))

end

@testset "Pointwise cloud conversion ($FT)" for FT in (Float32, Float64)
    z = zero(FT)
    ρ = FT(0.9)
    constraint = MS.FixedPressureEnthalpy()
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = params_1m_vapor_only(FT)
    Δt = FT(90)

    @testset "One donor bound, including the stiff dry limit" begin
        for liquid in (true, false), pool in FT[0, 1e-8, 1e-5]
            T = liquid ? FT(290) : FT(255)
            q = liquid ? MS.Condensates1M(z, z, pool, z) : MS.Condensates1M(z, z, z, pool)
            dt = FT(1e7)
            v = @inferred MS.prepare_cloud_conversion(Val(liquid), constraint, mp, tps, ρ, T, z, pool, q, z, dt)
            @test v isa MS.CloudConversionCoefficients{FT}
            @test all(isfinite, values(v))
            @test v.rate == v.source == v.r_acnv == z
            @test MS.has_cloud_conversion(v) == (pool > z)
            x = @inferred MS.realize_cloud_conversion(v, false, z, z, dt)
            @test x.Δq_freeze == z
            @test -pool <= x.Δq_precip <= z
            @test -x.Δq_precip ≈ pool rtol = 8 * eps(FT)
            δ_new = v.δ_eff - v.Γ_cm * x.Δq_precip
            @test x.Δq_precip ≈ dt * v.c_p * δ_new rtol = 8 * eps(FT)
        end
    end

    @testset "Cloud rates and vapor feedback use distinct saturation derivatives" begin
        T = FT(255)
        q = MS.Condensates1M{FT}(2e-4, 1e-5, 0, 5e-4)
        qt = sum(q) + FT(1.05) * TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        v = @inferred MS.prepare_cloud_conversion(Val(true), constraint, mp, tps, ρ, T, z, qt, q, z, Δt)
        state = MS._source_state(mp, tps, ρ, T, z, qt, q...)
        sat = MS._saturation_state(constraint, tps, ρ, T, qt, q..., state.thermo)
        vapor = MS._vapor_source_terms(mp, tps, state)
        τ = vapor.S_phase_change_vap_lcl.τ
        @test v.Γ_cm == sat.Γₗ > sat.Γₗ_rate
        @test v.wbf_rate > z
        @test v.wbf_rate ≈ sat.κ_il * vapor.S_phase_change_vap_sno.S / (sat.qᵥ - sat.q_si)
        k_c = sat.Γₗ / (τ * sat.Γₗ_rate * (one(FT) + Δt * v.wbf_rate))
        @test v.rate == v.rate_inactive >= k_c * (one(FT) - 8 * eps(FT))
        @test v.source ≈ k_c * clamp(q.q_lcl + v.δ_eff / v.Γ_cm, z, q.q_lcl + sat.qᵥ)
        @test v.δ_eff ≈ sat.qᵥ - sat.q_sl - Δt * v.wbf_rate * (sat.q_sl - sat.q_si)
        ice = @inferred MS.prepare_cloud_conversion(Val(false), constraint, mp, tps, ρ, T, z, qt, q, z, Δt)
        @test ice.Γ_cm == sat.Γᵢ > sat.Γᵢ_rate
        @test ice.wbf_rate == z
        @test ice.c_p_dep > z
        # Transport can leave less vapor for deposition than the predictor.
        x = MS.realize_cloud_conversion(ice, false, q.q_icl, q.q_icl, Δt)
        @test x.Δq_precip == z
    end

    @testset "Candidate threshold sink even for an empty transported donor" begin
        params = CMP.Microphysics1MParams(CP.create_toml_dict(FT))
        q = MS.Condensates1M(z, z, z, z)
        for liquid in (true, false)
            v = @inferred MS.prepare_cloud_conversion(Val(liquid), constraint, params, tps, ρ, FT(260), z, z, q, z, Δt)
            @test MS.prepare_cloud_conversion(Val(liquid), constraint, params, tps, ρ, FT(260), z, z, q, 0, 90) === v
            @test MS.realize_cloud_conversion(v, false, z, 0, 90).Δq_precip isa FT
            @test v.q_thr > v.q_0 == z
            @test v.rate == v.r_acnv > z
            @test v.source ≈ v.rate * v.q_thr
            @test v.rate_inactive == v.source_inactive == z
            @test MS.has_cloud_conversion(v)
            @test MS.realize_cloud_conversion(v, false, z, z, Δt).Δq_precip == z
            @test MS.realize_cloud_conversion(v, true, 2 * v.q_thr, z, Δt).Δq_precip ≈ Δt * v.r_acnv * v.q_thr
            # The exchange of rain is sink-only, so the liquid pass does not
            # depend on the available water.
            liquid && @test MS.realize_cloud_conversion(v, true, 2 * v.q_thr, FT(1), Δt) ===
                  MS.realize_cloud_conversion(v, true, 2 * v.q_thr, z, Δt)
        end
    end

    @testset "Process partition of the split" begin
        params = CMP.Microphysics1MParams(CP.create_toml_dict(FT))
        disabled(mp) = filter(n -> isnothing(getfield(mp.processes, n)), fieldnames(typeof(mp.processes)))
        base = disabled(params)
        sweep = @inferred MS.without_cloud_conversion(params)
        formation = @inferred MS.cloud_formation_only(params)
        rest = @inferred MS.without_cloud_formation(params)
        off(mp) = setdiff(disabled(mp), base)
        @test length(off(sweep)) == 9
        @test isempty(intersect(off(formation), off(rest)))
        @test Set(union(off(formation), off(rest))) == Set(off(sweep))
        @test Set(off(rest)) == Set((:cloud_liquid_formation, :cloud_ice_formation))
        @test MS.without_cloud_formation(formation) === MS.cloud_formation_only(rest) === sweep

        # Formation alone has no autoconversion candidate and no increments.
        T = FT(270)
        q = MS.Condensates1M{FT}(3e-4, 1e-5, 2e-4, 1e-4)
        qt = sum(q) + FT(1.02) * TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)
        for liquid in (true, false)
            v = @inferred MS.prepare_cloud_conversion(Val(liquid), constraint, formation, tps, ρ, T, z, qt, q, z, Δt)
            @test v.rate == v.rate_inactive > z
            @test v.source == v.source_inactive
            @test v.r_acnv == v.r_precip_same == v.r_cloud_other == v.c_p == z
            q_new = (v.q_0 + Δt * v.source) / (one(FT) + Δt * v.rate)
            x = MS.realize_cloud_conversion(v, true, q_new, qt, Δt)
            @test x.Δq_precip == z && x.Δq_freeze == z
            # The split leaves nothing of these sources to the masked sweep.
            none = MS.prepare_cloud_conversion(Val(liquid), constraint, sweep, tps, ρ, T, z, qt, q, z, Δt)
            @test !MS.has_cloud_conversion(none)
            @test MS.realize_cloud_conversion(none, true, v.q_0, qt, Δt) == (; Δq_precip = z, Δq_freeze = z)
        end
    end
end
nothing
