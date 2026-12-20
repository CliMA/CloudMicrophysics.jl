using Test

import ForwardDiff as FD

import ClimaParams as CP
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.ThermodynamicsInterface as TDI

# The split of the 1-moment cloud conversion for implicit transport solves:
# the affine cloud source of `prepare_cloud_conversion`, the increments of
# `realize_cloud_conversion`, and the process partition between the split and
# `coupled_step`.

"1-moment parameters with the vapor-driven phase changes only and the latent-heating limiter disabled"
function vapor_exchange_params(FT)
    override = Dict("microphysics_max_latent_heating_rate" => Dict("value" => Inf, "type" => "float"))
    return CMP.Microphysics1MParams(
        CP.create_toml_dict(FT; override_file = override);
        rain_autoconversion = nothing, snow_autoconversion = nothing, cloud_liquid_rain_accretion = nothing,
        cloud_liquid_snow_accretion = nothing, cloud_ice_rain_accretion = nothing, cloud_ice_snow_accretion = nothing,
        rain_snow_accretion = nothing, cloud_liquid_freezing = nothing,
    )
end

# Backward Euler cloud content of a cell without transport that starts from
# `q_start`, and whether the autoconversion candidate is active.
function solve_cell(coefficients, q_start, Δt)
    (; rate, source, rate_inactive, source_inactive, r_acnv, q_threshold) = coefficients
    q_new = (q_start + Δt * source) / (1 + Δt * rate)
    active = !((r_acnv > 0) & (q_new < q_threshold))
    q_inactive = (q_start + Δt * source_inactive) / (1 + Δt * rate_inactive)
    return (ifelse(active, q_new, q_inactive), active)
end

# Liquid pass and ice pass of a cell without transport at the pressure `p`.
# The ice pass starts from the state of the liquid pass at fixed pressure and
# enthalpy and takes the frozen cloud liquid as `Δq_in`.
function two_pass_step(mp, tps, p, T, w, q_tot, q, Δt)
    Q = typeof(q)
    constraint = MS.FixedPressureEnthalpy()
    density(T, q) = TDI.air_density(tps, T, p, q_tot, q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
    ρ = density(T, q)
    liquid = MS.prepare_cloud_conversion(Val(true), constraint, mp, tps, ρ, T, w, q_tot, q, 0, Δt)
    (q_lcl, liquid_active) = solve_cell(liquid, liquid.q_0, Δt)
    rain = MS.realize_cloud_conversion(liquid, liquid_active, q_lcl, 0, Δt)
    q_mid = Q(q_lcl, q.q_icl + rain.Δq_freeze, q.q_rai + rain.Δq_precip, q.q_sno)
    heating = MS.PhaseChangeHeating(constraint, tps, T, q_tot, q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
    T_mid = T + MS.phase_change_ΔT(heating, q_mid - q)
    ρ_mid = density(T_mid, q_mid)
    ice = MS.prepare_cloud_conversion(
        Val(false), constraint, mp, tps, ρ_mid, T_mid, w, q_tot, q_mid, rain.Δq_freeze, Δt,
    )
    # The cell solve of cloud ice starts before the frozen cloud liquid enters.
    (q_icl, ice_active) = solve_cell(ice, ice.q_0 - rain.Δq_freeze, Δt)
    q_available = q_tot - q_mid.q_lcl - q_mid.q_rai - q_mid.q_sno
    snow = MS.realize_cloud_conversion(ice, ice_active, q_icl, q_available, Δt)
    q_new = Q(q_lcl, q_icl, q_mid.q_rai, q.q_sno + snow.Δq_precip)
    return (; liquid, ice, rain, snow, ρ, q_mid, T_mid, ρ_mid, q_new)
end

@testset "Schur complement, β feedback, and bounded sinks ($FT)" for FT in (Float32, Float64)
    tol = FT == Float64 ? FT(1e-12) : FT(1e-5)
    Δt = FT(90)
    Γ = FT(2.4)
    c_cloud = FT(0.08)
    c_precip = FT(0.03)
    q_0 = FT(8e-4)
    q_max = FT(0.02)

    # `_cloud_schur` of a cell with the cloud content `q_0` and the vapor
    # excess `δ_eff`. The processes that a call does not name are absent.
    schur(
        δ_eff;
        q_0 = q_0, c_precip = zero(FT), r_acnv = zero(FT), q_threshold = zero(FT), r_other = zero(FT),
        Δt = Δt, wbf_rate = zero(FT),
    ) = MS._cloud_schur(
        q_0, zero(FT), δ_eff, Γ, q_max, c_cloud, c_precip, r_acnv, q_threshold, r_other, Δt, wbf_rate,
    )

    # (a) The coefficients of the cloud relaxation alone.
    δ_moist = FT(3e-4)
    relaxation = @inferred MS._cloud_schur(
        q_0, zero(FT), δ_moist, Γ, q_max, c_cloud, zero(FT), zero(FT), zero(FT), zero(FT), Δt,
    )
    @test relaxation == schur(δ_moist)
    @test relaxation.rate ≈ c_cloud * Γ atol = tol rtol = tol
    @test relaxation.source ≈ relaxation.rate * clamp(q_0 + δ_moist / Γ, zero(FT), q_max) atol = tol rtol = tol
    @test relaxation.rate_inactive == relaxation.rate && relaxation.source_inactive == relaxation.source

    # (b) A saturated cell with strong conversion has no net condensation.
    r_acnv = FT(1 / 210)
    q_threshold = FT(3.2e-4)
    r_other = FT(0.01)
    saturated = schur(zero(FT); c_precip, r_acnv, q_threshold, r_other)
    q_new = (q_0 + Δt * saturated.source) / (one(FT) + Δt * saturated.rate)
    β = one(FT) + Δt * (r_acnv + r_other)
    D = one(FT) + Δt * Γ * c_precip
    δ_next = -Γ * (β * q_new - q_0 - Δt * r_acnv * q_threshold) / D
    @test abs(δ_next) <= tol
    @test abs(Δt * c_cloud * δ_next) <= tol

    # The inactive source is the Schur source without autoconversion, and the
    # two differ by the candidate sink with its vapor feedback.
    inactive = schur(zero(FT); c_precip, r_other)
    @test saturated.rate_inactive == inactive.rate == inactive.rate_inactive
    @test saturated.source_inactive == inactive.source == inactive.source_inactive
    k_c = c_cloud * Γ / D
    q_test = FT(1e-4)
    @test (saturated.source - saturated.rate * q_test) -
          (saturated.source_inactive - saturated.rate_inactive * q_test) ≈
          (one(FT) + Δt * k_c) * r_acnv * (q_threshold - q_test) rtol = FT == Float64 ? 1e-10 : 1.0f-3

    # (c) A supersaturated cell satisfies both backward Euler equations of
    # the condensate-vapor system, and the vapor it takes up stays bounded
    # by the initial excess as `Δt` grows.
    δ_moist = FT(1.5e-3)
    moist = schur(δ_moist; c_precip, r_other)
    q_new = (q_0 + Δt * moist.source) / (one(FT) + Δt * moist.rate)
    δ_next = (δ_moist - Γ * ((one(FT) + Δt * r_other) * q_new - q_0)) / D
    Δq_cloud = Δt * c_cloud * δ_next
    Δq_precip = Δt * c_precip * δ_next
    @test abs((q_new - q_0) - (Δq_cloud - Δt * r_other * q_new)) <= tol
    @test abs((δ_next - δ_moist) + Γ * (Δq_cloud + Δq_precip)) <= tol

    Δt_stiff = FT(1e5)
    stiff = schur(δ_moist; c_precip, Δt = Δt_stiff)
    q_new = (q_0 + Δt_stiff * stiff.source) / (one(FT) + Δt_stiff * stiff.rate)
    δ_next = (δ_moist - Γ * (q_new - q_0)) / (one(FT) + Δt_stiff * Γ * c_precip)
    @test (q_new - q_0) + Δt_stiff * c_precip * δ_next <= δ_moist / Γ + tol

    # (d) A cell without condensate stays finite under deposition.
    @test all(isfinite, values(schur(-FT(2e-3); q_0 = zero(FT), wbf_rate = FT(1e-2))))

    # (e) Where the vapor deficit exceeds the cloud content, the source keeps
    # the sink that the clamp of the equilibrium removes: it reproduces that
    # sink at `q_0`, and the decay stays within the relaxation rate
    # `c_cloud * Γ`. The precipitation and the deposition of `wbf_rate` enter
    # alike.
    δ_dry = -FT(1.1) * Γ * q_0
    dry = schur(δ_dry; c_precip)
    @test dry.source == zero(FT)
    @test dry.rate ≈ k_c * (q_0 - (q_0 + δ_dry / Γ)) / q_0
    @test k_c < dry.rate < c_cloud * Γ
    @test schur(δ_dry; wbf_rate = Γ * c_precip) == dry
    @test schur(10 * δ_dry; c_precip).rate ≈ c_cloud * Γ
    # Without a process that shares the vapor, the rate is the relaxation rate.
    @test schur(δ_dry).rate == c_cloud * Γ
end

@testset "Pointwise cloud conversion ($FT)" for FT in (Float32, Float64)
    ρ = FT(0.9)
    constraint = MS.FixedPressureEnthalpy()
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    mp = vapor_exchange_params(FT)
    Δt = FT(90)
    no_increments = (; Δq_precip = zero(FT), Δq_freeze = zero(FT))
    q_sat_liquid(T) = TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ)

    # Coefficients of the pass `phase` (`Val(true)` for liquid) at zero
    # vertical velocity and without frozen cloud liquid from the liquid pass.
    # The zeros take the type of the argument `T`: Julia 1.10 infers a captured
    # `FT` as a `DataType`, which leaves `zero(FT)` without a concrete type.
    prepare(phase, mp, T, q_tot, q, Δt) =
        MS.prepare_cloud_conversion(phase, constraint, mp, tps, ρ, T, zero(T), q_tot, q, zero(T), Δt)
    # Saturation state and vapor source terms at the state of `prepare`.
    function vapor_state(mp, T, q_tot, q)
        state = MS._source_state(mp, tps, ρ, T, zero(FT), q_tot, q...)
        sat = MS._saturation_state(constraint, tps, ρ, T, q_tot, q..., state.thermo)
        return (sat, MS._vapor_source_terms(mp, tps, state))
    end

    @testset "One donor bound, including the stiff dry limit" begin
        Δt_stiff = FT(1e7)
        for liquid in (true, false), pool in FT[0, 1e-8, 1e-5]
            T = liquid ? FT(290) : FT(255)
            q = MS.Condensates1M{FT}(0, 0, liquid ? pool : 0, liquid ? 0 : pool)
            coefficients = @inferred prepare(Val(liquid), mp, T, pool, q, Δt_stiff)
            @test coefficients isa MS.CloudConversionCoefficients{FT}
            @test all(isfinite, values(coefficients))
            @test coefficients.rate == coefficients.source == coefficients.r_acnv == zero(FT)
            @test MS.has_cloud_conversion(coefficients) == (pool > zero(FT))
            increments = @inferred MS.realize_cloud_conversion(coefficients, false, zero(FT), zero(FT), Δt_stiff)
            @test increments.Δq_freeze == zero(FT)
            @test -pool <= increments.Δq_precip <= zero(FT)
            @test -increments.Δq_precip ≈ pool rtol = 8 * eps(FT)
            δ_next = coefficients.δ_eff - coefficients.Γ * increments.Δq_precip
            @test increments.Δq_precip ≈ Δt_stiff * coefficients.c_precip * δ_next rtol = 8 * eps(FT)
        end
    end

    @testset "Cloud rates and vapor feedback use distinct saturation derivatives" begin
        T = FT(255)
        q = MS.Condensates1M{FT}(2e-4, 1e-5, 0, 5e-4)
        q_tot = sum(q) + FT(1.05) * q_sat_liquid(T)
        coefficients = @inferred prepare(Val(true), mp, T, q_tot, q, Δt)
        (sat, vapor) = vapor_state(mp, T, q_tot, q)
        τ = vapor.S_phase_change_vap_lcl.τ
        @test coefficients.Γ == sat.Γₗ > sat.Γₗ_rate
        # The deposition on cloud ice and the deposition on snow both draw on
        # the vapor over liquid.
        c_ice = one(FT) / (vapor.S_phase_change_vap_icl.τ * sat.Γᵢ_rate)
        c_snow = vapor.S_phase_change_vap_sno.S / (sat.qᵥ - sat.q_si)
        @test c_ice > zero(FT) && c_snow > zero(FT)
        @test coefficients.wbf_rate ≈ sat.κ_il * (c_ice + c_snow)
        @test coefficients.δ_eff ≈ sat.qᵥ - sat.q_sl - Δt * coefficients.wbf_rate * (sat.q_sl - sat.q_si)
        k_c = sat.Γₗ / (τ * sat.Γₗ_rate * (one(FT) + Δt * coefficients.wbf_rate))
        q_eq = q.q_lcl + coefficients.δ_eff / coefficients.Γ
        @test coefficients.rate == coefficients.rate_inactive >= k_c * (one(FT) - 8 * eps(FT))
        @test coefficients.source ≈ k_c * clamp(q_eq, zero(FT), q.q_lcl + sat.qᵥ)
        @test coefficients.rate ≈ k_c + min(sat.Γₗ / (τ * sat.Γₗ_rate) - k_c, k_c * max(zero(FT), -q_eq) / q.q_lcl)
        ice = @inferred prepare(Val(false), mp, T, q_tot, q, Δt)
        @test ice.Γ == sat.Γᵢ > sat.Γᵢ_rate
        @test ice.wbf_rate == zero(FT)
        @test ice.c_precip_deposition > zero(FT)
        # Transport can leave less vapor for deposition than the predictor.
        @test MS.realize_cloud_conversion(ice, false, q.q_icl, q.q_icl, Δt).Δq_precip == zero(FT)
    end

    @testset "Deposition on cloud ice in the liquid pass" begin
        # At liquid saturation below freezing, cloud liquid evaporates while
        # cloud ice grows. With a step short enough for a positive equilibrium,
        # the liquid pass reproduces the backward Euler solution of the two
        # relaxations that share the vapor.
        formation = MS.cloud_formation_only(mp)
        T = FT(263)
        Δt_short = FT(1)
        q = MS.Condensates1M{FT}(5e-4, 1e-5, 0, 0)
        q_tot = sum(q) + q_sat_liquid(T)
        coefficients = @inferred prepare(Val(true), formation, T, q_tot, q, Δt_short)
        (sat, vapor) = vapor_state(formation, T, q_tot, q)
        c_liquid = one(FT) / (vapor.S_phase_change_vap_lcl.τ * sat.Γₗ_rate)
        c_ice = one(FT) / (vapor.S_phase_change_vap_icl.τ * sat.Γᵢ_rate)
        @test coefficients.wbf_rate ≈ sat.κ_il * c_ice
        δ = sat.qᵥ - sat.q_sl
        δ_next =
            (δ - Δt_short * sat.κ_il * c_ice * (sat.q_sl - sat.q_si)) /
            (one(FT) + Δt_short * (sat.Γₗ * c_liquid + sat.κ_il * c_ice))
        q_new = (coefficients.q_0 + Δt_short * coefficients.source) / (one(FT) + Δt_short * coefficients.rate)
        @test q_new < q.q_lcl
        @test q_new - q.q_lcl ≈ Δt_short * c_liquid * δ_next rtol = FT == Float64 ? 1e-9 : 1.0f-2
        @test MS.realize_cloud_conversion(coefficients, true, q_new, q_tot, Δt_short) == no_increments

        # The liquid pass has no deposition without cloud ice formation or
        # above freezing.
        no_ice = CMP.without_processes(formation, Val((:cloud_ice_formation,)))
        alone = prepare(Val(true), no_ice, T, q_tot, q, Δt_short)
        @test alone.wbf_rate == zero(FT) && alone.δ_eff == δ
        T_warm = FT(280)
        warm = prepare(Val(true), formation, T_warm, sum(q) + q_sat_liquid(T_warm), q, Δt_short)
        @test warm.wbf_rate == zero(FT)
    end

    @testset "Candidate threshold sink even for an empty transported donor" begin
        params = CMP.Microphysics1MParams(CP.create_toml_dict(FT))
        T = FT(260)
        q = MS.Condensates1M{FT}(0, 0, 0, 0)
        for liquid in (true, false)
            coefficients = @inferred prepare(Val(liquid), params, T, zero(FT), q, Δt)
            # `Δq_in` and `Δt` of another number type take that of the state.
            mixed =
                MS.prepare_cloud_conversion(Val(liquid), constraint, params, tps, ρ, T, zero(FT), zero(FT), q, 0, 90)
            @test mixed === coefficients
            @test MS.realize_cloud_conversion(coefficients, false, zero(FT), 0, 90).Δq_precip isa FT
            @test coefficients.q_threshold > coefficients.q_0 == zero(FT)
            @test coefficients.rate == coefficients.r_acnv > zero(FT)
            @test coefficients.source ≈ coefficients.rate * coefficients.q_threshold
            @test coefficients.rate_inactive == coefficients.source_inactive == zero(FT)
            @test MS.has_cloud_conversion(coefficients)
            @test MS.realize_cloud_conversion(coefficients, false, zero(FT), zero(FT), Δt).Δq_precip == zero(FT)
            q_new = 2 * coefficients.q_threshold
            active = MS.realize_cloud_conversion(coefficients, true, q_new, zero(FT), Δt)
            @test active.Δq_precip ≈ Δt * coefficients.r_acnv * coefficients.q_threshold
            # The exchange of rain is sink-only, so the liquid pass does not
            # depend on the available water.
            liquid && @test MS.realize_cloud_conversion(coefficients, true, q_new, one(FT), Δt) === active
        end
    end

    @testset "Empty cell at a round-off vapor excess" begin
        # A vapor excess within the round-off tolerance of the saturation
        # leaves an empty cell without a cloud source. This holds where the
        # formation of the phase is blocked (cloud liquid below the homogeneous
        # freezing temperature, cloud ice above freezing) and where it is
        # allowed. A resolved excess forms cloud where formation is allowed.
        empty = MS.Condensates1M{FT}(0, 0, 0, 0)
        cases = ((Val(true), FT(225), true), (Val(true), FT(280), false), (Val(false), FT(280), true))
        for (phase, T, blocked) in cases
            (sat, _) = vapor_state(mp, T, zero(FT), empty)
            q_sat = phase === Val(true) ? sat.q_sl : sat.q_si
            for q_tot in (q_sat, nextfloat(q_sat))
                @test q_tot - q_sat <= sat.q_tol
                coefficients = @inferred prepare(phase, mp, T, q_tot, empty, Δt)
                @test coefficients.rate == coefficients.source == zero(FT)
                @test !MS.has_cloud_conversion(coefficients)
            end
            resolved = prepare(phase, mp, T, FT(1.01) * q_sat, empty, Δt)
            @test (resolved.rate == zero(FT)) == blocked
        end
    end

    @testset "Two-pass mixed-phase cell" begin
        # Cloud liquid freezes, both cloud phases autoconvert, and rain and
        # snow accrete them in a cold mixed-phase cell. The autoconversion
        # options cover the laws with a threshold and those with a frozen
        # donor rate.
        override = Dict("microphysics_max_latent_heating_rate" => Dict("value" => Inf, "type" => "float"))
        toml = CP.create_toml_dict(FT; override_file = override)
        frozen_rate = (; rain_autoconversion = CMP.PrescribedNd(), snow_autoconversion = CMP.WithSupersaturation())
        kk2000 = (;
            rain_autoconversion = CMP.KK2000Autoconversion(),
            cloud_liquid_rain_accretion = CMP.KK2000Accretion(),
            snow_autoconversion = CMP.WithSupersaturation(),
        )
        p = FT(6e4)
        T = FT(236)
        w = FT(1)
        Δt_short = FT(1)
        q = MS.Condensates1M{FT}(1.2e-3, 3e-4, 4e-4, 5e-4)
        ρ_ref = TDI.air_density(tps, T, p, sum(q), q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
        q_tot = sum(q) + FT(1.01) * TDI.saturation_vapor_specific_content_over_liquid(tps, T, ρ_ref)
        for options in ((;), frozen_rate, kk2000)
            params = CMP.Microphysics1MParams(toml; options...)
            step = @inferred two_pass_step(params, tps, p, T, w, q_tot, q, Δt_short)
            (; liquid, ice, rain, snow, q_mid, T_mid, ρ_mid, q_new) = step
            @test liquid.r_cloud_other > zero(FT) && liquid.r_precip_same > zero(FT) && liquid.r_acnv > zero(FT)
            @test ice.r_precip_same > zero(FT) && ice.r_acnv > zero(FT)

            # A law without a threshold enters with its rate per unit donor.
            has_threshold = isempty(options)
            @test (liquid.q_threshold > zero(FT)) == (ice.q_threshold > zero(FT)) == has_threshold
            if !has_threshold
                (; rain_autoconversion, snow_autoconversion) = params.processes
                start = MS._source_state(params, tps, step.ρ, T, w, q_tot, q...)
                S_rain = CM1.conv_q_lcl_to_q_rai(rain_autoconversion, params, tps, start.micro, start.thermo)
                @test liquid.r_acnv * q.q_lcl ≈ S_rain > zero(FT)
                mid = MS._source_state(params, tps, ρ_mid, T_mid, w, q_tot, q_mid...)
                S_snow = CM1.conv_q_icl_to_q_sno(snow_autoconversion, params, tps, mid.micro, mid.thermo, mid.sd)
                @test ice.r_acnv * q_mid.q_icl ≈ S_snow > zero(FT)
            end

            # The frozen cloud liquid of the liquid pass is the inflow of the
            # ice pass: part of its transported content and of its source.
            @test rain.Δq_freeze ≈ Δt_short * liquid.r_cloud_other * q_new.q_lcl > zero(FT)
            @test snow.Δq_freeze == zero(FT)
            @test ice.q_0 == q_mid.q_icl == q.q_icl + rain.Δq_freeze
            no_inflow = MS.prepare_cloud_conversion(
                Val(false), constraint, params, tps, ρ_mid, T_mid, w, q_tot, q_mid, zero(FT), Δt_short,
            )
            @test ice.rate == no_inflow.rate && ice.rate_inactive == no_inflow.rate_inactive
            @test ice.source ≈ no_inflow.source + rain.Δq_freeze / Δt_short
            @test ice.source_inactive ≈ no_inflow.source_inactive + rain.Δq_freeze / Δt_short
            @test all(>=(zero(FT)), q_new) && sum(q_new) <= q_tot

            # The two passes converge at first order to `coupled_step` with
            # the processes of the split.
            sweep = MS.without_cloud_conversion(params)
            kept = filter(name -> !isnothing(getfield(sweep.processes, name)), fieldnames(typeof(sweep.processes)))
            conversion = CMP.without_processes(params, Val(kept))
            function difference(Δt)
                split = two_pass_step(params, tps, p, T, w, q_tot, q, Δt)
                coupled = MS.coupled_step(
                    MS.Microphysics1Moment(), constraint, conversion, tps, split.ρ, T, w, q_tot, q, zero(q),
                    zero(q), Δt,
                )
                return maximum(abs.(split.q_new - coupled.q_new) ./ abs.(coupled.q_new - q))
            end
            @test difference(Δt_short) < FT(0.05)
            FT == Float64 && @test difference(Δt_short / 10) < difference(Δt_short) / 5
        end
    end

    @testset "Negative contents count as zero" begin
        params = CMP.Microphysics1MParams(CP.create_toml_dict(FT))
        T = FT(265)
        q_tot = FT(4e-3)
        negative = MS.Condensates1M{FT}(-1e-6, 2e-5, -3e-6, 1e-4)
        clamped = MS.Condensates1M{FT}(0, 2e-5, 0, 1e-4)
        for phase in (Val(true), Val(false))
            coefficients = @inferred prepare(phase, params, T, q_tot, negative, Δt)
            @test coefficients === prepare(phase, params, T, q_tot, clamped, Δt)
            @test MS.has_cloud_conversion(coefficients)
            # A total below the sum of the condensates leaves no vapor.
            @test prepare(phase, params, T, FT(5e-5), clamped, Δt) ===
                  prepare(phase, params, T, sum(clamped), clamped, Δt)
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
        q_tot = sum(q) + FT(1.02) * q_sat_liquid(T)
        for liquid in (true, false)
            coefficients = @inferred prepare(Val(liquid), formation, T, q_tot, q, Δt)
            @test coefficients.rate == coefficients.rate_inactive > zero(FT)
            @test coefficients.source == coefficients.source_inactive
            @test coefficients.r_acnv == coefficients.r_precip_same == coefficients.r_cloud_other ==
                  coefficients.c_precip == zero(FT)
            q_new = (coefficients.q_0 + Δt * coefficients.source) / (one(FT) + Δt * coefficients.rate)
            @test MS.realize_cloud_conversion(coefficients, true, q_new, q_tot, Δt) == no_increments
            # The split leaves nothing of these sources to the masked sweep.
            none = prepare(Val(liquid), sweep, T, q_tot, q, Δt)
            @test !MS.has_cloud_conversion(none)
            @test MS.realize_cloud_conversion(none, true, coefficients.q_0, q_tot, Δt) == no_increments
        end
    end

    @testset "ForwardDiff" begin
        # Solved cloud content of a cell without transport plus its increments.
        params = CMP.Microphysics1MParams(CP.create_toml_dict(FT))
        # A `Dual` in one argument is promoted with the plain arguments.
        function converted(phase, ρ, T, q_tot, q)
            coefficients =
                MS.prepare_cloud_conversion(phase, constraint, params, tps, ρ, T, zero(FT), q_tot, q, 0, Δt)
            q_new = (coefficients.q_0 + Δt * coefficients.source) / (1 + Δt * coefficients.rate)
            increments = MS.realize_cloud_conversion(coefficients, true, q_new, q_tot, Δt)
            return q_new + increments.Δq_precip + increments.Δq_freeze
        end
        T = FT(263)
        q = MS.Condensates1M{FT}(5e-4, 1e-5, 2e-4, 1e-4)
        q_tot = sum(q) + FT(1.02) * q_sat_liquid(T)
        h = FT === Float64 ? 1e-6 : 1.0f-3
        for phase in (Val(true), Val(false))
            single_argument = (
                (x -> converted(phase, x, T, q_tot, q), ρ),
                (x -> converted(phase, ρ, x, q_tot, q), T),
                (x -> converted(phase, ρ, T, x, q), q_tot),
                (x -> converted(phase, ρ, T, q_tot, x * q), one(FT)),
            )
            for (g, x) in single_argument
                derivative = FD.derivative(g, x)
                @test isfinite(derivative)
                difference = (g(x * (1 + h)) - g(x * (1 - h))) / (2 * h * x)
                @test derivative ≈ difference rtol = FT === Float64 ? 1e-6 : 1.0f-2
            end
        end
    end
end
nothing
