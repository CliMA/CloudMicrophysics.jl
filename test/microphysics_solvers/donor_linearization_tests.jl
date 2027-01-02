using Test

import ForwardDiff as FD
import LinearAlgebra as LA
import StaticArrays as SA

import CloudMicrophysics.MicrophysicsSolvers as MS
import CloudMicrophysics.ThermodynamicsInterface as TDI

# Direct unit tests of the low-level building blocks of `MicrophysicsSolvers`:
# state types (`Condensates1M`, `WarmRain2M`), `LinearizedTendency`,
# `donor_coefficients`, `donor_linearization`, `ExponentialPropagator`,
# `exponential_solve`, `exponential_solve_within_phase`, `donor_rates`,
# `_vapor_limiter_α`, and `_heating_factor`.

# Reference `(exp(A), φ₁(A), φ₂(A))` of an `n × n` matrix `A` via scaling and squaring
# of the `3n × 3n` block matrix `[A I 0; 0 0 I; 0 0 0]`.
function block_exp_phi1_phi2(A::AbstractMatrix{Float64})
    n = size(A, 1)
    B = zeros(Float64, 3n, 3n)
    B[1:n, 1:n] .= A
    for k in 1:(2n)
        B[k, k + n] = 1.0
    end
    E = exp(B)
    return (E[1:n, 1:n], E[1:n, (n + 1):(2n)], E[1:n, (2n + 1):(3n)])
end

function rate_contribution_dl(::MS.Transfer{Donor, Receiver}, r, ::Type{Q}) where {Donor, Receiver, Q}
    dq = Base.setindex(zero(Q), -r, Donor)
    return Base.setindex(dq, dq[Receiver] + r, Receiver)
end
rate_contribution_dl(::MS.JointVaporTransfer{C}, r, ::Type{Q}) where {C, Q} = Base.setindex(zero(Q), r, C)

function test_donor_linearization_blocks(::Type{FT}) where {FT}
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    Q = MS.Condensates1M{FT}
    X = MS.WarmRain2M{FT}

    @testset "state containers and LinearizedTendency indexing ($FT)" begin
        q = Q(1e-3, 2e-4, 3e-4, 4e-4)
        @test q[:q_lcl] === q.q_lcl && q[:q_sno] === q.q_sno
        q2 = Base.setindex(q, FT(9e-4), :q_icl)
        @test q2 isa Q && q2.q_icl === FT(9e-4) && q2.q_lcl === q.q_lcl
        @test SA.similar_type(Q, Float64, SA.Size(4)) === MS.Condensates1M{Float64}

        x = X(1e-3, 5e7, 2e-4, 3e3)
        @test x[:n_lcl] === x.n_lcl && x[:q_rai] === x.q_rai
        @test SA.similar_type(X, Float64, SA.Size(4)) === MS.WarmRain2M{Float64}

        lin = MS.LinearizedTendency(Q)
        @test all(iszero, lin.M) && all(iszero, lin.e)
        lin[:q_rai, :q_lcl] = FT(2)
        lin[:q_lcl] = FT(3e-5)
        @test lin[:q_rai, :q_lcl] === FT(2)
        @test lin[:q_lcl] === FT(3e-5)
    end

    @testset "donor_coefficients and donor_linearization ($FT)" begin
        Δt = FT(60)
        q_start = Q(5e-4, 0, 2e-4, 4e-4)
        inflow = Q(0, 0, 1e-4, 0)
        q_rate = Q(4e-4, 0, 2.5e-4, 3e-4)
        pools = MS.LinearizationPools(q_rate, q_start, inflow)

        # Transfer uses `S / pools.rate[Donor]`, conserving mass between donor and receiver; an empty donor has no decay
        t_acnv = MS.Transfer(:q_lcl => :q_rai, FT(2e-6))
        t_empty_donor = MS.Transfer(:q_icl => :q_sno, FT(1e-8))
        (s_acnv, D_acnv) = @inferred MS.donor_coefficients(t_acnv, pools, Δt)
        @test s_acnv == 0 && D_acnv ≈ FT(2e-6) / q_rate.q_lcl
        (_, D_empty) = @inferred MS.donor_coefficients(t_empty_donor, pools, Δt)
        @test D_empty === zero(FT)

        # JointVaporTransfer: positive is pure source `Δq / Δt`; negative is matched decay, at most `D_max`
        t_cond = MS.JointVaporTransfer(:q_lcl, FT(1.2e-4))
        t_evap_unbounded = MS.JointVaporTransfer(:q_rai, FT(-6e-5))
        t_evap_capped = MS.JointVaporTransfer(:q_sno, FT(-3e-4), FT(1e-3))
        @test MS.donor_coefficients(t_cond, pools, Δt) == (FT(1.2e-4) / Δt, zero(FT))
        (s_eu, D_eu) = MS.donor_coefficients(t_evap_unbounded, pools, Δt)
        @test s_eu == 0 && D_eu > 0
        (s_ec, D_ec) = MS.donor_coefficients(t_evap_capped, pools, Δt)
        @test s_ec == 0 && D_ec == FT(1e-3)

        # AD derivative of `_matched_decay` at an empty pool (`total = mean = 0`) is finite (no 0 * Inf NaN)
        d_zero = FD.derivative(u -> MS._matched_decay(-u, MS.SedimentingPool(u, u), Δt), zero(FT))
        @test isfinite(d_zero)

        terms = (; t_cond, t_acnv, t_empty_donor, t_evap_unbounded, t_evap_capped)
        lin = MS.donor_linearization(terms, pools, Δt)
        @test lin[:q_lcl] ≈ FT(1.2e-4) / Δt && lin[:q_rai] == 0
        @test lin[:q_lcl, :q_lcl] ≈ -D_acnv && lin[:q_rai, :q_lcl] ≈ D_acnv
        @test lin[:q_icl, :q_icl] ≈ -D_empty && lin[:q_sno, :q_icl] ≈ D_empty
        @test lin[:q_rai, :q_rai] ≈ -D_eu && lin[:q_sno, :q_sno] ≈ -D_ec
    end

    @testset "ExponentialPropagator, exponential_solve, and within-phase solve ($FT)" begin
        Δt = FT(40)
        q = Q(8e-4, 3e-4, 2e-4, 5e-4)
        b = Q(1e-6, 5e-7, 2e-6, 1e-6)
        D_sed = Q(1e-4, 2e-4, 5e-3, 2e-3)

        # 1. Without cloud-to-precip coupling (`M_pc == 0`), `exponential_solve` is the exact
        # matrix exponential of the 4×4 block-diagonal Metzler system.
        lin_diag = MS.LinearizedTendency(Q)
        lin_diag[:q_lcl, :q_lcl] = FT(-0.02)
        lin_diag[:q_icl, :q_lcl] = FT(0.015)   # freezing within cloud block
        lin_diag[:q_icl, :q_icl] = FT(-0.01)
        lin_diag[:q_lcl, :q_icl] = FT(0.005)   # melting within cloud block
        lin_diag[:q_rai, :q_rai] = FT(-0.03)
        lin_diag[:q_sno, :q_rai] = FT(0.02)    # rain freezing within precip block
        lin_diag[:q_sno, :q_sno] = FT(-0.025)
        lin_diag[:q_rai, :q_sno] = FT(0.01)    # snow melting within precip block

        prop_diag = @inferred MS.ExponentialPropagator(lin_diag, Δt, D_sed)
        (q_new_d, q_mean_d) = @inferred MS.exponential_solve(prop_diag, q, b)
        @test all(>=(zero(FT)), q_new_d) && all(>=(zero(FT)), q_mean_d)
        A64 = Float64(Δt) * (Matrix{Float64}(lin_diag.M) - LA.Diagonal(Float64.(Vector(D_sed))))
        (E_ref, Φ1_ref, Φ2_ref) = block_exp_phi1_phi2(A64)
        q64, b64 = Float64.(Vector(q)), Float64.(Vector(b))
        @test Vector(q_new_d) ≈ E_ref * q64 + Float64(Δt) * (Φ1_ref * b64) rtol = 16 * eps(FT)
        @test Vector(q_mean_d) ≈ Φ1_ref * q64 + Float64(Δt) * (Φ2_ref * b64) rtol = 16 * eps(FT)

        # 2. With full cloud-to-precip coupling (`M_pc != 0`), verify the exact discrete conservation
        # identity `q_new - q == Δt * ((M - diag(D_sed)) * q_mean + b)` and linearity in `(q, b)`.
        lin_full = MS.LinearizedTendency(Q)
        lin_full.M .= lin_diag.M
        lin_full[:q_lcl, :q_lcl] -= FT(0.012)
        lin_full[:q_rai, :q_lcl] += FT(0.008)  # within-phase lcl -> rai
        lin_full[:q_sno, :q_lcl] += FT(0.004)  # cross-phase riming lcl -> sno
        lin_full[:q_icl, :q_icl] -= FT(0.009)
        lin_full[:q_sno, :q_icl] += FT(0.006)  # within-phase icl -> sno
        lin_full[:q_rai, :q_icl] += FT(0.003)  # cross-phase warm collision icl -> rai
        lin_full[:q_lcl] = FT(2e-6)
        lin_full[:q_icl] = FT(1e-6)

        prop_full = @inferred MS.ExponentialPropagator(lin_full, Δt, D_sed)
        (q_new, q_mean) = @inferred MS.exponential_solve(prop_full, q, b)
        M_eff = SA.SMatrix{4, 4, FT}(lin_full.M) - SA.SDiagonal(D_sed...)
        @test q_new - q ≈ Δt * (Q((M_eff * q_mean)...) + b) rtol = 16 * eps(FT)

        q_b, b_b = Q(2e-4, 5e-4, 7e-4, 1e-4), Q(3e-7, 2e-6, 0, 5e-7)
        (qn_b, qm_b) = MS.exponential_solve(prop_full, q_b, b_b)
        α, β = FT(0.35), FT(0.65)
        (qn_lin, qm_lin) = MS.exponential_solve(prop_full, α * q + β * q_b, α * b + β * b_b)
        @test qn_lin ≈ α * q_new + β * qn_b rtol = 16 * eps(FT)
        @test qm_lin ≈ α * q_mean + β * qm_b rtol = 16 * eps(FT)

        # 3. `exponential_solve_within_phase` drops all phase-changing transfers and vapor sources:
        # liquid mass and ice mass are each conserved up to sedimentation, and `phase_change_ΔT == 0`.
        S_in = Q(0, 0, 1e-6, 5e-7)
        (q_0, q_0_mean) = @inferred MS.exponential_solve_within_phase(lin_full, q, Δt, S_in, D_sed)
        @test all(>=(zero(FT)), q_0) && all(>=(zero(FT)), q_0_mean)
        Δq_0 = q_0 - q - S_in * Δt + D_sed .* q_0_mean * Δt
        @test Δq_0.q_lcl + Δq_0.q_rai ≈ zero(FT) atol = 16 * eps(FT) * sum(q)
        @test Δq_0.q_icl + Δq_0.q_sno ≈ zero(FT) atol = 16 * eps(FT) * sum(q)
        heating =
            MS.PhaseChangeHeating(MS.FixedDensityEnergy(), tps, FT(265), FT(1e-2), q.q_lcl + q.q_rai, q.q_icl + q.q_sno)
        @test abs(MS.phase_change_ΔT(heating, Δq_0)) <= 16 * eps(FT) * FT(265)
    end

    @testset "_vapor_limiter_α, _heating_factor, and donor_rates with active limiters ($FT)" begin
        Δt = FT(100)
        heating = MS.PhaseChangeHeating(MS.FixedDensityEnergy(), tps, FT(268), FT(1e-2), FT(5e-4), FT(2e-4))

        # `_heating_factor`: 1 within bound; scales `|phase_change_ΔT(heating, f * Δq)|` to `ΔT_max` when exceeded
        Δq_small = Q(1e-5, 0, 0, 0)
        @test MS._heating_factor(heating, Δq_small, FT(2)) === one(FT)
        for Δq_big in (Q(3e-3, 1e-3, 0, 0), Q(-2e-3, -1e-3, 0, 0)), ΔT_max in (FT(0.4), FT(1.5))
            f = @inferred MS._heating_factor(heating, Δq_big, ΔT_max)
            @test zero(FT) < f < one(FT)
            @test abs(MS.phase_change_ΔT(heating, f * Δq_big)) ≈ ΔT_max rtol = 16 * eps(FT)
        end

        # `_vapor_limiter_α`: 1 when sources vanish or vapor stays above linearized floor; exact scaling otherwise
        sf = (; q_smin = FT(2e-3), λ_min = FT(1.5e-4), Γ_min = FT(1.4), q_tol = FT(1e-16))
        e = Q(3e-6, 2e-6, 0, 0)
        @test MS._vapor_limiter_α(FT(0.5), FT(3e-3), e, sf, Δt) === one(FT)
        @test MS._vapor_limiter_α(FT(0.5), FT(1e-3), zero(Q), sf, Δt) === one(FT)
        ΔT1, q_v1 = FT(0.4), FT(1.85e-3)
        α = @inferred MS._vapor_limiter_α(ΔT1, q_v1, e, sf, Δt)
        gap = (sf.q_smin + sf.λ_min * ΔT1) - q_v1
        @test zero(FT) < α < one(FT)
        @test (one(FT) - α) * sf.Γ_min * sum(e) * Δt ≈ gap rtol = 16 * eps(FT)
        @test MS._vapor_limiter_α(FT(2.0), zero(FT), e, sf, Δt) === zero(FT)

        # `_exponential_cell_solve` + `donor_rates` closure when an evaporating rain pool is refilled by
        # autoconversion (`_bounded_sinks` clips rain loss to `sink_pool`) AND both `α_cap < 1` and `f_lim < 1` bind
        q_start = Q(2e-3, 1e-4, 1e-5, 0)
        S_in = Q(0, 0, 0, 0)
        D_sed = Q(0, 0, 2e-3, 0)
        pools = MS.LinearizationPools(q_start, q_start, zero(Q))
        terms = (;
            vap_icl = MS.JointVaporTransfer(:q_icl, FT(8e-4)),        # strong vapor source -> triggers α_cap & f_lim
            acnv = MS.Transfer(:q_lcl => :q_rai, FT(1.5e-5)),          # refills rain pool within step
            evap_rai = MS.JointVaporTransfer(:q_rai, FT(-9.9e-6)),     # nearly empties initial rain pool -> fast decay
            frz = MS.Transfer(:q_lcl => :q_icl, FT(3e-6)),             # cross-phase transfer
        )
        lin = MS.donor_linearization(terms, pools, Δt)
        sf_bind = (; q_smin = FT(8e-4), λ_min = FT(1e-4), Γ_min = FT(1.3), q_tol = eps(FT) * FT(1e-3))
        res = @inferred MS._exponential_cell_solve(
            heating, FT(0.08), FT(Inf), lin, terms, q_start, pools, S_in, D_sed, sf_bind, FT(9e-4), Δt,
        )
        @test zero(FT) < res.α_cap < one(FT)
        @test zero(FT) < res.f_lim < one(FT)
        # Rain evaporation rate is bounded by the `9.9e-6` kg/kg transfer despite autoconversion refilling rain
        @test -res.rates.evap_rai * Δt <= FT(9.9e-6) * (1 + 16 * eps(FT))
        Δq_mp = res.q2 - q_start - S_in * Δt + D_sed .* res.q_mean * Δt
        summed = sum(map((t, r) -> rate_contribution_dl(t, r, Q), values(terms), values(res.rates))) * Δt
        @test isapprox(summed, Δq_mp; atol = 64 * eps(FT) * sum(q_start))
    end

    @testset "decays independent of the size of the pool ($FT)" begin
        Δt = FT(60)
        pool = MS.SedimentingPool(FT(2e-4), FT(1.5e-4))
        D_part = MS._matched_decay(FT(-1e-4), pool, Δt)
        @test D_part ≈ (pool.total / pool.mean) * log(2) / Δt rtol = 8 * eps(FT)
        D_whole = MS._matched_decay(FT(-2e-4), pool, Δt)
        @test D_whole ≈ -(pool.total / pool.mean) * log(eps(FT)) / Δt rtol = 8 * eps(FT)
        q_rate = Q(4e-4, 0, 2.5e-4, 3e-4)
        D_acnv = FT(2e-6) / q_rate.q_lcl
        for scale in FT.((1, 1e-10, 1e-20, 1e-25))
            small = MS.SedimentingPool(scale * pool.total, scale * pool.mean)
            @test MS._matched_decay(-scale * FT(1e-4), small, Δt) ≈ D_part rtol = 8 * eps(FT)
            @test MS._matched_decay(-scale * FT(2e-4), small, Δt) ≈ D_whole rtol = 8 * eps(FT)
            pools = MS.LinearizationPools(scale * q_rate, scale * q_rate, zero(Q))
            t_acnv = MS.Transfer(:q_lcl => :q_rai, scale * FT(2e-6))
            @test last(MS.donor_coefficients(t_acnv, pools, Δt)) ≈ D_acnv rtol = 8 * eps(FT)
        end
        empty = MS.SedimentingPool(zero(FT), zero(FT))
        @test MS._matched_decay(zero(FT), empty, Δt) === zero(FT)
        @test FD.derivative(u -> MS._matched_decay(-u, MS.SedimentingPool(u, u), Δt), zero(FT)) == 0
        @test FD.derivative(u -> MS._ratio_to_content(u, u), zero(FT)) == 0
        # a content below floatmin / eps counts as empty, and a ratio that overflows is the largest finite number
        @test MS._ratio_to_content(one(FT), floatmin(FT)) === zero(FT)
        @test MS._ratio_to_content(one(FT), 2 * floatmin(FT) / eps(FT)) === eps(FT) / (2 * floatmin(FT))
        @test MS._ratio_to_content(floatmax(FT), one(FT) / 2) === floatmax(FT)
        # an exceedance by less than the smallest content does not limit the phase changes of the cell
        @test MS._bounded_fraction(2 * floatmin(FT), floatmin(FT)) === one(FT)
        @test MS._bounded_fraction(2 * floatmin(FT), zero(FT)) === one(FT)
        @test MS._bounded_fraction(FT(4e-3), FT(1e-3)) === FT(1 / 4)
    end
end

@testset "Donor linearization and exponential propagator blocks" begin
    for FT in (Float64, Float32)
        test_donor_linearization_blocks(FT)
    end
end
nothing
