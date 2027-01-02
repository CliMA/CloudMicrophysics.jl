using Test
import ForwardDiff as FD
import CloudMicrophysics.Common as CO
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Utilities as UT

# `rime_density` and `rime_mass_fraction` must agree between `Float32` and `Float64`
# to ordinary single-precision rounding across the physical parameter range, not to a
# precision-dependent regularization artifact.
@testset "rime_density / rime_mass_fraction: Float32-Float64 consistency" begin
    @testset "a state with a small, proportionally consistent (q_rim, b_rim) pair" begin
        q_rim, b_rim = 1.2176073047297676e-4, 1.2132270859560276e-6
        ρ_rim64 = UT.rime_density(q_rim, b_rim)
        ρ_rim32 = UT.rime_density(Float32(q_rim), Float32(b_rim))
        @test isapprox(Float64(ρ_rim32), ρ_rim64; rtol = 1e-5)
    end

    @testset "sweep over a physically plausible (F_rim, ρ_rim) grid" begin
        for q_ice in (1e-6, 1e-4, 1e-2), F_rim in (0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99),
            ρ_rim_true in (50.0, 100.0, 400.0, 700.0, 900.0)

            q_rim = F_rim * q_ice
            b_rim = q_rim / ρ_rim_true
            ρ_rim64 = UT.rime_density(q_rim, b_rim)
            ρ_rim32 = UT.rime_density(Float32(q_rim), Float32(b_rim))
            relerr = abs(Float64(ρ_rim32) - ρ_rim64) / ρ_rim64
            @test relerr < 1e-4
        end
    end

    @testset "sweep over a physically plausible F_rim grid (rime_mass_fraction)" begin
        for q_ice in (1e-6, 1e-4, 1e-2), F_rim_true in (0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99)
            q_rim = F_rim_true * q_ice
            F_rim64 = UT.rime_mass_fraction(q_rim, q_ice)
            F_rim32 = UT.rime_mass_fraction(Float32(q_rim), Float32(q_ice))
            relerr = abs(Float64(F_rim32) - F_rim64) / F_rim64
            @test relerr < 1e-4
        end
    end

    @testset "a genuinely negligible rime/ice pair still regularizes to zero" begin
        for FT in (Float64, Float32)
            @test isfinite(UT.rime_density(FT(0), FT(0)))
            @test UT.rime_density(FT(0), FT(0)) == 0
            @test isfinite(UT.rime_mass_fraction(FT(0), FT(0)))
            @test UT.rime_mass_fraction(FT(0), FT(0)) == 0
        end
    end
end

# A physically admissible (q_rim, b_rim) pair must not be suppressed to zero merely
# because `b_rim` is small, as long as the pair sits above `rime_density`'s cutoff.
# Only a pair genuinely below that cutoff regularizes to zero.
@testset "rime_density: admissible pairs are not suppressed at small b_rim" begin
    @testset "a specific admissible state at the rho_min boundary" begin
        q_rim64, b_rim64 = 3.1287404e-19, 1.961572e-21
        @test isapprox(UT.rime_density(q_rim64, b_rim64), 159.5; rtol = 1e-4)
        q_rim32, b_rim32 = Float32(q_rim64), Float32(b_rim64)
        @test isapprox(UT.rime_density(q_rim32, b_rim32), 159.5f0; rtol = 1.0f-4)
    end

    @testset "sweep: b_rim spans small scales, q_rim proportionally small" begin
        for FT in (Float64, Float32)
            for ρ_rim_true in FT[159.5, 300.0, 916.7], scale in FT[1e-10, 1e-15, 1e-20]
                b_rim = scale
                q_rim = ρ_rim_true * scale
                ρ_rim = UT.rime_density(q_rim, b_rim)
                @test isfinite(ρ_rim)
                @test isapprox(ρ_rim, ρ_rim_true; rtol = FT === Float64 ? 1e-8 : 1.0f-4)
            end
        end
    end

    @testset "a pair genuinely below the presence cutoff still regularizes to zero" begin
        for FT in (Float64, Float32)
            b_below = FT(1e-30) / 2
            @test UT.rime_density(FT(1e-10), b_below) == 0
        end
    end
end

@testset "smooth_maximum" begin
    for FT in (Float32, Float64)
        @test UT.smooth_maximum(FT(0), FT(0)) == 0
        @test UT.smooth_maximum(FT(3), FT(0)) == UT.smooth_maximum(FT(0), FT(3)) == 3
        @test UT.smooth_maximum(FT(2), FT(2)) ≈ 2 * 2^(1 / 4)
        # the powers do not overflow or underflow
        for scale in (floatmin(FT), sqrt(floatmax(FT)), floatmax(FT) / 4)
            @test UT.smooth_maximum(2scale, scale) ≈ scale * FT(17)^(1 / 4)
        end
        # the derivative is continuous where the larger argument changes
        for X in (0.1, prevfloat(FT(1)), 1, nextfloat(FT(1)), 10)
            ∂f = FD.derivative(b -> UT.smooth_maximum(FT(2), b), FT(2X))
            @test ∂f ≈ X^3 * (1 + X^4)^(-3 / 4) rtol = 16eps(FT)
        end
        # with a `Dual` in either argument, the result is a `Dual` and its type is inferred
        for (a, b) in ((FT(1), FD.Dual(FT(2), FT(1))), (FD.Dual(FT(1), FT(1)), FT(2)))
            @test (@inferred UT.smooth_maximum(a, b)) isa FD.Dual
        end
    end
end

@testset "guarded_quotient" begin
    for FT in (Float64, Float32)
        # A `Dual` whose value is zero and whose partials are not: the value decides
        # presence, while the `Dual` comparison reads the same number as present.
        rate = FD.Dual{Nothing}(FT(0), FT(1), FT(0))
        q = FD.Dual{Nothing}(FT(0), FT(0), FT(1))
        @test !(FD.value(q) > zero(FD.value(q)))
        @test q > zero(q)

        f = UT.guarded_quotient(rate, q)
        @test iszero(FD.value(f))
        @test all(iszero, FD.partials(f))

        # The exact quotient, with finite partials, where the denominator is present.
        qp = FD.Dual{Nothing}(FT(2), FT(0), FT(1))
        rp = FD.Dual{Nothing}(FT(3), FT(1), FT(0))
        @test FD.value(UT.guarded_quotient(rp, qp)) == FT(1.5)
        @test all(isfinite, FD.partials(UT.guarded_quotient(rp, qp)))

        # `absent` is returned unchanged, and defaults to zero.
        @test UT.guarded_quotient(rate, q, oftype(FD.value(q), Inf)) == FT(Inf)
        @test UT.guarded_quotient(FT(1), FT(0)) == 0
    end
end

@testset "nearest_admissible_b" begin
    for FT in (Float64, Float32)
        ρ_min, ρ_max, q = FT(50), FT(900), FT(1e-4)

        # A ratio already in range returns the trial value itself.
        b_ok = q / FT(400)
        @test UT.nearest_admissible_b(q, b_ok, ρ_min, ρ_max) === b_ok

        # A ratio out of range returns the nearer endpoint.
        @test UT.nearest_admissible_b(q, q / FT(2000), ρ_min, ρ_max) ≈ q / ρ_max
        @test UT.nearest_admissible_b(q, q / FT(10), ρ_min, ρ_max) ≈ q / ρ_min

        # No mass pairs with no volume.
        @test UT.nearest_admissible_b(zero(FT), b_ok, ρ_min, ρ_max) == 0

        for ρ_trial in FT[1, 49, 50, 400, 900, 2000]
            b = UT.nearest_admissible_b(q, q / ρ_trial, ρ_min, ρ_max)
            @test q / b >= ρ_min * (1 - 4 * eps(FT))
            @test q / b <= ρ_max * (1 + 4 * eps(FT))
        end
    end
end
nothing

@testset "find_zeros" begin
    RS = UT.RS
    for FT in (Float32, Float64)
        tol = RS.SolutionTolerance(FT(1e-6))
        f(x) = (x - oftype(x, 0.23)) * (x - oftype(x, 0.51)) * (x - oftype(x, 0.86))
        args = (RS.BrentsMethod, FT(0), FT(1), Val(10))
        sol = @inferred UT.find_zeros(f, args..., Val(2), tol, 50)
        @test sol.n_found == 2 && sol.f_lo == f(FT(0))
        @test all(isapprox.(sol.roots, (FT(0.23), FT(0.51)); atol = FT(1e-5)))
        sol = UT.find_zeros(f, args..., Val(4), tol, 50)
        @test sol.n_found == 3
        @test all(isapprox.(sol.roots[1:3], (FT(0.23), FT(0.51), FT(0.86)); atol = FT(1e-5)))
        @test sol.roots[4] == FT(0)  # a zero not found is returned as `x_lo`
        sol = UT.find_zeros(x -> x + 1, args..., Val(2), tol, 50)
        @test sol.n_found == 0 && sol.roots == (FT(0), FT(0))
        sol = UT.find_zeros(x -> x - oftype(x, 0.5), args..., Val(2), tol, 50)  # a zero on a scan point
        @test sol.n_found == 1 && sol.roots[1] == FT(0.5)
    end
end

@testset "scan_zeros" begin
    RS = UT.RS
    for FT in (Float32, Float64)
        tol = RS.SolutionTolerance(FT(1e-6))
        f(x) = (x - oftype(x, 0.23)) * (x - oftype(x, 0.51)) * (x - oftype(x, 0.86))
        args = (RS.BrentsMethod, FT(0), FT(1), Val(10), Val(2), tol, 50)
        # The trapezoid rule sums x² over the scan points
        trapezoid(i, Δx) = ifelse((i == 0) | (i == 10), Δx / 2, Δx)
        sol = @inferred UT.scan_zeros(x -> (f(x), x^2), f, args..., trapezoid)
        @test sol.total ≈ FT(0.335) rtol = 10eps(FT)
        @test sol.n_found == 2 && sol.f_lo == f(FT(0))
        @test all(isapprox.(sol.roots, (FT(0.23), FT(0.51)); atol = FT(1e-5)))
        @test UT.scan_zeros(x -> (f(x), nothing), f, args..., (i, Δx) -> nothing).total === nothing
    end
end

# A real number type whose `float`, `floatmin` and `cbrt` are defined after the
# package is loaded
struct LateDefinedReal <: Real
    x::Float64
end
Base.float(::Type{LateDefinedReal}) = LateDefinedReal
Base.floatmin(::Type{LateDefinedReal}) = LateDefinedReal(floatmin(Float64))
Base.cbrt(a::LateDefinedReal) = LateDefinedReal(cbrt(a.x))

@testset "ϵ_numerics" begin
    for FT in (Float32, Float64)
        @test UT.ϵ_numerics(FT) === cbrt(floatmin(FT))
        @test UT.ϵ_numerics(one(FT)) === cbrt(floatmin(FT))
    end
    @test UT.ϵ_numerics(LateDefinedReal).x === cbrt(floatmin(Float64))
end

@testset "is_absent" begin
    for FT in (Float32, Float64)
        ϵ = UT.ϵ_numerics(FT)
        @test UT.is_absent(zero(FT)) && UT.is_absent(-one(FT)) && UT.is_absent(prevfloat(ϵ))
        @test !UT.is_absent(ϵ)
        # a derivative does not make a species present
        @test UT.is_absent(FD.Dual(zero(FT), one(FT)))
    end
end

function allocations(f::F, args::Vararg{Any, N}) where {F, N}
    f(args...)
    return @allocated f(args...)
end

@testset "precomputed" begin
    for FT in (Float32, Float64)
        vel = CMP.Chen2022VelType(FT).large_ice
        @test UT.precomputed(CO.Chen2022_large_ice_table, vel, FT(900)) === CO.Chen2022_large_ice_table(vel, FT(900))
        # an argument that is not a singleton makes `precomputed` run at run
        # time, as in the "bits" mode of ClimaParams
        @test allocations((vel, ρᵢ) -> UT.precomputed(CO.Chen2022_large_ice_table, vel, ρᵢ).Al, vel, FT(900)) == 0
    end
end
