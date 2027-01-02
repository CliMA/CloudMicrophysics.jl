using Test

import ForwardDiff as FD
import LinearAlgebra as LA
import Random
import StaticArrays as SA

import CloudMicrophysics.ExponentialIntegrators as EI

# The functions of `ExponentialIntegrators` are compared with references in
# `BigFloat`: the scalar functions and their divided differences with their
# closed forms, and the matrix functions with a Taylor series of the matrix
# exponential (scaling and squaring). The precision of the references covers
# the cancellation of the closed forms at the smallest `Float64` arguments.
const EI_REFERENCE_PRECISION = 4096

big_exp(x) = exp(-big(x))
big_phi1(x) = iszero(x) ? big(1.0) : -expm1(-big(x)) / big(x)
big_phi2(x) = iszero(x) ? big(0.5) : (1 - big_phi1(x)) / big(x)
big_psi1(x) = iszero(x) ? big(0.5) : (big_phi1(x) - big_exp(x)) / big(x)
big_psi2(x) = iszero(x) ? big(1) / 6 : (big_phi2(x) - big_psi1(x)) / big(x)
# (f(-u) - f(-v)) / (v - u), with the negative derivative `df` at u = v
big_dd(f, df, u, v) = u == v ? df(u) : (f(u) - f(v)) / (big(v) - big(u))

# error of `a` against the reference `r` in units of `eps(FT)`, relative to `r`
ulp_error(a, r, FT) = Float64(abs(big(a) - r) / abs(r)) / eps(FT)

"""
    big_exp_phi1_phi2(M)

`(exp(M), φ₁(M), φ₂(M))` of a matrix `M` in `BigFloat`: the three matrices are
the blocks of the first block row of the exponential of the block matrix
`[M I 0; 0 0 I; 0 0 0]`, which is summed as a Taylor series after scaling `M`
by a power of two, and squared back.
"""
function big_exp_phi1_phi2(M::AbstractMatrix)
    n = size(M, 1)
    A = zeros(BigFloat, 3n, 3n)
    A[1:n, 1:n] .= M
    for k in 1:(2n)
        A[k, k + n] = 1
    end
    # The scaling leaves the unit blocks, which generate φ₁ and φ₂, unscaled:
    # exp of [M/2ˢ I/2ˢ 0; 0 0 I/2ˢ; 0 0 0] squared s times is exp(A).
    s = max(0, ceil(Int, log2(max(Float64(LA.opnorm(A, 1)), 1.0))) + 4)
    A_s = A / big(2)^s
    E = Matrix{BigFloat}(LA.I, 3n, 3n)
    term = copy(E)
    for k in 1:200
        term = term * A_s / k
        E += term
    end
    for _ in 1:s
        E = E * E
    end
    return (E[1:n, 1:n], E[1:n, (n + 1):(2n)], E[1:n, (2n + 1):(3n)])
end

# `Δt M` of `metzler_2x2_exp_phi1_phi2` in BigFloat
big_metzler(D1, D2, D12, D21, Δt) = big(Δt) * BigFloat[-big(D1) big(D21); big(D12) -big(D2)]

# Arguments at which the scalar functions are compared with the references: logarithmically
# spaced from the smallest normal number to the largest argument with a normal `exp(-x)`,
# the neighbors of the series cutoff, and round numbers
function scalar_arguments(FT)
    x_max = FT === Float32 ? 80 : 700
    xs = FT[10.0^e for e in range(log10(floatmin(FT)), log10(x_max); length = 1500)]
    cutoff = EI._series_cutoff(FT)
    x_lo, x_hi = cutoff, cutoff
    for _ in 1:50
        x_lo, x_hi = prevfloat(x_lo), nextfloat(x_hi)
        push!(xs, x_lo, x_hi)
    end
    return append!(xs, FT[0, floatmin(FT), eps(FT) / 2, eps(FT), 2eps(FT), 0.25, 0.5, 1, 2, cutoff])
end

"""
    scalar_errors(FT)

Largest errors of the scalar functions in units of `eps(FT)`, relative to the
references, over [`scalar_arguments`](@ref).
"""
function scalar_errors(FT)
    errors = (; exp = Ref(0.0), phi1 = Ref(0.0), phi2 = Ref(0.0), psi1 = Ref(0.0), psi2 = Ref(0.0), phi1_neg = Ref(0.0))
    update!(r, a, ref) = (r[] = max(r[], ulp_error(a, ref, FT)))
    for x in scalar_arguments(FT)
        (e, p1, p2) = EI.exp_phi1_phi2_neg(x)
        (s1, s2) = EI.psi1_psi2_neg(x)
        update!(errors.exp, e, big_exp(x))
        update!(errors.phi1, p1, big_phi1(x))
        update!(errors.phi2, p2, big_phi2(x))
        update!(errors.psi1, s1, big_psi1(x))
        update!(errors.psi2, s2, big_psi2(x))
        update!(errors.phi1_neg, EI.phi1_neg(x), big_phi1(x))
    end
    return map(r -> r[], errors)
end

# Pairs at which the divided differences are compared with the references: random pairs over
# eight decades, nearly equal and equal pairs, pairs with a zero, and pairs around the
# switches of the formulas at 1/2 and 1
function divided_difference_arguments(FT)
    rng = Random.MersenneTwister(1)
    random_argument() = FT(10.0^(8 * rand(rng) - 6))
    pairs = Tuple{FT, FT}[]
    for _ in 1:1000
        (u, v) = (random_argument(), random_argument())
        push!(pairs, (u, v), (v, u), (u, u), (zero(FT), v), (u, nextfloat(u)))
        push!(pairs, (u, u * (1 + FT(10.0^(-7 * rand(rng))))))
    end
    for switch in FT[1 // 2, 1], u in FT[0, 1e-3, 0.1, 0.2, 0.4, 0.49, 0.5, 0.9, 1]
        v_lo, v_hi = switch, switch
        push!(pairs, (u, switch))
        for _ in 1:3
            v_lo, v_hi = prevfloat(v_lo), nextfloat(v_hi)
            push!(pairs, (u, v_lo), (u, v_hi))
        end
    end
    return pairs
end

"""
    divided_difference_errors(FT)

Largest errors of the divided differences of `exp`, `φ₁` and `φ₂` in units of
`eps(FT)`, relative to the references, over
[`divided_difference_arguments`](@ref). Pairs whose difference of `exp` is
below the smallest normal number are compared with an absolute tolerance by the
caller.
"""
function divided_difference_errors(FT)
    errors = zeros(3)
    for (u, v) in divided_difference_arguments(FT)
        (_, _, dd) = EI.dd_exp_phi1_phi2_neg(u, v)
        refs = (big_dd(big_exp, big_exp, u, v), big_dd(big_phi1, big_psi1, u, v), big_dd(big_phi2, big_psi2, u, v))
        for k in 1:3
            refs[k] > floatmin(FT) || continue
            errors[k] = max(errors[k], ulp_error(dd[k], refs[k], FT))
        end
    end
    return errors
end

# Rates (D1, D2, D12, D21) and step widths Δt of the Metzler matrices compared with the references
function metzler_cases(FT)
    cases = NTuple{5, FT}[]
    for Δt in FT[1e-3, 1, 300]
        for d in FT[1e-4, 1, 50], ϵ in FT[0, 4eps(FT), 1e-7, 1e-4, 0.3]
            D1, D2 = d * (1 + ϵ), d
            push!(cases, (D1, D2, 0, 0, Δt))                # diagonal
            push!(cases, (D1, D2, D1 / 2, 0, Δt))           # triangular; a Jordan block for ϵ = 0
            push!(cases, (D2, D1, 0, D1 / 3, Δt))           # triangular, other direction
            push!(cases, (D1, D2, D1, 0, Δt))               # all of species 1 goes to species 2
            push!(cases, (D1, D2, d * FT(1e-6), d * FT(1e-6), Δt))  # weakly coupled, nearly equal eigenvalues
            push!(cases, (D1, D2, D1 / 2, D2 / 4, Δt))      # two-way transfer
            push!(cases, (D1, D2, D1, D2, Δt))              # closed two-way exchange: a zero eigenvalue
        end
    end
    push!(cases, (250, 180, 120, 90, 400))        # Δt ‖M‖ ≈ 1e5
    push!(cases, (1e3, 1e-2, 500, 5e-3, 100))     # rates that differ by 1e5
    push!(cases, (200, 200, 200, 200, 500))       # stiff closed exchange
    push!(cases, (1e-3, 2e-3, 1e-3, 0, 60))       # autoconversion-like: slow one-way transfer
    push!(cases, (0, 3e-3, 0, 3e-3, 600))         # species 1 only receives
    return cases
end

"""
    metzler_errors(FT)

Largest entry errors of `exp(Δt M)`, `φ₁(Δt M)` and `φ₂(Δt M)` over
[`metzler_cases`](@ref) in units of `eps(FT)`, relative to the largest entry of
the reference (the entries of each matrix are summed with the species, so an
entry counts by its size relative to the largest one). The error of
`exp(Δt M)` is divided by `1 + Δt max(D1, D2)`: the exponential of an
eigenvalue `-x` with a relative error `ϵ` has the relative error `x ϵ`.
"""
function metzler_errors(FT)
    errors = zeros(3)
    for (D1, D2, D12, D21, Δt) in metzler_cases(FT)
        computed = EI.metzler_2x2_exp_phi1_phi2(D1, D2, D12, D21, Δt)
        references = big_exp_phi1_phi2(big_metzler(D1, D2, D12, D21, Δt))
        condition = (1 + Δt * max(D1, D2), 1, 1)
        for k in 1:3
            scale = max(maximum(abs, references[k]), floatmin(FT))  # exp(Δt M) can underflow
            error = maximum(abs, big.(Matrix(computed[k])) - references[k]) / scale
            errors[k] = max(errors[k], Float64(error) / eps(FT) / condition[k])
        end
    end
    return errors
end

# Bounds of the errors in units of eps(FT), about twice the values measured with this file
const EI_SCALAR_BOUNDS = Dict(
    Float32 => (; exp = 1, phi1 = 2, phi2 = 3, psi1 = 5, psi2 = 22, phi1_neg = 2),
    Float64 => (; exp = 1, phi1 = 2, phi2 = 8, psi1 = 10, psi2 = 200, phi1_neg = 2),
)
const EI_DIVIDED_DIFFERENCE_BOUNDS = Dict(Float32 => (3, 6, 28), Float64 => (3, 12, 76))
const EI_METZLER_BOUNDS = Dict(Float32 => (5, 5, 5), Float64 => (5, 5, 5))

function test_scalar_functions(FT)
    @testset "scalar functions against BigFloat ($FT)" begin
        errors = scalar_errors(FT)
        for name in keys(errors)
            @test errors[name] <= EI_SCALAR_BOUNDS[FT][name]
        end
    end

    @testset "limits and special arguments ($FT)" begin
        @test EI.exp_phi1_phi2_neg(FT(0)) === (FT(1), FT(1), FT(1 // 2))
        @test EI.psi1_psi2_neg(FT(0)) === (FT(1 // 2), FT(1 // 6))
        @test EI.phi1_neg(FT(0)) === FT(1)
        @test EI.phi2_neg(FT(0)) === FT(1 // 2)
        # negative arguments are treated as zero
        @test EI.exp_phi1_phi2_neg(FT(-1)) === EI.exp_phi1_phi2_neg(FT(0))
        @test EI.psi1_psi2_neg(FT(-1)) === EI.psi1_psi2_neg(FT(0))
        @test EI.phi1_neg(FT(-1)) === FT(1)
        # x ≫ 1: exp(-x) underflows, φ₁ → 1/x, φ₂ → 1/x, ψ₁ → 1/x², ψ₂ → 1/x²
        for x in FT[1e3, 1e6, 1e15]
            (e, p1, p2) = EI.exp_phi1_phi2_neg(x)
            (s1, s2) = EI.psi1_psi2_neg(x)
            @test e == 0
            @test p1 ≈ 1 / x
            @test p2 ≈ (1 - 1 / x) / x
            @test s1 ≈ 1 / x^2
            @test s2 ≈ (1 - 2 / x) / x^2
            @test EI.phi1_neg(x) ≈ 1 / x
        end
        @test EI.exp_phi1_phi2_neg(FT(Inf)) === (FT(0), FT(0), FT(0))
        @test EI.psi1_psi2_neg(FT(Inf)) === (FT(0), FT(0))
        @test EI.phi1_neg(FT(Inf)) === FT(0)
    end

    @testset "continuity across the series switch ($FT)" begin
        cutoff = EI._series_cutoff(FT)
        below = (EI.exp_phi1_phi2_neg(cutoff)..., EI.psi1_psi2_neg(cutoff)...)
        above = (EI.exp_phi1_phi2_neg(nextfloat(cutoff))..., EI.psi1_psi2_neg(nextfloat(cutoff))...)
        # the functions change by less than a unit in the last place over one float, so the
        # two sides differ by the errors of the two formulas
        bounds = EI_SCALAR_BOUNDS[FT]
        for (b, a, bound) in zip(below, above, (bounds.exp, bounds.phi1, bounds.phi2, bounds.psi1, bounds.psi2))
            @test abs(a - b) <= (bound + 1) * eps(FT) * b
        end
    end

    @testset "monotone and positive ($FT)" begin
        xs = sort(scalar_arguments(FT))
        values = [(EI.exp_phi1_phi2_neg(x)..., EI.psi1_psi2_neg(x)...) for x in xs]
        for k in 1:5
            f = getindex.(values, k)
            @test all(>(0), f)
            # decreasing to within the errors of the two formulas at the switch
            @test all(diff(f) .<= 2 * EI_SCALAR_BOUNDS[FT][k] * eps(FT) .* f[1:(end - 1)])
        end
    end
end

function test_divided_differences(FT)
    @testset "divided differences against BigFloat ($FT)" begin
        errors = divided_difference_errors(FT)
        for k in 1:3
            @test errors[k] <= EI_DIVIDED_DIFFERENCE_BOUNDS[FT][k]
        end
    end

    @testset "divided difference of φ₁ alone ($FT)" begin
        dd_phi1(u, v) = EI.dd_phi1_neg(u, v, EI.phi1_neg(u), EI.phi1_neg(v))
        bound = FT === Float32 ? 3 : 8
        for (u, v) in divided_difference_arguments(FT)
            @test abs(dd_phi1(u, v) - big_dd(big_phi1, big_psi1, u, v)) * max(u, v) <= bound * eps(FT)
        end
        tiny = nextfloat(zero(FT))
        for (u, v) in ((FT(0), FT(0)), (FT(0), tiny), (tiny, tiny), (FT(0), eps(FT)))
            @test dd_phi1(u, v) === FT(1 // 2)
        end
        @test dd_phi1(FT(800), FT(900)) ≈ 1 / (FT(800) * FT(900))
        # the values and derivatives of a `Dual` are those of `dd_exp_phi1_phi2_neg`, also if only one argument is a `Dual`
        for (u, v) in ((FT(0), FT(0)), (FT(1e-6), FT(1.2e-6)), (FT(0.3), FT(2)))
            dual = FD.Dual(u, one(FT))
            @test dd_phi1(dual, v) === EI.dd_exp_phi1_phi2_neg(dual, v)[3][2]
            @test dd_phi1(v, dual) === EI.dd_exp_phi1_phi2_neg(v, dual)[3][2]
        end
    end

    @testset "divided differences: symmetry, values and limits ($FT)" begin
        for (u, v) in ((FT(0.3), FT(2)), (FT(0), FT(0.1)), (FT(40), FT(41)), (FT(1e-8), FT(1e-8)))
            (f_u, f_v, dd) = EI.dd_exp_phi1_phi2_neg(u, v)
            @test f_u === EI.exp_phi1_phi2_neg(u)
            @test f_v === EI.exp_phi1_phi2_neg(v)
            (g_v, g_u, dd_swapped) = EI.dd_exp_phi1_phi2_neg(v, u)
            @test (g_u, g_v, dd_swapped) === (f_u, f_v, dd)
            @test all(>=(0), dd)
        end
        # at equal arguments the differences are the negative derivatives
        for x in FT[0, 1e-6, 0.1, 0.5, 1, 3, 30]
            (_, _, dd) = EI.dd_exp_phi1_phi2_neg(x, x)
            (s1, s2) = EI.psi1_psi2_neg(x)
            @test dd[1] ≈ exp(-x)
            @test dd[2] ≈ s1 rtol = 16 * eps(FT)
            @test dd[3] ≈ s2 rtol = 500 * eps(FT)
        end
        @test EI.dd_exp_phi1_phi2_neg(FT(0), FT(0))[3] === (FT(1), FT(1 // 2), FT(1 // 6))
        # subnormal and small arguments up to and across eps(FT): finite, symmetric, accurate
        sub_hi = FT === Float32 ? 3.4106f-41 * 60.0f0 : nextfloat(0.0) * 100
        small_xs = FT[zero(FT), nextfloat(zero(FT)), sub_hi, floatmin(FT) / 100, eps(FT), nextfloat(eps(FT))]
        for u in small_xs, v in (small_xs..., FT(0.5))
            (f_u, f_v, dd) = EI.dd_exp_phi1_phi2_neg(u, v)
            @test all(isfinite, dd) && all(>=(0), dd)
            @test EI.dd_exp_phi1_phi2_neg(v, u)[3] === dd
            refs = (big_dd(big_exp, big_exp, u, v), big_dd(big_phi1, big_psi1, u, v), big_dd(big_phi2, big_psi2, u, v))
            for k in 1:3
                @test ulp_error(dd[k], refs[k], FT) <= 2
            end
        end
        # differences whose exponentials underflow are zero or subnormal, and finite
        (_, _, dd) = EI.dd_exp_phi1_phi2_neg(FT(800), FT(900))
        @test dd[1] == 0
        @test dd[2] ≈ 1 / (FT(800) * FT(900))
        @test all(isfinite, dd)
    end
end

function test_metzler(FT)
    @testset "Metzler matrix functions against BigFloat ($FT)" begin
        errors = metzler_errors(FT)
        for k in 1:3
            @test errors[k] <= EI_METZLER_BOUNDS[FT][k]
        end
    end

    @testset "Metzler matrix functions: properties ($FT)" begin
        for (D1, D2, D12, D21, Δt) in metzler_cases(FT)
            (E, Φ₁, Φ₂) = EI.metzler_2x2_exp_phi1_phi2(D1, D2, D12, D21, Δt)
            @test E isa SA.SMatrix{2, 2, FT} && Φ₁ isa SA.SMatrix{2, 2, FT} && Φ₂ isa SA.SMatrix{2, 2, FT}
            @test all(isfinite, E) && all(isfinite, Φ₁) && all(isfinite, Φ₂)
            @test all(>=(0), E) && all(>=(0), Φ₁) && all(>=(0), Φ₂)
            M = SA.SMatrix{2, 2, FT}(-D1, D12, D21, -D2)
            @test all(map(≈, EI.metzler_2x2_exp_phi1_phi2(M, Δt), (E, Φ₁, Φ₂)))

            # the step from q₀ with the source b satisfies q(Δt) - q₀ = Δt (M q̄ + b)
            q₀ = SA.SVector{2, FT}(1.2e-3, 0.7e-3)
            b = SA.SVector{2, FT}(3e-6, 1.5e-6)
            q_new = E * q₀ + Δt * (Φ₁ * b)
            q_mean = Φ₁ * q₀ + Δt * (Φ₂ * b)
            scale = max(maximum(q₀), Δt * maximum(b), Δt * maximum(abs, M) * maximum(q_mean))
            @test isapprox(q_new - q₀, Δt * (M * q_mean + b); atol = 16 * eps(FT) * scale)

            # a transfer that is all of the decay of its donor conserves the sum of the species
            if D12 == D1 && D21 == D2
                @test sum(E; dims = 1) ≈ SA.SMatrix{1, 2, FT}(1, 1) rtol = 8 * eps(FT)
                @test sum(Φ₁; dims = 1) ≈ SA.SMatrix{1, 2, FT}(1, 1) rtol = 8 * eps(FT)
                @test sum(Φ₂; dims = 1) ≈ SA.SMatrix{1, 2, FT}(1 // 2, 1 // 2) rtol = 8 * eps(FT)
            end
        end
    end

    @testset "Metzler matrix functions: limits ($FT)" begin
        I2 = SA.SMatrix{2, 2, FT}(1, 0, 0, 1)
        @test EI.metzler_2x2_exp_phi1_phi2(FT(0), FT(0), FT(0), FT(0), FT(300)) === (I2, I2, I2 / 2)
        @test EI.metzler_2x2_exp_phi1_phi2(FT(1), FT(2), FT(1), FT(1), FT(0)) === (I2, I2, I2 / 2)
        # negative rates are treated as zero
        @test EI.metzler_2x2_exp_phi1_phi2(FT(-1), FT(0), FT(-1), FT(0), FT(1)) === (I2, I2, I2 / 2)
        # diagonal and triangular matrices have the scalar functions on the diagonal
        for (D1, D2) in ((FT(0.01), FT(0.5)), (FT(0.5), FT(0.01)), (FT(0.2), FT(0.2))), D12 in (FT(0), FT(0.005))
            Δt = FT(7)
            (E, Φ₁, Φ₂) = EI.metzler_2x2_exp_phi1_phi2(D1, D2, D12, FT(0), Δt)
            f1 = EI.exp_phi1_phi2_neg(D1 * Δt)
            f2 = EI.exp_phi1_phi2_neg(D2 * Δt)
            @test (E[1, 1], Φ₁[1, 1], Φ₂[1, 1]) === f1
            @test (E[2, 2], Φ₁[2, 2], Φ₂[2, 2]) === f2
            @test E[1, 2] == 0 && Φ₁[1, 2] == 0 && Φ₂[1, 2] == 0
            @test (E[2, 1] == 0) == (D12 == 0)
        end
        # rates whose product underflows
        tiny = sqrt(floatmin(FT)) / 8
        (E, Φ₁, Φ₂) = EI.metzler_2x2_exp_phi1_phi2(tiny, tiny, tiny, tiny, FT(1))
        @test E ≈ I2 && Φ₁ ≈ I2 && Φ₂ ≈ I2 / 2
        @test E[2, 1] > 0 && E[1, 2] > 0
        # subnormal rates (whose reciprocals overflow to Inf): zero, one-way, two-way, and mixed off-diagonals
        sub_rate = FT === Float32 ? 3.4106f-41 : nextfloat(0.0) * 100
        sub_cases = (
            (sub_rate, zero(FT), zero(FT), zero(FT), FT(60)),
            (nextfloat(zero(FT)), zero(FT), zero(FT), zero(FT), one(FT)),
            (floatmin(FT) / 100, zero(FT), zero(FT), zero(FT), one(FT)),
            (sub_rate, zero(FT), sub_rate, zero(FT), FT(60)),
            (zero(FT), sub_rate, zero(FT), sub_rate, FT(60)),
            (sub_rate, sub_rate / 2, sub_rate, sub_rate / 2, FT(60)),
            (nextfloat(zero(FT)), nextfloat(zero(FT)), nextfloat(zero(FT)), nextfloat(zero(FT)), one(FT)),
            (floatmin(FT) / 100, floatmin(FT) / 200, floatmin(FT) / 100, floatmin(FT) / 200, one(FT)),
        )
        for case in sub_cases
            (E, Φ₁, Φ₂) = EI.metzler_2x2_exp_phi1_phi2(case...)
            @test all(isfinite, E) && all(isfinite, Φ₁) && all(isfinite, Φ₂)
            @test all(>=(0), E) && all(>=(0), Φ₁) && all(>=(0), Φ₂)
            @test E ≈ I2 && Φ₁ ≈ I2 && Φ₂ ≈ I2 / 2
        end
        # mixed subnormal and normal decay rates
        (E_mix, Φ₁_mix, Φ₂_mix) = EI.metzler_2x2_exp_phi1_phi2(sub_rate, one(FT), zero(FT), zero(FT), FT(60))
        @test all(isfinite, E_mix) && all(isfinite, Φ₁_mix) && all(isfinite, Φ₂_mix)
        @test (E_mix[1, 1], Φ₁_mix[1, 1], Φ₂_mix[1, 1]) === (one(FT), one(FT), FT(1 // 2))
        @test (E_mix[2, 2], Φ₁_mix[2, 2], Φ₂_mix[2, 2]) === EI.exp_phi1_phi2_neg(FT(60))
        # a stiff matrix leaves the equilibrium of the closed exchange
        (E, _, _) = EI.metzler_2x2_exp_phi1_phi2(FT(3e4), FT(1e4), FT(3e4), FT(1e4), FT(600))
        @test E ≈ SA.SMatrix{2, 2, FT}(1 // 4, 3 // 4, 1 // 4, 3 // 4)
    end

    @testset "metzler_det ($FT)" begin
        # rates that agree to a few units in the last place: the determinant keeps its relative accuracy
        D = FT(0.37)
        for (D1, D2, D12, D21) in (
            (D, D, prevfloat(D), prevfloat(D)),
            (nextfloat(D), D, D, prevfloat(D)),
            (D, 3D, D, 3D),
            (D, 2D, prevfloat(D), 2D),
            (2D, D, D / 3, D / 5),
            (D, D / 7, 0, D / 7),
        )
            exact = big(D1) * big(D2) - big(D12) * big(D21)
            det = EI.metzler_det(D1, D2, D12, D21)
            @test det >= 0
            @test isapprox(det, exact; rtol = 4 * eps(FT), atol = 0)
        end
        # the supplied determinant sets the slow eigenvalue
        (E, _, _) = EI.metzler_2x2_exp_phi1_phi2(D, D, D, D, FT(10), FT(0))
        @test sum(E; dims = 1) ≈ SA.SMatrix{1, 2, FT}(1, 1)
    end
end

function test_forwarddiff(FT)
    derivative_tolerance = FT === Float32 ? 2.0f-4 : 1e-10
    @testset "ForwardDiff: scalar functions ($FT)" begin
        for x in FT[0, eps(FT) / 4, 1e-4, 0.1, 0.25, 0.5, 1, 1.5, 7, 40]
            dual = FD.Dual(x, one(FT))
            (e, p1, p2) = EI.exp_phi1_phi2_neg(dual)
            (s1, s2) = EI.psi1_psi2_neg(dual)
            p1_alone = EI.phi1_neg(dual)
            # the values are those of the float arguments, to the rounding of fused operations
            @test all(
                map((a, b) -> isapprox(a, b; rtol = 4 * eps(FT)), FD.value.((e, p1, p2)), EI.exp_phi1_phi2_neg(x)),
            )
            @test all(map((a, b) -> isapprox(a, b; rtol = 4 * eps(FT)), FD.value.((s1, s2)), EI.psi1_psi2_neg(x)))
            @test FD.value(p1_alone) === EI.phi1_neg(x)
            # d/dx exp(-x) = -exp(-x), d/dx φ₁(-x) = -ψ₁(x), d/dx φ₂(-x) = -ψ₂(x)
            @test FD.partials(e, 1) ≈ -FT(big_exp(x)) rtol = derivative_tolerance
            @test FD.partials(p1, 1) ≈ -FT(big_psi1(x)) rtol = derivative_tolerance
            @test FD.partials(p1_alone, 1) ≈ -FT(big_psi1(x)) rtol = derivative_tolerance
            @test FD.partials(p2, 1) ≈ -FT(big_psi2(x)) rtol = derivative_tolerance
            # ψ₁' and ψ₂' from a difference of the references
            h = max(x, one(FT)) * FT(1e-3)
            for (s, big_psi) in ((s1, big_psi1), (s2, big_psi2))
                reference = (big_psi(x + big(h)) - big_psi(max(x - big(h), 0))) / (x + big(h) - max(x - big(h), 0))
                @test FD.partials(s, 1) ≈ FT(reference) rtol = 2e-2
            end
        end
        # negative arguments are treated as zero, with zero derivatives
        @test FD.partials(EI.phi1_neg(FD.Dual(FT(-1), one(FT))), 1) == 0
        @test all(iszero, FD.partials.(EI.exp_phi1_phi2_neg(FD.Dual(FT(-1), one(FT))), 1))
    end

    @testset "ForwardDiff: divided differences ($FT)" begin
        # at u = v, each argument has half the derivative of the function of one argument
        for x in FT[0, 0.1, 0.4, 0.5, 0.8, 1, 3]
            f(y) = collect(EI.dd_exp_phi1_phi2_neg(y, y)[3])
            g(y) = collect(EI.dd_exp_phi1_phi2_neg(y, x)[3])
            total = FD.derivative(f, x)
            partial = FD.derivative(g, x)
            @test all(isfinite, total) && all(isfinite, partial)
            @test partial ≈ total / 2 rtol = 1e3 * derivative_tolerance
        end
        for (u, v) in ((FT(0.2), FT(0.3)), (FT(0.3), FT(0.7)), (FT(0.8), FT(2)), (FT(3), FT(5)), (FT(0), FT(0.4)))
            jacobian = FD.gradient(y -> EI.dd_exp_phi1_phi2_neg(y[1], y[2])[3][2], SA.SVector(u, v))
            h = FT(1e-3)
            reference(a, b) = big_dd(big_phi1, big_psi1, a, b)
            du = (reference(u + big(h), v) - reference(u, v)) / big(h)
            dv = (reference(u, v + big(h)) - reference(u, v)) / big(h)
            @test jacobian[1] ≈ FT(du) rtol = 1e-2
            @test jacobian[2] ≈ FT(dv) rtol = 1e-2
        end
        # subnormal and small arguments up to eps(FT): finite and exact first-order derivative -1/6
        sub_hi = FT === Float32 ? 3.4106f-41 * 60.0f0 : nextfloat(0.0) * 100
        for (u, v) in (
            (zero(FT), sub_hi),
            (sub_hi, sub_hi),
            (nextfloat(zero(FT)), floatmin(FT) / 100),
            (zero(FT), eps(FT)),
        )
            jacobian = FD.gradient(y -> EI.dd_exp_phi1_phi2_neg(y[1], y[2])[3][2], SA.SVector(u, v))
            @test all(isfinite, jacobian)
            @test jacobian[1] ≈ -FT(1 // 6) rtol = 4 * eps(FT)
            @test jacobian[2] ≈ -FT(1 // 6) rtol = 4 * eps(FT)
        end
    end

    @testset "ForwardDiff: Metzler matrix functions ($FT)" begin
        # derivative with respect to each rate and the step width, against a difference of the references
        sub_rate = FT === Float32 ? 3.4106f-41 : nextfloat(0.0) * 100
        cases = (
            (FT(0.02), FT(0.05), FT(0.01), FT(0.03), FT(20)),  # two-way transfer
            (FT(0.02), FT(0.05), FT(0.02), FT(0), FT(20)),     # triangular
            (FT(0.05), FT(0.02), FT(0), FT(0.01), FT(20)),     # triangular, other direction
            (FT(0.03), FT(0.03), FT(0.01), FT(0), FT(20)),     # equal decay rates (Jordan block)
            (FT(0.03), FT(0.03), FT(0), FT(0), FT(20)),        # equal decay rates, diagonal
            (FT(0), FT(0), FT(0), FT(0), FT(20)),              # zero matrix
            (FT(2), FT(5), FT(1), FT(3), FT(300)),             # stiff
            (sub_rate, zero(FT), zero(FT), zero(FT), FT(60)),  # subnormal diagonal
            (sub_rate, zero(FT), sub_rate, zero(FT), FT(60)),  # subnormal triangular
            (floatmin(FT) / 100, floatmin(FT) / 200, floatmin(FT) / 100, floatmin(FT) / 200, one(FT)),  # subnormal two-way
        )
        flatten(t) = vcat(map(vec, t)...)
        for case in cases
            args = SA.SVector(case)
            jacobian = FD.jacobian(y -> flatten(EI.metzler_2x2_exp_phi1_phi2(y...)), args)
            @test all(isfinite, jacobian)
            value = flatten(EI.metzler_2x2_exp_phi1_phi2(FD.Dual.(case, one(FT))...))
            @test FD.value.(value) ≈ flatten(EI.metzler_2x2_exp_phi1_phi2(case...)) rtol = 8 * eps(FT)
            reference(y) = flatten(big_exp_phi1_phi2(big_metzler(y...)))
            for k in 1:5
                # one-sided difference in the direction that keeps the rates non-negative
                h = max(big(case[k]), big(1e-2)) * big(1e-20)
                shifted = ntuple(j -> big(case[j]) + (j == k) * h, 5)
                derivative = (reference(shifted) - reference(big.(case))) / h
                # the derivative with respect to a transfer that is zero is one-sided; a matrix
                # with equal decay rates and no transfer is diagonal on one side of it only
                is_two_sided = !(case[k] == 0 && k in (3, 4) && case[1] == case[2])
                is_two_sided || continue
                scale = maximum(abs, derivative)
                @test isapprox(jacobian[:, k], FT.(derivative); atol = 1e3 * derivative_tolerance * scale)
            end
        end
    end
end

function test_inference(FT)
    @testset "inference and return types ($FT)" begin
        x = FT(0.3)
        dual = FD.Dual(x, one(FT))
        for y in (x, dual)
            Y = typeof(y)
            @test @inferred(EI.phi1_neg(y)) isa Y
            @test @inferred(EI.phi2_neg(y)) isa Y
            @test @inferred(EI.exp_phi1_phi2_neg(y)) isa NTuple{3, Y}
            @test @inferred(EI.psi1_psi2_neg(y)) isa NTuple{2, Y}
            @test @inferred(EI.dd_exp_phi1_phi2_neg(y, 2y)) isa NTuple{3, NTuple{3, Y}}
            @test @inferred(EI.dd_phi1_neg(y, 2y, EI.phi1_neg(y), EI.phi1_neg(2y))) isa Y
            @test @inferred(EI.metzler_det(y, y, y / 2, y / 3)) isa Y
            @test @inferred(EI.metzler_2x2_exp_phi1_phi2(y, 2y, y / 2, y, FT(10))) isa
                  NTuple{3, SA.SMatrix{2, 2, Y, 4}}
        end
        # arguments of different types promote
        @test EI.dd_exp_phi1_phi2_neg(dual, x)[3] isa NTuple{3, typeof(dual)}
        @test EI.metzler_2x2_exp_phi1_phi2(dual, x, x / 2, x, FT(10)) isa NTuple{3, SA.SMatrix{2, 2, typeof(dual), 4}}
    end
end

@testset "ExponentialIntegrators" begin
    setprecision(BigFloat, EI_REFERENCE_PRECISION) do
        @testset "reference matrix functions" begin
            # the reference of the matrix functions reproduces the scalar closed forms
            for x in (0.0, 1e-3, 0.7, 30.0, 5e4)
                (E, Φ₁, Φ₂) = big_exp_phi1_phi2(fill(-big(x), 1, 1))
                @test E[1] ≈ big_exp(x) rtol = 1e-60
                @test Φ₁[1] ≈ big_phi1(x) rtol = 1e-60
                @test Φ₂[1] ≈ big_phi2(x) rtol = 1e-60
            end
        end
        for FT in (Float32, Float64)
            test_scalar_functions(FT)
            test_divided_differences(FT)
            test_metzler(FT)
            test_forwarddiff(FT)
            test_inference(FT)
        end
    end
end
nothing
