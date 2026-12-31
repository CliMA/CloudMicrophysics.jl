import Test as TT
import BenchmarkTools as BT
import ForwardDiff as FD
import StaticArrays as SA

import CloudMicrophysics.LookupTables as LT

function test_lookup_tables(::Type{FT}) where {FT}
    TT.@testset "table of a function ($FT)" begin
        axes = (LT.table_axis(FT, -1, 2, 4), LT.table_axis(FT, 0, 1, 3), LT.table_axis(FT, 10, 20, 5))
        f(x, y, z) = 1 + x - 2y + z / 10 + x * y * z / 100
        g(x, y, z) = exp(x - y + z / 20)
        t = LT.UniformTable(((x, y, z),) -> SA.SVector(f(x, y, z), g(x, y, z)), axes; logs = (false, true))
        TT.@test t isa LT.UniformTable{FT, 3, 2} && size(t.data) == (2, 4, 3, 5)
        # the interpolation is exact for a function that is linear in each coordinate
        rtol = 10eps(FT)
        for (x, y, z) in ((-1, 0, 10), (2, 1, 20), (0.3, 0.7, 12.5), (1.9, 0.01, 19.9))
            (v_f, log_g) = LT.lookup(t, FT(x), FT(y), FT(z))
            TT.@test v_f ≈ f(x, y, z) rtol = rtol
            TT.@test exp(log_g) ≈ g(x, y, z) rtol = 10rtol
        end
        # a coordinate outside an axis is moved to its nearest end, and NaN to the first point
        TT.@test LT.lookup(t, FT(-5), FT(2), FT(Inf))[1] ≈ f(-1, 1, 20) rtol = rtol
        TT.@test LT.lookup(t, FT(-Inf), FT(NaN), FT(NaN))[1] ≈ f(-1, 0, 10) rtol = rtol
        TT.@test LT.uniform_index(LT.table_axis(FT(0), FT(1), 5), FT(NaN)) == (1, 0)
        TT.@test LT.uniform_index(LT.table_axis(FT(0), FT(1), 5), FT(Inf)) == (4, 1)
        # without the lookup, every component has the default value
        TT.@test LT.lookup_or(true, 7, t, FT(0.3), FT(0.7), FT(12.5)) === LT.lookup(t, FT(0.3), FT(0.7), FT(12.5))
        TT.@test LT.lookup_or(false, 7, t, FT(0.3), FT(0.7), FT(12.5)) === SA.SVector(FT(7), FT(7))
        ∂f∂x(x) = FD.derivative(x -> LT.lookup(t, x, FT(0.5), FT(15))[1], x)
        TT.@test ∂f∂x(FT(0.3)) ≈ 1 + FT(0.5 * 15 / 100) rtol = rtol
        TT.@test ∂f∂x(FT(3)) == 0
        TT.@test (TT.@inferred LT.lookup(t, FT(0.3), FT(0.7), FT(12.5))) isa SA.SVector{2, FT}
        TT.@test (BT.@ballocated LT.lookup($t, $(FT(0.3)), $(FT(0.7)), $(FT(12.5))) samples = 1 evals = 1) == 0
    end

    TT.@testset "table of one coordinate ($FT)" begin
        t = LT.UniformTable(((x,),) -> 1 + 2x, (LT.table_axis(FT, -1, 2, 4),))
        TT.@test LT.lookup(t, FT(0.3))[1] ≈ FT(1.6) rtol = 10eps(FT)
    end

    TT.@testset "values of a function at the grid points ($FT)" begin
        axes = (LT.table_axis(FT, -1, 2, 4), LT.table_axis(FT, 0, 1, 3))
        TT.@test LT.axis_points(LT.table_axis(FT, 0, 1, 3)) == [0, 0.5, 1]
        TT.@test LT.grid_point(axes, CartesianIndex(2, 3)) === (FT(0), FT(1))
        f((x, y)) = x + 10y
        values = LT.tabulate(f, axes)
        TT.@test size(values) == (4, 3) && values[2, 3] == 10
        TT.@test values == map(I -> f(LT.grid_point(axes, I)), CartesianIndices((4, 3)))
    end

    TT.@testset "a function that gives the values on the first axis ($FT)" begin
        inner = LT.table_axis(FT, 0, 1, 5)
        axes = (LT.table_axis(FT, -1, 1, 3), LT.table_axis(FT, 0, 2, 4))
        f((x, y)) = SA.SVector(ntuple(k -> x * y + LT.axis_point(inner, k), 5))
        t = LT.UniformTable(f, (inner, axes...); inner = true)
        TT.@test t isa LT.UniformTable{FT, 3, 1} && size(t.data) == (1, 5, 3, 4)
        TT.@test LT.lookup(t, FT(0.3), FT(0.5), FT(1.5))[1] ≈ FT(0.3 + 0.75) rtol = 10eps(FT)
        TT.@test_throws DimensionMismatch LT.UniformTable(f, (LT.table_axis(FT, 0, 1, 4), axes...); inner = true)
    end

    TT.@testset "axes and values that are not valid ($FT)" begin
        TT.@test_throws ArgumentError LT.table_axis(0, 1, 1)
        TT.@test_throws ArgumentError LT.table_axis(1, 0, 4)
        axes = (LT.table_axis(FT, 0, 1, 3),)
        TT.@test_throws DomainError LT.UniformTable(((x,),) -> x, axes; logs = (true,))  # log(0) at the first point
        TT.@test_throws DomainError LT.UniformTable(((x,),) -> x / 0, axes)
    end
end

TT.@testset "Lookup tables" begin
    test_lookup_tables(Float64)
    test_lookup_tables(Float32)
end
nothing
