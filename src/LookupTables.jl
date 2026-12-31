"""
    LookupTables

Functions of a few coordinates, tabulated on uniform grids and read by multilinear interpolation.

The module of a parameterization owns the axes of its tables and the functions on them.
This module evaluates the functions at the points of the grid, stores the values and reads them:

    axes = (table_axis(x_lo, x_hi, 64), table_axis(y_lo, y_hi, 24))
    table = UniformTable(((x, y),) -> f(x, y), axes)
    lookup(table, x, y)
"""
module LookupTables

import Adapt
import DocStringExtensions: FIELDS
import StaticArrays as SA

import ClimaParams: @params

import ..Utilities as UT

"""
    TableAxis{FT}

A uniform axis of `n` points from `lo` to `hi`, with coordinates of the float type `FT`.

[`table_axis`](@ref) constructs it.
In the default mode of `ClimaParams.@params`, the values are part of the type of the axis,
as those of the parameters are.
The compiler then knows them where a table is read, and compiles the code that reads a table again for other values.

# Fields
$(FIELDS)
"""
@params struct TableAxis{FT}
    "Coordinate of the first point"
    lo::FT
    "Coordinate of the last point"
    hi::FT
    "Number of points, at least two"
    n::Int
end

"""
    table_axis([FT], lo, hi, n)

Return the [`TableAxis`](@ref) of `n` points from `lo` to `hi`, in the float type `FT`.

By default, `FT` is the float type that `lo` and `hi` promote to.
The function throws an `ArgumentError` unless `n ≥ 2` and `lo < hi`.
"""
table_axis(lo, hi, n) = table_axis(float(Base.promote_typeof(lo, hi)), lo, hi, n)
function table_axis(::Type{FT}, lo, hi, n) where {FT}
    n ≥ 2 || throw(ArgumentError("a table axis needs at least two points, got $n"))
    lo < hi || throw(ArgumentError("a table axis needs lo < hi, got lo = $lo, hi = $hi"))
    return TableAxis{FT}(lo, hi, n)
end

@inline axis_point((; lo, hi, n)::TableAxis, k) = lo + (hi - lo) * (k - 1) / (n - 1)

axis_points(axis) = [axis_point(axis, k) for k in 1:(axis.n)]

"""
    grid_point(axes, I)

Return the tuple of the coordinates of the point with the `CartesianIndex` `I` of a grid.

`axes` is the tuple of the [`TableAxis`](@ref) objects that span the grid.
Each coordinate has the float type of its axis.
"""
@inline grid_point(axes, I) = ntuple(d -> axis_point(axes[d], I[d]), Val(length(axes)))

struct GridPointFunction{F, A}
    f::F
    axes::A
end
@inline (g::GridPointFunction)(I) = g.f(grid_point(g.axes, I))

"""
    tabulate(f, axes, ArrayType = Array)

Return the array of the values of the point function `f` at the points of the grid spanned by `axes`.

The array has one dimension per axis, and its element at the index `I` is `f(grid_point(axes, I))`.
The `ArrayType` sets where the points are evaluated:
- For `Array`, tasks on all threads evaluate them, in chunks that are scheduled dynamically.
- For any other array type, a broadcast into an array of this type evaluates them, on the device of that array.

# Arguments
- `f`: point function, which maps an `NTuple` of coordinates to a number or an `SVector`
- `axes`: `NTuple` of [`TableAxis`](@ref)
- `ArrayType`: array type of the result, such as `Array`
"""
function tabulate(f, axes, ArrayType = Array)
    point = GridPointFunction(f, axes)
    return evaluate_points(point, CartesianIndices(map(a -> a.n, axes)), ArrayType)
end

function evaluate_points(point, indices, ::Type{Array})
    values = Array{typeof(point(first(indices)))}(undef, size(indices))
    chunk = cld(length(indices), 16 * Threads.nthreads())
    @sync for linear in Iterators.partition(1:length(indices), chunk)
        Threads.@spawn for i in linear
            @inbounds values[i] = point(indices[i])
        end
    end
    return values
end
function evaluate_points(point, indices, ArrayType)
    values = ArrayType{typeof(point(first(indices)))}(undef, size(indices))
    values .= point.(indices)
    return values
end

"""
    UniformTable{FT, N, K, A, X}
    UniformTable(f, axes, ArrayType = Array; logs = nothing, inner = false)

A function `f` of `N` coordinates with `K` components, stored on a grid that is uniform along each axis.

The values are those of `f` at the points of the grid spanned by `axes`, in the float type `FT` of the axes.
[`lookup`](@ref) reads all components at once by multilinear interpolation.
The constructor throws a `DomainError` for a value that is not finite,
and for a value that is not positive in a component stored as its logarithm.

# Arguments
- `f`: function that maps the `NTuple` of the coordinates of a point to a number or an `SVector` of `K` components
- `axes`: `NTuple` of `N` [`TableAxis`](@ref) objects of one float type
- `ArrayType`: array type of the table, such as `Array`

# Keyword Arguments
- `logs`: `NTuple` of `Bool`, whether each component is stored as its logarithm, by default none
- `inner`: whether one call of `f` gives the values at all points of the first axis.
  `f` then takes the coordinates of the other axes, and returns an `SVector` with one value per point of the first axis.
  The table then has one component.

# Fields
$(FIELDS)
"""
struct UniformTable{FT, N, K, A <: AbstractArray{FT}, X <: NTuple{N, TableAxis}}
    "Stored values, of size `(K, n₁, …, n_N)` for axes of `n₁` to `n_N` points"
    data::A
    "The [`TableAxis`](@ref) of each coordinate"
    axes::X
end

UniformTable{FT, N, K}(data, axes) where {FT, N, K} = UniformTable{FT, N, K, typeof(data), typeof(axes)}(data, axes)

Adapt.adapt_structure(to, t::UniformTable{FT, N, K}) where {FT, N, K} =
    UniformTable{FT, N, K}(Adapt.adapt(to, t.data), t.axes)

function UniformTable(
    f, axes::Tuple{TableAxis{FT}, Vararg{TableAxis{FT}}}, ArrayType = Array; logs = nothing, inner = false,
) where {FT}
    values = tabulate(f, inner ? Base.tail(axes) : axes, ArrayType)
    K = component_count(eltype(values))
    inner && K != first(axes).n &&
        throw(DimensionMismatch("$K values per point on an inner axis of $(first(axes).n) points"))
    data = component_array(values, K)
    data = stored_components(inner ? reshape(data, 1, size(data)...) : data, logs)
    return UniformTable{FT, length(axes), inner ? 1 : K}(device_array(values, convert(Array{FT}, data)), axes)
end

component_count(::Type{<:Real}) = 1
component_count(::Type{<:SA.SVector{K}}) where {K} = K

function component_array(values, K)
    host = host_array(values)
    data = Array{float(eltype(eltype(host)))}(undef, K, size(host)...)
    for I in CartesianIndices(host), k in 1:K
        data[k, I] = host[I][k]
    end
    return data
end

host_array(values::Array) = values
host_array(values) = Array(values)

function stored_components(data, logs)
    for I in CartesianIndices(Base.tail(size(data))), k in axes(data, 1)
        v = data[k, I]
        isfinite(v) || throw(DomainError(v, "a table value must be finite"))
        if !isnothing(logs) && logs[k]
            v > 0 || throw(DomainError(v, "a log component of a table must be positive"))
            data[k, I] = log(v)
        end
    end
    return data
end

device_array(::Array, data) = data
device_array(values, data) = copyto!(similar(values, eltype(data), size(data)), data)

Base.eltype(::UniformTable{FT}) where {FT} = FT
Base.show(io::IO, t::UniformTable{FT, N, K}) where {FT, N, K} =
    print(io, "UniformTable{", FT, "}(", join(Base.tail(size(t.data)), "×"), K == 1 ? "" : ", $K components", ")")

"""
    uniform_index(axis, x)

Return the index of the lower point of the cell that contains `x`, and the fraction of the cell below `x`.

The cell is the interval between two adjacent points of the [`TableAxis`](@ref) `axis`.
A coordinate outside the axis, including `±Inf`, is moved to the nearest end, and `NaN` to the first point.
The fraction keeps the partials of a `ForwardDiff.Dual` coordinate, and the index has none.
"""
@inline function uniform_index((; lo, hi, n)::TableAxis, x)
    t = (x - lo) / (hi - lo) * (n - 1)
    t = ifelse(isnan(t), zero(t), clamp(t, zero(t), oftype(t, n - 1)))
    i = min(unsafe_trunc(Int, UT.primal_value(t)), n - 2)
    return (i + 1, t - i)
end

"""
    lookup(t, x...)

Return the `SVector` of the components of the table `t` at the coordinates `x` by multilinear interpolation.

- A component that the table stores as its logarithm is returned as its logarithm.
- A coordinate outside the grid is moved to the nearest edge, and `NaN` to the first point of its axis.
- A coordinate with partials, such as a `ForwardDiff.Dual`, gives the derivative of the interpolation along its axis.

# Arguments
- `t`: [`UniformTable`](@ref)
- `x`: one coordinate per axis of the table
"""
@inline lookup(t::UniformTable{FT, N}, x::Vararg{Real, N}) where {FT, N} =
    interpolate(t, map(uniform_index, t.axes, x))

"""
    lookup_or(present, default, t, x...)

Return [`lookup`](@ref)`(t, x...)` if `present` is `true`, and an `SVector` with the components `default` otherwise.

Both results have the same type.
If `present` is `false`, the function does not read the table.
"""
@inline function lookup_or(present, default, t::UniformTable{FT, N, K}, x::Vararg{Real, N}) where {FT, N, K}
    T = Base.promote_typeof(zero(FT), x...)
    return present ? lookup(t, x...) : SA.SVector(ntuple(@inline(_ -> T(default)), Val(K)))
end

"""
    interpolate(t, cells)

Return the `SVector` of the components of the [`UniformTable`](@ref) `t` by multilinear interpolation in one grid cell.

`cells` is the tuple of the results of `uniform_index`, one per axis, which give the cell and the position in it.
"""
@inline function interpolate(t::UniformTable{FT, N, K}, cells) where {FT, N, K}
    (; data) = t
    T = Base.promote_typeof(zero(FT), map(last, cells)...)
    # The linear index of the first component at the lower corner, and the stride of each axis
    strides = Base.front(accumulate(*, (K, map(a -> a.n, t.axes)...)))
    base = 1 + sum(ntuple(d -> (first(cells[d]) - 1) * strides[d], Val(N)))
    N == 1 && return interpolate_line(data, base, strides[1], last(cells[1]), Val(K))
    # Interpolate along the first two axes at each corner of the other axes
    a₁, a₂ = last(cells[1]), last(cells[2])
    v = zero(SA.SVector{K, T})
    @inbounds for c in 0:(2 ^ (N - 2) - 1)
        upper = ntuple(d -> isodd(c >> (d - 1)), Val(N - 2))
        offset = base + sum(ntuple(d -> ifelse(upper[d], strides[d + 2], 0), Val(N - 2)); init = 0)
        w = prod(ntuple(d -> ifelse(upper[d], last(cells[d + 2]), 1 - last(cells[d + 2])), Val(N - 2)); init = one(T))
        lower = interpolate_line(data, offset, strides[1], a₁, Val(K))
        higher = interpolate_line(data, offset + strides[2], strides[1], a₁, Val(K))
        v += w * ((1 - a₂) * lower + a₂ * higher)
    end
    return v
end

@inline function interpolate_line(data, offset, stride, a, ::Val{K}) where {K}
    lower = SA.SVector(ntuple(k -> @inbounds(data[offset + k - 1]), Val(K)))
    higher = SA.SVector(ntuple(k -> @inbounds(data[offset + stride + k - 1]), Val(K)))
    return (1 - a) * lower + a * higher
end

end # module LookupTables
