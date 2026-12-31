"""
    P3Tables{G, R}

Lookup tables that evaluate the P3 size-distribution integrals.

The rates of the ice take the tables as their argument `method`, in place of a quadrature rule.
The tables have the mean particle mass and the rime of the ice as axes, so they need no slope of the size distribution.
[`with_tables`](@ref) builds them and returns parameters that use them.

The values hold only for the parameters that the tables were built from.
A rate that reads the tables does not evaluate the terminal velocity laws of the size distributions that it takes.
[`CMP.Microphysics2MParams`](@ref) throws an `ArgumentError` for tables built from other parameters.

# Fields
$(FIELDS)
"""
struct P3Tables{G <: NamedTuple, R <: IceMassRange}
    "Table of each table group, a [`UniformTable`](@ref CloudMicrophysics.LookupTables.UniformTable), with the keys of the groups of [`P3TableGrid`](@ref)"
    groups::G
    "The constants of the mean mass coordinate of the ice, an `IceMassRange`"
    ice_mass_range::R
    "Hash of the parameters the tables were built from"
    fingerprint::UInt64
end

Adapt.@adapt_structure P3Tables

"""
    table_groups(mp, grid, generator)

Return the point function and the storage options of each table group, a `NamedTuple` with the keys of `grid.groups`.

Each entry is a `NamedTuple` of
- `point`: function that maps the coordinates of a grid point to the values of the group there,
- `logs`, `inner`: keyword arguments of [`UniformTable`](@ref CloudMicrophysics.LookupTables.UniformTable).

`point` converts the coordinate `s` of the mean mass of the ice to the log mean mass with `ice_logm̄_at`.
It then evaluates [`ice_point`](@ref), [`collision_point`](@ref) or [`rime_density_point`](@ref).

# Arguments
- `mp`: [`CMP.Microphysics2MParams`](@ref) with P3 ice
- `grid`: [`P3TableGrid`](@ref)
- `generator`: the `QuadratureRule` that evaluates the integrals
"""
function table_groups(mp, grid, generator)
    ice = ice_category(mp)
    collisions = mp.processes.liquid_ice_collisions
    mass_range = ice_mass_range(ice)
    log_mean_mass(s, w, ρ_rim) = ice_logm̄_at(s, rime_mass_fraction_at(w), ρ_rim, mass_range)
    # `f` takes the log mean mass of the ice, and the table has its coordinate `s`
    at_log_mean_mass(f) = ((s, w, ρ_rim, x...),) -> f((log_mean_mass(s, w, ρ_rim), w, ρ_rim, x...))

    collision_group(liquid) = (;
        point = at_log_mean_mass(x -> collision_point(ice, collisions, liquid, generator, x)),
        logs = (true, true, false),
        inner = false,
    )

    logR = Tuple(axis_points(first(grid.groups.cloud_rime_density)))
    # The rime density tables have no axis for the rime density of the ice and the air density
    densities = grid.rime_table_densities
    function rime_group(liquid)
        function point((s, w, logm̄))
            logm̄_ice = log_mean_mass(s, w, densities.ρ_rim)
            return rime_density_point(ice, collisions, liquid, generator, logR, densities, (logm̄_ice, w, logm̄))
        end
        return (; point, logs = nothing, inner = true)
    end

    return (;
        ice = (;
            point = at_log_mean_mass(x -> ice_point(ice, generator, x)),
            logs = (true, false, false, false, false),
            inner = false,
        ),
        cloud_collision = collision_group(mp.cloud),
        rain_collision = collision_group(mp.rain),
        cloud_rime_density = rime_group(mp.cloud),
        rain_rime_density = rime_group(mp.rain),
    )
end

"""
    with_tables(mp, ArrayType = Array; grid = P3TableGrid(mp), generator = GaussLegendre(FT, 16))

Return a copy of the parameters `mp` that reads the integrals over the size distribution of the ice from [`P3Tables`](@ref).

The tables are built from `mp` and stored in its float type `FT`, as the field `integration` of the copy.
After a change of a parameter, build new tables, see [When to rebuild the tables](@ref P3-tables-rebuild).
The function warns about a slope law that gives ice of one mean mass several slopes, see [`check_slope_law`](@ref).

# Arguments
- `mp`: [`CMP.Microphysics2MParams`](@ref) with P3 ice
- `ArrayType`: array type of the tables, such as `Array`. The tables are evaluated where this type places its elements,
  for example on a GPU.

# Keyword Arguments
- `grid`: [`P3TableGrid`](@ref) of the same parameters `mp`, which set the limits of its axes
- `generator`: `QuadratureRule` that evaluates the integrals at the points of the grid
"""
function with_tables(
    mp::CMP.Microphysics2MParams,
    ArrayType = Array;
    grid = P3TableGrid(mp),
    generator = GaussLegendre(eltype(mp), 16),
)
    (; cloud, rain, processes, air_properties) = mp
    ice = ice_category(mp)
    check_slope_law(ice)
    groups = map(table_groups(mp, grid, generator), grid.groups) do (; point, logs, inner), axes
        UniformTable(point, axes, ArrayType; logs, inner)
    end
    integration = P3Tables(groups, ice_mass_range(ice), table_fingerprint(mp))
    return CMP.Microphysics2MParams(; cloud, rain, ice, processes, air_properties, integration)
end

# The categories and the local rime density include all parameters that the tables depend on
table_fingerprint(mp) = hash((ice_category(mp), mp.processes.liquid_ice_collisions.ρ_rim_local, mp.cloud, mp.rain))

CMP.check_integration(tables::P3Tables, mp) =
    tables.fingerprint == table_fingerprint(mp) ? nothing :
    throw(
        ArgumentError(
            "the P3 tables were built from other parameters, build the parameters with P3Scheme.with_tables",
        ),
    )

Base.broadcastable(tables::P3Tables) = tuple(tables)
Base.eltype(tables::P3Tables) = eltype(tables.groups.ice)
Base.show(io::IO, tables::P3Tables) = print(io, "P3Tables{", eltype(tables), "}")
function Base.show(io::IO, ::MIME"text/plain", tables::P3Tables)
    print(io, "P3Tables{", eltype(tables), "}")
    for (name, table) in pairs(tables.groups)
        print(io, "\n  ", name, ": ", table)
    end
end
