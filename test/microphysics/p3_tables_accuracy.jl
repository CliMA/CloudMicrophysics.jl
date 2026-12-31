# The errors of the P3 lookup tables against the Gauss-Legendre quadrature of order 16 of the
# parameters. The test suite does not include this file; run it with
# `julia --project=test test/microphysics/p3_tables_accuracy.jl`. To measure a proposed grid, build tables on it
# and print their errors:
#
#     mp = CMP.Microphysics2MParams(CP.create_toml_dict(Float64); with_ice = true)
#     grid = P3.P3TableGrid(mp; ice = (; ice_mass = 257, w = 33, ρ_rim = 16, root_ρₐ = 12))
#     print_table_accuracy(table_accuracy(mp, P3.with_tables(mp; grid).integration))
include("p3_tables_helpers.jl")

# The quantiles of the errors of `tables` against the quadrature of `mp`, on `n_states` seeded states.
# The errors are relative, except those of the frozen fractions, which are absolute.
function table_accuracy(mp, tables; n_states = 2000)
    collisions = collision_error_quantiles(mp, tables, n_states)
    return (; ice_error_quantiles(mp, tables, n_states)..., collisions...)
end

function print_table_accuracy(q)
    println(rpad("Quantity", 24), lpad("Median", 12), lpad("99th pct.", 12), lpad("Maximum", 12))
    for (name, v) in pairs(q)
        values = (lpad(string(round(v[k]; sigdigits = 2)), 12) for k in (:median, :p99, :max))
        println(rpad(string(name), 24), values...)
    end
end

@testset "P3 tables on the default grid ($FT)" for FT in (Float64, Float32)
    mp = CMP.Microphysics2MParams(CP.create_toml_dict(FT); with_ice = true)
    q = table_accuracy(mp, P3.with_tables(mp).integration)
    println("Errors of the P3 tables on the default grid in $FT")
    print_table_accuracy(q)
    for name in (:ventilation, :self_collection, :v_n, :v_m, :melt)
        @test q[name].median < 0.01
        @test q[name].p99 < 0.03
        @test q[name].mismatch == 0
    end
    for name in (:cloud_mass, :rain_mass, :cloud_number, :rain_number, :cloud_rime_volume, :rain_rime_volume)
        @test q[name].median < 0.01
        @test q[name].p99 < 0.05
        @test q[name].mismatch == 0
    end
    @test q.cloud_frozen_fraction.p99 < 0.01 && q.rain_frozen_fraction.p99 < 0.01
    for name in (:ice_mass_tendency, :rime_mass_tendency, :rime_volume_tendency)
        @test q[name].median < 0.01
        @test q[name].p99 < 0.05
    end
end
nothing
