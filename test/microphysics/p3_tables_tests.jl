include("p3_tables_helpers.jl")

function test_table_grid(FT)
    @testset "P3TableGrid bounds from the parameters" begin
        mp = CMP.Microphysics2MParams(CP.create_toml_dict(FT); with_ice = true)
        grid = P3.P3TableGrid(mp)
        @test all(a -> a isa LT.TableAxis{FT}, Iterators.flatten(values(grid.groups)))
        ends(axis) = (axis.lo, axis.hi)
        (ice_mass, w, ρ_rim, root_ρₐ) = grid.groups.ice
        @test ends(ice_mass) == ends(w) == (0, 1)
        @test ends(ρ_rim) == P3.rime_density_bounds(mp.ice.particle)
        @test all(ends(root_ρₐ) .^ 4 .≈ (0.005, 1.7))
        # The collision tables have the ranges of the ice axes, and the mean mass of the liquid as the last axis
        (; cloud_collision, rain_collision, cloud_rime_density) = grid.groups
        @test map(ends, Base.front(cloud_collision)) == map(ends, grid.groups.ice)
        (cloud_logm̄, rain_logm̄) = (last(cloud_collision), last(rain_collision))
        @test exp(cloud_logm̄.lo) ≈ mp.cloud.limits.m_min
        @test all(exp.(ends(rain_logm̄)) .≈ (mp.rain.limits.m_min, mp.rain.limits.m_max))
        logR = first(cloud_rime_density)
        @test logR.lo == -6 && logR.hi ≈ log(12) + 6
        @test ends(cloud_rime_density[2]) == ends(ice_mass)
        # Limits of the mean mass in another float type give axes in the float type of the parameters
        (; m_min, m_max) = mp.rain.limits
        limits = CMP.MeanMassLimits(; m_min = Float64(m_min), m_max = Float64(m_max))
        rain = CMP.ParticleCategory(mp.rain.particle, mp.rain.shape, limits)
        (; cloud, ice, processes, air_properties, integration) = mp
        mixed = CMP.Microphysics2MParams(; cloud, rain, ice, processes, air_properties, integration)
        @test last(P3.P3TableGrid(mixed).groups.rain_collision) isa LT.TableAxis{FT}
        for (category, axis) in ((mp.cloud, cloud_logm̄), (mp.rain, rain_logm̄))
            for logm̄ in LT.axis_points(axis), ρₐ in (FT(0.05), FT(1.35))
                (L, N) = (FT(1e-6) * ρₐ, FT(1e-6) * ρₐ / exp(logm̄))
                @test P3.liquid_table_scales(SD.SizeDistribution(category, (; L, N))).logm̄ ≈ logm̄ atol = 1e-5
            end
            # mass without number has the largest mean mass
            L = FT(1e-6)
            scales = P3.liquid_table_scales(SD.SizeDistribution(category, (; L, N = zero(L))))
            @test scales.present
            @test scales.logm̄ ≈ axis.hi atol = 1e-5
        end
        @test P3.P3TableGrid(mp; ice = (; ice_mass = 33, w = 4, ρ_rim = 3, root_ρₐ = 3)).groups.ice[3].n == 3
        # The limits of the mean mass segments are grid points only with 8k + 1 points
        @test_throws ArgumentError P3.P3TableGrid(mp; ice = (; ice_mass = 32, w = 4, ρ_rim = 3, root_ρₐ = 3))
        # There is no family of tables `liquid_ice`
        @test_throws ArgumentError P3.P3TableGrid(mp; liquid_ice = TEST_GRID.cloud_collision)

        @test_throws ArgumentError P3.liquid_mass_bounds(CMP.Rain(FT))
        @test_throws ArgumentError P3.P3TableGrid(CMP.Microphysics2MParams(CP.create_toml_dict(FT)))

        @test P3.rime_coordinate(FT(0)) == 0 && P3.rime_coordinate(FT(1)) == 1
        @test P3.rime_mass_fraction_at(P3.rime_coordinate(0.3)) ≈ 0.3
        @test P3.rime_mass_fraction_at(1.0) < 1
    end

    @testset "Mean mass coordinate of the ice tables" begin
        mp = CMP.Microphysics2MParams(CP.create_toml_dict(FT); with_ice = true)
        (; particle, shape, limits) = mp.ice
        slope = shape.μ_law
        @test P3.piecewise_linear(FT(1.5), FT.((0, 1, 2, 4)), FT.((0, 10, 30, 40))) == 20
        @test P3.piecewise_linear(FT(-Inf), FT.((0, 1, 2, 4)), FT.((5, 10, 30, 40))) == 5
        range = P3.ice_mass_range(mp.ice)
        @test exp(range.lo) ≈ limits.m_min
        @test exp(range.hi) ≈ limits.m_max
        for F_rim in FT.((0, 0.3, 0.9, 0.9999)), ρ_rim in FT.((200, 500, 916.7))
            coordinate(logm̄) = P3.ice_mass_coordinate(logm̄, F_rim, ρ_rim, range)
            @test coordinate.((range.lo, range.hi, FT(-Inf), FT(Inf))) == (0, 1, 0, 1)
            @test all(s -> coordinate(P3.ice_logm̄_at(s, F_rim, ρ_rim, range)) ≈ s, FT.(0.05:0.05:1))
            # The middle segment contains the mean mass at which `μ` is half of its largest value
            logm̄_μ = P3.logLdivN(
                P3.size_regimes(P3.IceParticle(particle, F_rim, ρ_rim)),
                P3.transition_logλ(slope, mp.ice),
                slope,
            )
            @test P3.ice_mass_breaks(FT)[2] < coordinate(logm̄_μ) < P3.ice_mass_breaks(FT)[3]
        end
        # The limits of the segments are points of every ice axis of the default grid
        grid = P3.P3TableGrid(mp)
        for (name, d) in ((:ice, 1), (:cloud_collision, 1), (:rain_collision, 1), (:cloud_rime_density, 2))
            @test issubset(P3.ice_mass_breaks(FT), LT.axis_points(grid.groups[name][d]))
        end
        # The transition slope of a power law gives half of its largest shape parameter
        (; a, b, c, μ_max) = slope
        for law in (slope, CMP.SlopePowerLaw(a, b, c, μ_max))
            @test P3.get_μ(law, P3.transition_logλ(law, mp.ice)) ≈ μ_max / 2 rtol = 0.01
        end
        @test P3.transition_logλ(CMP.SlopeConstant(FT(0)), mp.ice) ≈ sum(P3.logλ_bounds(mp.ice)) / 2
    end
end

function test_table_construction(FT, mp, tables)
    grid = P3.P3TableGrid(mp; TEST_GRID...)
    groups = P3.table_groups(mp, grid, P3.GaussLegendre(FT, 16))

    @testset "Point functions of the table groups" begin
        @test keys(groups) == keys(grid.groups)
        for ((; point, inner), axes) in zip(groups, grid.groups)
            a = inner ? Base.tail(axes) : axes
            x_first = LT.grid_point(a, CartesianIndex(map(_ -> 1, a)))
            x_last = LT.grid_point(a, CartesianIndex(map(ax -> ax.n, a)))
            @test isbits(point)
            @test (BT.@ballocated $point($x_first) samples = 1 evals = 1) == 0
            @test (@inferred point(x_last)) isa Union{FT, P3.SA.SVector{<:Any, FT}}
            inner && @test length(point(x_first)) == first(axes).n
        end
    end

    @testset "Tables for the whole scheme" begin
        mp_tab = P3.with_tables(mp; grid = P3.P3TableGrid(mp; TINY_GRID...))
        @test mp_tab.integration isa P3.P3Tables
        @test all(name -> getproperty(mp_tab, name) == getproperty(mp, name), (:cloud, :rain, :ice, :processes))
        @test_throws ArgumentError P3.with_tables(CMP.Microphysics2MParams(CP.create_toml_dict(FT)))
    end

    @testset "Tables of other parameters" begin
        toml = CP.create_toml_dict(FT)
        @test CMP.Microphysics2MParams(toml; with_ice = true, integration = tables).integration === tables
        terminal_velocity = CMP.MitchellHeymsfield2005VelType(toml)
        @test_throws ArgumentError CMP.Microphysics2MParams(
            toml; with_ice = true, integration = tables, terminal_velocity,
        )
        other_toml = CP.create_toml_dict(FT; override_file = Dict("SB2006_raindrops_max_mass" => Dict("value" => 4e-6)))
        @test_throws ArgumentError CMP.Microphysics2MParams(other_toml; with_ice = true, integration = tables)
        @test_throws ArgumentError CMP.Microphysics2MParams(
            CP.create_toml_dict(Float64 === FT ? Float32 : Float64);
            with_ice = true,
            integration = tables,
        )
        # Ice needs the parameters of its processes
        @test_throws ArgumentError CMP.Microphysics2MParams(;
            mp.cloud, mp.rain, mp.ice, processes = CMP.Microphysics2MProcesses(toml), mp.air_properties,
        )
        # The tables depend on the local rime density, and not on the ventilation and the time scale of wet growth
        with_parameters(; kwargs...) = begin
            params_p3 = CMP.ParametersP3(toml; kwargs...)
            processes = CMP.Microphysics2MProcesses(toml, params_p3)
            CMP.Microphysics2MParams(; mp.cloud, mp.rain, mp.ice, processes, mp.air_properties, integration = tables)
        end
        other_vent = CMP.VentilationFactor(; aᵥ = FT(1), bᵥ = FT(0.3))
        @test with_parameters(; vent = other_vent, τ_wet = FT(10)).integration === tables
        ρ_rim_local = CMP.LocalRimeDensity(; a = FT(60), b = FT(114), c = FT(-5.5), ρ_ice = FT(916.7))
        @test_throws ArgumentError with_parameters(; ρ_rim_local)
    end
end

function test_slope_law(FT, mp)
    @testset "The mean mass determines the slope of unrimed ice" begin
        (; terminal_velocity) = mp.ice.particle
        with_law(slope) = CMP.ParticleCategory(CMP.ParametersP3(CP.create_toml_dict(FT); slope); terminal_velocity)
        for law in (CMP.SmoothSlopePowerLaw(FT), CMP.SlopeConstant(FT))
            ice = with_law(law)
            @test isnothing(P3.ambiguous_mean_masses(ice))
            @test_logs P3.check_slope_law(ice)
        end

        # With `SlopePowerLaw`, the shape parameter has corners at its limits,
        # and three slopes can have the same mean mass
        ice = with_law(CMP.SlopePowerLaw(FT))
        (m̄_lo, m̄_hi) = P3.ambiguous_mean_masses(ice)
        unrimed = P3.size_regimes(P3.IceParticle(ice.particle, FT(0), ice.particle.ρ_i))
        logm̄s = P3.logLdivN.(unrimed, range(P3.logλ_bounds(ice)...; length = 4001), ice.shape.μ_law)
        crossings(m̄) = count(!iszero, diff(logm̄s .> log(m̄)))
        @test crossings(sqrt(m̄_lo * m̄_hi)) == 3
        @test crossings(m̄_lo * FT(0.99)) == crossings(m̄_hi * FT(1.01)) == 1
        mp_hard = CMP.Microphysics2MParams(; mp.cloud, mp.rain, ice, mp.processes, mp.air_properties)
        grid = P3.P3TableGrid(mp_hard; TINY_GRID...)
        tables = @test_logs (:warn, r"SlopePowerLaw gives .* several slopes") P3.with_tables(mp_hard; grid)
        @test all(isfinite, tables.integration.groups.ice.data)
    end
end

function test_tables_type(FT, mp, tables)
    ice = mp.ice
    (; groups) = tables

    @testset "P3Tables type" begin
        @test eltype(tables) == FT
        @test keys(groups) == keys(P3.P3TableGrid(mp).groups)
        @test all(t -> t isa LT.UniformTable && eltype(t) == FT, groups)
        @test groups.ice isa LT.UniformTable{FT, 4, 5}
        @test size(groups.ice.data) == (5, values(TEST_ICE_AXES)...)
        @test groups.cloud_collision isa LT.UniformTable{FT, 5, 3}
        @test groups.rain_collision isa LT.UniformTable{FT, 5, 3}
        @test groups.cloud_rime_density isa LT.UniformTable{FT, 4, 1}
        @test !isempty(sprint(show, MIME"text/plain"(), tables))

        mp_tab = CMP.Microphysics2MParams(CP.create_toml_dict(FT); with_ice = true, integration = tables)
        mp_view = Adapt.adapt(ViewAdaptor(), mp_tab)
        @test mp_view.integration.groups.ice.data isa SubArray
        @test mp_view.integration.fingerprint == tables.fingerprint
        @test mp_view.ice == mp.ice && mp_view.processes == mp.processes
        d = ice_distribution(ice, tables, FT(1e-4), FT(1e5), FT(3e-5), FT(1e-7))
        @test P3.ice_terminal_velocities(d, FT(1), mp_view.integration) ===
              P3.ice_terminal_velocities(d, FT(1), tables)
    end

    @testset "The size distribution for tables" begin
        moments = (FT(1e-4), FT(1e5), FT(3e-5), FT(1e-7))
        d = @inferred ice_distribution(ice, tables, moments...)
        @test (BT.@ballocated ice_distribution($ice, $tables, $moments...) samples = 1 evals = 1) == 0
        # The tables need no slope, so the distribution keeps the shape law
        @test d.shape === ice.shape
        d_quad = ice_distribution(ice, mp.integration, moments...)
        @test (d.particle, d.L, d.N, d.Ñ, d.m̄) === (d_quad.particle, d_quad.L, d_quad.N, d_quad.Ñ, d_quad.m̄)
        # Every table coordinate is finite without ice, and for ice mass without ice number
        for (L, N) in ((FT(0), FT(1e5)), (FT(1e-4), FT(0)), (FT(0), FT(0)))
            @test all(isfinite, P3.ice_table_key(tables, ice_distribution(ice, tables, L, N, FT(0), FT(0)), FT(1)))
        end
    end
end

# The elasticities `∂ log|y| / ∂ log x` of the outputs `f(x)` at `x`, with zero for a zero output
elasticities(f, x) = FD.jacobian(f, x) .* x' ./ map(y -> iszero(y) ? one(y) : y, f(x))

# The elasticities from central differences, which include the change of the slope.
# Under `ForwardDiff`, the quadrature holds the slope constant.
difference_elasticities(f, x) = central_differences(f, x) ./ map(y -> iszero(y) ? one(y) : y, f(x))

function test_ice_tables(FT, mp, tables)
    ice = mp.ice
    vent = mp.processes.ice_ventilation
    vel = ice.particle.terminal_velocity
    quadrature = mp.integration
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    L_ice, N_ice, L_rim, B_rim, ρₐ, T = FT(1e-4), FT(1e5), FT(3e-5), FT(1e-7), FT(0.8), FT(275.15)

    @testset "Ice tables against the quadrature" begin
        test_ice_table_accuracy(mp, tables; n_states = 400, median = 0.01, p99 = 0.12)
    end

    @testset "Ice tables at the grid points" begin
        points = map(LT.axis_points, P3.P3TableGrid(mp; ice = TEST_ICE_AXES).groups.ice)
        rtol = FT === Float64 ? 1e-10 : 1e-4
        for (i, j, k, l) in ((1, 1, 1, 1), (20, 4, 2, 3), (40, 9, 5, 4), (63, 7, 3, 2))
            s, w, ρ_rim, root_ρₐ = points[1][i], points[2][j], points[3][k], points[4][l]
            ρ = root_ρₐ^4
            logm̄ = P3.ice_logm̄_at(s, P3.rime_mass_fraction_at(w), ρ_rim, tables.ice_mass_range)
            d = P3.table_distribution(ice, logm̄, w, ρ_rim)
            values = LT.lookup(tables.groups.ice, FT.((s, w, ρ_rim, root_ρₐ))...)
            (; D̄, M_v, self_collection, v_n, v_m) = P3.ice_integrals_from(values, SD.equivalent_diameter(d), root_ρₐ)
            @test D̄ ≈ SD.mean_diameter_power(d, 1) rtol = rtol
            @test M_v ≈ P3.ventilation_moment(d, ρ, quadrature) rtol = rtol
            K = -P3.ice_self_collection(d, ρ, quadrature).∂ₜN_ice / d.Ñ^2
            @test self_collection ≈ K rtol = rtol
            # `node_self_collection` gives the rate of `ice_self_collection`, by each of its two methods
            @test P3.node_self_collection(d, ρ, quadrature) ≈ K rtol = FT === Float64 ? 1e-12 : 100eps(FT)
            @test P3.node_self_collection(d, ρ, P3.ChebyshevGauss(FT, 100)) ≈ K rtol = 1e-2
            velocities = P3.ice_terminal_velocities(d, ρ, quadrature)
            @test v_n ≈ velocities.v_n rtol = rtol
            @test v_m ≈ velocities.v_m rtol = rtol
        end
    end

    @testset "Ventilation from its two moments" begin
        d = ice_distribution(ice, quadrature, L_ice, N_ice, L_rim, B_rim)
        (a, b) = CO.ventilation_coefficients(vent, aps)
        @test d.Ñ * (a * SD.mean_diameter_power(d, 1) + b * P3.ventilation_moment(d, ρₐ, quadrature)) ≈
              P3.ice_ventilation_integral(vent, d, aps, ρₐ, quadrature) rtol = FT === Float64 ? 1e-5 : 1e-4
    end

    @testset "Absent ice gives zero under tables" begin
        for N in (N_ice, FT(0))
            d = ice_distribution(ice, tables, FT(0), N, FT(0), FT(0))
            @test P3.ice_terminal_velocities(d, ρₐ, tables) == (; v_n = 0, v_m = 0)
            @test P3.ice_self_collection(d, ρₐ, tables).∂ₜN_ice == 0
            @test P3.ice_ventilation_integral(vent, d, aps, ρₐ, tables) == 0
            @test P3.ice_melt(vent, d, aps, tps, ρₐ, T, tables) == (; ∂ₜN_ice = 0, ∂ₜL_ice = 0)
        end
    end

    d_tab = ice_distribution(ice, tables, L_ice, N_ice, L_rim, B_rim)

    @testset "The table path evaluates no quadrature node" begin
        throwing =
            (; small_ice = ThrowingVelocity(vel.small_ice.cutoff), large_ice = ThrowingVelocity(vel.large_ice.cutoff))
        category = with_terminal_velocity(ice, throwing)
        distribution(rule) = ice_distribution(category, rule, L_ice, N_ice, L_rim, B_rim)
        @test_throws Exception P3.ice_terminal_velocities(distribution(quadrature), ρₐ, quadrature)
        for f in (
            d -> P3.ice_terminal_velocities(d, ρₐ, tables), d -> P3.ice_self_collection(d, ρₐ, tables),
            d -> P3.ice_ventilation_integral(vent, d, aps, ρₐ, tables),
            d -> P3.ice_melt(vent, d, aps, tps, ρₐ, T, tables),
        )
            @test f(distribution(tables)) == f(d_tab)
        end
    end

    @testset "Inference and allocations under tables" begin
        @test (@inferred P3.ice_terminal_velocities(d_tab, ρₐ, tables)) isa @NamedTuple{v_n::FT, v_m::FT}
        @test (@inferred P3.ice_self_collection(d_tab, ρₐ, tables)).∂ₜN_ice isa FT
        @test (@inferred P3.ice_ventilation_integral(vent, d_tab, aps, ρₐ, tables)) isa FT
        @test (@inferred P3.ice_melt(vent, d_tab, aps, tps, ρₐ, T, tables)).∂ₜL_ice isa FT
        @test (BT.@ballocated P3.ice_terminal_velocities($d_tab, $ρₐ, $tables) samples = 1 evals = 1) == 0
        @test (BT.@ballocated P3.ice_self_collection($d_tab, $ρₐ, $tables) samples = 1 evals = 1) == 0
        @test (BT.@ballocated P3.ice_melt($vent, $d_tab, $aps, $tps, $ρₐ, $T, $tables) samples = 1 evals = 1) == 0
    end

    @testset "Derivatives of the ice integrals under tables" begin
        # larger particles than above, whose self-collection depends less strongly on the rime
        x = [L_ice, N_ice / 10, FT(5e-5), B_rim, ρₐ]
        integrals(rule) =
            x -> begin
                d = ice_distribution(ice, rule, x[1:4]...)
                [
                    P3.ice_terminal_velocities(d, x[5], rule).v_m,
                    P3.ice_self_collection(d, x[5], rule).∂ₜN_ice,
                    P3.ice_melt(vent, d, aps, tps, x[5], T, rule).∂ₜL_ice,
                ]
            end
        E_tab = elasticities(integrals(tables), x)
        E_quad = difference_elasticities(integrals(quadrature), x)
        @test all(isfinite, E_tab)
        # For a larger amount of the same ice, the fall speed stays the same,
        # the magnitude of the self-collection rate increases with the square of the amount,
        # and that of the melting rate in proportion to the amount
        @test sum(E_tab[:, 1:4]; dims = 2) ≈ [0, 2, 1] atol = 1000eps(FT)
        @test maximum(abs, E_tab - E_quad) < 0.1
    end
    @testset "Derivatives for traces of ice under tables" begin
        # Without the thresholds of the ice mass and of the rime volume,
        # the partials of the mean mass and of the rime density would grow as the inverse of the ice mass,
        # and those of the rime density would exceed the range of `Float32` at the smallest mass.
        integrals(x) = begin
            d = ice_distribution(ice, tables, x...)
            [P3.ice_terminal_velocities(d, ρₐ, tables).v_m, P3.ice_self_collection(d, ρₐ, tables).∂ₜN_ice,
                P3.ice_melt(vent, d, aps, tps, ρₐ, T, tables).∂ₜL_ice]
        end
        # Ice just above the threshold `ϵ_numerics`, and ice below it, which counts as absent
        for q in FT.((1.01 * UT.ϵ_numerics(FT), 1e-15, 1e-25, 1e-30, 1e-35))
            x = [q, q / FT(1e-9), q / 2, q / 2 / 500]
            @test all(isfinite, integrals(x)) && all(isfinite, FD.jacobian(integrals, x))
        end
    end
end

function test_liquid_ice_tables(FT, mp, tables)
    ice = mp.ice
    (; processes) = mp
    (; T_freeze) = processes.liquid_ice_collisions
    vel = ice.particle.terminal_velocity
    quadrature = mp.integration
    aps = CMP.AirProperties(FT)
    tps = TDI.TD.Parameters.ThermodynamicsParameters(FT)
    (; groups) = tables
    L_ice, N_ice, L_rim, B_rim, ρₐ = FT(1e-4), FT(1e4), FT(5e-5), FT(1e-7), FT(0.8)
    L_c, N_c, L_r, N_r = FT(5e-4), FT(1e8), FT(1e-4), FT(1e4)
    d_i = ice_distribution(ice, tables, L_ice, N_ice, L_rim, B_rim)
    liquid_distributions((L_c, N_c, L_r, N_r)) =
        (SD.SizeDistribution(mp.cloud, (; L = L_c, N = N_c)), SD.SizeDistribution(mp.rain, (; L = L_r, N = N_r)))
    collect_liquid(d_i, T; liquid = (L_c, N_c, L_r, N_r), ρₐ = ρₐ, rule = tables) =
        P3.collected_liquid(processes.liquid_ice_collisions, liquid_distributions(liquid)..., d_i, ρₐ, T, rule)
    collide(d_i, T; liquid = (L_c, N_c, L_r, N_r), ρₐ = ρₐ, rule = tables) =
        P3.bulk_liquid_ice_collision_sources(processes, liquid_distributions(liquid)..., d_i, aps, tps, ρₐ, T, rule)

    @testset "Liquid-ice tables against the quadrature" begin
        q = collision_error_quantiles(mp, tables, 400)
        for name in (:cloud_mass, :rain_mass, :cloud_number, :rain_number, :rain_rime_volume)
            @test q[name].median < 0.01
            @test q[name].p99 < 0.2
            @test q[name].mismatch == 0
        end
        @test q.cloud_rime_volume.median < 0.05 && q.cloud_rime_volume.p99 < 0.5
        for name in (:cloud_frozen_fraction, :rain_frozen_fraction)
            @test q[name].median < 1e-3
            @test q[name].p99 < 0.03
        end
        @test q.ice_mass_tendency.p99 < 0.12 && q.rime_volume_tendency.p99 < 0.12
    end

    @testset "Liquid-ice tables at the grid points" begin
        grid = P3.P3TableGrid(mp; TEST_GRID...)
        generator = P3.GaussLegendre(FT, 16)
        rtol = FT === Float64 ? 1e-10 : 1e-4
        collisions = processes.liquid_ice_collisions
        logm̄_at(s, w, ρ_rim, _...) = P3.ice_logm̄_at(s, P3.rime_mass_fraction_at(w), ρ_rim, tables.ice_mass_range)
        for (category, species) in ((mp.cloud, :cloud), (mp.rain, :rain))
            collision = groups[Symbol(species, :_collision)]
            axes = grid.groups[Symbol(species, :_collision)]
            for (i, j, k, l, m) in ((1, 1, 1, 1, 1), (20, 4, 2, 3, 5), (48, 9, 4, 5, 4))
                x = map((a, n) -> LT.axis_point(a, n), axes, (i, j, k, l, m))
                rates = P3.collection_integrals(
                    ice, collisions, category, generator, logm̄_at(x...), x[2], x[3], x[4]^4, x[5], (),
                )
                (log_number, log_mass, log_impact) = LT.lookup(collision, FT.(x)...)
                @test exp(log_number) / x[4]^2 ≈ rates[1] rtol = rtol
                @test exp(log_mass) / x[4]^2 ≈ rates[2] rtol = rtol
                @test log_impact ≈ rates[3] rtol = rtol
            end
            (logR_axis, axes...) = grid.groups[Symbol(species, :_rime_density)]
            x = (s, w, logm̄) = map(LT.axis_point, axes, (7, 2, 3))
            logR = LT.axis_point(logR_axis, 10)
            densities = grid.rime_table_densities
            point = (logm̄_at(s, w, densities.ρ_rim), w, densities.ρ_rim, densities.ρₐ, logm̄)
            log_impact = P3.collection_integrals(ice, collisions, category, generator, point..., ())[3]
            # The temperature at the point `logR`, where the table has the mean local rime density of the collected mass
            T°C = -exp(log_impact - logR)
            rates = P3.collection_integrals(ice, collisions, category, generator, point..., (T°C,))
            ρ′ = LT.lookup(groups[Symbol(species, :_rime_density)], FT.((logR, x...))...)[1]
            @test ρ′ ≈ rates[2] / rates[4] rtol = rtol
        end
    end

    @testset "Frozen and shed liquid" begin
        states = sample_collision_states(default_ice(), 200)
        # The temperatures are 180 K, where everything freezes, that of the sampled state, between 235 and 278 K,
        # one just below freezing, and the sampled one mapped to the range from 0 to 5 °C.
        for s in states, T in (180, s.T, 273.1, 273.15 + 5 * (s.T - 235) / 43)
            x = collision_rates(mp, tables, map(FT, (; s..., T)))
            (; cloud, rain) = x.collected
            f = frozen_fractions(x)
            @test 0 ≤ f.rain ≤ 1 && 0 ≤ f.cloud ≤ 1
            T == 180 && @test f.cloud ≈ f.rain ≈ 1
            T > 273.15 && @test f == (; cloud = 0, rain = 0)
            # The collected cloud freezes or becomes rain, and the rain that does not freeze stays rain
            (; ∂ₜL_c, ∂ₜL_r, ∂ₜL_ice) = x.sources
            @test -∂ₜL_c ≈ cloud.∂ₜL_col rtol = 10eps(FT)
            @test ∂ₜL_c + ∂ₜL_r + ∂ₜL_ice ≈ 0 atol = 10eps(FT) * (cloud.∂ₜL_col + rain.∂ₜL_col)
        end
        @test P3.log_supercooling(T_freeze - 3, T_freeze) ≈ log(FT(3))
    end

    @testset "Absent populations give zero" begin
        for N in (N_ice, FT(0)), T in (FT(265), FT(275))
            @test all(iszero, collide(ice_distribution(ice, tables, FT(0), N, FT(0), FT(0)), T))
        end
        for T in (FT(255), FT(271), FT(275))
            no_cloud = (FT(0), FT(0), L_r, N_r)
            (; cloud, rain) = collect_liquid(d_i, T; liquid = no_cloud)
            @test all(iszero, cloud) && all(>(0), rain)
            r = collide(d_i, T; liquid = no_cloud)
            @test r.∂ₜL_c == r.∂ₜN_c == r.∂ₜN_r_shedding == r.∂ₜL_c_riming == r.∂ₜB_rim_riming_c == 0
            no_rain = (L_c, N_c, FT(0), FT(0))
            (; cloud, rain) = collect_liquid(d_i, T; liquid = no_rain)
            @test all(iszero, rain) && all(>(0), cloud)
            r = collide(d_i, T; liquid = no_rain)
            @test r.∂ₜN_r == r.∂ₜN_r_shedding && r.∂ₜL_ice == -r.∂ₜL_c_riming && r.∂ₜB_rim_riming_r == 0
            @test all(iszero, collide(d_i, T; liquid = (FT(0), FT(0), FT(0), FT(0))))
        end
    end

    @testset "The table path evaluates no quadrature node" begin
        throwing = (;
            rain = ThrowingVelocity(FT(0)),
            small_ice = ThrowingVelocity(vel.small_ice.cutoff),
            large_ice = ThrowingVelocity(vel.large_ice.cutoff),
        )
        category = with_terminal_velocity(ice, throwing)
        distribution(rule) = ice_distribution(category, rule, L_ice, N_ice, L_rim, B_rim)
        @test_throws Exception collide(distribution(quadrature), FT(265); rule = quadrature)
        for T in (FT(255), FT(271), FT(275))
            @test collide(distribution(tables), T) == collide(d_i, T)
        end
    end

    @testset "Inference and allocations of the liquid-ice collisions under tables" begin
        (d_c, d_r) = liquid_distributions((L_c, N_c, L_r, N_r))
        for T in (FT(255), FT(271), FT(275))
            @test (@inferred collect_liquid(d_i, T)).rain.∂ₜB_col isa FT
            @test (@inferred collide(d_i, T)).∂ₜB_rim isa FT
            @test (BT.@ballocated P3.bulk_liquid_ice_collision_sources(
                $processes, $d_c, $d_r, $d_i, $aps, $tps, $ρₐ, $T, $tables,
            ) samples = 1 evals = 1) == 0
        end
        dual(v) = FD.Dual(v, ntuple(_ -> one(FT), 4))
        args_d = (
            mp, tables, aps, tps,
            dual.((L_ice, N_ice, L_rim, B_rim)), dual.((L_c, N_c, L_r, N_r)), dual(ρₐ), dual(FT(265)),
        )
        @test (@inferred collision_sources(args_d...)).∂ₜB_rim isa FD.Dual
        @test (BT.@ballocated collision_sources($args_d...) samples = 1 evals = 1) == 0
        # a derivative with respect to one argument alone: rime mass, rime volume, cloud mass and air density
        x = (L_ice, N_ice, L_rim, B_rim, L_c, N_c, L_r, N_r, ρₐ, FT(265))
        sources((L, N, L_rim, B_rim, L_c, N_c, L_r, N_r, ρₐ, T), rule) =
            collision_sources(mp, rule, aps, tps, (L, N, L_rim, B_rim), (L_c, N_c, L_r, N_r), ρₐ, T)
        for i in (3, 4, 5, 9)
            x_d = ntuple(j -> j == i ? FD.Dual(x[j], one(FT)) : x[j], 10)
            @test (@inferred sources(x_d, tables)).∂ₜB_rim isa FD.Dual
            @test (BT.@ballocated $sources($x_d, $tables) samples = 1 evals = 1) == 0
            r = sources(x_d, quadrature)
            @test all(v -> v isa FD.Dual && isfinite(FD.partials(v, 1)), r)
            @test all(map((v, v_d) -> isapprox(v, FD.value(v_d); rtol = 10eps(FT)), sources(x, quadrature), r))
        end
        # the derivative with respect to the air density, which acts through the fall speeds and the heat budget
        frozen(ρₐ) = sources((x[1:8]..., ρₐ, x[10]), quadrature).∂ₜL_ice
        h = FT(0.01)
        @test FD.derivative(frozen, ρₐ) ≈ (frozen(ρₐ + h) - frozen(ρₐ - h)) / 2h rtol = 1e-2
    end

    @testset "Derivatives of the liquid-ice collisions under tables" begin
        x = [L_ice, N_ice, L_rim, B_rim, L_c, N_c, L_r, N_r, FT(265), ρₐ]
        rates(rule) =
            x -> begin
                d_x = ice_distribution(ice, rule, x[1:4]...)
                (; cloud, rain) = collect_liquid(d_x, x[9]; liquid = Tuple(x[5:8]), ρₐ = x[10], rule)
                r = collide(d_x, x[9]; liquid = Tuple(x[5:8]), ρₐ = x[10], rule)
                [
                    cloud.∂ₜL_col,
                    rain.∂ₜL_col,
                    cloud.∂ₜN_col,
                    rain.∂ₜN_col,
                    r.∂ₜL_ice,
                    r.∂ₜB_rim_riming_c + r.∂ₜB_rim_riming_r,
                ]
            end
        E_tab = elasticities(rates(tables), x)
        E_quad = difference_elasticities(rates(quadrature), x)
        @test all(isfinite, E_tab)
        # The collected rates are proportional to the amount of the same ice.
        # The frozen mass increases less, because the raindrops need time to freeze.
        @test sum(E_tab[1:4, 1:4]; dims = 2) ≈ ones(FT, 4) rtol = 1e-3
        @test all(E -> 0.8 < E < 1, sum(E_tab[5:6, 1:4]; dims = 2))
        @test maximum(abs, E_tab[1:3, :] - E_quad[1:3, :]) < 0.15
        @test maximum(abs, E_tab[4, :] - E_quad[4, :]) < 0.2
        @test all(abs.(E_tab[5:6, :] - E_quad[5:6, :]) .≤ 0.05 .+ 0.4 .* abs.(E_quad[5:6, :]))
    end

    @testset "Derivatives for traces of liquid and ice under tables" begin
        ϵ = UT.ϵ_numerics(FT)
        for (q_i, q_c, q_r) in ((1e-4, 1.01ϵ, 1.01ϵ), (1.01ϵ, 1e-3, 1e-4), (1.01ϵ, 1.01ϵ, 1.01ϵ), (1e-4, 1e-3, 1.01ϵ)),
            T in (FT(180), FT(255), T_freeze - FT(1e-3), T_freeze, FT(275))

            x = FT[q_i, q_i / 1e-9, q_i / 2, q_i / 1000, q_c, q_c / 1e-11, q_r, q_r / 1e-8, T]
            rates(x) = P3.SA.SVector(
                values(
                    collide(ice_distribution(ice, tables, x[1:4]...), x[9]; liquid = Tuple(x[5:8])),
                )...,
            )
            @test all(isfinite, rates(x)) && all(isfinite, FD.jacobian(rates, x))
        end
    end
end

function test_frozen_fraction_derivatives(FT, mp, tables)
    # The fractions of the collected cloud and rain that freeze, as functions of the ice number
    fractions(rule, s, T) =
        ((N_ice,),) -> collect(values(frozen_fractions(collision_rates(mp, rule, (; s..., N_ice, T)))))

    @testset "Derivatives of the frozen fractions include the change of the slope" begin
        states = sample_collision_states(default_ice(), 2000)
        states = map(s -> map(FT, s), filter(s -> 0.01 < s.F_rim < 0.95, states))
        errors = map(enumerate(states)) do (i, s)
            # Up to 12 °C below freezing
            T = mp.processes.liquid_ice_collisions.T_freeze - FT(12 * i / length(states))
            x = [s.N_ice]
            quadrature = fractions(mp.integration, s, T)
            all(f -> 0.02 < f < 0.98, quadrature(x)) || return nothing
            ∂_tab = FD.jacobian(fractions(tables, s, T), x) .* x
            return maximum(abs, ∂_tab - central_differences(quadrature, x))
        end
        errors = sort(filter(!isnothing, errors))
        @test length(errors) > 100
        @test errors[length(errors) ÷ 2] < 0.01
        @test errors[ceil(Int, 0.95 * length(errors))] < 0.08
    end
end

@testset "P3 tables ($FT)" for FT in (Float64, Float32)
    test_table_grid(FT)
    mp = CMP.Microphysics2MParams(CP.create_toml_dict(FT); with_ice = true)
    # The comparisons with the quadrature run in Float32 only, see #834
    grid = FT === Float32 ? TEST_GRID : TINY_GRID
    tables = P3.with_tables(mp; grid = P3.P3TableGrid(mp; grid...)).integration
    test_table_construction(FT, mp, tables)
    test_slope_law(FT, mp)
    if FT === Float32
        test_tables_type(FT, mp, tables)
        test_ice_tables(FT, mp, tables)
        test_liquid_ice_tables(FT, mp, tables)
        test_frozen_fraction_derivatives(FT, mp, tables)
    end
end
nothing
