import Test as TT
import Adapt
import ClimaParams as CP
import ForwardDiff as FD
import Random

import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.SizeDistributions as SD
import CloudMicrophysics.TerminalVelocities as TV

struct ViewAdaptor end
Adapt.adapt_storage(::ViewAdaptor, x::Array) = view(x, axes(x)...)

# The mean terminal velocities from a table against their closed forms
function test_velocity_tables(::Type{FT}) where {FT}
    toml_dict = CP.create_toml_dict(FT)
    cloud = CMP.ParticleCategory(CMP.CloudLiquid, toml_dict)
    rain = CMP.ParticleCategory(CMP.Rain, toml_dict)
    rain_SB2006 = CMP.ParticleCategory(CMP.Rain, toml_dict; terminal_velocity = CMP.SB2006VelType(toml_dict))
    table = TV.VelocityTable(rain)
    drops(L, N) = SD.SizeDistribution(rain, (; L, N))

    TT.@testset "accuracy ($FT)" begin
        rng = Random.MersenneTwister(5)
        for (category, rtol) in ((rain, 1.5e-3), (rain_SB2006, 3.5e-3), (cloud, 1.6e-2))
            (; m_min, m_max) = category.limits
            category_table = TV.VelocityTable(category)
            for _ in 1:1000
                L = FT(10.0^(-6 + 3.5 * rand(rng)))
                m̄ = FT(m_min / 2 * (4 * m_max / m_min)^rand(rng))  # within and outside the limits of the category
                ρₐ = FT(0.005 * (1.7 / 0.005)^rand(rng))
                d = SD.SizeDistribution(category, (; L, N = L / m̄))
                (tabulated, exact) = (TV.terminal_velocity(d, ρₐ, category_table), TV.terminal_velocity(d, ρₐ))
                TT.@test all(isapprox.(values(tabulated), values(exact); rtol))
            end
        end
    end

    TT.@testset "convergence with the number of points ($FT)" begin
        errors = map(((16, 6), (32, 12), (64, 24))) do points
            coarse = TV.VelocityTable(rain; points)
            m̄s = exp.(range(log(rain.limits.m_min), log(rain.limits.m_max), 57))
            maximum(Iterators.product(m̄s, FT.(range(0.005, 1.7, 31)))) do (m̄, ρₐ)
                d = drops(one(FT), 1 / FT(m̄))
                maximum(abs.(values(TV.terminal_velocity(d, ρₐ, coarse)) ./ values(TV.terminal_velocity(d, ρₐ)) .- 1))
            end
        end
        TT.@test errors[2] < errors[1] / 3 && errors[3] < errors[2] / 3
    end

    TT.@testset "states outside the table ($FT)" begin
        (L, N, ρₐ) = (FT(1e-4), FT(1e3), FT(1.1))
        TT.@test (TT.@inferred TV.terminal_velocity(drops(L, N), ρₐ, table)) isa @NamedTuple{v_n::FT, v_m::FT}
        # an air density outside the table takes the velocity times `√ρₐ` of the nearest edge
        scaled(ρₐ) = values(TV.terminal_velocity(drops(L, N), ρₐ, table)) .* sqrt(ρₐ)
        TT.@test all(isapprox.(scaled(FT(0.002)), scaled(FT(0.005)); rtol = 8 * eps(FT)))
        TT.@test all(isapprox.(scaled(FT(2)), scaled(FT(1.7)); rtol = 8 * eps(FT)))
        # with and without the table: zero without rain, and NaN for a state that is not a number
        for args in ((table,), ())
            TT.@test all(iszero, TV.terminal_velocity(drops(FT(0), N), ρₐ, args...))
            TT.@test all(iszero, TV.terminal_velocity(drops(FT(0), N), FT(NaN), args...))
            TT.@test all(isnan, TV.terminal_velocity(drops(L, FT(NaN)), ρₐ, args...))
            TT.@test all(isnan, TV.terminal_velocity(drops(FT(NaN), N), ρₐ, args...))
            TT.@test all(isnan, TV.terminal_velocity(drops(L, N), FT(NaN), args...))
        end
    end

    TT.@testset "derivatives ($FT)" begin
        (L, N, ρₐ) = (FT(3e-4), FT(2e3), FT(1.1))
        v_m(args, L, N, ρₐ) = TV.terminal_velocity(drops(L, N), ρₐ, args...).v_m
        gradient(args) = FD.gradient(y -> v_m(args, y...), [L, N, ρₐ])
        TT.@test gradient((table,)) ≈ gradient(()) rtol = 2e-2
        TT.@test isfinite(FD.derivative(L -> v_m((table,), L, N, ρₐ), FT(0)))
    end

    TT.@testset "limits of the mean mass in another float type ($FT)" begin
        (; m_min, m_max) = rain.limits
        limits = CMP.MeanMassLimits(; m_min = Float64(m_min), m_max = Float64(m_max))
        mixed = TV.VelocityTable(CMP.ParticleCategory(rain.particle, rain.shape, limits))
        TT.@test eltype(mixed.values) == FT
        TT.@test mixed.values.data ≈ table.values.data rtol = 100eps(FT)
    end

    TT.@testset "a table belongs to its category ($FT)" begin
        for category in (cloud, rain_SB2006)
            TT.@test_throws MethodError TV.terminal_velocity(
                SD.SizeDistribution(category, (; L = FT(1e-4), N = FT(1e4))), FT(1), table,
            )
        end
    end

    TT.@testset "transfer to another array type ($FT)" begin
        adapted = Adapt.adapt(ViewAdaptor(), table)
        TT.@test adapted.values.data isa SubArray
        d = drops(FT(1e-4), FT(1e3))
        TT.@test TV.terminal_velocity(d, FT(1), adapted) === TV.terminal_velocity(d, FT(1), table)
    end
end

TT.@testset "Velocity tables" begin
    test_velocity_tables(Float64)
    test_velocity_tables(Float32)
end
nothing
