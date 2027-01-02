import Test as TT

import ClimaParams as CP
import CloudMicrophysics as CM
import CloudMicrophysics.Parameters as CMP

"""
Every parameter struct and 1-moment process option registered in `Parameters.parameter_groups()`
is constructed on a fresh ClimaParams dictionary, and the parameters it reads (the `used_in` tags
ClimaParams records) are compared with its `name_map`:
  - every name in the map is actually read by the constructor (no stale map entries),
  - every name read by the constructor is listed in some registered map (no undocumented
    parameters; nested constructors such as `ParticleMass(Rain, td)` account for the rest).
This is what keeps the generated parameter documentation in sync with the code.
"""
function test_name_maps(FT)
    TT.@testset "ClimaParams name maps ($FT)" begin
        summary = CMP.name_map_summary()
        all_names = union((Set(keys(nm)) for nm in values(summary))...)
        TT.@test length(summary) == sum(length(ks) for (_, ks) in CMP.parameter_groups())
        for (title, group_keys) in CMP.parameter_groups(), key in group_keys
            td = CP.create_toml_dict(FT)
            obj = build_from_key(key, td)
            TT.@test obj !== nothing
            used = Set(Symbol(n) for (n, v) in td.data if haskey(v, "used_in"))
            nm = CMP.name_map(key)
            # local names are unique within a map
            TT.@test allunique(values(nm))
            # mapped-but-unread names would make the documentation lie
            TT.@test isempty(setdiff(Set(keys(nm)), used))
            # read-but-unmapped names would be missing from the documentation
            TT.@test isempty(setdiff(used, all_names))
            if key isa Type && key <: CMP.ParametersType && key in CMP.PLAIN_PARAMETER_TYPES
                # generated constructors: every local name is a struct field
                TT.@test Set(values(nm)) ⊆ Set(fieldnames(key))
            end
        end
    end
end

build_from_key(T::Type, td) = T <: CMP.MicrophysicsOption ? CMP.process_params_for(T(), td) : T(td)
build_from_key(key::Tuple, td) = key[1](key[2], td)

function test_shipped_override_tomls(FT)
    TT.@testset "Shipped override TOML files ($FT)" begin
        toml_dir = joinpath(pkgdir(CM), "src", "parameters", "toml")
        cases = (
            ("CliMA_1M.toml", td -> CMP.Microphysics1MParams(td; rain_autoconversion = CMP.PrescribedNd())),
            ("ARG2000.toml", td -> CMP.AerosolActivationParameters(td)),
            ("SB2006_paper.toml", td -> CMP.Microphysics2MProcesses(td)),
        )
        for (filename, builder) in cases
            override_file = joinpath(toml_dir, filename)
            TT.@test isfile(override_file)
            td = CP.create_toml_dict(FT; override_file)
            params = builder(td)
            TT.@test params !== nothing
            # `strict = true` errors if any override key in the TOML file was not consumed
            mktempdir() do dir
                log_file = joinpath(dir, filename)
                CP.log_parameter_information(td, log_file; strict = true)
                TT.@test isfile(log_file)
            end
        end
    end
end

TT.@testset "Parameter name maps" begin
    for FT in (Float64, Float32)
        test_name_maps(FT)
        test_shipped_override_tomls(FT)
    end
end
