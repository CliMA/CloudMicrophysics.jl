import Test as TT
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Quadrature as QUAD

function test_common_types_broadcasts(FT)
    for some_type in (
        CMP.ParametersType,
        CMP.AerosolType,
        CMP.AerosolDistributionType,
        CMP.CloudCondensateType,
        CMP.PrecipitationType,
        CMP.TerminalVelocityType,
        CMP.Precipitation2MType,
        CMP.ArizonaTestDust{FT},
        CMP.DesertDust{FT},
        CMP.Kaolinite{FT},
        CMP.Illite{FT},
        CMP.Seasalt{FT},
        CMP.Sulfate{FT},
        CMP.H2SO4SolutionParameters{FT},
        CMP.H2S04NucleationParameters{FT},
        CMP.OrganicNucleationParameters{FT},
        CMP.MixedNucleationParameters{FT},
        CMP.AerosolActivationParameters{FT},
        CMP.Koop2000{FT},
        CMP.Mohler2006{FT},
        CMP.AirProperties{FT},
        CMP.AirTransport{FT},
        CMP.WaterProperties{FT},
        CMP.Blk1MVelTypeRain{FT},
        CMP.Blk1MVelTypeSnow{FT},
        CMP.SB2006VelType{FT},
        CMP.Chen2022VelTypeSmallIce{FT},
        CMP.Chen2022VelTypeLargeIce{FT},
        CMP.Chen2022VelTypeRain{FT},
        CMP.Parameters0M{FT},
        CMP.Evaporation0M{FT},
        CMP.ParticlePDFSnow{FT},
        CMP.ParticlePDFIceRain{FT},
        CMP.ParticleMass{FT},
        CMP.ParticleArea{FT},
        CMP.Ventilation{FT},
        CMP.SnowExchange{FT},
        CMP.Acnv1M{FT},
        CMP.KesslerAcnv{FT},
        CMP.CloudLiquid{FT},
        CMP.AcnvKK2000{FT},
        CMP.AccrKK2000{FT},
        CMP.AcnvB1994{FT},
        CMP.AccrB1994{FT},
        CMP.AcnvTC1980{FT},
        CMP.AccrTC1980{FT},
        CMP.LD2004{FT},
        CMP.VarTimescaleAcnv{FT},
        CMP.RainParticlePDF_SB2006{FT},
        CMP.CloudParticlePDF_SB2006{FT},
        CMP.AcnvSB2006{FT},
        CMP.AccrSB2006{FT},
        CMP.SelfColSB2006{FT},
        CMP.BreakupSB2006{FT},
        CMP.EvaporationSB2006{FT},
    )
        Base.materialize(Base.Broadcast.broadcasted(identity, some_type))
    end
end

TT.@testset "Broadcasting over common types tests ($FT)" for FT in (Float64, Float32)
    test_common_types_broadcasts(FT)
end

TT.@testset "Showing parameter values ($FT)" for FT in (Float64, Float32)
    # one struct for the compact method and one, with more than 7 fields, for the verbose method
    for params in (CMP.AirProperties(FT), CMP.AirTransport(FT), CMP.AerosolActivationParameters(FT))
        compact_str = sprint(show, params)
        verbose_str = sprint(show, MIME("text/plain"), params)
        for name in propertynames(params)
            value = getproperty(params, name)
            TT.@test occursin(repr(value), compact_str)
            TT.@test occursin(repr(value), verbose_str) || occursin(string(value), verbose_str)
        end
    end
end

TT.@testset "Showing quadrature rules ($FT)" for FT in (Float64, Float32)
    TT.@test repr(QUAD.ChebyshevGauss(FT, 4)) == "ChebyshevGauss($FT, 4)"
    TT.@test repr(QUAD.GaussLegendre(FT, 16)) == "GaussLegendre($FT, 16)"
    TT.@test sprint(show, MIME("text/plain"), QUAD.GaussLegendre(FT, 16)) == "GaussLegendre($FT, 16)"
end
nothing
