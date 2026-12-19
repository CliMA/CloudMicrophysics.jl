import Test as TT

import CloudMicrophysics as CM
import CloudMicrophysics.Nucleation as HN
import CloudMicrophysics.Parameters.MixedNucleationParameters
import CloudMicrophysics.Parameters.H2S04NucleationParameters
import CloudMicrophysics.Parameters.OrganicNucleationParameters

function test_nucleation(FT)
    mixed_nuc_params = MixedNucleationParameters(FT)
    h2s04_nuc_params = H2S04NucleationParameters(FT)
    organic_nuc_params = OrganicNucleationParameters(FT)
    rtol_smoke = FT === Float64 ? 1e-5 : 3e-4

    TT.@testset "Pure H2SO4 Nucleation Smoke Test ($FT)" begin
        nh3_conc = zero(FT)
        negative_ion_conc = zero(FT)
        temp = FT(208)
        test_h2so4(h2so4_c) =
            sum(
                HN.h2so4_nucleation_rate(
                    FT(h2so4_c) * FT(1e6),
                    nh3_conc,
                    negative_ion_conc,
                    temp,
                    h2s04_nuc_params,
                ),
            ) * FT(1e-6)

        h2so4_concentrations = 10 .^ (6:0.5:9)
        rates = FT[
            0.004530231195176104,
            0.4299078411040382,
            40.79720082267248,
            3871.5544026624943,
            367401.0272892414,
            3.4865457336815596e7,
            3.308646478955847e9,
        ]
        for (h2so4_conc, rate) in zip(h2so4_concentrations, rates)
            TT.@test test_h2so4(h2so4_conc) ≈ rate rtol = rtol_smoke
        end

        # Ternary (NH3 > 0) and ion-induced (negative_ion_conc > 0) channels
        h2so4 = FT(1e13)
        r_neutral_bin = TT.@inferred HN.h2so4_nucleation_rate(h2so4, zero(FT), zero(FT), temp, h2s04_nuc_params)
        TT.@test r_neutral_bin.binary_rate isa FT && r_neutral_bin.ternary_rate isa FT
        TT.@test r_neutral_bin.binary_rate > zero(FT) && r_neutral_bin.ternary_rate == zero(FT)

        r_ion_bin = TT.@inferred HN.h2so4_nucleation_rate(h2so4, zero(FT), FT(500), temp, h2s04_nuc_params)
        TT.@test r_ion_bin.binary_rate > r_neutral_bin.binary_rate
        TT.@test r_ion_bin.ternary_rate == zero(FT)

        r_tern_low = TT.@inferred HN.h2so4_nucleation_rate(h2so4, FT(1e12), FT(500), temp, h2s04_nuc_params)
        r_tern_high = TT.@inferred HN.h2so4_nucleation_rate(h2so4, FT(1e14), FT(500), temp, h2s04_nuc_params)
        TT.@test zero(FT) < r_tern_low.ternary_rate < r_tern_high.ternary_rate
    end

    TT.@testset "Pure Organic Nucleation ($FT)" begin
        negative_ion_conc = zero(FT)
        test_organic(hom_c) =
            HN.organic_nucleation_rate_hom_prescribed(
                negative_ion_conc,
                FT(hom_c),
                organic_nuc_params,
            ) * FT(1e-6)

        hom_concentrations = 10 .^ (6:0.5:8.5)
        rates = FT[
            7.778131746328608e-6,
            0.0024180450482058588,
            0.0400097,
            0.35954428147126755,
            2.944798579681883,
            24.176443961969532,
        ]
        for (hom_conc, rate) in zip(hom_concentrations, rates)
            TT.@test test_organic(hom_conc) ≈ rate rtol = rtol_smoke
        end

        # Full precursor function `organic_nucleation_rate` (neutral + ion-induced, O3 + OH oxidation)
        ions_m3, mt_m3, o3_m3, oh_m3, T, cs = FT(5e8), FT(1e15), FT(1e18), FT(1e12), FT(290), FT(1e-3)
        r_neutral = TT.@inferred HN.organic_nucleation_rate(zero(FT), mt_m3, o3_m3, oh_m3, T, cs, organic_nuc_params)
        r_ion = TT.@inferred HN.organic_nucleation_rate(ions_m3, mt_m3, o3_m3, oh_m3, T, cs, organic_nuc_params)
        r_more_mt = HN.organic_nucleation_rate(ions_m3, 2 * mt_m3, o3_m3, oh_m3, T, cs, organic_nuc_params)
        r_more_sink = HN.organic_nucleation_rate(ions_m3, mt_m3, o3_m3, oh_m3, T, 2 * cs, organic_nuc_params)
        TT.@test r_neutral isa FT && r_ion isa FT
        TT.@test zero(FT) < r_neutral < r_ion < r_more_mt
        TT.@test r_more_sink < r_ion
    end

    TT.@testset "Mixed Organic and H2SO4 Nucleation ($FT)" begin
        h2so4_conc = FT(2.6e6)
        test_mixed_nucleation(bioOxOrg) =
            HN.organic_and_h2so4_nucleation_rate_bioOxOrg_prescribed(
                h2so4_conc,
                FT(bioOxOrg),
                mixed_nuc_params,
            ) * FT(1e6)

        bioOxOrg_concentrations = 10 .^ (5.8:0.25:8.5)
        rates = FT[
            0.00697371914560178,
            0.012401221168017876,
            0.022052836262425032,
            0.03921610465843014,
            0.06973719145601781,
            0.12401221168017874,
            0.22052836262425027,
            0.39216104658430134,
            0.697371914560178,
            1.24012211680179,
            2.2052836262425073,
        ]
        for (bioOxOrg_conc, rate) in zip(bioOxOrg_concentrations, rates)
            TT.@test test_mixed_nucleation(bioOxOrg_conc) ≈ rate rtol = rtol_smoke
        end

        # Full precursor function `organic_and_h2so4_nucleation_rate`: quadratic in H2SO4, linear in MT * OH / CS
        mt_m3, oh_m3, T, cs = FT(1e14), FT(1e12), FT(295), FT(2e-3)
        r_base = TT.@inferred HN.organic_and_h2so4_nucleation_rate(h2so4_conc, mt_m3, oh_m3, T, cs, mixed_nuc_params)
        r_2h2so4 = HN.organic_and_h2so4_nucleation_rate(2 * h2so4_conc, mt_m3, oh_m3, T, cs, mixed_nuc_params)
        r_2mt = HN.organic_and_h2so4_nucleation_rate(h2so4_conc, 2 * mt_m3, oh_m3, T, cs, mixed_nuc_params)
        r_2cs = HN.organic_and_h2so4_nucleation_rate(h2so4_conc, mt_m3, oh_m3, T, 2 * cs, mixed_nuc_params)
        TT.@test r_base isa FT && r_base > zero(FT)
        TT.@test r_2h2so4 ≈ 4 * r_base rtol = 16 * eps(FT)
        TT.@test r_2mt ≈ 2 * r_base rtol = 16 * eps(FT)
        TT.@test r_2cs ≈ r_base / 2 rtol = 16 * eps(FT)
    end

    TT.@testset "Apparent Nucleation Rate (Lehtinen et al. 2007) ($FT)" begin
        d_in = FT(1.7)
        d_out = FT(3.0)
        J_in = FT(10.0)
        gr = FT(2.5)
        cs_out = FT(1e-3)
        cs_in = FT(3e-3)

        J_app = TT.@inferred HN.apparent_nucleation_rate(d_out, J_in, gr, cs_out, cs_in, d_in)
        TT.@test J_app isa FT
        m = log(cs_out / cs_in) / log(d_out / d_in)
        γ = (one(FT) / (m + 1)) * ((d_out / d_in)^(m + 1) - 1)
        TT.@test J_app ≈ J_in * exp(-γ * d_in * cs_in / gr) rtol = 16 * eps(FT)
        TT.@test zero(FT) < J_app < J_in
        # Default 5-argument overload uses `input_diam = oftype(output_diam, 1.7)`
        J_app_default = TT.@inferred HN.apparent_nucleation_rate(d_out, J_in, gr, cs_out, cs_in)
        TT.@test J_app_default isa FT && J_app_default == J_app
        # Faster growth or weaker coagulation increases survival fraction toward J_in
        TT.@test HN.apparent_nucleation_rate(d_out, J_in, 2 * gr, cs_out, cs_in, d_in) > J_app
        TT.@test HN.apparent_nucleation_rate(d_out, J_in, gr, cs_out / 2, cs_in / 2, d_in) > J_app
    end
end

TT.@testset "Nucleation Unit Tests" begin
    for FT in (Float64, Float32)
        test_nucleation(FT)
    end
end
nothing
