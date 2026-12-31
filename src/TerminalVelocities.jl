"""
    TerminalVelocities

Mean terminal velocities of the cloud droplets and the raindrops, the terminal velocity law of a particle integrated over its size distribution.
"""
module TerminalVelocities

import ..Utilities as UT
import ..Parameters as CMP
import ..Common as CO
import ..SizeDistributions as SD

export terminal_velocity

"""
    terminal_velocity(d, ρₐ)

Compute the number-weighted and the mass-weighted mean terminal velocities `(; v_n, v_m)` [m/s] of the particles `d`.

Both are zero where the particles are absent.
The category of the particles sets their terminal velocity law `v(D)`, whose constants are the fields of its type:
- [`CMP.StokesRegimeVelType`](@ref) is the Stokes law of spheres, `v(D) = (ρ_w / ρₐ - 1) g D² / (18 ν_air)`.
- [`CMP.Chen2022VelTypeRain`](@ref) is the law of [Chen2022](@cite) for raindrops.
- [`CMP.SB2006VelType`](@ref) is the law of [SeifertBeheng2006](@cite) for raindrops,
  `v(D) = (ρ₀ / ρₐ)^(1/2) (a_R - b_R exp(-c_R D))`.
  Drops for which this law is negative count with zero velocity.

The last two laws need an exponential distribution, [`SD.ExponentialDistribution`](@ref).
For P3 ice, use [`P3Scheme.ice_terminal_velocities`](@ref CloudMicrophysics.P3Scheme.ice_terminal_velocities).

# Arguments
- `d`: size distribution of the particles, [`SD.SizeDistribution`](@ref)
- `ρₐ`: air density [kg/m³]
"""
@inline function terminal_velocity(d::SD.SizeDistribution, ρₐ)
    (; v_n, v_m) = _terminal_velocity(d.particle.terminal_velocity, d, ρₐ)
    absent = UT.is_absent(d)
    return (; v_n = ifelse(absent, zero(v_n), v_n), v_m = ifelse(absent, zero(v_m), v_m))
end

@inline function _terminal_velocity((; ρw, grav, ν_air)::CMP.StokesRegimeVelType, d::SD.SizeDistribution, ρₐ)
    # v(D) = c D², so the number-weighted velocity is c M₂ / M₀ and the mass-weighted one c M₅ / M₃
    c = (ρw / ρₐ - 1) * grav / (18 * ν_air)
    v_n = c * SD.mean_diameter_power(d, 2)
    v_m = c * SD.mean_diameter_power(d, 5) / SD.mean_diameter_power(d, 3)
    return (; v_n, v_m)
end
@inline function _terminal_velocity((; ρ0, aR, bR, cR)::CMP.SB2006VelType, d::SD.ExponentialDistribution, ρₐ)
    λ = SD.slope(d)
    D₀ = -log(aR / bR) / cR  # the law aR - bR exp(-cR D) is positive for D > D₀
    # The integrals over D > D₀ are incomplete gamma functions, with s = λ and s = λ + cR for the two terms:
    #   ∫ λ Dᵏ exp(-s D) dD = λ / sᵏ⁺¹ Γ(k + 1, s D₀).
    # They are divided by the moments of all drops, ∫ λ Dᵏ exp(-λ D) dD = k! / λᵏ.
    Γ₁(t) = exp(-t)  # Γ(1, t)
    Γ₄(t) = (t^3 + 3 * t^2 + 6 * t + 6) * exp(-t)  # Γ(4, t)
    v_n = sqrt(ρ0 / ρₐ) * (aR * Γ₁(λ * D₀) - bR * Γ₁((λ + cR) * D₀) / (1 + cR / λ))
    v_m = sqrt(ρ0 / ρₐ) * (aR * Γ₄(λ * D₀) - bR * Γ₄((λ + cR) * D₀) / (1 + cR / λ)^4) / 6
    return (; v_n = max(0, v_n), v_m = max(0, v_m))
end
@inline function _terminal_velocity(law::CMP.Chen2022VelTypeRain, d::SD.ExponentialDistribution, ρₐ)
    (aiu, bi, ciu) = CO.Chen2022_vel_coeffs(law, ρₐ)
    D_mean = 1 / SD.slope(d)
    # With λ = 1 / D_mean, the mean of an addend a Dᵇ exp(-c D) of the law, weighted with Dᵏ, is
    #   vₖ = a Γ(b + k + 1) / k! * λᵏ⁺¹ / (λ + c)ᵇ⁺ᵏ⁺¹,
    # so that v₃ / v₀ = (b + 1) (b + 2) (b + 3) / 3! / (1 + c D_mean)³.
    v₀ = map((a, b, c) -> CO.Chen2022_exponential_pdf(a, b, c, D_mean, 0), aiu, bi, ciu)  # number-weighted
    v₃_over_v₀ = map((b, c) -> (b + 1) * (b + 2) * (b + 3) / (6 * (1 + c * D_mean)^3), bi, ciu)
    v₃ = map(*, v₀, v₃_over_v₀)  # mass-weighted
    return (; v_n = max(0, sum(v₀)), v_m = max(0, sum(v₃)))
end

end # module TerminalVelocities
