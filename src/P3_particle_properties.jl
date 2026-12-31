"""
    IceSizeRegimes{FT, P}

A P3 ice particle with the limits of its size regimes, from [`size_regimes`](@ref).

A size regime is a range of the maximum dimension `D`.
It sets the laws of the mass [`ice_mass`](@ref) and the area [`ice_area`](@ref), and so the aspect ratio [`ϕᵢ`](@ref),
see [Assumed particle size relationships](@ref P3-assumed-particle-size-relationships).

# Fields
$(FIELDS)
"""
struct IceSizeRegimes{FT, P <: IceParticle}
    "The particle, an [`IceParticle`](@ref)"
    particle::P
    "Graupel density [kg/m³], `NaN` when `F_rim = 0` (no graupel regime)"
    ρ_g::FT
    "Critical size separating spherical and nonspherical ice [m]"
    D_th::FT
    "Size of equal mass for graupel and unrimed ice [m], `Inf` when `F_rim = 0`"
    D_gr::FT
    "Size of equal mass for graupel and partially rimed ice [m], `Inf` when `F_rim = 0`"
    D_cr::FT
end

"""
    size_regimes(particle)

Compute the [`IceSizeRegimes`](@ref) of an [`IceParticle`](@ref), such as the field `particle` of a size distribution of the ice.

The functions of the maximum dimension `D` of a particle, such as [`ice_mass`](@ref) and [`ice_area`](@ref), take the result.
It holds for every `D`, and computing it takes several powers and logarithms,
so compute it once before a loop or an integral over `D`.
"""
function size_regimes(particle::IceParticle)
    (; law, F_rim, ρ_rim) = particle
    (; mass, D_th) = law
    ρ_g = get_ρ_g(mass, F_rim, ρ_rim)
    graupel_limit(D) = ifelse(isunrimed(particle), oftype(D, Inf), D)
    D_gr = graupel_limit(get_D_gr(mass, ρ_g))
    D_cr = graupel_limit(get_D_cr(mass, F_rim, ρ_g))
    return IceSizeRegimes(particle, promote(ρ_g, D_th, D_gr, D_cr)...)
end

"""
    ice_moments_are_admissible(category, L, N)

Return whether the ice mass [kg/m³] and number [1/m³] describe a population the scheme can represent.

Both must be positive, with the mean particle mass within the limits of the category.

# Arguments
- `category`: [`CMP.ParticleCategory`](@ref) of the ice
- `L`: ice mass concentration [kg/m³]
- `N`: ice number concentration [1/m³]
"""
@inline function ice_moments_are_admissible((; limits), L, N)
    # Products instead of the mean mass, so no division by a vanishing number
    return (L > 0) & (N > 0) & (N * limits.m_min <= L) & (L <= N * limits.m_max)
end

"""
    rime_density_bounds(law)

Return the bounds `(ρ_rim_min, ρ_i)` [kg/m³] of the bulk rime density.

The lower bound is the smallest local rime density of Cober and List (1993), [`CMP.LocalRimeDensity`](@ref),
and the upper bound is the density of solid ice.
For rimed ice, [`SD.particle_from_moments`](@ref) replaces the rime volume
by the nearest one with a rime density between these bounds.

# Arguments
- `law`: [`CMP.IceParticleLaw`](@ref), the field `particle` of the ice category
"""
@inline rime_density_bounds((; ρ_rim_min, ρ_i)::CMP.IceParticleLaw) = (ρ_rim_min, ρ_i)

Base.show(io::IO, mime::MIME"text/plain", x::IceSizeRegimes) =
    ShowMethods.verbose_show_type_and_fields(io, mime, x)
ShowMethods.field_units(::IceSizeRegimes) = (; ρ_g = "kg/m³", D_th = "m", D_gr = "m", D_cr = "m")

Base.eltype(::IceSizeRegimes{FT}) where {FT} = FT
Base.broadcastable(regimes::IceSizeRegimes) = tuple(regimes)


"""
    isunrimed(particle)

Return `true` if the [`IceParticle`](@ref) is unrimed, i.e. `F_rim = 0`.
"""
isunrimed((; F_rim)::IceParticle) = iszero(FD.value(F_rim))  # `iszero` is false for a dual zero with a derivative

@inline exprel1(x) = expm1(x) / x            # exprel₁ = (exp(x)-1)/x
@inline _exprel2(x) = (expm1(x) - x) / (x * x)
@inline _exprel2_small(x) =
    evalpoly(x, ntuple(i -> inv(oftype(x, UT.fac(i + 1))), Val(8)))
@inline function exprel2(x)                  # exprel₂ = (exp(x)-1-x)/x²
    abs(x) < oftype(x, 1 / 5) && return _exprel2_small(x)
    return _exprel2(x)
end

"""
    exprel(x, ::Val{k})

Compute the relative exponential `exprelₖ(x) = Σₙ xⁿ/(n+k)!`.

# Arguments
- `x`: real argument.
- `k`: order of the function, passed as `Val(k)`.

# Details

`exprelₖ` is one of the `φ`-functions `φₖ(x)` that appear in exponential integrators.
It is implemented for `k = 1` (`(eˣ-1)/x`) and `k = 2` (`(eˣ-1-x)/x²`); other values of `k`
throw an `ArgumentError`. For `k = 2` at small `|x|`, a Taylor series is used to avoid
catastrophic loss of precision near `x = 0`.

The value `k` is passed as `Val(k)`, so the order resolves at compile time.

# References
- [Exponential integrators](https://en.wikipedia.org/wiki/Exponential_integrator)
- [Niesen & Wright (2009), A Krylov subspace algorithm for evaluating the φ-functions appearing in exponential integrators](https://arxiv.org/abs/0907.4631)
"""
@inline function exprel(x, ::Val{k}) where {k}
    k == 1 && return exprel1(x)
    k == 2 && return exprel2(x)
    throw(ArgumentError("exprel is only implemented for k = 1 and k = 2"))
end

"""
    get_ρ_d(mass, F_rim, ρ_rim)

Return the density of the unrimed portion of the particle [kg/m³].

The result is the exact solution as a function of the rime mass fraction `F_rim`, the mass power
law parameters `mass`, and the rime density `ρ_rim`.

For the derivation of the numerically stable form used here, see the
([P3 scheme documentation](@ref P3-assumed-particle-size-relationships)).

# Arguments
- `mass`: [`CMP.MassPowerLaw`](@ref) parameters
- `F_rim`: rime mass fraction
- `ρ_rim`: rime density

# Returns
- `ρ_d`: density of the unrimed portion of the particle [kg/m³]

# Examples

```jldoctest
julia> import CloudMicrophysics.Parameters as CMP,
              ClimaParams as CP,
              CloudMicrophysics.P3Scheme as P3

julia> FT = Float64;

julia> mass = CMP.MassPowerLaw(CP.create_toml_dict(FT));

julia> F_rim, ρ_rim = FT(0.5), FT(916.7);

julia> ρ_d = P3.get_ρ_d(mass, F_rim, ρ_rim)
488.9120789986414
```
"""
function get_ρ_d((; β_va), F_rim, ρ_rim)
    p = 1 / (3 - β_va)
    logFᵤ = log1p(-F_rim)            # = log(1 - F_rim)
    E₁(a) = exprel(a * logFᵤ, Val(1))
    E₂(a) = exprel(a * logFᵤ, Val(2))
    G = -p * E₂(-p) - (1 - p) * E₂(1 - p) - E₁(1 - p) * E₁(1)
    return -(ρ_rim * E₁(1) * E₁(1 - p)) / G
end

"""
    get_ρ_g(mass, F_rim, ρ_rim)

Return the density of total (deposition + rime) ice mass for graupel [kg/m³].

# Arguments
- `mass`: [`CMP.MassPowerLaw`](@ref) parameters
- `F_rim`: rime mass fraction (`L_rim / L_ice`) [-]
- `ρ_rim`: rime density (`L_rim / B_rim`) [kg/m³]

# Returns
- `ρ_g`: density of total (deposition + rime) ice mass for graupel [kg/m³]

# Notes:
The density of the unrimed portion of the particle is [`get_ρ_d`](@ref).
See Eq. 16 in [MorrisonMilbrandt2015](@cite).
"""
get_ρ_g(mass, F_rim, ρ_rim) = weighted_average(F_rim, ρ_rim, get_ρ_d(mass, F_rim, ρ_rim))

"""
    _get_threshold(params, ρ)

Return the size threshold of the mass relation for the density `ρ` [m].

All thresholds are on the form

```math
\\left( \\frac{6α_{va}}{π ρ} \\right)^\\frac{1}{3 - β_{va}}
```

where for the different thresholds, `ρ` is:
- `D_th`: `ρ = ρ_i` (see `get_D_th`)
- `D_gr`: `ρ = ρ_g` (see `get_D_gr`)
- `D_cr`: `ρ = ρ_g * (1 - F_rim)` (see `get_D_cr`)

# Arguments
- `params`: [`CMP.MassPowerLaw`](@ref) parameters
- `ρ`: (ice/graupel) density [kg/m³]
"""
_get_threshold((; α_va, β_va), ρ) =
# A floor on ρ far below any physical density keeps the fractional power finite
    (6α_va / (π * max(ρ, oftype(ρ, 1e-4))))^(1 / (3 - β_va))

"""
    get_D_th(mass, ρ_i)

Return the critical size separating spherical and nonspherical ice [m].

See Eq. 8 in [MorrisonMilbrandt2015](@cite).

# Arguments
- `mass`: [`CMP.MassPowerLaw`](@ref)
- `ρ_i`: density of solid ice [kg/m³]
"""
get_D_th(mass, ρ_i) = _get_threshold(mass, ρ_i)

"""
    get_D_gr(mass, ρ_g)

Return the size of equal mass for graupel and unrimed ice [m].

See Eq. 15 in [MorrisonMilbrandt2015](@cite).

# Arguments
- `mass`: [`CMP.MassPowerLaw`](@ref)
- `ρ_g`: graupel density [kg/m³]
"""
get_D_gr(mass, ρ_g) = _get_threshold(mass, ρ_g)

"""
    get_D_cr(mass, F_rim, ρ_g)

Return the size of equal mass for graupel and partially rimed ice [m].

See Eq. 14 in [MorrisonMilbrandt2015](@cite).

# Arguments
- `mass`: [`CMP.MassPowerLaw`](@ref)
- `F_rim`: rime mass fraction [-]
- `ρ_g`: graupel density [kg/m³]
"""
get_D_cr(mass, F_rim, ρ_g) = _get_threshold(mass, ρ_g * (1 - F_rim))

"""
    segment_boundaries(regimes, D_min = zero(eltype(regimes)), D_max = eltype(regimes)(Inf))

Return the P3 mass-regime boundaries `(D_min, D_th, D_gr, D_cr, D_max)` [m].

The thresholds are clamped into the integration window `[D_min, D_max]`.
The result is the argument `bnds` of [`integrate`](@ref) and `subintervals`.
For unrimed ice, `D_gr` and `D_cr` are infinite, so both are clamped to `D_max`, and the last two segments are empty.

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref)
- `D_min`: lower end of the integration window [m]
- `D_max`: upper end of the integration window [m]
"""
function segment_boundaries(regimes, D_min = zero(eltype(regimes)), D_max = eltype(regimes)(Inf))
    D_th = clamp(regimes.D_th, D_min, D_max)
    D_gr = clamp(regimes.D_gr, D_min, D_max)
    D_cr = clamp(regimes.D_cr, D_min, D_max)
    return (D_min, D_th, D_gr, D_cr, D_max)
end

"""
    weighted_average(f_a, a, b)

Return the weighted average of `a` and `b` with fraction `f_a`.

The average is

```math
f_a ⋅ a + (1 - f_a) ⋅ b
```
"""
function weighted_average(f_a, a, b)
    return f_a * a + (1 - f_a) * b
end

"""
    regime_value(regimes, D, small, unrimed, dense_rimed, graupel, partially_rimed)

Select the value for the P3 mass/area regime that the maximum dimension `D` falls in.

# Arguments
 - `regimes`:           [`IceSizeRegimes`](@ref)
 - `D`:                 maximum particle dimension [m]
 - `small`:             small spherical ice     (`D < D_th`),
 - `unrimed`:           large unrimed ice       (`F_rim = 0` ∧ `D_th ≤ D`),
 - `dense_rimed`:       dense rimed ice         (`D_th ≤ D < D_gr`),
 - `graupel`:           graupel (rimed)         (`D_gr ≤ D < D_cr`),
 - `partially_rimed`:   partially rimed ice     (`D_cr ≤ D`).

The five values are positional, in the order above. They are promoted to a
common type so the selection is concretely typed.
"""
@inline function regime_value(regimes, D, small, unrimed, dense_rimed, graupel, partially_rimed)
    (; D_th, D_gr, D_cr) = regimes
    small, unrimed, dense_rimed, graupel, partially_rimed =
        promote(small, unrimed, dense_rimed, graupel, partially_rimed)
    #! format: off
    return ifelse(D < D_th,      small,             # small spherical ice
           ifelse(isunrimed(regimes.particle), unrimed,  # large nonspherical unrimed ice
           ifelse(D < D_gr,      dense_rimed,       # dense nonspherical rimed ice
           ifelse(D < D_cr,      graupel,           # graupel (rimed)
                                 partially_rimed,   # partially rimed ice
    ))))
    #! format: on
end

"""
    ice_mass_coeffs(regimes, D)

Return the coefficients for the ice mass power law at diameter `D`.

# Arguments
 - `regimes`: [`IceSizeRegimes`](@ref)
 - `D`: maximum particle dimension [m]

# Returns
 - `(a, b)`: coefficients for the ice mass power law, `a D^b`
"""
function ice_mass_coeffs(regimes, D)
    FT = eltype(regimes)
    (; particle, ρ_g) = regimes
    (; law, F_rim) = particle
    (; ρ_i) = law
    (; α_va, β_va) = law.mass
    # unrimed fraction; eps is the float resolution of 1 - F_rim near 1,
    # so the floor acts only at F_rim = 1
    Fu = max(1 - F_rim, eps(FT))
    #! format: off
    #                          small        unrimed  rimed  graupel      partially-rimed
    a = regime_value(regimes, D, ρ_i * π / 6, α_va,    α_va,  ρ_g * π / 6, α_va / Fu)
    b = regime_value(regimes, D, FT(3),       β_va,    β_va,  FT(3),       β_va)
    #! format: on
    return (a, b)
end

"""
    ice_mass(regimes, D)

Return the mass [kg] of an ice particle of maximum dimension `D`.

# Arguments
 - `regimes`: [`IceSizeRegimes`](@ref)
 - `D`: maximum particle dimension [m]
"""
function ice_mass(regimes, D)
    (a, b) = ice_mass_coeffs(regimes, D)
    return a * D^b
end

"""
    ice_density(regimes, D)

Return the density [kg/m³] of an ice particle of maximum dimension `D`.

# Arguments
 - `regimes`: [`IceSizeRegimes`](@ref)
 - `D`: maximum particle dimension [m]

# Notes:
 The density of nonspherical particles is assumed to be the particle mass divided
 by the volume of a sphere with the same D [MorrisonMilbrandt2015](@cite).
"""
ice_density(regimes, D) = ice_mass(regimes, D) / CO.volume_sphere_D(D)

"""
    ice_area(regimes, D)

Return the cross-sectional area of a particle of maximum dimension `D` [m²].

The area follows the mass regime that `D` falls in.
The area of partially rimed ice (`D_cr ≤ D`) is interpolated between the areas of unrimed ice and
graupel of the same `D` by the mass of the particle between theirs, as in the
[P3 Fortran code](https://github.com/P3-microphysics/P3-microphysics/blob/v5.3.15/src/create_p3_lookupTable_1.f90#L631-L641).

# Arguments
 - `regimes`: [`IceSizeRegimes`](@ref)
 - `D`: maximum particle dimension [m]
"""
function ice_area(regimes, D)
    (; particle, ρ_g) = regimes
    (; law, F_rim) = particle
    (; γ, σ) = law.area
    (; α_va, β_va) = law.mass
    spherical = D^2 * π / 4
    nonspherical = γ * D^σ
    m_unrimed = α_va * D^β_va
    m_partial = m_unrimed / max(1 - F_rim, eps(eltype(regimes)))
    m_graupel = ρ_g * π / 6 * D^3
    # 1 at `D_cr`, where the particle has the mass of graupel, and decreasing with `D`
    graupel_weight = clamp(UT.guarded_quotient(m_partial - m_unrimed, m_graupel - m_unrimed), 0, 1)
    return regime_value(
        regimes, D, spherical, nonspherical, nonspherical, spherical,
        weighted_average(graupel_weight, spherical, nonspherical),
    )
end

"""
    r_eff_ice(regimes, D)

Return the effective radius `√(A/π)` [m] of an ice particle of diameter `D`, with projected area `A`.

See [`ice_area`](@ref).
"""
@inline r_eff_ice(regimes, D) = √(ice_area(regimes, D) / π)

"""
    solid_ice_diameter(regimes, D)

Return the diameter [m] of the solid ice sphere with the mass of an ice particle of maximum dimension `D`.

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref)
- `D`: maximum particle dimension [m]

See also [`maximum_dimension`](@ref) for the inverse.
"""
@inline solid_ice_diameter(regimes, D) = SD.equivalent_diameter(regimes.particle, ice_mass(regimes, D))

"""
    maximum_dimension(regimes, D_eq)

Return the maximum dimension [m] of the ice particle with the mass of a solid ice sphere of diameter `D_eq`.

# Arguments
- `regimes`: [`IceSizeRegimes`](@ref)
- `D_eq`: diameter of the solid ice sphere [m]

See also [`solid_ice_diameter`](@ref) for the inverse.
"""
@inline function maximum_dimension(regimes, D_eq)
    FT = eltype(regimes)
    (; particle, ρ_g, D_th, D_gr, D_cr) = regimes
    (; law, F_rim) = particle
    (; ρ_i) = law
    (; α_va, β_va) = law.mass
    m = ρ_i * π / 6 * D_eq^3
    # The inverse of the mass law of each regime, see `ice_mass_coeffs`
    unrimed = (m / α_va)^(1 / β_va)
    graupel = D_eq * cbrt(ρ_i / ρ_g)
    partially_rimed = (m * max(1 - F_rim, eps(FT)) / α_va)^(1 / β_va)
    small, unrimed, graupel, partially_rimed = promote(D_eq, unrimed, graupel, partially_rimed)
    # The mass increases with the size, so the first regime that contains its own inverse holds the particle
    return ifelse(small < D_th, small,
        ifelse(isunrimed(particle) | (unrimed < D_gr), unrimed,
            ifelse(graupel < D_cr, graupel, partially_rimed)))
end

"""
    ϕᵢ(regimes, D)

Return the oblate aspect ratio of an ice particle of maximum dimension `D`.

The aspect ratio is `ϕ = 3√π mᵢ / (4 ρ aᵢ^{3/2})` (`κ = 1/3`), with mass `mᵢ = ice_mass(regimes, D)`,
projected area `aᵢ = ice_area(regimes, D)`, and the density of solid ice `ρ = ρ_i`.
Assumes zero liquid fraction.

# Arguments
 - `regimes`: [`IceSizeRegimes`](@ref)
 - `D`: maximum dimension of ice particle [m]

See the [aspect-ratio section of the P3 documentation](@ref "Aspect ratio") for the
spheroid derivation and the sizes with `ϕ > 1` above `D_th`.
"""
@inline function ϕᵢ(regimes, D)
    FT = eltype(D)
    mᵢ = ice_mass(regimes, D)
    aᵢ = ice_area(regimes, D)
    ρ = regimes.particle.law.ρ_i

    # Oblate aspect ratio (κ = 1/3)
    ϕ_ob = 3 * sqrt(FT(π)) * mᵢ / (4 * ρ * aᵢ * sqrt(aᵢ))
    #ϕ_pr = 16 * ρ^2 * aᵢ^3 / (9 * FT(π) * mᵢ^2)  # prolate, κ = -1/6

    return ifelse(iszero(D), zero(ϕ_ob), ϕ_ob)
end
