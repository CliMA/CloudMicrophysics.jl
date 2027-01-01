"""
    ambiguous_mean_masses(category; n = 257)

Return the smallest and largest mean particle mass [kg] that unrimed ice has at several slopes, or `nothing` if there is none.

The mean mass determines the slope only if it decreases with the slope,
see [Mean mass coordinate](@ref P3-mean-mass-coordinate).
The function looks for an increase of the mean mass with the slope,
from [`logLdivN`](@ref) at `n` uniform values of `logλ` within [`logλ_bounds`](@ref).

# Arguments
- `category`: [`CMP.ParticleCategory`](@ref) of the ice
"""
function ambiguous_mean_masses(category; n = 257)
    (; particle, shape) = category
    unrimed = size_regimes(IceParticle(particle, zero(particle.ρ_i), particle.ρ_i))
    logm̄ = map(logλ -> logLdivN(unrimed, logλ, shape.μ_law), axis_points(table_axis(logλ_bounds(category)..., n)))
    rising = findall(≥(0), diff(logm̄))
    isempty(rising) && return nothing
    return (exp(minimum(logm̄[rising])), exp(maximum(logm̄[rising .+ 1])))
end

"""
    check_slope_law(category)

Warn if the mean particle mass does not determine the slope of unrimed ice, see `ambiguous_mean_masses`.
"""
function check_slope_law(category)
    m̄s = ambiguous_mean_masses(category)
    isnothing(m̄s) && return nothing
    law = nameof(typeof(category.shape.μ_law))
    (m̄_lo, m̄_hi) = round.(m̄s; sigdigits = 3)
    @warn "The slope law $law gives unrimed ice with a mean particle mass from $m̄_lo to $m̄_hi kg several slopes. \
        The solve for the slope returns one of them, and the tables interpolate across the jump between them. \
        Use CMP.SmoothSlopePowerLaw with its default parameters for one slope at each mean mass."
    return nothing
end
