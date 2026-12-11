#####
##### Process terms
#####

"""
    Transfer{Donor, Receiver, FT}
    Transfer(:Donor => :Receiver, S)

One-way transfer of mass from species `Donor` to species `Receiver`.

For example, autoconversion transfers mass from cloud liquid to rain.
`Donor` and `Receiver` are species names, such as `:q_lcl`.

# Fields
- `S`: transfer rate from `Donor` to `Receiver`, `S ≥ 0` [kg/kg/s].

# Examples
```julia
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
BMT.Transfer(:q_lcl => :q_rai, 1e-6)
```
"""
struct Transfer{Donor, Receiver, FT}
    S::FT
end
@inline Transfer(p::Pair{Symbol, Symbol}, S) = Transfer{p.first, p.second, typeof(S)}(S)

"""
    VaporExchange{Condensate, FT}
    VaporExchange(:Condensate, S, sink_only = false)

Exchange of mass between the vapor and the condensate species `Condensate`.

The exchange goes in either direction, for example by deposition on snow and sublimation of
snow. `Condensate` is a species name, such as `:q_sno`.

# Fields
- `S`: exchange rate, positive from the vapor to `Condensate` [kg/kg/s].
- `sink_only`: `Condensate` can lose mass to the vapor but not gain it.

# Examples
```julia
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
BMT.VaporExchange(:q_sno, 1e-7)  # deposition on snow
```
"""
struct VaporExchange{Condensate, FT}
    S::FT
    sink_only::Bool
end
@inline VaporExchange(species::Symbol, S, sink_only = false) = VaporExchange{species, typeof(S)}(S, sink_only)

"""
    VaporRelaxation{Condensate, FT}
    VaporRelaxation(:Condensate, S, τ, sink_only = false, τ_reverse = τ)

Exchange of mass between the vapor and the condensate species `Condensate` that relaxes toward
equilibrium.

The exchange goes in either direction and relaxes with the timescale `τ`, for example by
condensation and evaporation of cloud liquid. `Condensate` is a species name, such as `:q_lcl`.

# Fields
- `S`: exchange rate, positive from the vapor to `Condensate` [kg/kg/s].
- `τ`: relaxation timescale in the direction of `S` [s].
- `sink_only`: `Condensate` can lose mass to the vapor but not gain it.
- `τ_reverse`: relaxation timescale in the other direction [s], for a process whose timescales
  of gaining and of losing mass differ; `τ` by default.

# Examples
```julia
import CloudMicrophysics.BulkMicrophysicsTendencies as BMT
BMT.VaporRelaxation(:q_lcl, -2e-7, 30.0)  # evaporation of cloud liquid
```
"""
struct VaporRelaxation{Condensate, FT}
    S::FT
    τ::FT
    sink_only::Bool
    τ_reverse::FT
end
@inline VaporRelaxation(species::Symbol, S, τ, sink_only = false, τ_reverse = τ) =
    VaporRelaxation{species, typeof(S)}(S, τ, sink_only, τ_reverse)

"""
    JointVaporTransfer{Condensate, FT}
    JointVaporTransfer(:Condensate, Δq, D = 0)

Exchange of mass between the vapor and the condensate species `Condensate` given by its
transfer over the substep, `Δq` [kg/kg], positive from the vapor to `Condensate`, as solved by
the joint relaxation of the vapor-driven phase changes (`_joint_vapor_transfers`), which
relaxes the shared vapor excess with all four processes together.

In the linearization a positive transfer is a source `Δq/Δt`, a negative one the matched
implicit decay that removes exactly `|Δq|` when acting alone ([`donor_coefficients`](@ref)).
In the exponential step, the decay of a sink with `D > 0` is at most `D`.

# Fields
- `Δq`: transfer over the substep, positive from the vapor to `Condensate` [kg/kg].
- `D`: largest decay of the sink in the exponential step [1/s], zero for no bound: the decay
  `(δ̄/δ)/τ` of an evaporation that the scheme bounds by the pool, `S = -q/τ`, and 5/4 of the
  rate per unit mass of rain evaporation and snow sublimation (`_joint_vapor_transfers`).
"""
struct JointVaporTransfer{Condensate, FT}
    Δq::FT
    D::FT
end
@inline function JointVaporTransfer(species::Symbol, Δq, D = zero(Δq))
    (Δq, D) = promote(Δq, D)
    return JointVaporTransfer{species, typeof(Δq)}(Δq, D)
end

"""
    species_tendency(terms, Q)
    species_tendency(terms, dq_dt)

Sum the tendencies of `terms` into a state of the type `Q` [kg/kg/s], or add them to the state `dq_dt`.

`Q` is a state type with one field per species, for example `Condensates1M{FT}`. Each term adds its rate `S`:
- `Transfer(:Donor => :Receiver, S)`: `-S` to `Donor` and `S` to `Receiver`.
- `VaporExchange(:Condensate, S)` and `VaporRelaxation(:Condensate, S, τ)`: `S` to `Condensate`.

The vapor is not a species of `Q`; it changes by minus the sum of the tendencies.
"""
@inline species_tendency(terms, ::Type{Q}) where {Q} = species_tendency(terms, zero(Q))
@inline species_tendency(terms, dq_dt) = UU.unrolled_reduce(_add_tendency, values(terms), dq_dt)

@inline function _add_tendency(dq_dt, t::Transfer{Donor, Receiver}) where {Donor, Receiver}
    dq_dt = Base.setindex(dq_dt, dq_dt[Donor] - t.S, Donor)
    return Base.setindex(dq_dt, dq_dt[Receiver] + t.S, Receiver)
end
@inline _add_tendency(
    dq_dt, t::Union{VaporExchange{Condensate}, VaporRelaxation{Condensate}},
) where {Condensate} = Base.setindex(dq_dt, dq_dt[Condensate] + t.S, Condensate)
