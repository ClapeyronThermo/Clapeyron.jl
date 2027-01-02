"""
    equilibrate(model::ReactiveEoSModel, p, T, n0; z0 = nothing, phase = :unknown)

Calculates the chemical equilibrium of a single phase at constant pressure and temperature. Returns the amounts of each species, `n`.

## Inputs
- `p`: pressure `[Pa]`
- `T`: temperature `[K]`
- `n0`: amounts of each species in the feed `[mol]`. Species with a zero amount are allowed.
- `z0` (optional): initial guess for the extent of each reaction `[mol]`.
- `phase` (optional): phase of the system.

This function does not check if the phase is stable. To solve the phase and chemical equilibrium, use [`tp_flash`](@ref).
"""
function equilibrate(model::ReactiveEoSModel,p,T,n0;z0=nothing,phase = :unknown)
    prob,ph = reactive_equilibrium(model,p,T,n0,z0,phase)
    return reactive_total(prob,(ph,))
end

function reactive_equilibrium(model::ReactiveEoSModel,p,T,n0,z0 = nothing,phase = :unknown)
    prob = ReactiveProblem(model,p,T,n0)
    n = z0 === nothing ? n0 : n0 + stoichiometric_coefficient(model)*z0
    phase = is_unknown(phase) ? default_reactive_phase(model,prob.model) : phase
    return prob,reactive_single_phase(prob,phase,n)
end

"""
    pH(model::ReactiveAqModel, p, T, n0; z0 = nothing)

pH of the solution at chemical equilibrium, `-log10(a)`, where `a` is the activity of the hydronium ion in the molality scale.
The arguments are the same as in [`equilibrate`](@ref).
"""
function pH(model::ReactiveAqModel,p,T,n0;z0=nothing)
    i = find_hydronium_index(model)
    i == 0 && throw(ArgumentError("pH requires hydronium as a component."))
    prob,ph = reactive_equilibrium(model,p,T,n0,z0)
    j = findfirst(isequal(i),prob.active)
    j === nothing && throw(ArgumentError("hydronium cannot be formed from the specified feed."))
    return -(ph.lnf[i] - prob.r[j])/log(10)
end

export equilibrate
