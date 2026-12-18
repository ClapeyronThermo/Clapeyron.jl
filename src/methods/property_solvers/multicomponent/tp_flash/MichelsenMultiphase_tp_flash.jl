"""
    MichelsenMultiPhaseTPFlash(;kwargs...)

Method to solve the non-reactive multiphase, multicomponent flash at fixed temperature and pressure for
equation-of-state models, after Michelsen: a two-phase flash, then a stability test of the converged state, which
decides whether the state is the equilibrium or a phase is missing.

In this version the method solves at most two phases:
1. Two-phase start: [`MichelsenTPFlash`](@ref) with the same `K_tol`, `ss_iters`, `nacc`, `second_order` and `verbose`
   (its stability-based procedure, with its verification and restarts), in the components with zᵢ > 0. A single-phase
   result is returned as it is, and so is a failed (NaN-filled) one (with `strict = true`, an error is thrown instead).
2. Stability test of the converged two-phase state (`Clapeyron.multiphase_split_tpd`): [`Clapeyron.tpd`](@ref) from
   the liquid with the larger phase fraction (else the larger phase), with dᵢ = ln fᵢ of that phase at its volume, in
   every component present in it, and the other phase as a trivial solution of the test. Stable (no trial phase with
   tm < -1e-8): `MichelsenTPFlash`'s result is returned as it is. Unstable: the two-phase state goes through the output
   gate (see Failed results) and is returned as an unstable result (see Unstable results).

## Keyword Arguments:
- `K_tol = sqrt(eps(Float64))`: tolerance on the change of the K-values that stops the successive substitution, as for
  `MichelsenTPFlash`. A `K_tol` above its default also loosens the output gate to max |Δln f| ≤ `K_tol`.
- `ss_iters = nothing`: number of successive substitution iterations before the second-order stage (`nothing`: 15).
- `nacc = 5`: accelerate successive substitution every `nacc` iterations (dominant eigenvalue method). Set to 0 for no
  acceleration, otherwise at least 4.
- `second_order = nothing`: `true` (the default for `nothing`) for Newton's method with a modified Cholesky
  factorization of the Gibbs energy hessian, `false` for BFGS.
- `max_phases = nothing`: the largest number of phases, at least 2. By default, and at most, the number of components
  with zᵢ > 0 (the Gibbs phase rule at fixed temperature and pressure); a larger value is reduced to it.
- `strict = false`: if `true`, an error is thrown instead of returning a NaN-filled result (see Failed results), and
  for an unstable result (see Unstable results).
- `verbose = false`: if `true`, prints information about the calculation, failures and unstable results.

There are no initial points, no `equilibrium` keyword (the phases are found by the stability test, as with
`equilibrium = :unknown`) and no `noncondensables` or `nonvolatiles`.

## Scope
Equation-of-state models: models with a residual Helmholtz energy (`Clapeyron.has_a_res`), except
`ESElectrolyteModel`s. Other models (activity models, `CompositeModel`s, electrolyte models) throw an `ArgumentError`;
use [`MultiPhaseTPFlash`](@ref) for them.

## Result values
A single phase and a stable two-phase result are `MichelsenTPFlash`'s result, with two entries (a single phase has an
incipient phase with a phase fraction of zero; see "Result values" of `MichelsenTPFlash`). Any other result has one
entry per phase with a phase fraction above zero; its volumes are solved at the returned compositions, its Gibbs
energy is that of the returned state, and `vapour_idx` is the phase identified as vapour at its own volume (the one
with the largest volume if several are), -1 if none is.

**Consistency with `MichelsenTPFlash`.** Where the stability test of step 2 finds the two-phase result stable, and for
a single phase, the result is `MichelsenTPFlash`'s: bit-identical phase fractions, compositions and volumes.

### Failed results
A result that is not `MichelsenTPFlash`'s is checked before it is returned (output gate): all phase fractions and
compositions are finite and the phase fractions are not negative; the material balance closes; the phase volumes,
solved again at the returned compositions on the root identified at the phase's volume, are finite; every component of
the feed is present in every phase; and max |ln fᵢ(k) - ln fᵢ(1)| ≤ 1e-8 over the phases k ≥ 2 and the components
present in phases 1 and k, at those volumes (`K_tol` instead of 1e-8 when it is set above its default). A result that
fails is NaN-filled: NaN phase fractions, compositions, volumes and Gibbs energy, with the phase count of the failed
result. So is a failed two-phase start (step 1). With `strict = true`, an error is thrown instead.

### Unstable results
A result that passes the output gate, but whose stability test still finds a trial phase with tm < -1e-8, is returned
and not NaN-filled: its instability is a missing phase, not a failed solve. This happens at `max_phases` phases, and
in this version for every unstable two-phase result. With `verbose = true` a message gives the tm and the reason; with
`strict = true` an error is thrown instead.
"""
struct MichelsenMultiPhaseTPFlash <: TPFlashMethod
    K_tol::Float64
    ss_iters::Union{Int,Nothing} #nothing: 15 (michelsen_itss)
    nacc::Int
    second_order::Union{Bool,Nothing} #nothing: true (michelsen_second_order)
    max_phases::Union{Int,Nothing} #nothing: nc of the reduced model (michelsen_multiphase_max_phases)
    strict::Bool
    verbose::Bool
end

function MichelsenMultiPhaseTPFlash(;K_tol = MICHELSEN_K_TOL,
                                    ss_iters = nothing,
                                    nacc = 5,
                                    second_order = nothing,
                                    max_phases = nothing,
                                    strict = false,
                                    verbose = false)
    (nacc in (1,2,3) || nacc < 0) && throw(ArgumentError("incorrect specification for nacc: $nacc (0 for no acceleration, or at least 4)"))
    ss_iters !== nothing && ss_iters < 0 && throw(ArgumentError("incorrect specification for ss_iters: $ss_iters (at least 0, or nothing)"))
    max_phases !== nothing && max_phases < 2 && throw(ArgumentError("incorrect specification for max_phases: $max_phases (at least 2, or nothing)"))
    return MichelsenMultiPhaseTPFlash(K_tol,ss_iters,nacc,second_order,max_phases,strict,verbose)
end

is_vle(::MichelsenMultiPhaseTPFlash) = false
is_lle(::MichelsenMultiPhaseTPFlash) = false
is_unknown(::MichelsenMultiPhaseTPFlash) = true

index_reduction(m::MichelsenMultiPhaseTPFlash,idx::AbstractVector) = m

#run-time defaults of an equation-of-state model, as for MichelsenTPFlash
michelsen_itss(m::MichelsenMultiPhaseTPFlash,model) = something(m.ss_iters,michelsen_default_itss(model))
michelsen_second_order(m::MichelsenMultiPhaseTPFlash,model) = something(m.second_order,true)

#a single component: MichelsenTPFlash's two-entry result
tp_flash_pure(model,p,T,z,method::MichelsenMultiPhaseTPFlash) = tp_flash_pure_michelsen(model,p,T,z)

export MichelsenMultiPhaseTPFlash

function tp_flash_impl(model::EoSModel,p,T,z,method::MichelsenMultiPhaseTPFlash)
    if !(michelsen_eos(model) && !(model isa ESElectrolyteModel))
        throw(ArgumentError("MichelsenMultiPhaseTPFlash supports equation-of-state models only; use MultiPhaseTPFlash for $(typeof(model))"))
    end
    return michelsen_multiphase(model,p,T,z,method)
end

#the two-phase method of the start (step 1): strict and check_stability off, its other defaults kept
michelsen_multiphase_two_phase(method::MichelsenMultiPhaseTPFlash) = MichelsenTPFlash(;K_tol = method.K_tol,ss_iters = method.ss_iters,
                                                                                    nacc = method.nacc,second_order = method.second_order,
                                                                                    verbose = method.verbose)

#largest number of phases: max_phases, at most nc (the number of components of the reduced model)
michelsen_multiphase_max_phases(method::MichelsenMultiPhaseTPFlash,nc) = min(something(method.max_phases,nc),nc)

"""
    michelsen_multiphase_state(model, T, r::FlashResult) -> (comps, β, vols, phases)

The F-phase state of the flash result `r`, as a `NamedTuple` of vectors: the phases with a phase fraction above zero,
their compositions, fractions and volumes (copies: nothing aliases `r`), and their volume roots, identified at their own
volumes (`michelsen_root_phase`; where that fails, `:vapour` for the vapour phase of `r` and `:liquid` otherwise).
"""
function michelsen_multiphase_state(model,T,r::FlashResult)
    act = [k for k in eachindex(r.fractions) if r.fractions[k] > 0]
    TT = float(promote_type(eltype(r.fractions),eltype(r.volumes),mapreduce(eltype,promote_type,r.compositions)))
    comps = [Vector{TT}(r.compositions[k]) for k in act]
    β = TT[r.fractions[k] for k in act]
    vols = TT[r.volumes[k] for k in act]
    ivap = r.data.vapour_idx
    phases = [multiphase_label(model,T,comps[j],vols[j],act[j] == ivap ? :vapour : :liquid) for j in eachindex(act)]
    return (comps = comps,β = β,vols = vols,phases = phases)
end

"""
    michelsen_multiphase_result(model, p, T, z, state, method::MichelsenMultiPhaseTPFlash; unstable = nothing)::FlashResult

The result of `MichelsenMultiPhaseTPFlash` from the F-phase `state` (`comps`, `β`, `vols`, `phases`, see
`michelsen_multiphase_state`; `β` on the scale Σβ = 1), with the output gate and the failure contract (see "Failed
results" in the method's docstring). The compositions are normalised to mole fractions on a copy, with the phase
fractions scaled so that the amounts in each phase are unchanged (`multiphase_normalize!`), and checked with
`multiphase_convergence` at `michelsen_lnf_tol(method)`. A passing state is returned with the volumes solved at its
compositions, its Gibbs energy (`modified_gibbs`, per phase at the returned volumes) and the vapour index of
`multiphase_vapour_index`. A failing one is NaN-filled (`multiphase_nan_result`), or an error is thrown with
`method.strict`. `unstable = (tm, reason)` marks a passing state whose stability test found a trial phase with this
tm: with `method.verbose` a message, with `method.strict` an error.
"""
function michelsen_multiphase_result(model,p,T,z,state,method::MichelsenMultiPhaseTPFlash;unstable = nothing)
    F = length(state.β)
    TT = float(promote_type(eltype(state.β),eltype(state.vols),mapreduce(eltype,promote_type,state.comps)))
    comps = [Vector{TT}(c) for c in state.comps]
    β = Vector{TT}(state.β)
    vols,phases = Vector{TT}(state.vols),state.phases
    multiphase_normalize!(comps,β)
    failure,_,vols_new = multiphase_convergence(model,p,T,z,comps,β,vols,phases;lnf_tol = michelsen_lnf_tol(method))
    if failure !== nothing
        method.strict && error("MichelsenMultiPhaseTPFlash did not converge: $failure")
        method.verbose && @info "MichelsenMultiPhaseTPFlash did not converge: $failure. Returning a NaN-filled result."
        ivap = something(findfirst(is_vapour,phases),-1)
        return multiphase_nan_result(FlashResult(comps,β,vols,FlashData(p,T,zero(TT),ivap)))
    end
    if unstable !== nothing
        tm,reason = unstable
        msg = "MichelsenMultiPhaseTPFlash: $F-phase result is unstable (tm = $tm): $reason"
        method.strict && error(msg)
        method.verbose && @info msg
    end
    ivap = multiphase_vapour_index(model,T,comps,vols_new)
    gated = FlashResult(comps,β,vols_new,FlashData(p,T,zero(eltype(vols_new)),ivap))
    g,_ = modified_gibbs(model,gated)
    return FlashResult(comps,β,vols_new,FlashData(p,T,g,ivap))
end

"""
    michelsen_multiphase(model, p, T, z, method::MichelsenMultiPhaseTPFlash)::FlashResult

`MichelsenMultiPhaseTPFlash` on an equation-of-state model (see its docstring). Works in the components with zᵢ > 0
(the model is index-reduced to them) and expands the result to all components at the end.
"""
function michelsen_multiphase(model,p,T,z,method::MichelsenMultiPhaseTPFlash)
    idx = z .> 0
    all(idx) && return michelsen_multiphase_reduced(model,p,T,z,method)
    model_r,_ = index_reduction(model,idx)
    return index_expansion(michelsen_multiphase_reduced(model_r,p,T,z[idx],method),idx)
end

#michelsen_multiphase in the components with zᵢ > 0 (every zᵢ > 0)
function michelsen_multiphase_reduced(model,p,T,z,method)
    #step 1: two-phase start
    result = tp_flash_impl_michelsen(model,p,T,z,michelsen_multiphase_two_phase(method))
    if any(isnan,result.fractions)
        method.strict && error("MichelsenMultiPhaseTPFlash did not converge: the two-phase start failed")
        return result
    end
    any(iszero,result.fractions) && return result #single phase, decided by the stability test of the two-phase start
    #step 2: stability test of the two-phase state
    state = michelsen_multiphase_state(model,T,result)
    st = multiphase_split_tpd(model,p,T,state.comps,state.vols,state.phases;β = state.β)
    st === nothing && return result #stable: MichelsenTPFlash's result, unchanged
    max_phases = michelsen_multiphase_max_phases(method,length(model))
    reason = max_phases == 2 ? "max_phases = 2 reached" : "adding a phase is not implemented in this version"
    method.verbose && @info "MichelsenMultiPhaseTPFlash: stability test of the two-phase result: tm = $(st.tm), trial phase $(st.phase) at w = $(st.w)"
    return michelsen_multiphase_result(model,p,T,z,state,method;unstable = (st.tm,reason))
end
