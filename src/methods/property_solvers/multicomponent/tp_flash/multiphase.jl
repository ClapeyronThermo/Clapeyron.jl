struct MultiPhaseTPFlash{T} <: TPFlashMethod
    K0::Union{Vector{T},Nothing}
    n0::Union{Vector{Vector{T}},Nothing}
    K_tol::Float64
    ss_iters::Int
    nacc::Int
    second_order::Bool
    full_tpd::Bool
    max_phases::Int
    phase_iters::Int
    verbose::Bool
    strict::Bool
end

"""
    MultiPhaseTPFlash(;kwargs...)

Method to solve non-reactive multiphase (`np` phases), multicomponent (`nc` components) flash problem.

The flash algorithm uses successive stability tests to find new phases [1], and then tries to solve the system via Rachford-Rice and succesive substitution for `nc * np * ss_iters` iterations.
A trial phase of a stability test is added (or swapped in, see `max_phases`) only when its tangent plane distance is below -1e-8.
It is split from an existing phase (with a vapour and one liquid, from the liquid and then from the vapour); a split at the bound of its phase fraction, where the rest of the split phase loses a component, is taken only when no other split of the trial phase lowers the Gibbs energy.

If the Rachford-Rice SS fails to converge, it proceeds to solve the system via Gibbs minimization in VT-space using lnK-β-ln v as variables [3].

After each solve, phases are removed (duplicates, vanishing fractions, or a phase whose combination with another lowers the Gibbs energy) or added from the stability test of each phase, for a maximum of `phase_iters` iterations.
The algorithm finishes when SS or the Gibbs minimization converges and no phase is added or removed, or after `phase_iters` iterations.
A converged result is not necessarily stable: the stability tests can miss a phase, and at the phase cap (see `max_phases`) an unstable result is kept when no phase can be replaced.
For equation-of-state models, the result is then checked (see Failed results below).

For a `CompositeModel` with a solid model, the solids (stoichiometric compounds of the fluid components given by the mapping) are added and removed in an outer loop until all of them are stable, the fluid phases are solved on the remaining feed. At least one fluid phase has to be present, use [`CEMFlash`](@ref) otherwise.

## Keyword Arguments:

- `K0` (optional), initial guess for the constants K.
- `x0` (optional), initial guess for the composition of phase x.
- `y0` (optional), initial guess for the composition of phase y.
- `n0` (optional), initial guess for all compositions. It can be a matrix or a vector of vectors.
- `K_tol = sqrt(eps(Float64))`, tolerance to stop the calculation (`norm(lnK,1) < K_tol`).
- `ss_iters = 6`, number of Successive Substitution iterations to perform.
- `nacc = 5`, accelerate successive substitution method every nacc steps. Should be an integer bigger than 3. Set to 0 for no acceleration.
- `second_order = true`, whether to solve the Gibbs energy minimization using the analytical hessian or not. If set to `false`, the Gibbs minimization will be done using L-BFGS.
- `full_tpd` = false, whether to start with a simple K-split or using an intensive TPD search first.
- `max_phases = typemax(Int)`, the maximum number of phases (at most `nc`): with that many phases, a trial phase of the stability test replaces an existing phase instead of being added, if that lowers the Gibbs energy. With `max_phases` below the number of components, a phase is replaced only when the material balance can be kept (the feed lies in the span of the new set of phase compositions). If no phase can be replaced, the unstable result is returned: with `verbose = true` a message names the trial phase that the cap kept out, and with `strict = true` (equation-of-state models) an error is thrown. For equation-of-state models, the tm of that trial phase is evaluated at the returned (checked) state, and the result counts as unstable when tm < -1e-8 by more than the spread of ln f between its phases.
- `phase_iters = 20`, the maximum number of solve-add/remove-phase iterations.
- `verbose = false`, if `true`, prints information about the iterations, the polish and failures.
- `strict = false`, equation-of-state models only. If `true`, an error is thrown instead of returning a NaN-filled result (see Failed results below), and when the phase cap leaves an unstable result (see `max_phases`).

## Failed results

For equation-of-state models, every result is checked before it is returned (output gate). Its compositions are first normalised to mole fractions, with the phase fractions scaled so that the amounts of the components in each phase are unchanged. Then:
- all phase fractions and compositions are finite and the phase fractions are not negative;
- the material balance closes;
- the phase volumes, re-solved at the returned compositions, are finite;
- every component of the feed is present in every phase: a component with a mole fraction of exactly 0 in a phase is not an equilibrium of an equation of state (its fugacity there is 0);
- max |ln fᵢ(k) - ln fᵢ(1)| ≤ 1e-8 over the phases k ≥ 2 and the components present in phases 1 and k, at those volumes (`K_tol` instead of 1e-8 when it is set above its default);
- no two phases with a positive fraction coincide: max |xᵢₐ - xᵢᵦ| ≤ 1e-6 and |vₐ/vᵦ - 1| ≤ 1e-6 for no pair of phases, at the re-solved volumes. Two identical phases satisfy every other check; they are not merged but fail the check.

A result that fails only the two fugacity checks (the fourth and fifth) is polished first. An absent component gets the mole fraction of equal fugacity with the phase holding most of it, xᵢₖ = xᵢⱼφᵢⱼ/φᵢₖ (phase k renormalised). Then the Gibbs energy is minimised in the mole numbers of all phases at a fixed number of phases, with the material balance of each component solved for the phase holding most of it, scaled variables and Newton steps with a modified Cholesky factorization of the Hessian, accepted only if the Gibbs energy decreases [4, pp. 29-30, eqs. 14-18], [5, ch. 11, eqs. 27-32, pp. 289-290] (a BFGS approximation of the Hessian with `second_order = false`). The polished result is checked again.
A result that passes is returned with the re-solved volumes, the Gibbs energy of the returned state, and `vapour_idx` the phase identified as vapour at its own volume (the one with the largest volume if several, -1 if none).
A result that fails is NaN-filled: NaN phase fractions, compositions, volumes and Gibbs energy, with the phase count of the failed result. With `strict = true`, an error is thrown instead.
The check does not test stability. Activity-coefficient and other models without a residual Helmholtz energy, and the fluid flashes inside the solid-phase loop, are not checked.

## References
1. Thermopack - Thermodynamic equilibrium algorithms reimplemented in a new framework. (2020, September 08). https://github.com/thermotools/thermopack. Retrieved May 4, 2024, from https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf
2.  Okuno, R., Johns, R. T. T., & Sepehrnoori, K. (2010). A new algorithm for Rachford-Rice for multiphase compositional simulation. SPE Journal, 15(02), 313–325. [doi:10.2118/117752-pa](https://doi.org/10.2118/117752-pa)
3.  Adhithya, T. B., & Venkatarathnam, G. (2021). New pressure and density based methods for isothermal-isobaric flash calculations. Fluid Phase Equilibria, 537(112980), 112980. [doi:10.1016/j.fluid.2021.112980](https://doi.org/10.1016/j.fluid.2021.112980)
4. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4)
5. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4.
"""
function MultiPhaseTPFlash(;
    K0 = nothing,
    x0 = nothing,
    y0 = nothing,
    n0 = nothing,
    K_tol = sqrt(eps(Float64)),
    ss_iters = 6,
    nacc = 5,
    second_order = true,
    full_tpd = false,
    max_phases = typemax(Int),
    flash_result = nothing,
    phase_iters = 20,
    verbose = false,
    strict = false) #TODO: find a better value for this

    if flash_result !== nothing
        comps = flash_result.compositions
        np = numphases(flash_result)
        np < 2 && incorrect_np_flash_error(MultiPhaseTPFlash,flash_result)
        #∑n = sum(flash_result.fractions)
        n00 = Vector{eltype(comps[1])}[]
        for i in 1:np
            push!(n00,collect(comps[i]))
        end
        return MultiPhaseTPFlash(;K0 = nothing,x0 = nothing, y0 = nothing,n0 = n00,K_tol,ss_iters,nacc,second_order,full_tpd,max_phases,phase_iters,verbose,strict)
    end

    if K0 == x0 == y0 == n0 === nothing #nothing specified
    #is_lle(equilibrium)
        T = Nothing
        n00 = nothing
    else
        if !isnothing(K0) & isnothing(x0) & isnothing(y0) & isnothing(n0) #K0 specified
            T = eltype(K0)
            n00 = nothing
        elseif isnothing(K0) & !isnothing(x0) & !isnothing(y0) & isnothing(n0) #x0, y0 specified
            T = Base.promote_eltype(x0, y0, 1.0)
            n00 = Vector{T}[]
            push!(n00,convert(Vector{T},x0))
            push!(n00,convert(Vector{T},y0))
        elseif isnothing(K0) & isnothing(x0) & isnothing(y0) & !isnothing(n0)
            if n0 isa Matrix
                T = Base.promote_eltype(n0, 1.0)
                n00 = Vector{T}[]
                for i in 1:size(n0,1)
                    push!(n00,convert(Vector{T},@view(n0[i,:])))
                end
            elseif n0 isa AbstractVector && eltype(n0) <: AbstractVector && !isempty(n0)
                T = Base.promote_eltype(n0[1], 1.0)
                n00 = Vector{T}[]
                for i in eachindex(n0)
                    push!(n00,convert(Vector{T},n0[i]))
                end
            else
                throw(error("invalid specification of n0"))
            end
        else
            throw(error("invalid specification of initial points"))
        end
    end
    #check for nacc
    if nacc in (1,2,3) || nacc < 0
        throw(error("incorrect specification for nacc"))
    end

    ss_iters < 0 && throw(error("incorrect specification for ss_iters"))
    phase_iters < 1 && throw(error("incorrect specification for phase_iters"))

    return MultiPhaseTPFlash{T}(K0,n00,K_tol,ss_iters,nacc,second_order,full_tpd,max_phases,phase_iters,verbose,strict)
end

is_vle(::MultiPhaseTPFlash) = false
is_lle(::MultiPhaseTPFlash) = false
is_unknown(::MultiPhaseTPFlash) = true

export MultiPhaseTPFlash

function index_reduction(m::MultiPhaseTPFlash{T},idx::AbstractVector) where T
    n0 = m.n0
    n0 !== nothing && (n0 = [n0i[idx] for n0i in n0])
    return MultiPhaseTPFlash{T}(index_reduction(m.K0,idx),n0,m.K_tol,m.ss_iters,m.nacc,m.second_order,m.full_tpd,m.max_phases,m.phase_iters,m.verbose,
                                m.strict)
end

function tpd_cache end

function tp_flash_multi_cache(model,p,T,z)
    _tpd_cache = tpd_cache(model,p,T,z)
    Hϕ = _tpd_cache[end]
    F_cache = zeros(Base.promote_eltype(model,p,T,z),length(z))
    F_cache2 = zeros(eltype(F_cache),length(z))
    F_cache3 = zeros(eltype(F_cache),length(z))
    f1,f2,f3 = _tpd_cache[1],_tpd_cache[2],_tpd_cache[3]
    F3,F4,F5,xdem,Fdem = zeros(eltype(F_cache),length(z)),zeros(eltype(F_cache),length(z)),zeros(eltype(F_cache),length(z)),zeros(eltype(F_cache),length(z)),zeros(eltype(F_cache),length(z))
    dem_cache = (F3,F4,F5,xdem,Fdem)
    comps_cache = fill(similar(f1),1)
    found_tpd = fill(similar(f1),0)
    found_tpd_lnphi = fill(similar(f1),0)
    found_tpd_volumes = similar(f1,0)
    v_cache = similar(f1)
    bi_cache = similar(f1)
    result_cache = comps_cache,bi_cache,v_cache
    phase_cache = (_tpd_cache,found_tpd,found_tpd_lnphi,found_tpd_volumes)
    ss_cache = result_cache,F_cache,F_cache2,F_cache3,f1,f2,f3,dem_cache,Hϕ
    return phase_cache,ss_cache
end

function resize_cache!(cache,np)
    _,ss_cache = cache
    nc = length(ss_cache[5])
    result_cache,F_cache,F_cache2,F_cache3,f1,f2,f3,dem_cache,Hϕ = ss_cache
    comps2,bi2,volumes2 = result_cache
    np_old = length(comps2)
    resize!(comps2,np)
    resize!(bi2,np)
    resize!(volumes2,np)
    for i in (np_old+1):np
        comps2[i] = similar(f1)
    end

    for fi in (F_cache,F_cache2,F_cache3)
        n_old = length(fi)
        resize!(fi,nc*np)
        n_old < nc*np && fill!(view(fi,(n_old+1):(nc*np)),zero(eltype(fi)))
    end

    for fi in dem_cache
        n_old = length(fi)
        resize!(fi,nc*np)
        n_old < nc*np && fill!(view(fi,(n_old+1):(nc*np)),zero(eltype(fi)))
    end
    return cache
end

#=
The flash without the output gate: the activity-model path (PTFlashWrapper), the fluid flashes inside the solids loop
(multiphase_solids.jl) and the local flash of the CEM polish (cem_local_flash) use it directly. `capped`: `nothing`, or a
Ref that receives the trial phase that the phase cap kept out of the final result (see _add_phases!; `nothing` if none).
=#
function tp_flash_multi_impl(model,p,T,z,method::MultiPhaseTPFlash;capped = nothing)
    cached_model = __tpflash_cache_model(model,p,T,z,:unknown)
    return tp_flash_multi(cached_model,p,T,z,method;capped)
end

#equation-of-state models (michelsen_eos): the result passes the output gate or is NaN-filled (multiphase_gated_result)
function tp_flash_impl(model,p,T,z,method::MultiPhaseTPFlash)
    michelsen_eos(model) || return tp_flash_multi_impl(model,p,T,z,method)
    capped = Ref{Any}(nothing)
    result = tp_flash_multi_impl(model,p,T,z,method;capped)
    return multiphase_gated_result(model,p,T,z,result,method;capped = capped[])
end

"""
    multiphase_gated_result(model,p,T,z,result::FlashResult,method::MultiPhaseTPFlash;capped = nothing)::FlashResult

Output gate and failure contract of `MultiPhaseTPFlash` for equation-of-state models (see "Failed results" in its
docstring). The compositions of `result` are normalised to mole fractions on a copy, with the phase fractions scaled so
that the amounts of the components in each phase are unchanged (`multiphase_normalize!`). The phases are labelled at
their own volumes (`michelsen_root_phase`, the vapour index of `result` where that fails) and checked with
`multiphase_convergence` with `distinct = true` (two coinciding phases fail, and are not polished). A result that fails
only on the fugacities (an absent component or max |Δln f|) is polished on a copy (`multiphase_polish!`) and checked
again. A passing result is returned with the re-solved volumes, its Gibbs
energy evaluated at the returned state, and the vapour index of the phase identified as vapour at its own volume (the
one with the largest volume if several, -1 if none). A failing one is NaN-filled (`multiphase_nan_result`), or an error
is thrown with `method.strict`. `capped`: the trial phase that the phase cap kept out of the result, as recorded by the
flash at its own state (`_add_phases!`), or `nothing`. Its tm is evaluated again at the returned state
(`multiphase_capped_tm`); below `MICHELSEN_TM_UNSTABLE` by more than the spread of ln f between the returned phases, the
passing result is unstable: a message with `method.verbose`, an error with `method.strict`.
"""
function multiphase_gated_result(model,p,T,z,result::FlashResult,method::MultiPhaseTPFlash;capped = nothing)
    np = numphases(result)
    TT = float(promote_type(eltype(result.fractions),eltype(result.volumes),mapreduce(eltype,promote_type,result.compositions)))
    comps = [convert(Vector{TT},collect(c)) for c in result.compositions]
    β = convert(Vector{TT},collect(result.fractions))
    vols = result.volumes
    multiphase_normalize!(comps,β)
    ivap = result.data.vapour_idx
    phases = [multiphase_label(model,T,comps[k],vols[k],k == ivap ? :vapour : :liquid) for k in 1:np]
    lnf_tol = michelsen_lnf_tol(method)
    failure,lnf_only,vols_new = multiphase_convergence(model,p,T,z,comps,β,vols,phases;lnf_tol,distinct = true)
    if failure !== nothing && lnf_only
        zn = z ./ sum(z)
        c2 = [copy(c) for c in comps]
        β2 = β ./ sum(β)
        v2 = copy(vols_new)
        out = multiphase_polish!(model,p,T,zn,c2,β2,v2,phases,method)
        failure2,_,vols2 = multiphase_convergence(model,p,T,zn,c2,β2,v2,phases;lnf_tol,distinct = true)
        method.verbose && @info "MultiPhaseTPFlash: polish of a result with $failure: $(out.iters) Newton steps, " *
            (failure2 === nothing ? "converged" : "not converged ($failure2)")
        if failure2 === nothing
            failure = nothing
            comps,β,vols_new = c2,β2,vols2
        else
            failure = "$failure, after the polish $failure2"
        end
    end
    if failure !== nothing
        method.strict && error("MultiPhaseTPFlash did not converge: $failure")
        method.verbose && @info "MultiPhaseTPFlash did not converge: $failure. Returning a NaN-filled result."
        return multiphase_nan_result(result)
    end
    if capped !== nothing
        tm,spread = multiphase_capped_tm(model,p,T,comps,vols_new,phases,capped)
        #margin: the tangent planes of the returned phases differ by up to the spread of ln f between them, so a trial
        #phase that is a trivial solution (one of the existing phases) has a tm of that order against the reference
        #phase; only a tm below the threshold by more than the spread shows a phase that the result is missing
        if tm < MICHELSEN_TM_UNSTABLE - spread
            msg = "the phase cap of $np phases (max_phases, at most the number of components) leaves an unstable " *
                  "result: a trial phase with tm = $tm at the returned state could not be added or swapped in"
            method.strict && error("MultiPhaseTPFlash: " * msg)
            method.verbose && @info "MultiPhaseTPFlash: " * msg
        end
    end
    #labels at the returned volumes: the vapour index is output only
    vapour_idx,vmax = -1,zero(eltype(vols_new))
    for k in 1:np
        if is_vapour(multiphase_label(model,T,comps[k],vols_new[k],phases[k])) && (vapour_idx == -1 || vols_new[k] > vmax)
            vapour_idx,vmax = k,vols_new[k]
        end
    end
    gated = FlashResult(comps,β,vols_new,FlashData(p,T,zero(eltype(vols_new)),vapour_idx))
    g,_ = modified_gibbs(model,gated)
    return FlashResult(comps,β,vols_new,FlashData(p,T,g,vapour_idx))
end

#=
tm of the trial phase w that the phase cap kept out (recorded by _add_phases! at the flash's own state: w, ln φ(w) at its
own root and the reference phase j), evaluated at the returned state: tm = 1 + Σᵢ wᵢ(ln wᵢ + ln φᵢ(w) − ln fᵢ(j) − 1),
with ln f(j) = ln x + ln φ(x) of phase j at its returned composition and volume (ln φ(w) does not depend on the state).
Also returns the spread of ln f between the returned phases (max over k ≥ 2 and the components present in phases 1 and
k of |ln fᵢ(k) − ln fᵢ(1)|, as the output gate measures it).
=#
function multiphase_capped_tm(model,p,T,comps,vols,phases,capped)
    np = length(comps)
    lnf = [log.(comps[k]) .+ first(modified_lnϕ(model,p,T,comps[k],nothing;phase = multiphase_label(model,T,comps[k],vols[k],phases[k]),
                                                vol0 = vols[k])) for k in 1:np]
    spread = zero(eltype(lnf[1]))
    for k in 2:np, i in eachindex(lnf[1])
        comps[1][i] > 0 && comps[k][i] > 0 && (spread = max(spread,abs(lnf[k][i] - lnf[1][i])))
    end
    w,lnϕw,j = capped.w,capped.lnϕw,capped.j
    1 <= j <= np || return oftype(spread,NaN),spread
    tm = one(spread)
    for i in eachindex(w)
        w[i] > 0 && (tm += w[i]*(log(w[i]) + lnϕw[i] - lnf[j][i] - 1))
    end
    return tm,spread
end

#=
Polish of a result that fails the output gate only on the fugacities (multiphase_gated_result), in place on comps, β
(on the scale of z) and vols: components absent from a phase get the equal-fugacity value (multiphase_fill_absent!),
then the F-phase Gibbs-energy Newton at fixed phase count (multiphase_newton!, merge = false; BFGS with
second_order = false, with a larger iteration budget). Returns the NamedTuple of multiphase_newton!.
=#
function multiphase_polish!(model,p,T,z,comps,β,vols,phases,method::MultiPhaseTPFlash)
    multiphase_fill_absent!(comps,model,p,T,z,β,vols,phases)
    second_order = method.second_order
    return multiphase_newton!(model,p,T,z,comps,β,vols,phases;second_order,maxiter = second_order ? 100 : 300,merge = false,
                              verbose = method.verbose)
end

function tp_flash_multi(model,p,T,nn,options = MultiPhaseTPFlash();capped = nothing)
    z = nn ./ sum(nn)
    capped_ref = something(capped,Ref{Any}(nothing))
    max_iter = options.phase_iters
    verbose = options.verbose
    TT = Base.promote_eltype(model,p,T,z)
    cache = tp_flash_multi_cache(model,p,T,z)
    _,ss_cache = cache
    idx_vapour = Ref(0)

    if options.n0 !== nothing
        #n phases provided. calculate volumes and fractions
        n0 = options.n0
        comps = Vector{TT}[]
        for i in eachindex(n0)
            push!(comps,convert(Vector{TT},n0[i]))
        end
        nc_cap = min(options.max_phases,length(z))
        if length(comps) > nc_cap
            #keep the nc_cap compositions with the largest fractions (ties: lower index).
            #ranking uses a copy-free solve: initial_beta! would overwrite compositions.
            β_rank = reduce(hcat,comps) \ z
            keep = sort!(sortperm(β_rank,rev = true,alg = MergeSort)[1:nc_cap]) #stable: ties keep the lower index
            comps = comps[keep]
        end
        n_phases = length(comps)
        βi = initial_beta!(comps,z)
        volumes = similar(βi)
        for i in eachindex(comps)
            volumes[i] = volume(model,p,T,comps[i])
            if idx_vapour[] == 0 && is_vapour(identify_phase(model,p,T,comps[i],vol = volumes[i]))
                idx_vapour[] = i
            end
        end
        δn_add = true

    elseif options.full_tpd #calculate full tpd.
        comps,tpds,_,phase_w = tpd(model,p,T,z,strategy = :default)
        min_tpd_verb = !isempty(tpds) ? minimum(tpds) : zero(eltype(tpds))*NaN
        verbose && @info "[MPFLASH] full_tpd: candidates = $(length(comps)), min_tpd = $min_tpd_verb"
        if isempty(comps)
            # No unstable phase found by TPD: we can bail out with this.
            comps = [Vector{TT}(z)]
            vz = volume(model,p,T,z)
            volumes = [vz]
            βi = [one(eltype(z))]
            δn_add = false
            verbose && @info "[MPFLASH] full_tpd: fallback to single-phase"
        else
            nc_cap = min(options.max_phases,length(z))
            if length(comps) > nc_cap #candidates are sorted by tm: keep the first nc_cap
                comps = comps[1:nc_cap]
                phase_w = phase_w[1:nc_cap]
            end
            βi = initial_beta!(comps,z)
            volumes = similar(βi)
            n_phases = length(comps)
            for i in eachindex(comps)
                phase_i = phase_w[i]
                volumes[i] = volume(model,p,T,comps[i],phase = phase_i)
                if idx_vapour[] == 0 && is_vapour(phase_i)
                    idx_vapour[] = i
                end
            end
            δn_add = true
        end
    else #split model manually
        res0 = pt_flash_x0(model,p,T,z,options)
        set_idx_vapour!(idx_vapour,model,res0)
        comps = [res0.compositions[1],res0.compositions[2]]
        volumes = [res0.volumes[1],res0.volumes[2]]
        βi = [res0.fractions[1],res0.fractions[2]]
        δn_add = true
    end

    result = FlashResult(comps, βi, volumes,FlashData(p,T))
    _result = (result,idx_vapour)
    δn_remove = false
    done = false
    converged = false
    iter = 0
    ss_converged = false
    neq_converged = false

    #step 1: tpd: we check if there is any unstable phase.

    #δn_add = _add_phases!(model,p,T,z,_result,cache,options)
    if !δn_add && length(comps) == 1
        g0,_ =modified_gibbs(model,result)
        return FlashResult(comps, βi, volumes, FlashData(p,T,g0))
    end
    gmix = NaN*one(eltype(volumes))
    #step 2: main loop,iterate flashes until all phases are stable
    while !done
        iter += 1

        if δn_add  || δn_remove#step 2.1: δn != 0. we add or remove phases and find new candidate ones.
            n_phases = length(comps)
            #sucessive substitution iteration
            cache = resize_cache!(cache,n_phases)
            ss_converged = tp_flash_multi_ss!(model,p,T,z,_result,ss_cache,options)
            #verbose && @info "succesive substitution with $n_phases phases done. convergence: $ss_converged"
            #gibbs minimization
            if !ss_converged && minimum(βi) > 0 && all(isfinite,βi)
                neq_converged,gmix = tp_flash_multi_neq!(model,p,T,z,_result,ss_cache,options)
            end

            verbose && @info "[MPFLASH] flash with $n_phases phases done:"
            verbose && @info (repr("text/plain",result))
            #add/remove phases
            capped_ref[] = nothing
            δn_remove = _remove_phases!(model,p,T,z,_result,cache,options)
            #a single remaining phase still needs a stability test
            if !δn_remove || isone(numphases(result))
                δn_add = _add_phases!(model,p,T,z,_result,cache,options;capped = capped_ref)
            else
                verbose && @info "[MPFLASH] removing phases:"
                verbose && @info (repr("text/plain",result))
                δn_add = false
            end
            if δn_add
                verbose && @info "[MPFLASH] adding phases:"
                verbose && @info (repr("text/plain",result))
            end
            converged = neq_converged || ss_converged
            no_new_phases = !δn_add && !δn_remove
            converged = converged && no_new_phases
            converged && ss_converged && (gmix = first(modified_gibbs(model,result,vapour_phase_index = idx_vapour[])))
        end
        done = iter > max_iter
        done = done || converged
        done = done || any(!isfinite,result.fractions) || minimum(result.fractions) < 0
        done = done || isone(numphases(result))
    end
    # Final cleanup: if duplicate phases remain (e.g., K≈1 leading to identical phases),
    # attempt a last consolidation to avoid returning duplicated phases.
    if numphases(result) > 1
        #the phases tested by _add_phases! changed: the phase cap no longer describes the result
        _remove_phases!(model,p,T,z,_result,cache,options) && (capped_ref[] = nothing)
        verbose && @info("[MPFLASH] final cleanup: removed duplicate/degenerate phases")
    end
    #a caller that passes `capped` judges the trial phase at its returned state (the output gate of tp_flash_impl)
    if verbose && capped === nothing && capped_ref[] !== nothing && capped_ref[].tm < MICHELSEN_TM_UNSTABLE
        @info "[MPFLASH] max_phases: the phase cap ($(min(options.max_phases,length(z))) phases) leaves an unstable result: " *
            "a trial phase with tm = $(capped_ref[].tm) could not be added or swapped in"
    end

    if multiphase_lone_phase!(model,p,T,z,_result)
        gmix = oftype(gmix,NaN) #g of the lone phase, not of the state before the collapse
    end
    set_idx_vapour!(idx_vapour,model,result)
    idx_vapour_final = iszero(idx_vapour[]) ? -1 : idx_vapour[]

    if !isfinite(gmix)
        gmix,_ = modified_gibbs(model,result;vapour_phase_index=idx_vapour_final)
    end

    final_result = FlashResult(result.compositions,result.fractions,result.volumes, FlashData(p,T,gmix,idx_vapour_final))
    model isa PTFlashWrapper && update_volume!(model,final_result)
    return final_result
end

function neq_converged(model,p,T,z,result)
    #TODO: add convergence criteria
    return true
end

function tp_flash_multi_ss!(model,p,T,z,_result,ss_cache,options)
    verbose = options.verbose
    result_cache,x0,x,xx,f1,f2,f3,dem_cache,Hϕ = ss_cache
    flash_result, idx_vapour = _result
    comps,βi,volumes = flash_result.compositions,flash_result.fractions,flash_result.volumes
    nc = length(z)
    np = length(βi)
    flash_result_dem = FlashResult(result_cache[1],result_cache[2],result_cache[3],FlashData(p,T))
    _result_dem = (flash_result_dem,idx_vapour)

    #we sort so the biggest phase fraction is at the end
    idx = sortperm(βi)
    comps .= comps[idx]
    βi .= βi[idx]
    volumes .= volumes[idx]
    if idx_vapour[] != 0
        idx_vapour[] = findfirst(==(idx_vapour[]),idx)
    end

    #set the initial values to 0
    x0 .= 0
    x .= 0
    xx .= 0

    #fill F with data
    xnp = comps[np]
    β = viewn(x0,nc,np)
    β = view(β,1:np)
    β .= βi
    for i in 1:(np-1)
        lnKi = viewn(x0,nc,i)
        xi = comps[i]
        # robust log ratio to avoid 0/0 → NaN
        for j in 1:nc
            xij,xnpj = xi[j],xnp[j]
            if xij == 0 && xnpj == 0
                lnKi[j] = zero(eltype(lnKi)) #log(1)
            else
                lnKi[j] = log(xij / xnpj)
            end
        end
    end

    #options
    ss_iters = options.ss_iters
    K_tol = options.K_tol
    nacc = options.nacc

    max_iters = ss_iters*np*nc
    itacc = 0
    converged = false
    F3,F4,F5,xdem,Fdem = dem_cache
    xdem .= 0
    F3 .= 0 #the acceleration history belongs to this call
    F4 .= 0
    F5 .= 0
    for i in 1:max_iters
        itacc += 1
        fixpoint_multiphase!(x, x0, model, p, T, z, _result, ss_cache, verbose)

        #a phase needs to be removed.
        findfirst_duplicate_phases(flash_result,false) != (0,0) && break

        #store values in cache
        if minimum(βi) < 0 || any(!isfinite,βi)
            break
        end

        #acceleration
        if itacc == (nacc - 2)
            F3 .= x
        elseif itacc == (nacc - 1)
            F4 .= x
        elseif itacc == nacc
            itacc = 0
            F5 .= x
            # acceleration using DEM (1 eigenvalues)
            xdem = dem!(xdem, F5, F4, F3)
            copyto!(flash_result_dem,flash_result)
            Fdem .= x
            fixpoint_multiphase!(Fdem, xdem, model, p, T, z, _result_dem, ss_cache, verbose)
            #the accelerated point is only valid if the phase fractions are finite and non-negative
            #(a negative fraction is the deactivation sentinel, unwritten blocks of Fdem are not valid)
            dem_valid = all(β -> isfinite(β) && β >= 0, flash_result_dem.fractions)
            if dem_valid
                gibbs = first(modified_gibbs(model,flash_result;vapour_phase_index=idx_vapour[]))
                gibbs_dem = first(modified_gibbs(model,flash_result_dem;vapour_phase_index=idx_vapour[]))
                dem_valid = isfinite(gibbs) && isfinite(gibbs_dem) && gibbs_dem < gibbs
            end
            if dem_valid
                copyto!(flash_result,flash_result_dem)
                x .= Fdem
            end
        end
        converged = dnorm(x0,x,1) < K_tol
        converged && break
        x0 .= x
    end

    return converged
end

function fixpoint_multiphase!(F, x, model, p, T, z, _result, ss_cache, verbose = false)
    #given constant K, calculate β
    multiphase_RR_β!(F, x, z, _result , ss_cache, verbose)
    #given constant β, calculate K
    #fail early if we reach a non valid result on β
    result, _ = _result
    if minimum(result.fractions) < 0 || any(!isfinite,result.fractions)
        return F
    end
    multiphase_RR_lnK!(F, x, model, p, T, z, _result, ss_cache)
    return F
end

function RR_t!(t,x,β)
    nc = length(t)
    np = div(length(x),nc)
    t .= 1
    for l in 1:(np - 1)
        Kl = viewn(x,nc,l)
        βl = β[l]
        for i in 1:nc
            #K at phase i
            t[i] += βl*expm1(Kl[i])
        end
    end
    return t
end

function RR_β_ai!(a,F,i,nc,np)
    for j in 1:(np - 1)
        Kj = viewn(F,nc,j)
        a[j] = 1 - Kj[i]
    end
    return a
end

function RR_t_x!(x,K,t,z)
    for i in eachindex(x)
        Ki,ti,zi = K[i],t[i],z[i]
        if isinf(Ki)
            x[i] = zi
        else
            x[i] = Ki * zi / ti
        end
    end
end

function ls_restricted(φ::P,λ) where P
    _d = φ.d
    _x = φ.z
    λmax = λ
    #=
    x -  λ*d = 0
    λ = x/d
    λmax = minimum(xi/di for i in eachindex(x))
    =#
    for i in eachindex(_x)
        λmax = min(λmax,_x[i]/_d[i])
    end
    return λmax
end

#constant K, calculate β
function multiphase_RR_β!(F, x, z, _result, ss_cache, verbose)
    F_cache = ss_cache[4]
    result, _ = _result
    βi =result.fractions
    nc = length(z)
    np = length(βi)
    βF = viewn(F,nc,np)
    #I've added a verbose option here, which can be converted into function parameters later

    #transforms lnK to K
    multiphase_lnK_K!(F_cache,x,np,nc)
    if np == 2
        K = viewn(F_cache,nc,1)
        # Use log-K norm to detect trivial split (K ≈ 1 multiplicatively)
        K_tol = sqrt(eps(eltype(K)))
        β_result = rachfordrice(K, z; K_tol, verbose)

        if isnan(β_result.V) && β_result.status != RRTrivial
            #try to save K? basically damping
            #lnKi[j] = log(xij / xnpj) -> xnp = x, xi = y
            y, x = result.compositions[1], result.compositions[2]
            K .= 0.5 * K .+ 0.5 * y ./ x
            β_result = rachfordrice(K, z; K_tol, verbose)
        end

        if β_result.status == RRTrivial
            β_result = RachfordRiceResult(0.5) #sentinel value
        end
        βF[1] = β_result.V
        βF[2] = β_result.L
        βi[1] = β_result.V
        βi[2] = β_result.L

        return F
    end
    deactivated_phase = Ref(0)
    f = RR_obj(x, z, _result, ss_cache, deactivated_phase)
    β0 = copy(βi)
    resize!(β0,np - 1)

    lb_β = similar(β0)
    ub_β = similar(β0)
    lb_β .= 0
    ub_β .= Inf
    ls = Solvers.BoundedLineSearch(lb_β,ub_β)
    βsol = similar(β0)
    βresult = Solvers.optimize(f,β0,LineSearch(Newton(linsolve = static_linsolve),ls))
    i_deact = deactivated_phase[]
    βsol .= Solvers.x_sol(βresult)
    ∑β = sum(βsol)
    for i in 1:(np-1)
        βF[i] = βsol[i]
        βi[i] = βsol[i]
    end
    if i_deact != 0
        βF[i_deact] = -1
        βi[i_deact] = -1
    end
    #update last phase fraction
    βF[np] = 1 - ∑β
    βi[np] = 1 - ∑β
    return F
end

function RR_deactivated_phase!(deactivated_phase,β)
    i0 = deactivated_phase[]
    i0 != 0 && return i0

    ix = something(findfirst(<(8.881784197001252e-16),β),0)
    if ix != 0
        deactivated_phase[] = ix
    end
    return ix
end

function RR_deactivate_phase_gh!(ix,df,d2f)
    ix == 0 && return nothing
    if df !== nothing
        df[ix] = 0
    end
    if d2f !== nothing
        d2f1 = @view d2f[ix,:]
        d2f2 = @view d2f[:,ix]
        d2f1 .= 0
        d2f2 .= 0
        d2f[ix,ix] = 1
    end
    return nothing
end

function RR_obj(x, z, _result, ss_cache, deactivated_phase)
    #okuno et al. (2010): objetive function, gradient, hessian
    function f(β)
        f3 = ss_cache[7]
        nc = length(z)
        t = RR_t!(f3,x,β) #we use lnK here.
        fx = zero(eltype(β))
        for i in 1:nc
            fx -= z[i]*log(abs(t[i]))
        end
        return fx
    end

    function g(df,β)
        f3 = ss_cache[7]
        result,_ = _result
        nc,np = length(z),numphases(result)
        t = RR_t!(f3,x,β) #we use lnK here.
        t_inv = t
        t_inv .= 1 ./ t
        df .= 0
        ix = RR_deactivated_phase!(deactivated_phase,β)
        for j in 1:(np-1)
            Kj = viewn(x,nc,j)
            for i in 1:nc
                df[j] += -expm1(Kj[i])*z[i]*t_inv[i]
            end
        end
        RR_deactivate_phase_gh!(ix,df,nothing)
        return df
    end

    function fg(df,β)
        f3 = ss_cache[7]
        result, _ = _result
        nc,np = length(z),numphases(result)
        ix = RR_deactivated_phase!(deactivated_phase,β)
        t = RR_t!(f3,x,β) #we use lnK here.
        fx = zero(eltype(β))
        for i in 1:nc
            fx -= z[i]*log(abs(t[i]))
        end
        df .= 0
        t_inv = t
        t_inv .= 1 ./ t
        for j in 1:(np-1)
            Kj = viewn(x,nc,j)
            for i in 1:nc
                df[j] += -expm1(Kj[i])*z[i]*t_inv[i]
            end
        end
        RR_deactivate_phase_gh!(ix,df,nothing)
        return fx,df
    end

    function fgh(df,d2f,β)
        f3 = ss_cache[7]
        result, _ = _result
        nc,np = length(z),numphases(result)
        ix = RR_deactivated_phase!(deactivated_phase,β)
        t = RR_t!(f3,x,β) #we use lnK here.
        fx = zero(eltype(β))
        for i in 1:nc
            fx -= z[i]*log(abs(t[i]))
        end
        t_inv = t
        t_inv .= 1 ./ t
        d2f .= 0
        df .= 0
        for j in 1:(np-1)
            Kj = viewn(x,nc,j)
            for i in 1:nc
                ΔKij = expm1(Kj[i])
                ti_inv = t_inv[i]
                zi = z[i]
                df[j] += -ΔKij*zi*ti_inv
                for k in 1:(np-1)
                    Kk = viewn(x,nc,k)
                    ΔKik = expm1(Kk[i])
                    d2f[j,k] += ΔKik*ΔKij*zi*ti_inv*ti_inv
                end
            end
        end
        #recommended by michelsen, to avoid making the hessian singular
        for i in 1:length(β)
            d2f[i,i] += 1e-10
        end
        RR_deactivate_phase_gh!(ix,df,d2f)
        return fx,df,d2f
    end

    function h(d2f,β)
        f3 = ss_cache[7]
        result, _ = _result
        nc,np = length(z),numphases(result)
        ix = RR_deactivated_phase!(deactivated_phase,β)
        t = RR_t!(f3,x,β)
        d2f .= 0
        t_inv = t
        t_inv .= 1 ./ t
        for j in 1:(np-1)
            Kj = viewn(x,nc,j)
            for i in 1:nc
                ΔKij = expm1(Kj[i])
                ti_inv = t_inv[i]
                zi = z[i]
                for k in 1:(np-1)
                    Kk = viewn(x,nc,k)
                    ΔKik = expm1(Kk[i])
                    d2f[j,k] += ΔKik*ΔKij*zi*ti_inv*ti_inv
                end
            end
        end
        #recommended by michelsen, to avoid making the hessian singular
        for i in 1:length(β)
            d2f[i,i] += 1e-10
        end
        RR_deactivate_phase_gh!(ix,nothing,d2f)
        return d2f
    end

    return ScalarObjective(f=f,
    g=g,
    fg=fg,
    fgh=fgh,
    h=h)
end

function multiphase_lnK_K!(F,x,np,nc)
    for l in 1:(np - 1)
        lnK = viewn(x,nc,l)
        K = viewn(F,nc,l)
        K .= exp.(lnK)
    end
    return F
end

function multiphase_K_lnK!(F,x,np,nc)
    for l in 1:(np - 1)
        K = viewn(x,nc,l)
        lnK = viewn(F,nc,l)
        lnK .= log.(K)
    end
    return F
end

function multiphase_RR_lnK!(F, x, model, p, T, z, _result, ss_cache)
    _,_,_,F_cache,f1,f2,f3,dem_cache,Hϕ = ss_cache
    result, idx_vapour = _result
    comps, βi, volumes = result.compositions,result.fractions,result.volumes
    nc = length(z)
    np = length(βi)
    minimum(βi) < 0 && return F
    multiphase_lnK_K!(F_cache,x,np,nc) #F_cache now contains Kij
    β = viewn(F,nc,np)

    ##okuno et al. (2010) : calculate t
    t = RR_t!(f3,x,β)
    #calculate new compositions for phase np
    xnp = comps[np]
    xnp .= z ./ t
    xnp ./= sum(xnp)
    phasenp = idx_vapour[] == np ? :vapour : :liquid
    lnϕnp_temp,vnp = modified_lnϕ(model, p, T, xnp, Hϕ, vol0 = last(volumes),phase = phasenp)
    #caches: f3 stores t, f2 stores lnϕ1
    lnϕnp = f2
    lnϕnp .= lnϕnp_temp
    volumes[end] = vnp
    #calculate new compositions for the rest of phases
    for i in 1:(np - 1)
        Ki = viewn(F_cache,nc,i)
        xi = comps[i]
        RR_t_x!(xi,Ki,t,z) #xi .= Ki .* z ./ t, handling the case of K = Inf
        xi ./= sum(xi)
    end

    #update lnK
    for i in 1:np - 1
        lnKi = viewn(F,nc,i)
        xi = comps[i]
        phasei = idx_vapour[] == i ? :vapour : :liquid
        lnϕi,vi = modified_lnϕ(model, p, T, xi, Hϕ, vol0 = volumes[i],phase = phasei)
        volumes[i] = vi
        lnKi .=  lnϕnp .- lnϕi
    end
    return F
end
#multialgorithm to add a new phase.

#if there is only one phase, tries diffusive stability - K values.
#otherwise, tries to split the phases according to tpd and gibbs optimization.
#capped: `nothing`, or a Ref that receives the trial phase the phase cap keeps out (_replace_phase! false): its tm, the
#composition w, ln φ(w) at its own root and the reference phase j (the lowest entry of tpds)
function _add_phases!(model,p,T,z,_result,cache,options;capped = nothing)
    result, idx_vapour = _result
    comps, β, volumes = result.compositions,result.fractions,result.volumes
    phase_cache,ss_cache = cache
    tpd_cache,found_tpd,found_tpd_lnphi,found_tpd_volumes = phase_cache
    _,_,_,_,_,Hϕ = tpd_cache
    result_cache = ss_cache[1]
    comp_cache = result_cache[1]
    np = length(comps)
    nc = length(z)
    verbose = options.verbose
    cap = min(options.max_phases,nc)
    np > cap && return false

    iter = np
    phases_comps = fill(:unknown,length(comps))
    if idx_vapour[] != 0
        fill!(phases_comps,:liquid)
        phases_comps[idx_vapour[]] = :vapour
    end
    phases_tpd = fill(:unknown,length(found_tpd))
    #step 1: find new tpds.
    for i in 1:iter
        w = comps[i]
        vw = volumes[i]

        if idx_vapour[] == 0
            phase_wi = identify_phase(model,p,T,w,vol = vw)
            if is_vapour(phase_wi)
                idx_vapour[] = i
            end
        else
            phase_wi = idx_vapour[] == i ? :vapour : :liquid
        end

        # If we only have a vapour phase and no liquid yet, we must search VLE, not LLE.
        # Restrict to LLE only once we already have both vapour and at least one liquid phase.
        is_lle = (idx_vapour[] != 0) && (length(comps) > 1)
        tpd_i = tpd(model,p,T,w,tpd_cache,reduced = true, strategy = :pure,break_first = true,lle = is_lle)
        # println("[MPFLASH] _add_phases!: i=", i, ", idx_vapour=", idx_vapour[], ", is_lle=", is_lle, ", found=", length(tpd_i[1]))
        isempty(tpd_i[1]) && continue
        already_found = false
        tpd_comps,_ttpd,phases_z,phases_w = tpd_i
        if is_vapour(phase_wi) && idx_vapour[] == 0
            idx_vapour[] = i
            fill!(phases_comps,:liquid)
            phases_comps[idx_vapour[]] = :vapour
        end
        y = tpd_comps[1]
        for k in eachindex(found_tpd)
            if z_norm(found_tpd[k],y) < 1e-5
                already_found = true #this tpd result was already found.
            end
        end

        already_found && continue
        phases_comps[i] = phases_z[1]
        push!(phases_tpd,phases_w[1])
        push!(found_tpd,y)
        lnϕy,vy = modified_lnϕ(model,p,T,y,Hϕ,phase = phases_w[1])
        push!(found_tpd_volumes,vy)
        push!(found_tpd_lnphi,copy(lnϕy))
    end
    #step 2: calculate a matrix of tpd for each value.
    # if no TPD candidates were found, nothing to add
    if isempty(found_tpd)
        verbose && @info("[MPFLASH] _add_phases!: no TPD candidates found")
        return false
    end

    tpds = zeros(length(found_tpd),length(comps))
    #cache di of components
    for i in eachindex(comps)
        di = comp_cache[i]
        __di,_ = modified_lnϕ(model, p, T, comps[i], Hϕ, vol0 = volumes[i])
        di .= __di .+ log.(comps[i])
    end

    for i in eachindex(found_tpd)
        lnϕw = found_tpd_lnphi[i]
        w = found_tpd[i]
        for j in 1:length(comps)
            dj = comp_cache[j]
            tpds[i,j] = 1 + @sum(w[k]*(log(w[k]) + lnϕw[k] - dj[k] - 1))
        end
    end
    #step 3: find the tpd with the lowest tpd value
    #a trial phase is added, or swapped in at the phase cap, only when its tm against a phase is below the instability
    #threshold of the two-phase verification (MICHELSEN_TM_UNSTABLE): a trial phase with a tm of rounding size is one of
    #the existing phases. A NaN entry is never below it
    any(<(MICHELSEN_TM_UNSTABLE),tpds) || return false
    if np == cap
        replaced = _replace_phase!(model,p,T,z,_result,tpds,found_tpd,found_tpd_volumes,phases_tpd)
        if !replaced && capped !== nothing
            ii,jj = Tuple(multiphase_tpd_argmin(tpds))
            capped[] = (tm = tpds[ii,jj],w = copy(found_tpd[ii]),lnϕw = copy(found_tpd_lnphi[ii]),j = jj)
        end
        return replaced
    end
    #check our current phases and the trial ones. For each trial phase (in order), the phases are split sources in
    #order, with only two phases the vapour last. The first accepted split away from its bound is taken; if every
    #accepted split of the trial phase is at its bound (the rest of the source loses a component), the first of them
    #from a source before the vapour
    for ii in eachindex(found_tpd)
        bound_split = nothing
        vapour_source = 0
        for kk in 1:(length(comps) + 1)
            if kk <= length(comps)
                jj = kk
                tpds[ii,jj] < MICHELSEN_TM_UNSTABLE || continue #only a pair below the threshold is split (not NaN)
                if idx_vapour[] == jj && length(comps) == 2 #only check liquid when we have a liquid and a vapour
                    vapour_source = jj
                    continue
                end
            else
                iszero(vapour_source) && continue
                jj = vapour_source #the vapour, last
            end
            w,vw = comps[jj],volumes[jj]

            #identify phase if not done
            if is_unknown(phases_comps[jj]) && idx_vapour[] == 0
                phases_comps[jj] = identify_phase(model,p,T,w,vol = vw)
            end

            phase_w = phases_comps[jj]
            if is_vapour(phase_w) && idx_vapour[] == 0 #we identified the vapour phase
                idx_vapour[] = jj
            end

            y,vy = found_tpd[ii],found_tpd_volumes[ii]
            if is_unknown(phases_tpd[ii])
                phases_tpd[ii] = identify_phase(model,p,T,y,vol = vy)
            end
            phase_y = phases_tpd[ii]
            #vy = volume(model,p,T,y,phase = phase_y)
            #phase not stable: generate a new one from tpd result
            result_split_tpd,βmax = _split_phase_tpd(model,p,T,w,y,phase_w,phase_y,vw,vy)
            β2 = result_split_tpd.fractions[2]
            dgi = result_split_tpd.data.g
            ((!isnan(dgi) && (dgi < 0) && !iszero(β2)) || isone(np)) || continue #new phase found
            if βmax - β2 > MULTIPHASE_SPLIT_BETA_TOL
                return multiphase_take_split!(model,p,T,_result,jj,result_split_tpd)
            end
            #at its bound: taken only if no split of this trial phase away from its bound is accepted
            bound_split === nothing && kk <= length(comps) && (bound_split = (jj,result_split_tpd))
        end
        if bound_split !== nothing
            jj,result_split_tpd = bound_split
            return multiphase_take_split!(model,p,T,_result,jj,result_split_tpd)
        end
    end
    return false
end

#phase jj takes the trial phase of the split (its vapour label follows the trial phase), the rest of phase jj is a new
#phase, or is merged into phase jj when it coincides with an existing phase. Returns true
function multiphase_take_split!(model,p,T,_result,jj,result_split_tpd)
    result, idx_vapour = _result
    comps, β, volumes = result.compositions,result.fractions,result.volumes
    β1,β2 = result_split_tpd.fractions
    x1,x2 = result_split_tpd.compositions
    v1,v2 = result_split_tpd.volumes
    #check that the new generated phase is not equal to one existing composition
    knew = 0
    for i in eachindex(comps)
        if z_norm(comps[i],x1) < 1e-5 && abs(1/v1 - 1/volumes[i]) <= 1e-4
            knew = i #the split resulted in a new phase equal to one already existing
        end
    end
    β0 = β[jj]
    β[jj] = β0*β2
    comps[jj] = x2
    volumes[jj] = v2
    #phase jj now holds the trial composition: its vapour label follows the trial
    if is_vapour(identify_phase(model,p,T,x2,vol = v2))
        idx_vapour[] = jj
    elseif idx_vapour[] == jj
        idx_vapour[] = 0
    end
    if iszero(knew)
        #new incipient phase
        push!(comps,x1)
        push!(volumes,v1)
        push!(β,β0*β1)
        if is_vapour(identify_phase(model,p,T,x1,vol = v1))
            idx_vapour[] = length(comps)
        end
        return true
    else
        #the new phase is similar to an existing one, we redistribute the fractions and volumes, without adding new phases.
        wi,wj = x1,comps[jj]
        vi,vj = v1,volumes[jj]
        βi,βj = β0*β1,β[jj]
        volumes[jj] = (βi*vi + βj*vj)/(βi + βj)
        β[jj] = (βi + βj)
        wj .= (βi .* wi .+ βj .* wj) ./ (βi .+ βj)
        return true
    end
end

#the entry of the tm matrix of _add_phases! with the lowest value that is not NaN, as argmin (the first one of equal
#entries): with NaN entries, argmin would return a NaN entry
function multiphase_tpd_argmin(tpds)
    kbest = first(CartesianIndices(tpds))
    tbest = tpds[kbest]
    for k in CartesianIndices(tpds)
        t = tpds[k]
        isnan(t) && continue
        if isnan(tbest) || isless(t,tbest)
            kbest,tbest = k,t
        end
    end
    return kbest
end

#np == nc: the phase rule does not allow a new phase, replace the existing phase that results in the lowest Gibbs energy
function _replace_phase!(model,p,T,z,_result,tpds,found_tpd,found_tpd_volumes,phases_tpd)
    result, idx_vapour = _result
    comps, β, volumes = result.compositions,result.fractions,result.volumes
    ii = multiphase_tpd_argmin(tpds)[1]
    y,vy = found_tpd[ii],found_tpd_volumes[ii]
    y_vapour = is_vapour(is_unknown(phases_tpd[ii]) ? identify_phase(model,p,T,y,vol = vy) : phases_tpd[ii])
    gbest,_ = modified_gibbs(model,result,vapour_phase_index = idx_vapour[])
    kbest,βbest,idx_best = 0,β,idx_vapour[]
    for k in eachindex(comps)
        y_vapour && idx_vapour[] != 0 && k != idx_vapour[] && continue
        comps_k = [j == k ? y : comps[j] for j in eachindex(comps)]
        Ak = reduce(hcat,comps_k)
        if size(Ak,1) == size(Ak,2)
            Fk = lu!(Ak,check = false)
            issuccess(Fk) || continue #singular: no unique fractions for this set (e.g. y coincides with a kept phase)
            βk = Fk \ z
        else
            #fewer phases than components (max_phases < nc): the fractions are only valid if the feed is in their span
            Fk = qr(Ak,ColumnNorm())
            dk = abs.(diag(Fk.R))
            minimum(dk) > 1e-10*maximum(dk) || continue #y coincides with a kept phase
            βk = Fk \ z
            norm(Ak*βk - z,Inf) < 1e-10 || continue
        end
        (all(isfinite,βk) && minimum(βk) >= 0) || continue
        idx_k = y_vapour ? k : (idx_vapour[] == k ? 0 : idx_vapour[])
        volumes_k = [j == k ? vy : volumes[j] for j in eachindex(comps)]
        gk,_ = modified_gibbs(model,FlashResult(comps_k,βk,volumes_k,FlashData(p,T)),vapour_phase_index = idx_k)
        if gk < gbest
            gbest,kbest,βbest,idx_best = gk,k,βk,idx_k
        end
    end
    iszero(kbest) && return false
    comps[kbest] = copy(y)
    volumes[kbest] = vy
    β .= βbest
    idx_vapour[] = idx_best
    return true
end

#a single remaining phase is the feed: it holds all the material, so its composition is z and its fraction is 1.
#returns true if a lone phase was reset to the feed.
function multiphase_lone_phase!(model,p,T,z,_result)
    result, idx_vapour = _result
    isone(numphases(result)) || return false
    comps, β, volumes = result.compositions,result.fractions,result.volumes
    copyto!(comps[1],z)
    β[1] = 1
    volumes[1] = volume(model,p,T,z)
    idx_vapour[] = is_vapour(identify_phase(model,p,T,z,vol = volumes[1])) ? 1 : 0
    return true
end

#find the phase with the minimum βi. if mixing that phase with any other phase generates
#a more stable phase, remove it
function _remove_phases!(model,p,T,z,_result,cache,options)
    result, idx_vapour = _result
    comps, β, volumes = result.compositions,result.fractions,result.volumes
    #strategy 0: remove all "equal" phases.
    #if phases are equal (equal volume and comps), fuse them

    np = numphases(result)
    for _ in 1:(np*np)
        i,j = findfirst_duplicate_phases(result,false)
        if i == j == 0
            break
        end
        merge_phase!(result,i,j) #phase j is deleted, i < j
        if idx_vapour[] == j
            idx_vapour[] = i
        elseif idx_vapour[] > j
            idx_vapour[] -= 1
        end
    end

    if numphases(result) == 1
        multiphase_lone_phase!(model,p,T,z,_result)
        return true
    end

    #strategy A: remove all phases with βi < βmin = 4eps(eltype(βi))
    β_remove = findall(<(4eps(eltype(β))),β)
    adjust_idx_vapour!(idx_vapour,β_remove)

    if !isempty(β_remove)
        #remove all phases with negative values
        delete_phase!(result,β_remove)
        #a single phase cannot be reconstituted, it needs a stability test instead
        if isone(numphases(result))
            multiphase_lone_phase!(model,p,T,z,_result)
            return true
        end

        #add a new phase and reconstitute it
        push!(comps,similar(comps[1]))
        push!(β,0.0)

        reconstitute_x!(comps,z,β,length(β))
        push!(volumes,volume(model,p,T,comps[end]))
        if idx_vapour[] == 0 && is_vapour(identify_phase(model,p,T,comps[end],vol = volumes[end]))
            idx_vapour[] = length(comps)
        end
        return true
    end

    #strategy B: remove one phase that does not help in equilibria
    np = numphases(result)
    βmin,imin = findmin(β)
    wmin,vmin = comps[imin],volumes[imin]
    phase_min = vapour_idx_to_symbol(idx_vapour[],imin)
    gmin,_ = modified_gibbs(model,p,T,wmin,phase_min,vmin)
    wmix = similar(comps[1])
    for i in 1:np
        i == imin && continue
        wi,βi,vi = comps[i],β[i],volumes[i]
        wmix .= βi .* wi .+ βmin .* wmin
        βmix = βi + βmin
        wmix .= wmix ./ sum(wmix)
        phasei = vapour_idx_to_symbol(idx_vapour[],i)
        #gi = eos(model,vi,T,wi) + vi*p
        gi,_ = modified_gibbs(model,p,T,wi,phasei,vi)
        #gmix = eos(model,vmix,T,wmix) + vmix*p
        gmix,vmix = modified_gibbs(model,p,T,wmix,:unknown)
        Δg = βmix*gmix - βi*gi - βmin*gmin
        if Δg < 0 #the mixed phase has a lower Gibbs energy than the sum of its parts. remove minimum fraction phase.
            comps[i] = wmix
            β[i] = βmix
            volumes[i] = vmix
            delete_phase!(result,imin)
            adjust_idx_vapour!(idx_vapour,imin)
            return true
        end
    end
    return false
end

#given a list of β_remove, remove the corresponding phase
function adjust_idx_vapour!(idx_vapour,β_remove)
    if idx_vapour[] in β_remove
        idx_vapour[] = 0
    end

    idx_vapour_new = idx_vapour[]
    idx_vapour_current = idx_vapour[]
    #when removing phases, adjust the index of the vapour phase
    if idx_vapour_current != 0
        for β_idx in β_remove
            if idx_vapour_current >= β_idx
                idx_vapour_new = idx_vapour_new - 1
            end
        end
        idx_vapour[] = idx_vapour_new
    end
    return idx_vapour[]
end

function set_idx_vapour!(idx_vapour,model,result)
    idx_vapour[] != 0 && return idx_vapour[]
    if result.data.vapour_idx > 0
        idx_vapour[] = result.data.vapour_idx
        return idx_vapour[]
    end

    np = numphases(result)
    p,T = result.data.p,result.data.T
    v = result.volumes
    x = result.compositions

    for i in 1:np
        if is_vapour(identify_phase(model,p,T,x[i],vol = v[i]))
            idx_vapour[] = i
            break
        end
    end
    return idx_vapour[]
end



#absolute tolerance in β of the 1-D search of split_phase_tpd; a split within it of the upper bound of β is at its bound
const MULTIPHASE_SPLIT_BETA_TOL = 1e-5

function split_phase_tpd(model,p,T,z,w,phase_z = :unknown,phase_w = :unknown,vz = volume(model,p,T,z,phase = phase_z),vw = volume(model,p,T,w,phase = phase_w))
    return first(_split_phase_tpd(model,p,T,z,w,phase_z,phase_w,vz,vw))
end

#the split of split_phase_tpd and the upper bound of its 1-D search in the fraction β of w (the split is at its bound
#when β is within MULTIPHASE_SPLIT_BETA_TOL of it: the rest (z - βw)/(1 - β) loses a component)
function _split_phase_tpd(model,p,T,z,w,phase_z,phase_w,vz,vw)
    #w is a phase found via tpd.
    #=if w has a negative tpd, then it exists phases x1,x2 such as
    β*g(x1) + (1 - β)*g(x2) < g(w)
    x1 = w
    x2 = (z -  β*w)/(1 - β)


    βmin = 0
    z -  β*w = 0
    z/w = β
    βmax = minimum(zi/wi for i in comps)
    =#
    #@show kk
    β2 = one(eltype(w))
    # Robust upper bound: consider only indices with w[i] > 0 to avoid 0/0 and Inf pollution
    for (zi, wi) in zip(z,w)
        β2 = ifelse(wi > 0, min(β2, zi/wi), β2)
    end
    x2 = similar(w)
    g1,_ = modified_gibbs(model,p,T,w,phase_w,vw)
    gz,_ = modified_gibbs(model,p,T,z,phase_z,vz)

    if isone(β2)
        x2 .= z
    else
        @. x2 = (z -  β2 * w) / (1 - β2)
    end
    #@show β2
    x3 = x2
    phase = phase_w == phase_z ? phase_z : (is_vapour(phase_w) ? :liquid : :unknown)
    cache = Ref(g1)

    function ff(_β)
        x3 .= (z .-  _β .* w) ./ (1 .- _β)
        gw,_vw = modified_gibbs(model,p,T,x3,phase)
        dgi = _β*g1 + (1-_β)*gw - gz
        cache[] = _vw
        return dgi
    end

    sol = Solvers.optimize(ff,(zero(β2),β2),Solvers.BoundOptim1Var(),NLSolvers.OptimizationOptions(x_abstol = MULTIPHASE_SPLIT_BETA_TOL,x_reltol = 1e-12))
    βi = Solvers.x_sol(sol)
    dgi_sol = Solvers.x_minimum(sol)
    v3_sol = cache[]
    x3 .= (z .-  βi .* w) ./ (1 .- βi)
    fracs = SVector((1 - βi),βi)
    volumes = SVector(v3_sol,vw)
    comps = SVector(x3,w)
    return FlashResult(comps,fracs,volumes,FlashData(p,T,dgi_sol)),β2
end


function tp_flash_multi_neq!(model,p,T,z,_result,ss_cache,options)
    result_cache,x0,x,xx,f1,f2,f3,dem_cache,Hϕ = ss_cache
    result, _ = _result
    comps, βi, volumes = result.compositions,result.fractions,result.volumes
    np = numphases(result)
    nc = length(z)
    resize!(x,(np-1)*nc + (np - 1) + np)
    vx = @view x[(end - np + 1):end]
    for i in 1:np
        vx[i] = log(volumes[i])
    end
    if any(!isfinite,βi) || minimum(βi) < 0
        gmix = zero(eltype(βi))/0
        return false,gmix
    end
    opt_options = OptimizationOptions(maxiter = 30)
    f = multi_g_obj(model,p,T,z,_result,ss_cache)
    if options.second_order
        sol = Solvers.optimize(f,x,LineSearch(Newton2(x)),opt_options)
        gmix = Solvers.x_minimum(sol)
        F = Solvers.x_sol(sol)
    else
        sol = Solvers.optimize(f,x,LineSearch(LBFGS()))
        gmix = Solvers.x_minimum(sol)
        F = Solvers.x_sol(sol)
    end

    idx_β_begin = (np-1)*nc + 1
    idx_β_end = idx_β_begin + np - 2
    β = view(F,idx_β_begin:idx_β_end)
    v = @view F[(end - np + 1):end]
    xnp = f2
    t = RR_t!(f1,F,β)
    βnp = 1 - sum(β)
    xnp .= z ./ t
    xx_np = comps[np]
    xx_np .= xnp
    volumes[np] = exp(v[np])
    for i in 1:np-1
        xxi = comps[i]
        Ki = viewn(F,nc,i)
        xxi .= xnp .* exp.(Ki)
        βi[i] = β[i]
        volumes[i] = exp(v[i])
    end
    βi[np] = βnp
    converged = neq_converged(model,p,T,z,result)
    return converged,gmix
end

function multi_g_obj(model,p,T,z,_result,ss_cache)
    result, idx_vapour = _result
    RT = Rgas(model)*T
    nc = length(z)
    np = numphases(result)
    function f(𝕏)
        xnp = similar(𝕏,nc)
        xi = similar(𝕏,nc)
        idx_β_begin = (np-1)*nc + 1
        idx_β_end = idx_β_begin + np - 2
        β = view(𝕏,idx_β_begin:idx_β_end)
        vols = view(𝕏,(idx_β_end+1):length(𝕏))
        t = RR_t!(xi,𝕏,β)
        βnp = 1 - sum(β)
        xnp .= z ./ t
        vnp = vols[np]
        phase_np = vapour_idx_to_symbol(idx_vapour[],np)

        #g = βnp*(eos(model,vnp,T,xnp) + p*vnp)
        if has_a_res(model)
            g = βnp*(eos(model,vnp,T,xnp) + p*vnp)/RT
        else
            g = βnp*modified_gibbs(model,p,T,xnp,phase_np,vnp)[1]
        end

        for i in 1:np-1
            Ki = viewn(𝕏,nc,i)
            xi .= xnp .* exp.(Ki)
            vi = exp(vols[i])
            phase_i = vapour_idx_to_symbol(idx_vapour[],i)
            #g += β[i]*(eos(model,vi,T,xi) + p*vi)
            if has_a_res(model)
                g += β[i]*(eos(model,vi,T,xi) + p*vi)/RT
            else
                g += β[i]*modified_gibbs(model,p,T,xi,phase_i,vi)[1]
            end
        end
        return g
    end
    return f
end

function initial_beta!(comps,z)
    isempty(comps) && throw(ArgumentError("initial_beta! received no phase compositions (comps is empty)"))
    βi = reduce(hcat,comps) \ z
    βmin,imin = findmin(βi)

    if βmin < 0
        for i in eachindex(βi)
            βi[i] < 0 && (βi[i] = 0)
        end
        reconstitute_x!(comps,z,βi,imin)
    end
    βi ./= sum(βi)
    return βi
end

function reconstitute_x!(comps,z,bi,i0)
    #phase i0 is rebuilt: the other phases keep their relative amounts and together hold the fraction β,
    #the new phase holds 1 - β with composition (z - β z1)/(1 - β), so that ∑ bi xi = z.
    z1 = similar(comps[1])
    z1 .= 0
    S = zero(eltype(bi))
    for i in eachindex(bi)
        if i != i0
            z1 .+= bi[i] * comps[i]
            S += bi[i]
        end
    end
    z1 ./= sum(z1)
    β = one(eltype(z1))
    z2 = comps[i0]
    for i in eachindex(z)
        β = min(β,z[i]/z1[i])
    end
    β = 0.5*β
    z2 .= (z .- β .*z1)/(1 .- β)
    for i in eachindex(bi)
        i != i0 && (bi[i] = bi[i]/S*β)
    end
    bi[i0] = 1 - β
end
