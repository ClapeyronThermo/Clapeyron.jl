"""
    MichelsenTPFlash{T}(;kwargs...)

Method to solve non-reactive multicomponent flash problem by Michelsen's method.

Only two phases are supported. By default, a stability test of the feed decides whether it splits: a stable feed is
returned as one phase, and the split of an unstable feed starts from the composition of the new phase found by the
test. If initial values are given (`K0`, `x0` and `y0`, or `flash_result`), or with `stability = false`, the split
starts from them, or from the Wilson correlation. Successive substitution, followed if needed by a minimization of the
Gibbs energy, converges the split, and the result is checked before it is returned.

In a region with three or more phases, the result is a two-phase split that is not the minimum of the Gibbs energy. Use
[`MultiPhaseTPFlash`](@ref) when more than two phases may form; `check_stability = true` reports such a result.

## Keyword Arguments:
- `equilibrium`: `:vle` for liquid vapor equilibria, `:lle` for liquid liquid equilibria, `:unknown` if not specified.
- `K0`: initial guess for the K-values.
- `x0`: initial guess for the composition of phase x.
- `y0`: initial guess for the composition of phase y.
- `vol0`: initial guesses for phase x and phase y volumes.
- `K_tol`: tolerance to stop the calculation. A two-phase result is converged when the largest difference of the
  logarithms of the fugacities of a component between the two phases is below `K_tol`.
- `ss_iters`: number of Successive Substitution iterations to perform. When the quick test of the feed decides the
  split (see the extended help), its three steps come first and count towards `ss_iters`.
- `nacc`: accelerate successive substitution method every nacc steps. Should be an integer bigger than 3. Set to 0 for no acceleration.
- `second_order`: method used to minimize the Gibbs energy when successive substitution has not converged after
  `ss_iters` iterations: a quasi-Newton (BFGS) method if `false` (default), Newton's method in the mole numbers of both
  phases if `true`. Newton's method evaluates second derivatives of the model in every iteration, and also converges
  when a component is present in a phase in trace amounts.
- `noncondensables`: arrays with names (strings) of components non allowed on the liquid phase. In the case of LLE equilibria, corresponds to the `x` phase.
- `nonvolatiles`: arrays with names (strings) of components non allowed on the vapour phase. In the case of LLE equilibria, corresponds to the `y` phase.
- `flash_result::FlashResult`: can be provided instead of `x0`,`y0` and `vol0` for initial guesses.
- `stability`: if `true` (default), the stability test of the feed decides the phase split. Not used with initial
  values or with `noncondensables` and `nonvolatiles`, which the stability test does not take into account. `false`
  starts every flash from the Wilson correlation, as versions before 0.6.32 did: faster, but a single phase is then not
  verified, and a split can converge to a phase that is not stable.
- `check_stability`: if `true`, results that did not start from the stability test are verified with one too: a
  two-phase split that is unstable is restarted from the new phase, and a result that remains unstable is reported (a
  message with `verbose = true`, an error with `strict = true`). Use it where a wrong local minimum could go unnoticed,
  or to detect a third phase. It costs one or two more stability tests per flash. Not verified: results with
  `noncondensables` or `nonvolatiles`, a split whose phase `x` lacks a component of the feed, and a result that fails
  the convergence check. `false` by default.
- `strict`: if `true`, an error is thrown, instead of returning the result, when the result fails the convergence
  check, when the feed is unstable but no phase split converged, or, with `check_stability = true`, when the result
  remains unstable. `false` by default.
- `verbose` : if set to `true`, the method will display additional information in the REPL.

When [`tp_flash`](@ref) chooses this method for a cubic equation of state, it uses `ss_iters = 15` and
`second_order = true`, unless they are given or `noncondensables` or `nonvolatiles` are.

Explicit-solvent electrolyte models keep the procedure of `stability = false`, without the stability test and the
convergence check.

## Result values

This flash method will always return two phases, independently of the amount of actual phases in equilibria.
The phase in the first index is considered the `x` phase (always liquid, except the incipient phase of a vapour feed, see below), whereas the phase on the second index is considered the `y` phase (vapour phase in VLE, liquid phase in LLE).
In this way, one can recover the converged K value by dividing the compositions in the following way:

```julia
x,y = result.compositions
K = y ./ x
```

On two-phase equilibria, there are two different phases, with non-zero phase fractions and compositions, whereas on one-phase equilibria, one phase will have a zero phase fraction and one phase will have a phase fraction equal to `sum(z_bulk)`.
We will name the phase with non-zero phase fraction "active phase"; the phase with null phase fraction will be named "incipient" phase.
A two-phase equilibria result will have two active phases and zero incipient phases, a one-phase equilibria result will have one active phase and one incipient phase.
We can get the amount of active phases using [`Clapeyron.numphases(result,true)`](@ref Clapeyron.numphases), and check whatever phase is active via [`Clapeyron.is_active_phase`](@ref).

A result that fails the convergence check is returned as computed, with the compositions the method reached. Where
the phase split itself fails (no solution of the Rachford-Rice equation, or a material balance that does not close),
the phase fractions and volumes are `NaN` and both compositions are the feed, as in earlier versions. With
`strict = true` an error is thrown instead; `verbose = true` tells why the check failed.

### K-values on results with incipient phases

On a one-phase equilibria result, the K value calculated via `K = y ./ x` is not a valid equilibrium K with respect to the bulk composition.
This value is still useful, but some care is needed while handling this result. we can identify three cases:

1.  "hard" liquid and "hard" vapour: In those cases, the converged K value has all Kᵢ > 1 (vapour result), or all Kᵢ < 1 (liquid result).
    Because compositions in a `FlashResult` are normalized, the K obtained via `y ./ x` will have at least one value equal to `1`.
1.  "soft" liquid and "soft" vapour: In those cases, while K converged, no vapour fraction `β` in the range (0,1) can satisfy `β = Clapeyron.rachfordrice(K,z)`.
    In this case, `minimum(K) < 1` and `maximum(K) > 1`.
1.  "trivial" result: No separation could be done, and the flash procedure converged to the trivial result `K .= 1`.
    The phase is still identified (so the active phase can still be identified as liquid or vapour), no incipient phase could be found.
    In this case, `all(isone,K) == true`.

When the stability test decides that the feed is stable, the incipient phase is the phase nearest to forming: the
stationary point with the lowest tangent plane distance among the trial phases of the test that converged by
successive substitution, or a stationary point less than `K_tol` below the tangent plane whose split ends as one phase.
It is the feed itself (the "trivial" result) if no trial phase converged to another
stationary point, or, with `equilibrium = :vle`, if that point is a liquid and the feed is a liquid. A liquid incipient
phase of a liquid feed makes the result liquid-liquid (`data.vapour_idx = -1`), and the incipient phase of a vapour
feed can be a vapour-like composition. Where successive substitution from the Wilson K-values (`stability = false`)
converges to the same stationary point, the K-values are the same; they differ where it reaches another one.

# Extended help

## Procedure

With `stability = true` and no initial values:
1. Michelsen's quick test [2, 3]: three successive substitution steps from the Wilson K-values. If the split has a
   lower Gibbs energy than the feed, the feed is unstable, and the flash continues from the K-values and volumes of
   these steps as with `stability = false`, for the remaining `ss_iters - 3` steps (none if `ss_iters ≤ 3`). This
   split is verified only with `check_stability = true`. Skipped with `equilibrium = :lle`.
2. Otherwise, or if that split ends as one phase, the stability test of the feed ([`Clapeyron.tpd`](@ref), with liquid
   trial phases only for `:lle`) [1]. A stable feed is returned as one phase. For an unstable feed, a split starts from
   the stationary point of the test with the lowest tangent plane distance `tm`, with the K-values Kᵢ = Wᵢ/zᵢ of the
   stationary point in mole numbers W [3, ch. 10]. A liquid stationary point of a liquid feed gives a liquid-liquid
   split (skipped with `:vle`), otherwise a vapour-liquid one. If the split ends as one phase, or as two phases that
   the stability test would call the same (the trivial solution), the next stationary points with `tm < -K_tol` are
   tried, and then the procedure of `stability = false`, which is also used if every stationary point with
   `tm < -K_tol` pairs with the feed as two vapours (or as two liquids with `:vle`). If no stationary point has
   `tm < -K_tol` and the split from the first one ends as one phase, the feed is stable to the tolerance of the flash.
3. A two-phase split from the stability test is verified [3, ch. 10]: phase x is tested against its own tangent plane,
   which the converged phases share. A trial phase with `tm < -K_tol` shows that the split is not the minimum of the
   Gibbs energy: new splits start from that phase paired with x and with y, and a converged split with a lower Gibbs
   energy replaces the result. With `check_stability = true` every result is verified this way (a single phase by step
   2), and the test is repeated after a replacement to report a result that is still unstable.

In every case, successive substitution is accelerated every `nacc` iterations with the dominant eigenvalue method [4],
and a result is converged if 0 ≤ β ≤ 1, the material balance closes, each phase has a volume root and the largest
difference of `ln fᵢ` between the phases is below `K_tol`.

## Newton's method (`second_order = true`)

The Gibbs energy of the two phases is minimized in the mole numbers of both phases [2, 3]. For each component, the amount in the phase that holds most of it follows from the material balance [2, 5], so the amount of a component that is a trace in a phase is a variable itself, not the difference of two nearly equal amounts. Each Newton step uses a modified Cholesky factorization of the hessian, which gives a descent direction where the hessian is not positive definite, and a backtracking line search on the Gibbs energy. The method converges when the largest difference of `ln f̂ᵢ` between the phases is below `K_tol`; otherwise, the result is built from its last iterate, after at most 100 steps. With `ss_iters = 0`, it starts from the Rachford-Rice split of the initial K-values (when the quick test decides, of the K-values after its three steps). With `noncondensables` or `nonvolatiles`, Newton's method works in the vapour mole numbers instead.

## References
1. Michelsen, M.L. (1982). The isothermal flash problem. Part I. Stability. Fluid Phase Equilibria, 9(1), 1-19. [doi:10.1016/0378-3812(82)85001-2](https://doi.org/10.1016/0378-3812(82)85001-2)
2. Michelsen, M.L. (1982). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9(1), 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4)
3. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects (2nd ed.), chapters 10 and 11. Tie-Line Publications.
4. Crowe, A.M., & Nishio, M. (1975). Convergence promotion in the simulation of chemical processes - the general dominant eigenvalue method. AIChE Journal, 21(3), 528-533. [doi:10.1002/aic.690210314](https://doi.org/10.1002/aic.690210314)
5. Hammer, M. (2025). Thermodynamic equilibrium algorithms - Reimplemented in a new framework. Thermopack memo. <https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf>
"""
struct MichelsenTPFlash{T} <: TPFlashMethod
    equilibrium::Symbol
    K0::Union{Vector{T},Nothing}
    x0::Union{Vector{T},Nothing}
    y0::Union{Vector{T},Nothing}
    v0::Union{Tuple{T,T},Nothing}
    K_tol::Float64
    ss_iters::Int
    nacc::Int
    second_order::Bool
    noncondensables::Union{Nothing,Vector{String}}
    nonvolatiles::Union{Nothing,Vector{String}}
    verbose::Bool
    stability::Bool
    check_stability::Bool
    strict::Bool
end

michelsen_use_opt_solver(::MichelsenTPFlash) = true
michelsen_itss(method::MichelsenTPFlash) = method.ss_iters

Base.eltype(method::MichelsenTPFlash{T}) where T = T

function index_reduction(m::MichelsenTPFlash{T},idx::AbstractVector) where T
    K0,x0,y0 = index_reduction(m.K0,idx),index_reduction(m.x0,idx),index_reduction(m.y0,idx)
    return MichelsenTPFlash{T}(m.equilibrium,K0,x0,y0,m.v0,m.K_tol,m.ss_iters,m.nacc,m.second_order,m.noncondensables,m.nonvolatiles,m.verbose,
                               m.stability,m.check_stability,m.strict)
end

function Solvers.primalval(method::MichelsenTPFlash{T}) where {T}
    if T === nothing
        return Solvers.primalval_struct(method,T)
    else
        return Solvers.primalval_struct(method,Solvers.primal_eltype(T))
    end
end

function tp_flash_pure_michelsen(model,p,T,z)
    ps,_,_ = extended_saturation_pressure(model,T)
    _1 = one(Base.promote_eltype(model,p,T,z))
    _0 = zero(_1)
    n = sum(z)
    if ps > p
        βi = [_0,_1*n]
        vv = volume(model,p,T,z,phase = :v)
        vl = vv
    else
        βi = [_1*n,_0]
        vl = volume(model,p,T,z,phase = :l)
        vv = vl
    end
    vapour_idx = 2
    volumes = [vl,vv]
    comps = [[1.0],[1.0]]
    flash0 = FlashResult(comps,βi,volumes,FlashData(p,T,_0,vapour_idx))
    g = first(modified_gibbs(model,flash0))
    return FlashResult(comps,βi,volumes,FlashData(p,T,g,vapour_idx))
end

tp_flash_pure(model,p,T,z,method::MichelsenTPFlash) = tp_flash_pure_michelsen(model,p,T,z)

numphases(::MichelsenTPFlash) = 2

function MichelsenTPFlash(;equilibrium = :unknown,
                        K0 = nothing,
                        x0 = nothing,
                        y0 = nothing,
                        v0 = nothing,
                        K_tol = sqrt(eps(Float64)),
                        ss_iters = 21,
                        nacc = 5,
                        second_order = false,
                        noncondensables = nothing,
                        nonvolatiles = nothing,
                        flash_result = nothing,
                        verbose = false,
                        stability = true,
                        check_stability = false,
                        strict = false)
    !(is_vle(equilibrium) | is_lle(equilibrium) | is_unknown(equilibrium))  && throw(error("invalid equilibrium specification for MichelsenTPFlash"))

    if flash_result isa FlashResult
        comps,β,volumes = flash_result.compositions,flash_result.fractions,flash_result.volumes
        np = numphases(flash_result)
        np != 2 && incorrect_np_flash_error(MichelsenTPFlash,flash_result)
        w1,w2 = comps[1],comps[2]
        v = (volumes[1],volumes[2])
        return MichelsenTPFlash(;equilibrium,x0 = w1,y0 = w2,v0 = v,K_tol,ss_iters,nacc,second_order,noncondensables,nonvolatiles,verbose,
                                stability,check_stability,strict)
    end

    if K0 == x0 == y0 === nothing #nothing specified
        #is_lle(equilibrium)
        T = Nothing
    else
        if !isnothing(K0) & isnothing(x0) & isnothing(y0) #K0 specified
            T = eltype(K0)
        elseif isnothing(K0) & !isnothing(x0) & !isnothing(y0)  #x0, y0 specified
            T = eltype(x0)
        else
            throw(error("invalid specification of initial points"))
        end
    end
    #check for non-volatiles / non-condensables here
    #if is_lle(equilibrium)
    #    if !isnothing(nonvolatiles) && length(nonvolatiles) > 0
    #        throw(error("LLE equilibria does not support setting nonvolatiles"))
    #    end
    #
    #    if !isnothing(noncondensables) && length(noncondensables) > 0
    #        throw(error("LLE equilibria does not support setting noncondensables"))
    #    end
    #end
    nonvolatiles isa String && (nonvolatiles = [nonvolatiles])
    noncondensables isa String && (noncondensables = [noncondensables])
    #check for nacc
    if nacc in (1,2,3) || nacc < 0
        throw(error("incorrect specification for nacc"))
    end

    if T === Nothing && v0 !== nothing
        TT = Base.promote_eltype(v0[1],v0[2])
        _v0 = (v0[1],v0[2])
    elseif T !== Nothing && v0 !== nothing
        TT = Base.promote_eltype(one(T),v0[1],v0[2])
        _v0 = (v0[1],v0[2])
    else
        TT = T
        _v0 = v0
    end

    return MichelsenTPFlash{TT}(equilibrium,K0,x0,y0,_v0,K_tol,ss_iters,nacc,second_order,noncondensables,nonvolatiles,verbose,
                                stability,check_stability,strict)
end

function tp_flash_impl(model::EoSModel,p,T,z,method::MichelsenTPFlash)
    TT = Base.promote_eltype(model,p,T,z)
    #the stability test works on the components present in the feed
    model_r,idx_r = index_reduction(model,z)
    if length(model_r) == 1
        return michelsen_typed_result(index_expansion(tp_flash_pure(model_r,p,T,z[idx_r],method),idx_r),TT)
    elseif !all(idx_r)
        return index_expansion(tp_flash_impl(model_r,p,T,z[idx_r],index_reduction(method,idx_r)),idx_r)
    end
    model = __tpflash_cache_model(model,p,T,z,method.equilibrium)
    equilibrium,K_tol,verbose = method.equilibrium,method.K_tol,method.verbose
    #the stability test does not know which components are kept out of a phase
    constrained = !isempty(something(method.noncondensables,String[])) || !isempty(something(method.nonvolatiles,String[]))
    test_feed = method.stability && isnothing(method.K0) && isnothing(method.x0) && !constrained
    cache = ∂lnϕ_cache(model,p,T,z,Val{false}())
    options = TPDOptions(lle = is_lle(equilibrium))
    #two phases that the stability test would call the same are the trivial solution (both phases the feed), whose
    #fugacities are equal for any phase fraction: not a phase split
    is_split(r) = all(>(0),r.fractions) && z_norm(r.compositions[1],r.compositions[2]) >= options.tol_trivial

    #1. the procedure without the stability test (tp_flash_impl_michelsen): a split from the initial values, or from the
    #Wilson K-values. With the stability test, only if Michelsen's quick test proves the feed unstable: three successive
    #substitution steps from the Wilson K-values give a split with a lower Gibbs energy than the feed
    rr_start,start = !test_feed,method
    if test_feed && !is_lle(equilibrium)
        lnϕz,_ = modified_lnϕ(model,p,T,z,cache)
        dz = log.(z) .+ lnϕz
        gz,g = dot(z,dz),zero(TT)
        K,lnK,x,y = similar(z,TT),similar(z,TT),similar(z,TT),similar(z,TT)
        tp_flash_K0!(K,model,p,T,z,cache)
        no_constraint = (falses(length(z)),falses(length(z)))
        RR = RachfordRiceResidual(K,z,no_constraint...)
        vols = (zero(TT)/zero(TT),zero(TT)/zero(TT))
        for _ in 1:3
            β_result = rachfordrice(RR;K_tol)
            if β_result.status != RREq #no split
                g = gz
                break
            end
            update_rr!(x,y,RR,β_result)
            lnK,vx,vy,g = update_K!(lnK,model,p,T,x,y,z,β_result.V,vols,(:liquid,:vapour),no_constraint,cache)
            vols = (vx,vy)
            K .= exp.(lnK)
        end
        rr_start = g < gz - tpd_floor(z,dz)
        verbose && @info "MichelsenTPFlash: quick test, Gibbs energy of the split from the Wilson K-values - feed = $(g - gz)"
        #the procedure continues from the K-values and volumes of the three steps. They started as a vapour-liquid split,
        #so the procedure would not have taken its liquid-liquid start from the Wilson K-values either.
        if rr_start
            start = MichelsenTPFlash(;equilibrium,K0 = K,v0 = vols,K_tol,ss_iters = max(method.ss_iters - 3,0),
                                     nacc = method.nacc,second_order = method.second_order,verbose)
        end
    end
    result,failure = nothing,nothing
    if rr_start
        result = tp_flash_impl_michelsen(model,p,T,z,start,cache)
        failure = michelsen_check(model,p,T,z,result,K_tol,cache)
    end

    #2. the stability test of the feed: it decides the split if step 1 has not found one, and checks a single phase
    #from step 1 with check_stability. Splits start from its stationary points, in order of increasing tm.
    from_test = false
    if (test_feed && !(result !== nothing && is_split(result))) ||
            (method.check_stability && !test_feed && !constrained && !is_split(result))
        test = tpd2(model,p,T,z,options,TPDCache(model,p,T,z,cache))
        phase_z = test.data.phase
        tm_first,w_inc = nothing,nothing
        for i in eachindex(test.tpd)
            tm = test.tpd[i]
            tm_first !== nothing && tm >= -K_tol && break
            w = test.compositions[i]
            phase_w = michelsen_trial_phase(model,p,T,w,test.volumes[i],test.phases[i])
            new = michelsen_split_from(model,p,T,z,method,equilibrium,z,phase_z,w,phase_w,tm,cache)
            new === nothing && continue
            tm_first === nothing && (tm_first = tm)
            if is_split(new)
                result,failure,from_test = new,michelsen_check(model,p,T,z,new,K_tol,cache),true
                break
            elseif tm >= -K_tol #the feed is stable to the tolerance of the flash
                w_inc = (w,phase_w)
                break
            end
            verbose && @info "MichelsenTPFlash: the split from the stationary point with tm = $tm ended as one phase."
        end
        if !from_test
            #the test does not decide for a feed without a volume root, nor with :lle for a feed without a liquid root (it
            #has no trial phase then)
            vz = volume(model,p,T,z,phase = phase_z)
            decided = isfinite(vz) && !(is_lle(equilibrium) && !is_liquid(phase_z))
            #stable to the tolerance of the flash: no stationary point with tm < -K_tol (a split from the first one, if
            #it pairs with the feed, ended as one phase)
            stable = decided && (isempty(test.tpd) || test.tpd[1] >= -K_tol)
            if !stable
                #a stationary point with tm < -K_tol, but no split: the splits from those points ended as one phase, or
                #they pair with the feed as two vapours (or as two liquids with :vle). The procedure without the
                #stability test, if not done.
                if result === nothing
                    result = tp_flash_impl_michelsen(model,p,T,z,method,cache)
                    failure = michelsen_check(model,p,T,z,result,K_tol,cache)
                end
                if failure === nothing && decided && !is_split(result)
                    tm = test.tpd[1]
                    if (tm_first === nothing || tm_first >= -K_tol) && is_vle(equilibrium)
                        #every point with tm < -K_tol is a split excluded by :vle: reported like a split that remains
                        #unstable
                        method.check_stability && (failure = "single-phase result is unstable (tm = $tm): a split excluded by equilibrium = :vle exists")
                    else
                        failure = "the feed is unstable (tm = $tm), but no phase split converged"
                    end
                end
            elseif test_feed #(with check_stability, a single phase from step 1 that the test confirms is kept)
                if w_inc === nothing
                    w_inc = (z,phase_z)
                    st = test.stationary
                    if st !== nothing
                        phase_st = michelsen_trial_phase(model,p,T,st.w,st.volume,st.phase)
                        #with :vle, a liquid incipient phase of a liquid feed would make the result liquid-liquid
                        if !(is_vle(equilibrium) && is_liquid(phase_z) && is_liquid(phase_st))
                            w_inc = (st.w,phase_st)
                        end
                    end
                end
                w,phase_w = w_inc
                verbose && @info "MichelsenTPFlash: the feed ($phase_z) is stable, incipient phase $w ($phase_w)"
                x,y = similar(z,TT),similar(z,TT)
                vw = w === z ? vz : volume(model,p,T,w,phase = phase_w)
                #the feed is x (β = 0) on a liquid root and y (β = 1) on a vapour root
                liquid = is_liquid(phase_z)
                x .= liquid ? z : w
                y .= liquid ? w : z
                β = liquid ? [one(TT),zero(TT)] : [zero(TT),one(TT)]
                volumes = liquid ? [vz,vw] : [vw,vz]
                vapour_idx = is_lle(equilibrium) || (w !== z && liquid && is_liquid(phase_w)) ? -1 : 2
                flash0 = FlashResult([x,y],β,volumes,FlashData(p,T,zero(TT),vapour_idx))
                g = first(modified_gibbs(model,flash0))
                result,failure = FlashResult([x,y],β,volumes,FlashData(p,T,g,vapour_idx)),nothing
            end
        end
    end

    #3. verification of a two-phase split (from the stability test; every split with check_stability): phase x is tested
    #against its tangent plane, shared by y. A trial phase with tm < -K_tol starts new splits with x and with y.
    if !constrained && failure === nothing && is_split(result) && (from_test || method.check_stability)
        tm_unstable = nothing
        for attempt in 1:2
            (xs,ys),vxs = result.compositions,result.volumes[1]
            any(iszero,xs) && break #no tangent plane for a component absent from x
            lnϕx,_ = modified_lnϕ(model,p,T,xs,cache;phase = :liquid,vol0 = vxs)
            #every component of x stays in the test (reduced = true), also a trace far below the amount at which tpd
            #leaves it out: it can hold all of that component in x, and the trial phase rich in it shows the instability
            options_x = TPDOptions(di = log.(xs) .+ lnϕx,trivial = [ys],reduced = true,lle = is_lle(equilibrium))
            test_x = tpd2(model,p,T,xs,options_x,TPDCache(model,p,T,xs,cache))
            tm_unstable = isempty(test_x.tpd) || test_x.tpd[1] >= -K_tol ? nothing : test_x.tpd[1]
            (tm_unstable === nothing || attempt == 2) && break
            wt = test_x.compositions[1]
            phase_wt = michelsen_trial_phase(model,p,T,wt,test_x.volumes[1],test_x.phases[1])
            verbose && @info "MichelsenTPFlash: the split is unstable (tm = $tm_unstable, trial phase $phase_wt), new splits from the trial phase."
            replaced = false
            for (a,phase_a) in ((xs,:liquid),(ys,result.data.vapour_idx == -1 ? :liquid : :vapour))
                split_a = michelsen_split_from(model,p,T,z,method,equilibrium,a,phase_a,wt,phase_wt,tm_unstable,cache)
                split_a === nothing && continue
                if is_split(split_a) && split_a.data.g < result.data.g && michelsen_check(model,p,T,z,split_a,K_tol,cache) === nothing
                    result,replaced = split_a,true
                end
            end
            (replaced && method.check_stability) || break
        end
        if method.check_stability && tm_unstable !== nothing
            excluded = is_unknown(equilibrium) ? "" : ", or a split excluded by equilibrium = :$equilibrium"
            failure = "two-phase result is unstable (tm = $tm_unstable): a state with a lower Gibbs energy exists (a third phase$excluded)"
        end
    end

    if failure !== nothing
        msg = "MichelsenTPFlash: $failure"
        method.strict && error(msg)
        verbose && @info msg
    end
    return michelsen_typed_result(result,TT)
end

#=
The result in the number type TT of the inputs of the flash: the volumes and the Gibbs energy of upstream's procedure
are not inferred, and this gives tp_flash_impl a concrete return type.
=#
function michelsen_typed_result(r,TT)
    (x,y),(βx,βy),(vx,vy),d = r.compositions,r.fractions,r.volumes,r.data
    return FlashResult(Vector{TT}[x,y],TT[βx,βy],TT[vx,vy],FlashData{TT}(d.p,d.T,d.g,d.vapour_idx,d.solid_idx))
end

#=
The phase of a trial phase w of a stability test, which ended on the volume v as a `label` trial. A vapour trial on a
gas-like volume is a vapour, and a liquid trial on a liquid-like volume (or the zero volume of the liquid of a PT-based
model) a liquid. A trial on a root of the other kind (near a critical point) is identified at v. The label of a
PT-based model is exact: its vapour trials are evaluated with the gas model, while identify_phase at their volume
compares the Gibbs energies of the liquid and the vapour of w.
=#
function michelsen_trial_phase(model,p,T,w,v,label)
    is_vapour(label) == (v > 0.5*volume(BasicIdeal(),p,T,w)) && return label
    phase = identify_phase(model,p,T,w,vol = v)
    return is_unknown(phase) ? label : phase
end

#=
A split of the feed z from a phase `a` and a stationary point w, with tangent plane distance tm, of a stability test
against the tangent plane of `a`. At the stationary point, in mole numbers W = exp(-tm)⋅w, ln Wᵢ + ln φᵢ(w) =
ln aᵢ + ln φᵢ(a): the K-values Kᵢ = Wᵢ/aᵢ (the liquid is phase x) are those of the first successive substitution
step from the pair. Returns `nothing` for two vapours, and for two liquids with equilibrium = :vle. `cache`: the
∂lnϕ_cache of the flash.
=#
function michelsen_split_from(model,p,T,z,method,equilibrium,a,phase_a,w,phase_w,tm,cache)
    W = exp(-tm) .* w
    if is_lle(equilibrium) || (is_liquid(phase_a) && is_liquid(phase_w))
        is_vle(equilibrium) && return nothing
        K,split_equilibrium = W ./ a,:lle
    elseif is_vapour(phase_a) && is_vapour(phase_w)
        return nothing
    else
        K,split_equilibrium = (is_vapour(phase_w) ? W ./ a : a ./ W),:vle
    end
    split = MichelsenTPFlash(;equilibrium = split_equilibrium,K0 = K,K_tol = method.K_tol,ss_iters = method.ss_iters,
                             nacc = method.nacc,second_order = method.second_order,verbose = method.verbose)
    return tp_flash_michelsen_result(model,p,T,z,split,split_equilibrium,cache)
end

#=
Convergence check of a result: `nothing`, or the reason it fails. A single phase needs a finite volume. A two-phase
split needs 0 ≤ β ≤ 1, the material balance and, at volume roots solved at the compositions of the phases,
max |ln fᵢ(x) - ln fᵢ(y)| ≤ tol over the components present in both phases. `cache`: a ∂lnϕ_cache of the model.
=#
function michelsen_check(model,p,T,z,result,tol,cache)
    (x,y),(vx,vy),β = result.compositions,result.volumes,result.fractions[2]
    isnan(β) && return "no phase split (β = NaN)"
    iszero(β) && return isfinite(vx) ? nothing : "no volume root of the phase"
    isone(β) && return isfinite(vy) ? nothing : "no volume root of the phase"
    0 < β < 1 || return "phase fraction β = $β outside [0, 1]"
    material_balance_rr_converged((x,y),z,β) || return "material balance not closed"
    lnϕx,vx = modified_lnϕ(model,p,T,x,cache;phase = :liquid,vol0 = vx)
    lnfx = log.(x) .+ lnϕx
    lnϕy,vy = modified_lnϕ(model,p,T,y,cache;phase = result.data.vapour_idx == -1 ? :liquid : :vapour,vol0 = vy)
    isfinite(vx) && isfinite(vy) || return "no volume root of a phase"
    err = zero(eltype(lnfx))
    for i in eachindex(x)
        x[i] > 0 && y[i] > 0 && (err = max(err,abs(lnfx[i] - log(y[i]) - lnϕy[i])))
    end
    return err <= tol ? nothing : "max |Δln f| = $err above K_tol = $tol"
end


#`cache`: a ∂lnϕ_cache of the model for the flash, built if not given
function tp_flash_impl_michelsen(model,p,T,z,method,cache = nothing)
    model_cached = __tpflash_cache_model(model,p,T,z,method.equilibrium)
    result = tp_flash_michelsen_result(model_cached,p,T,z,method,method.equilibrium,cache)
    # LLE initial point was chosen automatically -> check for more stable vapour phase
    if is_unknown(method.equilibrium) && result.data.vapour_idx == -1
        result_vle = tp_flash_michelsen_result(model_cached,p,T,z,method,:vle,cache)
        result_vle.data.g < result.data.g && return result_vle
    end
    return result
end

function tp_flash_michelsen_result(model,p,T,z,method,equilibrium = method.equilibrium,cache = nothing)
    x,y,β,v,lle = tp_flash_michelsen(model,p,T,z,method,true,equilibrium,cache)
    vapour_idx = lle ? -1 : 2
    volumes = [v[1],v[2]]
    comps = [x,y]
    βi = [1-β ,β]
    flash0 = FlashResult(comps,βi,volumes,FlashData(p,T,zero(β),vapour_idx))
    g = isnan(β) ? β : first(modified_gibbs(model,flash0))
    return FlashResult(comps,βi,volumes,FlashData(p,T,g,vapour_idx))
end

function tp_flash_michelsen(model_full::EoSModel, p, T, z_full, method = MichelsenTPFlash(), reduced = false, equilibrium = method.equilibrium, cache = nothing)

    K0 = method.K0
    x0 = method.x0
    y0 = method.y0
    vol0 = method.v0
    K_tol = method.K_tol
    itss = michelsen_itss(method)
    nacc = method.nacc
    second_order = hasfield(typeof(method),:second_order) ? method.second_order : false
    use_opt_solver = michelsen_use_opt_solver(method)
    verbose = method.verbose
    non_inx_list = method.noncondensables
    non_iny_list = method.nonvolatiles

    if !reduced
        model,z_nonzero = index_reduction(model_full,z_full)
    else
        model,z_nonzero = model_full,fill(true,length(model_full))
    end
    z = z_full[z_nonzero]

    if is_vle(equilibrium) || is_unknown(equilibrium)
        phasex,phasey = :liquid,:vapour
    elseif is_lle(equilibrium)
        phasex,phasey = :liquid,:liquid
    end

    # Setting the initial guesses for volumes
    vol0 === nothing && (vol0 = (nothing,nothing))
    volx, voly = vol0

    # constructing non-in-x list
    model_components = component_list(model)
    non_inx = comps_in_equilibria(model_components,non_inx_list)
    non_inx .= (!).(non_inx)
    # constructing non-in-y list
    non_iny = comps_in_equilibria(model_components,non_iny_list)
    non_iny .= (!).(non_iny)

    non_inw = (non_inx,non_iny)
    phases = (phasex,phasey)

    # components that are allowed to be in two phases
    in_equilibria = @. !non_inx & !non_iny

    if reduced && any(iszero,z)
        for i in 1:length(z)
            if iszero(z[i])
                in_equilibria[i] = false
            end
        end
    end

    # Computing the initial guess for the K vector
    TT = Base.promote_eltype(model,p,T,z)
    x = similar(z,TT)
    y = similar(z,TT)
    x .= z
    y .= z
    K,lnK = similar(x),similar(x)
    dlnϕ_cache = cache === nothing ? ∂lnϕ_cache(model, p, T, x, Val{false}()) : cache
    _0,_1 = zero(TT),one(TT)
    RR = RachfordRice.RachfordRiceResidual(K,z,non_inx,non_iny)
    if !isnothing(K0)
        #K0 should be the same size as the input model
        check_arraysize(model_full,K0)
        K .=  @view K0[z_nonzero]
        lnK .= log.(K)
        verbose && @info "K0 already provided"
    elseif !isnothing(x0) && !isnothing(y0)
        check_arraysize(model_full,x0)
        check_arraysize(model_full,y0)
        x .= @view(x0[z_nonzero])
        y .= @view(y0[z_nonzero])
        x ./= sum(x)
        y ./= sum(y)
        lnK .= log.(y ./ x)
        lnK,volx,voly,_ = update_K!(lnK,model,p,T,x,y,z,nothing,(volx,voly),phases,non_inw,dlnϕ_cache)
        K .= exp.(lnK)
        verbose && @info "x0,y0 provided, calculating K0 via Clapeyron.update_K!"
    elseif is_vle(equilibrium) || is_unknown(equilibrium)
        # VLE correlation for K
        verbose && @info "K0 calculated via pure VLE correlation"
        tp_flash_K0!(K,model,p,T,z,dlnϕ_cache)
        phasex = :liquid
        phasey = :vapour
        phases = (:liquid,:vapour)
        #if we can't predict K, we use lle
        if is_unknown(equilibrium)
            Kmin,Kmax = extrema(RR)
            if Kmax < 1 #only try LLE if the VLE K0 suggests only liquid phase
                verbose && @info "VLE correlation failed, trying LLE initial point."
                K_lle = K0_lle_init(model,p,T,z,TPDCache(model,p,T,z,dlnϕ_cache);reduced)
                if any(!isone,K_lle) #only use LLE result if actually exists
                    K .= K_lle
                    phasey = :liquid
                    phases = (:liquid,:liquid)
                end
                lnK .= log.(K)
            end
        end
        lnK .= log.(K)
       # volx,voly = NaN*_1,NaN*_1
    else
        verbose && @info "K0 calculated via LLE initial point (tpd)"
        K .= K0_lle_init(model,p,T,z,TPDCache(model,p,T,z,dlnϕ_cache);reduced)
        lnK .= log.(K)
        phasey = :liquid
        phases = (:liquid,:liquid)
    end
    verbose && @info "K0 = $K"
    # Initial guess for phase split
    status = RachfordRice.rr_status(RR,K_tol = K_tol)
    status0 = status
    #=
    TREND bubble/dew initialization
    Maybe initial K values overshoot the actual phase split.
    if the initial K values generate a single phase result, but we can split the K into two compositions (Kmin < 1 or Kmax > 1)
    then we start at the bubble (or dew conditions)
    =#

    if status == RRLiquid || status == RRVapour
        bubble = status == RRLiquid
        if !rr_feasible(RR)
            β = rr_feasibility_projection!(RR,z,bubble;verbose = verbose)
            x,y = update_rr!(K,β,z,x,y,non_inx,non_iny)
        else
            β = bubble ? _0 : _1
        end
        status = RREq
        βsgn = ifelse(bubble,1,-1)
        β += βsgn*eps(eltype(β))
        β_result = RachfordRiceResult(β)
    elseif status == RREq
        β_result = rachfordrice(RR; K_tol, verbose)
        β = β_result.V
    else
        β = _0/_0
        β_result = RachfordRiceResult(β)
    end

    verbose && @info "initial vapour fraction = $β"

    if status != RREq
        verbose && @info "initial point is single-phase (does not satisfy Rachford-Rice constraints). Exiting early"
        exit_early = true
    else
        exit_early = false
    end
        # Stage 1: Successive Substitution
    error_lnK = _1
    it = 0
    itacc = 0

    if nacc != 0
        lnK3,lnK4,lnK5,K_dem,lnK_dem = similar(lnK),similar(lnK),similar(lnK),similar(lnK),similar(lnK)
        x_dem,y_dem = similar(x),similar(y)
    else
        lnK3,lnK4,lnK5,K_dem,lnK_dem = lnK,lnK,lnK,lnK,lnK
        x_dem,y_dem = x,y
    end

    lnK_old = similar(lnK)
    β_old = typemax(TT)
    gibbs = one(_1)
    gibbs_dem = one(_1)
    vcache = Ref((_1, _1))
    verbose && @info "_____________________________________________________________________________________
      iter  status     β                error_lnK        K"
    while !exit_early && (error_lnK > K_tol || abs(β_old-β) > 1e-9) && it < itss && status in (RREq,RRLiquid,RRVapour)
        it += 1
        itacc += 1
        lnK_old .= lnK
        β_old = β

        x,y = update_rr!(x,y,RR,β_result)

        # Updating K's
        lnK,volx,voly,gibbs = update_K!(lnK,model,p,T,x,y,z,β,(volx,voly),phases,non_inw,dlnϕ_cache)
        vcache[] = (volx,voly)
        # acceleration step
        if itacc == (nacc - 2)
            lnK3 .= lnK
        elseif itacc == (nacc - 1)
            lnK4 .= lnK
        elseif itacc == nacc
            itacc = 0
            lnK5 .= lnK
            # acceleration using DEM (1 eigenvalues)
            lnK_dem = dem!(lnK_dem, lnK5, lnK4, lnK3)
            K_dem .= exp.(lnK_dem)

            RR_dem = RachfordRiceResidual(K_dem,z,non_inx,non_iny)
            β_dem_result = rachfordrice(RR_dem, β; K_tol, verbose)
            β_dem = β_dem_result.V
            x_dem,y_dem = update_rr!(x_dem,y_dem,RR_dem,β_dem_result)
            lnK_dem,volx_dem,voly_dem,gibbs_dem = update_K!(lnK_dem,model,p,T,x_dem,y_dem,z,β_dem,(volx,voly),phases,non_inw,dlnϕ_cache)
            # only accelerate if the Gibbs energy is reduced
            if gibbs_dem < gibbs
                lnK .= lnK_dem
                volx = _1 * volx_dem
                voly = _1 * voly_dem
                vcache[] = (volx,voly)
                β = _1 * β_dem
            end
        end
        K .= exp.(lnK)
        β_result = rachfordrice(RR, β; K_tol, verbose)
        β = β_result.V
        status = β_result.status
        verbose && @info "$(__pad_val(it,4))  $(__pad_val(status,10)) $(__pad_val(β,16)) $(__pad_val(error_lnK,16)) $(repr(K,context = :compact => true))"
        if isnan(β) && status != RRTrivial
            #try to save K? basically damping
            K .= 0.5 * K .+ 0.5 * y ./ x
            β_result = rachfordrice(RR, β; K_tol, verbose)
            β = β_result.V
            status = β_result.status
        end

        # Computing error
        # error_lnK = sum((lnK .- lnK_old).^2)
        error_lnK = dnorm(@view(lnK[in_equilibria]),@view(lnK_old[in_equilibria]),1)
    end

    verbose && it > 0 && @info "$it SS iterations done, error(lnK) = $error_lnK"

    if it > 0 && !isnan(β)
        # single composition update with the (possibly projected) β
        x, y = update_rr!(x,y,RR,β_result)
    end

    # Stage 2: Minimization of Gibbs energy
    if error_lnK > K_tol && it == itss && status == RREq && use_opt_solver
        verbose && @info "$error(lnK) > $K_tol, solving via non-linear system"

        if second_order && all(in_equilibria)
            #Newton's method in the mole numbers of both phases. Without successive substitution, it starts from the
            #Rachford-Rice split of the initial K-values (with x0 and y0, the K-values of one update from them).
            it == 0 && update_rr!(x,y,RR,β_result)
            S = sum(z)
            vols = TT[something(volx,NaN),something(voly,NaN)]
            multiphase_newton!(model,p,T,z,[x,y],[(1 - β)*S,β*S],vols,collect(phases);g_abstol = K_tol,verbose)
            vcache[] = (vols[1],vols[2])
        else
            nx = similar(K)
            ny = similar(K)
            ny_var0 = y[in_equilibria] * β
            update_nxy!(nx,ny,ny_var0,z,non_inx,non_iny)
            in_eq = (in_equilibria,non_inx,non_iny)
            caches = (nx,ny,vcache,dlnϕ_cache,in_eq,phases)
            flash_obj = michelsen_optimization_obj(model,p,T,z,caches)
            ub = similar(ny_var0)
            ub .= @view z[in_equilibria]
            lb = similar(ny_var0)
            lb .= 0
            opt_options = OptimizationOptions(f_abstol = 0.0,f_reltol = 0.0,g_reltol = K_tol,g_abstol = 1e-8,maxiter = 100)
            if second_order
                sol = Solvers.optimize(flash_obj, ny_var0, LineSearch(Newton2(ny_var0),Solvers.BoundedLineSearch(lb,ub)),opt_options)
            else
                sol = Solvers.optimize(flash_obj, ny_var0, LineSearch(Solvers.BFGS(),Solvers.BoundedLineSearch(lb,ub,0.75,Static(1.0))),opt_options)
            end
            #= TODO: do something with the values of the optimization procedure
            if abs(sol.info.fx) <= 4*eps(eltype(K))

            elseif sol.info.fx > sol.info.f0 + 4*eps(eltype(K))

            end =#
            ny_var = Solvers.x_sol(sol)
            update_nxy!(nx,ny,ny_var,z,non_inx,non_iny)
            x .= nx ./ sum(nx)
            y .= ny ./ sum(ny)
        end
        K .= y ./ x
        β_result = rachfordrice(RR; verbose, K_tol)
        β = β_result.V
    end
verbose &&
@info "_____________________________________________________________________________________
      Final K values:        $K
      Final vapour fraction: $β

"

    #convergence checks (TODO, seems to fail with activity models)
    status = β_result.status
    final_status = status
    verbose && status != RREq && @info "result is single-phase (does not satisfy Rachford-Rice constraints)."
    vx,vy = vcache[]
    #@show vx,vy
    #maybe azeotrope, do nothing in this case
    if abs(vx - vy) > sqrt(max(abs(vx),abs(vy))) && status != RREq
        verbose && @info "trivial result but different volumes (maybe azeotrope?)"
        final_status = RREq
    elseif status == RRTrivial
        verbose && @info "procedure converged to trivial K-values, checking initial conditions to see if resulting phase is liquid or vapour."
        status0 == RRLiquid && (final_status = RRLiquid)
        status0 == RRVapour && (final_status = RRVapour)
        x .= z
        y .= z
    elseif status == RREq && β <= eps(eltype(β))
        final_status = RRLiquid
    elseif status == RREq && β >= one(β) - eps(eltype(β))
        final_status = RRVapour
    elseif !material_balance_rr_converged((x,y),z,β) #material balance failed
        verbose && @info "material balance failed."
        final_status = RRFailure
    end

    verbose && final_status == RRLiquid && @info "procedure converged to a single liquid phase."
    verbose && final_status == RRVapour && @info "procedure converged to a single vapour phase."

    if final_status != RREq
        _0 = zero(eltype(x))
        _1 = one(eltype(x))
        if final_status == RRLiquid
            β = _0
            x .= z
            vx = volume(model,p,T,z,phase = :liquid, vol0 = vx)
            if status == RRTrivial
                y .= z
                vy = vx
            end
        elseif final_status == RRVapour
            β = _1
            y .= z
            vy = volume(model,p,T,z,phase = :vapour, vol0 = vy)
            if status == RRTrivial
                x .= z
                vx = vy
            end
        elseif final_status == RRFailure
            #TODO: how do we decide a phase here? couldn't find a combination of EoS + conditions that reach this.
            #if !_is_positive(@view(K[in_equilibria]))
            β = _0/_0
            vz = _0/_0
            x .= z
            y .= z
            vx,vy = vz,vz
        end
    end

    #the incipient phase of a single-phase result is not normalized by the RR update: its volume is solved again at
    #the normalized composition
    sx,sy = sum(x),sum(y)
    x ./= sx
    y ./= sy
    if status != RRTrivial
        final_status == RRLiquid && !iszero(vy) && (vy = oftype(vy,volume(model,p,T,y,phase = phasey,vol0 = vy/sy)))
        final_status == RRVapour && !iszero(vx) && (vx = oftype(vx,volume(model,p,T,x,phase = phasex,vol0 = vx/sx)))
    end

    #activity models don't need volume calculations for the flash calculation.
    #but we return volumes, so we calculate those at the end.

    iszero(vx) && model isa PTFlashWrapper && is_liquid(phasex) && (vx = oftype(vx,volume(model,p,T,x,phase = phasex)))
    iszero(vy) && model isa PTFlashWrapper && is_liquid(phasey) && (vy = oftype(vy,volume(model,p,T,y,phase = phasey)))

    if !reduced
        x = index_expansion(x,z_nonzero)
        y = index_expansion(y,z_nonzero)
    end
    tp_flash_lle = is_liquid(phasex) && is_liquid(phasey)
    return x, y, β, (vx,vy), tp_flash_lle
end

export MichelsenTPFlash
