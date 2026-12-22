struct TPDResult{C,B,V,P<:AbstractVector{Symbol},D}
    compositions::C
    tpd::B
    volumes::V
    phases::P
    data::D
end

struct TPDData{R,Z}
    p::R
    T::R
    z_bulk::Z
    phase::Symbol
end

function TPDData(p::R1,T::R2,z::Z,phase::Symbol) where {R1,R2,Z}
    pp,TT = promote(p,T)
    return TPDData(pp,TT,z,phase)
end

function index_expansion(data::TPDData,idx)
    return TPDData(data.p,data.T,index_expansion(data.z_bulk,idx),data.phase)
end

function index_expansion(res::TPDResult,idx)
    new_comps = map(Base.Fix2(index_expansion,idx),res.compositions)
    return TPDResult(new_comps,res.tpd,res.volumes,res.phases,index_expansion(res.data,idx))
end

function Base.show(io::IO,mime::MIME"text/plain",obj::TPDResult)
    comps,tpd,volumes,phases,data = obj.compositions,obj.tpd,obj.volumes,obj.phases,obj.data
    np = length(comps)
    compact_io = IOContext(io, :compact => true)
    print(io,"TPDresult(T = ")
    print(compact_io,data.T)
    print(io,", p = ")
    print(compact_io,data.p)
    print(io,", bulk phase = :")
    print(compact_io,data.phase)
    print(io,") with $np phase")
    if np != 1
        print(compact_io,"s")
    end
    np > 0 && println(compact_io,":")
    if np > 0
        nt = map(comps,tpd,volumes,phases) do xi,tpdi,vi,phasei
            (x = xi,tpd = tpdi,v = vi,phase = phasei)
        end
        Base.print_matrix(compact_io,nt)
    end
end

temperature(state::TPDResult) = state.data.T
pressure(state::TPDResult) = state.data.p

"""
    TPDOptions(;kwargs...)

Method for the stability test [`tpd`](@ref) (tangent plane distance).

The test looks for a trial phase of composition `w` whose Gibbs energy lies below the tangent plane of the Gibbs energy
at the feed composition `z`. A negative reduced tangent plane distance,

```
tpd(w) = Σᵢ wᵢ (ln wᵢ + ln φᵢ(w) - dᵢ),   dᵢ = ln zᵢ + ln φᵢ(z),
```

proves that the feed is unstable: it splits into more phases. Each trial phase starts from an initial composition (see
`strategy`) and is driven to a minimum of `tpd` by successive substitution, then, if that has not decided the trial, by
a second-order method. A test with a finite set of trial phases cannot prove stability: an empty result means that no
trial found a phase with a lower Gibbs energy.

## Keyword arguments
- `strategy = :default`: initial trial phases. `:default` uses all of them: an ideal-gas trial (liquid feeds), trials
  from the Wilson K-values and their inverses, and the pure components. `:pure` uses the ideal-gas trial and the pure
  components, `:wilson` (or `:K_values`) the K-value trials, `:ideal_gas` the ideal-gas trial. Fewer trials are faster
  but more likely to miss a phase.
- `lle = false`: only liquid trial phases, for the liquid-liquid stability of a liquid feed. A vapour feed returns no
  trial phase.
- `break_first = false`: stop at the first trial phase with a negative `tpd`. This decides stability (as
  [`chemical_stability`](@ref) does), but does not find every phase.
- `second_order = true`: minimise trials that successive substitution has not decided with a second-order (Newton)
  method. Faster convergence near critical points, at the cost of the composition derivatives of `ln φ`. Off by
  default for explicit-solvent electrolyte models, whose trial phases must stay electroneutral.
- `tol_trivial = 1e-5`: two compositions `w` and `x` are the same phase if `Σᵢ ln(wᵢ/xᵢ)² < tol_trivial`. A trial that
  ends at the feed (the trivial solution), or at a phase already found, is not returned twice.
- `tol_equil = 1e-10`: successive substitution converges when `ΣᵢWᵢ` (the trial in mole numbers) changes by less than this.
- `ss_iters = 30`: maximum number of evaluations of `ln φ` per trial in the successive substitution.
- `di = nothing`: a tangent plane vector `dᵢ` to use instead of `ln zᵢ + ln φᵢ(z)`, to test against another reference.
- `reduced = false`: `true` keeps the components absent from the feed in the test, instead of removing them first.
- `verbose = false`: print information about every trial.
"""
struct TPDOptions{D} <: ThermodynamicMethod
    strategy::Symbol
    lle::Bool
    break_first::Bool
    second_order::Bool
    tol_trivial::Float64
    tol_equil::Float64
    ss_iters::Int
    di::D
    reduced::Bool
    verbose::Bool
end

function TPDOptions(;strategy = :default,
                    lle = false,
                    break_first = false,
                    second_order = true,
                    tol_trivial = 1e-5,
                    tol_equil = 1e-10,
                    ss_iters = 30,
                    di = nothing,
                    reduced = false,
                    verbose = false)
    strategy in (:default,:pure,:ideal_gas,:wilson,:K_values) || throw(ArgumentError("TPDOptions: unknown strategy $(repr(strategy))"))
    ss_iters < 1 && throw(ArgumentError("TPDOptions: ss_iters must be at least 1"))
    return TPDOptions(strategy,lle,break_first,second_order,tol_trivial,tol_equil,ss_iters,di,reduced,verbose)
end

function index_reduction(method::TPDOptions,idx::AbstractVector)
    di = method.di === nothing ? nothing : method.di[idx]
    return TPDOptions(method.strategy,method.lle,method.break_first,method.second_order,method.tol_trivial,
                      method.tol_equil,method.ss_iters,di,method.reduced,method.verbose)
end

"""
    TPDCache(model,p,T,z,phi_cache = ∂lnϕ_cache(model,p,T,z,Val{false}()))

Work arrays of [`tpd`](@ref) for a model with the components of `z`. One cache serves any number of `tpd` calls with
the same model, pressure and temperature (pass it after the method: `tpd(model,p,T,x,method,cache)`).

Fields:
- `scratch`: work vectors of the size of `z`: the trial composition `w`, `ln φ(w)`, the tangent plane `d`, `ln W` at
  three successive substitution updates, the extrapolated `ln W`, the trial and its `ln φ` before the extrapolation,
  and the best point of the second-order stage (`α` and `ln φ`);
- `phi_cache`: the cache of the `ln φ` evaluations (see `Clapeyron.∂lnϕ_cache`);
- `vcache`: the molar volume of the last evaluated trial, the starting point of the next volume solve;
- `vbest`, `fbest`: molar volume and `tm` of the best point of the second-order stage.
"""
struct TPDCache{TT,V<:AbstractVector{TT},C}
    scratch::Vector{V}
    phi_cache::C
    vcache::Base.RefValue{TT}
    vbest::Base.RefValue{TT}
    fbest::Base.RefValue{TT}
end

function TPDCache(model,p,T,z,phi_cache = ∂lnϕ_cache(model,p,T,z,Val{false}()))
    TT = Base.promote_eltype(model,p,T,z)
    scratch = [similar(z,TT) for _ in 1:11]
    nan = zero(TT)/zero(TT)
    return TPDCache(scratch,phi_cache,Ref(nan),Ref(nan),Ref(nan))
end

function tpd_obj!(G,H,model,p,T,α,di,phase,cache)
    second_order = !isnothing(H)
    W,dtpd = cache.scratch[1],cache.scratch[2]
    vcache,Hϕ = cache.vcache,cache.phi_cache
    W .= α .* α .* 0.25
    ∑W = sum(W)
    nc = length(di)
    volw0 = ∑W*vcache[]
    if !second_order
        lnϕw, volw = modified_lnϕ(model, p, T, W, Hϕ; phase=phase, vol0=volw0)
    else
        lnϕw, ∂lnϕ∂nw, volw = modified_∂lnϕ∂n(model, p, T, W, Hϕ; phase=phase, vol0=volw0)
        dtpd .= log.(W) .+ lnϕw .- di
        #=
        from thermopack:
        We see that ln Wi + lnφ(W) − di will be zero at the solution of the tangent plane minimisation.
        It can therefore be removed from the second derivative, without affecting the convergence properties.
        =#
        for i in 1:nc
            sqrt_Wi = 0.5*α[i]
            for j in 1:nc
                sqrt_Wj = 0.5*α[j]
                H[i,j] = sqrt_Wi*sqrt_Wj*∂lnϕ∂nw[i,j] #+ 0.5*dtpd[i]
            end
            #H[i,i] += δij
            H[i,i] += 1
        end
    end
    vcache[] = volw/∑W
    
    if !isnothing(G)
        G .= dtpd .*  α .* 0.5
    end
    
    #fx = 1.0 + @sum(W[i]*(log(W[i]) + lnϕw[i] - di[i] - 1.0))
    fx = one(eltype(dtpd))
    for i in 1:nc
        Wi = W[i]
        if Wi > 0
            fx += W[i]*(dtpd[i] - 1.0)
        end
    end
    dtpd .= lnϕw #for later
    return fx
end

function tpd_obj(model, p, T, di, phase, cache)
    function f(α)
        return tpd_obj!(nothing,nothing,model,p,T,α,di,phase,cache)
    end

    function g(∇f, α)
        tpd_obj!(∇f,nothing,model,p,T,α,di,phase,cache)
        return ∇f
    end

    function fg(∇f, α)
        fx = tpd_obj!(∇f,nothing,model,p,T,α,di,phase,cache)
        return fx,∇f
    end
    function h(∇²f, α)
        tpd_obj!(nothing,∇²f,model,p,T,α,di,phase,cache)
        return ∇²f
    end
    function fgh(∇f, ∇²f, α)
        fx = tpd_obj!(∇f,∇²f,model,p,T,α,di,phase,cache)
        return fx, ∇f, ∇²f
    end

    obj = NLSolvers.ScalarObjective(f=f,g=g,fg=fg,fgh=fgh,h=h)
    optprob = OptimizationProblem(obj = obj, inplace = true)
    return optprob
end

function _tpd_sum!(cache,model,p,T,w,di,v)
    lnϕw,_ = tpd_lnϕ_and_v!(cache,model,p,T,w,nothing,false,:unknown,v)
    tpd = @sum(w[i]*(lnϕw[i] + log(w[i]) - di[i])) - sum(w) + 1
    return tpd
end

function tpd_lnϕ_and_v!(cache,model,p,T,w,vol0,liquid_overpressure = false,phase = :liquid,_vol = nothing)
    if _vol === nothing
        vol = volume(model,p,T,w;phase,vol0)
    else
        vol = _vol*one(Base.promote_eltype(model,p,T,w))
    end

    fxy,v = lnϕ!(cache,model,p,T,w;vol)
    overpressure = false
    if isnan(v) && liquid_overpressure && is_liquid(phase)
        overpressure = true
        #michelsen recomendation: when doing tpd, sometimes, the liquid cannot be created at the
        #specified conditions. try elevating the pressure at the first iter.
        fxy,v = lnϕ!(cache,model,1.2p,T,w,phase = phase)
    end
    return fxy,v,overpressure
end

"""
    w,tpd,vw = tpd_solver(model,p,T,z,w0,dz,cache,method,phasew)

Given `p`,`T`,`z`,`w0` and `dz = logϕ(z) .+ log(z)`, tries to perform a tangent-phase stability criterion with the given an initial input composition.
Returns a Tuple, containing:
 - molar composition at minimum tangent plane distance
 - Tangent plane distance at minimum
 - Vapour molar volume at minimum tangent plane distance `[m³·mol⁻¹]`
"""
function tpd_solver(model,p,T,z,w0,dz,cache,method,phasew)
    w,dzz,vcache = cache.scratch[1],cache.scratch[3],cache.vcache
    dzz .= dz

    if any(isnan,dzz)
        _0 = zero(eltype(dzz))
        nan = _0/_0
        return w,nan,nan
    end
    #do initial sucessive substitutions
    w,tpd,vw,status = tpd_ss!(model,p,T,z,w0,cache,phasew,method.tol_equil,method.tol_trivial,method.ss_iters)
    stable,trivial,converged = status

    #early return, failed iteration
    !isfinite(tpd) && return w,tpd,vw

    #early return, SS converged
    converged && (return w,tpd,vw)

    #early return, did not converge, but reached tpd < 0
    !converged && method.break_first && tpd < 0 && !trivial && (return w,tpd,vw)

    #did not converge, but the phase is not trivial nor stable
    if !converged && !stable && !trivial && method.second_order
        vcache[] = vw
        w,tpd,vw = tpd_optimization(model,p,T,z,w,dzz,cache,phasew)
    end

    return w,tpd,vw
end

function tpd_optimization(model,p,T,z,w0,dzz,cache,phasew = :liquid)
    w,lnϕw_cache,vcache = cache.scratch[1],cache.scratch[2],cache.vcache
    α0 = 2 .* sqrt.(w0)
    prob = tpd_obj(model, p, T, dzz, phasew, cache)
    lb,ub = similar(α0),similar(α0)
    lb .= 0
    ub .= Inf
    opt_options = OptimizationOptions(f_abstol = 1e-12,f_reltol = 1e-10,maxiter = 100)
    res = Solvers.optimize(prob, α0, LineSearch(Newton2(α0),Solvers.BoundedLineSearch(lb,ub)), opt_options)
    α = Solvers.x_sol(res)
    tpd_obj!(nothing,nothing,model,p,T,α,dzz,phasew,cache)  # refresh lnϕ (x2) and vcache at x_sol
    w .= α .* α .* 0.25
    S = sum(w)
    w ./= S
    vw = vcache[]/S

    tpd = zero(eltype(w))
    for i in eachindex(w)
        w[i] > 0 && (tpd += w[i]*(log(w[i]) + lnϕw_cache[i] - dzz[i]))
    end
    return w,tpd,vw
end

#TPD pure solver.
function tpd_ss!(model,p,T,z,w0,cache,phase,tol_equil,tol_trivial,maxiter)

    TT = Base.promote_eltype(model,p,T,z,w0)
    #is this a trivial solution?
    trivial = false
    stable = true
    converged = false
    iter = 0
    done = false
    liquid_overpressure = false
    w,di,Hϕ = cache.scratch[1],cache.scratch[3],cache.phi_cache
    w .= w0
    w ./= sum(w0)
    tpd,S,S_norm,v = TT(Inf),TT(Inf),TT(Inf),TT(NaN)
    K_norm = TT(NaN)
    while !done
        iter += 1
        lnϕw,v,liquid_overpressure = tpd_lnϕ_and_v!(Hϕ,model,p,T,w,v,liquid_overpressure,phase)
        S_old = S
        #simple loop, overloaded for electrolyte models
        #=
        S = 0.0
        for i in eachindex(w)
            wi = exp(d[i]-lnϕw[i])
            w[i] = wi
            S += wi
        end
        =#
        S,tpd,K_norm = __tpd_ss_update!(w,model,di,z,lnϕw,phase)

        S_norm = abs(S_old - S)
        # Two convergence criteria:
        # - Approaching trivial solution (K-values are all 1)
        # - Equilibrium for a small amount of the "other" phase,
        #   the single-phase conditions are not stable.
        trivial = K_norm < tol_trivial #|| !isfinite(R_norm)
        converged = S_norm < tol_equil #|| tpd < 0

        # Termination of loop
        ok = trivial || converged
        done = ok || iter == maxiter
        done = done && iter > 1

        if !isfinite(K_norm)
            done = true
            trivial = true
        end
    end
    #@show S,iter,S_norm
    if isfinite(S)
        stable = trivial || S <= 1 + tol_trivial
    else
        stable = true
    end
    return (w,tpd,v,(stable,trivial,converged))
end

function __tpd_ss_update!(w,model,d,z,lnϕw,phasew)
    S = zero(eltype(w))
    tpd = zero(S)
    for i in eachindex(w)
        Wi = exp(d[i]-lnϕw[i])
        w[i] = Wi
        S += Wi
    end
    w ./= S
    zz = sum(z)
    K_norm = zero(S)
    for i in eachindex(w)
        wi = w[i]
        if wi > 0
            K_norm += log(zz*wi/z[i])^2
            tpd += wi*(log(wi) + lnϕw[i] - d[i])
        end
    end
    return S,tpd,K_norm
end

"""
    tpd(model,p,T,z;kwargs...)
    tpd(model,p,T,z,method::TPDOptions)

Calculates the Tangent plane distance function (`tpd`). It returns:

- a vector with trial phase compositions where `tpd < 0`
- a vector with the `tpd` values
- a vector with symbols indicating the phase of the input composition
- a vector with symbols indicating the phase of the trial composition

It iterates over each two-phase combination, starting from pure trial compositions, it does succesive substitution, then Gibbs optimization.

If the vectors are empty, then the procedure couldn't find a negative `tpd`. That is an indication that the phase is (almost) surely stable.

The keyword arguments are those of [`TPDOptions`](@ref).

"""
function tpd(model,p,T,n,cache::Union{Nothing,TPDCache} = nothing;kwargs...)
    method = init_preferred_method(tpd,model,kwargs)
    return tpd(model,p,T,n,method,cache)
end

function tpd(model,p,T,n,method::TPDOptions,cache::Union{Nothing,TPDCache} = nothing)
    result = tpd2(model,p,T,n,method,cache)
    values,comps,phase_w = result.tpd,result.compositions,result.phases
    phase_z = fill(result.data.phase,length(values))
    return comps, values, phase_z, phase_w
end

function init_preferred_method(method::typeof(tpd),model::EoSModel,kwargs)
    return TPDOptions(;kwargs...)
end

function tpd2(model,p,T,n,cache::Union{Nothing,TPDCache} = nothing;kwargs...)
    method = init_preferred_method(tpd,model,kwargs)
    return tpd2(model,p,T,n,method,cache)
end

function tpd2(model,_p,_T,_n,method::TPDOptions,cache::Union{Nothing,TPDCache} = nothing)
    T,n = ustrip(_T,temperature),uzstrip(model,_n)
    p = ustrip(_p,pressure)
    z = n ./ sum(n)
    check_arraysize(model,z)
    n_cache = cache === nothing ? 0 : length(first(cache.scratch))
    reduced = method.reduced

    if !reduced && (n_cache != length(model))
        model_reduced,idx_reduced = index_reduction(model,n)
    else
        model_reduced,idx_reduced = model,trues(length(model)) #a BitVector, as from index_reduction
    end

    if n_cache > 0 && n_cache != length(model_reduced)
        check_arraysize(model_reduced,n_cache)
    end

    zr = z[idx_reduced]
    eq = method.lle ? :lle : :vle
    _cache = cache === nothing ? TPDCache(model_reduced,p,T,zr) : cache
    model_reduced_cached = __tpflash_cache_model(model_reduced,p,T,z,eq)
    result = _tpd(model_reduced_cached,p,T,zr,_cache,index_reduction(method,idx_reduced))

    if reduced && !isempty(result.tpd)
        expanded_result = index_expansion(result,idx_reduced)
        return expanded_result
    end

    return result
end

function _tpd(model,p,T,z,cache,method)
    #step 0: initialize values
    lle,break_first,tol_trivial,verbose = method.lle,method.break_first,method.tol_trivial,method.verbose
    strategy,di = method.strategy,method.di

    cond = (model,p,T,z)

    dz,phasez,v = tpd_input_composition(model,p,T,z,lle,cache)
    if di !== nothing #the given tangent plane replaces d(z); the phase of z still sets the trial plan
        dz = collect(Base.promote_eltype(dz,di),di)
    end

    TT = Base.promote_eltype(model,p,T,z,dz)
    K = similar(z,TT)
    K .= 0
    w_test = similar(K)
    isliquidz = is_liquid(phasez)
    values = zeros(TT,0)
    volumes = zeros(TT,0)
    comps = fill(dz,0)
    tpd_data = TPDData(p,T,z ./ sum(z),phasez)
    phase_w = Symbol[]
    result = TPDResult(comps,values,volumes,phase_w,tpd_data)
    isnan(v) && return result

    #we asked for lle, but the input phase itself is a vapour.
    lle && !isliquidz && return result
    lle_yet = lle & isliquidz #if we have a vapour phase, dont calculate additional ones.

    #plan what strategies we are gonna use:
    id_test = strategy == :default || strategy == :ideal_gas || strategy == :pure
    K_test = strategy == :default || strategy == :wilson || strategy == :K_values
    K_test = K_test && !lle_yet
    pure_test = strategy == :default || strategy == :pure

    #create a list of what test composition strategies we use
    tpd_strategies = tpd_plan(model,z,isliquidz,lle,id_test,K_test,pure_test)
    verbose && @info "bulk composition d(z) vector: $dz"
    for strategy in tpd_strategies
        w,phasew,skip = tpd_test_composition!(strategy,cond,w_test,K,dz,verbose)
        skip && continue
        lle_yet && is_vapour(phasew) && continue
        proposed = tpd_solver(model,p,T,z,w,dz,cache,method,phasew)
        added,status_code = add_to_tpd!(result,cond,proposed,phasez,phasew,tol_trivial)
        verbose && @info """
        $(tpd_print_strategy(strategy))
              Test composition:    $w_test
              Final composition:   $(proposed[1])
              Final tpd:           $(proposed[2])
              status code:         $(status_code)
        """
        added && break_first && return result
        is_vapour(phasew) && (lle_yet = lle_yet | any(is_vapour,phase_w))
    end

    if length(result.tpd) > 1 && !issorted(result.tpd)
        sort_idx = sortperm(result.tpd)
        result.compositions .= result.compositions[sort_idx]
        result.tpd .= result.tpd[sort_idx]
        result.volumes .= result.volumes[sort_idx]
        result.phases .= result.phases[sort_idx]
    end
    return result
end

function tpd_plan(model,z,is_liquidz,lle,id_test,K_test,pure_test)
    plan = Tuple{Symbol,Symbol,NTuple{3,Int}}[]

    if is_liquidz && id_test && !lle
        push!(plan,(:ideal_gas,:vapour,(0,0,0)))
    end

    if K_test
        if is_liquidz
            lle || push!(plan,(:K,:vapour,(1,0,0)))
            push!(plan,(:K,:liquid,(1,0,0)))
            push!(plan,(:K,:liquid,(-1,0,0)))
            lle || push!(plan,(:K,:vapour,(-1,0,0)))
        else
            push!(plan,(:K,:liquid,(1,0,0)))
            push!(plan,(:K,:liquid,(-1,0,0)))
        end
    end
    if pure_test
        ids = sortperm(z)
        if is_liquidz
            for i in 1:length(z)
                push!(plan,(:pure,:liquid,(ids[i],0,0)))
            end
            for i in 1:length(z)
                lle || push!(plan,(:pure,:vapour,(ids[i],0,0)))
            end
        else
            for i in 1:length(z)
                push!(plan,(:pure,:liquid,(ids[i],0,0)))
            end
        end
    end

    return plan
end

tpd_test_composition!(strategy,conds,w_test) = tpd_test_composition!(strategy,conds,w_test,w_test,w_test,false)

function tpd_test_composition!(strategy,conds,w_test,K,dz,verbose)
    plan,phase,ixx = strategy
    ix,_,_ = ixx
    model,p,T,z = conds
    skip = false
    skip_k = all(==(-1),K)

    is_k_plan = (plan == :K || plan == :invK)
    if skip_k && is_k_plan
        skip = true
    end

    if plan == :ideal_gas
        w_test .= exp.(dz)
        w_test ./= sum(w_test)
    elseif plan == :pure
        z_pure!(w_test,ix)
    elseif plan == :pereira
        z_pereira!(w_test,z,ixx)
    elseif is_k_plan && !skip_k
        if all(iszero,K)
            K .= tp_flash_K0(model,p,T,z)
        end

        all(>(0),K) && verbose && @info "trying K-values:      $K"
        Kmin,Kmax = extrema(K)

        if Kmin > 1.0 || Kmax < 1.0
            verbose && @info "K-values unable to generate phase-split, skipping K-value tests."
            K .= -1
            skip = true
        end

        if !skip
            if ix == -1
                K .= 1 ./ K
            elseif ix != 1
                K .= K .^ ix
            end
            RachfordRice.vapour_compositions!(w_test,K,z,false)
            w_test ./= sum(w_test)

            if ix == -1
                K .= 1 ./ K
            elseif ix != 1
                K .= K .^ -ix
            end
        end
    end
    return w_test,phase,skip
end

function tpd_print_strategy(strategy)
    plan,phase,ixx = strategy
    ix,_,_ = ixx
    if plan == :ideal_gas
        res = "Strategy: ideal gas, test phase: $phase"
    elseif plan == :K
        if ix == 1
            res = "Strategy: K-values, test phase: $phase"
        elseif ix == -1
            res = "Strategy: inverse K-values, test phase: $phase"
        else
            res = "Strategy: (K-values)^$(ix), test phase: $phase"
        end

    elseif plan == :pure
        res = "Strategy: pure initial point, test phase: $phase"
    elseif plan == :pereira
        res = "Strategy: Pereira composition generator"
    else
        res = ""
    end
    return res
end

function tpd_input_composition(model,p,T,z,lle,cache = TPDCache(model,p,T,z))
    vl = volume(model,p,T,z,phase = :liquid)
    vv = volume(model,p,T,z,phase = :vapour)

    if lle
        v = vl
        if vl ≈ vv
            isliquidz = is_liquid(VT_identify_phase(model,v,T,z))
        else
            isliquidz = true
            phasez = :liquid
        end
    else
        idx,v,_ = volume_label((model,model),p,T,z,(vl,vv))
        if vl ≈ vv
            isliquidz = is_liquid(VT_identify_phase(model,v,T,z))
        elseif idx == 1 #v = vl
            isliquidz = true
        elseif idx == 2 #v = vv
            isliquidz = false
        else
            # this should not be reachable. the only case is when v = NaN, in that case
            #we catch that later.
            isliquidz = false
        end
    end

    phasez = isliquidz ? :liquid : :vapour
    dz,_ = tpd_lnϕ_and_v!(cache.phi_cache,model,p,T,z,nothing,false,:unknown,v)
    logn = log(sum(z))
    dz .+= log.(z)
    dz .-= logn
    return copy(dz),phasez,v
end

function z_pure!(K,i)
    K .= 0
    K[i] = 1
    K
end

#=
generator for candidate fractions, given an initial composition, method by Pereira et al. (2010).
it generates 2*(nc - 1) candidate compositions for a given initial point.
there are nc-1 upper candidates (where the ith component is amplified) 
and nc-1 lower candidates (where the ith component is diminished)
=#
function z_pereira!(w,z,t::NTuple{3,Int})
    i,k,_ = t
    amplify_ith_component = k > 0
    return z_pereira!(w,z,i,amplify_ith_component)
end

function z_pereira!(w,z,i,amplify_ith_component)
	n = length(z)
    @assert n != i
	lb = eps(eltype(w))*1e2
	ub = 1.0 - lb
    zi = z[i]
    #zi = (z[i] + 1*amplify_ith_component)/2
    zj = (2 - zi - 1*amplify_ith_component)/(2*n - 2)
    zii = (zi + 1*amplify_ith_component)/2
    w .= zj
    w[i] = zii
    w[end] = 1 - zii - (n - 2)*zj
    w .= clamp.(w,lb,ub)
    sumw = sum(w)
    w ./= sumw
    return w
end

function z_norm(z,w)
    nz = sum(z)
    nw = sum(w)
    z_norm = zero(Base.promote_eltype(z,w))
    for i in eachindex(z)
        if !iszero(w[i]) && !iszero(z[i]) 
            z_norm += log(w[i]*nz/(z[i]*nw))^2
        end
    end
    return z_norm
end

function cosine_norm(z,w)
    znorm = sqrt(dot(z,z))
    wnorm = sqrt(dot(w,w))
    zwnorm = dot(z,w)
    return zwnorm/(wnorm*znorm)
end

function add_to_tpd!(result,cond,proposed,phasez,phasew,tol_trivial = 1e-5)
    w,tpd,v = proposed
    comps,values,volumes,phase_w = result.compositions,result.tpd,result.volumes,result.phases
    model,p,T,z = cond
    isnan(tpd) && return false,:nan_tpd
    any(isnan,w) && return false,:nan_w
    tpd >= 0 && return false,:positive_tpd
    maximum(w) < 0 && return false,:negative_w
    z_norm(z,w) < tol_trivial && return false,:trivial_w
    min_tpd = minimum(values,init = Inf*one(eltype(values))) |> abs
    for i in eachindex(comps)
        dz = z_norm(comps[i],w)
        dz < tol_trivial && return false,:similar_to_existing_tpd
        abs(tpd - values[i]) < min_tpd*tol_trivial && return false,:similar_to_existing_tpd
    end
    #suggested volume seems to be vapour, but a liquid phase was required.
    if v > 0.5*volume(BasicIdeal(),p,T,w) && is_liquid(phasew) && has_a_res(model)
        phase_calc = VT_identify_phase(model,v,T,w)
        !is_liquid(phase_calc) && return false,:wrong_phase
    end

    push!(values,tpd)
    push!(comps,deepcopy(w))
    push!(phase_w,phasew)
    push!(volumes,volume(model,p,T,w,phase = phasew))
    return true,:success

end #with those checks, we can be sure that the new tpd is a different composition.

function __z_test(z)
    nc = length(z)
    z_test = fill(1e-3*one(eltype(z)),(Int64(nc*(1+(nc-1)/2)),nc))
    for i in 1:nc
        z_test[i,i] = 1.
    end
    k = nc+1
    for i in 1:nc-1
        for j in i+1:nc
            z_test[k,i] = 0.5
            z_test[k,j] = 0.5
            k += 1
        end
    end
    z_test = z_test .* z'
    z_test = z_test ./ sum(z_test;dims=2)
end

function suggest_K!(K,model,p,T,z,cache = nothing,pure = split_pure_model(model))
    lnϕz,_ = modified_lnϕ(model,p,T,z,cache)
    log∑z = log(sum(z))
    z1 = SA[1.0]
    for i in eachindex(z)
        di = lnϕz[i] + log(z[i]) - log∑z
        lnϕv,vv = ∑zlogϕ(pure[i],p,T,z1,phase = :vapour)
        lnϕl,vl = ∑zlogϕ(pure[i],p,T,z1,phase = :liquid)
        tpd_v = lnϕv - di
        tpd_l = lnϕl - di
        if vl ≈ vv
            if is_liquid(VT_identify_phase(pure[i],vv,T,z1)) || isnan(vv)
                ps,_,_ = saturation_pressure(pure[i],T,crit_retry = false)
                if isnan(ps)
                    tpd_l = Inf*abs(tpd_l)
                end
                tpd_v = Inf*abs(tpd_v)
            elseif is_vapour(VT_identify_phase(pure[i],vl,T,z1)) || isnan(vl)
                tpd_l = Inf*abs(tpd_l)
            end
        end
        if tpd_l < 0 && tpd_v < 0
            K[i] = exp(lnϕl[1])/exp(lnϕv[1])
        elseif tpd_l < 0 && tpd_v >= 0
            K[i] = exp(lnϕl[1])/exp(lnϕz[i])
        elseif tpd_l >= 0 && tpd_v < 0
            K[i] = exp(lnϕz[i])/exp(lnϕv[1])
        else #=tpd_l >= 0 && tpd_v >= 0=#
            #if tpd_l > tpd_v
                #K[i] = exp(lnϕv[1])
            #else
                #K[i] = exp(lnϕl[1])
            #end
            sat_x = extended_saturation_pressure(pure[i],T)
            K[i] = first(sat_x)/p
        end
    end
    return K
end

function K0_lle_init(model::EoSModel, p, T, z, cache = TPDCache(model,p,T,z); reduced = true)
    tpd_result = tpd2(model,p,T,z,cache,lle = true, strategy = :pure, break_first = true, reduced = reduced)
    comps = tpd_result.compositions

    if length(comps) == 1
        w = comps[1]    
        β = one(eltype(w))
        for i in eachindex(z)
            if !iszero(z[i])
                β = min(β,z[i]/w[i])
            end
        end   
        β = 0.5β
        w2 = (z .- β .*w)/(1 .- β)
        w2 ./= sum(w2)
        w .+= eps()
        w2 .+= eps()
        K = w ./ w2
    else
        K = ones(eltype(eltype(comps)),length(z))
    end
    return K
end

"""


"""
function double_tangency_points(model,p,T,z)
    idx = Vector{Int}[]
    n = length(model)
    for i in 1:n
        for j in i+1:n
            push!(idx,[i,j])
        end
    end
    binaries =  split_model(model,idx)
    F = Base.promote_eltype(model,p,T,z)
    comps = Vector{F}[]
    ijpairs = Tuple{Int,Int}[]
    cache = TPDCache(binaries[1],p,T,[0.5,0.5])
    zij = zeros(F,2)
    phasez = Symbol[]
    phasew = Symbol[]
    for (ij,modelij) in pairs(binaries)
        ij_pair = idx[ij]
        ijt = (ij_pair[1],ij_pair[2])
        ij1,ij2 = ijt
        zij[1] = z[ij1]
        zij[2] = z[ij2]
        zij ./= sum(zij)

        compsij,_,phasezij,phasewij = tpd(modelij,p,T,zij,cache,strategy = :pure,break_first = true)
        if !isempty(compsij)
            append!(comps,compsij)
            for i in 1:length(compsij)
                push!(phasez,phasezij[1])
                push!(phasew,phasewij[1])
                push!(ijpairs,ijt)
            end
        end
    end
    return comps,ijpairs,phasez,phasew
end

export tpd, TPDOptions
