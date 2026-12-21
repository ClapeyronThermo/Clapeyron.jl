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

function tpd_cache(model,p,T,z,k0 = z)
    TT = Base.promote_eltype(model,p,T,z,k0)
    x1,x2,x3,x4 = similar(z,TT),similar(z,TT),similar(z,TT),similar(z,TT)
    vcache = Base.RefValue{TT}(NaN)
    Hϕ = ∂lnϕ_cache(model, p, T, z, Val{false}())
    return x1,x2,x3,x4,vcache,Hϕ
end

function tpd_obj!(G,H,model,p,T,α,di,phase,cache)
    second_order = !isnothing(H)
    W,dtpd,_,_,vcache,Hϕ = cache
    W .= α .* α .* 0.25
    ∑W = sum(W)
    nc = length(di)
    volw0 = ∑W*vcache[]
    if !second_order
        lnϕw, volw = modified_lnϕ(model, p, T, W, Hϕ; phase=phase, vol0=volw0)
    else
        lnϕw, ∂lnϕ∂nw, volw = modified_∂lnϕ∂n(model, p, T, W, Hϕ; phase=phase, vol0=volw0)
        #=
        from thermopack:
        ln Wi + lnφ(W) − di is zero at the solution of the tangent plane minimisation, so its diagonal term can be left
        out of the second derivative at the solution. This function leaves it out (the `0.5*dtpd[i]` term below); the
        optimiser (`tpd_optimization`) adds it back, because away from the solution the full Hessian is needed.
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
    dtpd .= log.(W) .+ lnϕw .- di #in all branches: f and G must come from the current point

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

function tpd_obj(model, p, T, di, phase, cache = tpd_cache(model,p,T,di), break_first = false)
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

#=
ln φ(w) and the molar volume v of a tpd trial at p; `_vol` skips the volume solve.
Michelsen (1982a, pp. 11-12): a liquid trial rich in light or supercritical components may have no liquid-like root at p.
With `first_iter = true` and a liquid `phase`, when the root at p is not liquid-like (VT_identify_phase != :liquid, or
no root), ln φ and v are evaluated at the first of 1.2p, 2p, 5p that has a liquid-like root, and `overpressure = true` is
returned. If none has one, the result at p is returned with `overpressure = false`. The caller uses an elevated-pressure
ln φ for its first SS update only.
=#
function tpd_lnϕ_and_v!(cache,model,p,T,w,vol0,first_iter = false,phase = :liquid,_vol = nothing)
    if _vol === nothing
        vol = volume_with_cache(model,p,T,w,cache;phase,vol0)
    else
        vol = _vol*one(Base.promote_eltype(model,p,T,w))
    end
    if first_iter && is_liquid(phase) && !tpd_liquid_like(model,vol,T,w)
        for k in (1.2,2.0,5.0)
            pk = k*p
            volk = volume_with_cache(model,pk,T,w,cache;phase)
            if tpd_liquid_like(model,volk,T,w)
                fxy,v = lnϕ!(cache,model,pk,T,w;vol = volk)
                return fxy,v,true
            end
        end
    end
    fxy,v = lnϕ!(cache,model,p,T,w;vol)
    return fxy,v,false
end

tpd_liquid_like(model,v,T,w) = !isnan(v) && VT_identify_phase(model,v,T,w) == :liquid

#=
A tm or tpd above -TPD_TM_FLOOR is rounding noise, not a proof of instability. At the trivial solution (SS from W = z
in the feed phase) the rounding reaches 4e-13 on the cubic test states (a six-component SRK mixture at 200 K); genuine near-critical minima are
far below (a three-component PR mixture at 370 K, 10 MPa: -4.6e-7).
=#
const TPD_TM_FLOOR = 1e-10

#reduced tpd Σᵢ wᵢ (ln wᵢ + ln φᵢ(w) - dᵢ) at a normalised w; components absent from w do not contribute
function tpd_value(w,lnϕw,d)
    tpd = zero(Base.promote_eltype(w,lnϕw,d))
    for i in eachindex(w)
        w[i] > 0 && (tpd += w[i]*(log(w[i]) + lnϕw[i] - d[i]))
    end
    return tpd
end

#reduced tpd and molar volume at a normalised w, with ln φ(w) of the `phase` root (volume solve started from vol0)
function tpd_value!(cache,model,p,T,w,d,vol0,phase)
    lnϕw,v,_ = tpd_lnϕ_and_v!(last(cache),model,p,T,w,vol0,false,phase)
    return tpd_value(w,lnϕw,d),v
end

"""
    w,tpd,vw = tpd_solver(model,p,T,z,w0,dz = nothing,cache = tpd_cache(model,p,T,z,w0);
                phasew = :unknown,
                break_first = false,
                tol_trivial = 1e-5,
                tol_equil = 1e-10,
                it_ss = 30,
                lle = false)

Given `p`,`T`,`z`,`w0` and `dz = logϕ(z) .+ log(z)`, tries to perform a tangent-phase stability criterion with the given an initial input composition.
Returns a Tuple, containing:
 - the trial composition `w` reached (normalised)
 - the reduced tangent plane distance at `w`, `Σwᵢ(ln wᵢ + ln φᵢ(w) - dᵢ)`, with `ln φ(w)` of the `phasew` root
 - the molar volume of that root `[m³·mol⁻¹]`
A trial that ends at the trivial solution returns its last successive-substitution values instead (`tpd` discards it).
With `break_first = true`, a trial that has not converged after `it_ss` iterations but has `tpd < -1e-10`
(`-TPD_TM_FLOOR`) at `w` is returned without the second-order stage.
`converged_ss` (internal): a `Ref{Bool}`, set to `true` when the returned point is one where the successive
substitution converged (not trivial, no second-order stage).
`ss_work` (internal): the work vectors of the successive substitution (`tpd_ss_work`), or `nothing` to allocate them.
"""
function tpd_solver(model,p,T,z,w0,
    dz = nothing,
    cache = tpd_cache(model,p,T,z,w0);
    phasew = :unknown,
    break_first = false,
    tol_trivial = 1e-5,
    tol_equil = 1e-10,
    it_ss = 30,lle = false,
    converged_ss = nothing,
    ss_work = nothing)

    converged_ss === nothing || (converged_ss[] = false)
    w,_,_,dzz,vcache,_ = cache

    if dz === nothing
        dz_temp,_,_ = tpd_input_composition(model,p,T,z,lle,cache)
        dzz .= dz_temp
    else
        dzz .= dz
    end

    if any(isnan,dzz)
        _0 = zero(eltype(dzz))
        nan = _0/_0
        return w,nan,nan
    end
    phase = phasew
    #do initial sucessive substitutions
    maxiter = it_ss
    w,tpd,vw,status = tpd_ss!(model,p,T,z,w0,cache;tol_trivial,tol_equil,maxiter,phase,work = ss_work)
    stable,trivial,converged = status

    #early return, failed iteration
    !isfinite(tpd) && return w,tpd,vw

    #early return, trivial solution
    trivial && return w,tpd,vw

    #undecided trial (neither converged nor trivial; an unconverged trial is never `stable`): second-order stage.
    #ES electrolytes have no second-order stage.
    second_order = !converged && !(model isa ESElectrolyteModel)

    #SS leaves w one update ahead of its last ln φ, with tpd = -ln ΣW: the returned tpd and volume are evaluated at w.
    #With break_first, an undecided trial that has tpd < 0 at w returns early.
    if !second_order || break_first
        tpd_w,vw_w = tpd_value!(cache,model,p,T,w,dzz,vw,phasew)
        if !second_order || tpd_w < -TPD_TM_FLOOR
            converged_ss === nothing || (converged_ss[] = converged)
            return w,tpd_w,vw_w
        end
    end

    vcache[] = vw
    return tpd_optimization(model,p,T,z,w,dzz,cache,phasew)
end

function tpd_ss!(model,p,T,z,w0,cache = tpd_cache(model,p,T,z,K0);phase = :liquid,tol_equil = 1e-10, tol_trivial = 1e-5, maxiter = 30,
                 work = nothing)
    _tpd_ss!(model,p,T,z,w0,phase,cache,tol_equil,tol_trivial,maxiter,work === nothing ? tpd_ss_work(model,cache) : work)
end

#=
Work vectors of _tpd_ss!, like the first slot of `cache` (w): ln W of the 3rd, 4th and 5th plain SS iterates and of the
accelerated point, the plain iterate and its ln φ. Every trial writes them before reading them, so one set serves all
the trials of a stability test (_tpd). Electrolyte models, whose updates are constrained, do not accelerate: no vectors.
=#
function tpd_ss_work(model,cache)
    w = first(cache)
    model isa ElectrolyteModel && return (w,w,w,w,w,w)
    return (similar(w),similar(w),similar(w),similar(w),similar(w),similar(w))
end

#=
Second-order stage: minimises tm(W) in α = 2√W (W = α²/4, α unconstrained) with a trust-region Newton method
(Michelsen (1982a); Michelsen & Mollerup (2007), ch. 9, restricted step):
- only tm-decreasing steps are accepted (trust-region ratio test, eigen-based sub-problem: indefinite H is fine);
- converged when either Σ(Δα)² < 1e-10 on an accepted step (Michelsen (1982a), eq. 30) or ‖∇tm(α)‖∞ ≤ 1e-8;
- the lowest-tm point evaluated is returned, so the result never ends above its start.
=#
function tpd_optimization(model,p,T,z,w0,di,cache = tpd_cache(model,p,T,z,K0),phasew = :liquid)
    w,lnϕw,_,_,vcache,_ = cache
    α0 = 2 .* sqrt.(w0)
    obj = tpd_obj(model, p, T, di, phasew, cache).objective
    αbest,lnϕbest = copy(α0),copy(lnϕw)
    fbest = Ref(oftype(zero(Base.promote_eltype(α0,lnϕw)),Inf))
    vbest = Ref(vcache[])
    function fgh(∇f, ∇²f, α)
        fx,_,_ = obj.fgh(∇f, ∇²f, α)
        #tpd_obj! leaves out δij*(ln Wi + lnϕi - di)/2, zero only at the solution. With it, the trust-region
        #model is the Newton model of tm(α) everywhere, not only near the solution.
        for i in eachindex(α)
            Wi = 0.25*α[i]*α[i]
            Wi > 0 && (∇²f[i,i] += 0.5*(log(Wi) + lnϕw[i] - di[i]))
        end
        ok = isfinite(fx) && all(isfinite,∇f) && all(isfinite,∇²f)
        if ok && fx < fbest[]
            fbest[] = fx
            αbest .= α
            lnϕbest .= lnϕw #tpd_obj! leaves lnϕ(W) in cache slot 2
            vbest[] = vcache[]
        end
        #a point without finite derivatives is never accepted
        return ok ? fx : oftype(fx,NaN),∇f,∇²f
    end
    prob = OptimizationProblem(obj = NLSolvers.ScalarObjective(f = obj.f,g = obj.g,fg = obj.fg,fgh = fgh,h = obj.h),inplace = true)
    #Convergence: Michelsen (1982a) eq. 30 tests the step, Σ(Δα)² < 1e-10. NLSolvers checks x_norm(x - z) ≤ x_abstol
    #after every accepted step (x - z = the step), so x_norm = Σ(·)² with x_abstol = 1e-10 is eq. 30. The gradient
    #test ‖∇f‖∞ ≤ 1e-8 is the alternative stop. The f tests are off: 0.0 cannot fire on a tm-decreasing step.
    opt_options = OptimizationOptions(x_abstol = 1e-10,x_reltol = 0.0,x_norm = Δα -> sum(abs2,Δα),g_abstol = 1e-8,
                                      f_abstol = 0.0,f_reltol = 0.0,maxiter = 100)
    res = Solvers.optimize(prob, α0, TrustRegion(Newton(),NLSolvers.NWI()), opt_options)
    if isfinite(fbest[])
        α = αbest
        lnϕw .= lnϕbest
        vcache[] = vbest[]
    else #no finite point at all (not even the start): keep the old behaviour
        α = Solvers.x_sol(res)
        tpd_obj!(nothing,nothing,model,p,T,α,di,phasew,cache)  # refresh lnϕ (x2) and vcache at x_sol
    end
    w .= α .* α .* 0.25
    w ./= sum(w)
    vw = vcache[] #tpd_obj! stores the molar volume (V(W)/ΣW), which is that of w
    return w,tpd_value(w,lnϕw,di),vw
end

#=
TPD pure solver: successive substitution ln Wᵢ ← dᵢ - ln φᵢ(W) (Michelsen (1982a) eq. 19) in mole numbers W; cache slot 1
holds w = W/ΣW. Every evaluated point counts as one iteration (`maxiter`). For the plain update (not electrolytes, whose
updates are constrained), following Michelsen (1982a) and Michelsen & Mollerup (2007), ch. 10:
- Liquid trials without a liquid-like root at p (Michelsen (1982a), pp. 11-12): the first SS update uses ln φ at an elevated pressure
  (see `tpd_lnϕ_and_v!`). tm and every decision at that start point use ln φ at p, evaluated as well (same iteration).
  The volume solve at p for the next point starts from x0_volume (vol0 = NaN), and its |ΔΣW| is not a convergence test
  (it compares ΣW from the elevated-pressure update with ΣW at p).
- DEM acceleration (`dem!`) on ln W of the last three plain SS iterates, after every 5 plain SS updates. The accelerated
  point costs one ln φ evaluation and replaces the plain iterate only if its tm is lower (and finite).
- Screening for the trivial solution W = z, at every evaluated point from the result of the 3rd SS update on (iteration 4;
  the iteration-3 point is only two updates from the start):
    tm = g*(W) = 1 + Σᵢ Wᵢ (ln Wᵢ + ln φᵢ(W) - dᵢ - 1)      (Michelsen (1982a) eq. 14; tm of Michelsen & Mollerup (2007), ch. 10)
    β  = Σᵢ (Wᵢ - zᵢ)(ln Wᵢ + ln φᵢ(W) - dᵢ)                  (eq. 23: dg*/ds at s = 1 on W(s) = z + s(W - z), eq. B3)
    r  = 2tm/β                                                (eq. 24)
  trivial if tm < 1e-3 and |r - 1| < 0.2 (eq. 31) and the tpd at w = W/ΣW is not negative: by eq. 18,
  g*(W) = ΣW g(w) + (1 - ΣW + ΣW ln ΣW), so tm ≥ 0 does not give g(w) ≥ 0 when ΣW ≠ 1. The trial then returns the
  screened point and its tpd; a negative tpd there counts as tm < 0 and the iteration goes on.
- tm < 0 (below -TPD_TM_FLOOR) at any evaluated point proves instability (eq. 18): such a trial is never trivial (not by
  screening, K_norm or the non-finite K_norm exit) and never stable.
- A non-finite or zero ΣW (no volume root, NaN ln φ, overflow) ends the trial as failed: tpd = NaN, neither converged
  nor trivial. (A NaN w would otherwise give K_norm = 0, since NaN > 0 is false.)
`stable` is true only for a converged stationary point with tm ≥ 0. A trial that ends neither converged nor trivial is
undecided; `tpd_solver` sends it to the second-order stage.
=#
function _tpd_ss!(model,p,T,z,w0,phase,cache,tol_equil,tol_trivial,maxiter,work = tpd_ss_work(model,cache))

    TT = Base.promote_eltype(model,p,T,z,w0)
    #is this a trivial solution?
    trivial = false
    converged = false
    negative_tm = false
    iter = 0
    done = false
    w,_,fz,di,_,Hϕ = cache
    fz .= exp.(di) .* p
    w .= w0
    w ./= sum(w0)
    tpd,S,S_norm,v = TT(Inf),TT(Inf),TT(Inf),TT(NaN)
    K_norm = TT(NaN)
    plain_ss = !(model isa ElectrolyteModel) #acceleration and screening need the plain update W = exp(d - ln φ)
    lnW3,lnW4,lnW5,lnW_dem,w_ss,lnϕ_ss = work #tpd_ss_work
    nss = 0 #plain SS updates since the start or the last acceleration
    op_prev = false #the previous SS update used ln φ at an elevated pressure
    while !done
        iter += 1
        first_iter = iter == 1 && plain_ss
        v0 = op_prev ? TT(NaN) : v #after an overpressure start, x0_volume chooses the start of the volume solve at p
        lnϕw,v,overpressure = tpd_lnϕ_and_v!(Hϕ,model,p,T,w,v0,first_iter,phase)
        overpressure &= first_iter #the overpressure remedy is for the first plain SS update only
        if overpressure
            #the elevated-pressure ln φ drives the first SS update only; tm, every decision and v at this point are at p
            lnϕ_op = copy(lnϕw)
            lnϕw,v,_ = tpd_lnϕ_and_v!(Hϕ,model,p,T,w,v0,false,phase)
        end
        if plain_ss
            ΣW = iter == 1 ? one(TT) : S #the start is taken as W = w0/Σw0
            tm,r = tpd_ss_screen(w,ΣW,lnϕw,di,z)
            if nss == 5 && iter < maxiter
                nss = 0
                dem!(lnW_dem,lnW5,lnW4,lnW3) #lnW5 is ln W at the current point
                w_ss .= w
                lnϕ_ss .= lnϕw
                S_ss,v_ss,tm_ss,r_ss = S,v,tm,r
                for i in eachindex(w)
                    w[i] = w_ss[i] > 0 ? exp(lnW_dem[i]) : zero(eltype(w)) #a component absent from W stays absent
                end
                S_dem = sum(w)
                accept = false
                if isfinite(S_dem) && S_dem > 0
                    w ./= S_dem
                    iter += 1
                    lnϕw,v,_ = tpd_lnϕ_and_v!(Hϕ,model,p,T,w,v,false,phase)
                    tm,r = tpd_ss_screen(w,S_dem,lnϕw,di,z)
                    accept = isfinite(tm) && tm < tm_ss
                end
                if accept
                    S = S_dem
                else
                    w .= w_ss
                    lnϕw .= lnϕ_ss
                    S,v,tm,r = S_ss,v_ss,tm_ss,r_ss
                end
            end
            negative_tm = negative_tm || tm < -TPD_TM_FLOOR
            if iter >= 4 && !negative_tm && tm < 1e-3 && abs(r - 1) < 0.2 #eq. 31, from the 3rd SS update on
                tpd_w = tpd_value(w,lnϕw,di)
                if tpd_w >= -TPD_TM_FLOOR #eq. 18: tm ≥ 0 does not give tpd(w) ≥ 0 when ΣW ≠ 1
                    trivial = true
                    tpd = tpd_w
                    break
                end
                negative_tm = true
            end
        end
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
        S,tpd,K_norm = __tpd_ss_update!(w,model,di,z,overpressure ? lnϕ_op : lnϕw,phase)
        if !(isfinite(S) && S > 0) #failed iterate (NaN ln φ, overflow): w is not finite, so K_norm says nothing
            tpd = zero(tpd)/zero(tpd)
            trivial = converged = false
            break
        end
        if plain_ss
            nss += 1
            nss == 3 && tpd_ss_lnW!(lnW3,w,S)
            nss == 4 && tpd_ss_lnW!(lnW4,w,S)
            nss == 5 && tpd_ss_lnW!(lnW5,w,S)
        end

        S_norm = abs(S_old - S)
        # Two convergence criteria:
        # - Approaching trivial solution (K-values are all 1)
        # - Equilibrium for a small amount of the "other" phase,
        #   the single-phase conditions are not stable.
        trivial = !negative_tm && K_norm < tol_trivial
        converged = S_norm < tol_equil && !op_prev #S_old came from the elevated-pressure update
        op_prev = overpressure

        # Termination of loop
        ok = trivial || converged
        done = ok || iter >= maxiter
        done = done && iter > 1

        #K_norm = Inf with a finite w: wᵢ > 0 where zᵢ = 0 (a user `di`), or the electrolyte overloads' ln 0 for the
        #salts zeroed in vapour trials. Kept as an exit; trivial unless tm < 0 was seen.
        if !isfinite(K_norm)
            done = true
            trivial = !negative_tm
        end
    end
    stable = converged && tpd >= -TPD_TM_FLOOR && !negative_tm
    return (w,tpd,v,(stable,trivial,converged))
end

#Michelsen (1982a) screening quantities at W = ΣW*w, with lnϕw = ln φ(W): tm = g*(W) (eq. 14) and r = 2tm/β (eqs. 23-24).
function tpd_ss_screen(w,ΣW,lnϕw,d,z)
    zz = sum(z)
    tm = one(Base.promote_eltype(w,ΣW,lnϕw,d))
    β = zero(tm)
    for i in eachindex(w)
        Wi = ΣW*w[i]
        zi = z[i]/zz #d is built from the normalised feed, so the trivial solution is W = z/Σz
        if Wi > 0
            gi = log(Wi) + lnϕw[i] - d[i]
            tm += Wi*(gi - 1)
            β += (Wi - zi)*gi
        elseif zi > 0
            β += Inf #(Wᵢ - zᵢ) ln Wᵢ → +∞ as Wᵢ → 0: far from the trivial solution
        end
    end
    return tm,2*tm/β
end

#ln W of the SS iterate W = S*w, for dem!. A component absent from W (wᵢ = 0) is held at 0, so it does not enter the
#dominant-eigenvalue estimate.
function tpd_ss_lnW!(lnW,w,S)
    logS = log(S)
    for i in eachindex(w)
        lnW[i] = w[i] > 0 ? log(w[i]) + logS : zero(logS)
    end
    return lnW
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
    tpd(model,p,T,z;break_first = false,lle = false,tol_trivial = 1e-5, di = nothing, trivial = nothing)

Calculates the Tangent plane distance function (`tpd`). It returns:

- a vector with trial phase compositions where `tpd < 0`
- a vector with the `tpd` values: the reduced tpd `Σwᵢ(ln wᵢ + ln φᵢ(w) - dᵢ)` at each returned composition `w`
- a vector with symbols indicating the phase of the input composition
- a vector with symbols indicating the phase of the trial composition

It iterates over each two-phase combination, starting from pure trial compositions, it does succesive substitution (accelerated with the dominant eigenvalue method [3]), then a second-order minimisation of the tangent plane distance, after Michelsen [1] and Michelsen & Mollerup [2, ch. 10].
Compositions closer than `tol_trivial` (`z_norm`) are one candidate: a later trial replaces the stored one only if its
`tpd` is lower by more than `1e-10`, and if the two trials were of different phases, the candidate's phase is then the
phase identified at its volume (`VT_identify_phase`).
With `lle = true`, a liquid trial that ends on a vapour-like root is not returned.

Keyword arguments:
- `di`: the tangent plane vector `dᵢ` to use instead of `ln zᵢ + ln φᵢ(z)`.
- `trivial`: compositions treated like the input composition (trivial solutions): candidates closer than `tol_trivial`
  to one of them are not returned. Typically the other phases of a converged phase split.

If the vectors are empty, then the procedure couldn't find a negative `tpd`. That is an indication that the phase is (almost) surely stable.

## References
1. Michelsen, M.L. (1982a). The isothermal flash problem. Part I. Stability. Fluid Phase Equilibria, 9, 1-19. [doi:10.1016/0378-3812(82)85001-2](https://doi.org/10.1016/0378-3812(82)85001-2)
2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4.
3. Crowe, A.M., & Nishio, M. (1975). Convergence promotion in the simulation of chemical processes - the general dominant eigenvalue method. AIChE Journal, 21(3), 528-533. [doi:10.1002/aic.690210314](https://doi.org/10.1002/aic.690210314)
"""
function tpd(model,p,T,n,cache = nothing;reduced = false,break_first = false,lle = false,tol_trivial = 1e-5,strategy = :default, di = nothing, verbose = false, trivial = nothing)
    result = tpd2(model,p,T,n,cache;reduced,break_first,lle,tol_trivial,strategy,di,verbose,trivial)
    values,comps,phase_w = result.tpd,result.compositions,result.phases
    phase_z = fill(result.data.phase,length(values))
    return comps, values, phase_z, phase_w
end

#=
`stationary` (internal, tpd2 only): a `Ref` (initially `nothing`) that receives the lowest-tm stationary point found by
the trials, whatever the sign of its tm (see `tpd_lowest_stationary!`), as (w, tpd, volume, phase), in the components
of the model `_tpd` ran on. It does not change the result.
=#
function tpd2(model,_p,_T,_n,cache = nothing;reduced = false,break_first = false,lle = false,tol_trivial = 1e-5,strategy = :default, di = nothing, verbose = false, trivial = nothing, stationary = nothing)
    T,n = ustrip(_T,temperature),uzstrip(model,_n)
    p = ustrip(_p,pressure)
    z = n ./ sum(n)
    check_arraysize(model,z)
    if cache !== nothing
        x1 = first(cache)
        n_cache = length(x1)
    else
        n_cache = 0
    end

    if !reduced && (n_cache != length(model))
        model_reduced,idx_reduced = index_reduction(model,n)
    else
        model_reduced,idx_reduced = model,trues(length(model)) #a BitVector, as from index_reduction
    end

    if n_cache > 0 && n_cache != length(model_reduced)
        check_arraysize(model_reduced,n_cache)
    end

    zr = z[idx_reduced]
    eq = lle ? :lle : :vle
    _cache = cache === nothing ? tpd_cache(model_reduced,p,T,zr) : cache
    model_reduced_cached = __tpflash_cache_model(model_reduced,p,T,z,eq)
    dr = di === nothing ? nothing : di[idx_reduced]
    #`let`: a comprehension capturing idx_reduced, which is assigned in two branches, would box it (type-unstable)
    trivial_r = trivial === nothing ? nothing : let idx = idx_reduced; [t[idx] for t in trivial] end
    result = _tpd(model_reduced_cached,p,T,zr,_cache,break_first,lle,tol_trivial,strategy,dr,verbose,trivial_r,stationary)

    if reduced && !isempty(result.tpd)
        expanded_result = index_expansion(result,idx_reduced)
        return expanded_result
    end

    return result
end

function _tpd(model,p,T,z,cache = tpd_cache(model,p,T,z),break_first = false,lle = false,tol_trivial = 1e-5,strategy = :default, di = nothing,verbose = false,trivial = nothing,stationary = nothing)
    #step 0: initialize values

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

    ss_work = tpd_ss_work(model,cache) #one set of SS work vectors for all trials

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
        converged_ss = stationary === nothing ? nothing : Ref(false)
        proposed = tpd_solver(model,p,T,z,w,dz,cache;break_first,tol_trivial,phasew,converged_ss,ss_work)
        stationary === nothing || tpd_lowest_stationary!(stationary,proposed,converged_ss[],z,phasew,tol_trivial,trivial)
        added,status_code = add_to_tpd!(result,cond,proposed,phasez,phasew,tol_trivial,trivial,lle)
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

function tpd_input_composition(model,p,T,z,lle,cache = tpd_cache(model,p,T,z,di))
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
    dz,_ = tpd_lnϕ_and_v!(last(cache),model,p,T,z,nothing,false,:unknown,v)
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

#=
Stores a trial result (w, tpd, v) as a candidate if it proves instability: tpd < -TPD_TM_FLOOR, w finite and
non-negative, and w not the feed or one of the `trivial` compositions (z_norm < tol_trivial). Candidates are distinct by
composition: a trial that reaches a stored composition (z_norm < tol_trivial) replaces it only if its tpd is lower by
more than TPD_TM_FLOOR (differences within the noise floor are ties: the first one found stays). If the stored and the
new trial were of different phases, the label of the kept candidate is the phase identified at its volume, so it does
not depend on the order of the trials.
The phase stored is otherwise the trial phase. With lle = false this includes a liquid trial on a vapour-like root
(near-critical): its tpd < 0 proves instability all the same, so it is kept. With lle = true such a trial is rejected
(:wrong_phase): `lle` asks for liquid phases only.
=#
function add_to_tpd!(result,cond,proposed,phasez,phasew,tol_trivial = 1e-5,trivial = nothing,lle = false)
    w,tpd,v = proposed
    comps,values,volumes,phase_w = result.compositions,result.tpd,result.volumes,result.phases
    model,p,T,z = cond
    isnan(tpd) && return false,:nan_tpd
    any(isnan,w) && return false,:nan_w
    tpd >= -TPD_TM_FLOOR && return false,:positive_tpd
    minimum(w) < 0 && return false,:negative_w
    z_norm(z,w) < tol_trivial && return false,:trivial_w
    trivial !== nothing && any(t -> z_norm(t,w) < tol_trivial,trivial) && return false,:trivial_w
    #lle: suggested volume seems to be vapour, but a liquid phase was required.
    if lle && is_liquid(phasew) && has_a_res(model) && v > 0.5*volume(BasicIdeal(),p,T,w)
        !is_liquid(VT_identify_phase(model,v,T,w)) && return false,:wrong_phase
    end
    for i in eachindex(comps)
        z_norm(comps[i],w) < tol_trivial || continue
        tpd >= values[i] - TPD_TM_FLOOR && return false,:similar_to_existing_tpd
        vw = volume(model,p,T,w,phase = phasew)
        if phase_w[i] != phasew && has_a_res(model) #trials of both phases reached it: label it by its root
            phase_root = VT_identify_phase(model,vw,T,w)
            is_unknown(phase_root) || (phasew = phase_root)
        end
        values[i] = tpd
        comps[i] = deepcopy(w)
        phase_w[i] = phasew
        volumes[i] = vw
        return true,:replaced_similar_tpd
    end

    push!(values,tpd)
    push!(comps,deepcopy(w))
    push!(phase_w,phasew)
    push!(volumes,volume(model,p,T,w,phase = phasew))
    return true,:success
end

#=
Keeps in `stationary[]` the trial result (w, tpd, volume, phase = trial phase) with the lowest tpd among the trials
that are non-trivial stationary points: successive substitution converged (`converged`; trials that end trivial, fail
or go to the second-order stage do not count, the latter report no convergence), tpd finite, and w neither the feed nor
one of the `trivial` compositions (z_norm ≥ tol_trivial). The sign of tpd is not checked: for a stable feed this is the
incipient phase (Michelsen & Mollerup (2007), ch. 10). Ties keep the first one found.
=#
function tpd_lowest_stationary!(stationary,proposed,converged,z,phasew,tol_trivial = 1e-5,trivial = nothing)
    w,tpd,v = proposed
    (converged && isfinite(tpd)) || return stationary
    z_norm(z,w) < tol_trivial && return stationary
    trivial !== nothing && any(t -> z_norm(t,w) < tol_trivial,trivial) && return stationary
    best = stationary[]
    if best === nothing || tpd < best.tpd
        stationary[] = (w = copy(w),tpd = tpd,volume = v,phase = phasew)
    end
    return stationary
end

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

function K0_lle_init(model::EoSModel, p, T, z, cache = tpd_cache(model,p,T,z); reduced = true)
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
    cache = tpd_cache(binaries[1],p,T,[0.5,0.5])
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

export tpd