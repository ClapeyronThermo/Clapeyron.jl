struct TPDResult{C, B, V, P <: AbstractVector{Symbol}, D}
    compositions::C
    tpd::B
    volumes::V
    phases::P
    data::D
end

struct TPDData{R, Z}
    p::R
    T::R
    z_bulk::Z
    phase::Symbol
    stationary::Z #the stationary point chosen by _tpd, or z_bulk itself if there is none
    stationary_phase::Symbol
end

function TPDData(p::R1, T::R2, z::Z, phase::Symbol, w::Z = z, phase_w::Symbol = phase) where {R1, R2, Z}
    pp, TT = promote(p, T)
    return TPDData(pp, TT, z, phase, w, phase_w)
end

function index_expansion(data::TPDData, idx)
    z = index_expansion(data.z_bulk, idx)
    w = data.stationary === data.z_bulk ? z : index_expansion(data.stationary, idx)
    return TPDData(data.p, data.T, z, data.phase, w, data.stationary_phase)
end

function index_expansion(res::TPDResult, idx)
    new_comps = map(Base.Fix2(index_expansion, idx), res.compositions)
    return TPDResult(new_comps, res.tpd, res.volumes, res.phases, index_expansion(res.data, idx))
end

function Base.show(io::IO, mime::MIME"text/plain", obj::TPDResult)
    comps, tpd, volumes, phases, data = obj.compositions, obj.tpd, obj.volumes, obj.phases, obj.data
    np = length(comps)
    compact_io = IOContext(io, :compact => true)
    print(io, "TPDresult(T = ")
    print(compact_io, data.T)
    print(io, ", p = ")
    print(compact_io, data.p)
    print(io, ", bulk phase = :")
    print(compact_io, data.phase)
    print(io, ") with $np phase")
    if np != 1
        print(compact_io, "s")
    end
    np > 0 && println(compact_io, ":")
    if np > 0
        nt = map(comps, tpd, volumes, phases) do xi, tpdi, vi, phasei
            (x = xi, tpd = tpdi, v = vi, phase = phasei)
        end
        Base.print_matrix(compact_io, nt)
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
    method. Faster convergence near critical points, at the cost of the composition derivatives of `ln φ`. Explicit-solvent
    electrolyte models never use it: the second-order stage cannot keep the trial phases electroneutral.
  - `tol_trivial = 1e-5`: two compositions `w` and `x` are the same phase if `Σᵢ ln(wᵢ/xᵢ)² < tol_trivial`. A trial that
    ends at the feed (the trivial solution), or at a phase already found, is not returned twice.
  - `tol_equil = 1e-10`: successive substitution converges when `ΣᵢWᵢ` (the trial in mole numbers) changes by less than this.
  - `ss_iters = 30`: maximum number of evaluations of `ln φ` per trial in the successive substitution.
  - `tol_step = tol_equil`: the second-order stage converges when a step changes `αᵢ = 2√Wᵢ` by `Σᵢ (Δαᵢ)² < tol_step`.
  - `tol_gradient = 100tol_equil`: the second-order stage also stops when `maxᵢ |∂tm/∂αᵢ| ≤ tol_gradient`.
  - `second_order_iters = 100`: maximum number of iterations of the second-order stage per trial.
  - `di = nothing`: a tangent plane vector `dᵢ` to use instead of `ln zᵢ + ln φᵢ(z)`, to test against another reference.
  - `trivial = nothing`: compositions treated like the feed, as a vector of compositions: a trial that ends within
    `tol_trivial` of one of them is not returned. Typically the other phases of a converged phase split.
  - `reduced = false`: `true` keeps the components absent from the feed in the test, instead of removing them first.
  - `verbose = false`: print information about every trial.

# Extended help

The trials follow Michelsen [1] and Michelsen & Mollerup [2, ch. 10], in mole numbers `W` (`w = W/ΣW`):

  - Successive substitution, `ln Wᵢ ← dᵢ - ln φᵢ(W)`. After every five updates, the dominant eigenvalue method [3]
    extrapolates `ln W`; the extrapolated point is kept only if it lowers the modified tangent plane distance
    `tm(W) = 1 + Σᵢ Wᵢ (ln Wᵢ + ln φᵢ(W) - dᵢ - 1)`.
  - From the third update on, a trial is stopped as trivial when `tm < 1e-3` and `|2tm/β - 1| < 0.2`, with
    `β = Σᵢ (Wᵢ - zᵢ)(ln Wᵢ + ln φᵢ(W) - dᵢ)` (Michelsen's screening, [1], eq. 31). A trial that has reached `tm < 0` is
    never trivial.
  - A liquid trial without a liquid-like volume root at `p` (rich in light or supercritical components) takes its first
    update from `ln φ` at the first of `1.2p`, `2p`, `5p` with a liquid-like root ([1], pp. 11-12). This needs a volume
    root of an equation of state: the liquid of an activity model is evaluated at `p`.
  - The second-order stage minimises `tm` in `αᵢ = 2√Wᵢ` with a trust-region Newton method. It accepts only steps that lower
    `tm`, stops when `Σᵢ (Δαᵢ)² < tol_step` ([1], eq. 30) or `maxᵢ |∂tm/∂αᵢ| ≤ tol_gradient`, and returns the lowest `tm`
    evaluated. With the default `tol_equil`, `tol_step` is Michelsen's `1e-10`; the gradient test is a looser stop for
    trials whose steps are rejected at the level of rounding noise. For a number type with more precision than
    `Float64`, lower `tol_equil`: the successive substitution and both tests of the second-order stage follow it.
  - Near the trivial solution, `tm` is a sum of terms that cancel, so its value there is rounding noise. A `tm` or `tpd`
    above `-10⁵ ϵ (1 + Σᵢ zᵢ(|ln zᵢ| + |ln φᵢ(z)|))`, with `ϵ = eps` of the number type, does not prove instability.
    With `BigFloat`, that noise is set by the accuracy of the volume solve and lies far above this floor: trials near the
    trivial solution are then not stopped early, which makes the test slower, but they are still not returned.
  - Electrolyte models keep plain successive substitution: their updates are constrained (electroneutrality, salts absent
    from the vapour). Explicit-solvent electrolyte models skip the second-order stage, whatever `second_order` says.

## References

 1. Michelsen, M.L. (1982a). The isothermal flash problem. Part I. Stability. Fluid Phase Equilibria, 9, 1-19. [doi:10.1016/0378-3812(82)85001-2](https://doi.org/10.1016/0378-3812(82)85001-2)
 2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4.
 3. Crowe, A.M., & Nishio, M. (1975). Convergence promotion in the simulation of chemical processes - the general dominant eigenvalue method. AIChE Journal, 21(3), 528-533. [doi:10.1002/aic.690210314](https://doi.org/10.1002/aic.690210314)
"""
struct TPDOptions{D, W} <: ThermodynamicMethod
    strategy::Symbol
    lle::Bool
    break_first::Bool
    second_order::Bool
    tol_trivial::Float64
    tol_equil::Float64
    ss_iters::Int
    tol_step::Float64
    tol_gradient::Float64
    second_order_iters::Int
    di::D
    trivial::W
    reduced::Bool
    verbose::Bool
end

function TPDOptions(; strategy = :default,
    lle = false,
    break_first = false,
    second_order = true,
    tol_trivial = 1e-5,
    tol_equil = 1e-10,
    ss_iters = 30,
    tol_step = tol_equil,
    tol_gradient = 100tol_equil,
    second_order_iters = 100,
    di = nothing,
    trivial = nothing,
    reduced = false,
    verbose = false)
    strategy in (:default, :pure, :ideal_gas, :wilson, :K_values) || throw(ArgumentError("TPDOptions: unknown strategy $(repr(strategy))"))
    ss_iters < 1 && throw(ArgumentError("TPDOptions: ss_iters must be at least 1"))
    second_order_iters < 1 && throw(ArgumentError("TPDOptions: second_order_iters must be at least 1"))
    return TPDOptions(strategy, lle, break_first, second_order, tol_trivial, tol_equil, ss_iters, tol_step, tol_gradient,
        second_order_iters, di, trivial, reduced, verbose)
end

function index_reduction(method::TPDOptions, idx::AbstractVector)
    di = method.di === nothing ? nothing : method.di[idx]
    trivial = method.trivial === nothing ? nothing : [t[idx] for t in method.trivial]
    return TPDOptions(method.strategy, method.lle, method.break_first, method.second_order, method.tol_trivial,
        method.tol_equil, method.ss_iters, method.tol_step, method.tol_gradient, method.second_order_iters,
        di, trivial, method.reduced, method.verbose)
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
struct TPDCache{TT, V <: AbstractVector{TT}, C}
    scratch::Vector{V}
    phi_cache::C
    vcache::Base.RefValue{TT}
    vbest::Base.RefValue{TT}
    fbest::Base.RefValue{TT}
end

function TPDCache(model, p, T, z, phi_cache = ∂lnϕ_cache(model, p, T, z, Val{false}()))
    TT = Base.promote_eltype(model, p, T, z)
    scratch = [similar(z, TT) for _ in 1:11]
    nan = zero(TT)/zero(TT)
    return TPDCache(scratch, phi_cache, Ref(nan), Ref(nan), Ref(nan))
end

function tpd_obj!(G, H, model, p, T, α, di, phase, cache)
    W, dtpd = cache.scratch[1], cache.scratch[2]
    vcache, Hϕ = cache.vcache, cache.phi_cache
    W .= α .* α .* 0.25
    ∑W = sum(W)
    nc = length(di)
    volw0 = ∑W*vcache[]
    if isnothing(H)
        lnϕw, volw = modified_lnϕ(model, p, T, W, Hϕ; phase = phase, vol0 = volw0)
    else
        lnϕw, ∂lnϕ∂nw, volw = modified_∂lnϕ∂n(model, p, T, W, Hϕ; phase = phase, vol0 = volw0)
    end
    vcache[] = volw/∑W
    dtpd .= log.(W) .+ lnϕw .- di

    if !isnothing(H)
        #∂²tm/∂αᵢ∂αⱼ = δᵢⱼ + √Wᵢ√Wⱼ ∂ln φᵢ/∂nⱼ + δᵢⱼ (ln Wᵢ + ln φᵢ - dᵢ)/2. The last term vanishes only at the solution,
        #and the trust region needs the Hessian everywhere.
        for i in 1:nc
            sqrt_Wi = 0.5*α[i]
            for j in 1:nc
                sqrt_Wj = 0.5*α[j]
                H[i, j] = sqrt_Wi*sqrt_Wj*∂lnϕ∂nw[i, j]
            end
            H[i, i] += 1
            W[i] > 0 && (H[i, i] += 0.5*dtpd[i])
        end
    end

    if !isnothing(G)
        G .= dtpd .* α .* 0.5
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
        return tpd_obj!(nothing, nothing, model, p, T, α, di, phase, cache)
    end

    function g(∇f, α)
        tpd_obj!(∇f, nothing, model, p, T, α, di, phase, cache)
        return ∇f
    end

    function fg(∇f, α)
        fx = tpd_obj!(∇f, nothing, model, p, T, α, di, phase, cache)
        return fx, ∇f
    end
    function h(∇²f, α)
        tpd_obj!(nothing, ∇²f, model, p, T, α, di, phase, cache)
        return ∇²f
    end
    #keeps the lowest-tm point with finite derivatives in cache.fbest, vbest and scratch slots 10 and 11 (α, ln φ);
    #a point without finite derivatives is never accepted.
    function fgh(∇f, ∇²f, α)
        fx = tpd_obj!(∇f, ∇²f, model, p, T, α, di, phase, cache)
        ok = isfinite(fx) && all(isfinite, ∇f) && all(isfinite, ∇²f)
        if ok && fx < cache.fbest[]
            cache.fbest[] = fx
            cache.scratch[10] .= α
            cache.scratch[11] .= cache.scratch[2] #ln φ(W), left there by tpd_obj!
            cache.vbest[] = cache.vcache[]
        end
        return ok ? fx : oftype(fx, NaN), ∇f, ∇²f
    end

    obj = NLSolvers.ScalarObjective(f = f, g = g, fg = fg, fgh = fgh, h = h)
    optprob = OptimizationProblem(obj = obj, inplace = true)
    return optprob
end

function _tpd_sum!(cache, model, p, T, w, di, v)
    lnϕw, _ = tpd_lnϕ_and_v!(cache, model, p, T, w, nothing, false, :unknown, v)
    tpd = @sum(w[i]*(lnϕw[i] + log(w[i]) - di[i])) - sum(w) + 1
    return tpd
end

#=
ln φ and molar volume of a trial at p; `_vol` skips the volume solve. With `first_iter = true`, a liquid trial without
a liquid-like root at p is evaluated at the first of 1.2p, 2p, 5p that has one (Michelsen (1982a), pp. 11-12), and the
third value returned is `true`. If none has one, ln φ at p is returned.
=#
function tpd_lnϕ_and_v!(cache, model, p, T, w, vol0, first_iter = false, phase = :liquid, _vol = nothing)
    if _vol === nothing
        vol = volume(model, p, T, w; phase, vol0)
    else
        vol = _vol*one(Base.promote_eltype(model, p, T, w))
    end
    if first_iter && is_liquid(phase) && (isnan(vol) || !is_liquid(identify_phase(model, p, T, w, vol = vol)))
        for k in (1.2, 2.0, 5.0)
            volk = volume(model, k*p, T, w; phase)
            if !isnan(volk) && is_liquid(identify_phase(model, k*p, T, w, vol = volk))
                fxy, v = lnϕ!(cache, model, k*p, T, w; vol = volk)
                return fxy, v, true
            end
        end
    end
    fxy, v = lnϕ!(cache, model, p, T, w; vol)
    return fxy, v, false
end

#reduced tpd Σᵢ wᵢ (ln wᵢ + ln φᵢ(w) - dᵢ) at a normalised w; components absent from w do not contribute
function tpd_value(w, lnϕw, d)
    tpd = zero(Base.promote_eltype(w, lnϕw, d))
    for i in eachindex(w)
        w[i] > 0 && (tpd += w[i]*(log(w[i]) + lnϕw[i] - d[i]))
    end
    return tpd
end

"""
    w,tpd,vw,stationary = tpd_solver(model,p,T,z,w0,dz,cache,method,phasew,tm_floor)

Minimises the tangent plane distance of one trial phase of phase `phasew`, starting from `w0`, with the tangent plane
`dz = ln z .+ ln φ(z)` (or the `di` of the method). Returns:

  - the trial composition `w` reached (normalised, stored in `cache.scratch[1]`);
  - the reduced tangent plane distance at `w`, `Σwᵢ(ln wᵢ + ln φᵢ(w) - dzᵢ)`;
  - the molar volume of `w` `[m³·mol⁻¹]`;
  - `true` if successive substitution converged to a stationary point that is not the trivial solution.
    A trial that ends at the trivial solution returns its last successive substitution values. With `method.break_first`,
    an undecided trial whose `tpd < -tm_floor` returns without the second-order stage.
"""
function tpd_solver(model, p, T, z, w0, dz, cache, method, phasew, tm_floor)
    dzz = cache.scratch[3]
    dzz .= dz

    if any(isnan, dzz)
        _0 = zero(eltype(dzz))
        nan = _0/_0
        return cache.scratch[1], nan, nan, false
    end
    w, tpd, vw, status = tpd_ss!(model, p, T, z, w0, cache, phasew, method.tol_equil, method.tol_trivial, method.ss_iters, tm_floor)
    trivial, converged = status

    #early return, failed iteration
    !isfinite(tpd) && return w, tpd, vw, false

    #early return, trivial solution
    trivial && return w, tpd, vw, false

    #undecided trial (neither converged nor trivial): second-order stage
    second_order = method.second_order && !converged && supports_tpd_second_order(model)

    #SS leaves w one update ahead of its last ln φ: the returned tpd and volume are evaluated at w.
    if !second_order || method.break_first
        lnϕw, vw_w, _ = tpd_lnϕ_and_v!(cache.phi_cache, model, p, T, w, vw, false, phasew)
        tpd_w = tpd_value(w, lnϕw, dzz)
        (!second_order || tpd_w < -tm_floor) && return w, tpd_w, vw_w, converged
    end

    cache.vcache[] = vw
    return tpd_optimization(model, p, T, z, w, dzz, cache, phasew, method)..., false
end

#the second-order stage minimises tm without constraints: explicit-solvent electrolyte models, whose trial phases must
#stay electroneutral, keep the successive substitution result (see models/Electrolytes/stability.jl)
supports_tpd_second_order(model) = true

#=
Second-order stage: minimises tm(W) in α = 2√W with a trust-region Newton method (Michelsen & Mollerup (2007), ch. 9,
restricted step). Only tm-decreasing steps are accepted; converged when Σ(Δα)² < tol_step on an accepted step
(Michelsen (1982a), eq. 30) or ‖∇tm‖∞ ≤ tol_gradient. Returns the lowest-tm point evaluated, so it never ends above
its start.
=#
function tpd_optimization(model, p, T, z, w0, di, cache, phasew, method)
    w, lnϕw = cache.scratch[1], cache.scratch[2]
    α0 = 2 .* sqrt.(w0)
    cache.fbest[] = Inf
    prob = tpd_obj(model, p, T, di, phasew, cache)
    #NLSolvers checks x_norm(step) ≤ x_abstol after every accepted step: with the squared norm, that is eq. 30.
    #The f tests are off: they cannot fire on a tm-decreasing step.
    opt_options = OptimizationOptions(x_abstol = method.tol_step, x_reltol = 0.0, x_norm = Δα -> sum(abs2, Δα),
        g_abstol = method.tol_gradient, f_abstol = 0.0, f_reltol = 0.0,
        maxiter = method.second_order_iters)
    res = Solvers.optimize(prob, α0, TrustRegion(Newton(), NLSolvers.NWI()), opt_options)
    if isfinite(cache.fbest[])
        α = cache.scratch[10]
        lnϕw .= cache.scratch[11]
        cache.vcache[] = cache.vbest[]
    else #no finite point at all, not even the start
        α = Solvers.x_sol(res)
        tpd_obj!(nothing, nothing, model, p, T, α, di, phasew, cache)  # refresh lnϕ (x2) and vcache at x_sol
    end
    w .= α .* α .* 0.25
    w ./= sum(w)
    return w, tpd_value(w, lnϕw, di), cache.vcache[] #tpd_obj! stores the molar volume V(W)/ΣW, that of w
end

#=
Successive substitution of a trial phase in mole numbers W, with w = W/ΣW in cache.scratch[1]; the steps are in the
extended help of TPDOptions. Every ln φ evaluation counts as one iteration. After an update from ln φ at an elevated
pressure, tm, the decisions and v still use ln φ at p. The screening marks a trial trivial only if its tpd at w is not
negative: by Michelsen (1982a), eq. 18, tm ≥ 0 does not give tpd(w) ≥ 0 when ΣW ≠ 1. A non-finite or zero ΣW ends the
trial as failed (tpd = NaN, neither trivial nor converged).
=#
function tpd_ss!(model, p, T, z, w0, cache, phase, tol_equil, tol_trivial, maxiter, tm_floor)
    TT = Base.promote_eltype(model, p, T, z, w0)
    trivial = false
    converged = false
    negative_tm = false
    iter = 0
    done = false
    w, _, di, lnW3, lnW4, lnW5, lnW_dem, w_ss, lnϕ_ss = cache.scratch
    Hϕ = cache.phi_cache
    w .= w0
    w ./= sum(w0)
    tpd, S, S_norm, v = TT(Inf), TT(Inf), TT(Inf), TT(NaN)
    K_norm = TT(NaN)
    zz = sum(z)
    plain_ss = !is_electrolyte(model) #acceleration and screening need the plain update W = exp(d - ln φ)
    nss = 0 #plain SS updates since the start or the last acceleration
    dem_point = false #w is an extrapolated point, not yet compared with the plain iterate
    S_ss, v_ss, tm_ss, r_ss = S, v, TT(NaN), TT(NaN)
    op_prev = false #the previous update used ln φ at an elevated pressure
    while !done
        iter += 1
        first_iter = iter == 1 && plain_ss
        v0 = op_prev ? TT(NaN) : v #after an overpressure start, the volume solve at p starts without a guess
        lnϕw, v, overpressure = tpd_lnϕ_and_v!(Hϕ, model, p, T, w, v0, first_iter, phase)
        if overpressure #the elevated-pressure ln φ drives the first update only
            lnϕ_ss .= lnϕw
            lnϕw, v, _ = tpd_lnϕ_and_v!(Hϕ, model, p, T, w, v0, false, phase)
        end
        if plain_ss
            ΣW = iter == 1 ? one(TT) : S
            tm, β = one(TT), zero(TT)
            for i in eachindex(w)
                Wi, zi = ΣW*w[i], z[i]/zz
                if Wi > 0
                    gi = log(Wi) + lnϕw[i] - di[i]
                    tm += Wi*(gi - 1)
                    β += (Wi - zi)*gi
                elseif zi > 0
                    β += Inf #(Wᵢ - zᵢ) ln Wᵢ → +∞ as Wᵢ → 0: far from the trivial solution
                end
            end
            r = 2*tm/β
            if dem_point
                dem_point = false
                if !(isfinite(tm) && tm < tm_ss) #back to the plain iterate
                    w .= w_ss
                    lnϕw .= lnϕ_ss
                    S, v, tm, r = S_ss, v_ss, tm_ss, r_ss
                end
            elseif nss == 5 && iter < maxiter
                nss = 0
                dem!(lnW_dem, lnW5, lnW4, lnW3)
                w_ss .= w
                lnϕ_ss .= lnϕw
                S_ss, v_ss, tm_ss, r_ss = S, v, tm, r
                for i in eachindex(w)
                    w[i] = w_ss[i] > 0 ? exp(lnW_dem[i]) : zero(eltype(w)) #a component absent from W stays absent
                end
                S_dem = sum(w)
                if isfinite(S_dem) && S_dem > 0
                    w ./= S_dem
                    S = S_dem
                    dem_point = true
                    continue
                end
                w .= w_ss
            end
            negative_tm = negative_tm || tm < -tm_floor
            if iter >= 4 && !negative_tm && tm < 1e-3 && abs(r - 1) < 0.2
                tpd_w = tpd_value(w, lnϕw, di)
                if tpd_w >= -tm_floor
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
        S, tpd, K_norm = __tpd_ss_update!(w, model, di, z, overpressure ? lnϕ_ss : lnϕw, phase)
        if !(isfinite(S) && S > 0) #failed iterate (NaN ln φ, overflow): w is not finite, so K_norm says nothing
            tpd = zero(tpd)/zero(tpd)
            trivial = converged = false
            break
        end
        if plain_ss
            nss += 1
            if 3 <= nss <= 5
                lnW = nss == 3 ? lnW3 : (nss == 4 ? lnW4 : lnW5)
                logS = log(S)
                for i in eachindex(w)
                    lnW[i] = w[i] > 0 ? log(w[i]) + logS : zero(logS) #an absent component does not enter dem!
                end
            end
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

        #K_norm = Inf with a finite w: wᵢ > 0 where zᵢ = 0 (a given di), or the electrolyte updates' ln 0 for the
        #salts of vapour trials.
        if !isfinite(K_norm)
            done = true
            trivial = !negative_tm
        end
    end
    return (w, tpd, v, (trivial, converged))
end

function __tpd_ss_update!(w, model, d, z, lnϕw, phasew)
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
    return S, tpd, K_norm
end

"""
    tpd(model,p,T,z;kwargs...)
    tpd(model,p,T,z,method::TPDOptions)

Stability test of a phase of composition `z` at pressure `p` and temperature `T`, with the tangent plane distance
criterion. The keyword arguments are those of [`TPDOptions`](@ref), the method.

Returns four vectors, with one entry for every trial phase found with a negative tangent plane distance, sorted by it:

  - the compositions `w` of the trial phases;
  - their reduced tangent plane distances, `Σᵢ wᵢ (ln wᵢ + ln φᵢ(w) - dᵢ)`, with `dᵢ = ln zᵢ + ln φᵢ(z)`;
  - the phase of the feed (`:liquid` or `:vapour`), once per entry;
  - the phases of the trials (`:liquid` or `:vapour`).

A negative value proves that the feed is unstable, and the composition with the lowest value is a good initial guess
for the new phase of a phase split. Empty vectors mean that no trial phase was found below the tangent plane: the feed
is stable, as far as the set of trial phases can tell. With `break_first = true`, the test stops at the first trial
phase that proves instability.

Equation of state models and activity-based models (`GammaPhi`, activity models) are supported.

## Examples

```julia
model = PR([\"methane\", \"carbon dioxide\", \"butane\", \"water\"])
w, tpds, phase_z, phase_w = tpd(model, 20e5, 300.0, [0.3, 0.1, 0.2, 0.4])     #every trial phase found
tpd(model, 20e5, 300.0, [0.3, 0.1, 0.2, 0.4], TPDOptions(break_first = true)) #stop at the first one
```
"""
function tpd(model, p, T, n, cache::Union{Nothing, TPDCache} = nothing; kwargs...)
    method = init_preferred_method(tpd, model, kwargs)
    return tpd(model, p, T, n, method, cache)
end

function tpd(model, p, T, n, method::TPDOptions, cache::Union{Nothing, TPDCache} = nothing)
    result = tpd2(model, p, T, n, method, cache)
    values, comps, phase_w = result.tpd, result.compositions, result.phases
    phase_z = fill(result.data.phase, length(values))
    return comps, values, phase_z, phase_w
end

function init_preferred_method(method::typeof(tpd), model::EoSModel, kwargs)
    return TPDOptions(; kwargs...)
end

function tpd2(model, p, T, n, cache::Union{Nothing, TPDCache} = nothing; kwargs...)
    method = init_preferred_method(tpd, model, kwargs)
    return tpd2(model, p, T, n, method, cache)
end

function tpd2(model, _p, _T, _n, method::TPDOptions, cache::Union{Nothing, TPDCache} = nothing)
    T, n = ustrip(_T, temperature), uzstrip(model, _n)
    p = ustrip(_p, pressure)
    z = n ./ sum(n)
    check_arraysize(model, z)
    n_cache = cache === nothing ? 0 : length(first(cache.scratch))
    reduced = method.reduced

    if !reduced && (n_cache != length(model))
        model_reduced, idx_reduced = index_reduction(model, n)
    else
        model_reduced, idx_reduced = model, trues(length(model)) #a BitVector, as from index_reduction
    end

    if n_cache > 0 && n_cache != length(model_reduced)
        check_arraysize(model_reduced, n_cache)
    end

    zr = z[idx_reduced]
    eq = method.lle ? :lle : :vle
    _cache = cache === nothing ? TPDCache(model_reduced, p, T, zr) : cache
    model_reduced_cached = __tpflash_cache_model(model_reduced, p, T, z, eq)
    result = _tpd(model_reduced_cached, p, T, zr, _cache, index_reduction(method, idx_reduced))

    if reduced && !isempty(result.tpd)
        expanded_result = index_expansion(result, idx_reduced)
        return expanded_result
    end

    return result
end

#=
Near the trivial solution, tm is a sum of terms that cancel: rounding noise proportional to eps and to those terms (see
the extended help of TPDOptions). A tm or tpd above -tpd_floor(z,d), at the tangent plane d of the composition z, does
not prove instability. The same holds for the reduced Gibbs energy of a phase split of z, relative to that of z.
=#
function tpd_floor(z, d)
    scale = one(primalval(first(d)))
    for i in eachindex(z)
        zi, di = primalval(z[i]), primalval(d[i])
        zi > 0 && (scale += zi*(abs(log(zi)) + abs(di - log(zi))))
    end
    return 1e5*eps(typeof(scale))*scale
end

function _tpd(model, p, T, z, cache, method)
    #step 0: initialize values
    lle, break_first, tol_trivial, verbose = method.lle, method.break_first, method.tol_trivial, method.verbose
    strategy = method.strategy
    cond = (model, p, T, z)

    dz, phasez, v = tpd_input_composition(model, p, T, z, lle, cache)
    tm_floor = tpd_floor(z, dz)

    if method.di !== nothing #the given tangent plane replaces d(z); the phase of z still sets the trial plan
        dz = collect(Base.promote_eltype(dz, method.di), method.di)
    end

    TT = Base.promote_eltype(model, p, T, z, dz)
    K = similar(z, TT)
    K .= 0
    w_test = similar(K)
    isliquidz = is_liquid(phasez)
    values = zeros(TT, 0)
    volumes = zeros(TT, 0)
    comps = fill(dz, 0)
    zb = similar(z, TT)
    zb .= z ./ sum(z)
    tpd_data = TPDData(p, T, zb, phasez)
    phase_w = Symbol[]
    result = TPDResult(comps, values, volumes, phase_w, tpd_data)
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
    tpd_strategies = tpd_plan(model, z, isliquidz, lle, id_test, K_test, pure_test)
    verbose && @info "bulk composition d(z) vector: $dz"
    #the converged non-trivial stationary point with the lowest tm, whatever its sign. For a stable feed it is the phase
    #nearest to forming (Michelsen & Mollerup (2007), ch. 10): the incipient phase of a single-phase flash result.
    w_st, tm_st, phase_st = zb, zero(TT), phasez
    for strategy in tpd_strategies
        w, phasew, skip = tpd_test_composition!(strategy, cond, w_test, K, dz, verbose)
        skip && continue
        lle_yet && is_vapour(phasew) && continue
        proposed = tpd_solver(model, p, T, z, w, dz, cache, method, phasew, tm_floor)
        w_s, tm_s, v_s, converged = proposed
        if converged && isfinite(tm_s) && (w_st === zb || tm_s < tm_st) && z_norm(z, w_s) >= tol_trivial &&
           (method.trivial === nothing || all(t -> z_norm(t, w_s) >= tol_trivial, method.trivial))
            w_st === zb && (w_st = similar(zb))
            w_st .= w_s
            tm_st, phase_st = tm_s, phasew
        end
        added, status_code = add_to_tpd!(result, cond, proposed, phasez, phasew, tol_trivial, method.trivial, lle, tm_floor)
        verbose && @info """
        $(tpd_print_strategy(strategy))
              Test composition:    $w_test
              Final composition:   $(proposed[1])
              Final tpd:           $(proposed[2])
              status code:         $(status_code)
        """
        added && break_first && return result
        is_vapour(phasew) && (lle_yet = lle_yet | any(is_vapour, phase_w))
    end

    if length(result.tpd) > 1 && !issorted(result.tpd)
        sort_idx = sortperm(result.tpd)
        result.compositions .= result.compositions[sort_idx]
        result.tpd .= result.tpd[sort_idx]
        result.volumes .= result.volumes[sort_idx]
        result.phases .= result.phases[sort_idx]
    end
    return TPDResult(comps, values, volumes, phase_w, TPDData(p, T, zb, phasez, w_st, phase_st))
end

function tpd_plan(model, z, is_liquidz, lle, id_test, K_test, pure_test)
    plan = Tuple{Symbol, Symbol, NTuple{3, Int}}[]

    if is_liquidz && id_test && !lle
        push!(plan, (:ideal_gas, :vapour, (0, 0, 0)))
    end

    if K_test
        if is_liquidz
            lle || push!(plan, (:K, :vapour, (1, 0, 0)))
            push!(plan, (:K, :liquid, (1, 0, 0)))
            push!(plan, (:K, :liquid, (-1, 0, 0)))
            lle || push!(plan, (:K, :vapour, (-1, 0, 0)))
        else
            push!(plan, (:K, :liquid, (1, 0, 0)))
            push!(plan, (:K, :liquid, (-1, 0, 0)))
        end
    end
    if pure_test
        ids = sortperm(z)
        if is_liquidz
            for i in 1:length(z)
                push!(plan, (:pure, :liquid, (ids[i], 0, 0)))
            end
            for i in 1:length(z)
                lle || push!(plan, (:pure, :vapour, (ids[i], 0, 0)))
            end
        else
            for i in 1:length(z)
                push!(plan, (:pure, :liquid, (ids[i], 0, 0)))
            end
        end
    end

    return plan
end

tpd_test_composition!(strategy, conds, w_test) = tpd_test_composition!(strategy, conds, w_test, w_test, w_test, false)

function tpd_test_composition!(strategy, conds, w_test, K, dz, verbose)
    plan, phase, ixx = strategy
    ix, _, _ = ixx
    model, p, T, z = conds
    skip = false
    skip_k = all(==(-1), K)

    is_k_plan = (plan == :K || plan == :invK)
    if skip_k && is_k_plan
        skip = true
    end

    if plan == :ideal_gas
        w_test .= exp.(dz)
        w_test ./= sum(w_test)
    elseif plan == :pure
        z_pure!(w_test, ix)
    elseif plan == :pereira
        z_pereira!(w_test, z, ixx)
    elseif is_k_plan && !skip_k
        if all(iszero, K)
            K .= tp_flash_K0(model, p, T, z)
        end

        all(>(0), K) && verbose && @info "trying K-values:      $K"
        Kmin, Kmax = extrema(K)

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
            RachfordRice.vapour_compositions!(w_test, K, z, false)
            w_test ./= sum(w_test)

            if ix == -1
                K .= 1 ./ K
            elseif ix != 1
                K .= K .^ -ix
            end
        end
    end
    return w_test, phase, skip
end

function tpd_print_strategy(strategy)
    plan, phase, ixx = strategy
    ix, _, _ = ixx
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

function tpd_input_composition(model, p, T, z, lle, cache = TPDCache(model, p, T, z))
    vl = volume(model, p, T, z, phase = :liquid)
    vv = volume(model, p, T, z, phase = :vapour)

    if lle
        v = vl
        if vl ≈ vv
            isliquidz = is_liquid(identify_phase(model, p, T, z, vol = v))
        else
            isliquidz = true
            phasez = :liquid
        end
    else
        idx, v, _ = volume_label((model, model), p, T, z, (vl, vv))
        if vl ≈ vv
            isliquidz = is_liquid(identify_phase(model, p, T, z, vol = v))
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
    dz, _ = tpd_lnϕ_and_v!(cache.phi_cache, model, p, T, z, nothing, false, :unknown, v)
    logn = log(sum(z))
    dz .+= log.(z)
    dz .-= logn
    return copy(dz), phasez, v
end

function z_pure!(K, i)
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
function z_pereira!(w, z, t::NTuple{3, Int})
    i, k, _ = t
    amplify_ith_component = k > 0
    return z_pereira!(w, z, i, amplify_ith_component)
end

function z_pereira!(w, z, i, amplify_ith_component)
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
    w .= clamp.(w, lb, ub)
    sumw = sum(w)
    w ./= sumw
    return w
end

function z_norm(z, w)
    nz = sum(z)
    nw = sum(w)
    z_norm = zero(Base.promote_eltype(z, w))
    for i in eachindex(z)
        if !iszero(w[i]) && !iszero(z[i])
            z_norm += log(w[i]*nz/(z[i]*nw))^2
        end
    end
    return z_norm
end

function cosine_norm(z, w)
    znorm = sqrt(dot(z, z))
    wnorm = sqrt(dot(w, w))
    zwnorm = dot(z, w)
    return zwnorm/(wnorm*znorm)
end

#=
Stores a trial result (w, tpd, v) if it proves instability: tpd < -tm_floor, w finite and non-negative, and w not the
feed or one of the `trivial` compositions. The stored volume is v, the one the trial ended on. A liquid trial that ended
on a vapour-like root is rejected with lle = true (:wrong_phase); otherwise this near-critical proof is kept, labelled by
the phase identified at its root. A trial that reaches a stored composition replaces it only if its tpd is lower by more
than tm_floor; if the two trials were of different phases, the kept one is labelled by the phase identified at its
volume, so the label does not depend on the order of the trials.
=#
function add_to_tpd!(result, cond, proposed, phasez, phasew, tol_trivial, trivial, lle, tm_floor)
    w, tpd, v = proposed
    comps, values, volumes, phase_w = result.compositions, result.tpd, result.volumes, result.phases
    model, p, T, z = cond
    isnan(tpd) && return false, :nan_tpd
    any(isnan, w) && return false, :nan_w
    tpd >= -tm_floor && return false, :positive_tpd
    minimum(w) < 0 && return false, :negative_w
    z_norm(z, w) < tol_trivial && return false, :trivial_w
    trivial !== nothing && any(t -> z_norm(t, w) < tol_trivial, trivial) && return false, :trivial_w
    #a liquid trial whose volume seems to be vapour
    if is_liquid(phasew) && v > 0.5*volume(BasicIdeal(), p, T, w)
        phase_root = identify_phase(model, p, T, w, vol = v)
        lle && !is_liquid(phase_root) && return false, :wrong_phase
        is_unknown(phase_root) || (phasew = phase_root)
    end
    for i in eachindex(comps)
        z_norm(comps[i], w) < tol_trivial || continue
        tpd >= values[i] - tm_floor && return false, :similar_to_existing_tpd
        if phase_w[i] != phasew
            phase_root = identify_phase(model, p, T, w, vol = v)
            is_unknown(phase_root) || (phasew = phase_root)
        end
        values[i] = tpd
        comps[i] = deepcopy(w)
        phase_w[i] = phasew
        volumes[i] = v
        return true, :replaced_similar_tpd
    end

    push!(values, tpd)
    push!(comps, deepcopy(w))
    push!(phase_w, phasew)
    push!(volumes, v)
    return true, :success
end

function __z_test(z)
    nc = length(z)
    z_test = fill(1e-3*one(eltype(z)), (Int64(nc*(1+(nc-1)/2)), nc))
    for i in 1:nc
        z_test[i, i] = 1.0
    end
    k = nc+1
    for i in 1:(nc - 1)
        for j in (i + 1):nc
            z_test[k, i] = 0.5
            z_test[k, j] = 0.5
            k += 1
        end
    end
    z_test = z_test .* z'
    z_test = z_test ./ sum(z_test; dims = 2)
end

function suggest_K!(K, model, p, T, z, cache = nothing, pure = split_pure_model(model))
    lnϕz, _ = modified_lnϕ(model, p, T, z, cache)
    log∑z = log(sum(z))
    z1 = SA[1.0]
    for i in eachindex(z)
        di = lnϕz[i] + log(z[i]) - log∑z
        lnϕv, vv = ∑zlogϕ(pure[i], p, T, z1, phase = :vapour)
        lnϕl, vl = ∑zlogϕ(pure[i], p, T, z1, phase = :liquid)
        tpd_v = lnϕv - di
        tpd_l = lnϕl - di
        if vl ≈ vv
            if is_liquid(VT_identify_phase(pure[i], vv, T, z1)) || isnan(vv)
                ps, _, _ = saturation_pressure(pure[i], T, crit_retry = false)
                if isnan(ps)
                    tpd_l = Inf*abs(tpd_l)
                end
                tpd_v = Inf*abs(tpd_v)
            elseif is_vapour(VT_identify_phase(pure[i], vl, T, z1)) || isnan(vl)
                tpd_l = Inf*abs(tpd_l)
            end
        end
        if tpd_l < 0 && tpd_v < 0
            K[i] = exp(lnϕl[1])/exp(lnϕv[1])
        elseif tpd_l < 0 && tpd_v >= 0
            K[i] = exp(lnϕl[1])/exp(lnϕz[i])
        elseif tpd_l >= 0 && tpd_v < 0
            K[i] = exp(lnϕz[i])/exp(lnϕv[1])
        else
            #=tpd_l >= 0 && tpd_v >= 0=#
            #if tpd_l > tpd_v
            #K[i] = exp(lnϕv[1])
            #else
            #K[i] = exp(lnϕl[1])
            #end
            sat_x = extended_saturation_pressure(pure[i], T)
            K[i] = first(sat_x)/p
        end
    end
    return K
end

function K0_lle_init(model::EoSModel, p, T, z, cache = TPDCache(model, p, T, z); reduced = true)
    tpd_result = tpd2(model, p, T, z, cache, lle = true, strategy = :pure, break_first = true, reduced = reduced)
    comps = tpd_result.compositions

    if length(comps) == 1
        w = comps[1]
        β = one(eltype(w))
        for i in eachindex(z)
            if !iszero(z[i])
                β = min(β, z[i]/w[i])
            end
        end
        β = 0.5β
        w2 = (z .- β .* w)/(1 .- β)
        w2 ./= sum(w2)
        w .+= eps()
        w2 .+= eps()
        K = w ./ w2
    else
        K = ones(eltype(eltype(comps)), length(z))
    end
    return K
end

"""
"""
function double_tangency_points(model, p, T, z)
    idx = Vector{Int}[]
    n = length(model)
    for i in 1:n
        for j in (i + 1):n
            push!(idx, [i, j])
        end
    end
    binaries = split_model(model, idx)
    F = Base.promote_eltype(model, p, T, z)
    comps = Vector{F}[]
    ijpairs = Tuple{Int, Int}[]
    cache = TPDCache(binaries[1], p, T, [0.5, 0.5])
    zij = zeros(F, 2)
    phasez = Symbol[]
    phasew = Symbol[]
    for (ij, modelij) in pairs(binaries)
        ij_pair = idx[ij]
        ijt = (ij_pair[1], ij_pair[2])
        ij1, ij2 = ijt
        zij[1] = z[ij1]
        zij[2] = z[ij2]
        zij ./= sum(zij)

        compsij, _, phasezij, phasewij = tpd(modelij, p, T, zij, cache, strategy = :pure, break_first = true)
        if !isempty(compsij)
            append!(comps, compsij)
            for i in 1:length(compsij)
                push!(phasez, phasezij[1])
                push!(phasew, phasewij[1])
                push!(ijpairs, ijt)
            end
        end
    end
    return comps, ijpairs, phasez, phasew
end

export tpd, TPDOptions
