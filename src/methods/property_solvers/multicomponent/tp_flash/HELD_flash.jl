"""
    HELDTPFlash(;max_HELD_iters = 50, max_trust_region_iters = 100, tol = 1e-8, HELD_tol = 1e-6, dual_tol = 1e-2,
                 distinct_tol = 1e-3, random_starts = nothing, seed = 1, verbose = false)

Method to solve the non-reactive, multicomponent, multiphase flash problem with the HELD algorithm (Helmholtz free energy
Lagrangian dual) [1-3], and its extension to strong electrolytes, HELD2.0 [4].

The number of phases does not need to be known, and no initial guess is necessary. The model needs a residual Helmholtz
energy (cubics, SAFT, empiric models, and electrolyte models with explicit ions). For activity models, use
[`MultiPhaseTPFlash`](@ref) or [`CEMFlash`](@ref).

If no solution satisfies the equilibrium conditions, a warning is printed and the result is filled with `NaN`.

## Keyword arguments

  - `max_HELD_iters`: maximum number of iterations of the dual problem.
  - `max_trust_region_iters`: maximum number of iterations of each local minimisation.
  - `tol`: tolerance on the gradient of the local minimisations.
  - `HELD_tol`: tolerance on the reduced Gibbs energy, and on the differences of `ln f̂ᵢ` between the phases.
  - `dual_tol`: gap between the bounds of the dual problem below which the candidate phases are refined.
  - `distinct_tol`: two points whose mole fractions and reduced densities differ by less than this value are the same candidate phase.
  - `random_starts`: number of random initial points of the global searches. By default, twice the number of components.
  - `seed`: seed of the random initial points. The method is deterministic.
  - `verbose`: if `true`, prints the progress of the method.

# Extended help

 1. **Stability.** The tangent plane distance of the feed is minimised in composition and volume from several initial points. If no negative value is found, the feed is stable.
 2. **Dual problem.** The outer problem is the linear program of the lower envelope of the points found so far. It gives an upper bound `UBD` of the Gibbs energy and the multipliers `μ`. The inner problem minimises `A + pV - μ⋅n` from several initial points, and all its minima below the current plane are added to the set.
 3. **Refinement.** The active points of the linear program are the candidate phases, their total Gibbs energy is minimised in the amounts and volumes, under the mole balance. The refined phases are added to the set, and the method ends when the inner problem finds nothing below their common tangent plane. Otherwise it goes back to step 2.

The inner problem is written in the amounts `Wᵢ` and the volume, with the variables `αᵢ = 2√Wᵢ` and `ln V`. This is the unconstrained form of the tangent plane distance of Michelsen: it has the same minima as the function in mole fractions, and it does not need a lower bound for the trace components.

With ions, one of them is eliminated with the electroneutrality condition, as in [4]. The compositions are normalised with the amount of the remaining species, instead of the factors `1 - zᵢ/z_E` of [4], which are zero for an ion with the charge of the eliminated one.

The initial points are deterministic (previous minima, pure components, the compositions of [1]) or random. As any multistart search, they do not guarantee that the global minimum is found.

## References

 1. Pereira, F.E., Jackson, G., Galindo, A., & Adjiman, C.S. (2010). A duality-based optimisation approach for the reliable solution of (P,T) phase equilibrium in volume-composition space. Fluid Phase Equilibria, 299(1), 1-23.
 2. Pereira, F.E., Jackson, G., Galindo, A., & Adjiman, C.S. (2012). The HELD algorithm for multicomponent, multiphase equilibrium calculations with generic equations of state. Computers & Chemical Engineering, 36, 99-118.
 3. Pereira, F.E., Galindo, A., Jackson, G., & Adjiman, C.S. (2014). On the impact of using volume as an independent variable for the solution of P-T fluid-phase equilibrium with equations of state. Computers & Chemical Engineering.
 4. Perdomo, F.A., et al. (2025). Phase stability criteria and fluid-phase equilibria in strong-electrolyte systems. Computers & Chemical Engineering, 194, 108977.
"""
Base.@kwdef struct HELDTPFlash <: TPFlashMethod
    max_HELD_iters::Int = 50
    max_trust_region_iters::Int = 100
    tol::Float64 = 1e-8
    HELD_tol::Float64 = 1e-6
    dual_tol::Float64 = 1e-2
    distinct_tol::Float64 = 1e-3
    random_starts::Union{Int, Nothing} = nothing
    seed::Int = 1
    verbose::Bool = false
end

#none of the options depends on the components
index_reduction(method::HELDTPFlash, idx::AbstractVector) = method

#=
Problem data. y are the independent amounts: all the components, or all but the eliminated ion. n = B*y.
The reduced energy of a phase, with the same reference as modified_gibbs, is

    Φ(n,V) = Aʳ(n,V)/RT + Σ nᵢ (ln(nᵢRT/pV) - 1) + pV/RT

Its derivatives are ln xᵢ + ln φᵢ when V is the volume at p.
=#
struct HELDProblem{M, C}
    model::M
    p::Float64
    T::Float64
    RT::Float64
    B::Matrix{Float64}
    keep::Vector{Int}
    y::Vector{Float64} #normalised feed
    cache::C #∂lnϕ_cache
    grad::Vector{Float64}
    maxiter::Int
    tol::Float64
end

struct HELDPoint
    y::Vector{Float64} #normalised
    v::Float64 #volume per unit of y
    g::Float64 #Φ per unit of y
    η::Float64 #reduced density, lb_volume/V
end

const HELD_WMIN = 1e-200 #smallest amount used in an evaluation

function HELDProblem(model, p, T, z, method)
    nc = length(z)
    charged = is_electrolyte(model) && any(!iszero, component_charges(model))
    if charged
        Z = component_charges(model)
        abs(dot(z, Z)) <= 1e-8*dot(z, abs.(Z)) || throw(ArgumentError("HELDTPFlash: the feed is not electroneutral"))
        E = argmax(i -> (abs(Z[i]), z[i]), 1:nc)
        keep = deleteat!(collect(1:nc), E)
        B = zeros(nc, nc - 1)
        for (k, i) in pairs(keep)
            B[i, k] = 1
            B[E, k] = -Z[i]/Z[E]
        end
    else
        keep = collect(1:nc)
        B = Matrix{Float64}(LinearAlgebra.I, nc, nc)
    end
    y = Float64.(z[keep])
    s = sum(y)
    cache = ∂lnϕ_cache(model, Float64(p), Float64(T), Float64.(z), Val{false}())
    return HELDProblem(model, Float64(p), Float64(T), Float64(Rgas(model)*T), B, keep, y ./ s, cache, zeros(nc + 1),
        method.max_trust_region_iters, method.tol)
end

#Φ, and its derivatives in (y,ln V) if g and H are given
function held_energy!(g, H, prob::HELDProblem, y, lnV)
    B, p, RT = prob.B, prob.p, prob.RT
    N, nc = length(y), size(B, 1)
    V = exp(lnV)
    n = B*y
    (isfinite(V) && V > 0 && all(>=(0), n)) || return NaN
    V > lb_volume(prob.model, prob.T, n) || return NaN
    if g === nothing
        Φ = eos_res(prob.model, V, prob.T, n)/RT
    else
        #derivatives of Aʳ/RT = V Ψ(ρ), ρ = n/V
        ρ = n ./ V
        μr, pr, ∂²Ψ, _ = __μpr_hess(prob.model, prob.T, ρ, prob.cache)
        ∂²Ψρ = ∂²Ψ*ρ
        Φ = V*(dot(μr, ρ) - pr)
        S = sum(n)
        d = prob.grad
        for i in 1:nc
            d[i] = μr[i] + log(max(n[i], HELD_WMIN)*RT/(p*V))
        end
        d[end] = p/RT - S/V - pr
        for k in 1:N
            g[k] = dot(@view(B[:, k]), @view(d[1:nc]))
        end
        g[N + 1] = V*d[end]
        for l in 1:N, k in 1:N
            h = 0.0
            for i in 1:nc, j in 1:nc
                (iszero(B[i, k]) || iszero(B[j, l])) && continue
                hij = ∂²Ψ[i, j]/V
                i == j && (hij += 1/max(n[i], HELD_WMIN))
                h += B[i, k]*B[j, l]*hij
            end
            H[k, l] = h
        end
        for k in 1:N
            h = 0.0
            for i in 1:nc
                h -= B[i, k]*(∂²Ψρ[i] + 1)/V
            end
            H[k, N + 1] = H[N + 1, k] = V*h
        end
        H[N + 1, N + 1] = V*dot(ρ, ∂²Ψρ) + S + V*d[end]
    end
    for i in 1:nc
        n[i] > 0 && (Φ += n[i]*(log(n[i]*RT/(p*V)) - 1))
    end
    return Φ + p*V/RT
end

#=
Inner problem at the multipliers μ: with W the amounts and S = ΣW,

    F(α,ln V) = Φ(W,V) - μ⋅W + S ln S - S + 1,  αᵢ = 2√Wᵢ

At a stationary point, the distance of the phase to the plane μ is D = -ln S, and F = 1 - S.
F is even in α and the search can cross α = 0: dW/dα = α/2 has the sign of α. The floor of W does not need its own
derivative, α/2 is about 1e-100 there.
=#
function held_inner(prob::HELDProblem, μ)
    N = length(μ)
    W = zeros(N)
    function fgh!(g, H, u)
        for i in 1:N
            W[i] = max(u[i]*u[i]/4, HELD_WMIN)
        end
        S = sum(W)
        F = held_energy!(g, H, prob, W, u[N + 1]) - dot(μ, W) + S*log(S) - S + 1
        g === nothing && return F
        for i in 1:N
            g[i] += log(S) - μ[i]
        end
        for j in 1:N, i in 1:N
            H[i, j] = u[i]*u[j]/4*(H[i, j] + 1/S)
        end
        for i in 1:N
            H[i, i] += g[i]/2
            H[i, N + 1] *= u[i]/2
            H[N + 1, i] = H[i, N + 1]
            g[i] *= u[i]/2
        end
        return F
    end
    return fgh!
end

#=
The functions that can fail always return the same type, so that the callers are inferred: a point that is not valid has
g = NaN, and the functions on a set of phases return (phases,β,converged).
=#
held_invalid(y) = HELDPoint(y, NaN, NaN, NaN)
held_isvalid(x::HELDPoint) = isfinite(x.g)

#point of composition y with the volume root at p of the given phase; not valid if there is none
function held_point(prob::HELDProblem, y, phase = :unknown; vol0 = nothing)
    n = prob.B*y
    all(>=(0), n) || return held_invalid(y)
    v = volume(prob.model, prob.p, prob.T, n; phase, vol0)
    (isfinite(v) && v > 0) || return held_invalid(y)
    return held_point_v(prob, y, Float64(v))
end

function held_point_v(prob::HELDProblem, y, v)
    g = held_energy!(nothing, nothing, prob, y, log(v))
    isfinite(g) || return held_invalid(y)
    return HELDPoint(collect(Float64, y), v, g, lb_volume(prob.model, prob.T, prob.B*y)/v)
end

#local minimum of the inner problem from the point x0, not valid if the search failed
function held_minimize(prob::HELDProblem, μ, x0::HELDPoint)
    u = vcat(2 .* sqrt.(max.(x0.y, 1e-12)), log(x0.v))
    res = Solvers.tr_minimize!(held_inner(prob, μ), u; gtol = prob.tol, maxiter = prob.maxiter)
    isfinite(res.f) || return held_invalid(x0.y)
    W = max.(abs2.(@view(u[1:(end - 1)])) ./ 4, HELD_WMIN)
    S = sum(W)
    return held_point_v(prob, W ./ S, exp(u[end])/S)
end

held_distance(x::HELDPoint, μ) = x.g - dot(x.y, μ)

function held_same(a::HELDPoint, b::HELDPoint, tol)
    return abs(a.η - b.η) < tol && dnorm(a.y, b.y, Inf) < tol
end

#initial compositions around the feed (Pereira et al. (2010), eq. 47), pure components, and random ones
function held_initial_compositions(prob::HELDProblem, method, rng)
    y0, N = prob.y, length(prob.y)
    ions = [k for k in 1:N if count(!iszero, @view(prob.B[:, k])) > 1]
    ys = Vector{Float64}[]
    for i in 1:N
        i in ions && continue
        push!(ys, z_pure!(zeros(N), i))
        w = fill(0.01/N, N)
        w[i] += 0.99
        push!(ys, w)
    end
    if N > 1
        for i in 1:(N - 1), up in (false, true)
            push!(ys, z_pereira!(zeros(N), y0, i, up))
        end
    end
    for i in 1:N, k in (0.5, 1.5) #these always enclose the feed
        w = copy(y0)
        w[i] *= k
        push!(ys, w ./ sum(w))
    end
    if !isempty(ions) #more and less salt at the same proportions
        for k in (1e-6, 0.1, 3.0)
            w = copy(y0)
            w[ions] .*= k
            push!(ys, w ./ sum(w))
        end
    end
    nr = method.random_starts === nothing ? 2*N : method.random_starts
    for _ in 1:nr
        w = Solvers.Random.randexp(rng, N)
        w[ions] .*= y0[ions]
        push!(ys, w ./ sum(w))
    end
    return filter!(y -> all(>=(0), prob.B*y), ys)
end

function held_initial_points(prob::HELDProblem, ys)
    points = HELDPoint[]
    for y in ys, phase in (:liquid, :vapour)
        x = held_point(prob, y, phase)
        held_isvalid(x) || continue
        any(xi -> held_same(xi, x, 1e-6), points) || push!(points, x)
    end
    return points
end

#=
Outer problem: the lower envelope of the points at the feed composition. The unit vectors have to be columns of the linear
program. Those without a point get a high cost: they are never part of the solution, because the feed is also a column.
=#
function held_outer(prob::HELDProblem, M::Vector{HELDPoint})
    N = length(prob.y)
    cost = 1e3 + 10*maximum(x -> abs(x.g), M)
    X = hcat(Matrix{Float64}(LinearAlgebra.I, N, N), (x.y for x in M)...)
    G = vcat(fill(cost, N), [x.g for x in M])
    env, perm = Solvers.lower_envelope(X, G, zeros(Int8, length(G)))
    ws = Solvers.EnvelopeWorkspace(env)
    Solvers.envelope_reset!(ws, env, prob.y)
    Solvers.envelope_lp!(ws, env, prob.y)
    active = Tuple{Int, Float64}[]
    for j in 1:N
        k = perm[ws.B[j]] - N
        k > 0 && ws.λ[j] > 1e-10 && push!(active, (k, ws.λ[j]))
    end
    return dot(prob.y, ws.μ), copy(ws.μ), active
end

#active points of the outer problem, with the points of the same phase merged
function held_candidates(prob::HELDProblem, M, active, tol)
    phases, β = HELDPoint[], Float64[]
    for (k, λ) in sort(active, by = last, rev = true)
        x = M[k]
        j = findfirst(xj -> held_same(xj, x, tol), phases)
        if j === nothing
            push!(phases, x)
            push!(β, λ)
        else
            βj = β[j] + λ
            y = (β[j] .* phases[j].y .+ λ .* x.y) ./ βj
            xj = held_point_v(prob, y, (β[j]*phases[j].v + λ*x.v)/βj)
            phases[j] = held_isvalid(xj) ? xj : phases[j]
            β[j] = βj
        end
    end
    return phases, β
end

#=
Total Gibbs energy of the phases in the amounts and volumes, with the mole balance eliminated in the phase M[i] that
holds most of each component. Variables: αᵢₖ = 2√yᵢₖ, k ≠ M[i] (the pairs in vars), and ln Vₖ.
=#
function held_total(prob::HELDProblem, Y0, M)
    N, F = size(Y0)
    vars = [(i, k) for i in 1:N for k in 1:F if k != M[i]]
    nv = length(vars)
    Y = copy(Y0)
    gk, Hk = [zeros(N+1) for _ in 1:F], [zeros(N+1, N+1) for _ in 1:F]
    function amounts!(u)
        for (a, (i, k)) in pairs(vars)
            Y[i, k] = max(u[a]*u[a]/4, HELD_WMIN)
        end
        for i in 1:N
            Y[i, M[i]] = prob.y[i] - sum(Y[i, k] for k in 1:F if k != M[i]; init = 0.0)
        end
        return Y
    end
    function fgh!(g, H, u)
        amounts!(u)
        all(>(0), Y) || return NaN
        G = 0.0
        for k in 1:F
            G += held_energy!(g === nothing ? nothing : gk[k], Hk[k], prob, @view(Y[:, k]), u[nv + k])
        end
        (g === nothing || !isfinite(G)) && return G
        H .= 0
        for (a, (i, k)) in pairs(vars)
            m, da = M[i], u[a]/2 #da: dYᵢₖ/dαᵢₖ, with the sign of α
            di = gk[k][i] - gk[m][i]
            g[a] = da*di
            for (b, (j, l)) in pairs(vars)
                mj, h = M[j], 0.0
                k == l && (h += Hk[k][i, j])
                k == mj && (h -= Hk[k][i, j])
                m == l && (h -= Hk[m][i, j])
                m == mj && (h += Hk[m][i, j])
                H[a, b] = da*u[b]/2*h
            end
            H[a, a] += di/2
            H[a, nv + k] += da*Hk[k][i, N + 1]
            H[a, nv + m] -= da*Hk[m][i, N + 1]
            H[nv + k, a], H[nv + m, a] = H[a, nv + k], H[a, nv + m]
        end
        for k in 1:F
            g[nv + k] = gk[k][N + 1]
            H[nv + k, nv + k] = Hk[k][N + 1, N + 1]
        end
        return G
    end
    return fgh!, amounts!, vars
end

function held_minimize_total(prob::HELDProblem, phases, β)
    N, F = length(prob.y), length(phases)
    Y = reduce(hcat, [max.(β[k] .* phases[k].y, HELD_WMIN) for k in 1:F])
    for i in 1:N
        Y[i, :] .*= prob.y[i]/sum(@view(Y[i, :]))
    end
    lnV = [log(phases[k].v*sum(@view(Y[:, k]))) for k in 1:F]
    for _ in 1:5
        M = [argmax(@view(Y[i, :])) for i in 1:N]
        fgh!, amounts!, vars = held_total(prob, Y, M)
        u = vcat([2*sqrt(Y[i, k]) for (i, k) in vars], lnV)
        #the gradient is scaled by √Yᵢₖ: a tighter tolerance is needed for the fugacities of a phase with a small amount
        res = Solvers.tr_minimize!(fgh!, u; gtol = prob.tol*sqrt(minimum(β)), maxiter = prob.maxiter)
        isfinite(res.f) || return phases, β, false
        Y .= amounts!(u)
        lnV .= @view(u[(length(vars) + 1):end])
        #a different phase can now hold most of a component: the balance is closed again
        [argmax(@view(Y[i, :])) for i in 1:N] == M && break
    end
    βnew = vec(sum(Y, dims = 1))
    #the volume gradient is proportional to the amount of the phase: the volume of a small one is solved again at p
    points = HELDPoint[held_point(prob, Y[:, k] ./ βnew[k]; vol0 = exp(lnV[k])/βnew[k]) for k in 1:F]
    return points, βnew, all(held_isvalid, points)
end

#ln f̂ (for ions, the combinations with the eliminated one) of a point
function held_lnf(prob::HELDProblem, x::HELDPoint)
    N = length(x.y)
    g, H = zeros(N+1), zeros(N+1, N+1)
    held_energy!(g, H, prob, x.y, log(x.v))
    return g[1:N]
end

#=
A trace component (or salt) does not change the other fugacities, but its own gradient vanishes with its amount and the
minimisation can stop before it is converged. It is solved in log space, from the fugacity in the phase that holds most.
=#
function held_refine_traces!(prob::HELDProblem, phases, β)
    N, F = length(prob.y), length(phases)
    for _ in 1:20
        lnf = [held_lnf(prob, x) for x in phases]
        err = 0.0
        for k in 1:F
            y, changed = copy(phases[k].y), false
            for i in 1:N
                y[i] < 1e-6 || continue
                m = argmax(j -> β[j]*phases[j].y[i], 1:F)
                m == k && continue
                Δ = lnf[m][i] - lnf[k][i]
                isfinite(Δ) || continue
                b = @view prob.B[:, i]
                ν = 0.0 #d ln f̂ᵢ/d ln yᵢ of an ideal solution, with the eliminated ion as another trace
                for j in eachindex(b)
                    ν += iszero(b[j]) ? 0.0 : abs(b[j])
                end
                y[i] = max(exp(log(y[i]) + clamp(Δ/ν, -50, 50)), HELD_WMIN)
                y[i] > HELD_WMIN && (err = max(err, abs(Δ)))
                changed = true
            end
            changed || continue
            x = held_point_v(prob, y ./ sum(y), phases[k].v)
            held_isvalid(x) && (phases[k] = x)
        end
        err < 1e-9 && break
    end
    return phases
end

function held_lnf_error(prob::HELDProblem, phases)
    lnf = [held_lnf(prob, x) for x in phases]
    err = 0.0
    for i in eachindex(prob.y)
        #amounts at the floor of the evaluation are zero for any practical purpose
        vals = [lnf[k][i] for k in eachindex(phases) if phases[k].y[i] > 10*HELD_WMIN]
        length(vals) > 1 && (err = max(err, maximum(vals) - minimum(vals)))
    end
    return err
end

#=
Refinement of the candidate phases. The third value returned is true if they are in equilibrium.
A flat phase can be described by several distant points of the linear program: there are more candidates than phases, and
the refinement is singular. If it fails, it is tried again with the closest candidates merged, or without the smallest one.
The result is only a proposal, held_solve checks its tangent plane.
=#
function held_refine(prob::HELDProblem, phases0, β0, method)
    phases, β = phases0, β0
    while length(phases) > 1
        refined, βr, converged = held_refine_step(prob, phases, β, method)
        converged && return refined, βr, true
        phases, β = held_reduce(prob, phases, β)
    end
    return phases, β, false
end

function held_reduce(prob::HELDProblem, phases0, β0)
    phases, β = copy(phases0), copy(β0)
    d, k, l = Inf, 1, 2
    for j in 2:length(phases), i in 1:(j - 1)
        dij = max(abs(phases[i].η - phases[j].η), dnorm(phases[i].y, phases[j].y, Inf))
        dij < d && ((d, k, l) = (dij, i, j))
    end
    if d < 0.1
        βk = β[k] + β[l]
        x = held_point_v(prob, (β[k] .* phases[k].y .+ β[l] .* phases[l].y) ./ βk, (β[k]*phases[k].v + β[l]*phases[l].v)/βk)
        held_isvalid(x) && (phases[k] = x)
        β[k] = βk
    else
        l = argmin(β)
    end
    deleteat!(phases, l)
    deleteat!(β, l)
    β ./= sum(β)
    return phases, β
end

#largest error of the mole balance
function held_balance_error(prob::HELDProblem, phases, β)
    err = 0.0
    for i in eachindex(prob.y)
        s = -prob.y[i]
        for k in eachindex(β)
            s += β[k]*phases[k].y[i]
        end
        err = max(err, abs(s))
    end
    return err
end

#one refinement of a set of candidates. A phase whose amount vanishes is removed.
function held_refine_step(prob::HELDProblem, phases0, β0, method)
    phases, β = copy(phases0), copy(β0)
    while length(phases) > 1
        #the amounts of the traces found by the inner problem can be wrong by orders of magnitude
        held_refine_traces!(prob, phases, β)
        phases, β, converged = held_minimize_total(prob, phases, β)
        converged || return phases, β, false
        held_refine_traces!(prob, phases, β)
        #merge the phases that converged to the same point
        keep = trues(length(β))
        for k in eachindex(β), l in 1:(k - 1)
            if keep[k] && keep[l] && held_same(phases[k], phases[l], 1e-5)
                keep[k] = false
                β[l] += β[k]
            end
        end
        keep .&= β .> 1e-10
        if all(keep)
            err = held_lnf_error(prob, phases)
            method.verbose && @info "[HELD] refinement: $(length(β)) phases, max|Δln f̂| = $err"
            return phases, β, err <= method.HELD_tol && held_balance_error(prob, phases, β) <= 1e-8
        end
        phases, β = phases[keep], β[keep]
        β ./= sum(β)
    end
    return phases, β, false #a single phase: the feed is unstable, some phase is missing
end

#adds to M the minima below the plane μ, returns the lowest distance
function held_search!(M, found, prob::HELDProblem, μ, starts, threshold, dtol)
    dmin = 0.0
    for x0 in starts
        x = held_minimize(prob, μ, x0)
        held_isvalid(x) || continue
        d = held_distance(x, μ)
        dmin = min(dmin, d)
        #the minima above the plane are also valid points: they improve the next searches
        any(xi -> held_same(xi, x, dtol), found) || push!(found, x)
        d < -threshold && held_push!(M, (x,))
    end
    return dmin
end

function tp_flash_impl(model::EoSModel, p, T, z, method::HELDTPFlash)
    has_a_res(model) || throw(ArgumentError("HELDTPFlash requires a model with a residual Helmholtz energy. Use MultiPhaseTPFlash or CEMFlash instead."))
    prob = HELDProblem(model, p, T, z, method)
    phases, β, converged = held_solve(prob, method)
    if !converged
        @warn "HELDTPFlash did not converge at p = $p, T = $T"
        return FlashResultInvalid(length(z), one(Base.promote_eltype(model, p, T, z)))
    end
    comps, fractions, volumes = Vector{Float64}[], Float64[], Float64[]
    for (x, βk) in zip(phases, β)
        n = prob.B*x.y
        s = sum(n)
        push!(comps, n ./ s)
        push!(fractions, βk*s*sum(z)/(sum(prob.B*prob.y)))
        push!(volumes, x.v/s)
    end
    vapour = findfirst(k -> is_vapour(identify_phase(model, p, T, comps[k], vol = volumes[k])), eachindex(comps))
    return FlashResult(model, p, T, comps, fractions, volumes; vapour_phase_index = vapour === nothing ? -1 : vapour)
end

function held_solve(prob::HELDProblem, method::HELDTPFlash)
    verbose, gtol, dtol = method.verbose, method.HELD_tol, method.distinct_tol
    rng = Solvers.Random.MersenneTwister(method.seed)
    feed = held_point(prob, prob.y)
    M = [feed]
    held_isvalid(feed) || return M, [1.0], false
    starts = held_initial_points(prob, held_initial_compositions(prob, method, rng))

    #stage I: stability of the feed
    found = HELDPoint[]
    μ = held_lnf(prob, feed)
    for x0 in starts
        held_search!(M, found, prob, μ, (x0,), 1e-9, dtol) < -1e-9 && break
    end
    verbose && @info "[HELD] stability: $(length(M) > 1 ? "unstable" : "stable") feed, g = $(feed.g)"
    length(M) == 1 && return [feed], [1.0], true

    #stage II: dual problem
    append!(M, starts)
    for iter in 1:method.max_HELD_iters
        UBD, μ, active = held_outer(prob, M)
        nM = length(M)
        dmin = held_search!(M, found, prob, μ, copy(found), gtol/10, dtol)
        #the known minima give nothing new: global search
        if dmin >= -method.dual_tol
            dmin = min(dmin, held_search!(M, found, prob, μ, starts, gtol/10, dtol))
        end
        verbose && @info "[HELD] iteration $iter: UBD = $UBD, gap = $(-dmin), $(length(M)) points"
        #stage III: refinement of the candidate phases
        if dmin >= -method.dual_tol
            phases, β = held_candidates(prob, M, active, dtol)
            phases, β, converged = held_refine(prob, phases, β, method)
            if converged
                #=
                With fewer phases than components the multipliers of the linear program are not unique. Those of the
                refined phases are known: their common tangent plane. By weak duality, if no point is below it, the
                refined phases are the global minimum.
                =#
                held_push!(M, phases)
                μ = held_lnf(prob, phases[argmax(β)])
                dmin = held_search!(M, found, prob, μ, vcat(found, phases), gtol, dtol)
                dmin >= -gtol && (dmin = min(dmin, held_search!(M, found, prob, μ, starts, gtol, dtol)))
                verbose && @info "[HELD] tangent plane of the refined phases: lowest distance = $dmin"
                dmin >= -gtol && return phases, β, true
            end
        end
        length(M) == nM && break #no progress is possible
    end
    return [feed], [1.0], false
end

#nearly equal columns make the basis of the linear program singular
function held_push!(M, points)
    for x in points
        any(xi -> held_same(xi, x, 1e-6), M) || push!(M, x)
    end
    return M
end

export HELDTPFlash
