#=
Dense trust-region Newton minimiser with simple bounds, for small problems whose Hessian can be indefinite.

    x,f,pg,converged,iters = tr_minimize!(fgh!,x,lb,ub;gtol,maxiter,Δ0,Δmax,fstop)

fgh!(g,H,x) returns f(x), and fills the gradient g and the Hessian H if they are not nothing. The points where it returns
a non-finite value are outside of the domain: the trust region is reduced until the step stays inside.

- a variable at a bound whose gradient points outwards is fixed. The step of the others is the solution of the
  trust-region subproblem of NLSolvers.NWI (Nocedal & Wright (2006), algorithm 4.3, including the "hard case").
- only the steps that lower f are accepted. When the predicted decrease is below the rounding level of f, a step
  is accepted instead if it lowers the projected gradient.
- pg = ‖x - P(x - g)‖∞ is the convergence measure, so that a minimum on a bound also converges.
- the search ends early if f < fstop.
=#
function tr_projected_gradient(x, g, lb, ub)
    pg = zero(eltype(x))
    for i in eachindex(x)
        pg = max(pg, abs(x[i] - clamp(x[i] - g[i], lb[i], ub[i])))
        isfinite(g[i]) || return oftype(pg, Inf)
    end
    return pg
end

function tr_minimize!(fgh!::F, x::AbstractVector{T}, lb = fill(T(-Inf), length(x)), ub = fill(T(Inf), length(x));
    gtol = sqrt(eps(T)), maxiter = 100, Δ0 = T(0.5), Δmax = T(10), fstop = T(-Inf)) where {F, T}
    n = length(x)
    x .= clamp.(x, lb, ub)
    g, gt, xt = similar(x), similar(x), similar(x)
    H, Ht = zeros(T, n, n), zeros(T, n, n)
    f = fgh!(g, H, x)
    pg = isfinite(f) ? tr_projected_gradient(x, g, lb, ub) : T(Inf)
    isfinite(pg) && all(isfinite, H) || return (; x, f = T(NaN), pg = T(Inf), converged = false, iters = 0)
    Δ = T(Δ0)
    iters = 0
    subproblem = NLSolvers.NWI()
    while pg > gtol && iters < maxiter && f >= fstop
        iters += 1
        free = [i for i in 1:n if !((x[i] <= lb[i] && g[i] > 0) || (x[i] >= ub[i] && g[i] < 0))]
        isempty(free) && break
        gf = g[free]
        Hf = H[free, free]
        s = subproblem(gf, copy(Hf), Δ, similar(gf), nothing, nothing).p
        all(isfinite, s) || break
        xt .= x
        for (k, i) in pairs(free)
            xt[i] = clamp(x[i] + s[k], lb[i], ub[i])
            s[k] = xt[i] - x[i]
        end
        snorm = norm(s)
        iszero(snorm) && break
        predicted = -(dot(gf, s) + dot(s, Hf, s)/2)
        noise = 64*eps(T)*(1 + abs(f))
        ft = fgh!(nothing, nothing, xt)
        accepted = isfinite(ft) && ft < f && predicted > 0
        ρ = accepted ? (f - ft)/predicted : zero(T)
        near = isfinite(ft) && abs(predicted) <= noise && ft <= f + noise
        if accepted || near
            fgh!(gt, Ht, xt)
            pgt = tr_projected_gradient(xt, gt, lb, ub)
            ok = isfinite(pgt) && all(isfinite, Ht)
            accepted = ok && (near ? pgt < pg : true)
            near && accepted && (ρ = one(T))
            if accepted
                x .= xt
                g, gt = gt, g
                H, Ht = Ht, H
                f, pg = ft, pgt
            end
        end
        if !accepted || ρ < 0.25
            Δ = snorm/4
        elseif ρ > 0.75 && snorm >= 0.8*Δ
            Δ = min(2*Δ, T(Δmax))
        end
        Δ <= eps(T)*(1 + norm(x)) && break
    end
    return (; x, f, pg, converged = pg <= gtol, iters)
end
