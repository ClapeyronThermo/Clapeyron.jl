"""
    multiphase_newton!(model, p, T, z, comps, β, vols, phases; g_abstol = nothing, maxiter = 100, verbose = false)

Converges a split of the feed `z` into `F = length(β)` phases at pressure `p` and temperature `T` by minimizing the
Gibbs energy of the phases with Newton's method in the mole numbers of each component in each phase. Phase `k` is given
by its composition `comps[k]` (mole fractions), amount `β[k]` (mol), molar volume `vols[k]` (`NaN` if unknown) and
volume root `phases[k]` (`:liquid` or `:vapour`). The number of phases does not change: the method converges a split
whose phases are already known, for example from successive substitution or from a stability test.

At the start, every component must be present in the feed and in every phase (`zᵢ > 0`, `βₖ > 0`, `xᵢₖ > 0`). During the
iterations, a component can become a trace in a phase (far below `1e-15`) without loss of accuracy.

On return, `comps`, `β` (with `sum(β) = sum(z)`) and `vols` hold the last accepted iterate, also when the method did not
converge. Returns a named tuple `(converged, lnf_err, iters)`: `lnf_err` is the largest difference of `ln f̂ᵢ` of a
component between two phases at the returned state, `converged` is `lnf_err ≤ g_abstol`, and `iters` is the number of
Newton steps taken. An invalid start returns `converged = false` and `lnf_err = NaN`, and leaves the inputs unchanged.

## Keyword Arguments

  - `g_abstol`: tolerance on `lnf_err`. By default `sqrt(eps(T))`, with `T` the number type of the inputs.
  - `maxiter = 100`: maximum number of Newton steps.
  - `verbose = false`: if `true`, prints the Gibbs energy and `lnf_err` after each step.

# Extended help

The objective is `G = Σₖ Σᵢ nᵢₖ ln f̂ᵢₖ`, `ln f̂ᵢₖ = ln xᵢₖ + ln φᵢₖ` [2, eq. 27] (`ln p` is dropped, since `Σₖ nᵢₖ = zᵢ`).
For each component `i`, the amount in the phase `Mᵢ` that holds most of it follows from the material balance,
`nᵢ,Mᵢ = zᵢ − Σ_{k≠Mᵢ} nᵢₖ`, and the variables are `θᵢₖ = nᵢₖ/zᵢ`, `k ≠ Mᵢ` [1, eqs. 14-18], [2, eqs. 31-32], [3, eq. 31].
The amount of a component in the phase where it is a trace is then a variable itself, not the difference of two nearly
equal amounts. With `Jₖ[i,j] = ∂ln f̂ᵢₖ/∂nⱼₖ = (δᵢⱼ/xᵢₖ − 1 + ∂ln φᵢₖ/∂nⱼ)/Nₖ`, the gradient and the Hessian are

    gᵢₖ = zᵢ (ln f̂ᵢₖ − ln f̂ᵢ,Mᵢ)
    H[(i,k),(j,m)] = zᵢ zⱼ [(δₖₘ − δₖ,Mⱼ) Jₖ[i,j] + (δMᵢ,Mⱼ − δMᵢ,ₘ) J_Mᵢ[i,j]]

The Newton step solves `H d = −g` with a modified Cholesky factorization [4], which makes `H` positive definite where
it is not, so that `d` is a descent direction (Murray's method [1, p. 29]). Before the factorization, the system is
scaled with `zᵢ^(1/2)` on the mole numbers, and the scaled ideal-solution diagonal `1/θᵢₖ + 1/θᵢ,Mᵢ` is capped at
`eps^(-1/2)`: otherwise the rows of a trace component of the feed fall below the pivot tolerance of the factorization,
and the curvature of a trace in a phase raises that tolerance above the pivots of the other components. The step is
shortened to keep every amount positive and accepted by Armijo backtracking on `G` [5]. Close to the solution, where
the decrease of a step is below the rounding level of `G`, a full step is accepted if it lowers `lnf_err` and does not
raise `G` above that level.

## References

 1. Michelsen, M.L. (1982). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9(1), 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4)
 2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects (2nd ed.), chapter 11. Tie-Line Publications.
 3. Hammer, M. (2025). Thermodynamic equilibrium algorithms - Reimplemented in a new framework. Thermopack memo. [https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf](https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf)
 4. Holy, T. PositiveFactorizations.jl. [https://github.com/timholy/PositiveFactorizations.jl](https://github.com/timholy/PositiveFactorizations.jl)
 5. Nocedal, J., & Wright, S.J. (2006). Numerical Optimization (2nd ed.). Springer. [doi:10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5)
"""
function multiphase_newton!(model, p, T, z, comps, β, vols, phases; g_abstol = nothing, maxiter = 100, verbose = false)
    nc, F = length(z), length(β)
    length(comps) == length(vols) == length(phases) == F || throw(DimensionMismatch("multiphase_newton!: $(length(comps)) compositions, $F amounts, $(length(vols)) volumes and $(length(phases)) phases"))
    TT = float(Base.promote_eltype(model, p, T, z, β, vols, comps...))
    nan = zero(TT)/zero(TT)
    tol = g_abstol === nothing ? sqrt(eps(TT)) : g_abstol
    S = sum(z)
    n = Matrix{TT}(undef, nc, F)
    for k in 1:F, i in 1:nc
        n[i, k] = β[k]*comps[k][i]
    end
    M = [argmax(view(n, i, :)) for i in 1:nc]
    multiphase_close_balance!(n, z, M)
    x = view(n, :, 1) ./ sum(view(n, :, 1))
    cache = ∂lnϕ_cache(model, p, T, x, Val{false}())
    lnf, vols_cur = Matrix{TT}(undef, nc, F), Vector{TT}(undef, F)
    G = all(nik -> isfinite(nik) && nik > 0, n) ? multiphase_gibbs!(lnf, nothing, vols_cur, x, model, p, T, n, vols, phases, cache) : nan
    err = isfinite(G) ? multiphase_lnf_err(lnf) : nan
    if !(isfinite(G) && isfinite(err))
        verbose && @info "multiphase_newton!: invalid start (every amount must be positive and every value finite)"
        return (converged = false, lnf_err = nan, iters = 0)
    end
    n_t, lnf_t, vols_t = similar(n), similar(lnf), similar(vols_cur)
    J = Array{TT, 3}(undef, nc, nc, F)
    #rounding level of G relative to its size (about 1e-12 for PC-SAFT in Float64)
    ϵ = 4096*eps(TT)
    #below this lnf_err, a line search that finds no decrease of G is attributed to rounding (G flat near the solution)
    polish_tol = 100*sqrt(ϵ)
    #cap of the scaled ideal-solution diagonal of the Hessian
    Kcap = 1/sqrt(eps(TT))
    iters, polish, conv = 0, 0, false
    while true
        M = [argmax(view(n, i, :)) for i in 1:nc]
        multiphase_close_balance!(n, z, M)
        if err <= tol
            conv = true
            break
        end
        iters >= maxiter && break
        #gradient and Hessian in θᵢₖ = nᵢₖ/zᵢ, k ≠ Mᵢ
        multiphase_gibbs!(lnf, J, vols_cur, x, model, p, T, n, vols_cur, phases, cache)
        vars = [(i, k) for i in 1:nc for k in 1:F if k != M[i]]
        nv = length(vars)
        g, d, s, H = Vector{TT}(undef, nv), Vector{TT}(undef, nv), Vector{TT}(undef, nv), Matrix{TT}(undef, nv, nv)
        for (a, (i, k)) in enumerate(vars)
            g[a] = z[i]*(lnf[i, k] - lnf[i, M[i]])
        end
        for (b, (j, m)) in enumerate(vars), (a, (i, k)) in enumerate(vars)
            Mi, Mj = M[i], M[j]
            h = zero(TT)
            k == m && (h += J[i, j, k])
            k == Mj && (h -= J[i, j, k])
            Mi == Mj && (h += J[i, j, Mi])
            Mi == m && (h -= J[i, j, Mi])
            H[a, b] = z[i]*z[j]*h
        end
        if !(all(isfinite, g) && all(isfinite, H))
            verbose && @info "multiphase_newton!: non-finite gradient or Hessian"
            break
        end
        #Newton step on the scaled system, modified Cholesky factorization
        for (a, (i, k)) in enumerate(vars)
            s[a] = min(one(TT), sqrt(Kcap/(z[i]*(1/n[i, k] + 1/n[i, M[i]]))))/sqrt(z[i])
        end
        H .= s .* H .* transpose(s)
        d .= .-s .* g
        NLSolvers.positive_linsolve(d, H, d)
        d .= s .* d
        gd = dot(g, d)
        if !(gd < 0)
            verbose && @info "multiphase_newton!: not a descent direction (gᵀd = $gd)"
            break
        end
        #longest step α ≤ 1 that keeps every amount positive (0.99 of the distance to a bound)
        αmax = one(TT)
        Δ = zeros(TT, nc)
        for (a, (i, k)) in enumerate(vars)
            d[a] < 0 && (αmax = min(αmax, 0.99*n[i, k]/(-z[i]*d[a])))
            Δ[i] += d[a]
        end
        for i in 1:nc
            Δ[i] > 0 && (αmax = min(αmax, 0.99*n[i, M[i]]/(z[i]*Δ[i])))
        end
        #Armijo backtracking on G over the steps whose predicted decrease is above the rounding level of G. A full step
        #whose predicted decrease is below it, and up to 3 full steps after a line search that found no decrease with
        #lnf_err < polish_tol, are judged by lnf_err instead, with G not allowed to rise above its rounding level.
        noise = ϵ*(S + abs(G))
        kind = polish > 0 ? :polish : (-αmax*gd > noise ? :linesearch : :noise)
        α, tries, accepted, G_t = αmax, 0, false, nan
        while !(kind == :polish && polish >= 3)
            copyto!(n_t, n)
            for (a, (i, k)) in enumerate(vars)
                n_t[i, k] += α*z[i]*d[a]
            end
            multiphase_close_balance!(n_t, z, M)
            G_t = all(>(0), n_t) ? multiphase_gibbs!(lnf_t, nothing, vols_t, x, model, p, T, n_t, vols_cur, phases, cache) : nan
            if kind != :linesearch
                accepted = isfinite(G_t) && G_t <= G + noise && multiphase_lnf_err(lnf_t) < err
                break
            end
            accepted = isfinite(G_t) && G_t <= G + 1e-4*α*gd && G_t < G
            accepted && break
            α /= 2
            tries += 1
            tries <= 30 && -α*gd > noise && continue
            err < polish_tol || break
            kind, α = :polish, αmax
        end
        if !accepted
            verbose && @info "multiphase_newton!: no step accepted ($kind), max|Δln f| = $err"
            break
        end
        kind == :polish && (polish += 1)
        n, n_t = n_t, n
        lnf, lnf_t = lnf_t, lnf
        vols_cur, vols_t = vols_t, vols_cur
        G = G_t
        err = multiphase_lnf_err(lnf)
        iters += 1
        verbose && @info "multiphase_newton!: step $iters ($kind), G = $G, max|Δln f| = $err"
    end
    for k in 1:F
        Nk = sum(view(n, :, k))
        comps[k] .= view(n, :, k) ./ Nk
        β[k] = Nk
        vols[k] = vols_cur[k]
    end
    verbose && @info "multiphase_newton!: $(conv ? "converged" : "not converged"), $iters steps, max|Δln f| = $err"
    return (converged = conv, lnf_err = err, iters = iters)
end

#nᵢ,Mᵢ = zᵢ − Σ_{k≠Mᵢ} nᵢₖ
function multiphase_close_balance!(n, z, M)
    for i in axes(n, 1)
        s = zero(eltype(n))
        for k in axes(n, 2)
            k == M[i] || (s += n[i, k])
        end
        n[i, M[i]] = z[i] - s
    end
    return n
end

#the largest difference of ln f̂ᵢ between two phases; NaN if a value is not finite
function multiphase_lnf_err(lnf)
    err = zero(eltype(lnf))
    for i in axes(lnf, 1)
        lo, hi = extrema(view(lnf, i, :))
        isfinite(lo) && isfinite(hi) || return zero(err)/zero(err)
        err = max(err, hi - lo)
    end
    return err
end

#=
G = Σₖ Σᵢ nᵢₖ ln f̂ᵢₖ of the phases with the mole numbers n (nc × F). Writes ln f̂ᵢₖ = ln xᵢₖ + ln φᵢₖ to lnf and the
volumes to vols_new, solved from vols (from the root phases[k] alone if that fails). With J (nc × nc × F), also writes
Jₖ[i,j] = ∂ln f̂ᵢₖ/∂nⱼₖ = (δᵢⱼ/xᵢₖ − 1 + ∂ln φᵢₖ/∂nⱼ)/Nₖ. x is a work vector.
=#
function multiphase_gibbs!(lnf, J, vols_new, x, model, p, T, n, vols, phases, cache)
    G = zero(eltype(lnf))
    for k in axes(n, 2)
        Nk = sum(view(n, :, k))
        x .= view(n, :, k) ./ Nk
        if J === nothing
            lnϕ, v = modified_lnϕ(model, p, T, x, cache; phase = phases[k], vol0 = vols[k])
        else
            lnϕ, ∂lnϕ∂n, v = modified_∂lnϕ∂n(model, p, T, x, cache; phase = phases[k], vol0 = vols[k])
            if isnan(v)
                lnϕ, ∂lnϕ∂n, v = modified_∂lnϕ∂n(model, p, T, x, cache; phase = phases[k])
            end
            for j in eachindex(x), i in 1:j
                Jij = (∂lnϕ∂n[i, j] + ∂lnϕ∂n[j, i])/2 - 1
                i == j && (Jij += 1/x[i])
                J[i, j, k] = J[j, i, k] = Jij/Nk
            end
        end
        for i in eachindex(x)
            lnf[i, k] = log(x[i]) + lnϕ[i]
            G += n[i, k]*lnf[i, k]
        end
        vols_new[k] = v
    end
    return G
end
