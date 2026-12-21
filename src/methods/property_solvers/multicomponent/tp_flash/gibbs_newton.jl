#=
F-phase Gibbs-energy minimisation in mole numbers with a dependent phase per component. `MichelsenTPFlash` uses it with
F = 2 as its second-order stage. The removal of phases (`merge`), the collapse exit (`collapse_tol`) and the BFGS mode
(`second_order = false`) are used only with F > 2 or are not used by `MichelsenTPFlash`; they are marked below.

Objective (M&M 2007, ch. 11, eq. (27), p. 289), at fixed T and p:

    G = Σₖ Σᵢ nᵢₖ ln f̂ᵢₖ,   ln f̂ᵢₖ = ln xᵢₖ + ln φᵢₖ,  xᵢₖ = nᵢₖ/Nₖ, Nₖ = Σᵢ nᵢₖ

(ln p is dropped: Σₖ nᵢₖ = zᵢ is fixed). The material balance eliminates the amounts of one phase per component. With
the same eliminated phase F for every component (M&M eqs. (28)-(30), pp. 289-290), nᵢF is a small difference of large
numbers for a component that phase F hardly holds, and the ideal-solution part of the Hessian has large elements 1/nᵢF
(M&M p. 290). Michelsen (1982b) eliminates instead, for each component i, the phase holding most of it:

    Mᵢ = argmaxₖ nᵢₖ,  nᵢ,Mᵢ = zᵢ − Σ_{k≠Mᵢ} nᵢₖ         M82b eqs. (15), (18), p. 30; M&M eq. (31), p. 290; Hammer eq. (31), p. 5

with the scaled variables θᵢₖ = nᵢₖ/zᵢ, k ≠ Mᵢ (M82b eq. (14); M&M eq. (32)). With Jₖ[i,j] = ∂ln f̂ᵢₖ/∂nⱼₖ =
(δᵢⱼ/xᵢₖ − 1 + ∂ln φᵢₖ/∂nⱼ)/Nₖ at fixed T, p:

    gᵢₖ = ∂G/∂θᵢₖ = zᵢ (ln f̂ᵢₖ − ln f̂ᵢ,Mᵢ)                                                      M82b eq. (16)
    H[(i,k),(j,m)] = zᵢ zⱼ [(δₖₘ − δₖ,Mⱼ) Jₖ[i,j] + (δMᵢ,Mⱼ − δMᵢ,ₘ) J_Mᵢ[i,j]]                      M82b eq. (17)

(M&M eqs. (29), (30) for a common eliminated phase). Minimisation by Murray's method (M82b p. 29; M&M p. 290): Newton
steps with a modified Cholesky factorization of the Hessian (NLSolvers.positive_linsolve), which makes it positive
definite where it is not, so that the step is a descent direction; a step is accepted only if G decreases (M82b p. 29).
Removal of phases, only with F > 2 (M82b p. 30, "Removal of phases"; Hammer §2.5.1, p. 6): before each Hessian
evaluation, the phase present in the smallest amount is combined with another phase if that lowers G.

Beyond the sources (the safeguards of the second-order stage of MichelsenTPFlash, and choices made here):
- the Newton system is scaled and solved by michelsen_scaled_linsolve! (the scale only changes which pivots the
  modified factorization replaces, not an unmodified Newton step). The scale is sqrt(zᵢ) on mole numbers
  (michelsen_newton_scaling), i.e. zᵢ^(−1/2) on θᵢₖ, capped where the ideal-solution diagonal of H in these units,
  1/θᵢₖ + 1/θᵢ,Mᵢ, exceeds K = 1e8: dᵢₖ = zᵢ^(−1/2)·min(1, sqrt(K/(1/θᵢₖ + 1/θᵢ,Mᵢ))), recomputed at every iterate
  (multiphase_newton_scaling!). Without sqrt(zᵢ), the rows of a trace component of the feed are of order zᵢ, below the
  pivot tolerance 10·nv·eps·max|A| of the factorization, and its fugacities are not equalised. Without the cap, a
  component present in a phase in trace amounts (nᵢₖ ≪ zᵢ, e.g. a hydrocarbon at 1e-16 in water) has a scaled
  diagonal zᵢ/nᵢₖ that raises that tolerance above the pivots of the major components, which are then replaced. K is
  a choice made here: K = 1e2 to 1e12 gave the same results on a set of three-phase test states (traces down to
  2e-19 in a phase, incipient phases down to β = 1e-8, a feed trace at 1e-15), all at least as good as the uncapped
  scale; 1e8 caps only amounts below about 1e-8·zᵢ and keeps the tolerance near 2e-5 or less up to 100 variables;
- steps stay inside nᵢₖ ≥ 0 (θᵢₖ ≥ 0 and Σ_{k≠Mᵢ} θᵢₖ ≤ 1), at 0.99 of the distance to a bound (as BoundedLineSearch);
- G is evaluated to a noise of about 1e-12·(1 + |G|) at most. The line search (Armijo, strict decrease) only tries
  steps with a predicted decrease α|gᵀd| above it. A full step with a predicted decrease below it (near convergence,
  or a correction of trace amounts that G cannot see) is judged by max|Δln f| instead: it is kept only if it lowers
  max|Δln f| and raises G by at most the noise, the acceptance rule of michelsen_newton_polish!;
- when the line search fails with g_abstol < max|Δln f| < 1e-4: at most 3 more full steps with that rule (the polish
  of the two-phase stage);
- second_order = false (not used by MichelsenTPFlash with its default Newton stage): a BFGS approximation of the Hessian (Nocedal & Wright 2006, eq. (6.19)), started from its
  ideal-solution part (∂ln φ/∂n = 0 in Jₖ), restarted from it when the dependent phases change or when its line
  search fails above the polish range, and not updated when sᵀy ≤ 1e-12·|s|·|y|;
- removal of phases (merge = true; F > 2 only) only with more than two phases (M82b: "with more than two phases present"); a phase
  that coincides with another (max|xₐ − x_b| ≤ 1e-6 and |vₐ/v_b − 1| ≤ 1e-6) is combined with it first, since
  combining two identical phases leaves G unchanged; otherwise the smallest phase goes into the phase for which G
  decreases most, if by more than the noise.
=#

"""
    multiphase_dependent_phase(n::AbstractMatrix) -> Vector{Int}

Dependent phase of each component in the F-phase Gibbs-energy minimisation (`multiphase_newton!`): `M[i]` is the
phase holding most of component `i`, `Mᵢ = argmaxₖ nᵢₖ` (ties: the lowest `k`) [1, eqs. 15, 18], [2, eq. 31],
[3, eq. 31]. `n` is the `nc × F` matrix of mole numbers.

## References
1. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4). Eqs. (15), (18), p. 30.
2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4. Chapter 11, eq. (31), p. 290.
3. Hammer, M. (2025, January 03). Thermodynamic equilibrium algorithms - Reimplemented in a new framework. Thermotools memo, Trondheim. <https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf>. Section 2.5, eq. (31), p. 5.
"""
function multiphase_dependent_phase(n::AbstractMatrix)
    nc, F = size(n)
    M = Vector{Int}(undef, nc)
    for i in 1:nc
        kmax = 1
        for k in 2:F
            n[i,k] > n[i,kmax] && (kmax = k)
        end
        M[i] = kmax
    end
    return M
end

"""
    multiphase_variables(M::AbstractVector{Int}, F::Int) -> Vector{Tuple{Int,Int}}

The independent variables of the F-phase Gibbs-energy minimisation with the dependent phases `M`
(`multiphase_dependent_phase`): the pairs `(i, k)` with `k ≠ M[i]`, ordered by component `i = 1..nc`, then by phase
`k = 1..F`. This is the order of the gradient and the Hessian of `multiphase_gibbs_gh`.
"""
function multiphase_variables(M::AbstractVector{Int}, F::Int)
    vars = Tuple{Int,Int}[]
    sizehint!(vars, length(M)*max(F - 1, 0))
    for i in eachindex(M), k in 1:F
        k == M[i] || push!(vars, (i, k))
    end
    return vars
end

"""
    multiphase_gibbs_gh(model, p, T, z, n::AbstractMatrix, vols, phases, M; cache = nothing) -> (G, g, H, lnf, vols_new)

Gibbs energy `G = Σₖ Σᵢ nᵢₖ ln f̂ᵢₖ` (`ln f̂ᵢₖ = ln xᵢₖ + ln φᵢₖ`, `ln p` dropped) of the `F` phases with the mole numbers
`n` (`nc × F`) [2, eq. 27], with its gradient `g` and Hessian `H` in the scaled variables `θᵢₖ = nᵢₖ/zᵢ`, `k ≠ M[i]`,
in the order of `multiphase_variables(M, F)` [1, eqs. 14-18], [2, eqs. 29-32]:

    gᵢₖ = zᵢ (ln f̂ᵢₖ − ln f̂ᵢ,Mᵢ)
    H[(i,k),(j,m)] = zᵢ zⱼ [(δₖₘ − δₖ,Mⱼ) Jₖ[i,j] + (δMᵢ,Mⱼ − δMᵢ,ₘ) J_Mᵢ[i,j]],  Jₖ[i,j] = (δᵢⱼ/xᵢₖ − 1 + ∂ln φᵢₖ/∂nⱼ)/Nₖ

(unscaled: the scaling of the Newton system is applied by `multiphase_newton!`). The phase volumes are solved at the
compositions `xₖ = nₖ/Nₖ`, starting from `vols[k]` (from the root `phases[k]` if that fails); `lnf` is the `nc × F`
matrix of `ln f̂ᵢₖ` and `vols_new` the solved volumes. `cache`: a `∂lnϕ_cache` of the model, or `nothing` (one is then
built here). `n` is used as given: its columns need not satisfy the material balance of `z`.

## References
1. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4). Eqs. (14)-(18), p. 30.
2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4. Chapter 11, eqs. (27)-(32), pp. 289-290.
"""
function multiphase_gibbs_gh(model, p, T, z, n::AbstractMatrix, vols, phases, M; cache = nothing)
    nc, F = size(n)
    TT = multiphase_newton_eltype(model, p, T, z, n, vols)
    lnf = Matrix{TT}(undef, nc, F)
    J = Array{TT,3}(undef, nc, nc, F)
    vols_new = Vector{TT}(undef, F)
    x = Vector{TT}(undef, nc)
    #a cache is always used: the second derivatives without one (cache = nothing) are not available for every model
    _cache = cache === nothing ? ∂lnϕ_cache(model, p, T, x .= view(n, :, 1) ./ sum(view(n, :, 1)), Val{false}()) : cache
    G = zero(TT)
    for k in 1:F
        Gk, vk = multiphase_phase_lnf_J!(view(lnf, :, k), view(J, :, :, k), x, model, p, T, view(n, :, k), vols[k], phases[k], _cache)
        G += Gk
        vols_new[k] = vk
    end
    vars = multiphase_variables(M, F)
    g = multiphase_gradient!(Vector{TT}(undef, length(vars)), lnf, z, M, vars)
    H = multiphase_hessian!(Matrix{TT}(undef, length(vars), length(vars)), J, z, M, vars)
    return G, g, H, lnf, vols_new
end

"""
    multiphase_newton!(model, p, T, z, comps, β, vols, phases; g_abstol = 1e-10, maxiter = 100, second_order = true, merge = false,
                       collapse_tol = nothing, verbose = false) -> (converged::Bool, lnf_err, iters::Int)

Equilibrium of `F = length(β)` phases at fixed `T` and `p` by minimisation of the Gibbs energy in the mole numbers
`nᵢₖ = βₖ xᵢₖ`, with the dependent phase of each component in the phase holding most of it and scaled variables
`θᵢₖ = nᵢₖ/zᵢ` [1, pp. 29-30, eqs. 14-18], [2, eqs. 27-32, pp. 289-290], [3, eq. 31]. `comps[k]`, `β[k]`, `vols[k]` and
`phases[k]` are the composition, fraction, volume and volume root (`:liquid`, `:vapour`, `:unknown`) of phase `k`.
`z` is the feed (every `zᵢ > 0`); every phase needs `βₖ > 0` and `xᵢₖ > 0` for every component.

On entry the dependent amounts are set from the material balance, `nᵢ,Mᵢ = zᵢ − Σ_{k≠Mᵢ} nᵢₖ`, so the balance is
exact (to rounding) at every iterate. Each iteration (`multiphase_dependent_phase`, `multiphase_gibbs_gh`):
- with a number `collapse_tol` (default `nothing`: no such exit; for F > 2, not used by `MichelsenTPFlash`), a collapse exit: if the amount `Nₖ` of a phase is
  below `collapse_tol·Σz`, the iteration stops, that phase is returned with `βₖ = 0` (its composition that of the last
  iterate, `nₖ/Nₖ`; it stays in the vectors) and `converged` and `lnf_err` are those of the other phases. A phase that
  is not part of the equilibrium otherwise shrinks by a factor of about 100 per step (the step bound below) without
  converging, and combining it with another phase (`merge`) changes G by less than the noise once it is small, so
  it would run to `maxiter`. Dropping its amounts changes the material balance by less than `collapse_tol·Σz`;
- with `merge = true` and more than two phases (F > 2 only), removal of a phase [1, p. 30], [3, §2.5.1]: a phase that coincides
  with another (`max|xₐ − x_b| ≤ 1e-6` and `|vₐ/v_b − 1| ≤ 1e-6`) is combined with it; otherwise the phase present in
  the smallest amount is combined with the other phase for which that lowers G most, if it lowers G by more than
  `1e-12·(1 + |G|)` (the volume of the combined phase solved from that phase's volume and root). The calculation
  continues with one phase less;
- convergence: `lnf_err ≤ g_abstol`, with `lnf_err = maxᵢ (maxₖ ln f̂ᵢₖ − minₖ ln f̂ᵢₖ)`, the largest difference of
  `ln f̂ᵢ` between two phases (at volumes solved at the compositions; it bounds `|gᵢₖ|/zᵢ`);
- direction: Newton with the modified Cholesky factorization of the Hessian (`NLSolvers.positive_linsolve`), Murray's
  method [1, p. 29], [2, p. 290], [4]. The Newton system is scaled by `zᵢ^(−1/2)` on `θᵢₖ` (`sqrt(zᵢ)` on mole numbers,
  `michelsen_newton_scaling`), capped where the ideal-solution diagonal `1/θᵢₖ + 1/θᵢ,Mᵢ` exceeds `1e8` (a trace in a
  phase), recomputed at every iterate and applied by `michelsen_scaled_linsolve!`. With `second_order = false`,
  a BFGS approximation of the Hessian [5, eq. 6.19], started from its ideal-solution part (`∂ln φ/∂n = 0`), restarted
  from it when the dependent phases change or its line search fails (outside the polish below), and not updated when
  `sᵀy ≤ 1e-12·|s|·|y|`. `second_order = false` may not converge when the amount of a component in a phase is below
  about 1e-15: the secant model cannot follow the ideal curvature `1/nᵢₖ` of a trace that moves by orders of
  magnitude. Such failures return `converged = false`;
- step: at most 1, and at most 0.99 of the distance to the bounds `nᵢₖ ≥ 0` (all phases); then Armijo backtracking on
  G with a strict decrease (`G(α) ≤ G + 1e-4 α gᵀd` and `G(α) < G`, at most 30 halvings): only steps that lower G are
  accepted [1, p. 29]. Only steps with a predicted decrease `α|gᵀd|` above the evaluation noise of G,
  `1e-12·(1 + |G|)`, are tried. A full step whose predicted decrease is below that noise cannot be judged by G: it is
  kept only if it lowers `lnf_err` and raises G by at most the noise (otherwise the iteration stops);
- if the line search fails with `g_abstol < lnf_err < 1e-4` (G flat to its evaluation noise): at most 3 more full
  steps, each kept only if it lowers `lnf_err` and raises G by at most the noise (as the polish of the second-order
  stage of `MichelsenTPFlash`).

Returns `(converged, lnf_err, iters)`: `lnf_err` at the returned state and `iters` the number of accepted steps. On
return, `comps`, `β` (`βₖ = Nₖ`, so `sum(β) = sum(z)`) and `vols` hold the last accepted iterate (a phase that left at
the collapse exit with `βₖ = 0`); with `merge = true` the four vectors may have been shortened (they must be
resizable; `comps[k]` is written in place, so a composition vector still in `comps` on return belongs to the same phase
as on entry). Phase labels are not changed otherwise. A failure
(`maxiter` steps, a line search or a full step that is not accepted, a direction that is not a descent direction,
non-finite values) returns `converged = false` and does not throw. An invalid start (a non-positive or non-finite
`zᵢ`, a non-positive `βₖ` or `xᵢₖ`, non-finite values, or a material balance that leaves a dependent amount
non-positive) returns `converged = false` with `lnf_err = NaN` and `iters = 0`, and leaves the inputs unchanged.

## References
1. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4). Pp. 29-30, eqs. (14)-(18), "Removal of phases".
2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4. Chapter 11, eqs. (27)-(32), pp. 289-290.
3. Hammer, M. (2025, January 03). Thermodynamic equilibrium algorithms - Reimplemented in a new framework. Thermotools memo, Trondheim. <https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf>. Section 2.5, eq. (31), p. 5; section 2.5.1, p. 6.
4. Holy, T. PositiveFactorizations.jl: positive definite factorization of a symmetric matrix by modifying the diagonal of its LDLᵀ factorization (modified Cholesky). <https://github.com/timholy/PositiveFactorizations.jl>
5. Nocedal, J., & Wright, S.J. (2006). Numerical Optimization, 2nd ed. Springer, New York. [doi:10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5)
"""
function multiphase_newton!(model, p, T, z, comps, β, vols, phases; g_abstol = 1e-10, maxiter = 100, second_order = true, merge = false,
                            collapse_tol = nothing, verbose = false)
    nc, F = length(z), length(β)
    (length(comps) == F && length(vols) == F && length(phases) == F) ||
        throw(DimensionMismatch("multiphase_newton!: $(length(comps)) compositions, $F fractions, $(length(vols)) volumes and $(length(phases)) phase labels"))
    TT = multiphase_newton_eltype(model, p, T, z, β, vols, comps)
    nan = zero(TT)/zero(TT)
    #start: nᵢₖ = βₖxᵢₖ, the dependent amounts from the material balance
    n = Matrix{TT}(undef, nc, F)
    for k in 1:F, i in 1:nc
        n[i,k] = β[k]*comps[k][i]
    end
    valid = all(zi -> zi > 0 && isfinite(zi), z) && all(isfinite, n)
    if valid
        multiphase_close_balance!(n, z, multiphase_dependent_phase(n))
        valid = all(>(0), n)
    end
    if !valid
        verbose && @info "multiphase_newton!: invalid start (zᵢ, βₖ and xᵢₖ must be positive and finite, and the material balance must leave every dependent amount positive)"
        return (converged = false, lnf_err = nan, iters = 0)
    end
    x = Vector{TT}(undef, nc)
    cache = ∂lnϕ_cache(model, p, T, x .= view(n, :, 1) ./ sum(view(n, :, 1)), Val{false}())
    vols_cur = Vector{TT}(undef, F)
    lnf = Matrix{TT}(undef, nc, F)
    G = multiphase_state_lnf!(lnf, vols_cur, x, model, p, T, n, vols, phases, cache)
    err = multiphase_lnf_err(lnf)
    if !(isfinite(G) && isfinite(err))
        verbose && @info "multiphase_newton!: non-finite Gibbs energy or fugacities at the start"
        return (converged = false, lnf_err = nan, iters = 0)
    end
    n_t, lnf_t, vols_t = similar(n), similar(lnf), similar(vols_cur)
    M, vars = Int[], Tuple{Int,Int}[]
    g, d, sθ = TT[], TT[], TT[]
    H, B = Matrix{TT}(undef, 0, 0), Matrix{TT}(undef, 0, 0)
    g_new, s_step, y_step, Bs = TT[], TT[], TT[], TT[]
    bfgs_fresh = true #B is the ideal-solution Hessian at the current point (no update since)
    iters = 0
    polish = 0 #polish steps taken; > 0: a line search has failed with g_abstol < max|Δln f| < 1e-4
    conv = false
    collapsed = 0 #the phase that left at the collapse exit (collapse_tol), 0 if none
    while true
        #collapse exit: a phase whose amount fell below collapse_tol·Σz leaves (β = 0 on return); convergence is judged on
        #the other phases
        if collapse_tol !== nothing && F >= 2
            s = argmin([sum(view(n, :, k)) for k in 1:F])
            Ns = sum(view(n, :, s))
            if Ns < collapse_tol*sum(z)
                collapsed = s
                err = multiphase_lnf_err(lnf[:, [k for k in 1:F if k != s]])
                conv = err <= g_abstol
                verbose && @info "multiphase_newton!: phase $s ($(phases[s]), amount $Ns) collapsed (below collapse_tol·Σz) after $iters steps, max|Δln f| of the other phases = $err"
                break
            end
        end
        #removal of phases before each Hessian evaluation (more than two phases)
        if merge && F > 2 && polish == 0
            mrg = multiphase_merge_candidate(model, p, T, n, vols_cur, lnf, G, phases, x, lnf_t, cache)
            if mrg !== nothing
                s, k = mrg
                verbose && @info "multiphase_newton!: phase $s ($(phases[s]), amount $(sum(view(n, :, s)))) combined with phase $k"
                view(n, :, k) .+= view(n, :, s)
                keep = [j for j in 1:F if j != s]
                n, vols_cur = n[:, keep], vols_cur[keep]
                deleteat!(comps, s); deleteat!(β, s); deleteat!(vols, s); deleteat!(phases, s)
                F -= 1
                lnf = Matrix{TT}(undef, nc, F)
                n_t, lnf_t, vols_t = similar(n), similar(lnf), similar(vols_cur)
                G = multiphase_state_lnf!(lnf, vols_cur, x, model, p, T, n, vols_cur, phases, cache)
                err = multiphase_lnf_err(lnf)
                empty!(M) #new variables
                if !(isfinite(G) && isfinite(err))
                    verbose && @info "multiphase_newton!: non-finite Gibbs energy or fugacities after combining two phases"
                    break
                end
                continue
            end
        end
        #dependent phases and variables
        Mnew = multiphase_dependent_phase(n)
        if Mnew != M
            M = Mnew
            vars = multiphase_variables(M, F)
            nv = length(vars)
            g, d, g_new, s_step, y_step, Bs = zeros(TT, nv), zeros(TT, nv), zeros(TT, nv), zeros(TT, nv), zeros(TT, nv), zeros(TT, nv)
            sθ = zeros(TT, nv)
            H, B = zeros(TT, nv, nv), zeros(TT, nv, nv)
            second_order || multiphase_ideal_hessian!(B, n, z, M, vars)
            bfgs_fresh = true
        end
        multiphase_close_balance!(n, z, M)
        #convergence (at the fugacities of the last evaluation, at this point)
        if err <= g_abstol
            conv = true
            break
        end
        if iters >= maxiter
            verbose && @info "multiphase_newton!: $maxiter iterations, max|Δln f| = $err"
            break
        end
        #direction: modified Cholesky (or BFGS) on the scaled system
        if second_order
            _, gh, Hh, _, _ = multiphase_gibbs_gh(model, p, T, z, n, vols_cur, phases, M; cache)
            g .= gh
            H .= Hh
        else
            multiphase_gradient!(g, lnf, z, M, vars)
            H .= B
        end
        if !(all(isfinite, g) && all(isfinite, H))
            verbose && @info "multiphase_newton!: non-finite gradient or Hessian"
            break
        end
        d .= .-g
        multiphase_newton_scaling!(sθ, z, n, M, vars)
        michelsen_scaled_linsolve!(d, H, d, sθ)
        gd = dot(g, d)
        if !(gd < 0)
            verbose && @info "multiphase_newton!: not a descent direction (gᵀd = $gd), max|Δln f| = $err"
            break
        end
        αmax = multiphase_step_bound(n, d, z, M, vars)
        #the evaluation noise of G: a step whose predicted change of G is below it cannot be judged by G
        noise = 1e-12*(1 + abs(G))
        kind = polish > 0 ? :polish : (-αmax*gd > noise ? :linesearch : :noise)
        if kind == :linesearch
            #Armijo backtracking on G with a strict decrease, over the steps with a predicted decrease above the noise
            accepted, α = false, αmax
            for _ in 0:30
                -α*gd > noise || break
                G_t = multiphase_trial_state!(n_t, lnf_t, vols_t, x, model, p, T, z, n, d, α, M, vars, vols_cur, phases, cache)
                if isfinite(G_t) && G_t <= G + 1e-4*α*gd && G_t < G
                    accepted = true
                    G = G_t
                    break
                end
                α /= 2
            end
            if accepted
                s_step .= α .* d
            elseif g_abstol < err < 1e-4
                kind = :polish #from here on, polish steps only
            elseif !second_order && !bfgs_fresh
                #restart BFGS from the ideal-solution Hessian at this point
                verbose && @info "multiphase_newton!: BFGS line search failed, restart from the ideal-solution Hessian"
                multiphase_ideal_hessian!(B, n, z, M, vars)
                bfgs_fresh = true
                continue
            else
                verbose && @info "multiphase_newton!: the line search found no decrease of the Gibbs energy, max|Δln f| = $err"
                break
            end
        end
        if kind != :linesearch
            #full step judged by max|Δln f|, with G guarded at its noise level: a polish step (after a failed line
            #search, at most 3), or a step whose predicted change of G is below the noise
            if kind == :polish && polish >= 3
                verbose && @info "multiphase_newton!: 3 polish steps, max|Δln f| = $err"
                break
            end
            G_t = multiphase_trial_state!(n_t, lnf_t, vols_t, x, model, p, T, z, n, d, αmax, M, vars, vols_cur, phases, cache)
            err_t = multiphase_lnf_err(lnf_t)
            if !(err_t < err) || !(isfinite(G_t) && G_t <= G + noise)
                verbose && @info "multiphase_newton!: $kind step rejected (max|Δln f| $err -> $err_t, ΔG = $(G_t - G))"
                break
            end
            kind == :polish && (polish += 1)
            G = G_t
            s_step .= αmax .* d
        end
        #accept the step
        if !second_order
            multiphase_gradient!(g_new, lnf_t, z, M, vars)
            y_step .= g_new .- g
            sy = dot(s_step, y_step)
            if sy > 1e-12*norm(s_step)*norm(y_step)
                mul!(Bs, B, s_step)
                sBs = dot(s_step, Bs)
                for b in axes(B, 2), a in axes(B, 1)
                    B[a,b] += y_step[a]*y_step[b]/sy - Bs[a]*Bs[b]/sBs
                end
                bfgs_fresh = false
            end
        end
        n, n_t = n_t, n
        lnf, lnf_t = lnf_t, lnf
        vols_cur, vols_t = vols_t, vols_cur
        err = multiphase_lnf_err(lnf)
        iters += 1
        verbose && @info "multiphase_newton!: step $iters ($kind), G = $G, max|Δln f| = $err"
    end
    #output: the last accepted iterate
    for k in 1:F
        Nk = sum(view(n, :, k))
        comps[k] .= view(n, :, k) ./ Nk
        β[k] = Nk
        vols[k] = vols_cur[k]
    end
    collapsed == 0 || (β[collapsed] = 0)
    verbose && @info "multiphase_newton!: $(conv ? "converged" : "not converged"), $iters steps, $F phases, max|Δln f| = $err"
    return (converged = conv, lnf_err = err, iters = iters)
end

multiphase_newton_eltype(model, p, T, z, n::AbstractMatrix, vols) = float(Base.promote_eltype(model, p, T, z, n, vols))
multiphase_newton_eltype(model, p, T, z, β, vols, comps) = float(promote_type(Base.promote_eltype(model, p, T, z, β, vols), mapreduce(eltype, promote_type, comps)))

#nᵢ,Mᵢ = zᵢ − Σ_{k≠Mᵢ} nᵢₖ: the material balance, exact to rounding
function multiphase_close_balance!(n, z, M)
    nc, F = size(n)
    for i in 1:nc
        s = zero(eltype(n))
        for k in 1:F
            k == M[i] || (s += n[i,k])
        end
        n[i,M[i]] = z[i] - s
    end
    return n
end

#cap K of the scaled ideal-solution diagonal of the Newton system (multiphase_newton_scaling!)
const MULTIPHASE_NEWTON_SCALE_CAP = 1e8

#scale of the Newton system in θᵢₖ = nᵢₖ/zᵢ, into s: sqrt(zᵢ) on mole numbers (michelsen_newton_scaling), i.e. zᵢ^(−1/2)
#on θ, times min(1, sqrt(K/(1/θᵢₖ + 1/θᵢ,Mᵢ))). The ideal-solution diagonal of H, zᵢ(1/θᵢₖ + 1/θᵢ,Mᵢ), scales to
#min(1/θᵢₖ + 1/θᵢ,Mᵢ, K)
function multiphase_newton_scaling!(s, z, n, M, vars, K = MULTIPHASE_NEWTON_SCALE_CAP)
    sn = michelsen_newton_scaling(z)
    for (a, (i, k)) in enumerate(vars)
        h = z[i]*(1/n[i,k] + 1/n[i,M[i]])
        s[a] = sn[i]/z[i]*min(one(h), sqrt(K/h))
    end
    return s
end

#max|Δln f|: the largest difference of ln f̂ᵢ between two phases, over the components; NaN if a value is not finite
function multiphase_lnf_err(lnf)
    nc, F = size(lnf)
    err = zero(eltype(lnf))
    for i in 1:nc
        lo = hi = lnf[i,1]
        for k in 1:F
            v = lnf[i,k]
            isfinite(v) || return zero(err)/zero(err)
            lo, hi = min(lo, v), max(hi, v)
        end
        err = max(err, hi - lo)
    end
    return err
end

#gᵢₖ = zᵢ (ln f̂ᵢₖ − ln f̂ᵢ,Mᵢ)
function multiphase_gradient!(g, lnf, z, M, vars)
    for (a, (i, k)) in enumerate(vars)
        g[a] = z[i]*(lnf[i,k] - lnf[i,M[i]])
    end
    return g
end

#H[(i,k),(j,m)] = zᵢ zⱼ [(δₖₘ − δₖ,Mⱼ) Jₖ[i,j] + (δMᵢ,Mⱼ − δMᵢ,ₘ) J_Mᵢ[i,j]], J[i,j,k] = ∂ln f̂ᵢₖ/∂nⱼₖ
function multiphase_hessian!(H, J, z, M, vars)
    for (b, (j, m)) in enumerate(vars), (a, (i, k)) in enumerate(vars)
        Mi, Mj = M[i], M[j]
        h = zero(eltype(H))
        k == m && (h += J[i,j,k])
        k == Mj && (h -= J[i,j,k])
        Mi == Mj && (h += J[i,j,Mi])
        Mi == m && (h -= J[i,j,Mi])
        H[a,b] = z[i]*z[j]*h
    end
    return H
end

#the ideal-solution part of the Hessian (second_order = false only; not used by MichelsenTPFlash): Jₖ[i,j] = (δᵢⱼ/xᵢₖ − 1)/Nₖ = δᵢⱼ/nᵢₖ − 1/Nₖ
function multiphase_ideal_hessian!(H, n, z, M, vars)
    nc, F = size(n)
    J = Array{eltype(H),3}(undef, nc, nc, F)
    for k in 1:F
        Nk = sum(view(n, :, k))
        for j in 1:nc, i in 1:nc
            J[i,j,k] = (i == j ? 1/n[i,k] : zero(eltype(H))) - 1/Nk
        end
    end
    return multiphase_hessian!(H, J, z, M, vars)
end

#ln f̂ᵢₖ (into lnf_k) and the volume of one phase with the mole numbers n_k (volume from vol0, else from the root
#`phase`, as modified_lnϕ); returns (Σᵢ nᵢₖ ln f̂ᵢₖ, volume). x: scratch for the composition.
function multiphase_phase_lnf!(lnf_k, x, model, p, T, n_k, vol0, phase, cache)
    x .= n_k ./ sum(n_k)
    lnϕ, v = modified_lnϕ(model, p, T, x, cache; phase, vol0)
    Gk = zero(eltype(lnf_k))
    for i in eachindex(x)
        lnf_k[i] = log(x[i]) + lnϕ[i]
        iszero(n_k[i]) || (Gk += n_k[i]*lnf_k[i])
    end
    return Gk, v
end

#as multiphase_phase_lnf!, with J_k[i,j] = ∂ln f̂ᵢₖ/∂nⱼₖ = (δᵢⱼ/xᵢₖ − 1 + ∂ln φᵢₖ/∂nⱼ)/Nₖ (symmetrised)
function multiphase_phase_lnf_J!(lnf_k, J_k, x, model, p, T, n_k, vol0, phase, cache)
    Nk = sum(n_k)
    x .= n_k ./ Nk
    lnϕ, ∂lnϕ∂n, v = modified_∂lnϕ∂n(model, p, T, x, cache; phase, vol0)
    if isnan(v)
        lnϕ, ∂lnϕ∂n, v = modified_∂lnϕ∂n(model, p, T, x, cache; phase)
    end
    Gk = zero(eltype(lnf_k))
    for i in eachindex(x)
        lnf_k[i] = log(x[i]) + lnϕ[i]
        iszero(n_k[i]) || (Gk += n_k[i]*lnf_k[i])
    end
    for j in eachindex(x), i in 1:j
        Jij = (∂lnϕ∂n[i,j] + ∂lnϕ∂n[j,i])/2 - 1
        i == j && (Jij += 1/x[i])
        J_k[i,j] = J_k[j,i] = Jij/Nk
    end
    return Gk, v
end

#G and ln f̂ (lnf, nc × F) of the state n, volumes (into vols_new) solved from vols
function multiphase_state_lnf!(lnf, vols_new, x, model, p, T, n, vols, phases, cache)
    G = zero(eltype(lnf))
    for k in axes(n, 2)
        Gk, vk = multiphase_phase_lnf!(view(lnf, :, k), x, model, p, T, view(n, :, k), vols[k], phases[k], cache)
        G += Gk
        vols_new[k] = vk
    end
    return G
end

#the largest step α ≤ 1 along d (in θ) that keeps every amount non-negative (θᵢₖ ≥ 0 and Σ_{k≠Mᵢ} θᵢₖ ≤ 1), at 0.99 of
#the distance to a bound (as BoundedLineSearch)
function multiphase_step_bound(n, d, z, M, vars)
    α = one(eltype(d))
    nc = size(n, 1)
    D = zeros(eltype(d), nc)
    for (a, (i, k)) in enumerate(vars)
        d[a] < 0 && (α = min(α, 0.99*n[i,k]/(-z[i]*d[a])))
        D[i] += d[a]
    end
    for i in 1:nc
        D[i] > 0 && (α = min(α, 0.99*n[i,M[i]]/(z[i]*D[i])))
    end
    return α
end

#trial state n + α Δn(d) (the dependent amounts from the material balance) into n_t, with its ln f̂ and volumes;
#returns its G (NaN if an amount is not positive)
function multiphase_trial_state!(n_t, lnf_t, vols_t, x, model, p, T, z, n, d, α, M, vars, vols, phases, cache)
    copyto!(n_t, n)
    for (a, (i, k)) in enumerate(vars)
        n_t[i,k] = n[i,k] + α*z[i]*d[a]
    end
    multiphase_close_balance!(n_t, z, M)
    all(>(0), n_t) || return zero(eltype(lnf_t))/zero(eltype(lnf_t))
    return multiphase_state_lnf!(lnf_t, vols_t, x, model, p, T, n_t, vols, phases, cache)
end

#F > 2 only (removal of phases): max|xₐ − x_b| ≤ xtol and |vₐ/v_b − 1| ≤ vtol: the phases a and b coincide
function multiphase_coincide(xa, xb, va, vb; xtol = 1e-6, vtol = 1e-6)
    abs(va/vb - 1) <= vtol || return false
    for i in eachindex(xa)
        abs(xa[i] - xb[i]) <= xtol || return false
    end
    return true
end

#=
Removal of a phase, F > 2 only (M82b p. 30; Hammer §2.5.1, p. 6): (s, k), phase s to be combined with phase k, or nothing.
A pair of coinciding phases first (the smaller into the larger; combining them leaves G unchanged, so the test on G
cannot see them); otherwise the phase s with the smallest amount, combined with the phase k for which
G(nₖ + nₛ) − G(nₖ) − G(nₛ) is most negative, below −1e-12·(1 + |G|) (the volume of the combined phase solved from vₖ).
=#
function multiphase_merge_candidate(model, p, T, n, vols, lnf, G, phases, x, lnf_m, cache)
    nc, F = size(n)
    N = [sum(view(n, :, k)) for k in 1:F]
    for a in 1:F, b in (a + 1):F
        if multiphase_coincide(view(n, :, a) ./ N[a], view(n, :, b) ./ N[b], vols[a], vols[b])
            return N[a] < N[b] ? (a, b) : (b, a)
        end
    end
    s = argmin(N)
    Gs = dot(view(n, :, s), view(lnf, :, s))
    nm = similar(n, nc)
    best, ΔGbest = 0, -1e-12*(1 + abs(G))
    for k in 1:F
        k == s && continue
        nm .= view(n, :, k) .+ view(n, :, s)
        Gm, _ = multiphase_phase_lnf!(view(lnf_m, :, 1), x, model, p, T, nm, vols[k], phases[k], cache)
        ΔG = Gm - dot(view(n, :, k), view(lnf, :, k)) - Gs
        if ΔG < ΔGbest
            best, ΔGbest = k, ΔG
        end
    end
    return best == 0 ? nothing : (s, best)
end
