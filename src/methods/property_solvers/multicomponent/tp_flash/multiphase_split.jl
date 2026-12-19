#=
F-phase phase-split helpers shared by the multiphase flash methods.

Michelsen's multiphase Rachford-Rice (Michelsen & Mollerup (M&M) 2007, ch. 11, pp. 283-285; Hammer 2025, §2.5.2, p. 6):
the phase fractions β of F phases at fixed fugacity coefficients minimise the convex function

    Q(β) = Σₖ βₖ − Σᵢ zᵢ ln Eᵢ,   Eᵢ = Σₖ βₖ/φᵢₖ                    M&M eqs. (10), (11); Hammer eq. (32)

subject to βₖ ≥ 0. At the minimum (Kuhn-Tucker conditions), gₖ = ∂Q/∂βₖ = 0 for βₖ > 0 and gₖ ≥ 0 for βₖ = 0
(M&M eq. (12); Hammer eq. (35)), with the gradient and the Hessian

    gₖ  = 1 − Σᵢ zᵢ/(Eᵢ φᵢₖ)                                           M&M eq. (13); Hammer eq. (33)
    Hₖₗ = Σᵢ zᵢ/(Eᵢ² φᵢₖ φᵢₗ)                                          M&M eq. (17); Hammer eq. (34)

and the phase compositions yᵢₖ = zᵢ/(Eᵢ φᵢₖ) (M&M eq. (14)), which satisfy the material balance and equal fugacities
(M&M eqs. (15), (16)); gₖ is the deviation of their sum from 1. Solution procedure, M&M steps i-vi (p. 285):
  i.   Q at the initial estimate (eq. 10);
  ii.  gradient and Hessian (eqs. 13, 17), Newton step H Δβ = −g, step length α = 1, with 1e-10 added to the Hessian
       diagonal against its singularity when there are more phases than components;
  iii. if a new phase fraction would be negative, α < 1 such that exactly one phase fraction becomes zero;
  iv.  the step is halved until Q decreases; a phase fraction set to zero marks its phase inactive, with its gradient
       element and its row and column of the Hessian set to zero and 1 on the diagonal;
  v.   at convergence, an inactive phase with a negative gradient is reactivated, one phase at a time;
  vi.  the compositions from eq. (14).
The factors 1/φᵢₖ are shifted per component against overflow: cᵢ = maxₖ(−ln φᵢₖ), eᵢₖ = exp(−ln φᵢₖ − cᵢ) ∈ (0, 1],
Ẽᵢ = Σₖ βₖ eᵢₖ = Eᵢ exp(−cᵢ). With the ratios Rᵢₖ = eᵢₖ/Ẽᵢ = 1/(Eᵢ φᵢₖ) (formed once per iterate, against underflow of
eᵢₖeᵢₗ/Ẽᵢ²): gₖ = 1 − Σᵢ zᵢ Rᵢₖ, Hₖₗ = Σᵢ zᵢ Rᵢₖ Rᵢₗ, yᵢₖ = zᵢ Rᵢₖ and Q = Σₖ βₖ − Σᵢ zᵢ (cᵢ + ln Ẽᵢ).
Safeguards beyond M&M (in the docstring of multiphase_rachford_rice!): one more Newton step of the active phases before a
reactivation, a single-fraction Newton step for an entering phase that the full step would take out at once, steps
accepted when Q does not increase, and an exit on a step that changes nothing.
=#

"""
    multiphase_rachford_rice!(β, lnϕ, z; tol = 1e-10, maxiter = 100) -> (β, g, converged)

Phase fractions of `F = length(β)` phases with the fixed log fugacity coefficients `lnϕ[k]` (one vector per phase), for
the feed `z` (all `zᵢ > 0`, `sum(z) = 1`): the minimum of Michelsen's Q-function subject to `βₖ ≥ 0` [1, eqs. 10-12],
[2, eqs. 32, 35], by Newton's method on the active phases with a line search on Q [1, steps i-v, p. 285].

`β` is the initial point (`βₖ ≥ 0`, `sum(β) > 0`) and is overwritten with the solution. A phase with `βₖ = 0` on input
starts inactive. Returns `β`, the gradient `g` of Q at `β` (`gₖ = 1 − Σᵢ zᵢ/(Eᵢ φᵢₖ)` [1, eq. 13], [2, eq. 33], also
for the inactive phases) and `converged`. On convergence, the active phases have `abs(gₖ) ≤ tol` and the inactive ones
have `βₖ == 0` exactly and `gₖ ≥ -tol` [1, eq. 12], [2, eq. 35]. The test is on the gradient: `β` itself is determined
only to about `‖H⁻¹‖·tol`, which is much more than `tol` when the Hessian is ill-conditioned (nearly identical phases).

`converged` is `false` after `maxiter` Newton steps, when the factorization or the line search fails, or when a step
leaves `β` and the set of active phases unchanged; `β` is then the last iterate (`βₖ ≥ 0`, inactive phases at
`βₖ == 0`) and `g` its gradient. A `β` with a non-finite element, or without a positive element, returns `false` at once
(`g` NaN-filled; a non-finite `β` is returned unchanged).

Steps:
- shifted factors `eᵢₖ = exp(−ln φᵢₖ − cᵢ)`, `cᵢ = maxₖ(−ln φᵢₖ)`, and `Ẽᵢ = Σₖ βₖ eᵢₖ = Eᵢ exp(−cᵢ)` against
  overflow [1, eq. 11], [2, eq. 32];
- gradient [1, eq. 13], [2, eq. 33] and Hessian [1, eq. 17], [2, eq. 34], with `1e-10` added to the diagonal against
  its singularity when there are more phases than components [1, step ii];
- an inactive phase has a zero gradient element and a zero row and column of the Hessian with 1 on the diagonal
  [1, step iv]; Newton step `Δβ = −H⁻¹g` by Cholesky factorization [1, step ii];
- if an active `βₖ + Δβₖ < 0`, the step length is cut so that exactly one phase fraction becomes zero (the lowest index
  on ties) [1, step iii]; the step is halved until Q does not increase, which keeps every fraction positive
  [1, step iv]; a phase set to zero by the accepted cut step becomes inactive [1, step iv]. [1, step iv] accepts a step
  when a reduction of Q is observed; here a step with `ΔQ ≤ 0` is accepted, so that a cut to `α = 0` (an active phase at
  `βₖ = 0` with `Δβₖ < 0`) drops that phase. The change of Q is evaluated as
  `Q(β + αΔβ) − Q(β) = α Σₖ Δβₖ − Σᵢ zᵢ log1p(α Σₖ Δβₖ eᵢₖ / Ẽᵢ)` [1, eq. 10], without the cancellation of two
  nearly equal values of Q (for a component held almost entirely by a phase that leaves, the logarithm is taken of the
  new `Ẽᵢ`, summed directly);
- when the active phases are converged, the inactive phase with the most negative gradient below `-tol` is
  reactivated, one phase at a time, and the iteration continues [1, step v]. Before the reactivation, the active
  phases take one more Newton step, so that their residuals (up to `tol` at the convergence test) are small against the
  gradient of the entering phase: amplified by an ill-conditioned Hessian, they can otherwise turn the Newton step of
  the entering phase negative. That extra step is skipped when its line search finds no decrease (residuals at
  rounding level). If the step after the reactivation still has `Δβₖ ≤ 0` for the entering phase k (step
  iii would then give `α = 0` and take it out at once), the step is a Newton step in `βₖ` alone,
  `Δβₖ = −gₖ/Hₖₖ > 0`, which decreases Q (Q is convex, and `Hₖₖ` decreases along the step).

## References
1. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4. Chapter 11, eqs. (10)-(17), pp. 283-285.
2. Hammer, M. (2025, January 03). Thermodynamic equilibrium algorithms - Reimplemented in a new framework. Thermotools memo, Trondheim. <https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf>. Section 2.5.2, eqs. (32)-(35), p. 6.
"""
function multiphase_rachford_rice!(β::AbstractVector, lnϕ::AbstractVector{<:AbstractVector}, z::AbstractVector; tol = 1e-10, maxiter = 100)
    nc, F = length(z), length(β)
    length(lnϕ) == F || throw(DimensionMismatch("multiphase_rachford_rice!: $(length(lnϕ)) vectors of ln ϕ for $F phase fractions"))
    T = multiphase_rr_eltype(β, lnϕ, z)
    e = multiphase_rr_factors!(Matrix{T}(undef, nc, F), lnϕ)
    R = zeros(T, nc, F)
    Ẽ, rΔẼ = zeros(T, nc), zeros(T, nc)
    g, Δβ, βold = zeros(T, F), zeros(T, F), zeros(T, F)
    H = zeros(T, F, F)
    active, active_old = zeros(Bool, F), zeros(Bool, F)
    if !all(isfinite, β)
        fill!(g, T(NaN))
        return β, g, false
    end
    for k in 1:F
        if β[k] > 0
            active[k] = true
        else
            β[k] = 0 #a phase without a positive fraction starts inactive
        end
    end
    if !any(active)
        fill!(g, T(NaN))
        return β, g, false
    end
    steps = 0
    polished = false #the last step was the extra Newton step of the active phases before a reactivation
    while true
        multiphase_rr_gradient!(g, R, Ẽ, β, e, z)
        copyto!(βold, β)
        copyto!(active_old, active)
        #convergence of the active phases (the negated test is false for NaN)
        conv = true
        for k in 1:F
            active[k] && !(abs(g[k]) <= tol) && (conv = false)
        end
        entering, polish = 0, false
        if conv
            #step v: the inactive phase with the most negative gradient below -tol, one at a time
            kr = 0
            for k in 1:F
                !active[k] && g[k] < -tol && (kr == 0 || g[k] < g[kr]) && (kr = k)
            end
            kr == 0 && return β, g, true
            if polished
                active[kr] = true
                entering = kr
            else
                polish = true #first one more Newton step of the active phases
            end
        end
        steps >= maxiter && return β, g, false
        steps += 1
        #step ii: Hessian (eq. 17) with 1e-10 on the diagonal; step iv: inactive phases masked
        for l in 1:F, k in 1:l
            Hkl = zero(T)
            if active[k] && active[l]
                for i in 1:nc
                    Hkl += z[i]*R[i,k]*R[i,l]
                end
            end
            H[k,l] = Hkl
        end
        for k in 1:F
            H[k,k] += active[k] ? T(1e-10) : one(T)
            Δβ[k] = active[k] ? -g[k] : zero(T)
        end
        Hkk = entering == 0 ? one(T) : H[entering,entering]
        fact = cholesky!(Symmetric(H, :U), check = false)
        issuccess(fact) || return β, g, false
        ldiv!(fact, Δβ)
        for k in 1:F
            active[k] || (Δβ[k] = zero(T))
        end
        if entering != 0 && !(Δβ[entering] > 0)
            #the Newton step would take the entering phase out at once: a Newton step in its fraction alone
            fill!(Δβ, zero(T))
            Δβ[entering] = -g[entering]/Hkk
        end
        #step iii: cut the step so that exactly one phase fraction becomes zero
        α, kzero = one(T), 0
        for k in 1:F
            if active[k] && β[k] + Δβ[k] < 0
                αk = -β[k]/Δβ[k]
                if αk < α
                    α, kzero = αk, k
                end
            end
        end
        #step iv: halve the step while Q increases; ΔQ(α) = Q(β + αΔβ) − Q(β) from eq. 10
        ΣΔβ = sum(Δβ)
        for i in 1:nc
            s = zero(T)
            for k in 1:F
                s += Δβ[k]*R[i,k]
            end
            rΔẼ[i] = s
        end
        halvings = 0
        while !(multiphase_rr_ΔQ(α, ΣΔβ, rΔẼ, z, β, Δβ, active, kzero, e, Ẽ) <= 0)
            halvings += 1
            if halvings > 50
                polish || return β, g, false
                α, kzero = zero(T), 0 #the extra step before a reactivation is skipped (residuals at rounding level)
                break
            end
            α /= 2
            kzero = 0 #a halved step leaves every fraction positive
        end
        if α != 0
            for k in 1:F
                active[k] && (β[k] = max(β[k] + α*Δβ[k], zero(T))) #max: rounding on a tie of the cut
            end
        end
        if kzero != 0
            β[kzero] = 0
            active[kzero] = false
        end
        polished = polish
        #no progress: the next iterate would repeat this one (the extra step before a reactivation is exempt)
        !polish && β == βold && active == active_old && return β, g, false #g is the gradient at βold == β
    end
end

"""
    multiphase_rr_compositions!(comps, β, lnϕ, z) -> comps

Phase compositions of the multiphase Rachford-Rice solution `β` (`multiphase_rachford_rice!`):
`yᵢₖ = zᵢ/(Eᵢ φᵢₖ)` with `Eᵢ = Σₖ βₖ/φᵢₖ` [1, eq. 14, step vi], written into `comps[k]` and normalised to
`sum(comps[k]) = 1` (the sum before normalisation is `1 − gₖ` [1, eq. 13]; below 1 for an inactive phase [1, eq. 12]).
Uses the shifted factors of `multiphase_rachford_rice!`.

## References
1. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4. Chapter 11, eqs. (12)-(14), pp. 283-285.
"""
function multiphase_rr_compositions!(comps, β, lnϕ, z)
    nc, F = length(z), length(β)
    T = multiphase_rr_eltype(β, lnϕ, z)
    e = multiphase_rr_factors!(Matrix{T}(undef, nc, F), lnϕ)
    Ẽ = multiphase_rr_E!(zeros(T, nc), β, e)
    for k in 1:F
        yk = comps[k]
        for i in 1:nc
            yk[i] = z[i]*(e[i,k]/Ẽ[i])
        end
        yk ./= sum(yk)
    end
    return comps
end

multiphase_rr_eltype(β, lnϕ, z) = float(promote_type(eltype(β), eltype(z), mapreduce(eltype, promote_type, lnϕ)))

#shifted factors eᵢₖ = exp(−ln φᵢₖ − cᵢ) ∈ (0, 1], cᵢ = maxₖ(−ln φᵢₖ)
function multiphase_rr_factors!(e, lnϕ)
    nc, F = size(e)
    for i in 1:nc
        c = -lnϕ[1][i]
        for k in 2:F
            c = max(c, -lnϕ[k][i])
        end
        for k in 1:F
            e[i,k] = exp(-lnϕ[k][i] - c)
        end
    end
    return e
end

#Ẽᵢ = Σₖ βₖ eᵢₖ
function multiphase_rr_E!(Ẽ, β, e)
    nc, F = size(e)
    for i in 1:nc
        s = zero(eltype(Ẽ))
        for k in 1:F
            s += β[k]*e[i,k]
        end
        Ẽ[i] = s
    end
    return Ẽ
end

#Ẽ and the ratios Rᵢₖ = eᵢₖ/Ẽᵢ at β, and gₖ = 1 − Σᵢ zᵢ Rᵢₖ (eq. 13), for every phase
function multiphase_rr_gradient!(g, R, Ẽ, β, e, z)
    multiphase_rr_E!(Ẽ, β, e)
    nc, F = size(e)
    for k in 1:F
        s = zero(eltype(g))
        for i in 1:nc
            R[i,k] = e[i,k]/Ẽ[i]
            s += z[i]*R[i,k]
        end
        g[k] = 1 - s
    end
    return g
end

#Q(β + αΔβ) − Q(β) = α Σₖ Δβₖ − Σᵢ zᵢ ln(Ẽᵢ(β + αΔβ)/Ẽᵢ(β)) (eq. 10), with rᵢ = Σₖ Δβₖ Rᵢₖ:
#- log1p(α rᵢ) for α rᵢ ≥ −1/2: no cancellation of two nearly equal values for small steps;
#- below, Ẽᵢ(β + αΔβ) summed over the new fractions as the step sets them (the cut fraction kzero exactly 0): a phase
#  that holds nearly all of component i leaves, and 1 + α rᵢ would lose Ẽᵢ(β + αΔβ) to rounding. +Inf if it is 0.
function multiphase_rr_ΔQ(α, ΣΔβ, r, z, β, Δβ, active, kzero, e, Ẽ)
    ΔQ = α*ΣΔβ
    for i in eachindex(z)
        x = α*r[i]
        if x >= -0.5
            ΔQ -= z[i]*log1p(x)
        else
            Ẽnew = zero(ΔQ)
            for k in eachindex(β)
                (active[k] && k != kzero) || continue
                Ẽnew += max(β[k] + α*Δβ[k], zero(ΔQ))*e[i,k]
            end
            Ẽnew > 0 || return oftype(ΔQ, Inf)
            ΔQ -= z[i]*(log(Ẽnew) - log(Ẽ[i]))
        end
    end
    return ΔQ
end

#relative tolerance of the material balance of the F-phase solve and of its output gate (material_balance_rr_converged):
#sqrt(eps(Float64)) for every number type, as the fugacity tolerance MICHELSEN_LNF_TOL is. The default of
#material_balance_rr_converged, sqrt(eps) of the number type, is the same for Float64; for BigFloat (4e-39) it is out of
#reach of the successive substitution, which normalises its compositions to the tolerance of its Rachford-Rice
const MULTIPHASE_BALANCE_TOL = sqrt(eps(Float64))

"""
    multiphase_convergence(model, p, T, z, comps, β, vols, phases; lnf_tol = MICHELSEN_LNF_TOL, distinct = false)
        -> (failure::Union{Nothing,String}, lnf_only::Bool, vols_new::Vector)

Output gate of an F-phase flash result (`F = length(β)`): `comps[k]`, `β[k]`, `vols[k]` and `phases[k]` are the
composition, fraction, volume and volume root (`:liquid`, `:vapour`) of phase `k`, `z` the feed. The checks, in order:
- all phase fractions and compositions finite;
- `βₖ ≥ 0`;
- the material balance closes (`material_balance_rr_converged` with the vector of `β`, to the relative tolerance
  `MULTIPHASE_BALANCE_TOL`);
- every phase has a finite volume, solved at its composition starting from `vols[k]`, on the root of the phase identified
  at `vols[k]` (`michelsen_root_phase`; `phases[k]` where that fails, or if `vols[k]` is not finite): a cubic equation of
  state chooses its root by the phase, not by the starting volume;
- every component of the feed (`zᵢ > 0`) is present in every phase: `xᵢₖ = 0` exactly is not an equilibrium of an
  equation-of-state model (the fugacity of `i` in phase `k` is 0, in the other phases it is not);
- max over the phases `k ≥ 2` and the components present in phases 1 and `k` of `|ln fᵢ(k) − ln fᵢ(1)|` ≤ `lnf_tol`, at
  those volumes;
- with `distinct = true`, no two phases with a positive fraction coincide: for every pair `a < b` with `βₐ > 0` and
  `β_b > 0`, `multiphase_coincide` at its defaults (max |xᵢₐ − xᵢᵦ| ≤ 1e-6 and |vₐ/v_b − 1| ≤ 1e-6, at the solved
  volumes) is false. The first coinciding pair fails with "phases a and b coincide". Two identical phases satisfy every
  other check, so the output gates of the flashes ask for this one (a phase with a zero fraction, the incipient phase of
  a one-phase result, holds no amount and may equal another); with `distinct = false` (the default) it is not made.

`failure` is `nothing` if every check passed, otherwise the failed criterion as a message ("component i absent from
phase k" for an absent component). `lnf_only` is `true` exactly when every check passed except the fugacity checks (an
absent component or max |Δln f|): the failure a polish can repair; a coinciding pair is not. `vols_new` are the solved
volumes (NaN if the check stopped before). Stability is not tested. `modified_lnϕ`: the fugacity coefficients of the
flash itself.
"""
function multiphase_convergence(model,p,T,z,comps,β,vols,phases;lnf_tol = MICHELSEN_LNF_TOL,distinct = false)
    F = length(β)
    TT = float(promote_type(Base.promote_eltype(model,p,T,z,β,vols),mapreduce(eltype,promote_type,comps)))
    vols_new = fill(zero(TT)/zero(TT),F)
    (all(isfinite,β) && all(c -> all(isfinite,c),comps)) || return "phase fractions or compositions not finite",false,vols_new
    for k in 1:F
        β[k] >= 0 || return "negative phase fraction (β[$k] = $(β[k]))",false,vols_new
    end
    material_balance_rr_converged(comps,z,β,sum(z),MULTIPHASE_BALANCE_TOL) || return "material balance not closed",false,vols_new
    lnf = Vector{Vector{TT}}(undef,F)
    for k in 1:F
        phase = multiphase_label(model,T,comps[k],vols[k],phases[k])
        lnϕk,vk = modified_lnϕ(model,p,T,comps[k],nothing;phase,vol0 = vols[k])
        vols_new[k] = vk
        lnf[k] = log.(comps[k]) .+ lnϕk
    end
    all(isfinite,vols_new) || return "volume not finite (v = $vols_new)",false,vols_new
    for k in 1:F, i in eachindex(z)
        z[i] > 0 && iszero(comps[k][i]) && return "component $i absent from phase $k",true,vols_new
    end
    lnf_err = zero(TT)
    for k in 2:F, i in eachindex(z)
        if comps[1][i] > 0 && comps[k][i] > 0
            lnf_err = max(lnf_err,abs(lnf[k][i] - lnf[1][i]))
        end
    end
    lnf_err <= lnf_tol || return "max |Δln f| = $lnf_err",true,vols_new
    if distinct
        for a in 1:F, b in (a + 1):F
            β[a] > 0 && β[b] > 0 && multiphase_coincide(comps[a],comps[b],vols_new[a],vols_new[b]) && return "phases $a and $b coincide",false,vols_new
        end
    end
    return nothing,false,vols_new
end

#=
Compositions that do not sum to 1 (the Gibbs minimisation of the flash, tp_flash_multi_neq!, returns them unnormalised:
by about 1e-9 in converged results, by much more in failed ones): each phase is normalised and its fraction multiplied
by the same sum, so the amounts βₖxᵢₖ and the material balance are unchanged, and the volumes of the output gate are
solved at mole fractions. A sum that is not finite or not positive is left alone (the gate fails it). In place on comps
(mutable vectors) and β.
=#
function multiphase_normalize!(comps,β)
    for k in eachindex(comps)
        s = sum(comps[k])
        if isfinite(s) && s > 0 && !isone(s)
            comps[k] ./= s
            β[k] *= s
        end
    end
    return comps,β
end

#phase of a composition at its volume (michelsen_root_phase), or `label` if the values are not finite
multiphase_label(model,T,x,v,label) = isfinite(v) && all(isfinite,x) ? michelsen_root_phase(model,T,x,v,label) : label

"""
    multiphase_vapour_index(model, T, comps, vols)::Int

The phase `k` identified as vapour at its own volume `vols[k]` (`VT_identify_phase` at the composition `comps[k]`), the
one with the largest volume if several are; -1 if none is. Phases with a volume or composition that is not finite are
skipped.
"""
function multiphase_vapour_index(model,T,comps,vols)
    ivap,vmax = -1,zero(eltype(vols))
    for k in eachindex(comps,vols)
        (isfinite(vols[k]) && all(isfinite,comps[k])) || continue
        if is_vapour(VT_identify_phase(model,vols[k],T,comps[k])) && (ivap == -1 || vols[k] > vmax)
            ivap,vmax = k,vols[k]
        end
    end
    return ivap
end

#whether two trial compositions are the same start: the same components present and z_norm < tol (a pure start has
#components at 0, which z_norm skips)
multiphase_same_start(w,v,tol = 1e-5) = all(i -> iszero(w[i]) == iszero(v[i]),eachindex(w)) && z_norm(w,v) < tol

"""
    multiphase_extra_trials(model, p, T, x, others, liquid; tol_trivial = 1e-5)
        -> Vector{NamedTuple{(:group, :w, :phase)}}

Trial compositions `w` (normalised) and their volume roots `phase` that the stability test of an F-phase state
(`multiphase_split_tpd`) runs after the plan of `tpd2` from the reference phase `x` (`liquid`: whether `x` is a liquid;
`others`: the compositions of the other phases). The plan of `tpd2` has pure components and Wilson K-values K and 1/K on
`x`, at both roots from a liquid and at the liquid root from a vapour (ideal-gas starts too). In this order:
1. `:K`: `x·K^e`, normalised, with `K` the K-values of `tp_flash_K0` (Wilson's for cubic models), for e = 1, -1 at the vapour root (only for a
   vapour `x`), then e = 1/3 and -1/3 at the liquid and the vapour root;
2. `:phase_K`: the same four forms (e = 1, -1, 1/3, -1/3) on the composition of each phase of `others`, at both roots.

The cube roots of the K-values give starts nearer to `x` than K and 1/K are (a shallow instability can be missed from
the far ones). The cube roots, and the starts from the other phases, are an addition of this implementation. K-values on
one side of 1 (no split) leave out both groups. A start that is not finite, coincides with `x` or a phase of `others`
(`multiphase_same_start`, `tol_trivial`), or has already been listed with the same root, is left out. The order is
fixed: the result is deterministic.
"""
function multiphase_extra_trials(model,p,T,x,others,liquid;tol_trivial = 1e-5)
    TT = float(eltype(x))
    trials = NamedTuple{(:group,:w,:phase),Tuple{Symbol,Vector{TT},Symbol}}[]
    existing = vcat([x],others)
    function push_trial!(group,w,phase)
        (all(isfinite,w) && sum(w) > 0) || return
        w = w ./ sum(w)
        any(o -> multiphase_same_start(w,o,tol_trivial),existing) && return
        any(t -> t.phase == phase && multiphase_same_start(w,t.w,tol_trivial),trials) && return
        push!(trials,(group = group,w = w,phase = phase))
    end
    K = tp_flash_K0(model,p,T,x)
    Kmin,Kmax = extrema(K)
    (Kmin > 1 || Kmax < 1) && return trials
    if !liquid
        push_trial!(:K,x .* K,:vapour)
        push_trial!(:K,x ./ K,:vapour)
    end
    for e in (1/3,-1/3), phase in (:liquid,:vapour)
        push_trial!(:K,x .* K .^ e,phase)
    end
    for xk in others, e in (1.0,-1.0,1/3,-1/3), phase in (:liquid,:vapour)
        push_trial!(:phase_K,xk .* K .^ e,phase)
    end
    return trials
end

"""
    multiphase_split_tpd(model, p, T, comps, vols, phases; β = nothing)
        -> Union{Nothing, NamedTuple{(:tm, :w, :v, :phase)}}

Stability test of an F-phase state, the F-phase form of the verification of a two-phase split of `MichelsenTPFlash`
(`michelsen_split_tpd`). `comps[k]`, `vols[k]` and `phases[k]` are the composition, the molar volume and the volume root
(`:liquid`, `:vapour`) of phase `k`; `β`, if given, the phase fractions. At a converged state all phases share the
tangent plane, so one test is enough: `tpd2` from a reference phase x, with dᵢ = ln xᵢ + ln φᵢ(x) at its volume (on the
root identified at that volume, `multiphase_label`), and the other phases as trivial solutions of the test, so that
they are not reported as new phases, followed by the trials of `multiphase_extra_trials` (from a vapour reference, the
K-values K and 1/K on x at the vapour root; the cube roots K^(1/3) and K^(-1/3) on x; K, 1/K, K^(1/3) and K^(-1/3) on
each other phase; same solver, same trivial solutions); the lowest tm over all of them is the result. The reference
phase is the liquid with the largest `β` (without `β`: the first liquid), else the phase with the largest `β` (without
`β`: phase 1); the phases are identified at their own volumes, `phases[k]` where that fails.

Every phase is also checked on its other volume root at its own composition (`multiphase_root_trial`, with
`michelsen_root_check` of `MichelsenTPFlash`; a single phase too): a phase on a root that is not its lowest-Gibbs root
makes the state unstable, and its trial phase, the phase on its other root, has tm = g(other root) − g(its root) per
mole. The test above does not report that trial phase: it has the composition of a phase of the state, a trivial
solution of the test. These trial phases join the others: the lowest tm over all of them is the result.

Every component present in x (xᵢ > 0) stays in the test (`tpd2` with `reduced = true`), also one far below the amount
at which `tpd2` otherwise leaves a component out (`index_reduction`, 4·eps·Σx): a phase can hold all of a component as
such a trace (an alkane in a water-rich liquid, 7e-21), and the trial phase rich in it is then the one that shows the
instability. A component absent from x (xᵢ = 0, no ln xᵢ) is left out of the test.

Returns `nothing` if no trial phase has tm < `MICHELSEN_TM_UNSTABLE`. Otherwise the trial phase with the lowest tm: `tm`,
its composition `w` over all components of `model` (a component left out of the test at 1e-300, so that K-values from
`w` are finite), its molar volume `v` and its `phase` at that volume (`michelsen_test_point`; for a root-check trial,
the composition of the phase, its volume on the other root and the phase identified there).
"""
function multiphase_split_tpd(model,p,T,comps,vols,phases;β = nothing)
    F = length(comps)
    labels = [multiphase_label(model,T,comps[k],vols[k],phases[k]) for k in 1:F]
    ref = multiphase_reference_phase(labels,β)
    x = comps[ref]
    lnϕx,_ = modified_lnϕ(model,p,T,x,nothing;phase = labels[ref],vol0 = vols[ref])
    di = log.(x) .+ lnϕx
    idx = x .> 0
    others = [k for k in 1:F if k != ref]
    if all(idx)
        model_x,x_r,d_r = model,x,di
        trivial = isempty(others) ? nothing : [comps[k] for k in others]
    else
        model_x,_ = index_reduction(model,idx)
        x_r,d_r = x[idx],di[idx]
        trivial = isempty(others) ? nothing : [comps[k][idx] for k in others]
    end
    cache = tpd_cache(model_x,p,T,x_r)
    tol_trivial = 1e-5 #the value tpd2 uses
    test = tpd2(model_x,p,T,x_r,cache;di = d_r,trivial,reduced = true,tol_trivial)
    #the trials beyond the plan of tpd2, added to its result as it adds its own (the same solver, the same trivial solutions)
    #`liquid` comes from is_liquid(labels[ref]); it agrees with the identification of tpd2, except for a reference on a
    #metastable root, which the root check of the phases below catches
    extra = multiphase_extra_trials(model_x,p,T,x_r,trivial === nothing ? typeof(x_r)[] : trivial,is_liquid(labels[ref]);tol_trivial)
    if !isempty(extra)
        model_c = __tpflash_cache_model(model_x,p,T,x_r,:vle)
        for t in extra
            proposed = tpd_solver(model_c,p,T,x_r,t.w,d_r,cache;phasew = t.phase,tol_trivial)
            add_to_tpd!(test,(model_c,p,T,x_r),proposed,labels[ref],t.phase,tol_trivial,trivial)
        end
    end
    #the root check of every phase: its trial phase (the phase on its other root) has the composition of a phase of the
    #state, which the test above filters out as a trivial solution
    root = multiphase_root_trial(model,p,T,comps,vols,labels)
    if !isempty(test.tpd)
        tm,i = findmin(test.tpd)
        if tm < MICHELSEN_TM_UNSTABLE && (root === nothing || tm <= root.tm)
            w,phase_w = michelsen_test_point(model_x,T,x_r,test,i)
            all(idx) || (w = max.(index_expansion(w,idx),1e-300))
            return (tm = tm,w = w,v = test.volumes[i],phase = phase_w)
        end
    end
    return root
end

#=
Root check of the phases of an F-phase state (multiphase_split_tpd), with michelsen_root_check, the check of the
verification of MichelsenTPFlash: phase k at its volume vols[k], on the root labels[k] identified there, against its
other volume root at its own composition (one volume solve per phase). tm = g(other root) − g(vols[k]) per mole is the tm
of the trial phase "phase k on its other root" at the tangent plane of a converged state. Returns the trial phase with
the lowest tm < MICHELSEN_TM_UNSTABLE as (tm, w, v, phase): w a copy of comps[k], v its volume on the other root and phase
the phase identified there; `nothing` if every phase is on its lowest-Gibbs root (a phase with a volume or composition
that is not finite is skipped).
=#
function multiphase_root_trial(model,p,T,comps,vols,labels)
    trial = nothing
    for k in eachindex(comps)
        (isfinite(vols[k]) && all(isfinite,comps[k])) || continue
        root = michelsen_root_check(model,p,T,comps[k],vols[k],labels[k])
        root === nothing && continue
        tm,w,phase_w = root
        (tm < MICHELSEN_TM_UNSTABLE && (trial === nothing || tm < trial.tm)) || continue
        other = is_liquid(labels[k]) ? :vapour : :liquid
        trial = (tm = tm,w = copy(w),v = volume(model,p,T,w;phase = other),phase = phase_w)
    end
    return trial
end

#reference phase of multiphase_split_tpd: the liquid with the largest β, else the phase with the largest β (the lowest
#index on ties; without β, every β ties)
function multiphase_reference_phase(labels,β)
    ref = 0
    for k in eachindex(labels)
        is_liquid(labels[k]) || continue
        (ref == 0 || (β !== nothing && β[k] > β[ref])) && (ref = k)
    end
    ref != 0 && return ref
    return β === nothing ? 1 : argmax(β)
end

"""
    multiphase_nan_result(result::FlashResult)::FlashResult

The NaN-filled result of a failed flash: the phase count of `result`, NaN phase fractions, compositions, volumes and
Gibbs energy; pressure, temperature and the vapour and solid phase indices of `result` are kept.
"""
function multiphase_nan_result(result::FlashResult)
    comps,β,vols,data = result.compositions,result.fractions,result.volumes,result.data
    TT = float(promote_type(eltype(β),eltype(vols),mapreduce(eltype,promote_type,comps),typeof(data.g)))
    nan = zero(TT)/zero(TT)
    return FlashResult([fill(nan,length(c)) for c in comps],fill(nan,length(β)),fill(nan,length(vols)),
                       FlashData(data.p,data.T,nan,data.vapour_idx,data.solid_idx))
end

#=
Components absent from a phase (xᵢₖ = 0 exactly with zᵢ > 0, see multiphase_convergence) before a polish: xᵢₖ is set
to the value of equal fugacity with the phase j that holds the largest amount βⱼxᵢⱼ of the component,
xᵢₖ = xᵢⱼ φᵢⱼ/φᵢₖ, with the fugacity coefficients of all phases at the current compositions and volumes (vols, the
roots `phases` if that fails); then phase k is renormalised. In place on comps; the material balance is closed again by
multiphase_newton!, which sets the dependent amounts from it.
=#
function multiphase_fill_absent!(comps,model,p,T,z,β,vols,phases)
    F = length(comps)
    absent = [any(i -> z[i] > 0 && iszero(comps[k][i]),eachindex(z)) for k in 1:F]
    any(absent) || return comps
    lnϕ = [first(modified_lnϕ(model,p,T,comps[k],nothing;phase = phases[k],vol0 = vols[k])) for k in 1:F]
    filled = [copy(c) for c in comps]
    for k in 1:F, i in eachindex(z)
        (z[i] > 0 && iszero(comps[k][i])) || continue
        j,nj = 0,zero(eltype(β))
        for m in 1:F
            m != k && β[m]*comps[m][i] > nj && ((j,nj) = (m,β[m]*comps[m][i]))
        end
        j == 0 && continue #absent from every phase: the material balance check fails first
        filled[k][i] = comps[j][i]*exp(lnϕ[j][i] - lnϕ[k][i])
    end
    for k in 1:F
        absent[k] && (comps[k] .= filled[k] ./ sum(filled[k]))
    end
    return comps
end
