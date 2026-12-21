using Clapeyron, Test
using Clapeyron: tp_flash2
const CL = Clapeyron
symk(n, pairs) = (k = zeros(n, n); for ((i, j), v) in pairs; k[i, j] = v; k[j, i] = v; end; k)
const pr4 = PR(["methane", "carbon dioxide", "butane", "water"])
CL.set_k!(pr4, symk(4, [(1,2)=>0.10, (1,3)=>0.022, (1,4)=>0.50, (2,3)=>0.12, (2,4)=>0.19, (3,4)=>0.48]))
const pr3 = PR(["carbon dioxide", "water", "methane"])
CL.set_k!(pr3, symk(3, [(1,2)=>0.19, (1,3)=>0.10, (2,3)=>0.50]))
const srk_h2s = SRK(["methane", "carbon dioxide", "hydrogen sulfide"])            # Stateva & Tsvetkov 1994
CL.set_k!(srk_h2s, symk(3, [(1,2)=>0.0933, (1,3)=>0.0823, (2,3)=>0.0989]))
const srk6a = SRK(["methane", "ethane", "propane", "butane", "pentane", "nitrogen"]) # Michelsen 1982b N2-rich
CL.set_k!(srk6a, symk(6, [(1,6)=>0.0278, (2,6)=>0.0407, (3,6)=>0.0763, (4,6)=>0.08, (5,6)=>0.0878]))
const z6 = [0.5479, 0.0708, 0.0367, 0.0208, 0.0198, 0.3040]
"max |ln f_i(phase 1) - ln f_i(phase 2)| over components present in both phases (VT fugacities at the result volumes)."
function lnf_spread(model, T, r)
    lnf = [log.(x) .+ log.(CL.VT_fugacity_coefficient(model, v, T, x)) for (x, v) in zip(r.compositions, r.volumes)]
    both = (r.compositions[1] .> 0) .& (r.compositions[2] .> 0)
    return maximum(abs.(lnf[1] .- lnf[2])[both])
end

@testset "tpd objective consistency" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    cache = CL.tpd_cache(pr4, p, T, z)
    di, _, _ = CL.tpd_input_composition(pr4, p, T, z, false, cache)
    w1, w2 = [0.01, 0.01, 0.01, 0.97], [0.03, 0.03, 0.80, 0.14]
    α1, α2 = 2 .* sqrt.(w1), 2 .* sqrt.(w2)
    cache[5][] = volume(pr4, p, T, w1, phase = :liquid)
    G, H = similar(α1), zeros(4, 4)
    CL.tpd_obj!(G, H, pr4, p, T, α1, di, :liquid, cache)            # leaves state from α1
    f_only = CL.tpd_obj!(nothing, nothing, pr4, p, T, α2, di, :liquid, cache)
    G_fg = similar(α2); f_fg = CL.tpd_obj!(G_fg, nothing, pr4, p, T, α2, di, :liquid, cache)
    G_h = similar(α2); f_h = CL.tpd_obj!(G_h, H, pr4, p, T, α2, di, :liquid, cache)
    @test f_only ≈ f_h atol = 1e-12
    @test f_fg ≈ f_h atol = 1e-12
    @test G_fg ≈ G_h atol = 1e-10
end

@testset "tpd second-order stage reaches the minimum, not a saddle" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    cache = CL.tpd_cache(pr4, p, T, z)
    di, _, _ = CL.tpd_input_composition(pr4, p, T, z, false, cache)
    # start at a saddle of the tpd function (tm = -0.2309, one negative Hessian eigenvalue)
    w0 = [0.02559, 0.02681, 0.6822, 0.2654]
    cache[5][] = volume(pr4, p, T, w0, phase = :liquid)
    w, tm, _ = CL.tpd_optimization(pr4, p, T, z, w0, di, cache, :liquid)
    @test tm ≈ -0.2355 atol = 5e-4      # the minimum, not the saddle at -0.2309 (w ≈ [0.0256,0.0268,0.682,0.265])
    @test w[3] ≈ 0.798 atol = 5e-3
    # from a water-rich start (tm(w0) = -4.75) descent cannot end at the butane-rich minimum (-0.2355 > -4.75):
    # it reaches the water-rich liquid minimum, the lowest of the two minima tpd() reports (-5.3237, -0.2355)
    cache = CL.tpd_cache(pr4, p, T, z)
    w0 = [0.01, 0.01, 0.01, 0.97]
    cache[5][] = volume(pr4, p, T, w0, phase = :liquid)
    w, tm, _ = CL.tpd_optimization(pr4, p, T, z, w0, di, cache, :liquid)
    @test tm ≈ -5.3237 atol = 5e-4
    @test w[4] ≈ 1.0 atol = 5e-3
end

@testset "tpd keeps undecided trials" begin
    p, T = 4053e3, 150.37
    cache = CL.tpd_cache(srk6a, p, T, z6)
    di, _, _ = CL.tpd_input_composition(srk6a, p, T, z6, false, cache)
    _, tm, _ = CL.tpd_solver(srk6a, p, T, z6, [1.0, 0, 0, 0, 0, 0], di, cache; phasew = :liquid)
    @test tm < -2e-4        # the pure-CH4 trial has a stationary point at tm ≈ -2.6e-4; a trial that stopped at tm ≈ -7e-6 would call the feed stable
end

@testset "tpd finds the shielded CH4-rich liquid (Stateva & Tsvetkov 1994)" begin
    p, T = 5877e3, 211.4
    y = [0.893315, 0.0518732, 0.0548115]      # vapour of the converged VL split at these conditions
    c, t, _, _ = tpd(srk_h2s, p, T, y)
    @test !isempty(t) && minimum(t) < -5e-4   # independent verifier: tm = -7.93e-4
    @test c[argmin(t)][1] ≈ 0.7745 atol = 5e-3
end

@testset "tpd SS robustness: trivial solution, screened sign, failed iterates, overpressure" begin
    # SS from the feed itself in the feed phase is the trivial solution: rounding (|tm| ~ 1e-16 - 1e-13) is not tm < 0
    for (model, p, T, z) in ((pr4, 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]), (pr4, 60e5, 280.0, [0.30, 0.10, 0.20, 0.40]),
                             (pr3, 10e6, 370.0, [0.3, 0.4, 0.3]), (srk6a, 4053e3, 150.37, z6), (srk6a, 2e6, 200.0, z6),
                             (srk_h2s, 5877e3, 211.4, [0.5, 0.1, 0.4]))
        cache = CL.tpd_cache(model, p, T, z)
        d, phz, _ = CL.tpd_input_composition(model, p, T, z, false, cache)
        cache[4] .= d
        _, _, _, (stable, trivial, _) = CL.tpd_ss!(model, p, T, z, copy(z), cache; phase = phz)
        @test trivial
        @test stable
    end
    p, T = 5877e3, 211.4
    y = [0.893315, 0.0518732, 0.0548115]
    cache = CL.tpd_cache(srk_h2s, p, T, y)
    d, _, _ = CL.tpd_input_composition(srk_h2s, p, T, y, false, cache)
    # Michelsen 1982a eq. 18: g*(W) = B g(W/B) + (1 - B + B ln B), so g* >= 0 does not give tpd >= 0 when B = ΣW != 1.
    # With the plane 1e-5 above the feed, SS from this start meets the screen (g* < 1e-3, |r - 1| < 0.2) at tpd = -3.3e-7.
    cache[4] .= d .+ 1e-5
    _, tm, _, (stable, trivial, _) = CL.tpd_ss!(srk_h2s, p, T, y, [0.86, 0.04, 0.10], cache; phase = :vapour)
    @test !trivial
    @test !stable
    @test tm < -5e-6                       # the trial goes on to the feed point, tpd = -1e-5 for this plane
    # a non-finite iterate (here exp overflow after tm < 0 at the start) ends the trial as failed: non-finite tpd
    cache[4] .= d .+ [1000.0, 0.0, 0.0]
    _, tm, _, (stable, trivial, converged) = CL.tpd_ss!(srk_h2s, p, T, y, [0.3, 0.3, 0.4], cache; phase = :vapour)
    @test !isfinite(tm)
    @test !stable && !trivial && !converged
    # after an overpressure start, |ΔS| at iteration 2 compares ΣW at 2p with ΣW at p: it is not a convergence test
    cache[4] .= d
    _, _, _, (_, _, converged) = CL.tpd_ss!(srk_h2s, p, T, y, [1.0, 0.0, 0.0], cache; phase = :liquid, tol_equil = 10.0, maxiter = 2)
    @test !converged
    _, _, _, (_, _, converged) = CL.tpd_ss!(srk_h2s, p, T, y, [1.0, 0.0, 0.0], cache; phase = :vapour, tol_equil = 10.0, maxiter = 2)
    @test converged                        # without the overpressure the same |ΔS| test counts
end

@testset "tpd_lnϕ_and_v! overpressure contract (Michelsen 1982a pp. 11-12)" begin
    p, T = 5877e3, 211.4
    w = [1.0, 0.0, 0.0]                    # pure CH4 at the srk_h2s y-state: vapour root at p, liquid-like at 2p
    Hϕ = CL.tpd_cache(srk_h2s, p, T, w)[end]
    lnϕw, v, op = CL.tpd_lnϕ_and_v!(Hϕ, srk_h2s, p, T, w, nothing, true, :liquid)
    lnϕ2p, v2p = CL.lnϕ(srk_h2s, 2p, T, w; phase = :liquid)
    @test op
    @test v ≈ v2p rtol = 1e-12
    @test lnϕw ≈ lnϕ2p rtol = 1e-12
    @test CL.VT_identify_phase(srk_h2s, CL.volume(srk_h2s, 1.2p, T, w; phase = :liquid), T, w) != :liquid   # 2p is the first factor
    _, _, op = CL.tpd_lnϕ_and_v!(Hϕ, srk_h2s, p, T, w, nothing, true, :vapour)
    @test !op
    # T above every Tc, and CH4 stays gas-like up to 5p (at 100 bar, 2p would already be liquid-like by Π)
    Hϕ = CL.tpd_cache(srk_h2s, 20e5, 400.0, w)[end]
    lnϕw, v, op = CL.tpd_lnϕ_and_v!(Hϕ, srk_h2s, 20e5, 400.0, w, nothing, true, :liquid)
    @test !op
    @test all(isfinite, lnϕw) && isfinite(v)
end

@testset "tpd API: di, trivial solutions, break_first value" begin
    zv = [0.30, 0.10, 0.20, 0.40]                       # single vapour at 460 K, 2 bar
    @test isempty(tpd(pr4, 2e5, 460.0, zv)[2])
    @test !isempty(tpd(pr4, 2e5, 460.0, zv; di = fill(100.0, 4))[2])   # di shifts the reference: the trial phase of di = 100 has a negative tpd
    x = [0.240923, 0.131701, 0.627376]; y = [0.893315, 0.0518732, 0.0548115]
    c, t, _, _ = tpd(srk_h2s, 5877e3, 211.4, x; trivial = [y])
    @test all(ci -> CL.z_norm(ci, y) > 1e-5, c)          # the other phase is not a "new" phase
    @test minimum(t) < -5e-4                            # the real third phase is still found
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    c, t, _, pw = tpd(pr4, p, T, z; break_first = true)
    cache = CL.tpd_cache(pr4, p, T, z)
    d, _, _ = CL.tpd_input_composition(pr4, p, T, z, false, cache)
    w = c[1]; lnφw = log.(fugacity_coefficient(pr4, p, T, w; phase = pw[1]))
    @test t[1] ≈ sum(w .* (log.(w) .+ lnφw .- d)) atol = 1e-8
end

@testset "tpd candidates: returned volume, negative w, de-duplication, near-feed proofs" begin
    # a second-order result returns the molar volume of the returned composition (was that volume / ΣW)
    p, T = 4053e3, 150.37
    cache = CL.tpd_cache(srk6a, p, T, z6)
    di, _, _ = CL.tpd_input_composition(srk6a, p, T, z6, false, cache)
    w, tm, vw = CL.tpd_solver(srk6a, p, T, z6, [1.0, 0, 0, 0, 0, 0], di, cache; phasew = :liquid)  # SS undecided, then Newton
    @test vw ≈ volume(srk6a, p, T, w; phase = :liquid) rtol = 1e-10
    @test tm ≈ sum(w .* (log.(w) .+ log.(fugacity_coefficient(srk6a, p, T, w; phase = :liquid)) .- di)) atol = 1e-12
    # add_to_tpd!: a negative entry is rejected; a composition is stored once, with the lowest tpd; equal tpd values at
    # different compositions are different candidates
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    res = CL.TPDResult(Vector{Float64}[], Float64[], Float64[], Symbol[], CL.TPDData(p, T, z, :vapour))
    cond = (pr4, p, T, z)
    @test CL.add_to_tpd!(res, cond, ([0.5, 0.6, -0.1, 0.0], -1.0, NaN), :vapour, :liquid) == (false, :negative_w)
    w1 = [0.01, 0.01, 0.01, 0.97]
    w2 = w1 .* [1 + 1e-4, 1 - 1e-4, 1 + 1e-4, 1.0]; w2 ./= sum(w2)
    @test CL.add_to_tpd!(res, cond, (w1, -5.0, NaN), :vapour, :liquid)[1]
    @test !CL.add_to_tpd!(res, cond, (w2, -4.0, NaN), :vapour, :liquid)[1]
    @test CL.add_to_tpd!(res, cond, (w2, -6.0, NaN), :vapour, :liquid)[1]
    @test res.tpd == [-6.0] && res.compositions == [w2]
    @test CL.add_to_tpd!(res, cond, ([0.97, 0.01, 0.01, 0.01], -6.0 + 1e-7, NaN), :vapour, :liquid)[1]
    @test length(res.tpd) == 2
    # di and trivial follow the index reduction of a feed with an absent component
    @test !isempty(tpd(pr4, 2e5, 460.0, [0.3, 0.0, 0.3, 0.4]; di = fill(100.0, 4), trivial = [[0.3, 0.0, 0.3, 0.4]])[2])
    # a near-feed proof of instability on a vapour-like root (liquid trial, vapour feed) is kept, not dropped as :wrong_phase
    c, t, _, _ = tpd(pr3, 10e6, 370.0, [0.3, 0.4, 0.3])
    @test any(ti -> -1e-6 < ti < -1e-7, t)             # tm = -4.6e-7 at w = [0.3011, 0.3952, 0.3037]
end

@testset "tpd: lle keeps liquid candidates liquid, trivial keyword, labels on replacement" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    # lle = true: a liquid trial that ends on a vapour-like root is not a liquid candidate
    r = CL.tpd2(pr4, p, T, z; lle = true)
    @test !isempty(r.tpd)
    @test all(i -> CL.VT_identify_phase(pr4, r.volumes[i], T, r.compositions[i]) == :liquid, eachindex(r.tpd))
    # trivial: the listed composition is not returned, every other candidate is
    c, _, _, _ = tpd(pr4, p, T, z)
    c2, _, _, _ = tpd(pr4, p, T, z; trivial = [c[1]])
    @test length(c2) == length(c) - 1
    @test all(ci -> CL.z_norm(ci, c[1]) > 1e-5, c2)
    res = CL.TPDResult(Vector{Float64}[], Float64[], Float64[], Symbol[], CL.TPDData(p, T, z, :vapour))
    cond = (pr4, p, T, z)
    w1 = [0.01, 0.01, 0.01, 0.97]
    @test CL.add_to_tpd!(res, cond, (w1, -5.0, NaN), :vapour, :liquid, 1e-5, [w1 .* [1 + 1e-4, 1, 1, 1]]) == (false, :trivial_w)
    @test CL.add_to_tpd!(res, cond, (w1, -5.0, NaN), :vapour, :liquid, 1e-5, [[0.97, 0.01, 0.01, 0.01]]) == (true, :success)
    # a lower-tm copy from a trial of the other phase: the label is the identified phase of the kept root
    # (CH4-rich at 300 K / 20 bar: one, vapour-like, root), whichever trial came first
    wa = [0.97, 0.01, 0.01, 0.01]; wa2 = wa .* [1 + 1e-4, 1, 1, 1]; wa2 ./= sum(wa2)
    wb = [0.90, 0.05, 0.04, 0.01]; wb2 = wb .* [1 + 1e-4, 1, 1, 1]; wb2 ./= sum(wb2)
    @test CL.add_to_tpd!(res, cond, (wa, -1.0, NaN), :vapour, :vapour)[1]
    @test CL.add_to_tpd!(res, cond, (wa2, -2.0, NaN), :vapour, :liquid) == (true, :replaced_similar_tpd)
    @test CL.add_to_tpd!(res, cond, (wb, -1.0, NaN), :vapour, :liquid)[1]
    @test CL.add_to_tpd!(res, cond, (wb2, -2.0, NaN), :vapour, :vapour) == (true, :replaced_similar_tpd)
    @test res.phases == [:liquid, :vapour, :vapour]
end

@testset "MichelsenTPFlash: stability-based flow (EoS)" begin
    zf = [0.30, 0.10, 0.20, 0.40]
    @test tp_flash2(pr4, 2e5, 460.0, zf, MichelsenTPFlash()).fractions ≈ [0.0, 1.0]          # stable vapour
    @test tp_flash2(pr4, 200e5, 300.0, [0.0, 1e-4, 0.0, 0.9999], MichelsenTPFlash()).fractions ≈ [1.0, 0.0]  # stable liquid
    @test tp_flash2(pr4, 20e5, 300.0, [0.0, 0.0, 1.0, 0.0], MichelsenTPFlash()).fractions ≈ [1.0, 0.0]       # pure nC4 liquid
    z3 = [0.60, 0.35, 0.05]
    r = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash())
    @test lnf_spread(pr3, 320.0, r) < 1e-8
    @test r.fractions ≈ [0.347899, 0.652101] atol = 1e-5
    r_old = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash(stability = false))   # old initialisation still selectable
    @test r_old.fractions ≈ r.fractions atol = 1e-8
    rz = tp_flash2(pr4, 20e5, 300.0, [0.5, 0.0, 0.5, 0.0], MichelsenTPFlash())   # zero components
    @test length(rz.compositions[1]) == 4 && all(isfinite, rz.fractions)
    rt = tp_flash2(pr3, 40e5, 320.0, [0.6, 0.4 - 1e-10, 1e-10], MichelsenTPFlash()) # trace component
    @test all(isfinite, rt.fractions) && lnf_spread(pr3, 320.0, rt) < 1e-8
    f(T) = tp_flash2(pr3, 40e5, T, z3, MichelsenTPFlash()).fractions[2]
    @test CL.ForwardDiff.derivative(f, 320.0) ≈ (f(320.0 + 1e-4) - f(320.0 - 1e-4)) / 2e-4 rtol = 1e-4
end

@testset "MichelsenTPFlash: scope, keywords, pure feed, absent and constrained components" begin
    # the stability-based flow: MichelsenTPFlash with equation-of-state models only
    @test CL.michelsen_stability(MichelsenTPFlash(), pr3)
    @test !CL.michelsen_stability(MichelsenTPFlash(stability = false), pr3)
    @test !CL.michelsen_stability(RRTPFlash(), pr3)
    wrapper = CL.__tpflash_cache_model(UNIFAC(["water", "hexane"]), 1e5, 300.0, [0.5, 0.5], :lle)   # activity models
    @test !CL.michelsen_stability(MichelsenTPFlash(), wrapper)
    m = MichelsenTPFlash()
    @test m.stability && !m.strict && !m.check_stability
    z3 = [0.60, 0.35, 0.05]
    r = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash())
    m = MichelsenTPFlash(flash_result = r, stability = false, strict = true, check_stability = true)
    @test !m.stability && m.strict && m.check_stability
    @test CL.index_reduction(m, [true, true, true]).check_stability
    # a single-component feed takes the pure path: the pure-component liquid
    rp = tp_flash2(pr4, 20e5, 300.0, [0.0, 0.0, 1.0, 0.0], MichelsenTPFlash())
    @test rp.compositions[1] == [0.0, 0.0, 1.0, 0.0]
    @test rp.volumes[1] ≈ volume(pr4, 20e5, 300.0, [0.0, 0.0, 1.0, 0.0], phase = :liquid) rtol = 1e-12
    # absent components through tp_flash_impl (no index reduction before the flash): full-length output, zeros kept
    za = [0.5, 0.0, 0.5, 0.0]
    ri = CL.tp_flash_impl(pr4, 20e5, 300.0, za, MichelsenTPFlash())
    rz = tp_flash2(pr4, 20e5, 300.0, za, MichelsenTPFlash())
    @test length(ri.compositions[2]) == 4 && iszero(ri.compositions[1][2]) && iszero(ri.compositions[2][4])
    @test ri.fractions ≈ rz.fractions && ri.compositions ≈ rz.compositions
    # noncondensables / nonvolatiles through the stability-based flow: converged, no NaN, constraint kept
    rn = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash(noncondensables = ["methane"]))
    @test all(isfinite, rn.fractions) && iszero(rn.compositions[1][3]) && lnf_spread(pr3, 320.0, rn) < 1e-8
    rv = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash(nonvolatiles = ["water"]))
    @test all(isfinite, rv.fractions) && iszero(rv.compositions[2][2]) && lnf_spread(pr3, 320.0, rv) < 1e-8
end

# Literature and benchmark states with at most two phases in the truth: phase count, and fugacity equality for two
# phases. Where a converged but unstable split has the right phase count, also: no tm < 0 from the tangent plane of
# phase 1, besides phase 2.
@testset "MichelsenTPFlash: literature states with two-phase truth" begin
    pr_given(comps, Tc, Pc, ω, Mw) = PR(comps; userlocations = (; Tc, Pc, Mw, acentricfactor = ω, k = zeros(length(comps), length(comps))),
                                        alpha_userlocations = (; acentricfactor = ω))
    db(M, comps, kij = []) = (m = M(comps); CL.set_k!(m, symk(length(comps), kij)); m)   # database constants, the case's kij
    function np_and_lnf(model, p, T, z, np; stable = false)
        r = tp_flash2(model, p, T, z, MichelsenTPFlash())
        CL.numphases(r, true) == np || return false
        np == 1 && return true
        lnf_spread(model, T, r) < 1e-8 || return false
        stable || return true
        (x, y), v = r.compositions, r.volumes[1]
        d = log.(x) .+ log.(CL.VT_fugacity_coefficient(model, v, T, x))
        return isempty(tpd(model, p, T, x; di = d, trivial = [y])[2])
    end
    @testset "PR methane/nonane/water, 310 K, 240 bar" begin              # a single liquid would be unstable (tm -9.6)
        @test np_and_lnf(db(PR, ["methane", "nonane", "water"]), 240e5, 310.0, [0.4, 0.2, 0.4], 2)
    end
    @testset "PR N2/C10/C20/water, 450 K, 200 bar" begin            # a single liquid would be unstable (tm -0.97)
        m = pr_given(["nitrogen", "C10", "C20", "water"], [126.2, 622.0, 782.0, 647.0], [3.4e6, 2.53e6, 1.46e6, 22.05e6],
                     [0.04, 0.443, 0.816, 0.344], [28.0, 134.0, 275.0, 18.0])
        @test np_and_lnf(m, 200e5, 450.0, [0.1, 0.1, 0.25, 0.55], 2)
    end
    @testset "SRK 7-component natural gas, 213 K, 70 atm (Michelsen 1982b, Table 1, point I)" begin                       # a single phase would be unstable (tm -3.1e-4)
        m = db(SRK, ["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
        @test np_and_lnf(m, 7092750.0, 213.0, [0.943, 0.027, 0.0074, 0.0049, 0.0027, 0.001, 0.014], 2)
    end
    @testset "SRK methane/CO2/H2S, 170 K, 19.5 bar, liquid-liquid" begin                    # a single liquid would be unstable (tm -4.5e-3)
        m = db(SRK, ["methane", "carbon dioxide", "hydrogen sulfide"], [(1,2)=>0.12, (2,3)=>0.12, (1,3)=>0.08])
        @test np_and_lnf(m, 1950000.0, 170.0, [0.03, 0.5, 0.47], 2)
    end
    @testset "SRK methane/CO2/water, 240 K, 50 bar, liquid-liquid" begin                 # a single liquid would be unstable (tm -10)
        @test np_and_lnf(db(SRK, ["methane", "carbon dioxide", "water"]), 5e6, 240.0, [0.05, 0.9, 0.05], 2)
    end
    @testset "PR hexane/water, 353.15 K, 5.03 bar" begin                  # a converged liquid-liquid split, not a failed (NaN) result
        @test np_and_lnf(db(PR, ["hexane", "water"]), 502800.0, 353.15, [0.5, 0.5], 2)
    end
    @testset "SRK 6-component natural gas, 330 K, 60 bar" begin              # a single phase, not a failed (NaN) result
        m = db(SRK, ["nitrogen", "methane", "ethane", "propane", "butane", "pentane"])
        @test np_and_lnf(m, 60e5, 330.0, [0.304, 0.5479, 0.0708, 0.0367, 0.0208, 0.0198], 1)
    end
    @testset "PR ethane/heptane (z₁ = 0.2654), 480 K, 60 bar" begin           # a single phase, not a failed (NaN) result
        m = pr_given(["ethane", "heptane"], [305.4, 540.3], [4.82e6, 2.74e6], [0.098, 0.305], [30.07, 100.2])
        @test np_and_lnf(m, 60e5, 480.0, [0.2654, 0.7346], 1)
    end
    c2w = db(PR, ["ethane", "water"])                           # a vapour-liquid split that is unstable has tm -5e-3 .. -3e-4
    for (T, p) in ((288.33, 3412200.0), (293.15, 3788300.0), (303.3, 4614600.0))
        @testset "PR ethane/water, $T K, $(round(p/1e5, digits = 1)) bar" begin
            @test np_and_lnf(c2w, p, T, [0.5, 0.5], 2; stable = true)
        end
    end
    @testset "SRK methane/H2S, 190 K, 40.52 bar" begin                     # a vapour-liquid split that is unstable has tm -5.0e-3
        @test np_and_lnf(db(SRK, ["methane", "hydrogen sulfide"], [(1,2)=>0.08]), 4052000.0, 190.0, [0.5, 0.5], 2; stable = true)
    end
end

# A stable feed is returned as the active phase, and the incipient phase is the lowest-tm
# non-trivial stationary point of the stability test (the feed itself only if every trial is trivial).
# (Names inside the helpers differ from the testset's: an inner function assigning a testset local would rebind it.)
@testset "MichelsenTPFlash: incipient phase of a stable feed" begin
    "converged non-trivial stationary points of the successive-substitution stage of tpd's trial plan, with the reduced tpd at w"
    function ss_stationary_points(model, p, T, z)
        cache = CL.tpd_cache(model, p, T, z)
        dz, phz, _ = CL.tpd_input_composition(model, p, T, z, false, cache)
        K, wt, found = zeros(length(z)), zeros(length(z)), []
        for s in CL.tpd_plan(model, z, CL.is_liquid(phz), false, true, true, true)
            w0, phw, skip = CL.tpd_test_composition!(s, (model, p, T, z), wt, K, dz, false)
            skip && continue
            cache[4] .= dz
            ws, _, vs, (_, trivial, converged) = CL.tpd_ss!(model, p, T, z, copy(w0), cache; phase = phw)
            (converged && !trivial && CL.z_norm(z, ws) >= 1e-5) || continue
            lnφs, _ = CL.lnϕ(model, p, T, ws; phase = phw, vol0 = vs)
            push!(found, (w = copy(ws), tm = sum(ws .* (log.(ws) .+ lnφs .- dz))))
        end
        return found, dz
    end
    function incipient(model, p, T, z)
        res = tp_flash2(model, p, T, z, MichelsenTPFlash())
        i0 = findfirst(iszero, res.fractions)
        return res, res.compositions[i0], res.volumes[i0]
    end
    # srk_h2s z = [0.5, 0.1, 0.4] at 58.77 bar: two phases at 292 K, a vapour 1-2 K above its dew point at 294 K
    p, T, z = 5877e3, 294.0, [0.5, 0.1, 0.4]
    r, w, v = incipient(srk_h2s, p, T, z)
    pts, d = ss_stationary_points(srk_h2s, p, T, z)
    best = argmin(q -> q.tm, pts)
    tm = sum(w .* (log.(w) .+ log.(CL.VT_fugacity_coefficient(srk_h2s, v, T, w)) .- d))
    @test CL.numphases(r, true) == 1
    @test maximum(abs.(w .- z)) > 0.1                       # not the feed: the H2S-rich incipient liquid
    @test w ≈ best.w atol = 1e-6
    @test tm ≈ best.tm atol = 1e-8
    @test tm >= 0
    # every trial ends at the trivial solution: the incipient phase is the feed
    z = [0.3, 0.4, 0.3]
    @test isempty(ss_stationary_points(pr3, 100e5, 700.0, z)[1])
    r, w, v = incipient(pr3, 100e5, 700.0, z)
    @test CL.numphases(r, true) == 1 && w ≈ z
end

# Run-time defaults: equation-of-state models use the Newton stage and 15 SS iterations, the others BFGS and 21.
@testset "MichelsenTPFlash: run-time defaults of second_order and ss_iters" begin
    wrapper = CL.__tpflash_cache_model(UNIFAC(["water", "hexane"]), 1e5, 300.0, [0.5, 0.5], :lle)   # activity models
    m = MichelsenTPFlash()
    @test m.second_order === nothing && m.ss_iters === nothing
    @test CL.michelsen_second_order(m, pr3) && CL.michelsen_itss(m, pr3) == 15              # equation of state: Newton
    @test !CL.michelsen_second_order(m, wrapper) && CL.michelsen_itss(m, wrapper) == 21     # others: BFGS, 21 iterations
    m = MichelsenTPFlash(stability = false)                    # the defaults depend on the model, not on stability
    @test CL.michelsen_second_order(m, pr3) && CL.michelsen_itss(m, pr3) == 15
    m = MichelsenTPFlash(second_order = false, ss_iters = 4)   # explicit values are kept for every model
    @test !CL.michelsen_second_order(m, pr3) && CL.michelsen_itss(m, pr3) == 4
    m = MichelsenTPFlash(second_order = true, ss_iters = 30)
    @test CL.michelsen_second_order(m, wrapper) && CL.michelsen_itss(m, wrapper) == 30
    @test CL.index_reduction(m, [true, true]).ss_iters == 30
    @test CL.Solvers.primalval(MichelsenTPFlash()).second_order === nothing
end

# For equation-of-state models the second-order stage is a safeguarded (modified-Cholesky) Newton
# method by default. Michelsen 1982b Table 1 point F (203.0 K, 57.0 atm) lies about 1 atm inside the envelope, below the
# critical point (203.125 K, 58.108 atm): the two-phase point nearest the critical point for SRK with database constants
# and kij = 0 (D, E and H, on the boundary, are single phase for this model). The paper prints no phase fractions or
# compositions: the split is checked by fugacity equality and by a stability test of each phase.
@testset "MichelsenTPFlash: safeguarded Newton stage near the critical point (Michelsen 1982b, Table 1, point F)" begin
    ng7 = SRK(["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
    CL.set_k!(ng7, zeros(7, 7))
    p, T, z = 5.775525e6, 203.0, [0.9430, 0.0270, 0.0074, 0.0049, 0.0027, 0.0010, 0.0140]
    r = tp_flash2(ng7, p, T, z, MichelsenTPFlash())
    @test CL.numphases(r, true) == 2 && 0 < r.fractions[2] < 1
    @test lnf_spread(ng7, T, r) < 1e-10    # below the G rounding floor of the line search (gradient-merit polish of the Newton stage)
    for k in 1:2   # no new phase from the tangent plane of either phase, besides the other phase
        x, v = r.compositions[k], r.volumes[k]
        d = log.(x) .+ log.(CL.VT_fugacity_coefficient(ng7, v, T, x))
        @test isempty(tpd(ng7, p, T, x; di = d, trivial = [r.compositions[3 - k]])[2])
    end
    rb = tp_flash2(ng7, p, T, z, MichelsenTPFlash(second_order = false))   # BFGS: the same split
    @test rb.fractions ≈ r.fractions atol = 1e-7
    @test maximum(maximum(abs.(rb.compositions[k] .- r.compositions[k])) for k in 1:2) < 1e-7
end

# Convergence check of a two-phase result, NaN-filled failure (`strict` throws instead) and the opt-in final stability
# check (`check_stability`), for equation-of-state models (Michelsen & Mollerup 2007, ch. 10).
@testset "MichelsenTPFlash: failure reporting and final stability check" begin
    zf = [0.30, 0.10, 0.20, 0.40]                                   # VLLE state at 300 K, 20 bar
    @test_throws ErrorException tp_flash2(pr4, 20e5, 300.0, zf, MichelsenTPFlash(check_stability = true, strict = true))
    r = tp_flash2(pr4, 20e5, 300.0, zf, MichelsenTPFlash(check_stability = true))
    @test length(r.fractions) == 2 && all(isfinite, r.fractions)
    z3 = [0.60, 0.35, 0.05]
    r = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash(check_stability = true, strict = true))   # stable split: no throw
    x, y = r.compositions; β = r.fractions[2]
    @test CL.michelsen_converged(pr3, 40e5, 320.0, z3, x, y, β, (r.volumes[1], r.volumes[2]), (:liquid, :vapour))
    @test !CL.michelsen_converged(pr3, 40e5, 320.0, z3, x .+ [1e-3, -1e-3, 0.0], y, β, (r.volumes[1], r.volumes[2]), (:liquid, :vapour))
end

@testset "MichelsenTPFlash: convergence check and failure contract" begin
    z3 = [0.60, 0.35, 0.05]
    r = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash())
    x, y = r.compositions; β = r.fractions[2]; v = (r.volumes[1], r.volumes[2])
    @test !CL.michelsen_converged(pr3, 40e5, 320.0, z3, x, y, 1.2, v, (:liquid, :vapour))          # β outside [0, 1]
    @test !CL.michelsen_converged(pr3, 40e5, 320.0, z3, x, y, NaN, v, (:liquid, :vapour))
    δ = 1e-6 .* [1.0, -1.0, 0.0]                                  # shifted along the material balance: only fugacities fail
    failure, _, _ = CL.michelsen_convergence(pr3, 40e5, 320.0, z3, x .+ δ, y .- δ .* (1 - β) ./ β, β, v, (:liquid, :vapour), 1e-8)
    @test startswith(failure, "max |Δln f| = ")
    @test startswith(CL.michelsen_convergence(pr3, 40e5, 320.0, z3, x .+ δ, y, β, v, (:liquid, :vapour), 1e-8)[1], "material balance")
    @test CL.michelsen_converged(pr3, 40e5, 320.0, z3, x, y, β, (NaN, NaN), (:liquid, :vapour))     # volumes from the roots
    # a second-order stage that stops short (default K_tol), also after the extra round: BFGS after one successive
    # substitution step on pr4 at 350 K, 50 bar with :vle and stability = false ends at max |Δln f| = 5.9e-8 (BFGS stops
    # on its own gradient test, in scaled variables). NaN fractions, compositions and volumes; `strict` throws with that value
    zf, kwf = [0.30, 0.10, 0.20, 0.40], (; equilibrium = :vle, stability = false, ss_iters = 1, second_order = false)
    rf = tp_flash2(pr4, 50e5, 350.0, zf, MichelsenTPFlash(; kwf...))
    @test length(rf.fractions) == 2 && all(isnan, rf.fractions) && all(isnan, rf.volumes)
    @test all(c -> all(isnan, c), rf.compositions)
    err = try
        tp_flash2(pr4, 50e5, 350.0, zf, MichelsenTPFlash(; kwf..., strict = true)); nothing
    catch e
        e
    end
    @test err isa ErrorException && startswith(err.msg, "MichelsenTPFlash did not converge: max |Δln f| = ")
    # outside the scope (RRTPFlash, activity models) nothing changes: no check, `strict` is not a field
    @test !CL.michelsen_checked(RRTPFlash(), pr3) && CL.michelsen_checked(MichelsenTPFlash(), pr3)
    wrapper = CL.__tpflash_cache_model(UNIFAC(["water", "hexane"]), 1e5, 300.0, [0.5, 0.5], :lle)
    @test !CL.michelsen_checked(MichelsenTPFlash(), wrapper)
end

# A K_tol set above its default loosens the convergence check to K_tol (at the default it is 1e-8): successive
# substitution stopped by K_tol = 1e-4 after two steps (no second-order stage) is at max |Δln f| = 2.7e-7, accepted.
@testset "MichelsenTPFlash: a loosened K_tol loosens the convergence check" begin
    z3 = [0.60, 0.35, 0.05]
    r = tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash(K_tol = 1e-4, ss_iters = 2))
    @test all(isfinite, r.fractions) && 1e-8 < lnf_spread(pr3, 320.0, r) <= 1e-4
    @test r.fractions ≈ tp_flash2(pr3, 40e5, 320.0, z3, MichelsenTPFlash()).fractions rtol = 1e-4
    @test MichelsenTPFlash().K_tol == CL.MICHELSEN_K_TOL
    @test CL.michelsen_lnf_tol(MichelsenTPFlash()) == 1e-8 && CL.michelsen_lnf_tol(MichelsenTPFlash(K_tol = 1e-12)) == 1e-8
    @test CL.michelsen_lnf_tol(MichelsenTPFlash(K_tol = 1e-4)) == 1e-4
end

# The volumes of a two-phase result belong to the returned compositions (the last successive substitution step updates
# the compositions after its volumes were solved). Volumes solved for the returned compositions give max |Δln f| of 3.1e-9
# (srk_h2s, 292 K) and 5.8e-11 (heavy oil mixture, 438.45 K); the volumes of the previous step give 1.7e-8 and 8.6e-7.
@testset "MichelsenTPFlash: volumes of the returned compositions" begin
    p, T, z = 5877e3, 292.0, [0.5, 0.1, 0.4]
    r = tp_flash2(srk_h2s, p, T, z, MichelsenTPFlash())
    @test CL.numphases(r, true) == 2
    for (k, phase) in ((1, :liquid), (2, :vapour))
        @test volume(srk_h2s, p, T, r.compositions[k]; phase, vol0 = r.volumes[k]) ≈ r.volumes[k] rtol = 1e-10
    end
    @test lnf_spread(srk_h2s, T, r) < 1e-8
    lap7 = PR(["water", "C2-C11", "C12-C16", "C17-C21", "C22-C27", "C28-C35", "C36-C49", "C50+"];
              userlocations = (; Tc = [647.37, 635.64, 701.24, 772.05, 826.3, 879.55, 936.97, 1260.0],
                               Pc = [22.12e6, 2.411e6, 1.925e6, 1.51e6, 1.229e6, 0.994e6, 0.779e6, 0.6e6],
                               Mw = [18.02, 143.66, 193.82, 263.4, 336.29, 430.48, 573.05, 1033.96],
                               acentricfactor = [0.344, 0.4645, 0.6087, 0.788, 0.9467, 1.1042, 1.273, 1.65], k = zeros(8, 8)),
              alpha_userlocations = (; acentricfactor = [0.344, 0.4645, 0.6087, 0.788, 0.9467, 1.1042, 1.273, 1.65]))
    rl = tp_flash2(lap7, 7e5, 438.45, [0.983415, 0.000325, 0.003012, 0.00257, 0.002252, 0.001912, 0.001676, 0.004838], MichelsenTPFlash())
    @test CL.numphases(rl, true) == 2 && lnf_spread(lap7, 438.45, rl) < 1e-8
end

# The final stability check must not flag a correctly converged two-phase split: the other phase is excluded as a
# trivial solution of the stability test. With noncondensables/nonvolatiles the split is constrained (a component is
# kept out of a phase), so the tangent plane is not an equilibrium condition for it: the check is skipped.
@testset "MichelsenTPFlash: final stability check on stable splits" begin
    m = MichelsenTPFlash(check_stability = true, strict = true)
    @test CL.numphases(tp_flash2(srk6a, 2e6, 140.0, z6, m), true) == 2                     # VLE
    @test CL.numphases(tp_flash2(srk_h2s, 5877e3, 292.0, [0.5, 0.1, 0.4], m), true) == 2   # VLE near the dew point
    ng7 = SRK(["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
    CL.set_k!(ng7, zeros(7, 7))
    z7 = [0.9430, 0.0270, 0.0074, 0.0049, 0.0027, 0.0010, 0.0140]
    @test CL.numphases(tp_flash2(ng7, 5.775525e6, 203.0, z7, m), true) == 2                # VLE near the critical point
    c2w = PR(["ethane", "water"]); CL.set_k!(c2w, zeros(2, 2))
    @test CL.numphases(tp_flash2(c2w, 3412200.0, 288.33, [0.5, 0.5], m), true) == 2       # LLE
    z3 = [0.60, 0.35, 0.05]
    m = MichelsenTPFlash(check_stability = true, strict = true, nonvolatiles = ["water"])
    @test CL.numphases(tp_flash2(pr3, 40e5, 320.0, z3, m), true) == 2
end

@testset "MichelsenTPFlash: LLE->VLE retry prefers a converged result" begin
    res(g) = CL.FlashResult([[0.5, 0.5], [0.4, 0.6]], [0.5, 0.5], [1e-4, 1e-3], CL.FlashData(1e5, 300.0, g, -1))
    @test CL.michelsen_keep_vle(res(NaN), "no phase split (β = NaN)", res(-1.0), nothing)   # failed LLE, converged VLE
    @test !CL.michelsen_keep_vle(res(-1.0), nothing, res(NaN), "no phase split (β = NaN)")
    @test !CL.michelsen_keep_vle(res(NaN), "no phase split (β = NaN)", res(NaN), "max |Δln f| = 1.0e-3")
    @test CL.michelsen_keep_vle(res(-1.0), nothing, res(-2.0), nothing)                      # both converged: lower g
    @test !CL.michelsen_keep_vle(res(-2.0), nothing, res(-1.0), nothing)
    # a single-phase :vle result does not replace a failed liquid-liquid split (it ignores the LL instability)
    res1(g) = CL.FlashResult([[0.5, 0.5], [0.4, 0.6]], [1.0, 0.0], [1e-4, 1e-3], CL.FlashData(1e5, 300.0, g, 2))
    @test !CL.michelsen_keep_vle(res(NaN), "max |Δln f| = 1.4e-6", res1(-1.0), nothing)
    @test CL.michelsen_keep_vle(res(-1.0), nothing, res1(-2.0), nothing)                     # both converged: lower g
    # PR hexane/water at 353.15 K, 5.03 bar with 3 SS iterations: the liquid-liquid split stops at max |Δln f| = 1.4e-6 (2 Newton
    # iterations, no polish step accepted) and the :vle retry finds one liquid, with a higher g. The result is not that
    # single liquid: the extra round of the convergence check (successive substitution from the stopped split, then the
    # second-order stage again) converges the liquid-liquid split of the default settings (not the failed split, NaN).
    hw = PR(["hexane", "water"]); CL.set_k!(hw, zeros(2, 2))
    r = tp_flash2(hw, 502800.0, 353.15, [0.5, 0.5], MichelsenTPFlash(ss_iters = 3))
    r_def = tp_flash2(hw, 502800.0, 353.15, [0.5, 0.5], MichelsenTPFlash())
    @test CL.numphases(r, true) == 2 && r.data.vapour_idx == -1 && lnf_spread(hw, 353.15, r) < 1e-8
    @test r.fractions ≈ r_def.fractions atol = 1e-7
end

# When the liquid-liquid flash and its :vle retry reach the same split (a phase that is liquid-like by the Π criterion
# in one flash and the vapour in the other), their Gibbs energies differ by rounding only (|Δg| ≤ 3.1e-15 on 12 states,
# most of them PR CO2/water/methane at 240-300 K and 40-100 bar), and the last bits of g picked the label. When both
# results are two-phase splits, the liquid-liquid one is kept unless the :vle one is lower by more than 1e-9·(1 + |g|),
# the margin of michelsen_replaces. A single phase against a split keeps the plain comparison (the lower g wins): the
# margin must not make a single liquid win over a lower split (michelsen_replaces_single favours the split).
@testset "MichelsenTPFlash: LLE->VLE retry keeps the liquid-liquid result at a tie" begin
    res(g, vapour_idx) = CL.FlashResult([[0.5, 0.5], [0.4, 0.6]], [0.5, 0.5], [1e-4, 1e-3], CL.FlashData(1e5, 300.0, g, vapour_idx))
    g = -7.461619452
    margin = 1e-9*(1 + abs(g))
    @test !CL.michelsen_keep_vle(res(g, -1), nothing, res(prevfloat(g), 2), nothing)       # lower by one ulp: a tie
    @test !CL.michelsen_keep_vle(res(g, -1), nothing, res(g - 0.5margin, 2), nothing)      # lower within the margin
    @test CL.michelsen_keep_vle(res(g, -1), nothing, res(g - 2margin, 2), nothing)         # lower beyond the margin
    @test !CL.michelsen_keep_vle(res(g, -1), nothing, res(g + 0.5margin, 2), nothing)
    # a failed liquid-liquid split (g = NaN) is still replaced by a converged two-phase :vle split
    @test CL.michelsen_keep_vle(res(NaN, -1), "max |Δln f| = 1.0e-6", res(g, 2), nothing)
    # a single phase against a split: no margin
    res1(g, vapour_idx) = CL.FlashResult([[0.5, 0.5], [0.4, 0.6]], [1.0, 0.0], [1e-4, 1e-3], CL.FlashData(1e5, 300.0, g, vapour_idx))
    @test CL.michelsen_keep_vle(res1(g, -1), nothing, res(g - 0.5margin, 2), nothing)       # single liquid vs split
    @test CL.michelsen_keep_vle(res(g, -1), nothing, res1(g - 0.5margin, 2), nothing)       # split vs single phase
    # a real tie: PR CO2/water/methane at 250 K, 100 bar. The liquid-liquid flash and its :vle flash reach the same
    # split, labelled LL and LV, with g equal to within rounding; the liquid-liquid result is kept
    z3, p3, T3 = [0.60, 0.35, 0.05], 100e5, 250.0
    ll, _, _ = CL.tp_flash_michelsen_result(pr3, p3, T3, z3, MichelsenTPFlash())
    vl, _, _ = CL.tp_flash_michelsen_result(pr3, p3, T3, z3, MichelsenTPFlash(), :vle)
    @test CL.numphases(ll, true) == 2 && ll.data.vapour_idx == -1
    @test CL.numphases(vl, true) == 2 && vl.data.vapour_idx == 2
    dx(a, b) = maximum(maximum(abs.(a[i] .- b[i])) for i in 1:2) #phases matched by composition, in either order
    @test abs(vl.data.g - ll.data.g) <= 1e-12
    @test min(dx(ll.compositions, vl.compositions), dx(ll.compositions, reverse(vl.compositions))) < 1e-10
    r = tp_flash2(pr3, p3, T3, z3, MichelsenTPFlash())
    @test CL.numphases(r, true) == 2 && r.data.vapour_idx == -1
end

@testset "MichelsenTPFlash: CEM polish keeps stability, strict and check_stability" begin
    r = tp_flash2(pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MichelsenTPFlash())
    m = CL.cem_polish_method(MichelsenTPFlash(stability = false, strict = true, check_stability = true), r)
    @test m isa MichelsenTPFlash && !m.stability && m.strict && m.check_stability
end

# Verification of a converged two-phase split and restart from the trial phase of its stability test (Michelsen &
# Mollerup 2007, ch. 10): by default for splits that started from the stability test of the feed, with
# check_stability = true for every converged two-phase result.
"reduced Gibbs energy Σₖ βₖ Σᵢ xᵢₖ ln fᵢₖ (f in Pa) of a flash result, at its volumes"
g_rt(model, p, T, r) = sum(r.fractions[k] * sum(x .* (log.(x) .+ log.(CL.VT_fugacity_coefficient(model, r.volumes[k], T, x)) .+ log(p)))
                           for (k, x) in enumerate(r.compositions))
"no trial phase with tm < -1e-8 from the tangent plane of phase 1 (phase 2 a trivial solution of the test)"
function stable_split(model, p, T, r)
    (x, y), v = r.compositions, r.volumes[1]
    d = log.(x) .+ log.(CL.VT_fugacity_coefficient(model, v, T, x))
    tms = tpd(model, p, T, x; di = d, trivial = [y], reduced = true)[2]   # every component of x, also a trace below 4·eps
    return isempty(tms) || minimum(tms) >= -1e-8
end
both_liquid(model, T, r) = all(k -> CL.VT_identify_phase(model, r.volumes[k], T, r.compositions[k]) == :liquid, 1:2)

@testset "MichelsenTPFlash: verify-and-restart after a split from the stability test" begin
    # Lapene et al. 2010 (toluene/benzene/water, PR, kij = 0), 343 K, 1 atm: two liquids. The split from the lowest-tm
    # stationary point (a benzene-rich liquid against the vapour-like feed) converges to an unstable vapour-liquid split
    # (G/RT 10.8258); the stability test of that split finds a water-rich liquid, and the restart from it with the
    # benzene-rich liquid gives the liquid-liquid minimum (G/RT 10.77237, as the Rachford-Rice-based initialisation).
    ω = [0.262, 0.212, 0.344]
    wbt = PR(["toluene", "benzene", "water"]; userlocations = (; Tc = [593.0, 562.0, 647.0], Pc = [4.10e6, 4.89e6, 22.05e6],
             Mw = [92.13, 78.11, 18.02], acentricfactor = ω, k = zeros(3, 3)), alpha_userlocations = (; acentricfactor = ω))
    p, T, z = 101325.0, 343.0, [0.01, 0.70, 0.29]
    rref = tp_flash2(wbt, p, T, z, MichelsenTPFlash(stability = false))
    @test both_liquid(wbt, T, rref)
    @test g_rt(wbt, p, T, rref) ≈ 10.772368 atol = 1e-6
    for r in (tp_flash2(wbt, p, T, z, MichelsenTPFlash()), tp_flash2(wbt, p, T, z))
        @test CL.numphases(r, true) == 2 && both_liquid(wbt, T, r)
        @test lnf_spread(wbt, T, r) < 1e-8 && stable_split(wbt, p, T, r)
        @test abs(g_rt(wbt, p, T, r) - g_rt(wbt, p, T, rref)) < 1e-6
    end
    xij, _, _ = tp_flash(wbt, p, T, z)
    @test size(xij, 1) == 2
    @test sort([xij[k, 3] for k in 1:2]) ≈ sort([x[3] for x in rref.compositions]) atol = 1e-6   # water in both liquids
    # Lapene et al. 2010 heavy oil/water at 7 bar, 438.20 K: two liquids (the split from the heavy-liquid stationary
    # point converges to a vapour-liquid split, unstable against a water-rich liquid)
    lap7 = PR(["water", "C2-C11", "C12-C16", "C17-C21", "C22-C27", "C28-C35", "C36-C49", "C50+"];
              userlocations = (; Tc = [647.37, 635.64, 701.24, 772.05, 826.3, 879.55, 936.97, 1260.0],
                               Pc = [22.12e6, 2.411e6, 1.925e6, 1.51e6, 1.229e6, 0.994e6, 0.779e6, 0.6e6],
                               Mw = [18.02, 143.66, 193.82, 263.4, 336.29, 430.48, 573.05, 1033.96],
                               acentricfactor = [0.344, 0.4645, 0.6087, 0.788, 0.9467, 1.1042, 1.273, 1.65], k = zeros(8, 8)),
              alpha_userlocations = (; acentricfactor = [0.344, 0.4645, 0.6087, 0.788, 0.9467, 1.1042, 1.273, 1.65]))
    z7 = [0.983415, 0.000325, 0.003012, 0.00257, 0.002252, 0.001912, 0.001676, 0.004838]
    r = tp_flash2(lap7, 7e5, 438.2, z7, MichelsenTPFlash())
    @test CL.numphases(r, true) == 2 && both_liquid(lap7, 438.2, r)
    @test lnf_spread(lap7, 438.2, r) < 1e-8 && stable_split(lap7, 7e5, 438.2, r)
    # Stateva & Tsvetkov 1994, N2-rich mixture at 150.3 K, 40.53 bar: two liquids (the first split converges to an
    # unstable vapour-liquid split, tm -3.9e-5)
    r = tp_flash2(srk6a, 4.053e6, 150.3, z6, MichelsenTPFlash())
    @test CL.numphases(r, true) == 2 && both_liquid(srk6a, 150.3, r)
    @test lnf_spread(srk6a, 150.3, r) < 1e-8 && stable_split(srk6a, 4.053e6, 150.3, r)
end

@testset "MichelsenTPFlash: check_stability verifies every two-phase result and restarts" begin
    # methane/nonane/water (PR, kij = 0), 350 K, 100 bar: a three-phase state. The split from the Wilson K-values is a
    # vapour-liquid split, not verified by default. With check_stability = true its stability test finds a third phase,
    # the restart gives a liquid-liquid split with a lower Gibbs energy, which is still unstable: `strict` throws.
    c1c9w = PR(["methane", "nonane", "water"]); CL.set_k!(c1c9w, zeros(3, 3))
    p, T, z = 100e5, 350.0, [0.4, 0.2, 0.4]
    r0 = tp_flash2(c1c9w, p, T, z, MichelsenTPFlash())
    r1 = tp_flash2(c1c9w, p, T, z, MichelsenTPFlash(check_stability = true))
    @test !stable_split(c1c9w, p, T, r0)
    @test all(isfinite, r1.fractions) && CL.numphases(r1, true) == 2 && lnf_spread(c1c9w, T, r1) < 1e-8
    @test g_rt(c1c9w, p, T, r1) < g_rt(c1c9w, p, T, r0) - 1e-6
    err = try
        tp_flash2(c1c9w, p, T, z, MichelsenTPFlash(check_stability = true, strict = true)); nothing
    catch e
        e
    end
    @test err isa ErrorException && startswith(err.msg, "MichelsenTPFlash: two-phase result is unstable (tm = ")
    # pr4 at 300 K, 20 bar (three phases): the restarts find no lower Gibbs energy; the result is returned, or thrown
    zf = [0.30, 0.10, 0.20, 0.40]
    rd = tp_flash2(pr4, 20e5, 300.0, zf, MichelsenTPFlash())
    rc = tp_flash2(pr4, 20e5, 300.0, zf, MichelsenTPFlash(check_stability = true))
    @test all(isfinite, rc.fractions) && g_rt(pr4, 20e5, 300.0, rc) <= g_rt(pr4, 20e5, 300.0, rd) + 1e-10
    # pr4 at 280 K, 60 bar: butane at 5.6e-17 in the water-rich liquid (below the index_reduction threshold) stays in
    # the stability test of the result; the restart is built with all four components
    rs = tp_flash2(pr4, 60e5, 280.0, zf, MichelsenTPFlash(check_stability = true))
    @test length(rs.compositions[1]) == 4 && all(isfinite, rs.fractions)
    err = try
        tp_flash2(pr4, 60e5, 280.0, zf, MichelsenTPFlash(check_stability = true, strict = true)); nothing
    catch e
        e
    end
    @test err isa ErrorException && occursin("a third phase exists", err.msg)
end

@testset "MichelsenTPFlash: the verification leaves a stable split unchanged" begin
    # the flash result equals the split before its verification, bit for bit: a split from the Wilson K-values (not
    # verified by default) and a stable split from the stability test (verified: no trial phase with tm < -1e-8)
    z3 = [0.60, 0.35, 0.05]
    c2w = PR(["ethane", "water"]); CL.set_k!(c2w, zeros(2, 2))
    for (model, p, T, z) in ((pr3, 40e5, 320.0, z3), (c2w, 3412200.0, 288.33, [0.5, 0.5]))
        for m in (MichelsenTPFlash(), MichelsenTPFlash(check_stability = true))
            r = CL.tp_flash_impl(model, p, T, z, m)
            r_split = first(CL.tp_flash_michelsen_result(model, p, T, z, m))
            @test r.fractions == r_split.fractions && r.compositions == r_split.compositions && r.volumes == r_split.volumes
        end
    end
end

@testset "MichelsenTPFlash: check_stability on initial points and with stability = false" begin
    # methane/nonane/water (PR, kij = 0), 350 K, 100 bar (three phases). From an initial point (K0 = Wilson K-values,
    # flash_result, x0/y0) or with the Rachford-Rice-based initialisation, the split is vapour-liquid (G/RT 13.0595,
    # unstable). With check_stability = true its stability test restarts it: the liquid-liquid split (G/RT 12.5729) is
    # kept, and it is still unstable, so `strict` throws.
    c1c9w = PR(["methane", "nonane", "water"]); CL.set_k!(c1c9w, zeros(3, 3))
    p, T, z = 100e5, 350.0, [0.4, 0.2, 0.4]
    r0 = tp_flash2(c1c9w, p, T, z, MichelsenTPFlash())
    x0, y0 = r0.compositions
    for kw in ((stability = false,), (K0 = CL.wilson_k_values(c1c9w, p, T),), (flash_result = r0,), (x0 = x0, y0 = y0))
        r_plain = tp_flash2(c1c9w, p, T, z, MichelsenTPFlash(; kw...))
        r_check = tp_flash2(c1c9w, p, T, z, MichelsenTPFlash(; kw..., check_stability = true))
        @test r_plain.data.vapour_idx == 2 && !stable_split(c1c9w, p, T, r_plain)
        @test all(isfinite, r_check.fractions) && lnf_spread(c1c9w, T, r_check) < 1e-8
        @test r_check.data.vapour_idx == -1 && both_liquid(c1c9w, T, r_check)                # the restart was kept
        @test g_rt(c1c9w, p, T, r_check) < g_rt(c1c9w, p, T, r_plain) - 1e-6
        err = try
            tp_flash2(c1c9w, p, T, z, MichelsenTPFlash(; kw..., check_stability = true, strict = true)); nothing
        catch e
            e
        end
        @test err isa ErrorException && occursin("a third phase exists", err.msg)
    end
end

@testset "MichelsenTPFlash: verify-and-restart respects equilibrium = :vle and :lle" begin
    # toluene/benzene/water at 343 K, 1 atm (see above): two liquids. With :vle the split stays vapour-liquid
    # (G/RT 10.82580, the same split as without the stability test): its stability test finds the water-rich liquid,
    # the liquid-liquid pair is skipped and the vapour-liquid restart (β = 0.990, higher G) is not kept. With :lle the
    # result is the liquid-liquid minimum.
    ω = [0.262, 0.212, 0.344]
    wbt = PR(["toluene", "benzene", "water"]; userlocations = (; Tc = [593.0, 562.0, 647.0], Pc = [4.10e6, 4.89e6, 22.05e6],
             Mw = [92.13, 78.11, 18.02], acentricfactor = ω, k = zeros(3, 3)), alpha_userlocations = (; acentricfactor = ω))
    p, T, z = 101325.0, 343.0, [0.01, 0.70, 0.29]
    logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
    rv = Base.CoreLogging.with_logger(() -> tp_flash2(wbt, p, T, z, MichelsenTPFlash(equilibrium = :vle, verbose = true)), logger)
    msgs = [string(l.message) for l in logger.logs]
    restarts = filter(m -> startswith(m, "new split from a trial phase"), msgs)
    @test any(m -> occursin("new splits from the trial phase", m), msgs)                       # the verification ran
    @test length(restarts) == 1 && occursin("(:liquid, :vapour)", only(restarts))            # no liquid-liquid pair
    @test rv.data.vapour_idx == 2 && CL.numphases(rv, true) == 2 && lnf_spread(wbt, T, rv) < 1e-8
    rv_rr = tp_flash2(wbt, p, T, z, MichelsenTPFlash(equilibrium = :vle, stability = false))
    @test g_rt(wbt, p, T, rv) ≈ g_rt(wbt, p, T, rv_rr) atol = 1e-7                           # restart not kept
    @test g_rt(wbt, p, T, rv) ≈ 10.825795 atol = 1e-6
    @test_throws ErrorException tp_flash2(wbt, p, T, z, MichelsenTPFlash(equilibrium = :vle, check_stability = true, strict = true))
    for m in (MichelsenTPFlash(equilibrium = :lle), MichelsenTPFlash(equilibrium = :lle, check_stability = true, strict = true))
        rl = tp_flash2(wbt, p, T, z, m)
        @test rl.data.vapour_idx == -1 && both_liquid(wbt, T, rl) && lnf_spread(wbt, T, rl) < 1e-8
        @test stable_split(wbt, p, T, rl)
        @test g_rt(wbt, p, T, rl) ≈ 10.772368 atol = 1e-6
    end
end

# With ss_iters = 0 no successive substitution step builds the phase compositions from the K-values: the second-order
# stage starts from the Rachford-Rice split of the initial K-values (not from x = y = z, the trivial solution).
@testset "MichelsenTPFlash: ss_iters = 0 starts from the Rachford-Rice split of the initial K-values" begin
    c1c3 = PR(["methane", "propane"])
    p, T, z = 50e5, 250.0, [0.5, 0.5]
    r = tp_flash2(c1c3, p, T, z, MichelsenTPFlash())
    for kw in ((; ss_iters = 0), (; ss_iters = 0, second_order = false), (; ss_iters = 0, stability = false),
               (; ss_iters = 0, K0 = CL.wilson_k_values(c1c3, p, T)))
        r0 = tp_flash2(c1c3, p, T, z, MichelsenTPFlash(; kw...))
        @test r0.fractions ≈ r.fractions atol = 1e-8
        @test lnf_spread(c1c3, T, r0) < 1e-8
    end
    # pr4 without CO2 at 350 K, 50 bar (a split from the Wilson K-values): BFGS from x = y = z ended on the feed as a
    # single vapour (tm = -37 against a water-rich liquid), returned as a converged result. From the Rachford-Rice split
    # it stops above the convergence check (max |Δln f| = 1.2e-2); the extra round after it (successive substitution from
    # that split, then BFGS again) converges to the vapour-liquid split of the default settings (a three-phase state)
    z4 = [0.3, 0.0, 0.2, 0.5]
    r4 = tp_flash2(pr4, 50e5, 350.0, z4, MichelsenTPFlash(ss_iters = 0, second_order = false))
    r4_def = tp_flash2(pr4, 50e5, 350.0, z4, MichelsenTPFlash())
    @test CL.numphases(r4, true) == 2 && lnf_spread(pr4, 350.0, r4) < 1e-8
    @test all(c -> iszero(c[2]), r4.compositions)      # the absent CO2 keeps its zero
    @test r4.fractions ≈ r4_def.fractions atol = 1e-7
    err = try
        tp_flash2(pr4, 50e5, 350.0, z4, MichelsenTPFlash(ss_iters = 0, second_order = false, strict = true)); nothing
    catch e
        e
    end
    @test err === nothing
    # SRK 7-component natural gas at 203 K, 57 atm (Michelsen 1982b, Table 1, point F): the split starts from a
    # stationary point of the stability test, whose initial point includes the first composition step, so ss_iters = 0
    # gives the verified split of ss_iters = 1 (the Rachford-Rice root of the stationary-point K-values is the incipient
    # phase, β = 0, so that start is not used)
    ng7 = SRK(["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
    CL.set_k!(ng7, zeros(7, 7))
    p7, T7, z7 = 5.775525e6, 203.0, [0.9430, 0.0270, 0.0074, 0.0049, 0.0027, 0.0010, 0.0140]
    for kw in (NamedTuple(), (; second_order = false), (; second_order = true), (; K_tol = 1e-4))
        r0 = tp_flash2(ng7, p7, T7, z7, MichelsenTPFlash(; ss_iters = 0, kw...))
        r1 = tp_flash2(ng7, p7, T7, z7, MichelsenTPFlash(; ss_iters = 1, kw...))
        @test CL.numphases(r1, true) == 2 && lnf_spread(ng7, T7, r1) < max(1e-8, get(kw, :K_tol, 0.0))
        @test r0.fractions ≈ r1.fractions atol = 1e-12
        @test all(k -> isapprox(r0.compositions[k], r1.compositions[k], atol = 1e-12), 1:2)
    end
end

# A single-phase result whose active phase has a NaN volume is a failed flash: NaN-filled, and `strict` throws. PC-SAFT
# water/hexane at 300 K, 1 bar from a liquid-liquid initial point with one successive substitution step: the split
# collapses onto the y phase of the vapour-liquid pair, and the feed has no vapour root.
@testset "MichelsenTPFlash: a single-phase result with NaN is a failed flash" begin
    wh = PCSAFT(["water", "hexane"])
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    kw = (; x0 = [0.006784318499559065, 0.9932156815004409], y0 = [0.9999819609313855, 1.8039068614540815e-5], K_tol = 1e-12,
          ss_iters = 1, nacc = 0)
    r = tp_flash2(wh, p, T, z, MichelsenTPFlash(; kw...))
    @test all(isnan, r.fractions) && all(isnan, r.volumes) && all(c -> all(isnan, c), r.compositions)
    err = try
        tp_flash2(wh, p, T, z, MichelsenTPFlash(; kw..., strict = true)); nothing
    catch e
        e
    end
    @test err isa ErrorException && startswith(err.msg, "MichelsenTPFlash did not converge: single phase with a non-finite")
end

# A split from a stationary point with tm ≥ -1e-8 (the threshold of the verification of a split) that collapses to one
# phase: the feed is stable to that tolerance and is returned as one phase, as a stable feed (not a failure, NaN).
# SRK 7-component natural gas (Michelsen 1982b, kij = 0) 1e-8 below its bubble pressure at 200 K (stationary point
# tm = -4.6e-10), and 1e-6 inside the liquid end of the tie line at 203 K, 57 atm (tm = -2.4e-9).
@testset "MichelsenTPFlash: collapse of a split from a stationary point near the tangent plane" begin
    ng7 = SRK(["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
    CL.set_k!(ng7, zeros(7, 7))
    z7 = [0.943, 0.027, 0.0074, 0.0049, 0.0027, 0.001, 0.014]
    ztl = [0.9194413088607831, 0.03771123695082167, 0.012845637971434069, 0.0101015635757522, 0.006337469488284906,
           0.002579362408048186, 0.01098342074487593]
    for (p, T, z) in ((5.490580528931948e6, 200.0, z7), (5.775525e6, 203.0, ztl))
        r = tp_flash2(ng7, p, T, z, MichelsenTPFlash())
        i = findfirst(!iszero, r.fractions)
        @test CL.numphases(r, true) == 1
        @test r.compositions[i] ≈ z ./ sum(z)
        @test r.volumes[i] ≈ volume(ng7, p, T, z, phase = :liquid) rtol = 1e-10
        err = try
            tp_flash2(ng7, p, T, z, MichelsenTPFlash(strict = true)); nothing
        catch e
            e
        end
        @test err === nothing
    end
end

# A split from a stationary point with tm < -1e-8 that collapses (also when it breaks down with NaN K-values in
# successive substitution) is retried from the next stationary point of the same stability test, then from the
# Rachford-Rice-based initialisation (not a failure, NaN). PC-SAFT water/hexane at 474 K, 71.7 bar and 552 K,
# 184.6 bar: the split from the vapour-like stationary point (lowest tm) fails in its first step; the liquid-liquid split
# is the one that stability = false finds.
@testset "MichelsenTPFlash: retry after the collapse of a split from a stationary point" begin
    wh = PCSAFT(["water", "hexane"])
    for (T, p, z) in ((474.172123933398, 7.165760080733209e6, [0.8384871383980812, 0.16151286160191883]),
                      (552.181842832942, 1.8459380528251424e7, [0.9429982853851793, 0.05700171461482067]))
        r = tp_flash2(wh, p, T, z, MichelsenTPFlash())
        r_rr = tp_flash2(wh, p, T, z, MichelsenTPFlash(stability = false))
        @test CL.numphases(r, true) == 2 && lnf_spread(wh, T, r) < 1e-8
        @test r.data.vapour_idx == r_rr.data.vapour_idx
        @test r.fractions ≈ r_rr.fractions atol = 1e-7
        @test maximum(maximum(abs.(r.compositions[k] .- r_rr.compositions[k])) for k in 1:2) < 1e-7
        err = try
            tp_flash2(wh, p, T, z, MichelsenTPFlash(strict = true)); nothing
        catch e
            e
        end
        @test err === nothing
    end
end

# A two-phase split from the second-order stage that fails the convergence check only on max |Δln f|, where the flash
# would otherwise fail, gets one extra round: successive substitution from its K-values (at least the default 15
# iterations), then the second-order stage again (not a failure, NaN). PC-SAFT water/hexane at 300 K, 1 bar with
# ss_iters = 1 (Newton stopped at max |Δln f| = 3.1e-6), and pr4 at 350 K, 50 bar, :vle with ss_iters = 1 and BFGS
# (stopped at 1.4e-6): the splits of the default settings.
@testset "MichelsenTPFlash: one extra round when the second-order stage ends above the tolerance" begin
    wh = PCSAFT(["water", "hexane"])
    for (model, p, T, z, kw) in ((wh, 1e5, 300.0, [0.5, 0.5], (; ss_iters = 1)),
                                 (pr4, 50e5, 350.0, [0.3, 0.1, 0.2, 0.4], (; equilibrium = :vle, ss_iters = 1, second_order = false)))
        r = tp_flash2(model, p, T, z, MichelsenTPFlash(; kw...))
        r_def = tp_flash2(model, p, T, z, MichelsenTPFlash(; equilibrium = get(kw, :equilibrium, :unknown)))
        @test CL.numphases(r, true) == 2 && lnf_spread(model, T, r) < 1e-8
        @test r.fractions ≈ r_def.fractions atol = 1e-7
        @test maximum(maximum(abs.(r.compositions[k] .- r_def.compositions[k])) for k in 1:2) < 1e-7
        err = try
            tp_flash2(model, p, T, z, MichelsenTPFlash(; kw..., strict = true)); nothing
        catch e
            e
        end
        @test err === nothing
    end
end

# A trace component at 1e-14 or 1e-15 (above the index-reduction threshold) in the Newton stage: its ideal-mixture
# hessian term zᵢ/(lᵢvᵢ) ≈ 1e14-1e16 set the pivot tolerance of the modified Cholesky factorization (relative to the
# largest element), which then replaced bulk pivots in every Newton step (an unscaled system gives NaN, max |Δln f| up to 8.6e-4). The
# system is scaled before the factorization. SRK 7-component natural gas with a hexane trace (203 K, 57 atm) and a
# nitrogen trace (210 K, 60 atm), pr4 with a water trace (350 K, 100 bar): the split without the trace component.
@testset "MichelsenTPFlash: trace components in the Newton stage" begin
    ng7 = SRK(["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
    CL.set_k!(ng7, zeros(7, 7))
    z7 = [0.9430, 0.0270, 0.0074, 0.0049, 0.0027, 0.0010, 0.0140]
    for (model, p, T, z0, k) in ((ng7, 57 * 101325.0, 203.0, z7, 6), (ng7, 60 * 101325.0, 210.0, z7, 7),
                                 (pr4, 100e5, 350.0, [0.3, 0.1, 0.2, 0.4], 4))
        z_ref = copy(z0); z_ref[k] = 0.0
        r_ref = tp_flash2(model, p, T, z_ref ./ sum(z_ref), MichelsenTPFlash())
        for τ in (1e-14, 1e-15)
            z = copy(z0); z[k] = τ; z ./= sum(z)
            r = tp_flash2(model, p, T, z, MichelsenTPFlash())
            @test CL.numphases(r, true) == 2 && lnf_spread(model, T, r) < 1e-8      # the trace component included
            @test r.fractions ≈ r_ref.fractions atol = 1e-7
            _, failure, _ = CL.tp_flash_michelsen_result(model, p, T, z, MichelsenTPFlash())   # without the extra round
            @test failure === nothing
        end
    end
end

# The scaled Newton system at a start on a phase boundary: PR propane/pentane (kij = 0.35) at 150 K, 50 bar from the
# initial K-values of the Rachford-Rice-based initialisation (tp_flash_K0, from the Wilson K-values; both below one:
# Rachford-Rice has no root, the initial point is the bubble point, β = 2.2e-16) with ss_iters = 0. A scale from the phase amounts, sqrt(lᵢvᵢ/zᵢ) ≈ sqrt(eps) there, made the curvature along the amount of
# the incipient phase fall below the pivot tolerance of the factorization: Newton stayed at β = 0, one liquid with
# tm = -10.6. The feed-based scale gives the liquid-liquid split of the default settings.
@testset "MichelsenTPFlash: Newton stage from a start on a phase boundary" begin
    ucst = PR(["propane", "pentane"]); CL.set_k!(ucst, symk(2, [(1,2)=>0.35]))
    p, T, z = 50e5, 150.0, [0.5, 0.5]
    K0 = CL.tp_flash_K0(ucst, p, T, z)
    r_def = tp_flash2(ucst, p, T, z, MichelsenTPFlash())
    @test CL.numphases(r_def, true) == 2 && both_liquid(ucst, T, r_def) && stable_split(ucst, p, T, r_def)
    for kw in ((; stability = false), (; equilibrium = :lle), (; equilibrium = :lle, stability = false))
        r = tp_flash2(ucst, p, T, z, MichelsenTPFlash(; kw..., K0, ss_iters = 0))
        @test CL.numphases(r, true) == 2 && lnf_spread(ucst, T, r) < 1e-8 && stable_split(ucst, p, T, r)
        @test r.fractions ≈ r_def.fractions atol = 1e-7
        @test g_rt(ucst, p, T, r) ≈ g_rt(ucst, p, T, r_def) atol = 1e-9
    end
end

# noncondensables/nonvolatiles and a feed that the (unconstrained) stability test finds stable: the constrained split
# from the Rachford-Rice-based initialisation (Wilson K-values), as with stability = false, not the feed as one phase.
# PR methane/hexadecane at 400 K, 100 bar, z = [0.3, 0.7]: one liquid without constraints; with methane
# noncondensable, a methane-rich vapour and a liquid without methane.
@testset "MichelsenTPFlash: noncondensables and nonvolatiles with a stable feed" begin
    c1c16 = PR(["methane", "hexadecane"])
    p, T, z = 100e5, 400.0, [0.3, 0.7]
    @test CL.numphases(tp_flash2(c1c16, p, T, z, MichelsenTPFlash()), true) == 1
    for kw in ((; noncondensables = ["methane"]), (; noncondensables = ["methane"], nonvolatiles = ["hexadecane"]))
        r = tp_flash2(c1c16, p, T, z, MichelsenTPFlash(; kw...))
        r_rr = tp_flash2(c1c16, p, T, z, MichelsenTPFlash(; kw..., stability = false))
        @test CL.numphases(r, true) == 2 && r.data.vapour_idx == r_rr.data.vapour_idx
        @test r.fractions ≈ r_rr.fractions atol = 1e-12
        @test all(k -> isapprox(r.compositions[k], r_rr.compositions[k], atol = 1e-12), 1:2)
        liquid = r.compositions[r.data.vapour_idx == 1 ? 2 : 1]
        @test iszero(liquid[1])                               # no methane in the liquid
    end
    # the same after the collapse of a split from a stationary point near the tangent plane (tm = -4.6e-10, see the
    # previous testset): SRK 7-component natural gas 1e-8 below its bubble pressure at 200 K
    ng7 = SRK(["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
    CL.set_k!(ng7, zeros(7, 7))
    p, T, z = 5.490580528931948e6, 200.0, [0.943, 0.027, 0.0074, 0.0049, 0.0027, 0.001, 0.014]
    for kw in ((; noncondensables = ["nitrogen"]), (; nonvolatiles = ["hexane"]))
        r = tp_flash2(ng7, p, T, z, MichelsenTPFlash(; kw...))
        r_rr = tp_flash2(ng7, p, T, z, MichelsenTPFlash(; kw..., stability = false))
        @test isequal(r.fractions, r_rr.fractions) && isequal(r.compositions, r_rr.compositions)
    end
end

# equilibrium = :lle on a feed without a liquid-like root: the liquid-liquid stability test has no trial phase for such
# a feed, which does not prove it stable. The Rachford-Rice-based liquid-liquid initialisation is used instead (as with
# stability = false); for pr4 at 350 K, 50 bar it finds no split: a failed result (NaN; `strict` throws), not the
# vapour as a stable single phase.
@testset "MichelsenTPFlash: equilibrium = :lle on a feed without a liquid root" begin
    p, T = 50e5, 350.0
    for z in ([0.3, 0.1, 0.2, 0.4], [0.3, 0.0, 0.2, 0.5])
        r = tp_flash2(pr4, p, T, z, MichelsenTPFlash(equilibrium = :lle))
        r_rr = tp_flash2(pr4, p, T, z, MichelsenTPFlash(equilibrium = :lle, stability = false))
        @test all(isnan, r.fractions)
        @test isequal(r.fractions, r_rr.fractions)
        @test_throws ErrorException tp_flash2(pr4, p, T, z, MichelsenTPFlash(equilibrium = :lle, strict = true))
    end
end

# check_stability under equilibrium = :lle or :vle: the restarts pair only the allowed phase kinds, so a kept split can
# stay unstable because a split of the excluded kind has a lower Gibbs energy (two phases, no third phase), and the
# message says so. PR propane/pentane with kij = 0.35 (a synthetic system with liquid-liquid splitting) at 326.06 K,
# 20 bar, :lle: the global minimum is a vapour-liquid split. Toluene/benzene/water (Lapene et al. 2010) at 343 K,
# 1 atm, :vle: two liquids.
@testset "MichelsenTPFlash: check_stability message under equilibrium = :lle and :vle" begin
    ucst = PR(["propane", "pentane"]); CL.set_k!(ucst, symk(2, [(1,2)=>0.35]))
    ω = [0.262, 0.212, 0.344]
    wbt = PR(["toluene", "benzene", "water"]; userlocations = (; Tc = [593.0, 562.0, 647.0], Pc = [4.10e6, 4.89e6, 22.05e6],
             Mw = [92.13, 78.11, 18.02], acentricfactor = ω, k = zeros(3, 3)), alpha_userlocations = (; acentricfactor = ω))
    for (model, p, T, z, eq) in ((ucst, 2.0e6, 326.059075692708, [0.5, 0.5], :lle), (wbt, 101325.0, 343.0, [0.01, 0.70, 0.29], :vle))
        err = try
            tp_flash2(model, p, T, z, MichelsenTPFlash(equilibrium = eq, check_stability = true, strict = true)); nothing
        catch e
            e
        end
        @test err isa ErrorException && startswith(err.msg, "MichelsenTPFlash: two-phase result is not globally stable (tm = ")
        @test occursin("excluded by equilibrium = :$eq", err.msg) && !occursin("a third phase exists", err.msg)
        logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
        r = Base.CoreLogging.with_logger(() -> tp_flash2(model, p, T, z, MichelsenTPFlash(equilibrium = eq, check_stability = true, verbose = true)), logger)
        @test CL.numphases(r, true) == 2
        @test any(l -> occursin("excluded by equilibrium = :$eq", string(l.message)), logger.logs)
    end
end

# check_stability on a single-phase result: a stability test of its active phase (the feed; the test of the stability-
# based flow is reused when it decided the single phase), a new split from a stationary point with tm < -1e-8 that
# `equilibrium` allows, and a report if the single phase stays unstable. SRK
# methane/H2S (kij = 0.08) at 190 K, 40.52 bar from K0 = [2, 2]: the Rachford-Rice-based flow returns one liquid
# (tm = -0.086); the restart gives the liquid-liquid split of the default settings. SRK 7-component natural gas at
# 203 K, 57 atm with stability = false and ss_iters = 0: one liquid (tm = -1.6e-3); the restart gives the split of the
# default settings.
@testset "MichelsenTPFlash: check_stability verifies single-phase results" begin
    c1h2s = SRK(["methane", "hydrogen sulfide"]); CL.set_k!(c1h2s, symk(2, [(1,2)=>0.08]))
    p, T, z = 40.52e5, 190.0, [0.5, 0.5]
    r_def = tp_flash2(c1h2s, p, T, z, MichelsenTPFlash())
    @test CL.numphases(tp_flash2(c1h2s, p, T, z, MichelsenTPFlash(K0 = [2.0, 2.0])), true) == 1   # not verified by default
    for kw in ((; K0 = [2.0, 2.0]), (; K0 = [2.0, 2.0], equilibrium = :lle))
        r = tp_flash2(c1h2s, p, T, z, MichelsenTPFlash(; kw..., check_stability = true, strict = true))
        @test CL.numphases(r, true) == 2 && both_liquid(c1h2s, T, r) && lnf_spread(c1h2s, T, r) < 1e-8
        @test stable_split(c1h2s, p, T, r)
        @test g_rt(c1h2s, p, T, r) ≈ g_rt(c1h2s, p, T, r_def) atol = 1e-9
    end
    ng7 = SRK(["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"])
    CL.set_k!(ng7, zeros(7, 7))
    p7, T7, z7 = 5.775525e6, 203.0, [0.943, 0.027, 0.0074, 0.0049, 0.0027, 0.001, 0.014]
    r7_def = tp_flash2(ng7, p7, T7, z7, MichelsenTPFlash())
    for kw in ((; K_tol = 1e-4), (; K_tol = 1e-4, nacc = 0))
        kw7 = (; kw..., stability = false, ss_iters = 0)
        @test CL.numphases(tp_flash2(ng7, p7, T7, z7, MichelsenTPFlash(; kw7...)), true) == 1
        r = tp_flash2(ng7, p7, T7, z7, MichelsenTPFlash(; kw7..., check_stability = true, strict = true))
        @test CL.numphases(r, true) == 2 && lnf_spread(ng7, T7, r) < 1e-4 && stable_split(ng7, p7, T7, r)
        @test g_rt(ng7, p7, T7, r) ≈ g_rt(ng7, p7, T7, r7_def) atol = 1e-8
    end
    # a stable single phase is returned unchanged, from the test of the flow (reused) and from a new test
    zf = [0.30, 0.10, 0.20, 0.40]
    for kw in (NamedTuple(), (; stability = false))
        r = tp_flash2(pr4, 2e5, 460.0, zf, MichelsenTPFlash(; kw...))
        rc = tp_flash2(pr4, 2e5, 460.0, zf, MichelsenTPFlash(; kw..., check_stability = true, strict = true))
        @test CL.numphases(rc, true) == 1
        @test isequal(r.fractions, rc.fractions) && isequal(r.compositions, rc.compositions) && isequal(r.volumes, rc.volumes)
    end
    # :vle: PR propane/pentane (kij = 0.35) at 150 K, 50 bar has two liquids (G/RT 2.7435) and no vapour-liquid split.
    # The :vle flash returns one liquid; its stability test finds only the excluded liquid-liquid split: reported.
    ucst = PR(["propane", "pentane"]); CL.set_k!(ucst, symk(2, [(1,2)=>0.35]))
    rv = tp_flash2(ucst, 50e5, 150.0, [0.5, 0.5], MichelsenTPFlash(equilibrium = :vle))
    logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
    m_vle = MichelsenTPFlash(equilibrium = :vle, check_stability = true, verbose = true)
    rvc = Base.CoreLogging.with_logger(() -> tp_flash2(ucst, 50e5, 150.0, [0.5, 0.5], m_vle), logger)
    @test CL.numphases(rv, true) == 1 && isequal(rv.fractions, rvc.fractions) && isequal(rv.compositions, rvc.compositions)
    @test any(l -> startswith(string(l.message), "MichelsenTPFlash: single-phase result is not globally stable (tm = "), logger.logs)
    err = try
        tp_flash2(ucst, 50e5, 150.0, [0.5, 0.5], MichelsenTPFlash(equilibrium = :vle, check_stability = true, strict = true)); nothing
    catch e
        e
    end
    @test err isa ErrorException && startswith(err.msg, "MichelsenTPFlash: single-phase result is not globally stable (tm = ")
    @test err isa ErrorException && occursin("excluded by equilibrium = :vle", err.msg)
    # :lle: liquid trial phases only. PR methane/propane at 250 K, 50 bar: the :lle flash returns one liquid, unstable
    # only against a vapour (the vapour-liquid split of the default settings): not reported
    c1c3 = PR(["methane", "propane"])
    rl = tp_flash2(c1c3, 50e5, 250.0, [0.5, 0.5], MichelsenTPFlash(equilibrium = :lle))
    rlc = tp_flash2(c1c3, 50e5, 250.0, [0.5, 0.5], MichelsenTPFlash(equilibrium = :lle, check_stability = true, strict = true))
    @test CL.numphases(rl, true) == 1 && isequal(rl.fractions, rlc.fractions) && isequal(rl.compositions, rlc.compositions)
    # the stability test of the flow is passed on with its single phase (reused by check_stability)
    ref = Ref{Any}(nothing)
    CL.tp_flash_michelsen_result(pr4, 2e5, 460.0, zf, MichelsenTPFlash(); feed_test = ref)
    @test ref[] isa CL.TPDResult                                # the stability test that decided the single phase
    ref = Ref{Any}(nothing)
    CL.tp_flash_michelsen_result(pr4, 2e5, 460.0, zf, MichelsenTPFlash(stability = false); feed_test = ref)
    @test ref[] === nothing                                     # a Rachford-Rice-based single phase: tested anew
end

# check_stability on a single phase at the edge of the two-phase region, where the restart from the stationary point
# cannot do better than the flash's resolution. Tie-line end (PC-SAFT water/hexane at 300 K, 1 bar, hexane-rich, tm of
# the single liquid -9.1e-8): the restart converges a liquid-liquid split with β ≈ 9e-10 whose Gibbs energy equals the
# single phase's to its evaluation noise; the split, which is stable, is kept. Phase boundary (PR methane/propane 1e-8
# inside the bubble point, 248.79 K, 60 bar, tm -1.3e-8): successive substitution from the stationary point converges
# with β on the boundary, at the same single liquid; the single phase is kept (neither is reported as unstable, and
# `strict` does not throw).
@testset "MichelsenTPFlash: check_stability on single phases at the edge of the two-phase region" begin
    flash_or_error(model, p, T, z, m) = try tp_flash2(model, p, T, z, m) catch e; e end
    m = MichelsenTPFlash(check_stability = true, strict = true)
    wh = PCSAFT(["water", "hexane"])
    p, T, z = 1e5, 300.0, [0.006784319492756708, 0.9932156805072433]
    r = flash_or_error(wh, p, T, z, m)
    @test r isa CL.FlashResult && CL.numphases(r, true) == 2 && minimum(r.fractions) < 1e-6
    r isa CL.FlashResult && @test lnf_spread(wh, T, r) < 1e-8 && stable_split(wh, p, T, r)
    c1c3 = PR(["methane", "propane"])
    p, T, z = 6e6, 248.79290736792444, [0.5, 0.5]
    r0 = tp_flash2(c1c3, p, T, z, MichelsenTPFlash())
    r = flash_or_error(c1c3, p, T, z, m)
    @test CL.numphases(r0, true) == 1
    @test r isa CL.FlashResult && isequal(r.fractions, r0.fractions) && isequal(r.compositions, r0.compositions) &&
          isequal(r.volumes, r0.volumes)
end

"""
Lowest tm of successive substitution trials from each pure component and from each phase of the result `r`, each at the
liquid and at the vapour root, in all components (no index reduction), against the tangent plane dᵢ = ln fᵢ of `r`
(from the phase in which xᵢ is largest). Independent of `tpd`: it also tries the phases of `r` on their other root.
"""
function independent_tm(model, p, T, r; iters = 300)
    act = [k for k in eachindex(r.fractions) if r.fractions[k] > 0]
    nc = length(r.compositions[1])
    lnf = [log.(r.compositions[k]) .+ first(CL.lnϕ(model, p, T, r.compositions[k]; vol = r.volumes[k])) for k in act]
    d = [lnf[argmax([r.compositions[k][i] for k in act])][i] for i in 1:nc]
    starts = vcat([[Float64(i == j) for j in 1:nc] for i in 1:nc], [r.compositions[k] for k in act])
    tmin = Inf
    for w0 in starts, phase in (:liquid, :vapour)
        w = w0 ./ sum(w0)
        for _ in 1:iters
            v = volume(model, p, T, w; phase)
            isfinite(v) || break
            lnϕw = first(CL.lnϕ(model, p, T, w; vol = v))
            tmin = min(tmin, sum(w[i] > 0 ? w[i] * (log(w[i]) + lnϕw[i] - d[i]) : 0.0 for i in 1:nc))
            W = exp.(d .- lnϕw)
            wn = W ./ sum(W)
            done = maximum(abs.(log.(wn) .- log.(max.(w, 1e-300)))) < 1e-10
            w = wn
            done && break
        end
    end
    return tmin
end

# PR water/n-alkane (kᵢⱼ = 0.48), z = [0.5, 0.5]: two liquids. The feed's lowest-Gibbs root is its vapour root, so the
# split from the stability test of the feed pairs the water-rich liquid with a vapour, and successive substitution, which
# keeps that phase on its vapour root, converges to a supersaturated alkane-rich "vapour" (water/hexane at 300 K, 1 bar:
# G/RT -1.7953 per mole, against -2.5174 for the two liquids). The verification of that split must find the alkane-rich
# liquid (tm -1.444), although the alkane is a trace in the tested water-rich liquid x (xᵢ = 7.4e-21, below the
# index_reduction threshold 4·eps): the stability test of x keeps it, and has an alkane-rich trial phase.
@testset "MichelsenTPFlash: the verification keeps trace components of the tested phase" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, symk(2, [(1,2)=>0.48]))
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    r_split, _, from_test = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())    # before the verification
    (x, y), (vx, vy) = r_split.compositions, r_split.volumes
    @test from_test && r_split.data.vapour_idx == 2 && 0 < x[2] < 4eps()
    @test independent_tm(wc6, p, T, r_split) < -1
    test = CL.michelsen_phase_tpd(wc6, p, T, x, vx, :liquid; trivial = [y])
    @test !isempty(test.tpd) && minimum(test.tpd) < -1
    if !isempty(test.tpd)
        tm, i = findmin(test.tpd)
        w, phase_w = CL.michelsen_test_point(wc6, T, x, test, i)
        @test length(w) == 2 && w[2] > 0.99 && phase_w == :liquid                 # the hexane-rich liquid
    end
    unstable = CL.michelsen_split_tpd(wc6, p, T, r_split, trues(2))
    @test unstable !== nothing && first(unstable) < -1
    # the flash: the restart from that trial phase gives the two liquids, also with check_stability and strict
    r_lle = tp_flash2(wc6, p, T, z, MichelsenTPFlash(equilibrium = :lle))
    for m in (MichelsenTPFlash(), MichelsenTPFlash(check_stability = true, strict = true))
        r = tp_flash2(wc6, p, T, z, m)
        @test CL.numphases(r, true) == 2 && both_liquid(wc6, T, r) && lnf_spread(wc6, T, r) < 1e-8
        @test independent_tm(wc6, p, T, r) >= -1e-8
        @test g_rt(wc6, p, T, r) ≈ g_rt(wc6, p, T, r_lle) atol = 1e-8
    end
    # the same with butane (280 K, 3 bar) and pentane (300 K, 1 bar)
    for (alkane, pa, Ta) in (("butane", 3e5, 280.0), ("pentane", 1e5, 300.0))
        wa = PR(["water", alkane]); CL.set_k!(wa, symk(2, [(1,2)=>0.48]))
        r = tp_flash2(wa, pa, Ta, z, MichelsenTPFlash())
        @test CL.numphases(r, true) == 2 && both_liquid(wa, Ta, r) && independent_tm(wa, pa, Ta, r) >= -1e-8
    end
    # water/hexane/methane (kᵢⱼ 0.48, 0.5, 0) at 325 K, 3 bar: two liquids and a vapour. The two-phase result stays
    # unstable (a hexane-rich liquid against the water-rich liquid and the vapour); check_stability reports it
    wc6c1 = PR(["water", "hexane", "methane"]); CL.set_k!(wc6c1, symk(3, [(1,2)=>0.48, (1,3)=>0.5]))
    p3, T3, z3 = 3e5, 325.0, [0.3, 0.3, 0.4]
    @test independent_tm(wc6c1, p3, T3, tp_flash2(wc6c1, p3, T3, z3, MichelsenTPFlash())) < -1e-8
    err = try
        tp_flash2(wc6c1, p3, T3, z3, MichelsenTPFlash(check_stability = true, strict = true)); nothing
    catch e
        e
    end
    @test err isa ErrorException && occursin("a third phase exists", err.msg)
    # a component absent from the tested phase (xᵢ = 0, no ln xᵢ) is left out of its stability test; the trial phases
    # come back with it at 1e-300, so that K-values from them are finite
    x0 = [0.3, 0.0, 0.2, 0.5]
    v0 = volume(pr4, 20e5, 300.0, x0, phase = :liquid)
    test0 = CL.michelsen_phase_tpd(pr4, 20e5, 300.0, x0, v0, :liquid)
    @test !isempty(test0.tpd) && all(isfinite, test0.tpd)
    if !isempty(test0.tpd)
        w0, _ = CL.michelsen_test_point(pr4, 300.0, x0, test0, 1)
        @test length(w0) == 4 && w0[2] == 1e-300 && all(>(0), w0)
    end
end

# The same split (water/hexane, 300 K, 1 bar): its alkane-rich phase y is on its vapour root, but at the composition of
# y the liquid root has the lower Gibbs energy, so the split is unstable whatever the trial phases of the stability test
# (that test filters trial phases by composition: y on its liquid root is a "trivial" solution of it). The verification
# compares the two roots of each phase; the lower root is a trial phase, and the restart from it with the water-rich
# liquid gives the two liquids.
@testset "MichelsenTPFlash: the verification checks the volume root of each phase" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, symk(2, [(1,2)=>0.48]))
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    r_split, _, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())
    (x, y), (vx, vy) = r_split.compositions, r_split.volumes
    gv, _ = CL.modified_gibbs(wc6, p, T, y, :vapour, vy)
    gl, vl = CL.modified_gibbs(wc6, p, T, y, :liquid)
    @test gl < gv - 1 && vl < vy / 100
    root = CL.michelsen_root_check(wc6, p, T, y, vy, :vapour)
    @test root !== nothing
    root_x = CL.michelsen_root_check(wc6, p, T, x, vx, :liquid)
    @test root_x === nothing || first(root_x) > 0                     # x is on its lowest-Gibbs root
    if root !== nothing
        @test first(root) ≈ gl - gv rtol = 1e-12
        @test root[2] == y && root[3] == :liquid
        start = CL.michelsen_pair_start(x, :liquid, root[2], root[3], :unknown)
        r2, failure, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash(); start)
        @test failure === nothing && CL.numphases(r2, true) == 2 && both_liquid(wc6, T, r2)
        @test independent_tm(wc6, p, T, r2) >= -1e-8
    end
end

# The stability test of a phase uses the tangent plane at the volume root the flash returned for it. The alkane-rich
# phase y of the water/hexane split above is on its vapour root; at its liquid root, its lowest-Gibbs root, the plane is
# another one (tm -4.06 and -0.69 instead of the split's -1.444). Tested at its vapour root, y shares the plane of x.
@testset "MichelsenTPFlash: the stability test of a phase uses the plane at its returned root" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, symk(2, [(1,2)=>0.48]))
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    r_split, _, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())
    (x, y), (vx, vy) = r_split.compositions, r_split.volumes
    tx = CL.michelsen_phase_tpd(wc6, p, T, x, vx, :liquid; trivial = [y])
    ty = CL.michelsen_phase_tpd(wc6, p, T, y, vy, :vapour; trivial = [x])
    @test !isempty(tx.tpd) && !isempty(ty.tpd)
    if !isempty(tx.tpd) && !isempty(ty.tpd)
        @test minimum(ty.tpd) ≈ minimum(tx.tpd) atol = 1e-8
        @test ty.compositions[argmin(ty.tpd)] ≈ tx.compositions[argmin(tx.tpd)] rtol = 1e-6
    end
end

# The root check routed through the verification. The water/hexane split above with hexane exactly absent from the
# water-rich liquid x (xᵢ = 0: the stability test of x runs on water alone and has no trial phase), so that only the root
# check of y (on its vapour root, 1.31 RT per mole above its liquid root) shows the instability. Its restart pairs that
# trial with x only (y paired with itself on its other root is no split) and gives the two liquids; under :vle, where no
# liquid-liquid split is allowed, nothing repairs the split, and check_stability reports a phase on a non-lowest root,
# not a third phase.
@testset "MichelsenTPFlash: the verification routes the root check" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, symk(2, [(1,2)=>0.48]))
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    r_split, _, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())
    (x, y), (vx, vy) = r_split.compositions, r_split.volumes
    r0 = CL.FlashResult([[1.0, 0.0], copy(y)], copy(r_split.fractions), [vx, vy], CL.FlashData(p, T, r_split.data.g, 2))
    @test isempty(CL.michelsen_phase_tpd(wc6, p, T, [1.0, 0.0], vx, :liquid; trivial = [y]).tpd)
    gv, _ = CL.modified_gibbs(wc6, p, T, y, :vapour, vy)
    gl, _ = CL.modified_gibbs(wc6, p, T, y, :liquid)
    unstable = CL.michelsen_split_tpd(wc6, p, T, r0, trues(2))
    @test unstable !== nothing
    if unstable !== nothing
        @test first(unstable) ≈ gl - gv rtol = 1e-12
        @test unstable[2] == y && unstable[3] == :liquid
    end
    logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
    m = MichelsenTPFlash(check_stability = true, strict = true, verbose = true)
    r = Base.CoreLogging.with_logger(() -> CL.michelsen_verify(wc6, p, T, z, r0, m), logger)
    @test CL.numphases(r, true) == 2 && both_liquid(wc6, T, r) && independent_tm(wc6, p, T, r) >= -1e-8
    @test count(l -> startswith(string(l.message), "new split from a trial phase"), logger.logs) == 1
    @test !any(l -> occursin("did not converge", string(l.message)), logger.logs)
    err = try
        CL.michelsen_verify(wc6, p, T, z, r0, MichelsenTPFlash(equilibrium = :vle, check_stability = true, strict = true)); nothing
    catch e
        e
    end
    @test err isa ErrorException && occursin("is on a volume root that is not its lowest-Gibbs root", err.msg) &&
          !occursin("third phase", err.msg)
end

# check_stability on a single phase on a volume root that is not its lowest-Gibbs root: with stability = false or an
# initial point, the root of a single phase follows its label (x liquid, y vapour). The hexane-rich feed
# z = [1e-4, 1 - 1e-4] at 300 K, 1 bar (one liquid) as y on its vapour root, 1.47 RT per mole above its liquid root: the
# verification moves it to its liquid root, the single liquid of the stability-based flow.
@testset "MichelsenTPFlash: check_stability checks the volume root of a single phase" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, symk(2, [(1,2)=>0.48]))
    p, T, zh = 1e5, 300.0, [1e-4, 1 - 1e-4]
    vl, vv = volume(wc6, p, T, zh, phase = :liquid), volume(wc6, p, T, zh, phase = :vapour)
    r_v0 = CL.FlashResult([copy(zh), copy(zh)], [0.0, 1.0], [vl, vv], CL.FlashData(p, T, 0.0, 2))
    r_v = CL.FlashResult(r_v0.compositions, r_v0.fractions, r_v0.volumes, CL.FlashData(p, T, first(CL.modified_gibbs(wc6, r_v0)), 2))
    r_ref = tp_flash2(wc6, p, T, zh, MichelsenTPFlash())
    @test CL.numphases(r_ref, true) == 1 && r_ref.volumes[1] ≈ vl && r_v.data.g > r_ref.data.g + 1
    for kw in ((; stability = false), (; K0 = [0.5, 0.5]))
        r = CL.michelsen_verify(wc6, p, T, zh, r_v, MichelsenTPFlash(; kw..., check_stability = true, strict = true))
        @test CL.numphases(r, true) == 1 && iszero(r.fractions[2]) && r.volumes[1] ≈ vl
        @test CL.VT_identify_phase(wc6, r.volumes[1], T, r.compositions[1]) == :liquid
        @test r.data.g ≈ r_ref.data.g rtol = 1e-12
    end
    # without check_stability a single phase is not verified
    @test CL.michelsen_verify(wc6, p, T, zh, r_v, MichelsenTPFlash(stability = false)) === r_v
end

# The second-order stage with a component far below 1e-15 in a phase, started without successive substitution
# (ss_iters = 0, or 1). PR butane/water at 300 K, 1 bar with k = 0.60 (butane at 5e-17 in the water-rich liquid) and
# k = 0.48 (2e-15), PR methane/butane/water at 300 K, 3 bar with k(butane, water) = 2.0 (butane at 2e-36 in water), and
# the liquid-liquid split of PR water/hexane at 300 K, 20 bar with k = 0.60 (hexane at 7e-24 in water). In the vapour
# mole numbers, the liquid amount of a trace is zᵢ - vᵢ, which is lost to rounding below about 1e-15, and the ideal
# curvature of the trace raised the pivot tolerance of the modified Cholesky factorization above the pivots of the major
# components (the stage stops at max |Δln f| = 0.9, 0.015 and 1.04, and the extra round of successive substitution
# rescues the split; the ternary gives NaN). In the mole numbers of both phases, with the dependent
# phase of each component in the phase holding most of it, the trace amount is a variable itself: the stage converges
# to the split of the default settings, as its verbose line reports, and no extra round runs.
@testset "MichelsenTPFlash: the second-order stage converges with traces far below 1e-15 in a phase" begin
    c4w(k) = (m = PR(["butane", "water"]); CL.set_k!(m, symk(2, [(1,2)=>k])); m)
    c1c4w = PR(["methane", "butane", "water"]); CL.set_k!(c1c4w, symk(3, [(1,2)=>0.022, (1,3)=>0.50, (2,3)=>2.0]))
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, symk(2, [(1,2)=>0.60]))
    for (model, p, T, z, trace) in ((c4w(0.60), 1e5, 300.0, [0.5, 0.5], 1e-15), (c4w(0.48), 1e5, 300.0, [0.5, 0.5], 1e-14),
                                    (c1c4w, 3e5, 300.0, [0.2, 0.3, 0.5], 1e-30), (wc6, 20e5, 300.0, [0.5, 0.5], 1e-20))
        r_def = tp_flash2(model, p, T, z, MichelsenTPFlash())
        @test CL.numphases(r_def, true) == 2 && minimum(minimum, r_def.compositions) < trace
        for ss_iters in (0, 1)
            logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
            r = Base.CoreLogging.with_logger(() -> tp_flash2(model, p, T, z, MichelsenTPFlash(; ss_iters, verbose = true)), logger)
            msgs = [string(l.message) for l in logger.logs]
            stage = filter(m -> startswith(m, "second-order stage"), msgs)
            @test !isempty(stage) && occursin("Newton iterations, converged", first(stage))
            @test !any(m -> occursin("extra round", m) || occursin("did not converge", m), msgs)
            @test CL.numphases(r, true) == 2 && lnf_spread(model, T, r) < 1e-8
            @test r.fractions ≈ r_def.fractions atol = 1e-7
            @test g_rt(model, p, T, r) ≈ g_rt(model, p, T, r_def) atol = 1e-9
        end
    end
end
