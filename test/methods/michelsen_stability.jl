using Clapeyron, Test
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

@testset "tpd objective consistency (S1)" begin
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

@testset "tpd second-order stage reaches the minimum, not a saddle (S2)" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    cache = CL.tpd_cache(pr4, p, T, z)
    di, _, _ = CL.tpd_input_composition(pr4, p, T, z, false, cache)
    # start at the saddle where master's Newton stopped (tm = -0.2309, one negative Hessian eigenvalue)
    w0 = [0.02559, 0.02681, 0.6822, 0.2654]
    cache[5][] = volume(pr4, p, T, w0, phase = :liquid)
    w, tm, _ = CL.tpd_optimization(pr4, p, T, z, w0, di, cache, :liquid)
    @test tm ≈ -0.2355 atol = 5e-4      # master: saddle at -0.2309, w ≈ [0.0256,0.0268,0.682,0.265]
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

@testset "tpd keeps undecided trials (S3)" begin
    p, T = 4053e3, 150.37
    cache = CL.tpd_cache(srk6a, p, T, z6)
    di, _, _ = CL.tpd_input_composition(srk6a, p, T, z6, false, cache)
    _, tm, _ = CL.tpd_solver(srk6a, p, T, z6, [1.0, 0, 0, 0, 0, 0], di, cache; phasew = :liquid)
    @test tm < -2e-4        # master abandons the pure-CH4 trial at tm ≈ -7e-6 (true stationary point ≈ -2.6e-4)
end

@testset "tpd finds the shielded CH4-rich liquid (S4, Stateva & Tsvetkov 1994)" begin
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

@testset "tpd API: di, trivial solutions, break_first value (S6)" begin
    zv = [0.30, 0.10, 0.20, 0.40]                       # single vapour at 460 K, 2 bar
    @test isempty(tpd(pr4, 2e5, 460.0, zv)[2])
    @test !isempty(tpd(pr4, 2e5, 460.0, zv; di = fill(100.0, 4))[2])   # master ignores di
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

@testset "tpd candidates: returned volume, negative w, de-duplication, near-feed proofs (S6)" begin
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

@testset "tpd: lle keeps liquid candidates liquid, trivial keyword, labels on replacement (S6, R26-R27)" begin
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
