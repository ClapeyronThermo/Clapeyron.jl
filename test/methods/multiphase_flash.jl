using Clapeyron, Test
using Clapeyron: tp_flash2
const CL = Clapeyron
mp_symk(n, pairs) = (k = zeros(n, n); for ((i, j), v) in pairs; k[i, j] = v; k[j, i] = v; end; k)
const mp_pr4 = PR(["methane", "carbon dioxide", "butane", "water"])
CL.set_k!(mp_pr4, mp_symk(4, [(1,2)=>0.10, (1,3)=>0.022, (1,4)=>0.50, (2,3)=>0.12, (2,4)=>0.19, (3,4)=>0.48]))
const mp_pr3 = PR(["carbon dioxide", "water", "methane"])
CL.set_k!(mp_pr3, mp_symk(3, [(1,2)=>0.19, (1,3)=>0.10, (2,3)=>0.50]))
const mp_c1c9w = PR(["methane", "nonane", "water"])                                    # database constants and kij
const mp_c1h2s = SRK(["methane", "hydrogen sulfide"]); CL.set_k!(mp_c1h2s, mp_symk(2, [(1,2)=>0.08]))
const mp_st94 = SRK(["methane", "carbon dioxide", "hydrogen sulfide"])                 # Stateva & Tsvetkov 1994
CL.set_k!(mp_st94, mp_symk(3, [(1,2)=>0.0933, (1,3)=>0.0823, (2,3)=>0.0989]))
const mp_c1co2w = SRK(["methane", "carbon dioxide", "water"])                          # database constants and kij
const mp_oku = PR(["carbon dioxide", "methane", "eicosane"];                           # Okuno et al. 2010, Table 1
    userlocations = (; Tc = [304.2, 190.6, 767.0], Pc = [7376493.67, 4600181.87, 1114606.42],
        acentricfactor = [0.225, 0.008, 0.907], Mw = [44.01, 16.043, 282.55], k = mp_symk(3, [(1,2)=>0.12, (1,3)=>0.10])),
    alpha_userlocations = (; acentricfactor = [0.225, 0.008, 0.907]))
# Lapene et al. 2010, 18 components with water
const mp_lnames = ["H2O","N2","CO2","C1","C2","C3","iC4","nC4","iC5","nC5","C6","C7","C8","C9","C10","HVY1","HVY2","HVY3"]
const mp_lfeed = [20,0.26,3.60,74.12,7.94,3.29,0.68,1.24,0.55,0.61,0.87,1.15,1.07,0.95,0.67,1.65,1.13,0.22]
const mp_lMw = [18.02,28.01,44.01,16.04,30.07,44.10,58.12,58.12,71.94,72.15,84.99,97.87,111.54,126.10,140.14,179.30,290.60,450.00]
const mp_lTc = [647.37,126.20,304.21,190.60,305.40,369.80,408.10,425.20,464.74,469.60,515.28,553.84,581.28,609.35,626.97,658.15,778.15,998.15]
const mp_lPc = [221.20,33.94,73.77,46.00,48.84,42.46,36.48,38.00,34.77,33.74,32.57,31.00,28.50,26.50,24.60,21.20,15.70,13.50] .* 1e5
const mp_lw = [0.3440,0.0400,0.2250,0.0115,0.0908,0.1454,0.1760,0.1928,0.2235,0.2273,0.2637,0.2897,0.3245,0.3791,0.4363,0.5200,0.6500,0.7200]
const mp_lk = let k = zeros(18, 18)
    kH2O = [0,0.4778,0.1896,0.4850,0.4920,0.5525, fill(0.5, 12)...]
    kC1  = [0.485,0.10,0.12,0,0,0,0,0,0,0,0,0,0.02,0.03,0.05,0.07,0.085,0.07]
    kC2  = [0.492,0.10,0.12,0,0,0,0,0,0,0,0,0,0,0,0.02,0.04,0.05,0.04]
    for j in 1:18
        j != 1 && (k[1, j] = k[j, 1] = kH2O[j])
        j != 2 && (k[2, j] = k[j, 2] = (j == 1 ? 0.4778 : 0.1))
        j != 3 && (k[3, j] = k[j, 3] = (j == 1 ? 0.1896 : j == 2 ? 0.1 : 0.12))
        j > 4 && (k[4, j] = k[j, 4] = kC1[j])
        j > 5 && (k[5, j] = k[j, 5] = kC2[j])
    end
    k
end
const mp_prl = PR(mp_lnames; userlocations = (; Tc = mp_lTc, Pc = mp_lPc, Mw = mp_lMw, acentricfactor = mp_lw, k = mp_lk),
               alpha_userlocations = (; acentricfactor = mp_lw))
@assert mp_prl.params.Tc.values ≈ mp_lTc && mp_prl.alpha.params.acentricfactor.values ≈ mp_lw && Clapeyron.get_k(mp_prl) ≈ mp_lk
const mp_lz = mp_lfeed ./ 120
# the model of issue 664 (https://github.com/ClapeyronThermo/Clapeyron.jl/issues/664), as in api_flash.jl
const mp_664 = PR(["carbon dioxide", "methane", "n-hexadecane", "water"];
    userlocations = (; Tc = [304.21, 190.56, 717.00, 647.14],
        Pc = [7.383e6, 4.599e6, 1.419e6, 22.064e6],
        acentricfactor = [0.224, 0.011, 0.742, 0.344],
        Mw = [44.01, 16.04, 226.44, 18.02],
        k = [0.0 0.105 0.15 0.19; 0.105 0.0 0.05 0.50;
             0.15 0.05 0.0 0.50; 0.19 0.50 0.50 0.0]))
"max over phases k ≥ 2 and components present in phases 1 and k of |ln fᵢ(k) − ln fᵢ(1)|, at the result volumes"
function mp_lnf_spread(model, T, r)
    lnf = [log.(x) .+ log.(CL.VT_fugacity_coefficient(model, v, T, x)) for (x, v) in zip(r.compositions, r.volumes)]
    e = 0.0
    for k in 2:length(lnf), i in eachindex(lnf[1])
        r.compositions[1][i] > 0 && r.compositions[k][i] > 0 && (e = max(e, abs(lnf[k][i] - lnf[1][i])))
    end
    return e
end
mp_balance(r, z) = maximum(abs.(sum(r.fractions .* r.compositions) ./ sum(r.fractions) .- z ./ sum(z)))
"lowest tm of tpd from phase 1 with d = ln f(phase 1), the other phases trivial; Inf if no candidate"
function mp_min_tm(model, p, T, r)
    x, v = r.compositions[1], r.volumes[1]
    d = log.(x) .+ log.(CL.VT_fugacity_coefficient(model, v, T, x))
    t = tpd(model, p, T, x; di = d, trivial = r.compositions[2:end])[2]
    return isempty(t) ? Inf : minimum(t)
end

@testset "MultiPhaseTPFlash bookkeeping: vapour index, reconstitution, initial fractions, keywords, max_phases" begin
    m = PR(["IsoButane", "n-Butane", "n-Pentane", "n-Hexane"]); p, T = 1e5, 284.4      # state of the duplicate-removal test
    x = [0.22207665084342074, 0.2374113008465883, 0.2658557804182571, 0.27465626789173386]
    y = [0.4973665831146864, 0.36152041533328994, 0.10953725669913524, 0.03157574485288829]
    vl, vv = volume(m, p, T, x; phase = :liquid), volume(m, p, T, y; phase = :vapour)
    res = CL.FlashResult(p, T, [copy(x), copy(x), copy(y)], [0.4492837, 0.4492837, 0.1014325], [vl, vl, vv]; sort = false)
    idx = Ref(3)
    CL._remove_phases!(m, p, T, sum(res.fractions .* res.compositions), (res, idx), nothing, nothing)
    @test idx[] == 2 && res.compositions[idx[]] ≈ y

    # reconstituted phase: the other phases keep their ratio and carry the fraction β, the new phase the rest
    z = [0.5, 0.3, 0.2]; comps = [[0.6, 0.3, 0.1], [0.2, 0.5, 0.3], zeros(3)]; β = [0.5, 0.3, 0.0]
    CL.reconstitute_x!(comps, z, β, 3)
    @test maximum(abs.(sum(β .* comps) .- z)) < 1e-14 && sum(β) ≈ 1 && all(>=(0), comps[3]) && all(>=(0), β)
    @test β[1] / β[2] ≈ 0.5 / 0.3

    # initial fractions: the least-squares fractions of four phases have two negative entries
    comps_ls = [[0.7, 0.2, 0.1], [0.1, 0.7, 0.2], [0.2, 0.1, 0.7], [0.4, 0.3, 0.3]]
    z_ls = [0.8, 0.1, 0.1]
    β_raw = reduce(hcat, comps_ls) \ z_ls
    @test count(<(0), β_raw) == 2
    β_ls = CL.initial_beta!(comps_ls, z_ls)
    @test all(>=(0), β_ls) && sum(β_ls) ≈ 1 && maximum(abs.(sum(β_ls .* comps_ls) .- z_ls)) < 1e-12
    @test all(>=(0), reduce(hcat, comps_ls))

    # keywords of a flash_result constructor
    r = tp_flash2(mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MultiPhaseTPFlash())
    mt = MultiPhaseTPFlash(flash_result = r, verbose = true, full_tpd = true)
    @test mt.verbose && mt.full_tpd

    # max_phases caps the number of phases, also at the start
    @test CL.numphases(tp_flash2(mp_c1co2w, 1.9e6, 240.0, [0.05, 0.90, 0.05], MultiPhaseTPFlash(max_phases = 2))) <= 2
    z3 = [0.60, 0.35, 0.05]
    for opt in (MultiPhaseTPFlash(full_tpd = true, max_phases = 2),
                MultiPhaseTPFlash(max_phases = 2, n0 = [[0.9, 0.05, 0.05], [0.1, 0.8, 0.1], [0.05, 0.05, 0.9]]))
        r2 = tp_flash2(mp_pr3, 40e5, 320.0, z3, opt)
        @test CL.numphases(r2) <= 2 && all(isfinite, r2.fractions) && mp_balance(r2, z3) < 1e-8
    end
end

@testset "MultiPhaseTPFlash bookkeeping: Gibbs minimisation with a negative fraction" begin
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    cache = CL.tp_flash_multi_cache(mp_pr3, p, T, z)
    cache = CL.resize_cache!(cache, 3)
    comps = [[0.8, 0.15, 0.05], [0.2, 0.7, 0.1], [0.1, 0.1, 0.8]]
    res = CL.FlashResult(comps, [-1.0, 0.6, 0.4], [volume(mp_pr3, p, T, c) for c in comps], CL.FlashData(p, T))
    out = CL.tp_flash_multi_neq!(mp_pr3, p, T, z, (res, Ref(0)), cache[2], MultiPhaseTPFlash())
    @test first(out) == false
    @test isnan(last(out))
end

@testset "MultiPhaseTPFlash: acceleration history is reset for every call" begin
    # nacc = 2 is not accepted by the constructor: build the method directly. A cache used by a nacc = 5 call
    # must give the same result as a fresh cache.
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    opt5 = MultiPhaseTPFlash(K_tol = 1e-14, ss_iters = 12, nacc = 5)
    opt2 = CL.MultiPhaseTPFlash{Nothing}(nothing, nothing, 1e-14, 12, 2, true, false, typemax(Int), 20, false, false)
    function mp_ss_run(opt, cache)
        r0 = CL.pt_flash_x0(mp_pr3, p, T, z, opt)
        res = CL.FlashResult([collect(x) for x in r0.compositions], collect(r0.fractions), collect(r0.volumes), CL.FlashData(p, T))
        cache = CL.resize_cache!(cache, 2)
        CL.tp_flash_multi_ss!(mp_pr3, p, T, z, (res, Ref(0)), cache[2], opt)
        return res
    end
    cache_a = CL.tp_flash_multi_cache(mp_pr3, p, T, z)
    mp_ss_run(opt5, cache_a)                                    # fills the history buffers
    ra = mp_ss_run(opt2, cache_a)
    rb = mp_ss_run(opt2, CL.tp_flash_multi_cache(mp_pr3, p, T, z))
    rc = mp_ss_run(opt2, cache_a)
    @test isequal(ra.fractions, rb.fractions) && isequal(ra.compositions, rb.compositions) && isequal(ra.volumes, rb.volumes)
    @test isequal(ra.fractions, rc.fractions) && isequal(ra.compositions, rc.compositions)
end

@testset "MultiPhaseTPFlash: a collapsed phase leaves the lone-phase Gibbs energy" begin
    # methane / nonane / water: the start splits, the result is a single phase holding the feed
    for (p, T, z) in ((5e5, 450.0, [0.05, 0.05, 0.9]), (1e5, 700.0, [0.3, 0.3, 0.4]))
        r = tp_flash2(mp_c1c9w, p, T, z, MultiPhaseTPFlash(n0 = [z .* [1.3, 0.7, 1.0] ./ sum(z .* [1.3, 0.7, 1.0]), z .* [0.7, 1.3, 1.0] ./ sum(z .* [0.7, 1.3, 1.0])], ss_iters = 1))
        @test CL.numphases(r) == 1
        @test r.compositions[1] ≈ z && r.fractions ≈ [1.0]
        g_lone = first(CL.modified_gibbs(mp_c1c9w, p, T, z, :unknown))
        @test r.data.g ≈ g_lone rtol = 1e-12
    end
end

"Kuhn-Tucker conditions of a converged multiphase Rachford-Rice return: |gₖ| ≤ tol for βₖ > 0, gₖ ≥ -tol for βₖ == 0"
mp_rr_kkt(β, g; tol = 1e-10) = all(k -> β[k] > 0 ? abs(g[k]) <= tol : (β[k] == 0 && g[k] >= -tol), eachindex(β))

@testset "multiphase Rachford-Rice (Q-function): known solution, removal, reactivation, more phases than components" begin
    # equal fugacities by construction: φᵢₖ = 1/yᵢₖ and z = Σ βₖ yₖ (Michelsen & Mollerup 2007, ch. 11, eqs. 10-14)
    Y = [[0.7, 0.2, 0.1], [0.1, 0.8, 0.1], [0.05, 0.15, 0.8]]; βt = [0.3, 0.3, 0.4]
    z = sum(βt .* Y); lnφ = [-log.(y) for y in Y]
    β, g, ok = CL.multiphase_rachford_rice!([1/3, 1/3, 1/3], lnφ, z)
    @test ok
    @test β ≈ βt atol = 1e-10
    @test maximum(abs, g) <= 1e-10
    @test mp_rr_kkt(β, g)
    comps = [zeros(3) for _ in 1:3]; CL.multiphase_rr_compositions!(comps, β, lnφ, z)
    @test all(isapprox.(comps, Y; atol = 1e-10))
    # removal: a fourth phase with Σᵢ zᵢ/(Eᵢ φᵢ₄) = 0.5 at the solution (gradient +0.5) ends at β = 0
    lnφ4 = vcat(lnφ, [-log.(0.5 .* [0.2, 0.3, 0.5])])
    β4, g4, ok4 = CL.multiphase_rachford_rice!([0.25, 0.25, 0.25, 0.25], lnφ4, z)
    @test ok4 && β4[4] == 0
    @test β4[1:3] ≈ βt atol = 1e-10
    @test g4[4] ≈ 0.5 atol = 1e-10
    @test mp_rr_kkt(β4, g4)
    # reactivation: phase 3 starts inactive (β = 0) and is reintroduced
    βr, gr, okr = CL.multiphase_rachford_rice!([0.5, 0.5, 0.0], lnφ, z)
    @test okr
    @test βr ≈ βt atol = 1e-10
    @test mp_rr_kkt(βr, gr)
    # three phases, two components (singular Hessian without the 1e-10 diagonal)
    Y2 = [[0.9, 0.1], [0.1, 0.9]]; z2 = 0.5 .* Y2[1] .+ 0.5 .* Y2[2]
    lnφ3 = [-log.(Y2[1]), -log.(Y2[2]), -log.(0.25 .* [1.0, 1.0])]
    β3, g3, ok3 = CL.multiphase_rachford_rice!([1/3, 1/3, 1/3], lnφ3, z2)
    @test ok3 && β3[3] == 0
    @test β3[1:2] ≈ [0.5, 0.5] atol = 1e-9
    @test mp_rr_kkt(β3, g3)
end

@testset "multiphase Rachford-Rice (Q-function): overshoot removal, failure contract, near-identical phases, tiny Eᵢ" begin
    # removal with no more phases than components: the first Newton step from equal fractions takes β₃ below zero and
    # is cut to β₃ = 0 (Michelsen & Mollerup 2007, ch. 11, step iii); the third phase has gradient +0.3 at the solution
    Y = [[0.7, 0.2, 0.1], [0.1, 0.3, 0.6]]; βt = [0.45, 0.55]
    z = sum(βt .* Y); lnφ = vcat([-log.(y) for y in Y], [-log.(0.7 .* [0.2, 0.5, 0.3])])
    β, g, ok = CL.multiphase_rachford_rice!([1/3, 1/3, 1/3], lnφ, z)
    @test ok && β[3] == 0
    @test β[1:2] ≈ βt atol = 1e-10
    @test g[3] ≈ 0.3 atol = 1e-10
    @test mp_rr_kkt(β, g)
    # failure contract: false, with β ≥ 0 and the inactive phases at exactly 0
    β, g, ok = CL.multiphase_rachford_rice!([0.9, 0.1, 0.0], lnφ, z; maxiter = 0)
    @test !ok && all(>=(0), β) && β[3] == 0
    β, g, ok = CL.multiphase_rachford_rice!([0.0, 0.0, 0.0], lnφ, z)
    @test !ok && all(iszero, β)
    @test !CL.multiphase_rachford_rice!([NaN, 0.5, 0.5], lnφ, z)[3]
    @test !CL.multiphase_rachford_rice!([1/3, 1/3, 1/3], [lnφ[1], [NaN, 0.0, 0.0], lnφ[3]], z)[3]
    # two nearly identical phases and a marginal fourth phase (gradient -1.6e-10 when it is reactivated): after a cut
    # step the active residuals are just under tol, and amplified by the ill-conditioned Hessian they would turn the
    # entering phase's Newton step negative, so that it is dropped at once and reactivated again, without end
    lnφn = [[1.0526426395762711, 1.4490970308265645, 1.6481100053507491, 1.497045510076917],
        [1.052685090884176, 1.4497012711341906, 1.6477220716209349, 1.4966792533165294],
        [3.4891878129820952, 2.827460916167323, 0.4342076434041586, 1.3373757177053545],
        [2.2339988388981316, 1.0066790892630617, 2.282782225502758, 0.8545604945902225]]
    zn = [0.26625929905727747, 0.18910691458401713, 0.3107506902501938, 0.2338830961085116]
    β, g, ok = CL.multiphase_rachford_rice!([0.0, 0.16233212643588624, 0.6279443026783961, 0.0686621441639973], lnφn, zn)
    @test ok && mp_rr_kkt(β, g)
    # a trace component held almost only by the phase that leaves (Eᵢ ~ 1e-200 without it)
    Yu = [[0.7, 0.3 - 1e-200, 1e-200], [0.2, 0.8 - 3e-200, 3e-200]]; βu = [0.5, 0.5]
    zu = sum(βu .* Yu); lnφu = vcat([-log.(y) for y in Yu], [-log.([0.1, 0.1, 0.5])])
    β, g, ok = CL.multiphase_rachford_rice!([0.4, 0.4, 0.2], lnφu, zu)
    @test ok && β[3] == 0
    @test β[1:2] ≈ βu atol = 1e-10
    @test mp_rr_kkt(β, g)
end

@testset "MultiPhaseTPFlash: output gate, polish and failure contract" begin
    # converged results pass; the polish brings a 1e-8..1e-7 split under 1e-8 (PR CO2/H2O/CH4, 285 K, 60 bar: VLL)
    r = tp_flash2(mp_pr3, 60e5, 285.0, [0.60, 0.35, 0.05], MultiPhaseTPFlash())
    @test CL.numphases(r) == 3
    @test mp_lnf_spread(mp_pr3, 285.0, r) <= 1e-8
    @test mp_balance(r, [0.60, 0.35, 0.05]) < 1e-10
    # a broken result is NaN-filled with its phase count, strict throws
    p, T, z = 1.9e6, 240.0, [0.05, 0.90, 0.05]
    good = CL.tp_flash_multi_impl(mp_c1co2w, p, T, z, MultiPhaseTPFlash())
    bad = CL.FlashResult([c .+ 0 for c in good.compositions], good.fractions .* [1.1; ones(CL.numphases(good) - 1)], copy(good.volumes), good.data)
    nanr = CL.multiphase_gated_result(mp_c1co2w, p, T, z, bad, MultiPhaseTPFlash())
    @test CL.numphases(nanr) == CL.numphases(good) && all(isnan, nanr.fractions) && all(c -> all(isnan, c), nanr.compositions)
    @test all(isnan, nanr.volumes) && isnan(nanr.data.g) && nanr.data.vapour_idx == good.data.vapour_idx
    @test_throws ErrorException CL.multiphase_gated_result(mp_c1co2w, p, T, z, bad, MultiPhaseTPFlash(strict = true))
    f, lnf_only, _ = CL.multiphase_convergence(mp_c1co2w, p, T, z, good.compositions, good.fractions, good.volumes, fill(:liquid, CL.numphases(good)))
    @test f === nothing && !lnf_only
    f, lnf_only, _ = CL.multiphase_convergence(mp_c1co2w, p, T, z, bad.compositions, bad.fractions, bad.volumes, fill(:liquid, CL.numphases(good)))
    @test occursin("material balance", f) && !lnf_only
    # compositions that do not sum to 1 are normalised, the amounts βₖxᵢₖ kept: the gated result is that of the original
    sc = 1 .+ 1e-6 .* (1:CL.numphases(good))
    un = CL.FlashResult([c .* s for (c, s) in zip(good.compositions, sc)], good.fractions ./ sc, copy(good.volumes), good.data)
    ru, rg = CL.multiphase_gated_result(mp_c1co2w, p, T, z, un, MultiPhaseTPFlash()), CL.multiphase_gated_result(mp_c1co2w, p, T, z, good, MultiPhaseTPFlash())
    @test all(c -> abs(sum(c) - 1) < 1e-14, ru.compositions)
    @test ru.fractions ≈ rg.fractions rtol = 1e-12
    @test all(isapprox.(ru.compositions, rg.compositions; rtol = 1e-12)) && isapprox(ru.volumes, rg.volumes; rtol = 1e-10)
    @test CL.index_reduction(MultiPhaseTPFlash(strict = true), trues(3)).strict
    @test MultiPhaseTPFlash(flash_result = good, strict = true).strict
    # a component absent from a phase (methane in the aqueous phase set to exactly 0) is not an equilibrium of an
    # equation of state: the gate reports it, and the polish starts from the equal-fugacity value
    k = argmax([c[3] for c in good.compositions])
    c0 = [copy(c) for c in good.compositions]; c0[k][1] = 0.0; c0[k] ./= sum(c0[k])
    z0 = sum(good.fractions .* c0) ./ sum(good.fractions)          # the feed of the modified phases: balance closed
    f, lnf_only, _ = CL.multiphase_convergence(mp_c1co2w, p, T, z0, c0, good.fractions, good.volumes, fill(:liquid, CL.numphases(good)))
    @test occursin("component 1 absent from phase $k", f) && lnf_only
    r0 = CL.multiphase_gated_result(mp_c1co2w, p, T, z0, CL.FlashResult(c0, copy(good.fractions), copy(good.volumes), good.data), MultiPhaseTPFlash())
    @test CL.numphases(r0) == CL.numphases(good) && all(isfinite, r0.fractions) && r0.compositions[k][1] > 0
    @test mp_lnf_spread(mp_c1co2w, T, r0) <= 1e-8 && mp_balance(r0, z0) < 1e-10
    @test r0.data.g ≈ first(CL.modified_gibbs(mp_c1co2w, r0)) rtol = 1e-12
end

@testset "MultiPhaseTPFlash: the gate leaves activity models, solids and CEM polish unchanged" begin
    act = UNIFAC(["water", "cyclohexane", "propane"]; puremodel = DIPPR101Sat)
    p, T, z = 1e5, 298.15, [0.333, 0.333, 0.334]          # the state of api_flash.jl's "Multiphase algorithm" (system3)
    a, b = CL.tp_flash_impl(act, p, T, z, MultiPhaseTPFlash()), CL.tp_flash_multi_impl(act, p, T, z, MultiPhaseTPFlash())
    @test a.fractions == b.fractions && a.compositions == b.compositions
    # PR CO2/H2O/CH4 at 240 K, 30 bar: the flash returns three phases with methane absent from one of them, and the
    # polish does not converge, so the gated result is NaN-filled (strict throws). CEMFlash's local flash returns the
    # flash's own result, which its polish checks itself
    p, T, z = 30e5, 240.0, [0.60, 0.35, 0.05]
    @test_throws r"did not converge" CL.tp_flash_impl(mp_pr3, p, T, z, MultiPhaseTPFlash(strict = true))
    @test all(isnan, CL.tp_flash_impl(mp_pr3, p, T, z, MultiPhaseTPFlash()).fractions)
    m = MultiPhaseTPFlash(strict = true)
    rc = CL.cem_local_flash(mp_pr3, p, T, z, m)
    @test all(isfinite, rc.fractions) && isequal(rc.fractions, CL.tp_flash_multi_impl(mp_pr3, p, T, z, m).fractions)
    @test CL.cem_local_flash(mp_c1co2w, 1.9e6, 240.0, [0.05, 0.90, 0.05], m).fractions ==
          CL.tp_flash_multi_impl(mp_c1co2w, 1.9e6, 240.0, [0.05, 0.90, 0.05], m).fractions
    # CEMFlash's polish reaches that flash: cem_polish calls cem_local_flash, not tp_flash_impl, and the MultiPhaseTPFlash
    # method of cem_local_flash calls tp_flash_multi_impl
    polish_code = string(only(code_lowered(CL.cem_polish, Tuple{Any, Any, Any, Any, Any, Any, typeof(m), Any})))
    @test occursin("cem_local_flash", polish_code) && !occursin("tp_flash_impl", polish_code)
    local_code = string(only(code_lowered(CL.cem_local_flash, Tuple{typeof(mp_pr3), Float64, Float64, Vector{Float64}, typeof(m)})))
    @test occursin("tp_flash_multi_impl", local_code) && !occursin("tp_flash_impl", local_code)
end

@testset "MultiPhaseTPFlash: a phase cap that leaves an unstable result" begin
    # SRK CH4/CO2/H2O at 240 K, 1.9 MPa is three-phase: with max_phases = 2 no phase can be added, and a swap needs the
    # feed in the span of the two kept phases. The converged two-phase result is returned, strict throws
    p, T, z = 1.9e6, 240.0, [0.05, 0.90, 0.05]
    r2 = tp_flash2(mp_c1co2w, p, T, z, MultiPhaseTPFlash(max_phases = 2))
    @test CL.numphases(r2) == 2 && all(isfinite, r2.fractions)
    @test mp_lnf_spread(mp_c1co2w, T, r2) <= 1e-8 && mp_balance(r2, z) < 1e-10
    @test mp_min_tm(mp_c1co2w, p, T, r2) < -1e-8
    @test_throws r"phase cap" tp_flash2(mp_c1co2w, p, T, z, MultiPhaseTPFlash(max_phases = 2, strict = true))
    @test_logs (:info, r"max_phases") match_mode = :any tp_flash2(mp_c1co2w, p, T, z, MultiPhaseTPFlash(max_phases = 2, verbose = true))
    # without the cap the same state is three-phase, and strict does not throw
    @test CL.numphases(tp_flash2(mp_c1co2w, p, T, z, MultiPhaseTPFlash(strict = true))) == 3
    # the trial phase kept out by the cap is judged at the returned state. SRK CH4/nC6 (k = 0), 222.5 K, 10 MPa: the
    # binary is at its cap of 2 phases, and at the flash's own state (max|Δln f| 1.2e-6) the stability test reports a
    # trial phase with tm = -6.7e-8; against the polished state (max|Δln f| about 2e-12) its tm is +9e-12, and strict
    # does not throw
    mp_c1nc6 = SRK(["methane", "hexane"]); CL.set_k!(mp_c1nc6, zeros(2, 2))
    r6 = tp_flash2(mp_c1nc6, 1e7, 222.5, [0.94, 0.06], MultiPhaseTPFlash(strict = true))
    @test CL.numphases(r6) == 2 && mp_lnf_spread(mp_c1nc6, 222.5, r6) <= 1e-8
    @test mp_min_tm(mp_c1nc6, 1e7, 222.5, r6) >= -1e-8
end

"""
phase count, max|Δln f| ≤ 1e-8, material balance and stability of a MultiPhaseTPFlash result. A result that passes the
gate without the polish keeps the material balance of successive substitution (up to a few 1e-10 here), a polished one
closes it to rounding. A NaN-filled result fails without a stability test (none is run on NaN compositions)
"""
function mp_literature_check(model, p, T, z, np)
    r = tp_flash2(model, p, T, z, MultiPhaseTPFlash())
    @test CL.numphases(r) == np
    @test mp_lnf_spread(model, T, r) <= 1e-8
    @test mp_balance(r, z) < 1e-9
    @test all(isfinite, r.fractions) && mp_min_tm(model, p, T, r) >= -1e-8
    return r
end

@testset "MultiPhaseTPFlash: literature states" begin
    @testset "Lapene et al. (2010) reservoir fluid with water, 450 K, 200 bar: three liquids" begin
        r = mp_literature_check(mp_prl, 200e5, 450.0, mp_lz, 3)
        @test r.data.vapour_idx == -1
    end
    @testset "Lapene et al. (2010) reservoir fluid with water, 300 K, 50 bar: VLL" begin
        # the feed rounded to 12 significant digits: at lfeed/120 itself, the Gibbs minimisation of the flash returns a
        # phase with an unnormalised composition, which the gate NaN-fills; a relative perturbation of 1e-12 of the feed
        # converges
        mp_literature_check(mp_prl, 50e5, 300.0, round.(mp_lz, sigdigits = 12), 3)
        # at lfeed/120 itself the case is a knife edge: whether the flash converges there depends on the platform. Either
        # the result passes the output gate, or it is NaN-filled; it is never returned as converged without passing
        r = tp_flash2(mp_prl, 50e5, 300.0, mp_lz, MultiPhaseTPFlash())
        if all(isnan, r.fractions)
            @test all(c -> all(isnan, c), r.compositions)
        else
            @test all(isfinite, r.fractions)
            @test mp_lnf_spread(mp_prl, 300.0, r) <= 1e-8
            @test mp_balance(r, mp_lz) < 1e-9
        end
    end
    @testset "SRK CH4/CO2/H2O, 240 K, 1.9 MPa and 260 K, 3.1 MPa: VLL" begin
        mp_literature_check(mp_c1co2w, 1.9e6, 240.0, [0.05, 0.90, 0.05], 3)
        mp_literature_check(mp_c1co2w, 3.1e6, 260.0, [0.05, 0.90, 0.05], 3)
    end
    @testset "Okuno et al. (2010) CO2/CH4/nC20, 277.594444 K, 6894757 Pa: VLL" begin
        mp_literature_check(mp_oku, 6894757.0, 277.594444, [0.696, 0.177, 0.127], 3)
    end
    @testset "Stateva & Tsvetkov (1994) SRK CH4/CO2/H2S, 211.4 K, 5.877 MPa: VLL" begin
        mp_literature_check(mp_st94, 5.877e6, 211.4, [0.5, 0.1, 0.4], 3)
    end
    @testset "PR methane/nonane/water, 310 K, 240 bar: LL" begin
        mp_literature_check(mp_c1c9w, 240e5, 310.0, [0.4, 0.2, 0.4], 2)
    end
end

"""
converged two-phase state of MultiPhaseTPFlash's start (successive substitution from its K-value split, on the
normalised feed as the flash runs it) and its cache
"""
function mp_two_phase_start(model, p, T, z0)
    opt = MultiPhaseTPFlash()
    z = z0 ./ sum(z0)
    r0 = CL.pt_flash_x0(model, p, T, z, opt)
    idx = Ref(0); CL.set_idx_vapour!(idx, model, r0)
    res = CL.FlashResult([collect(r0.compositions[1]), collect(r0.compositions[2])], [r0.fractions[1], r0.fractions[2]],
                         [r0.volumes[1], r0.volumes[2]], CL.FlashData(p, T))         # plain vectors, as tp_flash_multi
    cache = CL.resize_cache!(CL.tp_flash_multi_cache(model, p, T, z), 2)
    ok = CL.tp_flash_multi_ss!(model, p, T, z, (res, idx), cache[2], opt)
    return res, idx, cache, ok
end

# Fathi & Hickel (2021), Y8 gas condensate (PR, constants of their Table 1, kᵢⱼ = 0). At 250 K, 100 bar the converged
# liquid-liquid split of the start has a trial phase with tm = -1.04e-9 in its stability test: one of the two phases,
# to rounding. Added as a third phase it duplicates a phase and the solve fails (a NaN-filled result). A trial phase is
# added only below tm = -1e-8: the split is the result. The same at 375.3 K, 194.8 bar (their point C, Table 3)
@testset "MultiPhaseTPFlash: a trial phase is added only below tm = -1e-8 (Fathi & Hickel 2021, Y8)" begin
    ω = [0.008, 0.098, 0.152, 0.251, 0.305, 0.484]
    y8 = PR(["methane", "ethane", "propane", "pentane", "heptane", "decane"];
        userlocations = (; Tc = [190.6, 305.4, 369.8, 469.6, 540.3, 617.9],
            Pc = [4.54e6, 4.82e6, 4.19e6, 3.33e6, 2.74e6, 2.10e6], acentricfactor = ω,
            Mw = [16.043, 30.07, 44.097, 72.151, 100.205, 142.285], k = zeros(6, 6)),
        alpha_userlocations = (; acentricfactor = ω))
    z = [0.8097, 0.0566, 0.0306, 0.0457, 0.0330, 0.0244]
    # the stability test of the converged split: a trial phase at tm in (-1e-8, 0), not added
    res, idx, cache, ok = mp_two_phase_start(y8, 1e7, 250.0, z)
    @test ok && CL.numphases(res) == 2
    @test !CL._add_phases!(y8, 1e7, 250.0, z ./ sum(z), (res, idx), cache, MultiPhaseTPFlash())
    @test CL.numphases(res) == 2
    found, found_lnϕ = cache[1][2], cache[1][3]
    d = [log.(x) .+ first(CL.modified_lnϕ(y8, 1e7, 250.0, x, nothing; vol0 = v))
         for (x, v) in zip(res.compositions, res.volumes)]
    tms = [1 + sum(w .* (log.(w) .+ lw .- dj .- 1)) for (w, lw) in zip(found, found_lnϕ), dj in d]
    @test !isempty(tms) && -1e-8 < minimum(tms) < 0
    # through the method: the split, stable
    mp_literature_check(y8, 1e7, 250.0, z, 2)
    r = mp_literature_check(y8, 1.948e7, 375.3, z, 2)
    xl, xv = sort(r.compositions, by = x -> x[1])                     # liquid and vapour, Table 3
    @test xl ≈ [0.60400388, 0.05844115, 0.03965730, 0.09067889, 0.09260111, 0.11461768] atol = 2e-4
    @test xv ≈ [0.81762325, 0.05652908, 0.03025112, 0.04396745, 0.03070421, 0.02092489] atol = 2e-4
    # the lowest tm of the matrix of _add_phases! that is not NaN (the swap at the phase cap and its record use it)
    @test CL.multiphase_tpd_argmin([1.0 NaN; -2.0 -3.0]) == CartesianIndex(2, 2)
    @test CL.multiphase_tpd_argmin([NaN -1.0 -1.0]) == CartesianIndex(1, 2)
    @test CL.multiphase_tpd_argmin([-0.5 -2.0; -2.0 NaN]) == argmin([-0.5 -2.0; -2.0 Inf])
end

# PR CH4/CO2/nC4/H2O at 325 K, 40 bar (VLL). The stability test of the converged vapour-liquid split of the start
# finds a second liquid. Split from the water-rich liquid it is at its bound: the interval of its fraction is 5e-13
# long, the rest of the liquid loses a component, and the split is NaN there. With a vapour and one liquid the vapour
# was not a split source, so the unstable split was the result. The vapour is now the last source, and the split from
# it (fraction 0.19) gives the VLL. The same at the Stateva & Tsvetkov (1994) SRK CH4/CO2/H2S ternary at 211.65 K,
# 5.93577 MPa (VLL). A split at its bound is still taken when no other split is accepted: PR CO2/H2O/CH4 at 250 K,
# 30 bar stays VLL
@testset "MultiPhaseTPFlash: the vapour is a split source; a split away from its bound is preferred" begin
    p, T, z = 40e5, 325.0, [0.30, 0.10, 0.20, 0.40]
    mp_literature_check(mp_pr4, p, T, z, 3)
    mp_literature_check(mp_st94, 5.93577e6, 211.65, [0.5, 0.1, 0.4], 3)
    mp_literature_check(mp_pr3, 30e5, 250.0, [0.60, 0.35, 0.05], 3)
    # the start, and its stability test
    res, idx, cache, ok = mp_two_phase_start(mp_pr4, p, T, z)
    @test ok && CL.numphases(res) == 2 && idx[] != 0
    iv = idx[]; il = 3 - iv
    y, x, vy, vx = copy(res.compositions[iv]), copy(res.compositions[il]), res.volumes[iv], res.volumes[il]
    @test CL._add_phases!(mp_pr4, p, T, z, (res, idx), cache, MultiPhaseTPFlash())
    @test CL.numphases(res) == 3
    w, vw = cache[1][2][1], cache[1][4][1]                       # the trial phase of the stability test
    @test res.compositions[iv] == w                              # the vapour is split: it holds the trial phase
    @test res.compositions[il] == x                              # the liquid is not
    # the two splits: from the liquid at its bound, from the vapour away from it
    rl, βl = CL._split_phase_tpd(mp_pr4, p, T, x, w, :liquid, :liquid, vx, vw)
    rv, βv = CL._split_phase_tpd(mp_pr4, p, T, y, w, :vapour, :liquid, vy, vw)
    @test βl < 1e-12 && βl - rl.fractions[2] <= CL.MULTIPHASE_SPLIT_BETA_TOL
    @test rv.data.g < -1e-3 && βv - rv.fractions[2] > CL.MULTIPHASE_SPLIT_BETA_TOL
    sv = CL.split_phase_tpd(mp_pr4, p, T, y, w, :vapour, :liquid, vy, vw)   # the public helper: the same split
    @test sv.fractions == rv.fractions && sv.compositions == rv.compositions && sv.volumes == rv.volumes
    @test sv.data.g == rv.data.g
end

@testset "MichelsenMultiPhaseTPFlash: returns MichelsenTPFlash's result where it is stable" begin
    for (model, p, T, z) in ((mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05]),            # vapour-liquid
                             (mp_c1c9w, 240e5, 310.0, [0.4, 0.2, 0.4]),            # liquid-liquid
                             (mp_c1h2s, 4052000.0, 190.0, [0.5, 0.5]),              # liquid-liquid (Michelsen & Mollerup 2007, p. 294)
                             (mp_pr4, 2e5, 460.0, [0.30, 0.10, 0.20, 0.40]))        # single vapour
        a = tp_flash2(model, p, T, z, MichelsenMultiPhaseTPFlash())
        b = tp_flash2(model, p, T, z, MichelsenTPFlash())
        @test a.fractions == b.fractions && a.compositions == b.compositions && a.volumes == b.volumes
    end
end

@testset "MichelsenMultiPhaseTPFlash: scope, keywords, stability of a split, max_phases below the phase count" begin
    @test_throws ArgumentError tp_flash2(UNIFAC(["water", "cyclohexane", "propane"]; puremodel = DIPPR101Sat), 1e5, 298.15, [1/3, 1/3, 1/3], MichelsenMultiPhaseTPFlash())
    @test_throws ArgumentError MichelsenMultiPhaseTPFlash(max_phases = 1)
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    r2 = tp_flash2(mp_pr4, p, T, z, MichelsenTPFlash())                               # VL, a third phase exists
    st = CL.multiphase_split_tpd(mp_pr4, p, T, r2.compositions, r2.volumes, [:liquid, :vapour])
    @test st !== nothing && st.tm < -0.5                                              # verifier: tm -0.735
    @test st.w[3] ≈ 0.942 atol = 0.01
    rs = tp_flash2(mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MichelsenTPFlash())
    @test CL.multiphase_split_tpd(mp_pr3, 40e5, 320.0, rs.compositions, rs.volumes, [:liquid, :vapour]) === nothing
    r = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash(max_phases = 2))
    @test CL.numphases(r) == 2 && mp_lnf_spread(mp_pr4, T, r) <= 1e-8 && mp_balance(r, z) < 1e-10
    @test_throws ErrorException tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash(max_phases = 2, strict = true))
    s = CL.michelsen_multiphase_state(mp_pr4, T, r2)
    s.comps[2] .+= [1e-3, -1e-3, 0, 0]                          # vapour: stays positive, breaks the balance
    @test all(isnan, CL.michelsen_multiphase_result(mp_pr4, p, T, z, s, MichelsenMultiPhaseTPFlash()).fractions)
    @test_throws ErrorException CL.michelsen_multiphase_result(mp_pr4, p, T, z, s, MichelsenMultiPhaseTPFlash(strict = true))
end

# PR water/hexane (kᵢⱼ = 0.48) at 300 K, 1 bar, z = [0.5, 0.5]: two liquids. Before its verification, MichelsenTPFlash
# has a metastable vapour-liquid split here (a supersaturated hexane-rich "vapour"), in whose water-rich liquid hexane is
# a trace, 7.4e-21, below the amount at which tpd2 otherwise leaves a component out (index_reduction, 4·eps). The
# stability test of the split must keep it and find the hexane-rich liquid (tm about -1.44, below the -1.31 of the root
# check of the vapour). A binary is at its phase cap with two phases (max_phases = 2): from that split, the hexane-rich
# liquid takes the place of the vapour, and the new method returns the liquid-liquid split, G/RT -2.5174
# (Σₖ βₖ Σᵢ xᵢₖ ln(xᵢₖ φᵢₖ)), as MichelsenTPFlash(equilibrium = :lle) finds it
@testset "MichelsenMultiPhaseTPFlash: the stability test of a split keeps trace components of the reference phase" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, mp_symk(2, [(1,2)=>0.48]))
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    r, _, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())          # the split before the verification
    @test r.data.vapour_idx == 2 && 0 < r.compositions[1][2] < 4eps()                 # the metastable vapour-liquid split
    st = CL.multiphase_split_tpd(wc6, p, T, r.compositions, r.volumes, [:liquid, :vapour])
    @test st !== nothing && st.tm < -1.4 && st.w[2] > 0.99 && st.phase == :liquid    # the hexane-rich liquid of the test
    rlle = tp_flash2(wc6, p, T, z, MichelsenTPFlash(equilibrium = :lle))
    gred(r) = sum(r.fractions[k] * sum(r.compositions[k] .* log.(r.compositions[k] .* CL.VT_fugacity_coefficient(wc6, r.volumes[k], T, r.compositions[k])))
                  for k in eachindex(r.fractions))
    # from that split (steps 2-6), and the whole method; stable: strict does not throw
    for rn in (CL.michelsen_multiphase_from_start(wc6, p, T, z, r, MichelsenMultiPhaseTPFlash(strict = true)),
               tp_flash2(wc6, p, T, z, MichelsenMultiPhaseTPFlash(strict = true)))
        @test CL.numphases(rn) == 2 && rn.data.vapour_idx == -1
        @test mp_lnf_spread(wc6, T, rn) <= 1e-8 && mp_balance(rn, z) < 1e-10 && mp_min_tm(wc6, p, T, rn) >= -1e-8
        @test sort(rn.fractions) ≈ sort(rlle.fractions) atol = 1e-6
        @test rn.data.g ≈ rlle.data.g rtol = 1e-10
        @test gred(rn) ≈ -2.51740 atol = 1e-5
    end
end

@testset "F-phase solve: PR CH4/CO2/nC4/H2O, 300 K, 20 bar, from the two-phase split and the stationary point" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    r2 = tp_flash2(mp_pr4, p, T, z, MichelsenTPFlash())
    st = CL.multiphase_split_tpd(mp_pr4, p, T, r2.compositions, r2.volumes, [:liquid, :vapour])
    for m in (MichelsenMultiPhaseTPFlash(), MichelsenMultiPhaseTPFlash(ss_iters = 0), MichelsenMultiPhaseTPFlash(second_order = false))
        s = CL.michelsen_multiphase_add_phase!(CL.michelsen_multiphase_state(mp_pr4, T, r2), mp_pr4, p, T, st)
        @test CL.michelsen_multiphase_solve!(s, mp_pr4, p, T, z, m)
        @test sort(s.β) ≈ sort([0.39916513, 0.14375586, 0.45707901]) atol = 1e-6
    end
end

@testset "F-phase solve tolerates a duplicate phase (PR CO2/H2O/CH4, 320 K, 40 bar)" begin
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    r2 = tp_flash2(mp_pr3, p, T, z, MichelsenTPFlash())          # stable vapour-liquid split
    w = r2.compositions[2] .* (1 .+ [1e-6, -1e-6, 2e-6]); w ./= sum(w)
    st = (tm = -1e-3, w = w, v = r2.volumes[2], phase = :vapour)
    for m in (MichelsenMultiPhaseTPFlash(), MichelsenMultiPhaseTPFlash(ss_iters = 0))
        s = CL.michelsen_multiphase_add_phase!(CL.michelsen_multiphase_state(mp_pr3, T, r2), mp_pr3, p, T, st)
        @test CL.michelsen_multiphase_solve!(s, mp_pr3, p, T, z, m)
        # fractions of the phases that coincide with each phase of the split add up to that phase's fraction
        βgroup = [sum(s.β[k] for k in eachindex(s.β) if maximum(abs.(s.comps[k] .- r2.compositions[j])) < 1e-5; init = 0.0) for j in 1:2]
        @test βgroup ≈ r2.fractions atol = 1e-7
        # with ss_iters = 0 the Newton combines the duplicate with the vapour: the combined phase stays in the state, at
        # β = 0 (successive substitution keeps both copies active)
        m.ss_iters == 0 && @test s.β[3] == 0 && count(>(0), s.β) == 2
        # the removal step before the stability test leaves the two phases of the split
        CL.michelsen_multiphase_remove!(s, mp_pr3, p, T)
        @test length(s.β) == 2
        @test sort(s.β) ≈ sort(r2.fractions) atol = 1e-7
    end
end

# PR water/hexane (kᵢⱼ = 0.48) at 300 K, 1 bar, z = [0.5, 0.5]: the metastable vapour-liquid split of MichelsenTPFlash
# before its verification (G/RT -1.7953) and the hexane-rich liquid of its stability test (tm about -1.44), added as a
# third phase. In a binary at most two phases coexist: the solve takes the vapour out (β = 0) and converges the two
# liquids, G/RT -2.5174 (the liquid-liquid split, as MichelsenTPFlash(equilibrium = :lle) finds it)
@testset "F-phase solve: water/hexane, the second liquid replaces a metastable vapour" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, mp_symk(2, [(1,2)=>0.48]))
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    r, _, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())          # the split before the verification
    @test r.data.vapour_idx == 2
    st = CL.multiphase_split_tpd(wc6, p, T, r.compositions, r.volumes, [:liquid, :vapour])
    s = CL.michelsen_multiphase_add_phase!(CL.michelsen_multiphase_state(wc6, T, r), wc6, p, T, st)
    @test length(s.β) == 3 && s.phases == [:liquid, :vapour, :liquid] && s.β[3] == 1e-3
    @test CL.michelsen_multiphase_solve!(s, wc6, p, T, z, MichelsenMultiPhaseTPFlash())
    @test s.β[2] == 0 && count(>(0), s.β) == 2                    # the vapour is inactive
    act = findall(>(0), s.β)
    rl = CL.michelsen_multiphase_result(wc6, p, T, z, (comps = s.comps[act], β = s.β[act], vols = s.vols[act], phases = s.phases[act]),
                                        MichelsenMultiPhaseTPFlash(strict = true))
    @test rl.data.vapour_idx == -1 && mp_lnf_spread(wc6, T, rl) <= 1e-8 && mp_balance(rl, z) < 1e-10
    # reduced Gibbs energy Σₖ βₖ Σᵢ xᵢₖ ln(xᵢₖ φᵢₖ) (G/RT per mole, against the ideal gas at T and p)
    gred(r) = sum(r.fractions[k] * sum(r.compositions[k] .* log.(r.compositions[k] .* CL.VT_fugacity_coefficient(wc6, r.volumes[k], T, r.compositions[k])))
                  for k in eachindex(r.fractions))
    @test gred(rl) ≈ -2.5174 atol = 1e-4
    @test gred(r) ≈ -1.7953 atol = 1e-4
    rlle = tp_flash2(wc6, p, T, z, MichelsenTPFlash(equilibrium = :lle))
    @test sort(rl.fractions) ≈ sort(rlle.fractions) atol = 1e-6
    @test rl.data.g ≈ rlle.data.g rtol = 1e-10
end

@testset "MichelsenMultiPhaseTPFlash: scope check also for a pure feed" begin
    act3 = UNIFAC(["water", "cyclohexane", "propane"]; puremodel = DIPPR101Sat)
    @test_throws ArgumentError tp_flash2(act3, 1e5, 298.15, [1.0, 0.0, 0.0], MichelsenMultiPhaseTPFlash())
end

@testset "F-phase Newton: a vanishing phase leaves at the collapse bound" begin
    # PR CO2/H2O/CH4, 320 K, 40 bar: the stable vapour-liquid split and a third phase (a CO2-rich liquid) that must
    # vanish. Without merging, its amounts fall by a factor of about 100 per step (0.99 of the distance to nᵢₖ = 0) and
    # the iteration runs to maxiter (β₃ about 1e-203 after 100 steps). With collapse_tol the phase leaves when β₃ falls
    # below collapse_tol·Σz: β₃ = 0, and the other two phases are converged
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    r = tp_flash2(mp_pr3, p, T, z, MichelsenTPFlash())                # stable vapour-liquid split
    w = [0.95, 0.01, 0.04]; vw = volume(mp_pr3, p, T, w; phase = :liquid)
    mp_start3() = ([copy(r.compositions[1]), copy(r.compositions[2]), copy(w)], [(1 - 1e-3) .* r.fractions..., 1e-3],
                   [r.volumes..., vw], [:liquid, :vapour, :liquid])
    comps, β, vols, phases = mp_start3()
    out = CL.multiphase_newton!(mp_pr3, p, T, z, comps, β, vols, phases; collapse_tol = 1e-30)
    @test length(β) == 3 && β[3] == 0 && out.iters <= 30
    # the exit stops the iteration: converged and max|Δln f| are those of the other two phases at that point
    @test out.lnf_err ≈ mp_lnf_spread(mp_pr3, T, (compositions = comps[1:2], volumes = vols[1:2])) rtol = 1e-6
    @test out.converged == (out.lnf_err <= 1e-10)
    # the Newton on the other two phases converges to the split
    c2, β2, v2, ph2 = comps[1:2], β[1:2], vols[1:2], phases[1:2]
    out2 = CL.multiphase_newton!(mp_pr3, p, T, z, c2, β2, v2, ph2)
    @test out2.converged && out2.iters <= 10
    @test β2 ≈ r.fractions atol = 1e-8
    @test CL.multiphase_convergence(mp_pr3, p, T, z, c2, β2, v2, ph2)[1] === nothing
    # without the exit the phase stays, below the collapse bound, and the Newton runs to maxiter unconverged
    comps, β, vols, phases = mp_start3()
    out0 = CL.multiphase_newton!(mp_pr3, p, T, z, comps, β, vols, phases; maxiter = 100)
    @test !out0.converged && out0.iters == 100 && 0 < β[3] < 1e-30
end

@testset "F-phase solve: an added phase that must vanish (PR CO2/H2O/CH4, 320 K, 40 bar)" begin
    # the stable vapour-liquid split and a CO2-rich liquid added as a third phase: the multiphase Rachford-Rice takes it
    # out in the first iteration (β = 0, inactive), also with ss_iters = 0, and the two-phase result passes the gate
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    r2 = tp_flash2(mp_pr3, p, T, z, MichelsenTPFlash())
    w = [0.95, 0.01, 0.04]
    st = (tm = -1e-3, w = w, v = volume(mp_pr3, p, T, w; phase = :liquid), phase = :liquid)
    for m in (MichelsenMultiPhaseTPFlash(), MichelsenMultiPhaseTPFlash(ss_iters = 0), MichelsenMultiPhaseTPFlash(second_order = false))
        s = CL.michelsen_multiphase_add_phase!(CL.michelsen_multiphase_state(mp_pr3, T, r2), mp_pr3, p, T, st)
        @test CL.michelsen_multiphase_solve!(s, mp_pr3, p, T, z, m)
        @test length(s.β) == 3 && s.β[3] == 0
        @test s.β[1:2] ≈ r2.fractions atol = 1e-9
        @test all(isapprox.(s.comps[1:2], r2.compositions; atol = 1e-9))
    end
end

@testset "F-phase solve: one more round after a second-order stage that stops early (Stateva & Tsvetkov 1994)" begin
    # SRK CH4/CO2/H2S at 211.4 K, 5.877 MPa: three phases, two of them liquids near a critical point, slow in successive
    # substitution. After 15 iterations, BFGS (second_order = false) stops at max|Δln f| 1.8e-6; successive substitution
    # from there and BFGS again converge to the split that the modified-Cholesky Newton finds. The behaviour tested is
    # that both converge to the same split; the log test documents the path at the time of writing (the only state known
    # to reach the extra round): if a change of the BFGS stage converges it without the extra round, drop that line
    p, T, z = 5.877e6, 211.4, [0.5, 0.1, 0.4]
    r2 = tp_flash2(mp_st94, p, T, z, MichelsenTPFlash())
    st = CL.multiphase_split_tpd(mp_st94, p, T, r2.compositions, r2.volumes, [:liquid, r2.data.vapour_idx == 2 ? :vapour : :liquid])
    s1 = CL.michelsen_multiphase_add_phase!(CL.michelsen_multiphase_state(mp_st94, T, r2), mp_st94, p, T, st)
    @test CL.michelsen_multiphase_solve!(s1, mp_st94, p, T, z, MichelsenMultiPhaseTPFlash())
    s2 = CL.michelsen_multiphase_add_phase!(CL.michelsen_multiphase_state(mp_st94, T, r2), mp_st94, p, T, st)
    ok2 = @test_logs (:info, r"one more round") match_mode = :any CL.michelsen_multiphase_solve!(s2, mp_st94, p, T, z, MichelsenMultiPhaseTPFlash(second_order = false, verbose = true))
    @test ok2
    @test count(>(0), s1.β) == 3
    @test s2.β ≈ s1.β atol = 1e-8
end

"phase count, max|Δln f| ≤ 1e-8, material balance and stability of a MichelsenMultiPhaseTPFlash result"
function mp_michelsen_check(model, p, T, z, np; kw...)
    r = tp_flash2(model, p, T, z, MichelsenMultiPhaseTPFlash(; kw...))
    @test CL.numphases(r) == np
    @test mp_lnf_spread(model, T, r) <= 1e-8
    @test mp_balance(r, z) < 1e-10
    @test mp_min_tm(model, p, T, r) >= -1e-8
    return r
end

@testset "MichelsenMultiPhaseTPFlash: three and four phases" begin
    @testset "PR CH4/CO2/nC4/H2O, 300 K, 20 bar: VLL" begin
        r = mp_michelsen_check(mp_pr4, 20e5, 300.0, [0.30, 0.10, 0.20, 0.40], 3)
        @test r.fractions[sortperm(r.volumes)] ≈ [0.39916513, 0.14375586, 0.45707901] atol = 1e-6
    end
    @testset "PR CH4/CO2/nC4/H2O, 280 K, 60 bar: VLL" begin
        r = mp_michelsen_check(mp_pr4, 60e5, 280.0, [0.30, 0.10, 0.20, 0.40], 3)
        @test r.fractions[sortperm(r.volumes)] ≈ [0.399887, 0.32655757, 0.27355544] atol = 1e-5
        # a dense methane-rich phase: the vapour is the phase identified as vapour at its own volume (the largest if several)
        @test r.data.vapour_idx == something(findlast(k -> CL.VT_identify_phase(mp_pr4, r.volumes[k], 280.0, r.compositions[k]) == :vapour, 1:3), -1)
    end
    @testset "Lapene et al. (2010) reservoir fluid with water, 450 K, 200 bar: three liquids" begin
        r = mp_michelsen_check(mp_prl, 2e7, 450.0, mp_lz, 3)
        @test r.data.vapour_idx == -1
        @test r.data.g <= tp_flash2(mp_prl, 2e7, 450.0, mp_lz, MultiPhaseTPFlash()).data.g + 1e-9
    end
    @testset "Lapene et al. (2010) reservoir fluid with water, 300 K, 50 bar: VLL" begin
        mp_michelsen_check(mp_prl, 50e5, 300.0, mp_lz, 3)
    end
    @testset "SRK CH4/CO2/H2O, 240 K, 1.9 MPa and 260 K, 3.1 MPa: VLL" begin
        mp_michelsen_check(mp_c1co2w, 1.9e6, 240.0, [0.05, 0.90, 0.05], 3)
        mp_michelsen_check(mp_c1co2w, 3.1e6, 260.0, [0.05, 0.90, 0.05], 3)
    end
    @testset "Okuno et al. (2010) CO2/CH4/nC20, 277.594444 K, 6894757 Pa: VLL" begin
        mp_michelsen_check(mp_oku, 6894757.0, 277.594444, [0.696, 0.177, 0.127], 3)
    end
    @testset "Stateva & Tsvetkov (1994) SRK CH4/CO2/H2S, 211.4 K, 5.877 MPa: VLL" begin
        mp_michelsen_check(mp_st94, 5.877e6, 211.4, [0.5, 0.1, 0.4], 3)
    end
    @testset "PR CO2/methane/hexadecane/water (issue 664 model), 255 K, 5 MPa: four phases" begin
        z = [0.45, 0.20, 0.20, 0.15]
        r = mp_michelsen_check(mp_664, 5e6, 255.0, z, 4)                   # as many phases as components: max_phases
        @test r.data.g <= tp_flash2(mp_664, 5e6, 255.0, z, MultiPhaseTPFlash(full_tpd = true)).data.g + 1e-9
    end
end

@testset "MichelsenMultiPhaseTPFlash: repeated calls are bit-identical" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    r1 = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash())
    for _ in 1:5
        r = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash())
        @test isequal(r.fractions, r1.fractions) && isequal(r.compositions, r1.compositions) &&
              isequal(r.volumes, r1.volumes) && isequal(r.data.g, r1.data.g) && r.data.vapour_idx == r1.data.vapour_idx
    end
end

@testset "MichelsenMultiPhaseTPFlash: absent and trace components" begin
    p, T = 20e5, 300.0
    # carbon dioxide absent: the flash runs in the three other components, max_phases = 4 is reduced to 3
    z0 = [0.3, 0.0, 0.3, 0.4]
    r0 = tp_flash2(mp_pr4, p, T, z0, MichelsenMultiPhaseTPFlash(max_phases = 4))
    @test all(c -> length(c) == 4 && iszero(c[2]), r0.compositions)
    @test CL.numphases(r0) <= 3 && all(isfinite, r0.fractions)
    @test mp_lnf_spread(mp_pr4, T, r0) <= 1e-8 && mp_balance(r0, z0) < 1e-10
    # carbon dioxide as a trace of 1e-14
    zt = [0.3, 1e-14, 0.3, 0.4 - 1e-14]
    rt = tp_flash2(mp_pr4, p, T, zt, MichelsenMultiPhaseTPFlash())
    @test all(isfinite, rt.fractions) && all(c -> all(isfinite, c), rt.compositions) && all(isfinite, rt.volumes)
    @test CL.numphases(rt) == CL.numphases(r0)
    @test mp_lnf_spread(mp_pr4, T, rt) <= 1e-8 && mp_balance(rt, zt) < 1e-10
end

@testset "MichelsenMultiPhaseTPFlash: derivatives through a three-phase result" begin
    f(T) = tp_flash2(mp_pr4, 20e5, T, [0.30, 0.10, 0.20, 0.40], MichelsenMultiPhaseTPFlash()).fractions[2]
    @test CL.numphases(tp_flash2(mp_pr4, 20e5, 300.0, [0.30, 0.10, 0.20, 0.40], MichelsenMultiPhaseTPFlash())) == 3
    @test CL.ForwardDiff.derivative(f, 300.0) ≈ (f(300.0001) - f(299.9999)) / 2e-4 rtol = 1e-4
    # a result that fails the output gate is NaN-filled, and so are its derivatives (implicit AD of tp_flash2)
    z = [0.30, 0.10, 0.20, 0.40]
    s = CL.michelsen_multiphase_state(mp_pr4, 300.0, tp_flash2(mp_pr4, 20e5, 300.0, z, MichelsenTPFlash()))
    s.comps[2] .+= [1e-3, -1e-3, 0, 0]                          # vapour: stays positive, breaks the balance
    rf = CL.michelsen_multiphase_result(mp_pr4, 20e5, 300.0, z, s, MichelsenMultiPhaseTPFlash())
    @test all(isnan, rf.fractions)
    fad(T) = CL.xy_flash_ad(rf, (mp_pr4, 20e5, T, z), (mp_pr4, 20e5, 300.0, z), CL.pressure, CL.temperature).fractions[1]
    @test isnan(CL.ForwardDiff.derivative(fad, 300.0))
end

# BigFloat temperature, pressure and feed: a two-phase state (PR CO2/H2O/CH4, 320 K, 40 bar, vapour-liquid) and a
# three-phase state (PR CH4/CO2/nC4/H2O, 300 K, 20 bar, vapour-liquid-liquid). The results are BigFloat, pass the output
# gate (its material balance tolerance does not depend on the number type) and agree with the Float64 results
@testset "MichelsenMultiPhaseTPFlash: BigFloat inputs" begin
    for (model, p, T, z, np) in ((mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], 2), (mp_pr4, 20e5, 300.0, [0.30, 0.10, 0.20, 0.40], 3))
        pb, Tb, zb = big(p), big(T), big.(z)
        r = tp_flash2(model, pb, Tb, zb, MichelsenMultiPhaseTPFlash(strict = true))
        r64 = tp_flash2(model, p, T, z, MichelsenMultiPhaseTPFlash())
        @test eltype(r.fractions) == BigFloat && CL.numphases(r) == np == CL.numphases(r64)
        phases = [CL.VT_identify_phase(model, r.volumes[k], Tb, r.compositions[k]) for k in eachindex(r.fractions)]
        @test CL.multiphase_convergence(model, pb, Tb, zb, r.compositions, r.fractions, r.volumes, phases; distinct = true)[1] === nothing
        @test mp_lnf_spread(model, Tb, r) <= 1e-8 && mp_balance(r, zb) < 1e-10
        @test sort(Float64.(r.fractions)) ≈ sort(r64.fractions) atol = 1e-12
    end
end

@testset "MichelsenMultiPhaseTPFlash: a removal step merges coinciding phases and deletes inactive ones" begin
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    r = tp_flash2(mp_pr3, p, T, z, MichelsenTPFlash())                # stable vapour-liquid split
    x, y = r.compositions
    x2 = x .* (1 .+ 1e-8 .* [1, -1, 1]); x2 ./= sum(x2)
    w = [0.95, 0.01, 0.04]
    s = (comps = [copy(x), x2, copy(y), w], β = [0.2, r.fractions[1] - 0.2, r.fractions[2], 0.0],
         vols = [r.volumes[1], r.volumes[1], r.volumes[2], volume(mp_pr3, p, T, w; phase = :liquid)],
         phases = [:liquid, :liquid, :vapour, :liquid])
    @test CL.michelsen_multiphase_remove!(s, mp_pr3, p, T)
    @test length(s.β) == 2 && length(s.comps) == 2 && length(s.vols) == 2 && length(s.phases) == 2
    @test s.β ≈ r.fractions atol = 1e-12
    @test maximum(abs.(s.comps[1] .- x)) < 1e-8 && s.comps[2] == y
    @test s.phases == [:liquid, :vapour]
    @test s.vols[1] ≈ r.volumes[1] rtol = 1e-6                                      # the merged phase's volume, solved at its composition
    @test s.vols[2] == r.volumes[2]
    @test s.vols[1] ≈ volume(mp_pr3, p, T, s.comps[1]; phase = :liquid) rtol = 1e-12
    @test !CL.michelsen_multiphase_remove!(s, mp_pr3, p, T)            # nothing left to remove
end

@testset "MichelsenMultiPhaseTPFlash: swap at the phase cap" begin
    # PR CH4/CO2/nC4/H2O is VLL at these states. With max_phases = 2, the trial phase of the stability test takes the place
    # of each phase of the two-phase start in turn; here every swap converges back to the start's split (300 K: vapour-
    # liquid, the trial phase a butane-rich liquid; 250 K and 265 K: liquid-liquid, the trial phase a vapour). The returned
    # split passes the gate, its Gibbs energy is not above the start's, and strict throws: a third phase exists
    z = [0.30, 0.10, 0.20, 0.40]
    for (p, T) in ((20e5, 300.0), (30e5, 250.0), (60e5, 265.0))
        r2 = tp_flash2(mp_pr4, p, T, z, MichelsenTPFlash())
        r = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash(max_phases = 2))
        @test CL.numphases(r) == 2 && mp_lnf_spread(mp_pr4, T, r) <= 1e-8 && mp_balance(r, z) < 1e-10
        @test r.data.g <= r2.data.g + 1e-10
        @test mp_min_tm(mp_pr4, p, T, r) < -1e-8
        @test_throws r"2-phase result is unstable \(tm = .*\): max_phases = 2 reached" tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash(max_phases = 2, strict = true))
    end
    @test_logs (:info, r"swap: the trial phase in place of phase 2") match_mode = :any tp_flash2(mp_pr4, 20e5, 300.0, z, MichelsenMultiPhaseTPFlash(max_phases = 2, verbose = true))
    # Lapene et al. (2010) reservoir fluid with water, 300 K, 50 bar (VLL), max_phases = 2: the water-rich liquid of the
    # stability test in place of a phase of the two-phase start converges to a split with a lower Gibbs energy (g -3.4695
    # against -3.0119), which is kept; a third phase still exists
    r2 = tp_flash2(mp_prl, 50e5, 300.0, mp_lz, MichelsenTPFlash())
    r = tp_flash2(mp_prl, 50e5, 300.0, mp_lz, MichelsenMultiPhaseTPFlash(max_phases = 2))
    @test CL.numphases(r) == 2 && mp_lnf_spread(mp_prl, 300.0, r) <= 1e-8 && mp_balance(r, mp_lz) < 1e-10
    @test r.data.g < r2.data.g - 0.4
    @test_throws r"max_phases = 2 reached" tp_flash2(mp_prl, 50e5, 300.0, mp_lz, MichelsenMultiPhaseTPFlash(max_phases = 2, strict = true))
end

# A single phase of the two-phase start goes through the stability test of step 2 (SRK CH4/H2S, kᵢⱼ 0.08, 190 K,
# 40.52 bar, z = [0.5, 0.5], liquid-liquid, Michelsen & Mollerup 2007, p. 294). With ss_iters = 0, second_order = false and
# K_tol = 0.01 (all three needed) the start returns one liquid, unstable (tm -0.086, G/RT 0.071 above the LL split)
@testset "MichelsenMultiPhaseTPFlash: a single phase of the two-phase start is tested" begin
    p, T, z = 40.52e5, 190.0, [0.5, 0.5]
    kw = (; ss_iters = 0, second_order = false, K_tol = 0.01)
    r0 = tp_flash2(mp_c1h2s, p, T, z, MichelsenTPFlash(; kw...))
    @test any(iszero, r0.fractions) && mp_min_tm(mp_c1h2s, p, T, (compositions = [z, z], volumes = [r0.volumes[1], r0.volumes[1]])) < -0.05
    r = tp_flash2(mp_c1h2s, p, T, z, MichelsenMultiPhaseTPFlash(; kw...))
    rll = tp_flash2(mp_c1h2s, p, T, z, MichelsenMultiPhaseTPFlash())
    @test CL.numphases(r, true) == 2
    @test sort(r.fractions) ≈ sort(rll.fractions) atol = 1e-4
    @test mp_lnf_spread(mp_c1h2s, T, r) <= 0.01 && mp_balance(r, z) < 1e-10
    @test r.data.g ≈ rll.data.g atol = 1e-6
    @test tp_flash2(mp_c1h2s, p, T, z, MichelsenMultiPhaseTPFlash(; strict = true, kw...)).fractions ≈ r.fractions     # resolved: strict does not throw
    # a stable single phase is MichelsenTPFlash's result, bit-identical and in its shape (two entries)
    for (model, pp, TT, zz) in ((mp_pr4, 2e5, 460.0, [0.30, 0.10, 0.20, 0.40]), (mp_pr3, 1e5, 400.0, [0.60, 0.35, 0.05]))
        a = tp_flash2(model, pp, TT, zz, MichelsenMultiPhaseTPFlash(strict = true))
        b = tp_flash2(model, pp, TT, zz, MichelsenTPFlash())
        @test any(iszero, b.fractions) && length(a.fractions) == 2
        @test a.fractions == b.fractions && a.compositions == b.compositions && a.volumes == b.volumes && a.data.g == b.data.g
    end
end

# The stability test of step 2 checks the volume root of every phase, as the verification of MichelsenTPFlash does
# (PR water/hexane, kᵢⱼ = 0.48, 300 K, 1 bar). The split of MichelsenTPFlash before its verification is a metastable
# vapour-liquid split: its hexane-rich phase is on its vapour root, 1.31 RT per mole above its liquid root. With hexane
# exactly absent from the water-rich liquid (the test from it runs on water alone and has no trial phase), only the root
# check shows the instability in the stability test of that split as it is (multiphase_split_tpd); its trial phase is
# the hexane-rich phase on its liquid root. The method's step 2 first gives the absent hexane its amount of equal
# fugacity, and from that start the tpd trial phase (tm about -1.44) is the lower one. The hexane-rich feed
# z = [1e-4, 1 - 1e-4] (one liquid) as a single phase on its vapour root, 1.47 RT per mole above its liquid root: the
# root check of the single phase (the tpd trial phase is marginally lower there). From these starts the method never
# returns a stable result with a phase on a volume root that is not its lowest-Gibbs root. A trial phase of the root
# check as the trial phase of the loop (steps 3-6): it is added to the single phase and the loop returns the single
# liquid; in the split, at the phase cap of the binary, it swaps in and the loop returns the liquid-liquid split
@testset "MichelsenMultiPhaseTPFlash: the stability test checks the volume root of every phase" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, mp_symk(2, [(1,2)=>0.48]))
    p, T = 1e5, 300.0
    root_of(r, k) = CL.VT_identify_phase(wc6, r.volumes[k], T, r.compositions[k])
    on_lowest_root(r) = all(k -> iszero(r.fractions[k]) ||
                            CL.multiphase_root_trial(wc6, p, T, [r.compositions[k]], [r.volumes[k]], [root_of(r, k)]) === nothing, eachindex(r.fractions))
    # a split with a phase on its vapour root
    z = [0.5, 0.5]
    r_split, _, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())     # before the verification
    (x, y), (vx, vy) = r_split.compositions, r_split.volumes
    gyl, vyl = CL.modified_gibbs(wc6, p, T, y, :liquid)
    gyv, _ = CL.modified_gibbs(wc6, p, T, y, :vapour, vy)
    @test r_split.data.vapour_idx == 2 && gyl < gyv - 1
    st = CL.multiphase_split_tpd(wc6, p, T, [[1.0, 0.0], copy(y)], [vx, vy], [:liquid, :vapour])
    @test st !== nothing && isapprox(st.tm, gyl - gyv, rtol = 1e-10) && st.w == y && st.phase == :liquid && isapprox(st.v, vyl, rtol = 1e-10)
    r0 = CL.FlashResult([[1.0, 0.0], copy(y)], copy(r_split.fractions), [vx, vy], CL.FlashData(p, T, r_split.data.g, 2))
    rlle = tp_flash2(wc6, p, T, z, MichelsenTPFlash(equilibrium = :lle))
    for start in (r_split, r0), m in (MichelsenMultiPhaseTPFlash(), MichelsenMultiPhaseTPFlash(strict = true))
        r = CL.michelsen_multiphase_from_start(wc6, p, T, z, start, m)
        @test CL.numphases(r, true) == 2 && r.data.vapour_idx == -1 && on_lowest_root(r)
        @test r.data.g ≈ rlle.data.g rtol = 1e-10
    end
    # a single phase on its vapour root
    zh = [1e-4, 1 - 1e-4]
    vl, vv = volume(wc6, p, T, zh, phase = :liquid), volume(wc6, p, T, zh, phase = :vapour)
    gl, gv = first(CL.modified_gibbs(wc6, p, T, zh, :liquid, vl)), first(CL.modified_gibbs(wc6, p, T, zh, :vapour, vv))
    start = CL.FlashResult([copy(zh), copy(zh)], [0.0, 1.0], [vl, vv], CL.FlashData(p, T, 0.0, 2))
    s = CL.michelsen_multiphase_single_state(wc6, T, zh, start)
    @test s.phases == [:vapour] && s.vols == [vv]
    rt = CL.multiphase_root_trial(wc6, p, T, s.comps, s.vols, s.phases)
    @test rt !== nothing && isapprox(rt.tm, gl - gv, rtol = 1e-10) && rt.tm < -1 && rt.w == zh && rt.phase == :liquid && isapprox(rt.v, vl, rtol = 1e-10)
    st1 = CL.multiphase_split_tpd(wc6, p, T, s.comps, s.vols, s.phases; β = s.β)
    @test st1 !== nothing && st1.tm <= rt.tm                                              # the lowest tm of all trial phases
    rref = tp_flash2(wc6, p, T, zh, MichelsenTPFlash())                                # the single liquid
    for m in (MichelsenMultiPhaseTPFlash(), MichelsenMultiPhaseTPFlash(strict = true))
        r = CL.michelsen_multiphase_from_start(wc6, p, T, zh, start, m)
        i = findfirst(>(0), r.fractions)
        @test CL.numphases(r, true) == 1 && on_lowest_root(r) && root_of(r, i) == :liquid
        @test isapprox(r.volumes[i], vl, rtol = 1e-8) && r.compositions[i] ≈ zh && isapprox(r.data.g, rref.data.g, rtol = 1e-10)
    end
    # the trial phases of the root check as the trial phase of the loop: added to the single phase, swapped in at the cap
    s2 = CL.michelsen_multiphase_state(wc6, T, r_split)
    CL.multiphase_fill_absent!(s2.comps, wc6, p, T, z, s2.β, s2.vols, s2.phases)
    rt2 = CL.multiphase_root_trial(wc6, p, T, s2.comps, s2.vols, s2.phases)
    @test rt2 !== nothing && rt2.tm < -1 && rt2.w == s2.comps[2] && rt2.phase == :liquid
    for m in (MichelsenMultiPhaseTPFlash(), MichelsenMultiPhaseTPFlash(strict = true))
        r = CL.michelsen_multiphase_loop(wc6, p, T, zh, deepcopy(s), rt, m)
        @test CL.numphases(r, true) == 1 && r.data.vapour_idx == -1 && on_lowest_root(r)
        i = findfirst(>(0), r.fractions)
        @test isapprox(r.volumes[i], vl, rtol = 1e-8) && r.compositions[i] ≈ zh && isapprox(r.data.g, rref.data.g, rtol = 1e-10)
        r = CL.michelsen_multiphase_loop(wc6, p, T, z, deepcopy(s2), rt2, m)
        @test CL.numphases(r, true) == 2 && r.data.vapour_idx == -1 && on_lowest_root(r)
        @test r.data.g ≈ rlle.data.g rtol = 1e-10
    end
end

# The start's split can hold a component of the feed as exactly 0 (PR water/hexane, kᵢⱼ 0.48, 300 K, 1 bar: hexane 0.0 in
# the water-rich liquid of the metastable vapour-liquid split, as a start that stops early can return it). Step 2 gives
# it the composition of equal fugacity and finds the hexane-rich liquid (tm about -1.44; the root check of the vapour
# alone gives -1.31): the liquid-liquid split, G/RT -2.51740
@testset "MichelsenMultiPhaseTPFlash: a component that the start holds as exactly 0 stays in the stability test" begin
    wc6 = PR(["water", "hexane"]); CL.set_k!(wc6, mp_symk(2, [(1,2)=>0.48]))
    p, T, z = 1e5, 300.0, [0.5, 0.5]
    r_split, _, _ = CL.tp_flash_michelsen_result(wc6, p, T, z, MichelsenTPFlash())     # the split before the verification
    @test r_split.data.vapour_idx == 2
    r2 = CL.FlashResult([[1.0, 0.0], copy(r_split.compositions[2])], copy(r_split.fractions), copy(r_split.volumes),
                        CL.FlashData(p, T, r_split.data.g, 2))                             # the exact zero
    s = CL.michelsen_multiphase_state(wc6, T, r2)
    CL.multiphase_fill_absent!(s.comps, wc6, p, T, z, s.β, s.vols, s.phases)
    @test s.comps[1][2] > 0
    st = CL.multiphase_split_tpd(wc6, p, T, s.comps, s.vols, s.phases; β = s.β)
    @test st !== nothing && st.tm < -1.4 && st.w[2] > 0.99 && st.phase == :liquid    # the hexane-rich liquid of the test
    rlle = tp_flash2(wc6, p, T, z, MichelsenTPFlash(equilibrium = :lle))
    gred(r) = sum(r.fractions[k] * sum(r.compositions[k] .* log.(r.compositions[k] .* CL.VT_fugacity_coefficient(wc6, r.volumes[k], T, r.compositions[k])))
                  for k in eachindex(r.fractions))
    # the method's step 2 fills before its stability test: its trial phase is the hexane-rich liquid of the tpd (tm
    # about -1.44), not the root-check trial phase of the vapour (tm -1.31) that the unfilled split would give
    @test_logs (:info, r"stability test of the two-phase result: tm = -1\.4") match_mode = :any CL.michelsen_multiphase_from_start(
        wc6, p, T, z, r2, MichelsenMultiPhaseTPFlash(verbose = true))
    for kw in ((; ss_iters = 4), (; ss_iters = 3, K_tol = 1e-4), (; max_phases = 2, ss_iters = 3, nacc = 0, K_tol = 1e-6))
        r = CL.michelsen_multiphase_from_start(wc6, p, T, z, r2, MichelsenMultiPhaseTPFlash(; strict = true, kw...))
        @test CL.numphases(r) == 2 && r.data.vapour_idx == -1
        @test sort(r.fractions) ≈ sort(rlle.fractions) atol = 1e-6
        @test mp_balance(r, z) < 1e-10 && mp_lnf_spread(wc6, T, r) <= max(1e-8, get(kw, :K_tol, 0.0))
        @test gred(r) ≈ -2.51740 atol = 1e-5
    end
    # the fill leaves the start's result alone where it is stable: MichelsenTPFlash's, bit-identical
    a = tp_flash2(mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MichelsenMultiPhaseTPFlash(ss_iters = 4))
    b = tp_flash2(mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MichelsenTPFlash(ss_iters = 4))
    @test a.fractions == b.fractions && a.compositions == b.compositions && a.volumes == b.volumes
end

# Keywords. K_tol must be finite and positive. A tight valid K_tol (below about 1e-13) made the two-phase start fail
# (NaN where the default K_tol gives the three-phase split); the start runs with at least 1e-13
@testset "MichelsenMultiPhaseTPFlash: K_tol validation and a tight K_tol" begin
    for K in (0.0, -1.0, -1e-9, Inf, -Inf, NaN)
        @test_throws ArgumentError MichelsenMultiPhaseTPFlash(K_tol = K)
    end
    @test MichelsenMultiPhaseTPFlash(K_tol = 1e-20).K_tol == 1e-20                   # valid: kept as it is
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    r0 = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash())
    @test CL.numphases(r0) == 3
    for K in (1e-13, 3e-14, 1e-14, 1e-15)
        r = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash(K_tol = K, strict = true))
        @test CL.numphases(r) == 3 && all(isfinite, r.fractions)
        @test mp_lnf_spread(mp_pr4, T, r) <= 1e-8 && mp_balance(r, z) < 1e-10 && mp_min_tm(mp_pr4, p, T, r) >= -1e-8
        @test sort(r.fractions) ≈ sort(r0.fractions) atol = 1e-8
    end
    # a stable two-phase result of the start with a tight K_tol: MichelsenTPFlash's at the floor
    a = tp_flash2(mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MichelsenMultiPhaseTPFlash(K_tol = 1e-15))
    b = tp_flash2(mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MichelsenTPFlash(K_tol = 1e-13))
    @test a.fractions == b.fractions && a.compositions == b.compositions && a.volumes == b.volumes
end

# A one-component model is a result of tp_flash2 before the method is consulted; the scope still applies
@testset "MichelsenMultiPhaseTPFlash: scope check for a one-component model" begin
    act1 = UNIFAC(["water"])
    @test_throws r"use MultiPhaseTPFlash for" tp_flash2(act1, 1e5, 300.0, [1.0], MichelsenMultiPhaseTPFlash())
    @test_throws ArgumentError tp_flash2(act1, 1e5, 300.0, [2.0], MichelsenMultiPhaseTPFlash(strict = true))
    @test_throws r"use MultiPhaseTPFlash for" tp_flash2(CompositeModel(["water"]; fluid = SRK, liquid = RackettLiquid), 1e5, 300.0, [1.0], MichelsenMultiPhaseTPFlash())
    # an electrolyte model is directed to the methods that handle it
    elec = SAFTVREMie(["water", "ethanol"], ["sodium", "chloride"]; assoc_options = AssocOptions(combining = :elliott))
    @test_throws r"use MichelsenTPFlash or RRTPFlash for" tp_flash2(elec, 1e5, 300.0, [0.5, 0.4, 0.05, 0.05], MichelsenMultiPhaseTPFlash())
    r = tp_flash2(SRK(["water"]), 1e5, 300.0, [1.0], MichelsenMultiPhaseTPFlash())     # an equation of state: as before
    @test length(r.fractions) == 1 && r.fractions == [1.0]
    @test length(tp_flash2(act1, 1e5, 300.0, [1.0], MichelsenTPFlash()).fractions) == 1  # other methods are not affected
end

# A state with T <= 0, p <= 0 or non-finite p, T. MichelsenTPFlash returns a non-NaN single phase for T = 0 and p < 0
# (and NaN for p = 0, with an error for strict = true). Here the result is NaN-filled (the phase count of the start, two
# entries) for all of them, and strict = true throws, as for the other failures
@testset "MichelsenMultiPhaseTPFlash: a non-physical state is NaN-filled" begin
    z = [0.30, 0.10, 0.20, 0.40]
    for (p, T) in ((20e5, 0.0), (20e5, -300.0), (-1e5, 300.0), (0.0, 300.0), (NaN, 300.0), (20e5, NaN), (Inf, 300.0), (20e5, Inf))
        r = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash())
        @test length(r.fractions) == 2 && all(isnan, r.fractions) && all(isnan, r.volumes) && isnan(r.data.g)
        @test all(c -> length(c) == 4 && all(isnan, c), r.compositions)
        @test_throws ErrorException tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash(strict = true))
        @test_throws ErrorException tp_flash2(mp_pr4, p, T, [0.0, 0.5, 0.0, 0.5], MichelsenMultiPhaseTPFlash(strict = true))
    end
    @test all(isnan, tp_flash2(mp_pr4, 20e5, -1.0, [1.0, 0.0, 0.0, 0.0], MichelsenMultiPhaseTPFlash()).fractions)  # pure feed
    @test_throws ErrorException tp_flash2(mp_pr4, 20e5, -1.0, [1.0, 0.0, 0.0, 0.0], MichelsenMultiPhaseTPFlash(strict = true))
    @test !any(isnan, tp_flash2(mp_pr4, 20e5, 300.0, z, MichelsenMultiPhaseTPFlash()).fractions)
    # a genuine one-component model: tp_flash2 answers before the method's flash, the state is checked there too
    srk1 = SRK(["water"])
    for (p, T) in ((1e5, 0.0), (1e5, -300.0), (-1e5, 300.0), (0.0, 300.0), (NaN, 300.0), (1e5, NaN), (Inf, 300.0))
        r = tp_flash2(srk1, p, T, [1.0], MichelsenMultiPhaseTPFlash())
        @test length(r.fractions) == 2 && all(isnan, r.fractions) && all(isnan, r.volumes) && isnan(r.data.g)
        @test_throws ErrorException tp_flash2(srk1, p, T, [1.0], MichelsenMultiPhaseTPFlash(strict = true))
    end
    @test tp_flash2(srk1, 1e5, 300.0, [1.0], MichelsenMultiPhaseTPFlash()).fractions == [1.0]
    @test tp_flash2(srk1, 1e5, 0.0, [1.0], MichelsenTPFlash()).fractions == [1.0]       # other methods: unchanged short-circuit
end

# The add-failure fallback, the F = 1 path and the cycle bound of michelsen_multiphase_loop. The loop is
# called from the converged state of the start with a chosen trial phase; its bound on additions and swaps (2nc) is a
# keyword of the internal function only
function mp_loop_from_start(model, p, T, z; maxcycles = 2length(z), st = nothing, kw...)
    r2 = tp_flash2(model, p, T, z, MichelsenTPFlash())
    s = CL.michelsen_multiphase_state(model, T, r2)
    s.β ./= sum(s.β)
    st === nothing && (st = CL.multiphase_split_tpd(model, p, T, s.comps, s.vols, s.phases; β = s.β))
    return CL.michelsen_multiphase_loop(model, p, T, z, s, st, MichelsenMultiPhaseTPFlash(; kw...); maxcycles), r2, s
end

@testset "MichelsenMultiPhaseTPFlash: loop, fallback of a failed addition (PR CO2/H2O/CH4, 320 K, 40 bar)" begin
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    r2 = tp_flash2(mp_pr3, p, T, z, MichelsenTPFlash())
    # a trial phase that duplicates the vapour: the added phase coincides with it, the solve with 3 phases is not an answer
    w = r2.compositions[2] .* (1 .+ [1e-6, -1e-6, 2e-6]); w ./= sum(w)
    st = (tm = -1e-3, w = w, v = r2.volumes[2], phase = :vapour)
    r, _, s = mp_loop_from_start(mp_pr3, p, T, z; st)
    @test CL.numphases(r) == 2
    @test r.fractions ≈ r2.fractions atol = 1e-8
    @test r.compositions ≈ r2.compositions atol = 1e-8
    @test mp_lnf_spread(mp_pr3, T, r) <= 1e-8 && mp_balance(r, z) < 1e-10
    @test_throws r"2-phase result is unstable \(tm = -0.001\): the solve with one more phase did not converge or its new phase vanished" mp_loop_from_start(mp_pr3, p, T, z; st, strict = true)
    @test_logs (:info, r"did not converge, or its new phase vanished") match_mode = :any mp_loop_from_start(mp_pr3, p, T, z; st, verbose = true)
    # a trial phase that the Rachford-Rice takes out
    w2 = [0.95, 0.01, 0.04]
    st2 = (tm = -1e-3, w = w2, v = volume(mp_pr3, p, T, w2; phase = :liquid), phase = :liquid)
    rv, _, _ = mp_loop_from_start(mp_pr3, p, T, z; st = st2)
    @test CL.numphases(rv) == 2 && mp_lnf_spread(mp_pr3, T, rv) <= 1e-8
    @test rv.fractions ≈ r2.fractions atol = 1e-8
    @test_throws ErrorException mp_loop_from_start(mp_pr3, p, T, z; st = st2, strict = true)
end

@testset "MichelsenMultiPhaseTPFlash: loop from a lone feed phase (F = 1)" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    # unstable: the loop adds phases (VLL, as from the two-phase start)
    lone = CL.michelsen_multiphase_lone_phase(mp_pr4, p, T, z, (β = [1.0],))
    @test length(lone.β) == 1 && lone.comps == [z] && lone.phases == [:vapour]
    st = CL.multiphase_split_tpd(mp_pr4, p, T, lone.comps, lone.vols, lone.phases; β = lone.β)
    @test st !== nothing && st.tm < -1 && st.phase == :liquid
    r = CL.michelsen_multiphase_loop(mp_pr4, p, T, z, deepcopy(lone), st, MichelsenMultiPhaseTPFlash(strict = true))
    r3 = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash())
    @test CL.numphases(r) == 3
    @test sort(r.fractions) ≈ sort(r3.fractions) atol = 1e-8
    @test mp_lnf_spread(mp_pr4, T, r) <= 1e-8 && mp_balance(r, z) < 1e-10 && mp_min_tm(mp_pr4, p, T, r) >= -1e-8
    # stable: the one-phase result, one entry
    y = tp_flash2(mp_pr3, 40e5, 320.0, [0.60, 0.35, 0.05], MichelsenTPFlash()).compositions[2]
    lone3 = CL.michelsen_multiphase_lone_phase(mp_pr3, 40e5, 320.0, y, (β = [1.0],))
    @test CL.multiphase_split_tpd(mp_pr3, 40e5, 320.0, lone3.comps, lone3.vols, lone3.phases; β = lone3.β) === nothing
    r1 = CL.michelsen_multiphase_result(mp_pr3, 40e5, 320.0, y, lone3, MichelsenMultiPhaseTPFlash(strict = true))
    @test length(r1.fractions) == 1 && r1.fractions == [1.0] && r1.compositions == [y] && r1.data.vapour_idx == 1 && isfinite(r1.data.g)
    # the one-entry result of a single phase that the loop reduced to the feed, and the two-entry one of the start, count
    # one active phase each
    @test CL.numphases(r1, true) == 1
    rs = tp_flash2(mp_pr4, 2e5, 460.0, z, MichelsenMultiPhaseTPFlash())
    @test length(rs.fractions) == 2 && CL.numphases(rs, true) == 1
end

@testset "MichelsenMultiPhaseTPFlash: loop, the bound on additions and swaps" begin
    # PR CO2/CH4/hexadecane/H2O (issue 664), 255 K, 5 MPa, z = [0.45, 0.20, 0.20, 0.15]: bound 0 returns the start's
    # 2-phase state, bound 1 allows one addition (3 phases); both unstable at the bound (strict throws), default: no
    z4 = [0.45, 0.20, 0.20, 0.15]
    r0, _, _ = mp_loop_from_start(mp_664, 5e6, 255.0, z4; maxcycles = 0)
    r1, _, _ = mp_loop_from_start(mp_664, 5e6, 255.0, z4; maxcycles = 1)
    rd, _, _ = mp_loop_from_start(mp_664, 5e6, 255.0, z4)
    @test CL.numphases(r0) == 2 && CL.numphases(r1) == 3 && CL.numphases(rd) >= 3
    @test r1.data.g < r0.data.g && rd.data.g <= r1.data.g + 1e-10
    for r in (r0, r1)
        @test mp_lnf_spread(mp_664, 255.0, r) <= 1e-8 && mp_balance(r, z4) < 1e-10 && mp_min_tm(mp_664, 5e6, 255.0, r) < -1e-8
    end
    @test_throws r"2-phase result is unstable \(tm = .*\): the add/remove cycle bound was reached" mp_loop_from_start(mp_664, 5e6, 255.0, z4; maxcycles = 0, strict = true)
    @test_throws r"3-phase result is unstable \(tm = .*\): the add/remove cycle bound was reached" mp_loop_from_start(mp_664, 5e6, 255.0, z4; maxcycles = 1, strict = true)
    @test_logs (:info, r"0 additions and swaps \(the bound\)") match_mode = :any mp_loop_from_start(mp_664, 5e6, 255.0, z4; maxcycles = 0, verbose = true)
    # a swap round cut short by the bound: PR CH4/CO2/nC4/H2O, 300 K, 20 bar, max_phases = 2, 2 phases to swap, 1 solve allowed
    z = [0.30, 0.10, 0.20, 0.40]
    rc, _, _ = mp_loop_from_start(mp_pr4, 20e5, 300.0, z; max_phases = 2, maxcycles = 1)
    rf, _, _ = mp_loop_from_start(mp_pr4, 20e5, 300.0, z; max_phases = 2)
    @test CL.numphases(rc) == 2 && CL.numphases(rf) == 2 && mp_min_tm(mp_pr4, 20e5, 300.0, rc) < -1e-8
    @test_throws r"2-phase result is unstable \(tm = .*\): the add/remove cycle bound was reached" mp_loop_from_start(mp_pr4, 20e5, 300.0, z; max_phases = 2, maxcycles = 1, strict = true)
    @test_throws r"max_phases = 2 reached" mp_loop_from_start(mp_pr4, 20e5, 300.0, z; max_phases = 2, strict = true)
end

# the tie margin: a candidate must be lower by more than 1e-9·(1 + |G|)
@testset "MichelsenMultiPhaseTPFlash: tie margin of the swap and best-state comparisons" begin
    lower = CL.michelsen_multiphase_lower
    @test lower(-5.0, -4.0) && !lower(-4.0, -5.0) && !lower(-4.0, -4.0)
    @test !lower(-4.0 - 1e-10, -4.0) && !lower(-4.0 - 4e-9, -4.0) && lower(-4.0 - 6e-9, -4.0)       # margin 1e-9·(1 + 4) = 5e-9
    @test !lower(NaN, -4.0) && !lower(-4.0, NaN)
end

# The stability test of a split tries, besides the starts of tpd2 from the reference phase, pure components and Wilson
# K-values (K, 1/K, K^(1/3), K^(-1/3)) at both roots, on the reference composition and on the composition of every
# other phase. The starts from the reference alone miss a shallow third liquid of the Stateva & Tsvetkov (1994) ternary
# and the butane/CO2-rich liquid of the sCPA quaternary: the vapour-liquid split was returned as a success.
"G/RT = Σₖ βₖ Σᵢ xᵢₖ ln fᵢₖ of a result (with ln p), comparable across methods"
mp_gibbs_rt(model, p, T, r) = sum(r.fractions[k] * sum(r.compositions[k][i] > 0 ? r.compositions[k][i] *
    (log(r.compositions[k][i]) + log(CL.VT_fugacity_coefficient(model, r.volumes[k], T, r.compositions[k])[i]) + log(p)) : 0.0
    for i in eachindex(r.compositions[k])) for k in eachindex(r.fractions)) / sum(r.fractions)
mp_phase_roots(model, T, r) = [CL.VT_identify_phase(model, v, T, x) for (x, v) in zip(r.compositions, r.volumes)]
mp_margin(G) = 1e-9 * (1 + abs(G))

@testset "MichelsenMultiPhaseTPFlash: Stateva & Tsvetkov (1994) SRK CH4/CO2/H2S, 211.615 K, 5.877 MPa: VLL above the start's VL" begin
    p, T, z = 5.877e6, 211.615, [0.5, 0.1, 0.4]
    r2 = tp_flash2(mp_st94, p, T, z, MichelsenTPFlash())
    @test CL.numphases(r2) == 2
    r = mp_michelsen_check(mp_st94, p, T, z, 3; strict = true)
    @test CL.numphases(r) == 3
    @test CL.multiphase_split_tpd(mp_st94, p, T, r.compositions, r.volumes, mp_phase_roots(mp_st94, T, r); β = r.fractions) === nothing
    @test mp_gibbs_rt(mp_st94, p, T, r) < mp_gibbs_rt(mp_st94, p, T, r2) - mp_margin(mp_gibbs_rt(mp_st94, p, T, r2))
end

@testset "MichelsenMultiPhaseTPFlash: sCPA CH4/CO2/nC4/H2O, 256.58 K, 16.09 bar: the butane/CO2-rich liquid of the start's VL" begin
    m = sCPA(["methane", "carbon dioxide", "butane", "water"])
    T, p = 256.57849797293653, 1.6088778933195402e6
    z = [0.3143218262914902, 0.556392396271586, 0.0376824657306423, 0.0916033117062816]
    r2 = tp_flash2(m, p, T, z, MichelsenTPFlash())
    @test CL.numphases(r2) == 2
    r = mp_michelsen_check(m, p, T, z, 3; strict = true)
    @test CL.numphases(r) == 3
    @test mp_gibbs_rt(m, p, T, r2) - mp_gibbs_rt(m, p, T, r) ≈ 2.95e-3 atol = 2e-4
    i = argmax([x[3] for x in r.compositions])                                                   # the butane-rich liquid
    @test r.compositions[i][3] > 0.4 && r.compositions[i][2] + r.compositions[i][3] > 0.9
end

@testset "stability test of a split: the trial set of the starts beyond tpd2's plan" begin
    p, T, z = 5.877e6, 211.615, [0.5, 0.1, 0.4]
    r2 = tp_flash2(mp_st94, p, T, z, MichelsenTPFlash())
    x, y = r2.compositions[1], r2.compositions[2]
    function distinct(trials, x, others)
        for (a, t) in enumerate(trials)
            all(isfinite, t.w) && sum(t.w) ≈ 1 || return false
            any(o -> CL.multiphase_same_start(t.w, o, 1e-5), vcat([x], others)) && return false
            any(s -> s.phase == t.phase && CL.multiphase_same_start(t.w, s.w, 1e-5), trials[1:a-1]) && return false
        end
        return true
    end
    # liquid reference: tpd2 already runs pure components and K, 1/K at both roots: K^(1/3), K^(-1/3) at both roots,
    # then the four forms on the other phase, at both roots
    t = CL.multiphase_extra_trials(mp_st94, p, T, x, [y], true)
    @test [s.group for s in t] == [fill(:K, 4); fill(:phase_K, 8)]
    @test [s.phase for s in t[1:4]] == [:liquid, :vapour, :liquid, :vapour]
    K = CL.tp_flash_K0(mp_st94, p, T, x)
    @test t[1].w ≈ (x .* K .^ (1/3)) ./ sum(x .* K .^ (1/3)) && t[3].w ≈ (x .* K .^ (-1/3)) ./ sum(x .* K .^ (-1/3))
    @test t[5].w ≈ (y .* K) ./ sum(y .* K) && t[5].phase == :liquid && t[6].phase == :vapour
    @test distinct(t, x, [y])
    @test t == CL.multiphase_extra_trials(mp_st94, p, T, x, [y], true)                           # deterministic
    # vapour reference: K, 1/K at the vapour root, which tpd2 does not run from a vapour; no pure components (tpd2 runs
    # them at the liquid root, and they were found never to give a start that the others do not)
    t = CL.multiphase_extra_trials(mp_st94, p, T, y, [x], false)
    K_y = CL.tp_flash_K0(mp_st94, p, T, y)
    groups = [s.group for s in t]
    @test groups == sort(groups, by = g -> findfirst(==(g), [:K, :phase_K]))                      # fixed order of the groups
    @test !any(s -> s.group == :pure, t)                                                          # no pure component at the vapour root
    @test !any(s -> count(!iszero, s.w) == 1, t)                                                  # nor any one-component start
    @test t[1].group == :K && t[1].phase == :vapour && t[1].w ≈ (y .* K_y) ./ sum(y .* K_y)       # K at the vapour root first
    @test 4 <= count(==(:K), groups) <= 6 && count(==(:phase_K), groups) <= 8                    # 1/K at the vapour root of y is x itself
    @test distinct(t, y, [x])
end

@testset "output gate: two coinciding phases fail (PR CO2/H2O/CH4, 320 K, 40 bar)" begin
    # the stable vapour-liquid split, with the liquid split into two identical copies: every other check passes
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    r2 = tp_flash2(mp_pr3, p, T, z, MichelsenTPFlash())
    s2 = CL.michelsen_multiphase_state(mp_pr3, T, r2)
    il = findfirst(==(:liquid), s2.phases)
    s3 = (comps = [s2.comps..., copy(s2.comps[il])], β = [s2.β..., s2.β[il] / 2], vols = [s2.vols..., s2.vols[il]],
          phases = [s2.phases..., :liquid])
    s3.β[il] /= 2
    pair = Regex("phases $il and 3 coincide")
    comps, β, vols, phases = [copy(c) for c in s3.comps], copy(s3.β), copy(s3.vols), copy(s3.phases)
    # the helper: passes by default, fails with distinct = true, as a failure that a polish does not repair
    @test CL.multiphase_convergence(mp_pr3, p, T, z, comps, β, vols, phases)[1] === nothing
    f, lnf_only, _ = CL.multiphase_convergence(mp_pr3, p, T, z, comps, β, vols, phases; distinct = true)
    @test f == "phases $il and 3 coincide" && !lnf_only
    @test CL.multiphase_convergence(mp_pr3, p, T, z, [copy(c) for c in s2.comps], copy(s2.β), copy(s2.vols), copy(s2.phases); distinct = true)[1] === nothing
    # the tolerances of the check (multiphase_coincide at its defaults: 1e-6 on the compositions and on the relative
    # volume): a pair 5e-7 apart in one of them coincides, a pair 2e-6 apart does not
    xa, va = comps[il], vols[il]
    for (dx, dv, same) in ((5e-7, 0.0, true), (2e-6, 0.0, false), (0.0, 5e-7, true), (0.0, 2e-6, false))
        @test CL.multiphase_coincide(xa, xa .+ dx .* [1.0, -1.0, 0.0], va, va * (1 + dv)) == same
    end
    # MichelsenMultiPhaseTPFlash's result function
    r = CL.michelsen_multiphase_result(mp_pr3, p, T, z, s3, MichelsenMultiPhaseTPFlash())
    @test CL.numphases(r) == 3 && all(isnan, r.fractions) && all(isnan, r.volumes) && isnan(r.data.g)
    @test_throws pair CL.michelsen_multiphase_result(mp_pr3, p, T, z, s3, MichelsenMultiPhaseTPFlash(strict = true))
    @test_logs (:info, pair) match_mode = :any CL.michelsen_multiphase_result(mp_pr3, p, T, z, s3, MichelsenMultiPhaseTPFlash(verbose = true))
    @test !any(isnan, CL.michelsen_multiphase_result(mp_pr3, p, T, z, s2, MichelsenMultiPhaseTPFlash(strict = true)).fractions)
    # MultiPhaseTPFlash's
    ivap = findfirst(==(:vapour), s2.phases)
    res = CL.FlashResult([copy(c) for c in s3.comps], copy(s3.β), copy(s3.vols), CL.FlashData(p, T, 0.0, ivap))
    rg = CL.multiphase_gated_result(mp_pr3, p, T, z, res, MultiPhaseTPFlash())
    @test CL.numphases(rg) == 3 && all(isnan, rg.fractions) && all(isnan, rg.volumes) && isnan(rg.data.g)
    @test_throws pair CL.multiphase_gated_result(mp_pr3, p, T, z, res, MultiPhaseTPFlash(strict = true))
end

@testset "MichelsenMultiPhaseTPFlash: the loop does not return a state worse than the best one found (PR CH4/CO2/C4/H2O, 300 K, 20 bar)" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    r3 = tp_flash2(mp_pr4, p, T, z, MichelsenMultiPhaseTPFlash(strict = true))
    @test CL.numphases(r3) == 3
    s3 = CL.michelsen_multiphase_state(mp_pr4, T, r3)
    s2 = CL.michelsen_multiphase_state(mp_pr4, T, tp_flash2(mp_pr4, p, T, z, MichelsenTPFlash()))
    @test length(s3.β) == 3 && length(s2.β) == 2
    s3.β ./= sum(s3.β); s2.β ./= sum(s2.β)
    G3, G2 = CL.michelsen_multiphase_state_gibbs(mp_pr4, p, T, s3), CL.michelsen_multiphase_state_gibbs(mp_pr4, p, T, s2)
    @test CL.michelsen_multiphase_lower(G3, G2)
    reason = "a converged state with lower Gibbs energy was found earlier"
    unstable = (-1e-3, "the solve with one more phase did not converge or its new phase vanished")
    ret(state, G, best, m, u) = CL.michelsen_multiphase_return(mp_pr4, p, T, z, state, G, best, m, u)
    # (i) the best state has the lower Gibbs energy: it is returned, flagged unstable with its own tm and the reason
    best = (state = s3, G = G3, tm = -0.05)
    r = ret(s2, G2, best, MichelsenMultiPhaseTPFlash(), unstable)
    @test CL.numphases(r) == 3
    @test r.fractions ≈ r3.fractions atol = 1e-8
    @test r.compositions ≈ r3.compositions atol = 1e-8
    @test_throws "(tm = -0.05): $reason" ret(s2, G2, best, MichelsenMultiPhaseTPFlash(strict = true), unstable)
    @test_throws "(tm = -0.05): $reason" ret(s2, G2, best, MichelsenMultiPhaseTPFlash(strict = true), nothing)    # a stable verdict too
    @test_logs (:info, r"converged state with lower Gibbs energy was found earlier") match_mode = :any ret(s2, G2, best, MichelsenMultiPhaseTPFlash(verbose = true), nothing)
    # (ii) not lower within the tie margin (or higher): the result is that of the state, with its own flag
    tie = G2 - 0.5e-9 * (1 + abs(G2))
    for bestG in (tie, G2, G2 + 1.0)
        b = (state = s3, G = bestG, tm = -0.05)
        r2 = ret(s2, G2, b, MichelsenMultiPhaseTPFlash(), unstable)
        @test CL.numphases(r2) == 2
        @test r2.fractions == CL.michelsen_multiphase_result(mp_pr4, p, T, z, s2, MichelsenMultiPhaseTPFlash(); unstable).fractions
        @test_throws "(tm = -0.001): the solve with one more phase" ret(s2, G2, b, MichelsenMultiPhaseTPFlash(strict = true), unstable)
        @test ret(s2, G2, b, MichelsenMultiPhaseTPFlash(strict = true), nothing).compositions == CL.michelsen_multiphase_result(mp_pr4, p, T, z, s2, MichelsenMultiPhaseTPFlash(strict = true)).compositions
    end
end

@testset "output gate: a phase with a zero fraction is not a coinciding phase (PR CO2/H2O/CH4, 320 K, 40 bar)" begin
    # a single phase with an incipient copy of itself (β = 0), as MultiPhaseTPFlash returns a one-phase result
    p, T = 40e5, 320.0
    r2 = tp_flash2(mp_pr3, p, T, [0.60, 0.35, 0.05], MichelsenTPFlash())
    s2 = CL.michelsen_multiphase_state(mp_pr3, T, r2)
    il = findfirst(==(:liquid), s2.phases)
    x, v = s2.comps[il], s2.vols[il]
    comps, β, vols, phases = [copy(x), copy(x)], [1.0, 0.0], [v, v], [:liquid, :liquid]
    @test CL.multiphase_convergence(mp_pr3, p, T, x, comps, β, vols, phases; distinct = true)[1] === nothing
    res = CL.FlashResult([copy(x), copy(x)], [1.0, 0.0], [v, v], CL.FlashData(p, T, 0.0, -1))
    rg = CL.multiphase_gated_result(mp_pr3, p, T, x, res, MultiPhaseTPFlash(strict = true))
    @test !any(isnan, rg.fractions) && rg.fractions == [1.0, 0.0]
    # with an amount in both, the same pair fails
    β2 = [0.5, 0.5]
    @test CL.multiphase_convergence(mp_pr3, p, T, x, comps, β2, vols, phases; distinct = true)[1] == "phases 1 and 2 coincide"
end
