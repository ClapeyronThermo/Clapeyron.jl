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
    opt2 = CL.MultiPhaseTPFlash{Nothing}(nothing, nothing, 1e-14, 12, 2, true, false, typemax(Int), 20, false)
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
