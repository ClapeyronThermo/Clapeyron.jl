using Clapeyron, Test
using Clapeyron: tp_flash2
const CL = Clapeyron
gn_symk(n, pairs) = (k = zeros(n, n); for ((i, j), v) in pairs; k[i, j] = v; k[j, i] = v; end; k)
const gn_pr4 = PR(["methane", "carbon dioxide", "butane", "water"])
CL.set_k!(gn_pr4, gn_symk(4, [(1,2)=>0.10, (1,3)=>0.022, (1,4)=>0.50, (2,3)=>0.12, (2,4)=>0.19, (3,4)=>0.48]))
const gn_pr3 = PR(["carbon dioxide", "water", "methane"])
CL.set_k!(gn_pr3, gn_symk(3, [(1,2)=>0.19, (1,3)=>0.10, (2,3)=>0.50]))

@testset "F-phase Gibbs energy: gradient and Hessian against finite differences" begin
    p, T = 20e5, 300.0
    X = [[0.02, 0.01, 0.01, 0.96], [0.10, 0.06, 0.80, 0.04], [0.60, 0.20, 0.17, 0.03]]; β = [0.35, 0.2, 0.45]
    z = sum(β .* X); phases = [:liquid, :liquid, :vapour]
    vols = [volume(gn_pr4, p, T, X[k]; phase = phases[k]) for k in 1:3]
    n = reduce(hcat, β .* X); M = CL.multiphase_dependent_phase(n)
    G, g, H, _, _ = CL.multiphase_gibbs_gh(gn_pr4, p, T, z, n, vols, phases, M)
    h = 1e-6
    for (a, (i, k)) in enumerate(CL.multiphase_variables(M, 3))
        np, nm = copy(n), copy(n)
        np[i, k] += h * z[i]; np[i, M[i]] -= h * z[i]; nm[i, k] -= h * z[i]; nm[i, M[i]] += h * z[i]
        Gp, gp = CL.multiphase_gibbs_gh(gn_pr4, p, T, z, np, vols, phases, M)[1:2]
        Gm, gm = CL.multiphase_gibbs_gh(gn_pr4, p, T, z, nm, vols, phases, M)[1:2]
        @test (Gp - Gm) / 2h ≈ g[a] rtol = 1e-6 atol = 1e-9
        @test (gp .- gm) ./ 2h ≈ H[:, a] rtol = 1e-5 atol = 1e-8
    end
end

@testset "F-phase Newton: PR CH4/CO2/nC4/H2O three phases, butane trace in water" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    ref = [0.39916513, 0.14375586, 0.45707901]                  # verified VLL (MultiPhaseTPFlash, full_tpd = true)
    comps = [[5.984814e-08, 1.859142e-05, 5.022723e-15, 0.9999813], [0.07312958, 0.05265158, 0.8737106, 0.0005082189],
             [0.6333416, 0.2022049, 0.1627705, 0.001682981]]
    β = [0.40, 0.13, 0.47]                                       # perturbed start
    vols = [2.141199e-05, 9.299836e-05, 1.123920e-03]; phases = [:liquid, :liquid, :vapour]
    out = CL.multiphase_newton!(gn_pr4, p, T, z, comps, β, vols, phases)
    @test out.converged
    @test out.lnf_err <= 1e-10
    @test β ≈ ref atol = 1e-6
    @test comps[1][3] < 1e-12                                     # butane stays a trace in the aqueous phase
    @test maximum(abs.(sum(β .* comps) .- z)) < 1e-12
    c2, β2, v2, ph2 = deepcopy(comps), [0.40, 0.13, 0.47], copy(vols), copy(phases)
    out2 = CL.multiphase_newton!(gn_pr4, p, T, z, c2, β2, v2, ph2; second_order = false, maxiter = 300)
    @test out2.lnf_err <= 1e-8
    @test β2 ≈ ref atol = 1e-6
end

@testset "F-phase Newton: a superfluous phase is merged (Michelsen 1982b, p. 30)" begin
    p, T, z = 40e5, 320.0, [0.60, 0.35, 0.05]
    r = tp_flash2(gn_pr3, p, T, z, MichelsenTPFlash())          # stable vapour-liquid split
    xl, yv = r.compositions
    x2 = xl .* (1 .+ [1e-3, -1e-3, 2e-3]); x2 ./= sum(x2)
    comps = [copy(xl), x2, copy(yv)]; β = [0.2, 0.15, 0.65]
    vols = [r.volumes[1], r.volumes[1], r.volumes[2]]; phases = [:liquid, :liquid, :vapour]
    out = CL.multiphase_newton!(gn_pr3, p, T, z, comps, β, vols, phases; merge = true)
    @test out.converged && length(β) == 2
    @test sort(β) ≈ sort(r.fractions) atol = 1e-7
end

@testset "F-phase Newton: a trace component in the feed (scaled Newton system)" begin
    # the start of the three-phase test above with carbon dioxide reduced to about 1e-15 of the feed. Without the scale
    # sqrt(zᵢ) on the mole numbers, its rows of the Hessian are of the order of zᵢ, the modified Cholesky factorization
    # replaces their pivots, and its fugacities stay apart (max|Δln f| ≈ 0.38)
    p, T = 20e5, 300.0
    comps0 = [[5.984814e-08, 1.859142e-05, 5.022723e-15, 0.9999813], [0.07312958, 0.05265158, 0.8737106, 0.0005082189],
              [0.6333416, 0.2022049, 0.1627705, 0.001682981]]
    function trace_start()
        n = reduce(hcat, [0.40, 0.13, 0.47] .* comps0)
        n[2, :] .*= 1e-14; n ./= sum(n)
        β = vec(sum(n, dims = 1))
        return vec(sum(n, dims = 2)), [n[:, k] ./ β[k] for k in 1:3], β, [2.141199e-05, 9.299836e-05, 1.123920e-03], [:liquid, :liquid, :vapour]
    end
    z, comps, β, vols, phases = trace_start()
    out = CL.multiphase_newton!(gn_pr4, p, T, z, comps, β, vols, phases)
    @test out.converged && out.lnf_err <= 1e-10
    @test maximum(abs.(sum(β .* comps) .- z) ./ z) < 1e-12
    z, comps, β, vols, phases = trace_start()
    out2 = CL.multiphase_newton!(gn_pr4, p, T, z, comps, β, vols, phases; second_order = false, maxiter = 300)
    @test out2.lnf_err <= 1e-8
end

@testset "F-phase Newton: a deeper trace in a phase (capped scale of the Newton system)" begin
    # the start of the three-phase test above with k(butane, water) raised: butane in the aqueous phase ends at about
    # 1e-16 (k = 0.60) and 2e-19 (k = 1.0). Its ideal-solution curvature, about zᵢ/nᵢₖ, then sets the pivot tolerance of
    # the modified Cholesky factorization above the pivots of the major components unless the scale is capped
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    for k34 in (0.60, 1.0)
        m = PR(["methane", "carbon dioxide", "butane", "water"])
        CL.set_k!(m, gn_symk(4, [(1,2)=>0.10, (1,3)=>0.022, (1,4)=>0.50, (2,3)=>0.12, (2,4)=>0.19, (3,4)=>k34]))
        comps = [[5.984814e-08, 1.859142e-05, 5.022723e-15, 0.9999813], [0.07312958, 0.05265158, 0.8737106, 0.0005082189],
                 [0.6333416, 0.2022049, 0.1627705, 0.001682981]]
        β = [0.40, 0.13, 0.47]; vols = [2.141199e-05, 9.299836e-05, 1.123920e-03]; phases = [:liquid, :liquid, :vapour]
        out = CL.multiphase_newton!(m, p, T, z, comps, β, vols, phases)
        @test out.converged && out.lnf_err <= 1e-10
        @test comps[1][3] < 1e-15
    end
end

@testset "F-phase Newton: failure contract, coincident phases" begin
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    newton_start() = ([[5.984814e-08, 1.859142e-05, 5.022723e-15, 0.9999813], [0.07312958, 0.05265158, 0.8737106, 0.0005082189],
                   [0.6333416, 0.2022049, 0.1627705, 0.001682981]], [0.40, 0.13, 0.47], [2.141199e-05, 9.299836e-05, 1.123920e-03],
                  [:liquid, :liquid, :vapour])
    # an invalid start (a component absent from a phase): (false, NaN, 0), the inputs untouched
    comps, β, vols, phases = newton_start(); comps[2][1] = 0.0
    c0, β0, v0, ph0 = deepcopy(comps), copy(β), copy(vols), copy(phases)
    out = CL.multiphase_newton!(gn_pr4, p, T, z, comps, β, vols, phases)
    @test !out.converged && isnan(out.lnf_err) && out.iters == 0
    @test isequal(comps, c0) && isequal(β, β0) && isequal(vols, v0) && isequal(phases, ph0)
    # maxiter: not converged, the inputs hold the last accepted iterate, whose max|Δln f| is the one returned
    comps, β, vols, phases = newton_start()
    out = CL.multiphase_newton!(gn_pr4, p, T, z, comps, β, vols, phases; maxiter = 1)
    @test !out.converged && out.iters == 1 && out.lnf_err > 1e-10
    @test maximum(abs.(sum(β .* comps) .- z)) < 1e-12 && β != [0.40, 0.13, 0.47]
    β1 = copy(β)
    out0 = CL.multiphase_newton!(gn_pr4, p, T, z, comps, β, vols, phases; maxiter = 0)
    @test !out0.converged && out0.iters == 0
    @test out0.lnf_err ≈ out.lnf_err rtol = 1e-8
    @test β ≈ β1 rtol = 1e-14
    # an exact duplicate of a phase: combining it leaves G unchanged, so only the coincidence test merges it. The
    # fractions match the split, so the material balance closure at the start keeps the two copies identical
    pp, TT, zz = 40e5, 320.0, [0.60, 0.35, 0.05]
    r = tp_flash2(gn_pr3, pp, TT, zz, MichelsenTPFlash())
    xl, yv = r.compositions
    comps = [copy(xl), copy(xl), copy(yv)]; β = [0.2, r.fractions[1] - 0.2, r.fractions[2]]
    vols = [r.volumes[1], r.volumes[1], r.volumes[2]]; phases = [:liquid, :liquid, :vapour]
    n = reduce(hcat, β .* comps); CL.multiphase_close_balance!(n, zz, CL.multiphase_dependent_phase(n))
    @test CL.multiphase_coincide(n[:, 1] ./ sum(n[:, 1]), n[:, 2] ./ sum(n[:, 2]), vols[1], vols[2])
    G, _, _, lnf, vn = CL.multiphase_gibbs_gh(gn_pr3, pp, TT, zz, n, vols, phases, CL.multiphase_dependent_phase(n))
    @test CL.multiphase_merge_candidate(gn_pr3, pp, TT, n, vn, lnf, G, phases, zeros(3), similar(lnf), nothing) == (2, 1)
    out = CL.multiphase_newton!(gn_pr3, pp, TT, zz, comps, β, vols, phases; merge = true)
    @test out.converged && length(β) == 2 && phases == [:liquid, :vapour]
    @test β ≈ r.fractions atol = 1e-7
end
