@testset verbose = true "Gibbs energy minimization with Newton's method" begin
    symk(n, pairs) = (k = zeros(n, n); for ((i, j), v) in pairs
        k[i, j] = v
        k[j, i] = v
    end; k)
    k4(k34) = symk(4, [(1, 2) => 0.10, (1, 3) => 0.022, (1, 4) => 0.50, (2, 3) => 0.12, (2, 4) => 0.19, (3, 4) => k34])
    pr4 = PR(["methane", "carbon dioxide", "butane", "water"])
    Clapeyron.set_k!(pr4, k4(0.48))
    p, T, z = 20e5, 300.0, [0.30, 0.10, 0.20, 0.40]
    #a perturbed three-phase split of pr4 at p, T, z: aqueous liquid, butane-rich liquid, vapour
    start() = ([[5.984814e-08, 1.859142e-05, 5.022723e-15, 0.9999813], [0.07312958, 0.05265158, 0.8737106, 0.0005082189],
        [0.6333416, 0.2022049, 0.1627705, 0.001682981]], [0.40, 0.13, 0.47],
        [2.141199e-05, 9.299836e-05, 1.123920e-03], [:liquid, :liquid, :vapour])

    @testset "ln f̂ and its derivatives in the mole numbers are those of G" begin
        #G = Σₖ Σᵢ nᵢₖ ln f̂ᵢₖ: ∂G/∂nᵢₖ = ln f̂ᵢₖ, and J[:,j,k] = ∂ln f̂ₖ/∂nⱼₖ, against central differences. An equation of
        #state with three phases, and an activity model (PT-based) with two liquids and a vapour
        wrap = Clapeyron.__tpflash_cache_model(UNIFAC(["water", "ethanol", "hexane"]), 1e5, 330.0, [0.4, 0.2, 0.4], :unknown)
        cases = [(pr4, p, T, [[0.02, 0.01, 0.01, 0.96], [0.10, 0.06, 0.80, 0.04], [0.60, 0.20, 0.17, 0.03]], [:liquid, :liquid, :vapour]),
            (wrap, 1e5, 330.0, [[0.90, 0.08, 0.02], [0.05, 0.15, 0.80], [0.30, 0.30, 0.40]], [:liquid, :liquid, :vapour])]
        for (model, p, T, X, phases) in cases
            nc = length(X[1])
            n = reduce(hcat, [0.35, 0.2, 0.45] .* X)
            vols = [volume(model, p, T, X[k]; phase = phases[k]) for k in 1:3]
            cache = Clapeyron.∂lnϕ_cache(model, p, T, X[1], Val{false}())
            function gibbs(n, J = nothing)
                lf = similar(n)
                return Clapeyron.multiphase_gibbs!(lf, J, similar(vols), zeros(nc), model, p, T, n, vols, phases, cache), lf
            end
            J = zeros(nc, nc, 3)
            G, lnf = gibbs(n, J)
            @test G ≈ gibbs(n)[1] rtol = 1e-10
            for k in 1:3, j in 1:nc
                h = 1e-4*n[j, k]
                np, nm = copy(n), copy(n)
                np[j, k] += h
                nm[j, k] -= h
                (Gp, lnfp), (Gm, lnfm) = gibbs(np), gibbs(nm)
                @test (Gp - Gm)/2h ≈ lnf[j, k] rtol = 1e-6 atol = 1e-7
                @test (lnfp[:, k] .- lnfm[:, k]) ./ 2h ≈ J[:, j, k] rtol = 1e-5 atol = 1e-6
            end
        end
    end

    @testset "three phases, butane trace in the aqueous phase" begin
        comps, β, vols, phases = start()
        out = Clapeyron.multiphase_newton!(pr4, p, T, z, comps, β, vols, phases; g_abstol = 1e-10)
        @test out.converged && out.lnf_err <= 1e-10
        @test β ≈ [0.39916513, 0.14375586, 0.45707901] atol = 1e-6 #MultiPhaseTPFlash
        @test comps[1][3] < 1e-12
        @test maximum(abs.(sum(β .* comps) .- z)) < 1e-12
    end

    @testset "a trace component in the feed" begin
        #carbon dioxide reduced to about 1e-15 of the feed: without the scale of the Newton system, its rows of the
        #Hessian fall below the pivot tolerance of the modified Cholesky factorization
        comps0, β0, vols, phases = start()
        n = reduce(hcat, β0 .* comps0)
        n[2, :] .*= 1e-14
        n ./= sum(n)
        β = vec(sum(n, dims = 1))
        zt = vec(sum(n, dims = 2))
        comps = [n[:, k] ./ β[k] for k in 1:3]
        out = Clapeyron.multiphase_newton!(pr4, p, T, zt, comps, β, vols, phases; g_abstol = 1e-10)
        @test out.converged && out.lnf_err <= 1e-10
        @test maximum(abs.(sum(β .* comps) .- zt) ./ zt) < 1e-12
    end

    @testset "a deeper trace in a phase" begin
        #with a larger k(butane, water), butane in the aqueous phase ends at about 1e-16 (k = 0.60) and 2e-19 (k = 1.0).
        #Its ideal-solution curvature raises the pivot tolerance of the factorization unless the scale is capped
        for k34 in (0.60, 1.0)
            model = PR(["methane", "carbon dioxide", "butane", "water"])
            Clapeyron.set_k!(model, k4(k34))
            comps, β, vols, phases = start()
            out = Clapeyron.multiphase_newton!(model, p, T, z, comps, β, vols, phases; g_abstol = 1e-10)
            @test out.converged && out.lnf_err <= 1e-10
            @test comps[1][3] < 1e-15
        end
    end

    @testset "invalid start and maxiter" begin
        #a component absent from a phase: not converged, NaN, the inputs unchanged
        comps, β, vols, phases = start()
        comps[2][1] = 0.0
        c0, β0, v0 = deepcopy(comps), copy(β), copy(vols)
        out = Clapeyron.multiphase_newton!(pr4, p, T, z, comps, β, vols, phases)
        @test !out.converged && isnan(out.lnf_err) && out.iters == 0
        @test isequal(comps, c0) && isequal(β, β0) && isequal(vols, v0)
        #maxiter reached: the inputs hold the last iterate, with lnf_err of that iterate
        comps, β, vols, phases = start()
        out = Clapeyron.multiphase_newton!(pr4, p, T, z, comps, β, vols, phases; maxiter = 1)
        @test !out.converged && out.iters == 1
        @test maximum(abs.(sum(β .* comps) .- z)) < 1e-12 && β != start()[2]
        out0 = Clapeyron.multiphase_newton!(pr4, p, T, z, comps, β, vols, phases; maxiter = 0)
        @test !out0.converged
        @test out0.lnf_err ≈ out.lnf_err rtol = 1e-8
    end

    @testset "MichelsenTPFlash, second_order = true" begin
        #PR butane/water: without successive substitution, the Newton stage starts from the Rachford-Rice split of the
        #Wilson K-values (stability = false: by default the stability test decides this state, and the split starts from
        #its stationary point) and converges to the split of the default method
        model = PR(["butane", "water"])
        Clapeyron.set_k!(model, symk(2, [(1, 2) => 0.48]))
        local p, T, z = 1e5, 300.0, [0.5, 0.5]
        ref = Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash())
        r = Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash(second_order = true, ss_iters = 0, stability = false))
        (x, y), (vx, vy) = r.compositions, r.volumes
        lnfx = log.(x .* fugacity_coefficient(model, p, T, x; phase = :liquid, vol0 = vx))
        lnfy = log.(y .* fugacity_coefficient(model, p, T, y; phase = :vapour, vol0 = vy))
        @test Clapeyron.numphases(r) == 2 && maximum(abs.(lnfx .- lnfy)) < sqrt(eps()) #K_tol
        @test r.data.g ≈ ref.data.g rtol = 1e-10
        @test r.fractions ≈ ref.fractions rtol = 1e-7
        #the stage converges to K_tol, not to a fixed tolerance: about 3e-12, the rounding level of this state
        r = Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash(second_order = true, ss_iters = 0, stability = false, K_tol = 1e-12))
        (x, y), (vx, vy) = r.compositions, r.volumes
        lnfx = log.(x .* fugacity_coefficient(model, p, T, x; phase = :liquid, vol0 = vx))
        lnfy = log.(y .* fugacity_coefficient(model, p, T, y; phase = :vapour, vol0 = vy))
        @test Clapeyron.numphases(r) == 2 && maximum(abs.(lnfx .- lnfy)) < 1e-11

        #an activity model (UNIFAC methanol/hexane, two liquids): successive substitution stops unconverged after
        #ss_iters iterations, and the Newton stage converges to the split of the default method
        model = UNIFAC(["methanol", "hexane"])
        p, T, z = 1e5, 290.0, [0.5, 0.5]
        ref = Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash())
        r = Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash(second_order = true))
        x, y = r.compositions
        lnax = log.(x .* activity_coefficient(model, p, T, x))
        lnay = log.(y .* activity_coefficient(model, p, T, y))
        @test Clapeyron.numphases(r) == 2 && maximum(abs.(lnax .- lnay)) < sqrt(eps()) #K_tol
        @test r.data.g ≈ ref.data.g rtol = 1e-9
        @test r.fractions ≈ ref.fractions rtol = 1e-7
    end
end
