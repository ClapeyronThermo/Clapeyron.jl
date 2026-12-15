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
