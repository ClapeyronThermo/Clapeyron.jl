#general initial point

function x0_lle_init(model::EoSModel, p, T, z, z0 = nothing)
    nc = length(model)
    if z0 === nothing
        z_test = initial_candidate_fractions(z)
    else
        z_test = near_candidate_fractions(z0, 0.25)
    end
    ntest = length(z_test)
    γz = zeros(ntest, nc)
    for i in 1:ntest
        γz[i, :] = activity_coefficient(model, p, T, z_test[i]) .* z_test[i]
    end
    γz0 = activity_coefficient(model, p, T, z) .* z
    err = ones(ntest)*Inf
    for i in 1:ntest
        dnorm1 = dnorm(γz0, @view(γz[i, :]))
        dnorm2 = dnorm(z_test[i], z)
        #divided by norm to penalize points too close of the initial point
        err[i] = dnorm1/dnorm2
    end
    (_, idx) = findmin(err)
    return z_test[idx]
end

## LLE pressure solver

function x0_LLE_pressure(model::EoSModel, T, x, p0 = nothing)
    pure = split_pure_model(model)
    sat = saturation_pressure.(pure, T)
    vi = getindex.(sat, 2)
    vlx = dot(vi, x)
    if p0 === nothing
        p0x = pressure(model, vlx, T, x)
    else
        p0x = p0
    end
    w = x0_lle_init(model, p0x, T, x)
    w2 = x0_lle_init(model, p0x, T, x, w)
    vlw = dot(vi, w2)
    prepend!(w2, log10.((vlx, vlw)))
    return w2[1:(end - 1)]
end

"""
    LLE_pressure(model::EoSModel, T, x; v0 = x0_LLE_pressure(model,T,x))

Calculates the Liquid-Liquid equilibrium pressure and properties at a given temperature `T`.

Returns a tuple, containing:

  - LLE Pressure `[Pa]`
  - Liquid molar volume of composition `x₁ = x` at LLE Point `[m³·mol⁻¹]`
  - Liquid molar volume of composition `x₂` at LLE Point  `[m³·mol⁻¹]`
  - Liquid composition `x₂`
"""
function LLE_pressure(model::EoSModel, T, x; v0 = nothing, verbose::Bool = false)
    model_r, idx_r = index_reduction(model, x)
    if length(model_r)==1
        error("There is no LLE for a pure component")
    end
    x_r = x[idx_r]
    if v0 === nothing
        v0 = x0_LLE_pressure(model_r, T, x_r)
    end
    nc = length(model_r)
    vl = exp10(v0[1])
    vll = exp10(v0[2])
    w0 = collect(FractionVector(@view(v0[3:end])))
    w0 ./= sum(w0)
    w0 ./= vll
    is_temp = Val{false}()
    cache = ∂lnϕ_cache(model_r, NaN, T, x_r, is_temp)
    in_equilibria = fill(true, nc)
    p, _, vz_res, vw_res, w = bubbledew_rhovec(model_r, T, x_r, sum(x_r)/vl, w0, NaN, cache, in_equilibria, ChemPotBubblePressure(verbose = verbose), is_temp)
    return p, vz_res, vw_res, index_expansion(w, idx_r)
end

"""
    LLE_temperature(model::EoSModel, p, x; T0 = x0_LLE_temperature(model,p,x))

Calculates the Liquid-Liquid equilibrium temperature and properties at a given pressure `p`.

Returns a tuple, containing:

  - LLE Pressure `[Pa]`
  - Liquid molar volume of composition `x₁ = x` at LLE Point `[m³·mol⁻¹]`
  - Liquid molar volume of composition `x₂` at LLE Point  `[m³·mol⁻¹]`
  - Liquid composition `x₂`
"""
function LLE_temperature(model::EoSModel, p, x; v0 = nothing, verbose = false)
    model_r, idx_r = index_reduction(model, x)
    if length(model_r)==1
        error("There is no LLE for a pure component")
    end
    x_r = x[idx_r]
    if v0 === nothing
        v0 = x0_LLE_temperature(model_r, p, x_r)
    end
    nc = length(model_r)
    T0 = v0[1]
    vl = exp10(v0[2])
    vll = exp10(v0[3])

    w0 = collect(FractionVector(@view(v0[4:end])))
    w0 ./= sum(w0)
    w0 ./= vll
    is_temp = Val{true}()
    cache = ∂lnϕ_cache(model_r, p, T0, x_r, is_temp)
    in_equilibria = fill(true, nc)
    _, T, vz_res, vw_res, w = bubbledew_rhovec(model_r, p, x_r, sum(x_r)/vl, w0, T0, cache, in_equilibria, ChemPotBubbleTemperature(verbose = verbose), is_temp)
    return T, vz_res, vw_res, index_expansion(w, idx_r)
end

function x0_LLE_temperature(model::EoSModel, p, x)
    #xx = Fractions.neg(x)
    pure = split_pure_model(model)
    sat = saturation_temperature.(pure, p)
    T0 = 0.92*minimum(getindex.(sat, 1)) #TODO: LLE points cannot be determined by pure data alone
    v0 = x0_LLE_pressure(model, T0, x, p)
    prepend!(v0, T0)
    return v0
end

#=
function presents_LLE(model,p,T)
    pure = split_model(model)
    g_pure = gibbs_energy.(pure,p,T)

    function mixing_gibbs(x1)
        z = FractionVector(x1)
        log∑z = log(sum(z))
        g_mix = gibbs_energy(model,p,T,z)
        for i in 1:length(z)
            g_mix -= z[i]*(g_pure[i] + R̄*T*(log(z[i]) - log∑z))
        end
        return g_mix
    end

    f0(x1) = ForwardDiff.derivative(mixing_gibbs,x1)
    prob = Roots.ZeroProblem(f0,(0.9))
    res = Roots.solve(prob)
    return (res,mixing_gibbs(res))
end=#
