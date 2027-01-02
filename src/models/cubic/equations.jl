abstract type AlphaModel <:EoSModel end
abstract type TranslationModel <:EoSModel end

Base.eltype(model::CubicModel) = Base.promote_eltype(model.alpha,model.translation,model.mixing,model.params)

struct ABCubicParam <: EoSParam
    a::PairParam{Float64}
    b::PairParam{Float64}
    Tc::SingleParam{Float64}
    Pc::SingleParam{Float64}
    Mw::SingleParam{Float64}
end

struct ABCCubicParam <: EoSParam
    a::PairParam{Float64}
    b::PairParam{Float64}
    c::PairParam{Float64}
    Tc::SingleParam{Float64}
    Pc::SingleParam{Float64}
    Vc::SingleParam{Float64}
    Mw::SingleParam{Float64}
end

struct SimpleAlphaParam <: EoSParam
    acentricfactor::SingleParam{Float64}
end

const ONLY_VC = vcat(IGNORE_HEADERS,["Tc","Pc", "w"])
const ONLY_ACENTRICFACTOR = vcat(IGNORE_HEADERS,["Tc", "Pc", "Vc"])
"""
    ab_premixing(model,mixing,kij = nothing,lij = nothing)

Given a model::CubicModel, that has `a::PairParam`, `b::PairParam`, a mixing::MixingRule and `kij`,`lij` matrices, `ab_premixing` will perform an inplace calculation
to obtain the values of `a` and `b`, containing values aᵢⱼ and bᵢⱼ. By default, it performs the Van der Waals One-Fluid mixing rule. That is:
```
aᵢⱼ = sqrt(aᵢ*aⱼ)*(1-kᵢⱼ)
bᵢⱼ = (bᵢ + bⱼ)/2
```
"""
function ab_premixing end

"""
    ab_diagvalues!(a,b,Ωa,Ωb,Tc,Pc,R)
    ab_diagvalues!(model)

Calculates the diagonal (pure) terms of `a` and `b` in a cubic model, ignoring non-missing entries.
"""
function ab_diagvalues!(a::PairParam,b::PairParam,Ωa::Number,Ωb::Number,Tc,Pc,R̄)
    for i in 1:length(Tc)
        Tci,Pci = Tc[i],Pc[i]
        if a.ismissingvalues[i,i]
            a[i,i] = Ωa*R̄^2*Tci^2/Pci
        end

        if b.ismissingvalues[i,i]
            b[i,i] = Ωb*R̄*Tci/Pci
        end
    end
    return nothing
end

function ab_diagvalues!(a::PairParam,b::PairParam,Ωa,Ωb,Tc,Pc,R̄)
    for i in 1:length(Tc)
        Tci,Pci = Tc[i],Pc[i]
        if a.ismissingvalues[i,i]
            a[i,i] = Ωa[i]*R̄^2*Tci^2/Pci
        end

        if b.ismissingvalues[i,i]
            b[i,i] = Ωb[i]*R̄*Tci/Pci
        end
    end
    return nothing
end

function ab_diagvalues!(model::EoSModel)
    Ωa, Ωb = ab_consts(model)
    Tc = model.params.Tc
    Pc = model.params.Pc
    a = model.params.a
    b = model.params.b
    ab_diagvalues!(a,b,Ωa,Ωb,Tc,Pc,Rgas(model))
end

function ab_premixing(model::EoSModel,mixing::MixingRule, k, l)
    a = model.params.a
    b = model.params.b
    ab_diagvalues!(model)
    epsilon_LorentzBerthelot!(model.params.a,k)
    sigma_LorentzBerthelot!(model.params.b,l)
    return a,b
end

ab_premixing(model::EoSModel,mixing::MixingRule,k) = ab_premixing(model,mixing,k,nothing)
ab_premixing(model::EoSModel,mixing::MixingRule) = ab_premixing(model,mixing,nothing,nothing)

function ab_premixing(model::EoSModel,kij::K,lij::L) where K <: Union{Nothing,PairParameter,AbstractMatrix} where L <: Union{Nothing,PairParameter,AbstractMatrix}
    return ab_premixing(model,model.mixing,kij,lij)
end

function recombine_cubic!(model::CubicModel,k = nothing,l = nothing)
    recombine_mixing!(model,model.mixing,k,l)
    recombine_translation!(model,model.translation)
    recombine_alpha!(model,model.alpha)
    return model
end

function recombine_impl!(model::CubicModel)
    recombine_cubic!(model)
end

c_premixing(model) = nothing

function cubic_ab(model::CubicModel,V,T,z=SA[1.0])
    a = model.params.a.values
    b = model.params.b.values
    T = T * float(one(T))

    nc = length(model)

    #we have dispatchs for single component models (no mixing)
    #and small models (static alpha)

    if nc == 1
        α1 = alpha_function_i(model,V,T,z,model.alpha,1)
        return @f(mixing_rule1, model.mixing, α1, a, b)
    end

    if nc == 2
        α2 = α_function_static(Val(2),model,V,T,z,model.alpha)
        return @f(mixing_rule, model.mixing, α2, a, b)
    end

    if nc == 3
        α3 = α_function_static(Val(3),model,V,T,z,model.alpha)
        return @f(mixing_rule, model.mixing, α3, a, b)
    end
    
    if nc == 4
        α4 = α_function_static(Val(4),model,V,T,z,model.alpha)
        return @f(mixing_rule, model.mixing, α4, a, b)
    end

    α = @f(α_function, model.alpha)
    return @f(mixing_rule, model.mixing, α, a, b)
end

function mixing_rule(model,V,T,z,mixing_model,α,a,b,c)
    c̄ = dot(z,c)/sum(z)
    ā,b̄,_ = @f(mixing_rule, model.mixing, α, a, b)
    return ā,b̄,c̄
end

#mixing rules: optimization for one-component
function mixing_rule1(model,V,T,z,mixing_model,α,a,b)
    _1 = oneunit(z[1])
    ā = a[1, 1] * α[1] * _1
    b̄ = b[1, 1] * _1
    c̄ = translation2(model,V/sum(z),T,SA[1.0],model.translation,ā,b̄,α)
    return ā, b̄, c̄
end

#For compatibility with earlier versions of Clapeyron, where we used to calculate translation as a vector
function translation2(model,V,T,z,translation_model,a,b,α)
    c = translation(model,V,T,z,translation_model)
    return dot(c,z)
end

function mixing_rule1(model,V,T,z,mixing_model,α,a,b,c)
    ā, b̄, _ = @f(mixing_rule1, model.mixing, α, a, b)
    c̄ = dot(c,z)/sum(z)
    return ā, b̄, c̄
end

function mixing_rule(model,V,T,z,mixing_model,α,a,b)
    c = @f(translation, model.translation)
    @f(mixing_rule, model.mixing, α, a, b, c)
end

function data(model::CubicModel, V, T, z)
    n = sum(z)
    ā, b̄, c̄ = cubic_ab(model, V, T, z)
    return Base.promote(n, ā, b̄, c̄)
end

get_k(model::CubicModel) = cubic_get_k(model,model.mixing,model.params)
get_l(model::CubicModel) = cubic_get_l(model,model.mixing,model.params)

cubic_get_k(model,mixing,params) = get_k_geomean(params.a.values)
cubic_get_l(model,mixing,params) = get_k_mean(params.b.values)

function set_k!(model::CubicModel,k)
    check_arraysize(model,k)
    recombine_mixing!(model,model.mixing,k,nothing)
    return nothing
end

function set_l!(model::CubicModel,l)
    check_arraysize(model,l)
    recombine_mixing!(model,model.mixing,nothing,l)
    return nothing
end

# Reduced attractive integral for D(x) = 1 + u*x + w*x^2:
# K(x,u,w) = integral(1 / D(x*s), s=0..1).
# a = 1 + u*x/2, δ = u^2/4 - w; for a > 0 set t = δ*(x/a)^2.
# K = g(t)/a, g(t) = sum(t^j/(2j+1)). This single series covers both x=0
# and δ=0 without throwing away tangents of x, u or w (including nested Duals).
@inline function _cubic_attraction_series(t, ::Val{J}) where J
    p = primalval(t)
    if p isa Union{Float32,Float64}
        c = ntuple(Val(16-J)) do k
            j = k-1+J
            m = J == 0 ? 1 : J == 1 ? j : j*(j-1)
            oftype(t,m//(2j+1))
        end
        return evalpoly(t,c)
    end
    # Respect the current precision on the high-precision path too.
    n = max(15,cld(precision(p),5)+3)
    g = zero(t)
    for j in n:-1:J
        m = J == 0 ? 1 : J == 1 ? j : j*(j-1)
        g = muladd(t,g,m*one(t)/(2j+1))
    end
    return g
end

@inline _cubic_attraction_K(x,u,w) = _cubic_attraction_K(x,u,w,Val(0))
@inline function _cubic_attraction_K(x,u,w,::Val{N}) where N
    x,u,w = map(float,promote(x,u,w))
    b = u/2
    a = muladd(b,x,one(x))
    δ = muladd(b,b,-w)
    # These checks govern real analytic branches; evaluate the chosen formula
    # on the original numbers so perturbations survive at the repeated root.
    ap,δp = primalval(a),primalval(δ)
    isfinite(primalval(x)) && isfinite(ap) && isfinite(δp) ||
        throw(DomainError((x,u,w),"nonfinite reduced cubic attraction parameters"))
    if ap > 0
        xa = x/a
        t = (δ*xa)*xa
        if abs(primalval(t)) <= 1/32
            K = _cubic_attraction_series(t,Val(0))/a
            N == 0 && return K
            dt = (2δ*xa/a)/a
            g1 = _cubic_attraction_series(t,Val(1))
            K1 = (g1*dt-b*K)/a
            N == 1 && return K,K1
            ddt = (2δ/a^2)*(1-u*x)/a^2
            g2 = _cubic_attraction_series(t,Val(2))
            return K,K1,(g2*dt^2+g1*ddt-u*K1)/a
        end
    end
    if δp < 0
        y = abs(x)*sqrt(-δ)
        # atan(y,a), not atan(y/a): a can be zero or negative and D has no pole.
        K = atan(y,a)/y
        N == 0 && return K
        D = muladd(a,a,y*y)
    elseif δp > 0
        y = abs(x)*sqrt(δ)
        D = muladd(muladd(w,x,u),x,one(x))
        ap > 0 && primalval(D) > 0 ||
            throw(DomainError((x,u,w),"cubic attraction pole on the integration path"))
        # a-y = D/(a+y); using D here avoids subtracting near a real pole.
        # There are no real poles before the endpoint iff a>0 and D>0.
        ay = a+y
        r = (2y)/(D/ay)
        K = (isfinite(primalval(r)) ? log1p(r) : log(ay)+log(ay)-log(D))/(2y)
        N == 0 && return K
    else
        throw(DomainError((x,u,w),"cubic attraction pole on the integration path"))
    end
    # (x*K)' = 1/D. Outside the joint dilute/repeated series branch x != 0.
    ri = inv(D)
    K1 = (ri-K)/x
    N == 1 && return K,K1
    D1 = muladd(2w,x,u)
    return K,K1,(-D1*ri^2-2K1)/x
end

# Only models supplying smooth real coefficients may opt in to replacing
# the stock divided difference near coalescence. In particular, do not
# differentiate square roots of a discriminant at a repeated root.
_cubic_coalescence_uw(model,T,z) = nothing

function _cubic_coalescence_K(shape,x)
    shape === nothing && return nothing
    u,w = shape
    b = u/2
    a = muladd(b,x,one(x))
    δ = muladd(b,b,-w)
    ap,δp = primalval(a),primalval(δ)
    isfinite(ap) && ap > 0 && isfinite(δp) || return nothing
    # Keep the existing path for separated root shapes. For nearby shapes,
    # also require the independently convergent reduced series domain.
    abs(δp) <= max(one(δp),abs(primalval(b))^2)/256 || return nothing
    y = x/a
    abs(primalval((δ*y)*y)) <= 1/32 || return nothing
    return _cubic_attraction_K(x,u,w)
end

function a_res(model::DeltaCubicModel, V, T, z,_data = data(model,V,T,z))
    n,ā,b̄,c̄ = _data
    RT⁻¹ = 1/(R̄*T)
    ρt = (V/n+c̄)^(-1) # translated density
    ρ  = n/V
    b̄ρt = b̄*ρt
    a₁ = -log1p((c̄-b̄)*ρ)
    K = _cubic_coalescence_K(_cubic_coalescence_uw(model,T,z),b̄ρt)
    K !== nothing && return a₁ - ā*ρt*RT⁻¹*K
    Δ1,Δ2 = cubic_ΔT(model,T,z)
    ΔΔ = Δ2 - Δ1
    if Δ1 == Δ2
        return a₁ - ā*ρt*RT⁻¹/(1-real(Δ1)*b̄ρt)
    else
        l1 = log1p(-Δ1*b̄ρt)
        l2 = log1p(-Δ2*b̄ρt)
        dl = l1 - l2
        return a₁ - ā*RT⁻¹*real(dl/(ΔΔ*b̄))
    end
end

function cubic_p(model::DeltaCubicModel, V, T, z, _data = @f(data),uw = cubic_uwT(model,T,z))
    u,w = uw
    n,a,b,c = _data
    v = V/n + c
    return cubic_p_impl(Rgas(model)*T,v,a,b,u,w)
end

cubic_p_impl(RT, v, a, b, u, w) = RT/(v-b) - a/(v*v + u*b*v + w*b*b)


function cubic_pure_zc(model::DeltaCubicModel)
    Tc = model.params.Tc[1]
    Pc = model.params.Pc[1]
    b = cubic_lb_volume(model,Tc,SA[1.0])
    Δ1,Δ2 = cubic_ΔT(model,Tc,SA[1.0])
    ∑Δ = real(Δ1 + Δ2)
    B = b*Pc/(Rgas(model)*Tc)
    return (1 + (∑Δ + 1)*B)/3 #Pc
end

function cubic_pure_zc(model::CubicModel)
    Tc = model.params.Tc[1]
    Pc = model.params.Pc[1]
    return volume(model,Pc,Tc,SA[1.0])
end

#=
function cubic_pure_zc(model::ABCubicModel)
    Δ1,Δ2 = cubic_Δ(model,SA[1.0])
    return cubic_pure_zc(Δ1,Δ2)
end

function cubic_pure_zc(Δ1::Number, Δ2::Number)
    r2m1 = 1.0 - Δ2
    r1m1 = 1.0 - Δ1
    t1 = cbrt(r1m1*r2m1*r2m1)
    t2 = cbrt(r2m1*r1m1*r1m1)
    ζc = (t1 + t2 + 1.0)
    x1 = (1.0 + Δ1 + Δ2)
    return ζc/(3.0*ζc - x1)
end =#

function second_virial_coefficient_impl(model::CubicModel,T,z = SA[1.0])
    a,b,c = cubic_ab(model,1/sqrt(eps(float(T))),T,z)
    return sum(z)*(b - c - a/(Rgas(model)*T))
end

function lb_volume(model::CubicModel,T,z)
    b̄ = cubic_lb_volume(model,T,z,model.mixing)
    c̄ = translation2(model,b̄,T,z,model.translation,nothing,b̄,nothing) #result here should also be in m3
    return b̄ - c̄
end

#some cubic mixing rules allow for T-dependent b.
#the default case is assume@s T-independency.
#the translation is added at the level of lb_volume
cubic_lb_volume(model,T,z) = cubic_lb_volume(model, T, z, model.mixing)

function cubic_lb_volume(model, T, z, mixing)
    n = sum(z)
    invn = one(n) / n
    b = model.params.b.values
    return dot(z, Symmetric(b), z) * invn #b has m3/mol units, result should have m3 units
end
#dont use αa, just a, to avoid temperature dependence
function T_scale(model::CubicModel, z)
    _Tc = model.params.Tc.values
    return dot(z, _Tc) / sum(z)
end

function p_scale(model::CubicModel, z)
    _pc = model.params.Pc.values
    return dot(z, _pc) / sum(z)
end

function x0_crit_pure(model::CubicModel,z)
    Tc = T_scale(model,z)
    lb_v = lb_volume(model,Tc,z)/sum(z)
    (one(Tc), log10(lb_v / 0.3))
end

#by default, we assume Tc/Pc are fixed, Vc is variable.
function crit_pure(model::CubicModel)
    single_component_check(crit_pure,model)
    Tc = model.params.Tc.values[1]
    Pc = model.params.Pc.values[1]
    Vc = volume(model,Pc,Tc,SA[1.])
    return (Tc,Pc,Vc)
end

function crit_pure(model::DeltaCubicModel)
    single_component_check(crit_pure,model)

    if !has_fast_crit_pure(model)
        x0c = x0_crit_pure(model,SA[1.0])
        return crit_pure(model,x0c)
    end

    Tc = model.params.Tc.values[1]
    Pc = model.params.Pc.values[1]
    b = cubic_lb_volume(model,Tc,SA[1.0])
    Δ1,Δ2 = cubic_ΔT(model,Tc,SA[1.0])
    RT = Rgas(model)*Tc
    RTp = RT/Pc
    Vc0 = (RTp + (real(Δ1 + Δ2) + 1)*b)/3
    c = translation(model,Vc0,Tc,SA[1.0])
    Vc = Vc0 - c[1]
    #we know that in AB-cubics, the critical point is already determined.
    #model isa ABCubicModel && return (Tc,Pc,Vc)

    #for a general cubic model, we check if the critical pressure corresponds to the calculated pressure
    a = model.params.a[1,1]
    Pc_calculated = RT/(Vc0-b) - real(a/((Vc0-Δ1*b)*(Vc0-Δ2*b)))
    Pc_calculated ≈ Pc && return (Tc,Pc,Vc)

    #we failed. that means Pc is not the actual critical pressure. iterate (around Tc) and found Vc
    (Tc1,Pc1,Vc1) = __crit_pure_Δ(Tc,Vc,Rgas(model),a,b,Δ1,Δ2)
    if isnan(Pc1)
        return (Tc,Pc,Vc) #bail out
    end
    return (Tc1,Pc1,Vc1 - c[1])
end

#given fixed Tc, calculate Vc.
function __crit_pure_Δ(T,v0,R,a,b,Δ1,Δ2)
    f(_v) = __crit_pure_Δ_obj(T,_v,R,a,b,Δ1,Δ2)
    prob = Roots.ZeroProblem(f,v0)
    v = Roots.solve(prob,Roots.Newton())
    poly = real((v - Δ1*b)*(v - Δ2*b))
    p = R*T/(v - b) - a/poly
    return (T,p,v)
end

function __crit_pure_Δ_obj(T,v,R,a,b,Δ1,Δ2)
    RT = R*T
    poly = real((v - Δ1*b)*(v - Δ2*b))
    dpdv_scale = v*v/RT
    dpoly = real((-b*(Δ1 + Δ2) + 2*v))
    dpdv = -RT/(v - b)^2 + a*dpoly/poly/poly
    d2pdv2 = 2RT/(v - b)^3 - 2a*(dpoly*dpoly/poly - 1)/(poly*poly)
    f = dpdv*dpdv_scale
    return f,dpdv/d2pdv2
end

function volume_impl(model::DeltaCubicModel,p,T,z,phase,threaded,vol0)
   return cubic_volume_impl(model,p,T,z,phase,data(model,p,T,z))
end

#the volume root at p, T, z from the mixed parameters `_data = (n,ā,b̄,c̄)` of `data(model,p,T,z)`
function cubic_volume_impl(model::DeltaCubicModel,p,T,z,phase,_data)
    n,a,b,c = _data
    u,w = cubic_uwT(model,T,z)
    st,v1,v2 = cubic_poly_solver(a,b,p,Rgas(model),T,u,w,phase)
    if st > 0 || st == -1
        vx = st == 1 ? v1 : v2
        return n*(vx - c)
    end

    v1 ≈ v2 && return n*(v1 - c)

    data2 = (n,a,b,zero(c))
    RT = Rgas(model)*T
    a1 = a_res(model,n*v1,T,z,data2)
    a2 = a_res(model,n*v2,T,z,data2)
    #if we ever add volume-dependent translations, they should be implemented here as -log1p(c̄2/V2)+log1p(c̄1/V1) instead of log(v2/v1)
    Δg = a1 - a2 + p*(v1 - v2)/RT + log(v2/v1)
    return Δg > 0 ? n*(v2 - c) : n*(v1 - c)
end


function cubic_poly_solver(a,b,p,R,T,u,w,phase)
    RT = R*T
    _pr = p/RT
    A = a*_pr/RT
    B = b*_pr
    _1 = one(Base.promote_eltype(A,B,u))
    ∅ = oftype(_1,NaN)
    pr = _pr*_1
    st_expected = is_liquid(phase) ? 1 : ifelse(is_vapour(phase),2,99) #what phase do we expect?

    iszero(p) && !is_liquid(phase) && return 2,oftype(_1,Inf),oftype(_1,Inf) #fast handling of infinite vapour root

    #polynomial to calculate roots in η = b/V variable formulation.

    pb2 = _1*p*b^2
    rtbpb2 = _1*b*(RT + p*b)
    pη3 = a + w*rtbpb2 #fma_evalpoly(b,(_1*a,_1*RT*w,_1*p*w)) # a + RT*b*w + p*b^2*w
    pη2 = -(a - rtbpb2*u + pb2*w)     #-(a - RT*b*u + p*b^2*(w - u))
    pη1 = rtbpb2 - u*pb2
    pη0 = -pb2
    poly_η = (pη0,pη1,pη2,pη3)

    ηc = -pη2/(3*pη3) #critical local η, we can decide if the root is liquid or gas.
    #WARNING: (this criteria fails with the anomalous second maxwell loop at high T)
    if !(0 <= ηc <= 1) && p > 0
        ηc = ifelse(p > 0,0.5*one(ηc),one(ηc))
    end
    
    #536 with infinite alpha values. no possible valid values.
    poly_η[4] == Inf && poly_η[3] == -Inf && return (-1,∅,∅)

    nr,η1,ηI,ηR,_ = Solvers.__roots3(poly_η)
    nr,η1,ηI,ηR = cubic_poly_eta_good_roots(nr,η1,ηI,ηR,poly_η)

    nr == 0 && return -1,∅,∅ #no valid roots from solver, bailing out

    #if we have three roots, but we want one, then we can discard the other.
    if nr == 3 && st_expected != 99
        ηx = ifelse(st_expected == 1,ηR,η1)
        nr,η1,ηI,ηR = 1,ηx,ηx,ηx
    end

    if nr == 1 && st_expected == 99
        st_expected = ifelse(η1 < ηc,2,1)
    end

    #one of the roots is equal to 1, that means the volume is equal to b, good_solve_1 will fail, because RT/(b - b) = Inf
    #probably, the volume is between b and nextfloat(b)
    nr == 1 && isone(η1) && return return (1,_1*b,_1*b)

    v1 = b/η1

    v2 = b/ηR
    εp = 1e-6*abs(max(p,one(p)))

    good_solve_1 = true
    p1 = cubic_p_impl(RT,v1,a,b,u,w)
    abs(p - p1) > εp && (good_solve_1 = false)
    good_solve_1 && nr == 1 && (return 1,v1,v1) #no other root,both liquid an vapour roots converge to the same phase


    good_solve_2 = true
    if nr > 1
        p2 = cubic_p_impl(RT,v2,a,b,u,w)
        abs(p - p2) > εp && (good_solve_2 = false)
    end

    st1 = cubic_poly_solver_status(η1,ηc,st_expected) #check status of root 1 (and calculate root 1)
    vx1 = ifelse(st1 > 0,v1,∅)
    st2 = cubic_poly_solver_status(ηR,ηc,st_expected) #check status of root 2. if there are two valid roots, then we asked for it or the gibbs criteria is needed
    vx2 = ifelse(st2 > 0,v2,∅)
    if good_solve_1 && good_solve_2
        st1 == -1 && st2 == st_expected && (return st2,vx2,vx2) #if root 2 is requested, return root 2
        st2 == -1 && st1 == st_expected && (return st1,vx1,vx1) #if root 1 is requested, return root 1
        vl,vv = minmax(v1,v2)
        return 0,vl,vv #use gibbs criterion to choose root
    end

    #polynomial to refine liquid root in volume.
    pv3 = p*_1
    pv2 = -(p*(1 - u)*b + RT)*_1
    pv1 = fma_evalpoly(b,(_1*a,- RT*_1*u,_1*p*(w - u)))
    pv0 = -b*fma_evalpoly(b,(a*_1,RT*w*_1,_1*p*w))
    poly_v = (pv0,pv1,pv2,pv3)

    #polynomial to refine liquid root in S = Z - 1
    ps3 = _1
    ps2 = _1*2 + (u - 1)*B
    ps1 = A + _1*fma_evalpoly(B,(one(u),u - 2,w - u)) #1 + (u - 2)*B + (w - u)*B^2 + A
    ps0 = A*(_1 - B) - B*fma_evalpoly(B,(one(u),u,w)) #A*(1 - B) - B*(1 + u*B + w*B^2)
    poly_s = (ps0,ps1,ps2,ps3)

    if !good_solve_1
        _st_expected = ifelse(nr == 1,99,st_expected)
        st11,vsol1 = cubic_poly_solver_refine(η1,ηc,poly_v,poly_s,pr,b,_st_expected)
    else
        st11,vsol1 = st1,v1
    end
    v11 = ifelse(st11 > 0,vsol1,∅)
    nr == 1 && (return max(0,st11),vsol1,vsol1) #no other root,both liquid an vapour roots converge to the same phase
    nr == 2 && st1l > 0 && return (return st11,v11,v11) #2 roots, return the single root unless the less stable root is requested

    if !good_solve_2
        st22,vsol2 = cubic_poly_solver_refine(ηR,ηc,poly_v,poly_s,pr,b,st_expected)
    else
        st22,vsol2 = st2,v2
    end
    v22 = ifelse(st22 > 0,vsol2,∅)
    st11 == -1 && st22 == st_expected && (return st22,v22,v22) #if root 2 is requested, return root 2
    st22 == -1 && st11 == st_expected && (return st11,v11,v11) #if root 1 is requested, return root 1
    vll,vvv = minmax(v11,v22)
    return 0,vll,vvv #use gibbs criterion to choose root
end


function cubic_poly_eta_good_roots(nr,η1,η2,η3,poly_η)
    nr == 0 && return 0,η1,η2,η3
    c0 = first(poly_η)
    positive_p = c0 < 0
    in_tol(η) = zero(η) <= η <= one(η)

    t1 = in_tol(η1)
    nr == 1 && (return Int(t1),η1,η2,η3)

    t3 = in_tol(η3)
    if nr == 2
        if t1 && t3
            positive_p && return 2,η1,η2,η3 #both roots are valid, may be liquid or vapour spinodal
            ηdensest = max(η1,η3)
            return 1,ηdensest,ηdensest,ηdensest #on negative pressures, only the liquid spinodal pseudo-stable branch exists
        end
        t3 && return 1,η3,η3,η3
        t1 && return 1,η1,η1,η1
        return 0,η1,η2,η3
    end

    t2 = in_tol(η2)
    if t2 && (!t1 && !t3)
        return 1,η2,η2,η2
    elseif t1 && (!t3)
        return 1,η1,η1,η1
    elseif t3 && (!t1)
        return 1,η3,η3,η3
    end

    return 3,η1,η2,η3
end

function cubic_poly_solver_status(η,ηc,st_expected,ignore_bounds = false)
    !isfinite(η) && return -1
    valid_ηc = (0 < ηc < 1)
    st0 = valid_ηc ? (η < ηc ? 2 : 1) : 0
    !ignore_bounds && η > 1 && return -1
    !ignore_bounds && η < 0 && return -1
    if st_expected == 1 || st_expected == 2
        st_expected != st0 && (return -1)
    end
    return st0
end

function cubic_poly_solver_refine(η,ηc,poly_v,poly_s,pr,b,st_expected)
    st = cubic_poly_solver_status(η,ηc,st_expected,true)
    if st == -1
        nan = oftype(η,NaN)
        return st,nan,nan
    end
    if st == 1
        fl = Base.Fix2(fma_evalpoly,poly_v)
        prob_vl = Roots.ZeroProblem(fl,b/η)
        vx = Roots.solve(prob_vl)
        ηx = b/vx
    else
        fl = Base.Fix2(fma_evalpoly,poly_s)
        v0 = b/η
        S0 = v0*pr - 1
        prob_sv = Roots.ZeroProblem(fl,S0)
        SV = Roots.solve(prob_sv)
        vx = (SV + 1)/pr
        ηx = b/vx
    end
    new_st = cubic_poly_solver_status(ηx,ηc,st_expected)
    return new_st,vx
end

function cubic_all_spinodals(model::DeltaCubicModel, T, z, branch::Symbol = :all)
    if !is_liquid(branch) || !is_vapour(branch) || !(branch == :all)
        throw(ArgumentError(lazy"Clapeyron.cubic_all_spinodals: invalid branch argument."))
    end
    R = Rgas(model)
    # a, b, c don't depend on V for a pure cubic; V is only a placeholder argument
    a, b, c = cubic_ab(model, one(T), T, z)
    u, w = cubic_uwT(model, T, z)
    n = sum(z)
    v1,v2,p1,p2 = cubic_all_spinodals(a,b,R,T,u,w,branch)
    return n*(v1 - c),n*(v2 - c),p1,p2
end

function cubic_all_spinodals(a,b,R,T,u,w,branch)
    #=
    Segura, H., & Wisniak, J. (1997). Calculation of pure saturation properties using cubic equations of state. Computers & Chemical Engineering, 21(12), 1339–1347. doi:10.1016/s0098-1354(97)00016-1
    =#
    RT = R*T

    # dimensionless form: x = v/b, α = a/(b RT)
    # p'(v) = 0  <=>  g(x) = α(2x+u)(x-1)^2 - (x^2 + u x + w)^2 = 0
    α  = a/(b*RT)
    c0 = α*u - w*w
    c1 = 2*(α*(1 - u) - u*w)
    c2 = α*(u - 4) - (u*u + 2*w)
    c3 = 2*(α - u)
    gpoly = (c0, c1, c2, c3, -one(α))
    g(x) = evalpoly(x, gpoly)

    nan = zero(α)/zero(α)

    # the maximum of g on x > 1 separates the liquid and vapour roots.
    # If g_max <= 0 there are no spinodals (T >= Tc).
    nr, r1, r2, r3 = Solvers.real_roots3((c1, 2*c2, 3*c3, -4*one(α)))
    xm, gm = nan, zero(α)
    for (i, r) in enumerate((r1, r3, r2))
        i > nr && break
        if r > 1
            gr = g(r)
            if gr > gm
                xm, gm = r, gr
            end
        end
    end
    isnan(xm) && return nan, nan, nan, nan

    xl = xv = nan
    if !is_vapour(branch)
        # g(1) = -(1+u+w)^2 < 0 and g(xm) > 0: guaranteed bracket
        xl = Roots.solve(Roots.ZeroProblem(g, (one(xm), xm)))
    end
    if !is_liquid(branch)
        # Cauchy bound (leading coeff = -1): g < 0 for every x beyond it
        xup = 1 + max(abs(c0), abs(c1), abs(c2), abs(c3))
        xv = Roots.solve(Roots.ZeroProblem(g, (xm, xup)))
    end

    # molar pressure of the (untranslated) cubic; volume translation doesn't change p
    p(x) = RT/(b*(x - 1)) - a/(b*b*(x*x + u*x + w))

    #unstranslated, molar volumes
    vsl = isnan(xl) ? nan : b*xl
    vsv = isnan(xv) ? nan : b*xv
    psl = isnan(xl) ? nan : p(xl)
    psv = isnan(xv) ? nan : p(xv)
    return vsl, vsv, psl, psv
end

function x0_sat_pure_spinodal(model::DeltaCubicModel,T,z,B)
    return x0_sat_pure_spinodal(model,T,z,nothing,nothing,nothing,nothing)
end

function x0_sat_pure_spinodal(model::DeltaCubicModel,T,z,v_lb,v_ub,Vc,B)
    R = Rgas(model)
    a, b, c = cubic_ab(model, one(T), T, z)
    u, w = cubic_uwT(model, T, z)
    _, _, psl, psv = cubic_all_spinodals(a,b,R,T,u,w,:all)
    psat = 0.5*(max(psl,zero(psl)) + psv)
    nan = zero(psat)/zero(psat)
    isnan(psat) && return (nan,nan,nan)
    #solve both volume roots at once.
    _,v1,v2 = cubic_poly_solver(a,b,psat,R,T,u,w,:unknown)
    v1 == v2 && return (nan,nan,nan)
    vlo,vhi = minmax(v1,v2)
    n = sum(z)
    vl = n*(vlo - c)
    vv = n*(vhi - c)
    return psat,vl,vv
end

function pure_spinodal_impl(model::DeltaCubicModel,T::K,z,v_lb::K,v_ub::K,phase::Symbol) where K
    vsl, vsv, psl, psv = cubic_all_spinodals(model,T,z,phase)
    if is_liquid(phase)
        return psl, vsl
    else
        return psv, vsv
    end
end

function liquid_spinodal_zero_limit(model::DeltaCubicModel,z)
    R̄ = Rgas(model)
    function F(Tx)
        a,b,c = cubic_ab(model,0,Tx,z)
        Δ1,Δ2 = cubic_ΔT(model,Tx,z)
        Ax = R̄*Tx
        Bx = -(Ax*b*(Δ1+Δ2) + a)
        Cx = b*(Ax*Δ1*Δ2*b + a)
        return real(Bx^2 - 4*Ax*Cx)
    end
    T0 = T_scale(model,z)
    prob = Roots.ZeroProblem(F,T0)
    T = Roots.solve(prob)
    _,vl = zero_pressure_impl(model,T,z)
    return T,vl
end

function zero_pressure_impl(model,T,z)
    return default_volume_impl(model,0.0,T,z,:liquid,false,nothing)
end

function zero_pressure_impl(model::DeltaCubicModel,T,z)
    a,b,c = cubic_ab(model,0,T,z)
    Δ1,Δ2 = cubic_ΔT(model,T,z)
    return zero_pressure_impl(T,a,b,c,Δ1,Δ2,z)
end

function zero_pressure_impl(T,a,b,c,Δ1,Δ2,z)
    #0 = R̄*T/(v-b) - a/((v-Δ1*b)*(v-Δ2*b))
    #f(v) = ((v-Δ1*b)*(v-Δ2*b))*R̄*T - (v-b)*a
    #RT(v^2 -(Δ1+Δ2)vb + Δ1Δ2b2) - av + ab
    #RTv^2 -(RT*Δ1b+Δ2b - a)*v + (RT*Δ1Δ2b2 + ab)
    RT = R̄*T
    A = one(RT)/b
    B = -((Δ1+Δ2) + a/(RT*b))
    C = (Δ1*Δ2*b + a/RT)
    #Δ = B2 - 4AC
    #R̄*T*b*(Δ1+Δ2)^2 + 2*R̄*T*b*(Δ1+Δ2)*a + a2 - 4*R̄*T*b*(R̄*T*Δ1*Δ2*b + a)
    #R̄*T*b*(Δ1+Δ2)^2 + 2*R̄*T*b*(Δ1+Δ2)*a + a2 - 4*R̄*T*b*(R̄*T*Δ1*Δ2*b + a)
    Δ = sqrt(B^2 - 4*A*C)
    vl = (-B - Δ)/(2*A) - c
    vmax = -B/(2*A) - c
    n = sum(z)
    return n*real(vl),n*real(vmax)
end

function x0_sat_pure_crit_info(model::ABCubicModel,T,crit,z = SA[1.0])
    #=
    saturation pressure approximation for cubics, near the critical point.

    implementation based on:
    Leibovici, C. F. (1993). Variant and invariant properties from cubic equations of state. Fluid Phase Equilibria, 84, 1–8. doi:10.1016/0378-3812(93)85114-2
    Sugie, H., Iwahori, Y., & Lu, B. C.-Y. (1989). On the application of cubic equations of state: Analytical expression for α/Tr and improved liquid density calculations. Fluid Phase Equilibria, 50(1–2), 1–20. doi:10.1016/0378-3812(89)80281-x
    =#
    RT = Rgas(model)*T
    Tc,Pc,_ = crit
    Δ1,Δ2 = cubic_ΔT(model,Tc,z)
    Ωa,Ωb = ab_consts(Δ1,Δ2)
    f = 1 - Ωa^(1/3)

    #=
    We use the Leibovici critical expansion, but we calculate Ψ as a function of Ωa, like sugie proposes.

    Sugie:
    α/Tr = 1 - f/(1 - f) * log(Pr/Tr)

    Leibovici:
    α/Tr = 1 + (1 - Ψ)/(2 + Ψ) * log(Tr/Pr)
    α/Tr = 1 + f/(1 - f) * log(Tr/Pr) #log(Tr/Pr) = -log(Pr/Tr)
    α/Tr = 1 + k * log(Tr/Pr)
    then:
    (1 - Ψ)/(2 + Ψ) = f/(1 - f)
    1 - Ψ - f + Ψf = 2f + Ψf
    Ψ = 1 - 3f
    =#

    k = real(f/(1 - f))
    Ψ = real(1 - 3*f)
    a0,_,_ = cubic_ab(model,Pc,Tc,z)
    at,b,c = cubic_ab(model,Pc,T,z)
    Tr = T/Tc
    α_over_Tr = at/(a0*Tr)
    lnTrPr = (α_over_Tr - 1)/k
    TrPr = exp(lnTrPr)
    PrTr = 1/TrPr
    Pr = Tr/TrPr
    p = Pc*Pr
    ε = sqrt(lnTrPr)
    Y0 = (1 - Ψ*PrTr)/3
    Y1 = sqrt((2 + Ψ)*(1 - Ψ))/3
    Y2 = evalpoly(Ψ,(4,1,1))/36
    Y3 = evalpoly(Ψ,(-48,64,87,6,-1))/(288*3*Y1)
    Y4 = evalpoly(Ψ,(-40,-44,-27,4,-1))/1296
    B = b*p/RT
    Yv = evalpoly(ε,(Y0,Y1,Y2,Y3,Y4))
    Yl = evalpoly(ε,(Y0,-Y1,Y2)) # evalpoly(ε,(Y0,-Y1,Y2,-Y3,Y4))
    Zl = Yl + B
    Zv = Yv + B
    n = sum(z)
    vv = n*(Zv*RT/p - c)
    vl = n*(Zl*RT/p - c)
    return p,vl,vv
end

#Δ1,Δ2 -> Ωa,Ωb infraestructure

#default: most models will use this

function cubic_ΔT(model,T,z)
    Δ1,Δ2 = cubic_Δ(model,z)
    return complex(Δ1),complex(Δ2)
end

function cubic_uwT(model,T,z)
    Δ1,Δ2 = cubic_ΔT(model,T,z)
    u = real(- Δ1 - Δ2)
    w = real(Δ1*Δ2)
    return u,w
end

#leibovici constants
function cubic_K(model,z)
    u,w = cubic_uwT(model,T,z)
    return (1 + u + w)/(u + 2)^2
end

function cubic_Δ(model,z)
    return cubic_Δ(typeof(model))
end

cubic_Δ(model::EoSModel) = cubic_Δ(typeof(model))

function ab_consts(model::ABCubicModel,z)
    Δ1,Δ2 = cubic_Δ(model,z)
    return ab_consts(Δ1,Δ2)
end

function ab_consts(model::ABCubicModel)
    Δ1,Δ2 = cubic_Δ(model)
    return ab_consts(Δ1,Δ2)
end

Base.@assume_effects :foldable function ab_consts(::Type{T}) where T <: ABCubicModel
    Δ1,Δ2 = cubic_Δ(T)
    return ab_consts(Δ1,Δ2)
end

Base.@assume_effects :foldable function ab_consts(Δ1::Number, Δ2::Number)
    #calculate critical constants, from https://doi.org/10.1016/j.fluid.2012.05.008
    #code adapted from feos
    r2m1 = 1.0 - Δ2
    r1m1 = 1.0 - Δ1
    term1 = (r1m1*r2m1*r2m1)^(1/3)
    term2 = (r2m1*r1m1*r1m1)^(1/3)
    ζc = (term1 + term2 + 1.0)
    ηc = 1/ζc
    Ωb⁻¹ = 3.0*ζc - (1.0 + Δ1 + Δ2)
    Ωb2 = Ωb⁻¹*Ωb⁻¹
    Ωa = ζc*ζc*ζc*(1.0 - ηc*Δ1) * (1.0 - ηc*Δ2) * (2.0 - ηc*(Δ1 + Δ2)) /
        ((ζc - 1) * Ωb2)
    Ωb = 1/Ωb⁻¹
    return (Ωa, Ωb)
end

has_fast_crit_pure(model::DeltaCubicModel) = true

function x0_saturation_temperature(model::ABCubicModel,p,::Nothing)
    crit = crit_pure(model)
    return x0_saturation_temperature_crit(model, p, crit)
end

#=
#on the dpdv limit:
dp/dv = 0
p = RT/v-b - a/pol(v)
dpdv = -RT/(v-b)^2 + a/pol^2 * dpol = a*k -RT/(v-b)^2

vdw: pol = v2 -> pol(b) = b2, dpol(b) = 2b
pr: pol = v2 + 2bv - b2 -> pol(b) = 2b2, dpol(b) = 2v + 2b = 4b
rk: pol = v*(v+b) -> pol(b) = 2b2, dpol(b) = 2v + b = 3b

vdw:k = 2b/(b2)^2 = 2/b3 , k^-1 = 0.5b3
pr:k = 4b/(2b^2) = 1/b3, k^-1 = b3
rk:k = 3b/(2b^2) = 0.75/b3 lower  1.33b3

we want the lowest possible volume, to be sure on being on the liquid side.

solving for dpdv = 0
0 = a*k -RT/(v-b)^2
(v-b)^2 = RT/ak
v2 - 2vb + b2 - RT/ak = 0
v = b ± sqrt(b2 +  RT/ak - b2) #v > b
v = b + sqrt(kb3RT/a)
the lowest volume is reached with k(vdw):
vl = b + sqrt(0.5RTb3/2a)
on models with translation:
vl = b + sqrt(0.5RTb3/2a) - c
=#

function wilson_k_values!(K,model::CubicModel, p, T, crit)
    Pc = model.params.Pc.values
    Tc = model.params.Tc.values
    w1 = getparam(model,:acentricfactor)
    w2 = getparam(model.alpha,:acentricfactor)
    #we can find stored acentric factor values, so we calculate those
    if w1 !== nothing
        ω = w1.values
    elseif w2 !== nothing
        ω = w2.values
    else
        pure = split_pure_model(model)
        ω = zero(Tc)
        for i in eachindex(Tc)
            ps = first(saturation_pressure(pure[i], 0.7 * Tc[i]))
            ω[i] = -log10(ps / Pc[i]) - 1.0
        end
    end

    return @.K .= Pc / p * exp(5.3726985503194395 * (1 + ω) * (1 - Tc / T))  #5.37 = log(10)*7/3

end

function tp_flash_fast_K0!(K,model::CubicModel,p,T,z)
    w1 = getparam(model,:acentricfactor)
    w2 = getparam(model.alpha,:acentricfactor)
    if w1 === nothing && w2 === nothing
        return false
    else
        wilson_k_values!(K,model, p, T, nothing)
        return true
    end
end

#the composition derivatives of ln φ of a cubic are cheap: fewer successive substitution steps, then Newton's method.
#Not for splits with noncondensables or nonvolatiles, whose Newton stage is another method.
function init_preferred_method(method::typeof(tp_flash),model::CubicModel,kwargs)
    eos_method = invoke(init_preferred_method,Tuple{typeof(tp_flash),EoSModel,Any},method,model,kwargs)
    eos_method isa MichelsenTPFlash || return eos_method
    (haskey(kwargs,:noncondensables) || haskey(kwargs,:nonvolatiles)) && return eos_method
    return MichelsenTPFlash(;merge((ss_iters = 15,second_order = true),kwargs)...)
end

function vdw_tv_mix(Tc,Vc,z)
    Tm = zero(first(Tc)+first(Vc))
    Vm = zero(eltype(Vc))
    n = sum(z)
    invn2 = (1/n)^2
    for i in eachindex(z)
        zi = z[i]
        Vi = Vc[i]
        Ti = Tc[i]
        zii = zi*zi
        Vm += zii*Vi
        Tm += zii*Ti*Vi
        for j in 1:i-1
            zj = z[j]
            Vj = Vc[j]
            Tj = Tc[j]
            Tij = sqrt(Ti*Tj)
            Vij = 0.5*(Vi+Vj)
            zij = zj*zi
            Vm += 2zij*Vij
            Tm += zij*Tij*Viij
        end
    end
    Tcm = Tm/Vm
    Vcm = Vm*invn2
    return (Tcm,Vcm)
end

function x0_crit_mix(model::CubicModel,z)
    tci = model.params.Tc.values
    ∑z = sum(z)
    T_c  = prod(tci[i]^(z[i]/∑z) for i ∈ 1:length(model))
    P_c = dot(model.params.Pc.values,z)/∑z
    V_c = volume(model,P_c,T_c,z,phase = :v)/∑z
    return (log10(V_c),T_c)
end

#antoine_coef(model::ABCubicModel) = (6.668322465137264,6.098791871032391,-0.08318016317721941)

function transform_params(::Type{ABCubicParam},params,components)
    n = length(components)

    Tc = get!(params,"Tc") do
        SingleParam("Tc",components)
    end

    Pc = get!(params,"Pc") do
        SingleParam("Pc",components)
    end

    a = get!(params,"a") do
        PairParam("a",components,zeros(Base.promote_eltype(Pc,Tc),n,n),ones(Bool,n,n))
    end
    a isa SingleParam && (params["a"] = PairParam(a))

    b = get!(params,"b") do
        PairParam("b",components,zeros(Base.promote_eltype(Pc,Tc),n,n),ones(Bool,n,n))
    end
    b isa SingleParam && (params["b"] = PairParam(b))

    get!(params,"Mw") do
        SingleParam("Mw",components)
    end
    return params
end

function transform_params(::Type{ABCCubicParam},params,components)
    n = length(components)
    transform_params(ABCubicParam,params,components)
    Tc = params["Tc"]
    Pc = params["Pc"]
    Vc = get!(params,"Vc") do
        SingleParam("Vc",components,zeros(Base.promote_eltype(Tc,Pc),n),fill(true,n))
    end

    c = get!(params,"c") do
        PairParam("c",components,zeros(Base.promote_eltype(Pc,Tc,Vc),n,n),ones(Bool,n,n))
    end
    c isa SingleParam && (params["c"] = PairParam(c))
    return params
end


"""
    CubicModel(cubicmodel::Type{T},params::Dict{String,ClapeyronParam},components;
    idealmodel = BasicIdeal,
    alpha = nothing,
    mixing = nothing,
    activity = nothing,
    translation = nothing,
    userlocations = String[],
    ideal_userlocations = String[],
    alpha_userlocations = String[],
    mixing_userlocations = String[],
    activity_userlocations = String[],
    translation_userlocations = String[],
    reference_state = nothing,
    verbose = false) where T <: CubicModel

## Input models
- `idealmodel`: Ideal Model
- `alpha`: Alpha model
- `mixing`: Mixing model
- `activity`: Activity Model, used in the creation of the mixing model.
- `translation`: Translation Model

## Description

Empty Cubic model constructor.
It requires specifying all model arguments.
"""
function CubicModel(cubicmodel::Type{T},params,components;
    idealmodel = BasicIdeal,
    alpha = nothing,
    mixing = nothing,
    activity = nothing,
    translation = nothing,
    userlocations = String[],
    ideal_userlocations = String[],
    alpha_userlocations = String[],
    mixing_userlocations = String[],
    activity_userlocations = String[],
    translation_userlocations = String[],
    reference_state = nothing,
    verbose = false) where T <: CubicModel

    if CubicModel isa EoSModel
        return cubicmodel
    end

    _components = format_components(components)
    PARAM = parameterless_type(fieldtype(cubicmodel,:params))
    transform_params(PARAM,params,_components)
    transform_params(T,params,_components)
    init_mixing = init_model(mixing,components,activity,mixing_userlocations,activity_userlocations,verbose)
    init_idealmodel = init_model(idealmodel,components,ideal_userlocations,verbose)
    init_alpha = init_alphamodel(alpha,components,params,alpha_userlocations,verbose)
    init_translation = init_model(translation,components,translation_userlocations,verbose)
    cubicparams = build_eosparam(PARAM,params)
    references = default_references(cubicmodel)
    return cubicmodel(_components,init_alpha,init_mixing,init_translation,cubicparams,init_idealmodel,references)
end

function cubic_superanc_saturation_pressure(model,T,data)
    a,b,c = cubic_ab(model,1e-3,T)
    T̃ = T*Rgas(model)*b/a
    p_anc,rhol_anc,rhov_anc = data
    T̃min = p_anc.range[1]
    T̃max = p_anc.range[end]
    if !(T̃min <= T̃ <= T̃max)
        nan = oftype(T̃,NaN)
        return nan,nan,nan
    end
    Vl = b/Solvers.cheb_eval(rhol_anc,T̃) - c
    Vv = b/Solvers.cheb_eval(rhov_anc,T̃) - c
    p_sat = Solvers.cheb_eval(p_anc,T̃)*a/(b*b)
    return p_sat,Vl,Vv
end

function cubic_superanc_saturation_temperature(model,p,data)
    p_anc,rhol_anc,rhov_anc = data

    function f0(τ)
        T = 1/τ
        a,b,_ = cubic_ab(model,1e-3,T)
        T̃ = T*Rgas(model)*b/a
        p̃ = Solvers.cheb_eval(p_anc,T̃)
        return p̃ - p*b*b/a
    end

    Tc,Pc,_ = crit_pure(model)
    a07,b07,_ = cubic_ab(model,1e-3,0.7Tc)
    T̃07 = 0.7*Tc*Rgas(model)*b07/a07
    p07 = Solvers.cheb_eval(p_anc,T̃07)*a07/(b07*b07)
    ω = -log10(p07/Pc) - 1.0
    T0 = Tc/(1 - log(p/Pc)/(5.3726985503194395*(1+ω)))
    prob = Roots.ZeroProblem(f0,1/T0)
    T = 1/Roots.solve(prob)
    a,b,c = cubic_ab(model,1e-3,T)
    T̃ = T*Rgas(model)*b/a
    Vl = b/Solvers.cheb_eval(rhol_anc,T̃) - c
    Vv = b/Solvers.cheb_eval(rhov_anc,T̃) - c
    return T,Vl,Vv
end

export CubicModel
@public ab_premixing
@public cubic_ab
