#=
PR and RK models (also SRK, PR78 and cPR with their default mixing and translation) with the vdW one-fluid mixing rule
and no volume translation: ā = Σᵢⱼ xᵢxⱼ aᵢⱼ√(αᵢαⱼ), b̄ = Σᵢⱼ xᵢxⱼ bᵢⱼ, c̄ = 0, where αᵢ depends on T only
(`α_function`). For these models:
- the `∂lnϕCache` keeps aᵢⱼ√(αᵢαⱼ) for the last T (`CubicTData`, field `tdata`): a flash or a stability test evaluates
  many compositions at one temperature, and the volume solves of the fugacity functions that take the cache
  (`volume_with_cache`) use it instead of recomputing α(T) and the products at every call;
- with that cache, the residual chemical potentials and their composition derivatives (`__μpr`, `__μpr_hess`, used by
  `lnϕ`, `lnf`, `modified_∂lnϕ∂n` and `∂lnϕ∂n∂P`) are evaluated in closed form instead of with ForwardDiff.
All other models, mixing rules and translations keep the ForwardDiff path.
=#
const vdW1fCubicModel = Union{PR{<:Any,<:Any,NoTranslation,vdW1fRule},RK{<:Any,<:Any,NoTranslation,vdW1fRule}}

"""
    CubicTData{TT}

T-dependent data of a PR or RK model with the vdW one-fluid mixing rule and no volume translation, kept in the `tdata`
field of its `∂lnϕCache`: `A[i,j] = aᵢⱼ√(αᵢαⱼ)` at the temperature `T` and `b[i,j] = bᵢⱼ`, both symmetric and taken
from the lower triangles of the model's `a` and `b` (as the mixing rule), for the model whose `a` matrix is `a`.
`cubic_tdata!` recomputes them when `T` is not the temperature of the stored data, or when the model's `a` matrix is
not the same array (`===`) as the stored one. It does not see in-place changes of the parameters (`set_k!`, `set_l!`,
alpha parameters, `a`, `b`): build a new cache after changing them. It also assumes that `α` depends on `T` only (the
`α_function` contract). `w1`, `w2` are work vectors of the closed-form `__μpr` and `__μpr_hess`, of the cache's number
type `TT`. One per cache, no global state.
"""
mutable struct CubicTData{TT}
    T::Float64
    valid::Bool
    a::Matrix{Float64}
    A::Matrix{Float64}
    b::Matrix{Float64}
    w1::Vector{TT}
    w2::Vector{TT}
end

function lnϕ_tdata(model::vdW1fCubicModel,TT)
    #Always true for the parameter types of `ABCubicParam` today (Float64). Kept as a guard for other parameter types,
    #for which the Float64 fields of `CubicTData` cannot hold the data: no T-data (the ForwardDiff path).
    eltype(model) === Float64 || return nothing
    nc = length(model)
    return CubicTData{TT}(NaN,false,model.params.a.values,zeros(nc,nc),zeros(nc,nc),zeros(TT,nc),zeros(TT,nc))
end

#the T-data of `model` at T (recomputed if T differs or the model's `a` matrix is another array; in-place parameter changes are not seen), or `nothing` if the cache was built for another
#number of components. `α_function` gets V and z because its interface takes them; its αᵢ depend on T only.
function cubic_tdata!(td::CubicTData,model,V,T::Float64,z)
    a = model.params.a.values
    nc = length(model)
    size(td.A,1) == nc || return nothing
    td.valid && td.T === T && td.a === a && return td
    α = α_function(model,V,T,z,model.alpha)
    b = model.params.b.values
    A,B = td.A,td.b
    for i in 1:nc
        αi = α[i]
        A[i,i] = a[i,i]*αi
        B[i,i] = b[i,i]
        for j in 1:(i-1)
            Aij = a[i,j]*sqrt(αi*α[j])
            A[i,j] = Aij
            A[j,i] = Aij
            B[i,j] = b[i,j]
            B[j,i] = b[i,j]
        end
    end
    td.T,td.a,td.valid = T,a,true
    return td
end

#(n, ā, b̄, c̄) as `data(model,V,T,z)` with aᵢⱼ√(αᵢαⱼ) from the T-data: the operations of the vdW1f `mixing_rule`, in the
#same order. 2*Aᵢⱼ*zᵢzⱼ equals 2*aᵢⱼ*√(αᵢαⱼ)*zᵢzⱼ exactly (the factor 2 is exact), so the result is bit-identical.
function cubic_tdata_data(model::vdW1fCubicModel,V,T,z,td::CubicTData)
    a = model.params.a.values
    b = model.params.b.values
    A = td.A
    n = sum(z)
    invn = (one(n)/n)
    invn2 = invn^2
    ā = zero(Base.promote_eltype(a,z,A))
    b̄ = zero(Base.promote_eltype(b,z))
    for i in 1:length(model)
        zi = z[i]
        zi2 = zi^2
        b̄ += b[i,i]*zi2
        ā += A[i,i]*zi^2
        for j in 1:(i-1)
            zij = zi*z[j]
            ā += 2*A[i,j]*zij
            b̄ += 2*b[i,j]*zij
        end
    end
    ā *= invn2
    b̄ *= invn2
    c̄ = translation2(model,V,T,z,model.translation,a,b,nothing)*invn
    return Base.promote(n,ā,b̄,c̄)
end

#the root of `volume(model,p,T,z;phase)` from the cached T-data, for Float64 inputs; `volume` otherwise (dual numbers
#go through its implicit differentiation).
function volume_with_cache(model::vdW1fCubicModel,p,T,z,cache::∂lnϕCache{<:Any,<:Any,<:Any,<:CubicTData};phase = :unknown,vol0 = nothing,threaded = true)
    nc = length(model)
    if p isa Float64 && T isa Float64 && z isa AbstractVector{Float64} && length(z) == nc && nc > 1
        td = cubic_tdata!(cache.tdata,model,p,T,z)
        td !== nothing && return cubic_volume_impl(model,p,T,z,phase,cubic_tdata_data(model,p,T,z,td))
    end
    return volume(model,p,T,z;phase,vol0,threaded)
end

#=
Closed-form residual chemical potentials and their composition derivatives, Michelsen & Mollerup (2007), ch. 3.
F = A_res/(RT) of a two-parameter cubic with the vdW one-fluid mixing rule:
    F = -N g(V,B) - (D(T)/T) f(V,B),  g = ln(1 - B/V),  f = ln((V + δ₁B)/(V + δ₂B))/(R B (δ₁ - δ₂)),
    D = Σᵢⱼ nᵢnⱼ aᵢⱼ√(αᵢαⱼ),  B = Σᵢⱼ nᵢnⱼ bᵢⱼ/N,  δ₁,₂ = -Δ₁,₂ (`cubic_Δ`: the attractive term is a/((v - Δ₁b)(v - Δ₂b))).
At constant T and V:
    ∂F/∂nᵢ = F_n + F_B Bᵢ + F_D Dᵢ,  Bᵢ = (2Σⱼ nⱼbᵢⱼ - B)/N,  Dᵢ = 2Σⱼ nⱼaᵢⱼ√(αᵢαⱼ)
    ∂²F/∂nᵢ∂nⱼ = F_nB (Bᵢ + Bⱼ) + F_BD (BᵢDⱼ + BⱼDᵢ) + F_B Bᵢⱼ + F_BB BᵢBⱼ + F_D Dᵢⱼ,
        Bᵢⱼ = (2bᵢⱼ - Bᵢ - Bⱼ)/N,  Dᵢⱼ = 2aᵢⱼ√(αᵢαⱼ)
    p_res/(RT) = -F_V = N g_V + (D/T) f_V
with F_n = -g, F_B = -N g_B - (D/T) f_B, F_D = -f/T, F_nB = -g_B, F_BD = -f_B/T, F_BB = -N g_BB - (D/T) f_BB and
    g_B = -1/(V - B),  g_V = B/(V(V - B)),  g_BB = -1/(V - B)²,
    f_V = -1/(R(V + δ₁B)(V + δ₂B)),  f_B = -(f + V f_V)/B,  f_VV = (1/((V + δ₁B)²(V + δ₂B)) + 1/((V + δ₁B)(V + δ₂B)²))/R,
    f_BV = -(2f_V + V f_VV)/B,  f_BB = -(2f_B + V f_BV)/B.
`__μpr` and `__μpr_hess` take Ψ(ρ) = F(n = ρ, V = 1) (`psi_res`): its gradient is ∂F/∂nᵢ (μᵢ_res/RT), its Hessian
∂²F/∂nᵢ∂nⱼ. The ln of the ratio in f is evaluated as log1p(δ₁B/V) - log1p(δ₂B/V), as in `a_res`.
=#

#the T-data for the closed form at (T, ρ), or `nothing`: the closed form needs a Float64 T (the cached aᵢⱼ√(αᵢαⱼ); a
#dual T keeps the ForwardDiff path) and densities of the cache's number type (dual p or z: dual densities are fine).
function cubic_tdata_closed_form(model,T,ρ,cache)
    T isa Float64 || return nothing
    td = cache.tdata
    nc = length(model)
    (nc > 1 && length(ρ) == nc && eltype(ρ) === eltype(td.w1)) || return nothing
    return cubic_tdata!(td,model,one(T),T,ρ)
end

#Σⱼ aᵢⱼ√(αᵢαⱼ)ρⱼ into td.w1 and Σⱼ bᵢⱼρⱼ into td.w2; returns N = Σρ, D, B and the first-order scalar derivatives.
function vdW1f_F_core!(model,td,T,ρ)
    A,b,s,t = td.A,td.b,td.w1,td.w2
    nc = length(ρ)
    _0 = zero(eltype(ρ))
    N,D,Bn = _0,_0,_0
    for i in 1:nc
        si,ti = _0,_0
        for j in 1:nc
            ρj = ρ[j]
            si += A[j,i]*ρj
            ti += b[j,i]*ρj
        end
        s[i],t[i] = si,ti
        ρi = ρ[i]
        N += ρi
        D += ρi*si
        Bn += ρi*ti
    end
    B = Bn/N
    Δ1,Δ2 = cubic_Δ(model,ρ)
    δ1,δ2 = -Δ1,-Δ2
    R = Rgas(model)
    V = one(T)
    d1,d2 = V + δ1*B,V + δ2*B
    f = (log1p(δ1*B/V) - log1p(δ2*B/V))/(R*B*(δ1 - δ2))
    fV = -1/(R*d1*d2)
    fB = -(f + V*fV)/B
    gB = -1/(V - B)
    DT = D/T
    FB = -N*gB - DT*fB
    FD = -f/T
    Fn = -log1p(-B/V)
    p_res = N*B/(V*(V - B)) + DT*fV #-F_V
    return N,B,DT,d1,d2,f,fV,fB,gB,FB,FD,Fn,p_res
end

#μ_res/RT (∂F/∂nᵢ) into μ[1:nc]; returns p_res/RT
function vdW1f_μpr!(μ,model,td,T,ρ)
    N,B,_,_,_,_,_,_,_,FB,FD,Fn,p_res = vdW1f_F_core!(model,td,T,ρ)
    s,t = td.w1,td.w2
    for i in eachindex(ρ)
        μ[i] = Fn + FB*(2*t[i] - B)/N + FD*2*s[i]
    end
    return p_res
end

#μ_res/RT into μ[1:nc] and ∂²F/∂nᵢ∂nⱼ into H[1:nc,1:nc] (exactly symmetric); returns p_res/RT
function vdW1f_μpr_hess!(μ,H,model,td,T,ρ)
    N,B,DT,d1,d2,_,fV,fB,gB,FB,FD,Fn,p_res = vdW1f_F_core!(model,td,T,ρ)
    A,b,D_i,B_i = td.A,td.b,td.w1,td.w2
    R = Rgas(model)
    V = one(T)
    fVV = (1/(d1*d1*d2) + 1/(d1*d2*d2))/R
    fBV = -(2*fV + V*fVV)/B
    fBB = -(2*fB + V*fBV)/B
    FnB = -gB
    FBD = -fB/T
    FBB = N/((V - B)*(V - B)) - DT*fBB
    nc = length(ρ)
    for i in 1:nc
        B_i[i] = (2*B_i[i] - B)/N
        D_i[i] = 2*D_i[i]
        μ[i] = Fn + FB*B_i[i] + FD*D_i[i]
    end
    invN = 1/N
    for j in 1:nc
        Bj,Dj = B_i[j],D_i[j]
        for i in j:nc
            Bi,Di = B_i[i],D_i[i]
            Bij = (2*b[i,j] - Bi - Bj)*invN
            Hij = FnB*(Bi + Bj) + FBD*(Bi*Dj + Bj*Di) + FB*Bij + FBB*Bi*Bj + FD*2*A[i,j]
            H[i,j] = Hij
            H[j,i] = Hij
        end
    end
    return p_res
end

function __μpr(model::vdW1fCubicModel,T,ρ,cache::∂lnϕCache{<:Any,<:Any,<:Any,<:CubicTData})
    td = cubic_tdata_closed_form(model,T,ρ,cache)
    td === nothing && return invoke(__μpr,Tuple{Any,Any,Any,Any},model,T,ρ,cache)
    μ = DiffResults.gradient(cache.result)
    p_res = vdW1f_μpr!(μ,model,td,T,ρ)
    return (@view μ[1:length(ρ)]),p_res
end

function __μpr_hess(model::vdW1fCubicModel,T,rhovec,cache::∂lnϕCache{<:Any,<:Any,<:Any,<:CubicTData})
    td = cubic_tdata_closed_form(model,T,rhovec,cache)
    td === nothing && return invoke(__μpr_hess,Tuple{Any,Any,Any,Any},model,T,rhovec,cache)
    nc = length(rhovec)
    μ = DiffResults.gradient(cache.result)
    Hm = DiffResults.hessian(cache.result)
    p_res = vdW1f_μpr_hess!(μ,Hm,model,td,T,rhovec)
    return (@view μ[1:nc]),p_res,(@view Hm[1:nc,1:nc]),zero(p_res)
end
