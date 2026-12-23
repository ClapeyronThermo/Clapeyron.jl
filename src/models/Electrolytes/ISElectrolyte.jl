"""
    MeanIonicApproach(model::ESElectrolyteModel;salts = nothing)


Given an explicit solvent model, returns an implicit solvent model, where the charged components are paired to form binary salts.
If no `salts` argument is specified, the salt pairings will be created via [`Clapeyron.auto_binary_salts`](@ref).
## Example

´´´julia-repl
julia> system = ePCSAFT(["water","acetonitrile"],["sodium","chloride"])
Explicit Electrolyte Model with 4 components:
 "water"
 "acetonitrile"
 "sodium" (+1)
 "chloride" (-1)
Neutral Model: pharmaPCSAFT{BasicIdeal, Float64}
Ion Model: hsdDH{ConstRSP}
RSP Model: ConstRSP

julia> salt_system = MeanIonicApproach(system)
MeanIonicApproach{ePCSAFT{BasicIdeal, pharmaPCSAFT{BasicIdeal, Float64}, hsdDH{ConstRSP}}} with 3 components:
 "water"
 "acetonitrile"
 "sodium.chloride"
´´´

"""
struct MeanIonicApproach{M} <: ISElectrolyteModel
    components::Vector{String}
    model::M
    salt::SaltParam
end

struct ISElectrolyteIdealWrapper{M} <: IdealModel
    components::Vector{String}
    model::M
    salt::SaltParam
end

salt_compositions(m::Union{ISElectrolyteIdealWrapper,MeanIonicApproach},z) = salt_compositions(m.salt,z) 
ion_compositions(m::Union{ISElectrolyteIdealWrapper,MeanIonicApproach},z) = ion_compositions(m.salt,z) 

function MeanIonicApproach(model::ESElectrolyteModel;salts = nothing)
    salt = SaltParam(model,salts)
    components = salt.implicit_components
    return MeanIonicApproach(components,model,salt)
end

function PT_property(model::ESElectrolyteModel,p,T,z,phase,threaded,vol0,f::F,vol::V) where {F,V}
    w = ion_compositions(model,z)
    PT_property(model.model,p,T,w,phase,threaded,vol0,f,vol)
end

function VT_pressure(model::ESElectrolyteModel,V,T,z)
    w = ion_compositions(model,z)
    return VT_pressure(model.model,V,T,w)
end

function identify_phase(model::ESElectrolyteModel, p::Number, T, z=SA[1.]; vol0=nothing, vol = nothing)
    w = ion_compositions(model,z)
    es_model = model.model
    _vol = vol === nothing || isnan(vol) ? volume(es_model,p,T,w;vol0) : vol
    return identify_phase(es_model,p,T,w;vol)
end

#=
function a_res(model::MeanIonicApproach, V, T, z)
    w = ion_compositions(model,z)
    return a_res(model.model,V,T,w)
end
=#

Rgas(model::MeanIonicApproach) = Rgas(model.model)
Rgas(model::ISElectrolyteIdealWrapper) = Rgas(model.model)

reference_state(model::MeanIonicApproach) = reference_state(model.model)

function tp_flash_K0!(K,model::ISElectrolyteModel,p,T,z,cache)
    neutral = ones(Bool,length(model))
    isalts = model.salt.isalts
    neutral[isalts] .= false
    pures = split_model(model,neutral)
    psat = first.(extended_saturation_pressure.(pures,T))
    K .= 0
    Kview = @view K[neutral]
    Kview .= psat ./ p
    return K
end

function each_split_model(model::MeanIonicApproach,I_salt)
    salt_i,I_ion = IS_each_split_model(model.salt,I_salt)
    return MeanIonicApproach(model.components[I_salt],each_split_model(model.model,I_ion),salt_i)
end

function volume_impl(model::MeanIonicApproach, p, T, z, phase, threaded, vol0)
    w = ion_compositions(model,z)
    return volume(model.model, p, T, w, phase=phase, threaded=threaded, vol0=vol0)
end

salt_mat(model::MeanIonicApproach) = salt_mat(model.salt)

mw(model::MeanIonicApproach) = transpose(salt_mat(model))*mw(model.model)

function a_res(model::MeanIonicApproach,V,T,w)
    x = ion_compositions(model,w)
    Δmix = (sum(xlogx,x) - sum(xlogx,w))/sum(w)
    return a_res(model.model,V,T,x) + Δmix
end

lb_volume(model::MeanIonicApproach,T,z) = lb_volume(model,T,ion_compositions(model,z))

T_scale(model::MeanIonicApproach,z) = T_scale(model,ion_compositions(model,z))

#=
lnϕ interface of MeanIonicApproach. With x = S*y (columns of S add to one):
 
    lnϕ_y     = Sᵀ(lnϕ_x + log.(x)) - log.(y)
    ∂lnϕ_y/∂P = Sᵀ ∂lnϕ_x/∂P
    ∂lnϕ_y/∂T = Sᵀ ∂lnϕ_x/∂T
    ∂lnϕ_y/∂n = Sᵀ (∂lnϕ_x/∂n) S + Sᵀ diag(1/x) S - diag(1/y)
=#

function ∂lnϕ_cache(model::MeanIonicApproach, p, T, z, BB::Val{B}) where B
    w = ion_compositions(model,z)
    return ∂lnϕ_cache(model.model, p, T, w, BB)
end

function salt_lnϕ!(out,S,lnϕx,x,y)
    for k in eachindex(out)
        lnϕk = -log(y[k])
        for i in eachindex(x)
            iszero(S[i,k]) || (lnϕk += S[i,k]*(lnϕx[i] + log(x[i])))
        end
        out[k] = lnϕk
    end
    return out
end
 
#v <- Sᵀv, stored in the first size(S,2) entries of v
function salt_contract!(v,S,tmp)
    ns = size(S,2)
    mul!(tmp,transpose(S),v)
    v[1:ns] .= tmp
    return @view v[1:ns]
end
 
#N <- salt-basis composition derivatives, stored in the top left block of N
function salt_∂lnϕ∂n!(N,S,x,y,tmp)
    ni,ns = size(S)
    for i in 1:ni
        salt_contract!(@view(N[i,:]),S,tmp)
    end
    for j in 1:ns
        salt_contract!(@view(N[:,j]),S,tmp)
    end
    Ny = @view N[1:ns,1:ns]
    for j in 1:ns, k in 1:ns
        s = zero(eltype(Ny))
        for i in 1:ni
            iszero(S[i,k]) && continue
            if j == k
                #S[i,k]/x[i] - 1/y[k], written to avoid cancellation at small y[k]
                r = zero(s)
                for l in 1:ns
                    l == k || (r += S[i,l]*y[l])
                end
                s -= S[i,k]*r/(x[i]*y[k])
            else
                s += S[i,k]*S[i,j]/x[i]
            end
        end
        Ny[k,j] += s
    end
    return Ny
end
 
function lnϕ(model::MeanIonicApproach, p, T, z=SA[1.], cache = nothing;
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(model,p,T,z;phase,vol0,threaded))
    
    ns = length(z)

    if cache isa isa ∂lnϕCache
        tmp0 = vec(cache.result.derivs[2])
        tmp = @view tmp0[1:ns]
        x = to_ion!(tmp,model.salt,z)
    else
        x = to_ion(model.salt,z)
    end

    ion_cache = cache isa ∂lnϕCache ? cache : nothing
    lnϕx,_ = lnϕ(model.model,p,T,x,ion_cache;vol)
    TT = Base.promote_eltype(model.model,p,T,z)

    out = if cache isa AbstractVector
        @view cache[1:ns]
    elseif cache isa ∂lnϕCache
        @view cache.scratch[1:ns]
    else
        zeros(TT,ns)
    end
    
    salt_lnϕ!(out,salt_mat(model),lnϕx,x,z), vol
    if cache isa ∂lnϕCache 
        lnϕz = @view lnϕx[1:ns]
        lnϕz .= out
    else
        lnϕz = out
    end
    return lnϕz
end

function ∂lnϕ∂n∂P(model::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(model,p,T,z,Val{false}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(model,p,T,z;phase,vol0,threaded))
    
    x = ion_compositions(model,z)
    lnϕx,∂n,∂P,_ = ∂lnϕ∂n∂P(model.model,p,T,x,cache;vol)
    S = salt_mat(model)
    ns = length(z)
    
    if cache === nothing
        tmp = similar(lnϕx,ns)
    else
        tmp0 = vec(cache.result.derivs[2])
        tmp = @view tmp0[1:ns]
    end
    salt_lnϕ!(tmp,S,lnϕx,x,z)
    lnϕz = @view lnϕx[1:ns]
    lnϕz .= tmp
    ∂Pz = salt_contract!(∂P,S,tmp)
    ∂nz = salt_∂lnϕ∂n!(∂n,S,x,z,tmp)
    return lnϕz, ∂nz, ∂Pz, vol
end
 
function ∂lnϕ∂n∂P∂T(model::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(model,p,T,z,Val{true}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(model,p,T,z;phase,vol0,threaded))
 
    x = ion_compositions(model,z)
    lnϕx,∂n,∂P,∂T,_ = ∂lnϕ∂n∂P∂T(model.model,p,T,x,cache;vol)
    S = salt_mat(model)
    ns = length(z)
    if cache === nothing
        tmp = similar(lnϕx,ns)
    else
        tmp0 = vec(cache.result.derivs[2])
        tmp = @view tmp0[1:ns]
    end
    salt_lnϕ!(tmp,S,lnϕx,x,z)
    lnϕz = @view lnϕx[1:ns]
    lnϕz .= tmp
    ∂Pz = salt_contract!(∂P,S,tmp)
    ∂Tz = salt_contract!(∂T,S,tmp)
    ∂nz = salt_∂lnϕ∂n!(∂n,S,x,z,tmp)
    return lnϕz, ∂nz, ∂Pz, ∂Tz, vol
end
 
function modified_∂lnϕ∂n(model::MeanIonicApproach, p, T, z, cache; phase = :unknown, vol0 = nothing)
    x = ion_compositions(model,z)
    lnϕx,∂n,vol = modified_∂lnϕ∂n(model.model,p,T,x,cache;phase,vol0)
    S = salt_mat(model)
    ns = length(z)
    if cache === nothing
        tmp = similar(lnϕx,ns)
    else
        tmp0 = vec(cache.result.derivs[2])
        tmp = @view tmp0[1:ns]
    end
 
    salt_lnϕ!(tmp,S,lnϕx,x,z)
    lnϕz = @view lnϕx[1:ns]
    lnϕz .= tmp
    ∂nz = salt_∂lnϕ∂n!(∂n,S,x,z,tmp)
    return lnϕz, ∂nz, vol
end

function tpd_lnϕ_and_v!(cache,wrapper::MeanIonicApproach,p,T,w,vol0,first_iter = false,phase = :liquid,_vol = nothing)
    w = ion_compositions(model,z)
    lnϕw,v,first_iter = tpd_lnϕ_and_v!(cache,wrapper.model,p,T,w,vol0,first_iter,phase,_vol)

    ns = length(z)
    if cache === nothing
        out = similar(lnϕw,ns)
    else
        tmp0 = vec(cache.result.derivs[2])
        out = @view tmp0[1:ns]
    end

    salt_lnϕ!(out,salt_mat(model),lnϕw,w,z)
    if cache isa ∂lnϕCache 
        lnϕz = @view lnϕx[1:ns]
        lnϕz .= out
    else
        lnϕz = out
    end
    return lnϕz,v,first_iter
end

function modified_lnϕ(wrapper::MeanIonicApproach, p, T, z, cache; phase = :unknown, vol0 = nothing)
    lnϕz,v,_ = tpd_lnϕ_and_v!(cache,wrapper,p,T,z,vol0,false,phase,nothing)
    return lnϕz,v
end

function tpd_input_composition(wrapper::MeanIonicApproach,p,T,z,lle,cache = TPDCache(wrapper,p,T,z))
    d_l,d_v,Hϕ = cache.scratch[1],cache.scratch[2],cache.phi_cache
    w = ion_compositions(wrapper,z)
    n = sum(w)
    logsumz = log(n)
    d,vl = tpd_lnϕ_and_v!(Hϕ,wrapper,p,T,z,nothing,false,:liquid)
    d_l .= d
    d_l .+= log.(z) .- logsumz
    
    lle && return copy(d_l),:liquid,vl
    d,vv = tpd_lnϕ_and_v!(Hϕ,wrapper,p,T,z,nothing,false,:vapour)
    d_v .= d
    d_v .+= log.(z) .- logsumz
    gr_l = dot(z,d_l)
    gr_v = dot(z,d_v)
    isnan(gr_v) && (gr_v = Inf*one(gr_v))
    if gr_l < gr_v
        return copy(d_l),:liquid,vl
    else
        return copy(d_v),:vapour,vv
    end
end

function ∂lnϕ∂P(wrapper::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(wrapper,p,T,z,Val{false}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(wrapper,p,T,z;phase,vol0,threaded))

    w = ion_compositions(wrapper,z)
    ∂lnϕi,_ = ∂lnϕ∂P(wrapper.model,p,T,w,cache;vol)
    S = salt_mat(model)
    return transpose(S)*∂lnϕi, vol
end

function ∂lnϕ∂T(wrapper::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(wrapper,p,T,z,Val{true}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(wrapper,p,T,z;phase,vol0,threaded))

    w = ion_compositions(wrapper,z)
    ∂lnϕi,_ = ∂lnϕ∂T(wrapper.model,p,T,w,cache;phase,vol0,threaded,vol)
    S = salt_mat(model)
    return transpose(S)*∂lnϕi, vol
end

function modified_gibbs(model::MeanIonicApproach,p,T,w,phase,vol)
    x = ion_compositions(model,w)
    return modified_gibbs(model.model,p,T,x,phase,vol)
end

export MeanIonicApproach
