module ClapeyronSuperancillaries
import EoSSuperancillaries
import Clapeyron
const C = Clapeyron
const ES = EoSSuperancillaries
#(:PCSAFT,:PCPSAFT,:QPCPSAFT),
const SuperancPCSAFT = Union{C.PCSAFT,C.PCPSAFT,C.QPCPSAFT,C.pharmaPCSAFT,C.iPCSAFT}

function can_superanc(model::SuperancPCSAFT)
    val = true
    val = val & iszero(length(model.params.epsilon_assoc.values.values))
    if hasfield(typeof(model.params),:dipole)
        val = val & all(iszero,model.params.dipole.values)
    end
    return val
end

function Δσ(model,T)
    if model isa C.pharmaPCSAFT
        k = C.water08_k(model)
        if k > 0 
            return C.Δσh20(T)
        end
    end
    return zero(T)
end

function get_pcsaft_consts(model)
    m = model.params.segment.values[1]
    ϵ = model.params.epsilon.values[1]
    σ = model.params.sigma.values[1]
    return m,ϵ,σ
end

#=
function C.x0_sat_pure(model::SuperancPCSAFT,T,crit = nothing)
    if !can_superanc(model)
        if crit === nothing
            _,vl,vv = C.x0_sat_pure_virial(model,T)
            return vl,vv
        else
            _,vl,vv = C.x0_sat_pure_crit(model,T,crit)
            return vl,vv
        end
    end
    m,ϵ,σ = get_pcsaft_consts(model)
    σ += Δσ(model,T)
    T̃ = T/ϵ
    θ,status = ES.pcsaft_theta(T̃,m)
    if status == :over_Tmax
        return θ,θ
    elseif status == :nonfinite
        nan = zero(θ)/zero(θ)
        return nan,nan
    elseif status == :below_Tmin
        #WARNING: this is really wrong in Float64 arithmetic, but helps in extended precision
        T0 = ES.pcsaft_tc(m,ϵ)*exp(-2.20078778)*m^0.37627892
        ρ̃l,ρ̃v = ES.pcsaft_rhosat_reduced(zero(T),m)
        N_Aσ3 = C.N_A*σ*σ*σ
        vli,vvi = N_Aσ3/ρ̃l,N_Aσ3/ρ̃v
        pii = C.pressure(model,vvi,T0)
        dpdT = C.dpdT_saturation(model,vvi,vli,T0)
        dTinvdlnp = -pii/(dpdT*T*T)
        Δlnp = (1/T - 1/T0)/dTinvdlnp
        p = exp(Δlnp)*pii
        return vli, C.Rgas(model)*T/p

    elseif status != :inrange #segment diameter over 64, weird but we should still offer an initial point.
        if crit === nothing
            _,vl,vv = C.x0_sat_pure_virial(model,T)
            return vl,vv
        else
            _,vl,vv = C.x0_sat_pure_crit(model,T,crit)
            return vl,vv
        end
    else
        ρ̃l,ρ̃v = ES.pcsaft_rhosat_reduced(θ,m)
        N_Aσ3 = C.N_A*σ*σ*σ
        return N_Aσ3/ρ̃l,N_Aσ3/ρ̃v
    end
end
=#
struct SuperAncPCSAFTViaEoSAncillaries end

function C.SuperAncillaries.data(model::SuperancPCSAFT,::typeof(C.saturation_pressure))
    valid = can_superanc(model)
    return SuperAncPCSAFTViaEoSAncillaries(),valid
end
 
function C.SuperAncillaries.saturation_pressure(model::SuperancPCSAFT,T,method::C.SuperAncSaturation)
    m,ϵ,σ = get_pcsaft_consts(model)
    σ += Δσ(model,T)
    vl,vv = ES.pcsaft_vsat(T,m,ϵ,σ)
    p = C.pressure(model,vv,T)

    if model isa C.iPCSAFT
        c = model.params.v_shift.values[1]
        vl += c
        vv += c
    end
    return p,vl,vv
end

function __init__()
    C.use_superancillaries!(true)
end

end #module
