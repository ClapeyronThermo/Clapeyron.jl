module ClapeyronSuperancillaries
import EoSSuperancillaries
import Clapeyron
const C = Clapeyron
const ES = EoSSuperancillaries
#(:PCSAFT,:PCPSAFT,:QPCPSAFT),
const SuperancPCSAFT = Union{C.PCSAFT, C.PCPSAFT, C.QPCPSAFT, C.pharmaPCSAFT, C.iPCSAFT}

function can_superanc(model::SuperancPCSAFT)
    val = true
    val = val & iszero(length(model.params.epsilon_assoc.values.values))
    if hasfield(typeof(model.params), :dipole)
        val = val & all(iszero, model.params.dipole.values)
    end
    return val
end

pcsaft_translation(model) = zero(eltype(model))
pcsaft_translation(model::C.iPCSAFT) = model.params.v_shift.values[1]

function Δσ(model, T)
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
    return m, ϵ, σ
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

C.SuperAncillaries.data(model::SuperancPCSAFT, ::typeof(C.saturation_pressure)) = SuperAncPCSAFTViaEoSAncillaries(), can_superanc(model)

function C.SuperAncillaries.saturation_pressure(model::SuperancPCSAFT, T, method::C.SuperAncSaturation)
    m, ϵ, σ = get_pcsaft_consts(model)
    σ += Δσ(model, T)
    T̃ = T/ϵ
    θ, status = ES.pcsaft_theta(T̃, m)
    if status !== :inrange
        nan = oftype(θ, NaN)
        return nan, nan, nan
    end
    c = pcsaft_translation(model)
    ρ̃l, ρ̃v = ES.pcsaft_rhosat_reduced(θ, m)
    N_Aσ3 = C.N_A*σ*σ*σ
    vl, vv = N_Aσ3/ρ̃l + c, N_Aσ3/ρ̃v + c
    p = C.pressure(model, vv, T)
    return p, vl, vv
end

function C.SuperAncillaries.saturation_temperature(model::SuperancPCSAFT, p, method::C.SuperAncSaturation)
    m, ϵ, σ0 = get_pcsaft_consts(model)
    m⁻¹ = 1/m

    tc_anc, rhoc_anc = C.SuperAncillaries.data(model, C.crit_pure)
    ρ̃c = C.Solvers.cheb_eval(rhoc_anc, m⁻¹)
    T̃c = C.Solvers.cheb_eval(tc_anc, m⁻¹)

    #the segment diameter correction is temperature dependent, evaluate it at the critical temperature
    Tc = T̃c*ϵ
    σ = σ0 + Δσ(model, Tc)
    N_Aσ3 = C.N_A*σ*σ*σ

    c = pcsaft_translation(model)
    vc = N_Aσ3/ρ̃c
    Pc = C.pressure(model, vc - c, Tc)
    nan = oftype(Pc, NaN)
    Pc < p && return nan, nan, nan

    T̃min = T̃c*exp(-2.20078778)*m⁻¹^-0.37627892
    Tlo = T̃min*ϵ
    ρ̃l_lo = ES._pcsaft_rholsat(zero(Pc), m⁻¹)
    vl_lo = N_Aσ3/ρ̃l_lo
    plo = C.pressure(model, vl_lo - c, Tlo)
    plo > p && return nan, nan, nan
    ps = N_Aσ3/(C.Rgas(model)*ϵ)
    p̄ = p*ps

    #solve: find theta such as pressure(model,superancillary(v),T) == p_obj
    function f0(θ)
        ρ̃vi = ES._pcsaft_rhovsat(θ, m⁻¹)
        vli = N_Aσ3/ρ̃vi
        T̃i = T̃min + θ*(T̃c - T̃min)
        Ti = T̃i*ϵ
        p̄_i = C.pressure(model, vli - c, Ti)*ps
        return p̄ - p̄_i
    end

    _0 = zero(p̄)

    prob = C.Roots.ZeroProblem(f0, _0, one(_0))
    θ_sol = C.Roots.solve(prob)
    ρ̃l, ρ̃v = ES.pcsaft_rhosat_reduced(θ_sol, m)
    vl, vv = N_Aσ3/ρ̃l, N_Aσ3/ρ̃v
    T̃ = T̃min + θ_sol*(T̃c - T̃min)
    T = T̃*ϵ
    return T, vl - c, vv - c
end

end #module
