"""
    isstable(model,p,T,z)::Bool

Stability of a fluid of composition `z` at pressure `p` and temperature `T`, at the volume root returned by
`volume(model,p,T,z)`. Returns `true` if the fluid is stable as one phase.

Checks, in order of cost:
 - mechanical stability: the isothermal compressibility is not negative.
 - diffusive stability: all eigenvalues of `∂²A/∂n²` are positive.
 - chemical stability: no trial phase has a Gibbs energy below the tangent plane at `z` (see [`chemical_stability`](@ref)).

A state inside a spinodal fails the first two checks. A state that passes them but fails the chemical check is
metastable: at these conditions it splits into more phases, which a flash (for example [`tp_flash`](@ref)) finds.

For checking (V,T,z) pairs, use `Clapeyron.VT_isstable(model,V,T,z)` instead.
"""
function isstable(model,p,T,z = SA[1.0])
    pp,TT,zz = ustrip(p,pressure),ustrip(T,temperature),uzstrip(model,z)
    V = volume(model,pp,TT,zz)
    return VT_isstable(model,V,TT,zz,false)
end

function VT_isstable(model,V,T,z = SA[1.0],check_v = true)
    TT,zz = ustrip(T,temperature),uzstrip(model,z)
    vv = uvstrip(model,V,z)
    VT_mechanical_stability(model,vv,TT,zz) || return false
    VT_diffusive_stability(model,vv,TT,zz) || return false
    VT_chemical_stability(model,vv,TT,zz,check_v) || return false
    return true
end

"""
    VT_mechanical_stability(model,V,T,z = SA[1.0])::Bool

Performs a mechanical stability for a (V,T,z) pair, returns `true/false`.
Checks if isothermal compressibility is not negative.


!!! note
    This function does not have a `p`,`T` counterpart, because if we calculate the volume via `volume(model,p,T,z)`, it will be, by definition, a mechanically stable phase.
"""
function VT_mechanical_stability(model,_V,_T,_z = SA[1.0])
    T,z = ustrip(_T,temperature),uzstrip(model,_z)
    V = uvstrip(model,_V,z)
    return VT_isothermal_compressibility(model,V,T,z) >= 0
end

"""
    VT_diffusive_stability(model,V,T,z)::Bool

Performs a diffusive stability for a (V,T,z) pair, returns `true/false`.
Checks if all eigenvalues of `∂²A/∂n²` are positive.
Returns `false` if the eos calculation failed. This normally occurs when evaluating on densities lower than the maximum density (given by `Clapeyron.lb_volume(model,T,z)`).
"""
function VT_diffusive_stability(model,_V,_T,_z = SA[1.0])
    λ = VT_diffusive_eigvalue(model,_V,_T,_z)
    !isfinite(λ) && (return false)
    return λ > 0
end

function VT_diffusive_eigvalue(model,_V,_T,_z = SA[1.0])
    T,z = ustrip(_T,temperature),uzstrip(model,_z)
    V = uvstrip(model,_V,z)
    ρᵢ = similar(z,Base.promote_eltype(V,z))
    ρᵢ .= z ./ V
    HΨ = Ψ_hessian(model,T,ρᵢ)
    if any(!isfinite,HΨ)
        return zero(eltype(HΨ))/zero(eltype(HΨ))
    end
    if length(model) == 1
        return HΨ[1,1]
    end
    return eigmin_ad(HΨ) # calculating just minimum eigenvalue more efficient than calculating all & finding min
end

"""
    diffusive_stability(model,p,T,z = SA[1.0];phase = :unknown,threaded = true,vol0 = nothing)

Performs a diffusive stability for a (V,T,z) pair, returns `true/false`.

    Checks if all eigenvalues of `∂²A/∂n²` are positive.

The keywords `phase`, `threaded` and `vol0` are passed to the [`Clapeyron.volume`](@ref) solver.

"""
function diffusive_stability(model,_p,_T,_z = SA[1.0];phase = :unknown,threaded = true,vol0 = nothing)
    T,z = ustrip(_T,temperature),uzstrip(model,_z)
    if unitful.is_pressure(p)   
        _vol0 = uvstrip(model,vol0,z)
        p = ustrip(_p,pressure)
        V = volume(model,p,T,z;phase,threaded,vol0 = _vol0)
    else
        V = uvstrip(model,_p,z)
    end
    return VT_diffusive_stability(model,V,T,z)
end

"""
    gibbs_duhem(model,V,T,z=[1.0])

Performs a Gibbs-Duhem check on the input conditions:

```
∑zᵢμᵢ - G ≈ 0
```
Where `G` is the total Gibbs energy `[J]`. It can help diagnose if a user-defined eos is consistent.

Returns |∑zᵢμᵢ - G|, ∑zᵢμᵢ and G at the specified conditions.
"""
function gibbs_duhem(model,_V,_T,_z=SA[1.0])
    T,z = ustrip(_T,temperature),uzstrip(model,_z)
    V = uvstrip(model,_V,z)
    μ = dot(z,Clapeyron.VT_chemical_potential(model,V,T,z))
    g = VT_gibbs_energy(model,V,T,z)
    return abs(μ-g),μ,g
end

"""
    ideal_consistency(model,V,T,z=[1.0])

Performs an ideal model consistency check:
```
∂a₀∂V + 1/V ≈ 0
```
Where `∂a₀∂V` is the derivative of `a_ideal` respect to `V`. It can help diagnose if a user-defined ideal model is consistent.

Return |∂a₀∂V + 1/V| at the specified conditions of volume `V`, of temperature `T`.

If the model is not an `IdealModel`, then `Clapeyron.idealmodel(model)` will be called to obtain the respective ideal model.
"""

function ideal_consistency(model,V,T,z =SA[1.0])
    id = idealmodel(model)
    if id === nothing || id === model
        f(∂V) = a_ideal(model,∂V,T,z)
        ∂f0∂V = Solvers.derivative(f,V)
        return abs(∂f0∂V + 1/V)
    else
        return ideal_consistency(id,V,T,z)
    end
end

"""
    VT_chemical_stability(model,V,T,z)::Bool

Performs a chemical stability check using the tangent plane distance criterion, using the [`tpd`](@ref) function.
"""
function VT_chemical_stability(model::EoSModel,_V,_T,_z,check_vol = true)
    T,z = ustrip(_T,temperature),uzstrip(model,_z)
    V = uvstrip(model,_V,z)
    if isone(length(z))
        return pure_chemical_instability(model,V/sum(z),T)
    end
    p = pressure(model,V,T,z)
    if check_vol
        Vx = volume(model,p,T,z)
        #we check first if the phase itself is stable, maybe there is another phase
        #with the same composition, but with a different volume, that is more stable.
        V ≈ Vx || return false
    end
    #the input volume corresponds to the most stable phase at that compsition.
    #proceed to tpd
    return chemical_stability(model,p,T,z)
end

"""
    chemical_stability(model,p,T,z)::Bool

Chemical (phase) stability of a fluid of composition `z` at pressure `p` and temperature `T`, by the tangent plane
distance criterion. Returns `true` if no trial phase has a Gibbs energy below the tangent plane at `z`, and stops at
the first trial phase that proves instability ([`tpd`](@ref) with `break_first = true`).

The trial phases are a finite set, so `true` means that none of them found a more stable state. To get the compositions
of the trial phases, use [`tpd`](@ref). A single component is always chemically stable.

If the second argument is a volume (a `Unitful` quantity), the test is done at the pressure of that volume, and it
fails if the volume is not the most stable root at that pressure (see [`VT_chemical_stability`](@ref)).
"""
function chemical_stability(model,_p,_T,_z)
    T,z = ustrip(_T,temperature),uzstrip(model,_z)
    if unitful_is_pressure(_p)
        p = ustrip(_p,pressure)
        length(model) == 1 && return true #there aren't other combinations of composition.
        comps,_,_,_ = tpd(model,p,T,z,break_first = true)
        return iszero(length(comps))
    else
        V = uvstrip(model,_p,z)
        return VT_chemical_stability(model,V,T,z,true)
    end
end

function pure_chemical_instability(model,_V,_T)
    T = ustrip(_T,temperature)
    V = uvstrip(model,_V,SA[1.0])
    Tc,_,_ = crit_pure(model)
    T >= Tc && return true
    psat,vl,vv = saturation_pressure(model,T)
    if isnan(psat)
        return false
    end
    if (vl < V < vv)
        return false
    else
        return true
    end
end

"""
    tangent_plane_distance(model,p,T,z,W,cache = nothing;
                                    phasew = :unknown,
                                    phasez = :unknown,
                                    volw0 = nothing,
                                    volz0 = nothing,
                                    modified = false)
                                    
                            
Calculates the tangent plane distance (TPD) between a bulk composition `z` and a trial composition `W`.
Negative TPD values mean that the that the bulk composition z is unstable and will split into (at least) two phases.
The arguments `volz0`,`volw0`,`phasew` and `phasez` are passed to the evaluation of their respective fugacity coefficients.
If the `modified` argument is set to `true`, then the modified formula is used, that uses mol numbers instead of mol fractions for the trial composition.
If the input amounts sum to one, then the modified TPD and the original TPD expression should give the same result.
``` 
"""
function tangent_plane_distance(model,p,T,z,W,cache = nothing;
                                phasew = :unknown,
                                phasez = :unknown,
                                volw0 = nothing,
                                volz0 = nothing,
                                modified = false)
    
    
    _lnϕw,_ = modified_lnϕ(model, p, T, W, cache; phase=phasew, vol0=volw0)
    if cache === nothing
        lnϕw = _lnϕw
    else
        lnϕw = copy(_lnϕw) #copy if a cache is used
    end
    lnϕz,_ = modified_lnϕ(model, p, T, z, cache; phase=phasez, vol0=volw0)
    ∑z = sum(z)
    if modified
        fx = 1.0 + @sum(W[i]*(log(W[i]) + lnϕw[i] - lnϕz[i] - log(z[i]/∑z) - 1.0))
    else
        ∑w = sum(W)
        fx = @sum(W[i]*(log(W[i]/∑w) + lnϕw[i] - lnϕz[i] - log(z[i]/∑z)))/∑w
    end
    return fx
end

export isstable
export VT_mechanical_stability, VT_diffusive_stability,VT_chemical_stability
export diffusive_stability, chemical_stability
export gibbs_duhem
