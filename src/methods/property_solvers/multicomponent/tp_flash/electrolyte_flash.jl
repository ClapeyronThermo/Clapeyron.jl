#explicit-solvent electrolytes keep their own procedure, which solves the split together with the electrostatic potential
tp_flash_impl(model::ESElectrolyteModel, p, T, z, method::MichelsenTPFlash) = tp_flash_impl_michelsen(model, p, T, z, method)

function tp_flash_michelsen(model_full::ESElectrolyteModel, p, T, z_full, method = MichelsenTPFlash(), reduced = false, equilibrium = method.equilibrium, cache = nothing)
    K0 = method.K0
    x0 = method.x0
    y0 = method.y0
    vol0 = method.v0
    K_tol = method.K_tol
    itss = michelsen_itss(method)
    nacc = method.nacc
    second_order = hasfield(typeof(method), :second_order) ? method.second_order : false
    use_opt_solver = michelsen_use_opt_solver(method)
    verbose = method.verbose
    non_inx_list = method.noncondensables
    non_iny_list = method.nonvolatiles

    Z = model_full.charge
    model_components = component_list(model_full)
    #ions = model_components[Z.!=0]

    if !reduced
        model, z_nonzero = index_reduction(model_full, z_full)
    else
        model, z_nonzero = model_full, fill(true, length(model_full))
    end
    z = z_full[z_nonzero]

    if is_vle(equilibrium) || is_unknown(equilibrium)
        phasex, phasey = :liquid, :vapour
    elseif is_lle(equilibrium)
        phasex, phasey = :liquid, :liquid
    end

    # Setting the initial guesses for volumes
    vol0 === nothing && (vol0 = (nothing, nothing))
    volx, voly = vol0

    # constructing non-in-x list
    model_components = component_list(model)
    non_inx = comps_in_equilibria(model_components, non_inx_list)
    non_inx .= (!).(non_inx)
    # constructing non-in-y list
    non_iny = comps_in_equilibria(model_components, non_iny_list)
    non_iny .= (!).(non_iny)

    non_inw = (non_inx, non_iny)
    phases = (phasex, phasey)

    # components that are allowed to be in two phases
    in_equilibria = @. !non_inx & !non_iny

    if reduced && any(iszero, z)
        for i in eachindex(z)
            if iszero(z[i])
                in_equilibria[i] = false
            end
        end
    end

    # Computing the initial guess for the K vector
    TT = Base.promote_eltype(model, p, T, z)
    x = similar(z, TT)
    y = similar(z, TT)
    x .= z
    y .= z
    K, lnK = similar(x), similar(x)
    K̄, lnK̄ = similar(x), similar(x)
    #RR holds a reference to K̄, z, non_inx and non_iny. K̄ must always be updated in-place.
    RR = RachfordRice.RachfordRiceResidual(K̄, z, non_inx, non_iny)
    dlnϕ_cache = cache === nothing ? ∂lnϕ_cache(model, p, T, x, Val{false}()) : cache
    _0, _1 = zero(TT), one(TT)
    if !isnothing(K0)
        #K0 should be the same size as the input model
        check_arraysize(model_full, K0)
        K .= @view K0[z_nonzero]
        lnK .= log.(K)
        verbose && @info "K0 already provided"
    elseif !isnothing(x0) && !isnothing(y0)
        check_arraysize(model_full, x0)
        check_arraysize(model_full, y0)
        x .= @view(x0[z_nonzero])
        y .= @view(y0[z_nonzero])
        x ./= sum(x)
        y ./= sum(y)
        lnK .= log.(y ./ x)
        lnK, volx, voly, _ = update_K!(lnK, model, p, T, x, y, z, nothing, (volx, voly), phases, non_inw, dlnϕ_cache)
        K .= exp.(lnK)
        verbose && @info "x0,y0 provided, calculating K0 via Clapeyron.update_K!"
    elseif is_vle(equilibrium) || is_unknown(equilibrium)
        # VLE Correlation for K
        verbose && @info "K0 calculated via pure VLE correlation"
        tp_flash_K0!(K, model, p, T, z, dlnϕ_cache)
        #if we can't predict K, we use lle
        if is_unknown(equilibrium)
            Kmin, Kmax = extrema(K)
            if Kmin > 1 || Kmax < 1
                verbose && @info "VLE correlation falied, trying LLE initial point."
                K_lle = K0_lle_init(model, p, T, z, TPDCache(model, p, T, z, dlnϕ_cache); reduced)
                if any(!isone, K_lle) #only use LLE result if actually exists
                    K .= K_lle
                end
                lnK .= log.(K)
                phasey = :liquid
                phases = (:liquid, :liquid)
            end
        end
        lnK .= log.(K)
        # volx,voly = NaN*_1,NaN*_1
    else
        verbose && @info "K0 calculated via LLE initial point (tpd)"
        K .= K0_lle_init(model, p, T, z, TPDCache(model, p, T, z, dlnϕ_cache); reduced)
        lnK .= log.(K)
        phasey = :liquid
        phases = (:liquid, :liquid)
    end
    _1 = one(eltype(K))
    # Initial guess for phase split
    ψ = -dot(Z, lnK)/sum(abs, Z)

    #=
    notation:
    K = ϕx/ϕy
    K̄ = K.*exp.(Z.*ψ) = y/x
    =#

    K̄ .= K .* exp.(Z .* ψ)
    lnK̄ .= log.(K̄)
    β_result = rachfordrice(RR; K_tol, verbose)
    β = β_result.V
    status = β_result.status
    status0 = status
    #=TODO:
    there is a method used in TREND that tries to obtain adequate values of K
    in the case of incorrect initialization.
    =#
    # Stage 1: Successive Substitution
    verbose && @info "initial vapour fraction = $β"
    verbose && @info "ψ(K0) = $ψ"
    verbose && status != RREq && @info "initial point is single-phase (does not satisfy Rachford-Rice constraints). Exiting early"

    error_lnK = _1
    it = 0
    itacc = 0
    if nacc != 0
        lnK3, lnK4, lnK5, K_dem, lnK_dem, K̄_dem = similar(lnK), similar(lnK), similar(lnK), similar(lnK), similar(lnK), similar(lnK)
        x_dem, y_dem = similar(x), similar(y)
    else
        lnK3, lnK4, lnK5, K_dem, lnK_dem, K̄_dem = lnK, lnK, lnK, lnK, lnK, lnK
        x_dem, y_dem = x, y
    end

    lnK̄_old = similar(lnK)
    β_old = typemax(TT)
    gibbs = one(_1)
    gibbs_dem = one(_1)
    vcache = Ref((_1, _1))

    verbose && @info "_____________________________________________________________________________________
      iter  status     β                error(lnK̄)       K̄"
    while (error_lnK > K_tol || abs(β_old-β) > 1e-9) && it < itss && status in (RREq, RRLiquid, RRVapour)
        it += 1
        itacc += 1
        lnK̄_old .= lnK̄
        β_old = β

        x, y = update_rr!(x, y, RR, β_result)

        # Updating K's
        lnK, volx, voly, gibbs = update_K!(lnK, model, p, T, x, y, z, β, (volx, voly), phases, non_inw, dlnϕ_cache)
        vcache[] = (volx, voly)
        gibbs += β*ψ*dot(x, Z)

        # acceleration step
        if itacc == (nacc - 2)
            lnK3 .= lnK
        elseif itacc == (nacc - 1)
            lnK4 .= lnK
        elseif itacc == nacc
            itacc = 0
            lnK5 .= lnK
            # acceleration using DEM (1 eigenvalues)
            lnK_dem = dem!(lnK_dem, lnK5, lnK4, lnK3)
            K_dem .= exp.(lnK_dem)
            RR_dem = RachfordRice.RachfordRiceResidual(K̄_dem, z, non_inx, non_iny)
            β_dem, ψ_dem = ion_rachfordrice(RR_dem, K_dem, z, Z, K̄_dem; β0 = β, ψ0 = ψ, verbose = verbose)
            K̄_dem .= K_dem .* exp.(Z .* ψ_dem)
            x_dem, y_dem = update_rr!(x_dem, y_dem, RR_dem, RachfordRiceResult(β_dem))
            lnK_dem, volx_dem, voly_dem, gibbs_dem = update_K!(lnK_dem, model, p, T, x_dem, y_dem, z, β_dem, (volx, voly), phases, non_inw, dlnϕ_cache)
            #add effect of electroneutrality condition on Gibbs energy
            gibbs_dem += β_dem*ψ_dem*dot(x_dem, Z)
            # only accelerate if the Gibbs energy is reduced
            if gibbs_dem < gibbs
                lnK .= lnK_dem
                volx = _1 * volx_dem
                voly = _1 * voly_dem
                vcache[] = (volx, voly)
                β = _1 * β_dem
                ψ = _1 * ψ_dem
            end
        end

        K .= exp.(lnK)
        β, ψ = ion_rachfordrice(RR, K, z, Z, K̄; β0 = β, ψ0 = ψ, verbose = verbose)
        β_result = RachfordRiceResult(β)

        lnK̄ .= lnK .+ Z .* ψ
        K̄ .= exp.(lnK̄) #in-place: RR holds a reference to K̄
        status = RachfordRice.rr_status(RR; K_tol)

        verbose && @info "$(__pad_val(it,4))  $(__pad_val(status,10)) $(__pad_val(β,16)) $(__pad_val(error_lnK,16)) $(repr(K̄,context = :compact => true))"

        # Computing error
        # error_lnK = sum((lnK .- lnK_old).^2)
        error_lnK = dnorm(@view(lnK̄[in_equilibria]), @view(lnK̄_old[in_equilibria]), 1)
    end

    verbose && it > 0 && @info "$it SS iterations done, error(lnK̄) = $error_lnK"

    if it > 0 && !isnan(β)
        # single composition update with the (possibly projected) β
        x, y = update_rr!(x, y, RR, β_result)
    end

    # Stage 2: Minimization of Gibbs energy
    if error_lnK > K_tol && it == itss && status == RREq && use_opt_solver
        verbose && @info "$it error(lnK) > $K_tol, solving via non-linear system"
        nx = similar(K)
        ny = similar(K)
        ny_var_and_ψ0 = similar(K, count(in_equilibria)+1)
        ny_var_and_ψ0[1:(end - 1)] .= @view(y[in_equilibria]) .* β
        ny_var_and_ψ0[end] = ψ
        update_nxy!(nx, ny, @view(ny_var_and_ψ0[1:(end - 1)]), z, non_inx, non_iny)
        in_eq = (in_equilibria, non_inx, non_iny)
        caches = (nx, ny, vcache, dlnϕ_cache, in_eq, phases)
        flash_obj = michelsen_optimization_obj(model, p, T, z, caches)
        ub = similar(ny_var_and_ψ0)
        ub[1:(end - 1)] .= @view z[in_equilibria]
        lb = similar(ny_var_and_ψ0)
        lb .= 0
        #ψmin,ψmax = bound_electrochemical_potential(K,Z)
        lb[end] = -Inf
        ub[end] = Inf

        opt_options = OptimizationOptions(
            f_abstol = 0.0, f_reltol = 0.0,
            x_abstol = 0.0, x_reltol = 0.0,   # don't let tiny steps "succeed". specially important on BFGS
            g_abstol = 1e-8, g_reltol = K_tol, #instead, we stop with the gradient norm criteria.
            maxiter = 100)
        if second_order
            sol = Solvers.optimize(flash_obj, ny_var_and_ψ0, LineSearch(Newton2(ny_var_and_ψ0), Solvers.BoundedLineSearch(lb, ub)), opt_options)
        else
            sol = Solvers.optimize(flash_obj, ny_var_and_ψ0, LineSearch(Solvers.BFGS(), Solvers.BoundedLineSearch(lb, ub)), opt_options)
        end
        ny_var_and_ψ = Solvers.x_sol(sol)
        ny_var = @view ny_var_and_ψ[1:(end - 1)]
        ψ = ny_var_and_ψ[end]
        update_nxy!(nx, ny, ny_var, z, non_inx, non_iny)
        x .= nx ./ sum(nx)
        y .= ny ./ sum(ny)
        K̄ .= y ./ x
        β_result = rachfordrice(RR; verbose, K_tol)
        β = β_result.V
    end
    verbose &&
        @info "_____________________________________________________________________________________
      Final K̄ values:        $K̄
      Final vapour fraction: $β
      Final value of ψ:      $ψ

"

    status = RachfordRice.rr_status(RR; K_tol)
    final_status = status
    verbose && status != RREq && @info "result is single-phase (does not satisfy Rachford-Rice constraints)."

    vx, vy = vcache[]
    #@show vx,vy
    #maybe azeotrope, do nothing in this case
    if abs(vx - vy) > sqrt(max(abs(vx), abs(vy))) && status != RREq
        verbose && @info "trivial result but different volumes (maybe azeotrope?)"
        final_status = RREq
    elseif status == RRTrivial
        verbose && @info "procedure converged to trivial K-values, checking initial conditions to see if resulting phase is liquid or vapour."
        status0 == RRLiquid && (final_status = RRLiquid)
        status0 == RRVapour && (final_status = RRVapour)
    elseif status == RREq && β <= eps(eltype(β))
        final_status = RRLiquid
    elseif status == RREq && β >= one(β) - eps(eltype(β))
        final_status = RRVapour
    elseif !material_balance_rr_converged((x, y), z, β) #material balance failed
        verbose && @info "material balance failed."
        final_status = RRFailure
    end

    verbose && final_status == RRLiquid && @info "procedure converged to a single liquid phase."
    verbose && final_status == RRVapour && @info "procedure converged to a single vapour phase."

    if final_status != RREq
        _0 = zero(eltype(x))
        _1 = one(eltype(x))
        if final_status == RRLiquid
            β = _0
            x .= z
            vx = volume(model, p, T, z, phase = :liquid, vol0 = vx)
            if status == RRTrivial
                y .= z
                vy = vx
            end
        elseif final_status == RRVapour
            β = _1
            y .= z
            vy = volume(model, p, T, z, phase = :vapour, vol0 = vy)
            if status == RRTrivial
                x .= z
                vx = vy
            end
        elseif final_status == RRFailure
            #TODO: how do we decide a phase here? couldn't find a combination of EoS + conditions that reach this.
            #if !_is_positive(@view(K[in_equilibria]))
            β = _0/_0
            vz = _0/_0
            x .= z
            y .= z
            vx, vy = vz, vz
        end
    end

    if !reduced
        x = index_expansion(x, z_nonzero)
        y = index_expansion(y, z_nonzero)
    end
    tp_flash_lle = is_liquid(phasex) && is_liquid(phasey)
    return x, y, β, (vx, vy), tp_flash_lle
end

function bound_electrochemical_potential(K, Z)
    TT = eltype(K)
    ψmin, ψmax = TT(Inf), TT(-Inf)
    for i in eachindex(K)
        Zi = Z[i]
        ψ = -log(K[i])/Zi
        if ψ <= ψmin && Zi != 0
            ψmin = ψ
        end

        if ψ >= ψmax && Zi != 0
            ψmax = ψ
        end
    end
    return ψmin, ψmax
end

function rachford_rice_donnan(x, K, z, Z)
    β = x[1]
    ψ = x[2]
    F1 = zero(Base.promote_eltype(K, z))
    F2 = zero(Base.promote_eltype(K, z))
    for i in eachindex(Z)
        Zi, zi = Z[i], z[i]
        K̄i = K[i]*exp(Zi*ψ)
        F1 += zi*(1 - K̄i)/(1 + β*(K̄i - 1)) #rachford rice
        if Zi != 0
            F2 += zi*Zi/(1 + β*(K̄i - 1)) #electroneutrality of phase x
        end
    end
    return SVector((F1, F2))
end

#RR must be a RachfordRiceResidual built on K̄ (RR holds K̄, z, non_inx and non_iny)
function ion_rachfordrice(RR::RachfordRice.RachfordRiceResidual, K, z, Z, K̄ = similar(K); β0 = nothing, ψ0 = nothing, verbose = false)
    # Function to solve Rachdord-Rice mass balance
    K̄ .= K .* exp.(Z .* ψ0)
    status = RachfordRice.rr_status(RR)
    if status == RREq
        x0 = SVector(Base.promote(β0, ψ0))
        ff(F, x) = rachford_rice_donnan(x, K, z, Z)
        results = Solvers.nlsolve(ff, x0)
        sol = Clapeyron.Solvers.x_sol(results)
        β_sol = sol[1]
        ψ_sol = sol[2]
        return SVector(Base.promote(β_sol, ψ_sol))
    else
        _0 = zero(Base.promote_eltype(β0, ψ0))
        nan = _0/_0
        return SVector(nan, nan)
    end
end

function michelsen_optimization_of!(g, H, model::ESElectrolyteModel, p, T, z, caches, ny_var_and_ψ, gz)
    ny_var = @view ny_var_and_ψ[1:(end - 1)]
    ψ = ny_var_and_ψ[end]
    second_order = !isnothing(H)
    nx, ny, vcache, lnϕ_cache, in_eq, phases = caches
    in_equilibria, non_inx, non_iny = in_eq
    phasex, phasey = phases
    volx, voly = vcache[]
    Z = component_charges(model)
    update_nxy!(nx, ny, ny_var, z, non_inx, non_iny)
    nxsum = sum(nx)
    nysum = sum(ny)
    nx .= nx ./ nxsum
    ny .= ny ./ nysum
    x = nx
    y = ny
    f = zero(eltype(ny_var))
    f -= gz
    !isnothing(g) && (g .= 0)
    _Z = @view(Z[in_equilibria])
    if second_order
        lnϕx, ∂lnϕ∂nx, ∂lnϕ∂Px, volx = ∂lnϕ∂n∂P(model, p, T, x, lnϕ_cache; phase = phasex, vol0 = volx)
        ∂x, ∂2x = lnϕx, ∂lnϕ∂nx
        ∂2x .-= 1
        ∂2x ./= nxsum
        for i in axes(∂2x, 1)
            ∂2x[i, i] += 1/(nxsum*x[i])
            ∂x[i] += log(x[i])
            non_inx[i] && (∂x[i] = 0)
        end

        H .= 0
        _∂2x = @view ∂2x[in_equilibria, in_equilibria]
        H[1:(end - 1), 1:(end - 1)] .= _∂2x
        H[end, 1:(end - 1)] .= 0.0 .- _Z
        H[1:(end - 1), end] .= 0.0 .- _Z

        if !isnothing(g)
            gny = @view g[1:(end - 1)]
            _∂x = @view ∂x[in_equilibria]
            gny .= _∂x
            gny .+= _Z .* ψ
            g[end] = nxsum*dot(x, Z)
        end

        f += nxsum*dot(∂x, x)

        lnϕy, ∂lnϕ∂ny, ∂lnϕ∂Py, voly = ∂lnϕ∂n∂P(model, p, T, y, lnϕ_cache; phase = phasey, vol0 = voly)
        ∂y, ∂2y = lnϕy, ∂lnϕ∂ny
        ∂2y .-= 1
        ∂2y ./= nysum
        for i in axes(∂2y, 1)
            ∂2y[i, i] += 1/(nysum*y[i])
            ∂y[i] += log(y[i])
            non_iny[i] && (∂y[i] = 0)
        end
        _∂2y = @view ∂2y[in_equilibria, in_equilibria]
        H[1:(end - 1), 1:(end - 1)] .+= _∂2y

        if !isnothing(g)
            gny = @view g[1:(end - 1)]
            _∂y = @view ∂y[in_equilibria]
            gny .-= _∂y
            gny .*= -1
        end

        f += nysum*dot(∂y, y) + ψ*nxsum*dot(x, Z)
    else
        ∂x, volx = lnϕ(model, p, T, x, lnϕ_cache; phase = phasex, vol0 = volx)
        for i in axes(∂x, 1)
            ∂x[i] += log(x[i])
            non_inx[i] && (∂x[i] = 0)
        end

        if !isnothing(g)
            gny = @view g[1:(end - 1)]
            _∂x = @view ∂x[in_equilibria]
            gny .= 0 .- _∂x
            g[end] = nxsum*dot(x, Z)
        end

        f += nxsum*dot(∂x, x)
        ∂y, voly = lnϕ(model, p, T, y, lnϕ_cache; phase = phasey, vol0 = voly)
        for i in axes(∂y, 1)
            ∂y[i] += log(y[i])
            non_iny[i] && (∂y[i] = 0)
        end

        if !isnothing(g)
            gny = @view g[1:(end - 1)]
            _∂y = @view ∂y[in_equilibria]
            gny .+= _∂y
            gny .-= ψ .* _Z
            #g[end] = nysum*dot(Z,y)
        end
        f += nysum*dot(∂y, y) + ψ*nxsum*dot(x, Z)
    end
    vcache[] = (volx, voly)
    return f
end

#=
f = phi*sum(Z*(z - ny)) = phi*dot(Z,z) - phi*dot(Z,ny)
dfdny  = -Z .* phi
dfdphi = dot(Z,nx) = Z*(z - ny)
d2fdphidny = -Z
=#
