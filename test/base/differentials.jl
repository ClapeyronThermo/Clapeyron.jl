@printline

struct TestModel <: EoSModel end
Clapeyron.idealmodel(::TestModel) = BasicIdeal()
function Clapeyron.eos_impl(model::TestModel,V,T,z)
    z_part = 1*z[1] + 2*z[2]+3*z[3]
    v_part = log(V)
    T_part = T^6
    vt_part = V*T*V*T
    return vt_part+T_part+v_part+z_part
end

function Clapeyron.∂f∂V(model::TestModel,V,T,z::AbstractVector)
    f(v) = eos(model,v,T,z)
    return Clapeyron.Solvers.derivative(f,V)
end

∂f∂T_analytical(model::TestModel,V,T,z) =6*T^5 +2*T*V*V
∂f∂V_analytical(model::TestModel,V,T,z) =1/V +2*V*T*T
∂2f∂T2_analytical(model::TestModel,V,T,z) =5*6*T^4 +2*V*V
∂2f∂V2_analytical(model::TestModel,V,T,z) =-1/(V*V) +2*T*T
∂2f∂V∂T_analytical(model::TestModel,V,T,z) =4*V*T
∂3f∂V3_analytical(model::TestModel,V,T,z) =2/(V*V*V)
∂3f∂V2∂T_analytical(model::TestModel,V,T,z) = 4*T
∂3f∂V∂T2_analytical(model::TestModel,V,T,z) = 4*V

@testset verbose = true "Differentials" begin
    
    @testset "Helmholtz bulk differentials" begin
        model = TestModel()
        T = 500*rand()
        V = 10*rand()
        z = rand(3)
        f = Clapeyron.eos(model,V,T,z)
        v = ∂f∂V_analytical(model,V,T,z)
        t = ∂f∂T_analytical(model,V,T,z)
        vv = ∂2f∂V2_analytical(model,V,T,z)
        vt = ∂2f∂V∂T_analytical(model,V,T,z)
        tt = ∂2f∂T2_analytical(model,V,T,z)
        vvv = ∂3f∂V3_analytical(model,V,T,z)

        df = [v,t]
        d2f = [vv vt;vt tt]
        p = -v
        pv = -vv
        pvv = -vvv
        pt = -vt
        dp = [pv,pt]
        pvt = -∂3f∂V2∂T_analytical(model,V,T,z)
        ptt = -∂3f∂V∂T2_analytical(model,V,T,z)
        d2p = [pvv pvt;pvt ptt]

        @testset "first order" begin
            @test Clapeyron.∂f∂T(model,V,T,z) ≈ t
            @test Clapeyron.∂f∂V(model,V,T,z) ≈ v
            df1 = Clapeyron.∂f(model,V,T,z)
            @test df1[2] ≈ f
            @test df1[1][1] ≈  v
            @test df1[1][2] ≈  t
        end

        @testset "second order" begin
            pdp = Clapeyron.p∂p∂V(model,V,T,z)
            @test pdp[1] ≈ -v
            @test pdp[2] ≈ -vv
            h = Clapeyron.f_hess(model,V,T,z)
            @test all(h .≈ d2f)
            ddf = Clapeyron.∂2f(model,V,T,z)
            @test ddf[3] ≈ f
            @test all(ddf[2] .≈ df)
            @test all(ddf[1] .≈ d2f)
        end

        @testset "third order" begin
            dddf = Clapeyron.p∂p∂2p(model,V,T,z)
            @test dddf[2] ≈ -vv
            @test dddf[3] ≈ -vvv

            ddp = Clapeyron.∂2p(model,V,T,z)
            @test ddp[3] ≈ p
            @test all(ddp[2] .≈ dp)
            @test all(ddp[1] .≈ d2p)
        end
    end


    @testset "Activity model differentials" begin
        #acetone-cloroform
        model_ge = VanLaar_GE(-0.8643,-0.5899) 
        model_gamma = VanLaar_lngamma(-0.8643,-0.5899)

        T = 300.0
        A12 = -0.8643 + 1e-5/T
        A21 = -0.5899 + 2e-5/T
        RT = Clapeyron.Rgas()*T
        zz = [0.4,1.6]
        n1, n2 = zz[1], zz[2]
        ax  = A12*n1 + A21*n2
        lnγ_exact = [A12*(A21*n2/ax)^2,A21*(A12*n1/ax)^2]
        gE_exact = RT*(A12*A21*n1*n2) / ax

        #∂lnγ/∂n
        pref = 2*A12^2*A21^2/ax^3
        ∂lnγ∂n_exact = pref * [ -n2^2   n1*n2 ;
                        n1*n2  -n1^2 ]

        #∂lnγ/∂T
        dA12dT = -1e-5/T^2
        dA21dT = -2e-5/T^2

        ∂lnγ∂T_exact = [ n2^2*A21*(-dA12dT*n1*A12*A21 + dA12dT*n2*A21^2 + 2*dA21dT*n1*A12^2)/ax^3,
                n1^2*A12*( 2*dA12dT*n2*A21^2 + dA21dT*n1*A12^2 - dA21dT*n2*A12*A21)/ax^3 ]


        cache1 = Clapeyron.∂lnϕ_cache(model_gamma,0.0,300.0,[0.4,1.6],Val(false))
        cache2 = Clapeyron.∂lnϕ_cache(model_gamma,0.0,300.0,[0.4,1.6],Val(true))
        cache3 = zeros(Float64,2)
        cache4 = Clapeyron.∂lnϕ_cache(model_ge,0.0,300.0,[0.4,1.6],Val(false)) #mainly to test errors
    
        #G_E
        g_E1 = Clapeyron.excess_gibbs_free_energy(model_ge,0.0,300.0,[0.4,1.6])
        g_E2 = Clapeyron.excess_gibbs_free_energy(model_gamma,0.0,300.0,[0.4,1.6])
        @test g_E1 ≈ g_E2 rtol = 1E-6
        @test g_E1 ≈ gE_exact rtol = 1E-6

        #lnγ
        lnγ1 = Clapeyron.lnγ(model_ge,0.0,300.0,[0.4,1.6])
        lnγ2 = Clapeyron.lnγ(model_gamma,0.0,300.0,[0.4,1.6])

        lnγ1 = Clapeyron.lnγ(model_ge,0.0,300.0,[0.4,1.6],cache1) |> deepcopy
        lnγ2 = Clapeyron.lnγ(model_gamma,0.0,300.0,[0.4,1.6],cache1) |> deepcopy

        lnγ1 = Clapeyron.lnγ(model_ge,0.0,300.0,[0.4,1.6],cache2) |> deepcopy
        lnγ2 = Clapeyron.lnγ(model_gamma,0.0,300.0,[0.4,1.6],cache2) |> deepcopy
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6

        lnγ1 = Clapeyron.lnγ(model_ge,0.0,300.0,[0.4,1.6],cache3) |> deepcopy
        lnγ2 = Clapeyron.lnγ(model_gamma,0.0,300.0,[0.4,1.6],cache3) |> deepcopy
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6

        #∂lnγ∂n
        g_E1,lnγ1,∂lnγ∂n1 = Clapeyron.∂lnγ∂n(model_ge,0.0,300.0,[0.4,1.6])
        g_E2,lnγ2,∂lnγ∂n2 = Clapeyron.∂lnγ∂n(model_gamma,0.0,300.0,[0.4,1.6])
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6
        @test g_E1 ≈ g_E2 rtol = 1E-6
        @test g_E1 ≈ gE_exact rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n2 rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n_exact rtol = 1E-6

        g_E1,_lnγ1,_∂lnγ∂n1 = Clapeyron.∂lnγ∂n(model_ge,0.0,300.0,[0.4,1.6],cache1)
        lnγ1,∂lnγ∂n1 = deepcopy(_lnγ1),deepcopy(_∂lnγ∂n1)
        g_E2,lnγ2,∂lnγ∂n2 = Clapeyron.∂lnγ∂n(model_gamma,0.0,300.0,[0.4,1.6],cache1)
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6
        @test g_E1 ≈ g_E2 rtol = 1E-6
        @test g_E1 ≈ gE_exact rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n2 rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n_exact rtol = 1E-6

        g_E1,_lnγ1,_∂lnγ∂n1 = Clapeyron.∂lnγ∂n(model_ge,0.0,300.0,[0.4,1.6],cache2)
        lnγ1,∂lnγ∂n1 = deepcopy(_lnγ1),deepcopy(_∂lnγ∂n1)
        g_E2,lnγ2,∂lnγ∂n2 = Clapeyron.∂lnγ∂n(model_gamma,0.0,300.0,[0.4,1.6],cache2)
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6
        @test g_E1 ≈ g_E2 rtol = 1E-6
        @test g_E1 ≈ gE_exact rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n2 rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n_exact rtol = 1E-6

        #∂lnγ∂n∂T
        g_E1,lnγ1,∂lnγ∂n1,∂lnγ∂T1 = Clapeyron.∂lnγ∂n∂T(model_ge,0.0,300.0,[0.4,1.6])
        g_E2,lnγ2,∂lnγ∂n2,∂lnγ∂T2 = Clapeyron.∂lnγ∂n∂T(model_gamma,0.0,300.0,[0.4,1.6])
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6
        @test g_E1 ≈ g_E2 rtol = 1E-6
        @test g_E1 ≈ gE_exact rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n2 rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n_exact rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T2 rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T_exact rtol = 1E-6

        g_E1,_lnγ1,_∂lnγ∂n1,_∂lnγ∂T1 = Clapeyron.∂lnγ∂n∂T(model_ge,0.0,300.0,[0.4,1.6],cache1)
        lnγ1,∂lnγ∂n1,∂lnγ∂T1 = deepcopy(_lnγ1),deepcopy(_∂lnγ∂n1),deepcopy(_∂lnγ∂T1)
        g_E2,lnγ2,∂lnγ∂n2,∂lnγ∂T2 = Clapeyron.∂lnγ∂n∂T(model_gamma,0.0,300.0,[0.4,1.6],cache1)
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6
        @test g_E1 ≈ g_E2 rtol = 1E-6
        @test g_E1 ≈ gE_exact rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n2 rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n_exact rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T2 rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T_exact rtol = 1E-6

        g_E1,_lnγ1,_∂lnγ∂n1,_∂lnγ∂T1 = Clapeyron.∂lnγ∂n∂T(model_ge,0.0,300.0,[0.4,1.6],cache2)
        lnγ1,∂lnγ∂n1,∂lnγ∂T1 = deepcopy(_lnγ1),deepcopy(_∂lnγ∂n1),deepcopy(_∂lnγ∂T1)
        g_E2,lnγ2,∂lnγ∂n2,∂lnγ∂T2 = Clapeyron.∂lnγ∂n∂T(model_gamma,0.0,300.0,[0.4,1.6],cache2)
        @test lnγ1 ≈ lnγ2 rtol = 1E-6
        @test lnγ1 ≈ lnγ_exact rtol = 1E-6
        @test g_E1 ≈ g_E2 rtol = 1E-6
        @test g_E1 ≈ gE_exact rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n2 rtol = 1E-6
        @test ∂lnγ∂n1 ≈ ∂lnγ∂n_exact rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T2 rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T_exact rtol = 1E-6
        @test_throws DimensionMismatch Clapeyron.∂lnγ∂n∂T(model_gamma,0.0,300.0,[0.4,1.6],cache4)

        #∂lnγ∂T
        ∂lnγ∂T1 = Clapeyron.∂lnγ∂T(model_ge,0.0,300.0,[0.4,1.6])
        ∂lnγ∂T2 = Clapeyron.∂lnγ∂T(model_gamma,0.0,300.0,[0.4,1.6])
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T2 rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T_exact rtol = 1E-6

        ∂lnγ∂T1 = Clapeyron.∂lnγ∂T(model_ge,0.0,300.0,[0.4,1.6],cache1) |> deepcopy
        ∂lnγ∂T2 = Clapeyron.∂lnγ∂T(model_gamma,0.0,300.0,[0.4,1.6],cache1) |> deepcopy
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T2 rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T_exact rtol = 1E-6

        ∂lnγ∂T1 = Clapeyron.∂lnγ∂T(model_ge,0.0,300.0,[0.4,1.6],cache2) |> deepcopy
        ∂lnγ∂T2 = Clapeyron.∂lnγ∂T(model_gamma,0.0,300.0,[0.4,1.6],cache2) |> deepcopy
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T2 rtol = 1E-6
        @test ∂lnγ∂T1 ≈ ∂lnγ∂T_exact rtol = 1E-6
        @test_throws DimensionMismatch Clapeyron.∂lnγ∂T(model_gamma,0.0,300.0,[0.4,1.6],cache4)

        zz2 = 2 .* zz
        for cache in (nothing,cache1,cache2,cache3)
            for model in (model_ge, model_gamma)
                # G_E doubles
                g_E_1 = Clapeyron.excess_gibbs_free_energy(model, 0.0, 300.0, zz)
                g_E_2 = Clapeyron.excess_gibbs_free_energy(model, 0.0, 300.0, zz2)
                @test g_E_2 ≈ 2 * g_E_1 rtol = 1e-6

                # lnγ is unchanged
                _ln_gamma_1 = Clapeyron.lnγ(model, 0.0, 300.0, zz, cache)
                ln_gamma_1 = copy(_ln_gamma_1)
                ln_gamma_2 = Clapeyron.lnγ(model, 0.0, 300.0, zz2, cache)
                @test ln_gamma_2 ≈ ln_gamma_1 rtol = 1e-6

                if !(cache isa AbstractVector)
                    # ∂lnγ/∂T is unchanged
                    _dln_gamma_dT_1 = Clapeyron.∂lnγ∂T(model, 0.0, 300.0, zz, cache)
                    dln_gamma_dT_1 = copy(_dln_gamma_dT_1)
                    dln_gamma_dT_2 = Clapeyron.∂lnγ∂T(model, 0.0, 300.0, zz2, cache)
                    @test dln_gamma_dT_2 ≈ dln_gamma_dT_1 rtol = 1e-6

                    # ∂lnγ/∂n halves
                    g_E_1, _ln_gamma_1, _dln_gamma_dn_1 = Clapeyron.∂lnγ∂n(model, 0.0, 300.0, zz, cache)
                    dln_gamma_dn_1 = copy(_dln_gamma_dn_1)
                    ln_gamma_1 = copy(_ln_gamma_1)
                    g_E_2, _, dln_gamma_dn_2 = Clapeyron.∂lnγ∂n(model, 0.0, 300.0, zz2, cache)
                    @test g_E_2 ≈ 2 * g_E_1 rtol = 1e-6
                    @test ln_gamma_2 ≈ ln_gamma_1 rtol = 1e-6
                    @test dln_gamma_dn_2 ≈ dln_gamma_dn_1 ./ 2 rtol = 1e-6

                    # ∂lnγ/∂n∂T combined tuple consistency
                    g_E_1b, _ln_gamma_1b, _dln_gamma_dn_1b, _dln_gamma_dT_1b = Clapeyron.∂lnγ∂n∂T(model, 0.0, 300.0, zz, cache)
                    ln_gamma_1b, dln_gamma_dn_1b, dln_gamma_dT_1b = copy(_ln_gamma_1b), copy(_dln_gamma_dn_1b), copy(_dln_gamma_dT_1b)
                    g_E_2b, ln_gamma_2b, dln_gamma_dn_2b, dln_gamma_dT_2b = Clapeyron.∂lnγ∂n∂T(model, 0.0, 300.0, zz2, cache)

                    @test g_E_2b ≈ 2 * g_E_1b rtol = 1e-6
                    @test ln_gamma_2b ≈ ln_gamma_1b rtol = 1e-6
                    @test dln_gamma_dn_2b ≈ dln_gamma_dn_1b ./ 2 rtol = 1e-6
                    @test dln_gamma_dT_2b ≈ dln_gamma_dT_1b rtol = 1e-6
                end
            end
        end
    end
end

#PR and RK (SRK) with the vdW one-fluid mixing rule and no volume translation: the ∂lnϕ_cache holds aᵢⱼ√(αᵢαⱼ) at the
#current T, and the volume solves of the cached fugacity functions use it. The volumes must be bit-identical to `volume`.
@testset "∂lnϕ_cache T-data of vdW1f cubics: cached volumes are bit-identical" begin
    C = Clapeyron
    ul2 = (; Tc = [190.564, 425.12], Pc = [4599200.0, 3796000.0], Mw = [16.043, 58.123], acentricfactor = [0.0115, 0.2002],
           k = [0.0 0.02; 0.02 0.0], l = [0.0 0.01; 0.01 0.0])
    comps8 = ["methane", "ethane", "propane", "n-butane", "n-pentane", "n-hexane", "nitrogen", "carbon dioxide"]
    z8 = [0.40, 0.08, 0.07, 0.07, 0.08, 0.10, 0.05, 0.15]
    z4 = z8[1:4] ./ sum(z8[1:4])
    systems = ((PR(["methane", "n-butane"]; userlocations = ul2), [0.4, 0.6]),
               (SRK(["methane", "n-butane"]; userlocations = ul2), [0.4, 0.6]),
               (PR(comps8), z8), (SRK(comps8), z8), (PR(comps8[1:4]; alpha = BMAlpha), z4),
               (PR(comps8[1:4]; alpha = NoAlpha), z4))
    for (model, z) in systems
        cache = C.∂lnϕ_cache(model, 10e5, 280.0, z, Val{false}())
        @test cache.tdata isa C.CubicTData
        #280 K again after other temperatures: the T-data are recomputed when T changes
        for (p, T) in ((10e5, 280.0), (1e3, 300.0), (10e5, 280.0), (50e5, 200.0)), phase in (:liquid, :vapour, :unknown)
            v = C.volume(model, p, T, z; phase)
            @test C.volume_with_cache(model, p, T, z, cache; phase) === v
            @test last(C.lnϕ(model, p, T, z, cache; phase)) === v
            @test last(C.modified_∂lnϕ∂n(model, p, T, z, cache; phase)) === v
        end
    end
    #a cache used with another model of the same size: the T-data follow the model
    pr2a, z2 = systems[1]
    pr2b = PR(["methane", "n-butane"]; userlocations = merge(ul2, (; k = [0.0 0.1; 0.1 0.0])))
    cache = C.∂lnϕ_cache(pr2a, 10e5, 280.0, z2, Val{false}())
    @test C.volume_with_cache(pr2a, 10e5, 280.0, z2, cache; phase = :liquid) === C.volume(pr2a, 10e5, 280.0, z2; phase = :liquid)
    @test C.volume_with_cache(pr2b, 10e5, 280.0, z2, cache; phase = :liquid) === C.volume(pr2b, 10e5, 280.0, z2; phase = :liquid)
    #dual numbers: `volume` (with its implicit AD) is used
    f(p) = C.volume_with_cache(pr2a, p, 280.0, z2, cache; phase = :liquid)
    @test C.ForwardDiff.derivative(f, 10e5) == C.ForwardDiff.derivative(p -> C.volume(pr2a, p, 280.0, z2; phase = :liquid), 10e5)
    #models outside the guard have no T-data
    for model in (PR(comps8[1:3]; translation = RackettTranslation), PR(comps8[1:3]; mixing = KayRule), vdW(comps8[1:3]),
                  RKPR(comps8[1:3]))
        @test C.∂lnϕ_cache(model, 10e5, 280.0, z8[1:3], Val{false}()).tdata === nothing
    end
end

#Michelsen & Mollerup (2007), ch. 3: closed-form ln φ and ∂ln φ/∂n of PR and RK (SRK) with the vdW one-fluid mixing rule
#and no volume translation, used by the fugacity functions given a ∂lnϕ_cache (`lnϕ`, `lnf`, `modified_∂lnϕ∂n`,
#`∂lnϕ∂n∂P`). The reference is the ForwardDiff path: the same functions with a cache without T-data.
@testset "closed-form ln φ of vdW1f cubics (Michelsen & Mollerup 2007, ch. 3)" begin
    C = Clapeyron
    ul2 = (; Tc = [190.564, 425.12], Pc = [4599200.0, 3796000.0], Mw = [16.043, 58.123], acentricfactor = [0.0115, 0.2002],
           k = [0.0 0.02; 0.02 0.0], l = [0.0 0.01; 0.01 0.0])
    comps8 = ["methane", "ethane", "propane", "n-butane", "n-pentane", "n-hexane", "nitrogen", "carbon dioxide"]
    z8 = [0.40, 0.08, 0.07, 0.07, 0.08, 0.10, 0.05, 0.15]
    generic_μpr = which(C.__μpr, Tuple{Any, Any, Any, Any})
    generic_μpr_hess = which(C.__μpr_hess, Tuple{Any, Any, Any, Any})
    ρview(model, cache) = @view(cache.aux[1:length(model)])
    μpr_method(model, cache) = which(C.__μpr, Tuple{typeof(model), Float64, typeof(ρview(model, cache)), typeof(cache)})
    μpr_hess_method(model, cache) = which(C.__μpr_hess, Tuple{typeof(model), Float64, typeof(ρview(model, cache)), typeof(cache)})
    #the same cache without T-data: the ForwardDiff path
    function ad_cache(model, p, T, z)
        c = C.∂lnϕ_cache(model, p, T, z, Val{false}())
        return C.∂lnϕCache(c.result, c.aux, c.lnϕ, c.∂lnϕ∂n, c.∂lnϕ∂P, c.scratch, c.∂lnϕ∂T, c.hconfig, c.jcache, c.dlnγdT_cache, nothing)
    end
    systems = ((PR(["methane", "n-butane"]; userlocations = ul2), [0.4, 0.6]),
               (SRK(["methane", "n-butane"]; userlocations = ul2), [0.4, 0.6]),
               (PR(comps8), z8), (SRK(comps8), z8))
    #the closed form is used
    for (model, z) in systems
        cache = C.∂lnϕ_cache(model, 10e5, 280.0, z, Val{false}())
        @test μpr_method(model, cache) !== generic_μpr
        @test μpr_hess_method(model, cache) !== generic_μpr_hess
    end
    for (model, z) in systems
        cache = C.∂lnϕ_cache(model, 10e5, 280.0, z, Val{false}())
        vl = C.volume(model, 10e5, 280.0, z; phase = :liquid)
        vv = C.volume(model, 10e5, 280.0, z; phase = :vapour)
        @test vv > 10vl #distinct roots
        #liquid and vapour root at 10 bar, and a vapour at 1 kPa (b/v ≈ 2e-5)
        for (p, T, vol, phase) in ((10e5, 280.0, vl, :liquid), (10e5, 280.0, vv, :vapour),
                                   (1e3, 300.0, C.volume(model, 1e3, 300.0, z; phase = :vapour), :vapour))
            cad = ad_cache(model, p, T, z)
            lnϕ_cf = copy(first(C.lnϕ(model, p, T, z, cache; vol)))
            @test lnϕ_cf ≈ first(C.lnϕ(model, p, T, z, cad; vol)) rtol = 1e-12
            @test lnϕ_cf ≈ first(C.lnϕ(model, p, T, z; vol)) rtol = 1e-12
            l_cf, H_cf, v_cf = deepcopy(C.modified_∂lnϕ∂n(model, p, T, z, cache; phase))
            l_ad, H_ad, v_ad = deepcopy(C.modified_∂lnϕ∂n(model, p, T, z, cad; phase))
            @test v_cf == v_ad == vol
            @test l_cf ≈ l_ad rtol = 1e-12
            @test H_cf ≈ H_ad rtol = 1e-12
            #∂ln φᵢ/∂nⱼ at constant T and p by its definition (ForwardDiff through the volume root)
            @test H_cf ≈ C.ForwardDiff.jacobian(n -> first(C.lnϕ(model, p, T, n; phase)), z) rtol = 1e-10
            l_np, H_np, P_np = deepcopy(C.∂lnϕ∂n∂P(model, p, T, z, cache; vol))
            l_npad, H_npad, P_npad = C.∂lnϕ∂n∂P(model, p, T, z, cad; vol)
            @test l_np ≈ l_npad rtol = 1e-12
            @test H_np ≈ H_npad rtol = 1e-12
            @test P_np ≈ P_npad rtol = 1e-12
            lnf_cf, p_cf = deepcopy(C.lnf(model, vol, T, z, cache))
            lnf_ad, p_ad = C.lnf(model, vol, T, z, cad)
            @test lnf_cf ≈ lnf_ad rtol = 1e-12
            @test p_cf ≈ p_ad rtol = 1e-12
        end
        #the T-data follow T: one cache used at another temperature and back, vs a new cache
        for T in (250.0, 280.0)
            lnϕ_1 = copy(first(C.lnϕ(model, 10e5, T, z, cache; phase = :liquid)))
            lnϕ_2 = first(C.lnϕ(model, 10e5, T, z, C.∂lnϕ_cache(model, 10e5, T, z, Val{false}()); phase = :liquid))
            @test lnϕ_1 == lnϕ_2
        end
        #ForwardDiff in p, T and z: the closed form with dual densities (p, z); the ForwardDiff path for a dual T
        cf(p, T, x) = first(C.lnϕ(model, p, T, x, C.∂lnϕ_cache(model, p, T, x, Val{false}()); phase = :liquid))
        ad(p, T, x) = first(C.lnϕ(model, p, T, x; phase = :liquid))
        @test C.ForwardDiff.derivative(p -> cf(p, 280.0, z), 10e5) ≈ C.ForwardDiff.derivative(p -> ad(p, 280.0, z), 10e5) rtol = 1e-10
        @test C.ForwardDiff.derivative(T -> cf(10e5, T, z), 280.0) ≈ C.ForwardDiff.derivative(T -> ad(10e5, T, z), 280.0) rtol = 1e-10
        @test C.ForwardDiff.jacobian(x -> cf(10e5, 280.0, x), z) ≈ C.ForwardDiff.jacobian(x -> ad(10e5, 280.0, x), z) rtol = 1e-10
        Hsum(p, c) = sum(C.modified_∂lnϕ∂n(model, p, 280.0, z, c; phase = :liquid)[2])
        @test C.ForwardDiff.derivative(p -> Hsum(p, C.∂lnϕ_cache(model, p, 280.0, z, Val{false}())), 10e5) ≈
              C.ForwardDiff.derivative(p -> Hsum(p, ad_cache(model, p, 280.0, z)), 10e5) rtol = 1e-10
    end
    #outside the guard (translation, another mixing rule, other cubics): the ForwardDiff path
    for model in (PR(comps8[1:3]; translation = RackettTranslation), PR(comps8[1:3]; mixing = KayRule), vdW(comps8[1:3]),
                  RKPR(comps8[1:3]))
        z = z8[1:3]
        cache = C.∂lnϕ_cache(model, 10e5, 280.0, z, Val{false}())
        @test μpr_method(model, cache) === generic_μpr
        @test μpr_hess_method(model, cache) === generic_μpr_hess
        @test copy(first(C.lnϕ(model, 10e5, 280.0, z, cache; phase = :liquid))) ≈ first(C.lnϕ(model, 10e5, 280.0, z; phase = :liquid)) rtol = 1e-12
    end
end

#`modified_∂lnϕ∂n` without a ∂lnϕ_cache builds its own (HessianConfig of StaticForwardDiffTags): same result as with a cache
@testset "modified_∂lnϕ∂n without a cache" begin
    C = Clapeyron
    model = PR(["methane", "propane"])
    p, T, z = 50e5, 250.0, [0.5, 0.5]
    for phase in (:liquid, :vapour)
        cache = C.∂lnϕ_cache(model, p, T, z, Val{false}())
        lnϕ_c, H_c, v_c = deepcopy(C.modified_∂lnϕ∂n(model, p, T, z, cache; phase))
        lnϕ_n, H_n, v_n = C.modified_∂lnϕ∂n(model, p, T, z, nothing; phase)
        @test isapprox(lnϕ_n, lnϕ_c; rtol = 1e-12)
        @test isapprox(H_n, H_c; rtol = 1e-12)
        @test isapprox(v_n, v_c; rtol = 1e-12)
    end
end

#`∂lnϕ_cache` with BigFloat inputs: the cache is built (the tag of the Dual buffers is taken from the type, not from an
#element of the not yet initialised buffer), and the cached ln φ is the uncached one
@testset "∂lnϕ_cache with BigFloat" begin
    C = Clapeyron
    #PCSAFT: liquid only (no vapour root at these conditions)
    for (model, phases) in ((PR(["methane", "propane"]), (:liquid, :vapour)), (SRK(["methane", "propane"]), (:liquid, :vapour)),
                            (PCSAFT(["methane", "propane"]), (:liquid,)))
        p, T, z = 50e5, 250.0, [0.5, 0.5]
        pb, Tb, zb = BigFloat(p), BigFloat(T), BigFloat.(z)
        cache = C.∂lnϕ_cache(model, pb, Tb, zb, Val{false}())
        @test eltype(cache.lnϕ) === BigFloat
        for phase in phases
            lnϕ_u, v_u = C.lnϕ(model, pb, Tb, zb; phase)
            lnϕ_c, v_c = C.lnϕ(model, pb, Tb, zb, cache; phase)
            @test isapprox(lnϕ_c, lnϕ_u; rtol = 1e-30)
            @test isapprox(v_c, v_u; rtol = 1e-30)
            lnϕ_64, v_64 = C.lnϕ(model, p, T, z; phase)
            @test isapprox(lnϕ_c, lnϕ_64; rtol = 1e-13)
            @test isapprox(v_c, v_64; rtol = 1e-13)
        end
    end
end
