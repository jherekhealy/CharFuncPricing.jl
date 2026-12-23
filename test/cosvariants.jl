using CharFuncPricing, Test, ForwardDiff

@testset "CosVariants" begin
    τ = 1.0
    forward = 100.0
    df = 0.99
    cf = DefaultCharFunc(HestonParams(0.04, 4.0, 0.25, -0.5, 1.0))
    refPricer = ALCharFuncPricer(cf, n=200)
    strikes = [80.0, 100.0, 120.0]
    refPrices(isCall) = [priceEuropean(refPricer, isCall, k, forward, τ, df) for k in strikes]
    prices(p, isCall) = [priceEuropean(p, isCall, k, forward, τ, df) for k in strikes]
    @testset "Lipton" begin
        p = makeCosLiptonCharFuncPricer(cf, τ, 256, 12)
        @test isapprox(prices(p, false), refPrices(false), atol=1e-10)
        @test isapprox(prices(p, true), refPrices(true), atol=1e-10)
        @test_throws DomainError priceEuropean(p, true, 100.0, forward, 2τ, df)
    end
    @testset "GilPelaez" begin
        p = CharFuncPricing.makeCosGPCharFuncPricer(cf, τ, 256, 12)
        @test isapprox(prices(p, false), refPrices(false), atol=1e-10)
        @test isapprox(prices(p, true), refPrices(true), atol=1e-10)
        #strikes outside of the truncation range
        @test priceEuropean(p, false, 1e-8, forward, τ, df) == 0
        @test isapprox(priceEuropean(p, false, 1e8, forward, τ, df), df * (1e8 - forward))
        @test_throws DomainError priceEuropean(p, true, 100.0, forward, 2τ, df)
    end
    @testset "Alpha" begin
        for α in [0.5, 1.0]
            p = makeCosAlphaCharFuncPricer(cf, τ, 256, 12, α)
            @test isapprox(prices(p, false), refPrices(false), atol=1e-6)
            @test isapprox(prices(p, true), refPrices(true), atol=1e-10)
        end
        p = makeCosAlphaCharFuncPricer(cf, τ, 256, 12, 0.5)
        @test_throws DomainError priceEuropean(p, true, 100.0, forward, 2τ, df)
    end
    @testset "AdaptiveAlpha" begin
        #the simple rule underestimates N at moderate frequencies (error 5e-8 with tol 1e-10), the checked rule does not
        for (rule, atol) in ((:simple, 1e-6), (:checked, 1e-9))
            p = makeAdaptiveCosAlphaCharFuncPricer(cf, τ; tol=1e-10, relStrike=sqrt(1.2), rule=rule, L=12)
            @test isapprox(prices(p, false), refPrices(false), atol=atol)
            @test isapprox(prices(p, true), refPrices(true), atol=atol)
        end
        @test_throws ArgumentError makeAdaptiveCosAlphaCharFuncPricer(cf, τ; rule=:unknown)
        #exact decay rate for piecewise-constant parameters: the slope of -log|ϕ(u - i/2)| at large u
        pts = HestonTSParams(0.04, [1.0, 1.0, 1.0], [0.04, 0.06, 0.09], [-0.9, -0.6, -0.3], [4.0, 1.0, 0.3], [0.0, 0.04, 0.5])
        cts = DefaultCharFunc(pts)
        slope = -(real(CharFuncPricing.evaluateLogCharFunc(cts, 800.0 - 0.5im, 2.0)) - real(CharFuncPricing.evaluateLogCharFunc(cts, 400.0 - 0.5im, 2.0))) / 400
        @test isapprox(CharFuncPricing.adaptiveDecayRate(pts, 2.0), slope, rtol=1e-3)
        @test CharFuncPricing.adaptiveDecayRate(HestonParams(0.04, 4.0, 0.25, -0.5, 1.0), τ) == cinf(HestonParams(0.04, 4.0, 0.25, -0.5, 1.0), τ)
    end
    @testset "HalfTiltCumulants" begin
        #robust closed form against nested dual numbers in 256-bit arithmetic, including short maturities and tiny σ
        for (v0, κ, θ, ρ, σ, t) in ((0.04, 4.0, 0.25, -0.5, 1.0, 1.0), (1e-4, 0.01, 1.0, 0.95, 0.1, 0.0025),
            (1e-4, 0.5, 0.0025, 0.0, 1e-4, 0.0025), (1e-4, 0.1, 0.25, 0.95, 3.0, 10.0))
            p = HestonParams(v0, κ, θ, ρ, σ)
            tilted = CharFuncPricing.EsscherCharFunc(DefaultCharFunc(p), 0.5, t)
            c = CharFuncPricing.computeCumulants(tilted, t; method=:closed)
            ref = setprecision(256) do
                Float64.(CharFuncPricing.hestonHalfTiltCumulants(HestonParams(big(v0), big(κ), big(θ), big(ρ), big(σ)), big(t)))
            end
            @test isapprox(c[1], ref[1], atol=1e-14 * sqrt(ref[2]))
            @test isapprox(c[2], ref[2], rtol=1e-12)
            @test isapprox(c[3], ref[3], atol=1e-10 * max(abs(ref[3]), ref[2]^2))
            #a single period of the piecewise-constant model gives the same cumulants
            pts = HestonTSParams(v0, [κ], [θ], [ρ], [σ], [0.0])
            cts = CharFuncPricing.computeCumulants(CharFuncPricing.EsscherCharFunc(DefaultCharFunc(pts), 0.5, t), t)
            @test all(isapprox.(cts, c, rtol=1e-12, atol=1e-300))
        end
        #two periods with identical parameters
        pts = HestonTSParams(0.04, [4.0, 4.0], [0.25, 0.25], [-0.5, -0.5], [1.0, 1.0], [0.0, 0.3])
        c2 = CharFuncPricing.computeCumulants(CharFuncPricing.EsscherCharFunc(DefaultCharFunc(pts), 0.5, τ), τ)
        c1 = CharFuncPricing.computeCumulants(CharFuncPricing.EsscherCharFunc(cf, 0.5, τ), τ)
        @test all(isapprox.(c2, c1, rtol=1e-12))
        p = makeCosAlphaCharFuncPricer(DefaultCharFunc(pts), τ, 256, 12, 0.5)
        @test isapprox(prices(p, false), refPrices(false), atol=1e-6)
    end
    @testset "FFT" begin
        p = CosFFTCharFuncPricer(cf, τ, 256, 12)
        isCalls = [false, true, false]
        ref = [refPrices(false)[1], refPrices(true)[2], refPrices(false)[3]]
        for isAlternative in [true, false]
            @test isapprox(priceEuropean(p, isCalls, strikes, forward, τ, df; isAlternative=isAlternative, useNFFT=false), ref, atol=1e-12)
            @test isapprox(priceEuropean(p, isCalls, strikes, forward, τ, df; isAlternative=isAlternative, useNFFT=true), ref, atol=1e-7)
        end
        @test_throws DomainError priceEuropean(p, isCalls, strikes, forward, 2τ, df)
    end
    @testset "CosTolerance" begin
        p = makeCosCharFuncPricer(cf, τ, tol=1e-8)
        @test isapprox(prices(p, false), refPrices(false), atol=1e-10)
        #number of terms from the Lambert W bound
        p = makeCosCharFuncPricer(cf, τ, tol=1e-8, s=0)
        @test isapprox(prices(p, false), refPrices(false), atol=1e-7)
    end
    @testset "CosEdgeCases" begin
        p = makeCosCharFuncPricer(cf, τ, 256, 12)
        @test priceEuropean(p, false, 1e-8, forward, τ, df) == 0
        @test isapprox(priceEuropean(p, false, 1e8, forward, τ, df), df * (1e8 - forward))
        @test priceDigital(p, false, 1e-8, forward, τ, df) == 0
        @test priceDigital(p, false, 1e8, forward, τ, df) == df
        @test_throws DomainError priceEuropean(p, true, 100.0, forward, 2τ, df)
        @test_throws DomainError priceDigital(p, true, 100.0, forward, 2τ, df)
        #generic cumulants by Taylor expansion of the characteristic function
        generic = invoke(CharFuncPricing.computeCumulants, Tuple{CharFuncPricing.CharFunc,Any}, cf, τ; n=2)
        @test all(isapprox.(generic, computeCumulants(cf, τ)[1:2], rtol=1e-12))
        @test_throws DomainError invoke(CharFuncPricing.computeCumulants, Tuple{CharFuncPricing.CharFunc,Any}, cf, τ; n=3)
        #characteristic functions without cumulants
        @test_throws ArgumentError makeCosCharFuncPricer(PadeCharFunc(RoughHestonParams(0.1, -0.65, 0.3, s -> 0.025)), τ, 64, 12)
    end
    @testset "ChebyshevCharFunc" begin
        ccf = CharFuncPricing.ChebyshevCharFunc(cf, 200.0, 128, τ)
        p = FlinnCharFuncPricer(ccf, τ)
        @test isapprox(prices(p, false), refPrices(false), atol=1e-7)
        acf = AdamsCharFunc(RoughHestonParams(0.1, -0.65, 0.3, s -> 0.025), 50)
        @test CharFuncPricing.getControlVariance(CharFuncPricing.ChebyshevCharFunc(acf, 50.0, 16, τ), τ) == CharFuncPricing.getControlVariance(acf, τ)
    end
    @testset "CosAlpha-ForwardDiff" begin
        #gradient of the half-contour price (fixed and adaptive N) with respect to constant and piecewise-constant Heston parameters
        makers = [(c, t) -> makeCosAlphaCharFuncPricer(c, t, 256, 8, 0.5), (c, t) -> makeAdaptiveCosAlphaCharFuncPricer(c, t; α=0.5, tol=1e-8, relStrike=1.2)]
        models = [x -> DefaultCharFunc(HestonParams(x[1], x[2], x[3], x[5], x[4])),
            x -> DefaultCharFunc(HestonTSParams(x[1], fill(x[2], 2), [x[3], 1.2x[3]], fill(x[5], 2), fill(x[4], 2), [zero(x[1]), 0.5one(x[1])]))]
        x = [0.04, 1.5, 0.05, 0.6, -0.7]
        for make in makers, model in models
            f = y -> priceEuropean(make(model(y), 1.0), false, 0.9, 1.0, 1.0, 1.0)
            g = ForwardDiff.gradient(f, x)
            h = 1e-6
            fd = [(f(x .+ h .* (1:5 .== j)) - f(x .- h .* (1:5 .== j))) / 2h for j in 1:5]
            @test isapprox(g, fd, atol=1e-8)
        end
    end
    @testset "JoshiYang" begin
        p = JoshiYangCharFuncPricer(cf, τ, n=64)
        @test isapprox(prices(p, false), refPrices(false), atol=1e-12)
        @test isapprox(prices(p, true), refPrices(true), atol=1e-12)
        @test_throws DomainError priceEuropean(p, true, 100.0, forward, 2τ, df)
    end
end
