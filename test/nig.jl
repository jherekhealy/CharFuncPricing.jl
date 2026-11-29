using Test, CharFuncPricing, ForwardDiff
import CharFuncPricing: computeCumulants, blackScholes

@testset "NIG-density-reference" begin
    #references: integral of the payoff against the NIG density (Bessel K1), adaptive Gauss-Kronrod, rtol 1e-13
    cf = DefaultCharFunc(NIGParams(8.0, -3.0, 0.4))
    @test isapprox(evaluateCharFunc(cf, -1.0im, 0.7), 1.0, atol=1e-14)
    for (τ, K, ref) in ((1 / 52, 0.8, 0.0002588073926865806), (0.5, 1.25, 0.005940315905622704), (3.0, 1.0, 0.16351110760404614))
        @test isapprox(priceEuropean(FCCCharFuncPricer(cf, τ, qTol=1e-12), K >= 1, K, 1.0, τ, 1.0), ref, atol=1e-14)
        @test isapprox(priceEuropean(AdaptiveFlinnCharFuncPricer(cf, τ, qTol=1e-10), K >= 1, K, 1.0, τ, 1.0), ref, atol=1e-11)
    end
    #cumulants against the numerical derivatives of the log characteristic function
    h = 1e-3
    lp(u) = CharFuncPricing.evaluateLogCharFunc(cf, u, 0.7)
    c = computeCumulants(cf, 0.7)
    @test isapprox(c[1], imag(lp(h) - lp(-h)) / 2h, atol=1e-8)
    @test isapprox(c[2], -real(lp(h) + lp(-h)) / h^2, atol=1e-6)
    @test_throws DomainError NIGParams(2.0, 1.5, 0.1) #α < |β + 1|
end

@testset "SelfSimilar" begin
    #Brownian motion is self-similar with γ = 1/2
    bs = DefaultCharFunc(SelfSimilarParams(BlackParams(0.2), 0.5))
    for τ in (0.1, 2.0)
        @test isapprox(priceEuropean(FCCCharFuncPricer(bs, τ, qTol=1e-12), true, 1.1, 1.0, τ, 1.0), blackScholes(true, 1.1, 1.0, 0.04τ, 1.0), atol=1e-14)
    end
    #at τ = 1 the law is the one of the Lévy model
    p = NIGParams(8.0, -3.0, 0.4)
    @test isapprox(priceEuropean(FCCCharFuncPricer(DefaultCharFunc(SelfSimilarParams(p, 0.6)), 1.0, qTol=1e-12), false, 0.9, 1.0, 1.0, 1.0),
        priceEuropean(FCCCharFuncPricer(DefaultCharFunc(p), 1.0, qTol=1e-12), false, 0.9, 1.0, 1.0, 1.0), atol=1e-14)
    for base in (p, CGMYParams(1.0, 5.0, 10.0, 0.7), VarianceGammaParams(-0.2, 0.15, 0.3))
        sc = DefaultCharFunc(SelfSimilarParams(base, 0.6))
        @test isapprox(evaluateCharFunc(sc, -1.0im, 2.5), 1.0, atol=1e-14)
        c = computeCumulants(sc, 2.5)
        lp(u) = CharFuncPricing.evaluateLogCharFunc(sc, u, 2.5)
        @test isapprox(c[1], imag(lp(1e-3) - lp(-1e-3)) / 2e-3, atol=1e-7)
        for τ in (1 / 52, 1.0, 2.5)
            pf = priceEuropean(FCCCharFuncPricer(sc, τ, qTol=1e-12), false, 0.9, 1.0, τ, 1.0)
            @test isapprox(priceEuropean(AdaptiveFlinnCharFuncPricer(sc, τ, qTol=1e-10), false, 0.9, 1.0, τ, 1.0), pf, atol=1e-11)
            @test isapprox(priceEuropean(CharFuncPricing.makeCosCharFuncPricer(sc, τ, 512, 16), false, 0.9, 1.0, τ, 1.0), pf, atol=1e-10)
        end
    end
    #AD through the wrapper
    price(x) = priceEuropean(FCCCharFuncPricer(DefaultCharFunc(SelfSimilarParams(NIGParams(x[1], x[2], x[3]), x[4])), 1.5, qTol=1e-12), false, 0.9, 1.0, 1.5, 1.0)
    x = [8.0, -3.0, 0.4, 0.6]
    g = ForwardDiff.gradient(price, x)
    for i in 1:4
        e = 1e-6 .* (1:4 .== i)
        @test isapprox(g[i], (price(x .+ e) - price(x .- e)) / 2e-6, atol=1e-8)
    end
end
