using Test, CharFuncPricing
import CharFuncPricing: evaluateLogCharFunc, computeCumulants

#Merton (1976): Poisson mixture of Black prices, the forward and the variance conditional on n jumps
function mertonSeriesCall(p::MertonParams, K, F, τ; nMax=80)
    ζ = expm1(p.μJ + p.σJ^2 / 2)
    s = 0.0
    for n in 0:nMax
        w = exp(-p.λ * τ + n * log(p.λ * τ) - CharFuncPricing.SpecialFunctions.logfactorial(n))
        Fn = F * exp(-p.λ * τ * ζ + n * (p.μJ + p.σJ^2 / 2))
        s += w * CharFuncPricing.blackScholes(true, K, Fn, p.σ^2 * τ + n * p.σJ^2, 1.0)
    end
    return s
end

cumulantsByTaylor(cf, τ) = (l = evaluateLogCharFunc(cf, CharFuncPricing.TaylorSeries.Taylor1(Float64, 5), τ);
    [imag(l.coeffs[2]), -2real(l.coeffs[3]), 24real(l.coeffs[5])])

@testset "Merton" begin
    p = MertonParams(0.2, 0.8, -0.15, 0.25)
    cf = DefaultCharFunc(p)
    τ = 0.75
    pf = AdaptiveFilonCharFuncPricer(cf, τ, qTol=1e-13)
    pc = makeCosCharFuncPricer(cf, τ, 512, 16)
    ps = makeSwiftParsevalCharFuncPricer(cf, τ, 256, 12.0, 0.5)
    for K in (60.0, 90.0, 100.0, 115.0, 160.0)
        ref = mertonSeriesCall(p, K, 100.0, τ)
        @test isapprox(priceEuropean(pf, true, K, 100.0, τ, 1.0), ref, atol=1e-9)
        @test isapprox(priceEuropean(pc, true, K, 100.0, τ, 1.0), ref, atol=1e-9)
        @test isapprox(priceEuropean(ps, true, K, 100.0, τ, 1.0), ref, atol=1e-9)
    end
    @test isapprox(collect(computeCumulants(cf, τ)), cumulantsByTaylor(cf, τ), rtol=1e-12)
    @test_throws DomainError MertonParams(0.2, -1.0, 0.0, 0.1)
    @test_throws DomainError MertonParams(0.2, 1.0, 0.0, -0.1)
end

@testset "Bates" begin
    h = HestonParams(0.04, 1.5, 0.05, -0.7, 0.6)
    λ, μJ, σJ = 0.3, -0.12, 0.18
    cf = DefaultCharFunc(BatesParams(h, λ, μJ, σJ))
    #the SVCJ model without variance jumps, parameterized by the mean jump size E[e^J] - 1
    svcj = DefaultCharFunc(SVCJParams(h, λ, expm1(μJ + σJ^2 / 2), σJ^2, 0.0, 0.0))
    τ = 1.5
    for z in (0.0, 0.7, 3.0, 25.0, 3.0 - 0.5im, 10.0 - 1.0im)
        @test isapprox(evaluateCharFunc(cf, z, τ), evaluateCharFunc(svcj, z, τ), rtol=1e-12, atol=1e-15)
    end
    @test isapprox(collect(computeCumulants(cf, τ)), cumulantsByTaylor(cf, τ), rtol=1e-11)
    #no jumps: Heston
    ph = AdaptiveFilonCharFuncPricer(DefaultCharFunc(h), τ, qTol=1e-12)
    p0 = AdaptiveFilonCharFuncPricer(DefaultCharFunc(BatesParams(h, 0.0, μJ, σJ)), τ, qTol=1e-12)
    @test isapprox(priceEuropean(p0, true, 0.9, 1.0, τ, 1.0), priceEuropean(ph, true, 0.9, 1.0, τ, 1.0), atol=1e-14)
    pf = AdaptiveFilonCharFuncPricer(cf, τ, qTol=1e-13)
    pc = makeCosCharFuncPricer(cf, τ, 1024, 16)
    ps = makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ; tol=1e-10, L=12)
    for K in (0.6, 1.0, 1.4)
        ref = priceEuropean(pf, true, K, 1.0, τ, 1.0)
        @test isapprox(priceEuropean(pc, true, K, 1.0, τ, 1.0), ref, atol=1e-10)
        @test isapprox(priceEuropean(ps, true, K, 1.0, τ, 1.0), ref, atol=1e-9)
    end
    #derivatives through the pricer, as in a calibration with an automatic differentiation Jacobian
    price(x) = priceEuropean(makeSwiftParsevalCharFuncPricer(DefaultCharFunc(BatesParams(HestonParams(x[1], x[2], x[3], x[4], x[5]), x[6], x[7], x[8])), τ, 128, 12.0, 0.5), true, 1.1, 1.0, τ, 1.0)
    x = [0.04, 1.5, 0.05, -0.7, 0.6, λ, μJ, σJ]
    g = CharFuncPricing.ForwardDiff.gradient(price, x)
    for i in (1, 6, 7, 8)
        e = zeros(8); e[i] = 1e-6
        @test isapprox(g[i], (price(x + e) - price(x - e)) / 2e-6, rtol=1e-5, atol=1e-8)
    end
end
