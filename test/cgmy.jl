using Test, CharFuncPricing

@testset "CGMY-Fang-European" begin
    params = CGMYParams(1.0, 5.0, 5.0, 0.5)
    cf = DefaultCharFunc(params)
    pricerCos = CharFuncPricing.makeCosCharFuncPricer(cf, 1.0, 128, 12)
    τ = 1.0
    df = exp(-0.1 * τ)
    p = priceEuropean(pricerCos, true, 100.0, 100.0 / df, τ, df)
    @test isapprox(19.812948843, p, atol=1e-7)
    params = CGMYParams(1.0, 5.0, 5.0, 1.5)
    cf = DefaultCharFunc(params)
    pricerCos = CharFuncPricing.makeCosCharFuncPricer(cf, 1.0, 128, 12)
    p = priceEuropean(pricerCos, true, 100.0, 100.0 / df, τ, df)
    @test isapprox(49.790905469, p, atol=1e-7)
end

@testset "CGMY-martingale-with-diffusion" begin
    cf = DefaultCharFunc(CGMYParams(1.0, 5.0, 5.0, 0.5, 0.2))
    @test isapprox(evaluateCharFunc(cf, -1.0im, 0.7), 1.0, atol=1e-14)
    #first cumulant against the numerical derivative of the log characteristic function
    h = 1e-4
    lp(u) = CharFuncPricing.evaluateLogCharFunc(cf, u, 0.7)
    @test isapprox(CharFuncPricing.computeCumulants(cf, 0.7)[1], imag(lp(h) - lp(-h)) / (2h), atol=1e-9)
end

@testset "CGMY-Y-near-one" begin
    #Γ(-Y) has a pole at Y = 1, the bracket vanishes there: the evaluation is continuous through Y = 1
    price(Y) = priceEuropean(FCCCharFuncPricer(DefaultCharFunc(CGMYParams(0.5, 5.0, 10.0, Y, 0.1)), 0.5, qTol=1e-12), false, 0.9, 1.0, 0.5, 1.0)
    p1 = price(1.0)
    @test isfinite(p1)
    #the midpoint of the neighbours removes the slope dP/dY ≈ 0.11
    @test isapprox((price(1 - 1e-6) + price(1 + 1e-6)) / 2, p1, atol=1e-10)
    @test isapprox(price(1 + 1e-6) - price(1 - 1e-6), 2e-6 * 0.11197119, atol=1e-10)
    @test isapprox(evaluateCharFunc(DefaultCharFunc(CGMYParams(0.5, 5.0, 10.0, 1.0, 0.1)), -1.0im, 0.5), 1.0, atol=1e-14)
end
