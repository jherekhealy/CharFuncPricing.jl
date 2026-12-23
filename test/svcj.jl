using CharFuncPricing, Test
@testset "BroadieKayaSVCJ" begin
    hestonParams = HestonParams(0.007569, 3.46, 0.008, -0.82, 0.14)
    params = SVCJParams(hestonParams, 0.47, -0.1, 0.0001^2, 0.05, -0.38)
    df = exp(-0.0319)
    cf = DefaultCharFunc(params)
    refPrice = 6.8619 # from Broadie Kaya paper.
    pricer160 = CharFuncPricing.AdaptiveFilonCharFuncPricer(cf,1.0,qTol=1e-8,myTrans=CharFuncPricing.IdentityTransformation(0.0,160.0))
    price = priceEuropean(pricer160,true, 100.0, 100.0/df,1.0,df)
    @test isapprox(refPrice,price, atol=1e-4)
    pricerCos = CharFuncPricing.makeCosCharFuncPricer(cf,1.0,1024,16)
    price = priceEuropean(pricerCos,true, 100.0, 100.0/df,1.0,df)
    @test isapprox(refPrice,price, atol=1e-4)
    p = JoshiYangCharFuncPricer(cf,1.0)
    price = priceEuropean(p,true, 100.0, 100.0/df,1.0,df)
    @test isapprox(refPrice,price, atol=1e-4)
    
    #adaptive filon is poor for large strikes in general or very small strikes with AL transf. Cos stays accurate on this example
end
@testset "SVCJ-cumulants" begin
    ForwardDiff, computeCumulants, EsscherCharFunc = CharFuncPricing.ForwardDiff, CharFuncPricing.computeCumulants, CharFuncPricing.EsscherCharFunc
    cf = DefaultCharFunc(SVCJParams(HestonParams(0.04, 1.5, 0.05, -0.7, 0.6), 0.47, -0.1, 0.0001^2, 0.05, -0.38))
    τ = 1.5
    #the log characteristic function is regular at 0: dual numbers give the cumulants of the Taylor expansion
    @test isapprox(collect(CharFuncPricing.logMgfCumulants(s -> CharFuncPricing.logMgfFromCharFunc(cf, s, τ), 0.0)), collect(computeCumulants(cf, τ)), rtol=1e-12)
    #derivatives with respect to the parameters, through the cumulants (calibration with an automatic differentiation Jacobian)
    c2(λ) = computeCumulants(EsscherCharFunc(DefaultCharFunc(SVCJParams(HestonParams(promote(0.04, 1.5, 0.05, -0.7, 0.6, λ)[1:5]...), promote(λ, -0.1, 0.0001^2, 0.05, -0.38)...)), 0.5, τ), τ)[2]
    @test isapprox(ForwardDiff.derivative(c2, 0.47), (c2(0.47 + 1e-6) - c2(0.47 - 1e-6)) / 2e-6, rtol=1e-6)
end
