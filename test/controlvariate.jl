using CharFuncPricing, Test
import ForwardDiff

#Black control variate of the half-moment variance, as in the Lewis-Laguerre pricer
cvOf(cf, τ) = CharFuncPricing.makeCVCharFunc(cf, CharFuncPricing.jyControlVariance(cf, τ, CharFuncPricing.LewisContour()))

@testset "FCC-control-variate-truncation" begin
    #1 day, small variance and large vol of vol: the difference with the Black characteristic function is negligible near u = 1, 2
    #while it is not further out. The truncation must not stop there.
    cf = DefaultCharFunc(HestonParams(1e-4, 0.01, 1e-4, -0.95, 3.0))
    τ = 1 / 365
    w = CharFuncPricing.jyControlVariance(cf, τ, CharFuncPricing.LewisContour()) * τ
    ref = FCCCharFuncPricer(cf, τ, qTol=1e-13)
    pcv = FCCCharFuncPricer(cvOf(cf, τ), τ, qTol=1e-10)
    @test pcv.b > 64
    for z in range(-4, 4, length=9)
        k = exp(-w / 2 + z * sqrt(w))
        @test isapprox(priceEuropean(pcv, k > 1, k, 1.0, τ, 1.0), priceEuropean(ref, k > 1, k, 1.0, τ, 1.0), atol=1e-11)
    end
end

#a characteristic function which behaves like φ - φ_B without being a CVCharFunc (e.g. a user-defined or wrapped difference)
struct OpaqueCF{MT,CR,CF<:CharFunc{MT,CR}} <: CharFunc{MT,CR}
    cf::CF
end
OpaqueCF(cf::CharFunc{MT,CR}) where {MT,CR} = OpaqueCF{MT,CR,typeof(cf)}(cf)
CharFuncPricing.evaluateCharFunc(p::OpaqueCF, z, τ) = CharFuncPricing.evaluateCharFunc(p.cf, z, τ)
CharFuncPricing.model(p::OpaqueCF) = CharFuncPricing.model(p.cf)
CharFuncPricing.oneim(p::OpaqueCF) = CharFuncPricing.oneim(p.cf)
CharFuncPricing.getControlVariance(p::OpaqueCF) = CharFuncPricing.getControlVariance(p.cf)
CharFuncPricing.const_pi(p::OpaqueCF) = CharFuncPricing.const_pi(p.cf)

@testset "FCC-difference-charfunc" begin
    #the truncation search must not stop where the difference is small but still growing
    cf = DefaultCharFunc(HestonParams(1e-4, 0.01, 1e-4, -0.95, 3.0))
    τ = 1 / 365
    w = CharFuncPricing.jyControlVariance(cf, τ, CharFuncPricing.LewisContour()) * τ
    ref = FCCCharFuncPricer(cf, τ, qTol=1e-13)
    pop = FCCCharFuncPricer(OpaqueCF(cvOf(cf, τ)), τ, qTol=1e-8)
    @test pop.b > 64
    for z in range(-4, 4, length=9)
        k = exp(-w / 2 + z * sqrt(w))
        @test isapprox(priceEuropean(pop, k > 1, k, 1.0, τ, 1.0), priceEuropean(ref, k > 1, k, 1.0, τ, 1.0), atol=1e-11)
    end
    #the round-off floor must be the one of the terms, not of the difference: no refinement into noise
    cg = DefaultCharFunc(CGMYParams(1.0, 5.0, 10.0, 0.5))
    τ = 1 / 52
    pcv = FCCCharFuncPricer(cvOf(cg, τ), τ, qTol=1e-12)
    pop = FCCCharFuncPricer(OpaqueCF(cvOf(cg, τ)), τ, qTol=1e-12)
    @test length(pop.centers) <= 2 * length(pcv.centers)
end

@testset "Filon-Boole" begin
    cf = DefaultCharFunc(HestonParams(0.04, 4.0, 0.25, -0.5, 1.0))
    τ = 1.0
    ref = FCCCharFuncPricer(cf, τ, qTol=1e-13)
    ccf = cvOf(cf, τ)
    b = sqrt(2log(1e9) / (CharFuncPricing.jyControlVariance(cf, τ, CharFuncPricing.LewisContour()) * τ)) + 1
    pb = FilonCharFuncPricer(ccf, τ, tTol=1e-9, qTol=1e-9, b=b, boole=true)
    p3 = FilonCharFuncPricer(ccf, τ, tTol=1e-9, qTol=1e-9, b=b, boole=false)
    @test pb.boole && !p3.boole
    eb = maximum(abs(priceEuropean(pb, false, k, 1.0, τ, 1.0) - priceEuropean(ref, false, k, 1.0, τ, 1.0)) for k in range(0.5, 2.0, length=16))
    e3 = maximum(abs(priceEuropean(p3, false, k, 1.0, τ, 1.0) - priceEuropean(ref, false, k, 1.0, τ, 1.0)) for k in range(0.5, 2.0, length=16))
    @test eb < 1e-9
    #the same mesh integrated at a higher order
    @test eb < e3
end

@testset "SZ-DH-ForwardDiff" begin
    models = [(x -> DefaultCharFunc(SchobelZhuParams(x[1], x[2], x[3], x[4], x[5]))) => [0.2, 1.5, 0.25, -0.6, 0.3],
        (x -> DefaultCharFunc(DoubleHestonParams(HestonParams(x[1], x[2], x[3], x[4], x[5]), HestonParams(x[6], x[7], x[8], x[9], x[10])))) =>
            [0.02, 2.0, 0.03, -0.5, 0.4, 0.015, 0.5, 0.02, -0.3, 0.3]]
    τ = 1.0
    for (build, x) in models, make in ((cf, t) -> FCCCharFuncPricer(cf, t; qTol=1e-12), (cf, t) -> JoshiYangCharFuncPricer(cf, t; n=128, contour=:lewis))
        f(y) = priceEuropean(make(build(y), τ), false, 0.9, 1.0, τ, 1.0)
        g = ForwardDiff.gradient(f, x)
        h = 1e-6
        fd = [(f(x .+ h .* (1:length(x) .== i)) - f(x .- h .* (1:length(x) .== i))) / (2h) for i in eachindex(x)]
        @test isapprox(g, fd, atol=1e-8)
    end
end
