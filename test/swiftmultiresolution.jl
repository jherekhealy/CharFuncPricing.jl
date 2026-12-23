using CharFuncPricing, Test, ForwardDiff

@testset "SwiftMultiresolution" begin
    #Andersen-Lake corner cases (T=10, sigma=3, v0=1e-4) and a corpus set with a sharp peak and wide tails
    cases = ((HestonParams(1e-4, 0.1, 0.25, 0.95, 3.0), 10.0, [50.0, 100.0, 101.0, 110.0, 200.0]),
        (HestonParams(1e-4, 0.01, 1.0, -0.95, 3.0), 10.0, [100.0001, 101.0, 110.0, 200.0, 1000.0]),
        (HestonParams(1e-4, 0.5, 1e-4, -0.95, 3.0), 0.5, [99.0, 99.9, 100.0, 100.1, 101.0]),
        (HestonParams(0.04, 1.5, 0.04, -0.7, 0.5), 1 / 12, collect(80.0:5.0:120.0)))
    for (params, τ, strikes) in cases
        cf = DefaultCharFunc(params)
        ref = [priceEuropean(ALCharFuncPricer(cf, n=1600), false, K, 100.0, τ, 1.0) for K in strikes]
        for smooth in (true, false)
            p = makeMultiresolutionSwiftCharFuncPricer(cf, τ; tol=1e-10, smooth=smooth)
            @test maximum(abs.([priceEuropean(p, false, K, 100.0, τ, 1.0) for K in strikes] .- ref)) < 1e-7
        end
        p = makeMultiresolutionSwiftCharFuncPricer(cf, τ; tol=1e-10)
        #call-put parity
        @test priceEuropean(p, true, 105.0, 100.0, τ, 1.0) - priceEuropean(p, false, 105.0, 100.0, τ, 1.0) ≈ -5.0 atol = 1e-12
    end
    #far fewer frequencies than the uniform grid on the cumulant interval
    cf = DefaultCharFunc(HestonParams(1e-4, 0.5, 1e-4, -0.95, 3.0))
    p = makeMultiresolutionSwiftCharFuncPricer(cf, 0.5)
    @test length(p) < 1000
    #a pure jump model
    cf = DefaultCharFunc(CGMYParams(1.0, 5.0, 10.0, 0.5, 0.0))
    τ = 1 / 12
    strikes = [0.8, 0.9, 1.0, 1.1, 1.2]
    ref = [priceEuropean(FCCCharFuncPricer(cf, τ; qTol=1e-13), false, K, 1.0, τ, 1.0) for K in strikes]
    p = makeMultiresolutionSwiftCharFuncPricer(cf, τ; tol=1e-10)
    @test maximum(abs.([priceEuropean(p, false, K, 1.0, τ, 1.0) for K in strikes] .- ref)) < 1e-8
end

@testset "SwiftMultiresolutionSmooth" begin
    #the C¹ extension of each band: far smaller error at the same A, also for strikes outside the intervals of the details
    cf = DefaultCharFunc(CGMYParams(1.0, 5.0, 10.0, 0.5, 0.0))
    τ = 1 / 12
    strikes = [0.5, 0.8, 0.9, 1.0, 1.1, 1.2, 2.0]
    ref = [priceEuropean(FCCCharFuncPricer(cf, τ; qTol=1e-13), false, K, 1.0, τ, 1.0) for K in strikes]
    err(smooth) = maximum(abs.([priceEuropean(makeMultiresolutionSwiftCharFuncPricer(cf, τ; tol=1e-13, A=35.0, smooth=smooth), false, K, 1.0, τ, 1.0) for K in strikes] .- ref))
    @test err(true) < 5e-9
    @test err(true) < err(false) / 30
end

@testset "SwiftMultiresolutionAD" begin
    x0 = [0.04, 1.5, 0.04, -0.7, 0.5]
    f(x) = priceEuropean(makeMultiresolutionSwiftCharFuncPricer(DefaultCharFunc(HestonParams(x...)), 1.0), false, 90.0, 100.0, 1.0, 1.0)
    g = ForwardDiff.gradient(f, x0)
    gfd = [(f(x0 .+ 1e-6 .* (1:5 .== i)) - f(x0 .- 1e-6 .* (1:5 .== i))) / 2e-6 for i in 1:5]
    #the finite differences may cross the discrete choices of the interval and of the centers, the derivatives do not
    @test maximum(abs.(g .- gfd)) < 1e-4
end
