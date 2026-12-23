using CharFuncPricing, Test, ForwardDiff

@testset "SwiftParsevalCorners" begin
    #corner cases of Andersen and Lake (T=10, sigma=3, v0=1e-4), reference by Andersen-Lake with 800 points
    for (params, strikes) in ((HestonParams(1e-4, 0.1, 0.25, 0.95, 3.0), [50.0, 100.0, 101.0, 110.0, 200.0, 1000.0]),
        (HestonParams(1e-4, 0.01, 1.0, -0.95, 3.0), [100.0001, 101.0, 110.0, 200.0, 1000.0, 10000.0]))
        cf = DefaultCharFunc(params)
        ref = [priceEuropean(ALCharFuncPricer(cf, n=800), false, K, 100.0, 10.0, 1.0) for K in strikes]
        p = makeSwiftParsevalCharFuncPricer(cf, 10.0, 16384, -32.0, 32.0, 0.5)
        @test maximum(abs.([priceEuropean(p, false, K, 100.0, 10.0, 1.0) for K in strikes] .- ref)) < 1e-9
        p = makeAdaptiveSwiftParsevalCharFuncPricer(cf, 10.0; tol=1e-8, relStrike=10.0, interval=:checked, grid=:midpoint, maxJ=1 << 15)
        @test maximum(abs.([priceEuropean(p, false, K, 100.0, 10.0, 1.0) for K in strikes] .- ref)) < 1e-6
        #call-put parity
        @test priceEuropean(p, true, 110.0, 100.0, 10.0, 1.0) - priceEuropean(p, false, 110.0, 100.0, 10.0, 1.0) ≈ -10.0 atol = 1e-12
    end
end

@testset "SwiftParsevalShort" begin
    cf = DefaultCharFunc(HestonParams(0.04, 1.5, 0.04, -0.7, 0.5))
    τ = 1 / 12
    strikes = collect(80.0:5.0:120.0)
    ref = [priceEuropean(ALCharFuncPricer(cf, n=2000), false, K, 100.0, τ, 1.0) for K in strikes]
    for tol in (1e-6, 1e-8, 1e-10)
        p = makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ; tol=tol, relStrike=1.2, interval=:checked, grid=:midpoint)
        @test maximum(abs.([priceEuropean(p, false, K, 100.0, τ, 1.0) for K in strikes] .- ref)) / 100 < tol
    end
    #the grid factor only moves the aliasing images further
    p1 = makeSwiftParsevalCharFuncPricer(cf, τ, 256, -1.0, 1.0, 0.5; grid=:midpoint)
    p2 = makeSwiftParsevalCharFuncPricer(cf, τ, 512, -1.0, 1.0, 0.5; gridFactor=2, grid=:midpoint)
    @test priceEuropean(p1, false, 95.0, 100.0, τ, 1.0) ≈ priceEuropean(p2, false, 95.0, 100.0, τ, 1.0) atol = 1e-10
end

@testset "SwiftParsevalAD" begin
    x0 = [0.04, 1.5, 0.04, -0.7, 0.5]
    for make in ((cf, τ) -> makeSwiftParsevalCharFuncPricer(cf, τ, 128, 8.0, 0.5),
        (cf, τ) -> makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ; interval=:checked, grid=:midpoint),
        (cf, τ) -> makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ))
        f(x) = priceEuropean(make(DefaultCharFunc(HestonParams(x...)), 1.0), false, 90.0, 100.0, 1.0, 1.0)
        g = ForwardDiff.gradient(f, x0)
        gfd = [(f(x0 .+ 1e-6 .* (1:5 .== i)) - f(x0 .- 1e-6 .* (1:5 .== i))) / 2e-6 for i in 1:5]
        @test isapprox(g, gfd, atol=1e-6)
    end
end

@testset "SwiftParsevalTrapezoidal" begin
    #on a short interval, the periodic extension of the trapezoidal grid is much less sensitive to the truncation
    cf = DefaultCharFunc(HestonParams(0.04, 1.5, 0.04, -0.7, 0.5))
    τ = 1 / 12
    strikes = collect(80.0:5.0:120.0)
    ref = [priceEuropean(ALCharFuncPricer(cf, n=2000), false, K, 100.0, τ, 1.0) for K in strikes]
    err(grid) = maximum(abs.([priceEuropean(makeSwiftParsevalCharFuncPricer(cf, τ, 64, -0.65, 0.65, 0.5; grid=grid), false, K, 100.0, τ, 1.0) for K in strikes] .- ref))
    @test err(:trapezoidal) < 2e-8
    @test err(:trapezoidal) < err(:midpoint) / 5
    p = makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ; tol=1e-10, relStrike=1.2, L=12)
    @test maximum(abs.([priceEuropean(p, false, K, 100.0, τ, 1.0) for K in strikes] .- ref)) / 100 < 1e-10
    @test_throws ArgumentError makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ; interval=:checked)
end

@testset "SwiftParsevalSmooth" begin
    #C¹ periodic extension: lower floor on a short interval, unchanged on a wide one
    cf = DefaultCharFunc(HestonParams(0.04, 1.5, 0.04, -0.7, 0.5))
    τ = 1 / 12
    strikes = collect(80.0:5.0:120.0)
    ref = [priceEuropean(ALCharFuncPricer(cf, n=2000), false, K, 100.0, τ, 1.0) for K in strikes]
    err(p) = maximum(abs.([priceEuropean(p, false, K, 100.0, τ, 1.0) for K in strikes] .- ref)) / 100
    @test err(makeSwiftParsevalCharFuncPricer(cf, τ, 128, -0.65, 0.65, 0.5; smooth=true)) < 2e-12
    @test err(makeSwiftParsevalCharFuncPricer(cf, τ, 128, -0.65, 0.65, 0.5)) > 5e-11
    @test err(makeSwiftParsevalCharFuncPricer(cf, τ, 256, -3.0, 3.0, 0.5; smooth=true)) < 1e-11
    adaptive(L, smooth) = err(makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ; tol=1e-10, relStrike=1.2, L=L, smooth=smooth))
    @test adaptive(6, true) < 1e-9 < 1e-8 < adaptive(6, false)
    @test adaptive(8, true) < 1e-12
    @test_throws ArgumentError makeSwiftParsevalCharFuncPricer(cf, τ, 64, -0.65, 0.65, 0.5; grid=:midpoint, smooth=true)
    f(x) = priceEuropean(makeAdaptiveSwiftParsevalCharFuncPricer(DefaultCharFunc(HestonParams(x...)), 1.0; smooth=true), false, 90.0, 100.0, 1.0, 1.0)
    x0 = [0.04, 1.5, 0.04, -0.7, 0.5]
    gfd = [(f(x0 .+ 1e-6 .* (1:5 .== i)) - f(x0 .- 1e-6 .* (1:5 .== i))) / 2e-6 for i in 1:5]
    @test isapprox(ForwardDiff.gradient(f, x0), gfd, atol=1e-6)
end

@testset "DualSwift" begin
    #standard SWIFT with the sums swapped: the same prices as the FFT per strike
    cf = DefaultCharFunc(HestonParams(0.04, 1.5, 0.04, -0.7, 0.5))
    τ = 1 / 12
    strikes = collect(80.0:5.0:120.0)
    tp = makeTiltedSwiftCharFuncPricer(cf, τ, 6, 8.0; tol=1e-8)
    dp = makeDualSwiftCharFuncPricer(tp)
    sp = makeSwiftCharFuncPricer(cf, τ, 6, 8.0; tol=1e-8)
    ds = makeDualSwiftCharFuncPricer(sp)
    for K in strikes, isCall in (false, true)
        @test isapprox(priceEuropean(dp, isCall, K, 100.0, τ, 0.98), priceEuropean(tp, isCall, K, 100.0, τ, 0.98), atol=1e-12)
        @test isapprox(priceEuropean(ds, isCall, K, 100.0, τ, 0.98), priceEuropean(sp, isCall, K, 100.0, τ, 0.98), atol=1e-12)
    end
end
