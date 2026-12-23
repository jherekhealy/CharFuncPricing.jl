using Test, CharFuncPricing
import CharFuncPricing: computeCumulants, evaluateLogCharFunc, EsscherCharFunc

#closed-form cumulants of the Esscher tilted density (tiltedCumulants) against the Cauchy circle of the log characteristic
#function in BigFloat, which needs no model-specific formula (in Float64, the circle loses up to 3e-7 on c4 by cancellation);
#the cumulants of the density against the Taylor expansion of the log characteristic function
@testset "TiltedCumulants" begin
    h1(T) = HestonParams(T(0.04), T(1.5), T(0.05), T(-0.7), T(0.6))
    h2(T) = HestonParams(T(0.49), T(1.2), T(0.15), T(-0.5), T(0.2))
    #name, model of the number type T, whether a Taylor series goes through the log characteristic function (not for CGMY)
    models = [
        ("CGMY Y=0.5", T -> CGMYParams(T(1), T(5), T(10), T(0.5), T(0.2)), false),
        ("CGMY Y=1", T -> CGMYParams(T(0.5), T(5), T(10), T(1), T(0.1)), false),
        ("CGMY Y=1.5", T -> CGMYParams(T(0.1), T(4), T(8), T(1.5)), false),
        ("NIG", T -> NIGParams(T(8), T(-3), T(0.4)), true),
        ("variance gamma", T -> VarianceGammaParams(T(-0.14), T(0.12), T(0.2)), true),
        ("double Heston", T -> DoubleHestonParams(h1(T), h2(T)), true),
        ("Merton", T -> MertonParams(T(0.2), T(0.8), T(-0.15), T(0.25)), true),
        ("Kou", T -> KouParams(T(0.16), T(1), T(0.4), T(10), T(5)), true),
        ("Bates", T -> BatesParams(h1(T), T(0.3), T(-0.12), T(0.18)), true),
        ("Heston-Kou", T -> HestonKouParams(h1(T), T(0.5), T(0.3), T(25), T(10)), true),
        ("SVCJ", T -> SVCJParams(h1(T), T(0.47), T(-0.1), T(0.0001)^2, T(0.05), T(-0.38)), true)]
    τ = 0.75
    setprecision(BigFloat, 128) do
        for (name, model, taylor) in models
            cf = DefaultCharFunc(model(Float64))
            @testset "$name" begin
                if taylor
                    l = evaluateLogCharFunc(cf, CharFuncPricing.TaylorSeries.Taylor1(Float64, 5), τ)
                    @test isapprox(collect(computeCumulants(cf, τ)), [imag(l.coeffs[2]), -2real(l.coeffs[3]), 24real(l.coeffs[5])], rtol=1e-10)
                end
                #Heston has a closed form at α = 1/2 only
                hasHeston = model(Float64) isa Union{DoubleHestonParams,CharFuncPricing.HestonJumpParams}
                for α in (hasHeston ? (0.5,) : (0.25, 0.5, 0.75))
                    tilted = EsscherCharFunc(cf, α, τ)
                    closed = computeCumulants(tilted, τ; method=:closed)
                    ref = computeCumulants(EsscherCharFunc(DefaultCharFunc(model(BigFloat)), big(α), big(τ)), big(τ); method=:fft)
                    @test isapprox(collect(closed), Float64.(collect(ref)), rtol=1e-12)
                    @test computeCumulants(tilted, τ) == closed #the default route
                end
            end
        end
    end
    #Heston at α = 1/4: no closed form, the default route falls back to the Cauchy circle
    tilted = EsscherCharFunc(DefaultCharFunc(BatesParams(h1(Float64), 0.3, -0.12, 0.18)), 0.25, τ)
    @test_throws ArgumentError computeCumulants(tilted, τ; method=:closed)
    @test computeCumulants(tilted, τ) == computeCumulants(tilted, τ; method=:fft)
end
