module CharFuncPricing

using LinearAlgebra, SpecialFunctions, FFTW, NFFT, ForwardDiff, TaylorSeries, FastGaussQuadrature
import DoubleExponentialFormulas: quadde, quaddeo
import ForwardDiff: derivative
import Nemo
import Nemo: acb, arb, AcbField, onei
import Optim: optimize, Brent, minimizer
import Roots: find_zero, A42
import StatsBase: mean

export DefaultCharFunc, CharFunc

abstract type CharFunc{MT,CR} end

struct DefaultCharFunc{MT,CR} <: CharFunc{MT,CR} #model type, return type (e.g. Complex or acb)
    model::MT
end

@inline model(cf::DefaultCharFunc) = cf.model
Base.broadcastable(cf::CharFunc) = Ref(cf)
@inline oneim(cf::CharFunc) = 1im
@inline oneim(cf::CharFunc{MT,Complex{T}}) where {MT,T} = 1im
@inline oneim(cf::CharFunc{MT,Complex}) where {MT} = 1im
@inline Base.zero(cf::CharFunc{MT,Complex}) where {MT} = Base.zero(Float64)
@inline Base.zero(cf::CharFunc{MT,Complex{BigFloat}}) where {MT} = Base.zero(BigFloat)
@inline const_pi(cf::CharFunc{MT,Complex{T}}) where {MT,T} = T(pi)
@inline const_pi(cf::CharFunc{MT,Complex}) where {MT} = Float64(pi)

#The characteristic function is evaluated for the maturity of the pricer, when the pricer is created.
#Not written with ==, which is false for equal Nemo intervals.
checkMaturity(pricer, τ) = τ != pricer.τ && throw(DomainError(τ, "maturity is different from pricer maturity $(pricer.τ)"))

include("lambertw.jl")
include("CVCharFunc.jl")
include("Heston.jl")
include("HestonFourthDerivative.jl")
include("HestonTS.jl")
include("HestonHalfTilt.jl")
include("DoubleHeston.jl")
include("SchobelZhu.jl")
include("SchobelZhuTS.jl")
include("SVCJ.jl")
include("CGMY.jl")
include("VarianceGamma.jl")
include("NIG.jl")
include("SelfSimilar.jl")
include("Kou.jl")
include("Merton.jl")
include("JumpDiffusion.jl")
include("RoughHeston.jl")
include("Cumulants.jl")
include("Esscher.jl")
include("BlockTrigSum.jl")
include("Cos.jl")
include("CosFFT.jl")
include("CosLipton.jl")
include("CosAlpha.jl")
include("CosGP.jl")
include("quadratures.jl")
include("Flinn.jl")
include("Filon.jl")
include("NemoCharFunc.jl")
include("GaussLobatto.jl")
include("AndersenLake.jl")
include("JoshiYang.jl")
include("Swift.jl")
include("SwiftParseval.jl")
include("SwiftMultiresolution.jl")
include("ChebyshevCharFunc.jl")
include("FCC.jl")
include("PricerFactory.jl")
end
