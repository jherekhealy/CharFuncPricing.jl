# Implementation of Joshi and Yang's controlled Fourier inversion, with
# Gauss-Laguerre quadrature on the JY, Lewis, and Attari contours.
# The default (:joshi) retains the original u-i formulation.

using FastGaussQuadrature
import ForwardDiff: derivative
export JoshiYangCharFuncPricer

abstract type AbstractJYContour end
struct JoshiContour <: AbstractJYContour end
struct LewisContour <: AbstractJYContour end
struct AttariContour <: AbstractJYContour end

function jyContour(contour::Symbol)
    contour === :joshi && return JoshiContour()
    contour === :lewis && return LewisContour()
    contour === :attari && return AttariContour()
    throw(ArgumentError("unknown Joshi-Yang contour $contour; use :joshi, :lewis, or :attari"))
end

function jyControlVariance(cf::CharFunc, τ::T, ::JoshiContour) where {T}
    return abs(computeControlVariance(cf, τ, JoshiYangControlVariance()))
end

function jyControlVariance(cf::CharFunc, τ::T, ::LewisContour) where {T}
    phiHalf = evaluateCharFunc(cf, -oneim(cf) / 2, τ)
    moment = real(phiHalf)
    if !isfinite(moment) || moment <= zero(T)
        throw(DomainError(phiHalf, "Lewis contour control requires a finite positive half moment E[F^(1/2)]"))
    end
    return max(-T(8) * log(moment) / τ, zero(T))
end

function jyControlVariance(cf::CharFunc, τ::T, ::AttariContour) where {T}
    return abs(computeControlVariance(cf, τ, AttariControlVariance()))
end

struct JoshiYangCharFuncPricer{T, CR, C<:AbstractJYContour, Q}
    τ::T
    w::Array{Q, 1}
    x::Array{Q, 1}
    phi::Array{CR, 1}
    vControl::Q
    pi::Q
    scale::Q
    contour::C

    function JoshiYangCharFuncPricer(
        cf::CharFunc{MAINT, CR}, τ::T;
        n=64, isScaled=true, contour=:joshi,
    ) where {MAINT, CR, T}
        c = jyContour(contour)
        blackVariance = jyControlVariance(cf, τ, c)
        phicv = makeCVCharFunc(cf, blackVariance)

        # This is the same scaling rule as the original JY implementation.
        # Keeping it here for all contours makes short-expiry comparisons fair.
        scale = if isScaled
            vAtm = try
                abs(computeControlVariance(cf, τ, FullControlVariance()))
            catch
                blackVariance
            end
            totVar = max(vAtm, blackVariance) * τ
            totVar > 0 ? min(4 * sqrt(totVar), one(T)) : one(T)
        else
            one(T)
        end
        scale = max(scale, T(1e-4))

        x, w = jyLaguerreRule(n)
        Q = promote_type(eltype(x), typeof(scale), typeof(blackVariance), typeof(const_pi(cf)))
        x, w = Q.(x), Q.(w)
        @inbounds for i in eachindex(w)
            if w[i] != 0 && x[i] < 600
                w[i] = (w[i] * exp(x[i])) / scale
            else
                w[i] = zero(T)
            end
        end
        x ./= scale
        iPure = oneim(cf)
        phi = jyContourIntegrand(phicv, x, τ, iPure, c)
        zeroNonFiniteTail!(phi, x, w)
        return new{T, CR, typeof(c), Q}(τ, w, x, phi, blackVariance, const_pi(cf), scale, c)
    end

    # Custom nodes/weights are interpreted in the selected contour's native
    # integration variable; the caller remains responsible for scaling them.
    function JoshiYangCharFuncPricer(
        cf::CharFunc{MAINT, CR}, τ::T, x::AbstractArray{T}, w::AbstractArray{T};
        contour=:joshi,
    ) where {MAINT, CR, T}
        c = jyContour(contour)
        blackVariance = jyControlVariance(cf, τ, c)
        phicv = makeCVCharFunc(cf, blackVariance)
        phi = jyContourIntegrand(phicv, x, τ, oneim(cf), c)
        zeroNonFiniteTail!(phi, x, w)
        Q = promote_type(eltype(x), typeof(blackVariance), typeof(const_pi(cf)))
        return new{T, CR, typeof(c), Q}(τ, Q.(w), Q.(x), phi, blackVariance, const_pi(cf), one(Q), c)
    end
end

#Gauss-Laguerre nodes and weights, computed once per n (their computation costs more than pricing a few strikes)
const JY_LAGUERRE_RULES = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
const JY_LAGUERRE_LOCK = ReentrantLock()
function jyLaguerreRule(n::Int)
    x, w = lock(JY_LAGUERRE_LOCK) do
        get!(() -> gausslaguerre(n), JY_LAGUERRE_RULES, n)
    end
    return copy(x), copy(w)
end

function jyContourIntegrand(phicv, x, τ, iPure, ::JoshiContour)
    return @. evaluateCharFunc(phicv, x - iPure, τ) / (x * (x - iPure))
end
function jyContourIntegrand(phicv, x, τ, iPure, ::LewisContour)
    return @. evaluateCharFunc(phicv, x - iPure / 2, τ) / (x^2 + one(x) / 4)
end
function jyContourIntegrand(phicv, x, τ, iPure, ::AttariContour)
    return @. evaluateCharFunc(phicv, x, τ) / (one(x) + x^2)
end

Base.broadcastable(p::JoshiYangCharFuncPricer) = Ref(p)
Base.broadcastable(p::CVCharFunc) = Ref(p)


makeCVCharFunc(cf::CharFunc{MAINT, CR}, blackVariance::T) where {MAINT, CR, T} =
	if blackVariance == zero(T)
		cf
	else
		blackCf = DefaultCharFunc{BlackParams{T}, CR}(
			BlackParams{T}(sqrt(blackVariance)),
		)
		CVCharFunc(cf, blackCf)
	end



function checkJYMaturity(p, τ)
    τ == p.τ || throw(DomainError(τ, string("maturity is different from pricer maturity ", p.τ)))
end

function priceEuropean(
    p::JoshiYangCharFuncPricer{T, CR, JoshiContour, Q},
    isCall::Bool, strike::T, forward::T, τ::T, discountDf::T,
) where {T, CR, Q}
    checkJYMaturity(p, τ)
    freq = log(forward / strike)
    integral = sum([wi * real(phii * exp(xi * freq * 1im)) for (phii, xi, wi) in zip(p.phi, p.x, p.w)])
    correction = -discountDf / p.pi * integral * forward
    if p.vControl != 0
        return blackScholes(isCall, strike, forward, p.vControl * p.τ, discountDf) + correction
    end
    callPrice = correction + discountDf * forward / 2
    return isCall ? callPrice : callPrice - (forward - strike) * discountDf
end

function priceEuropean(
    p::JoshiYangCharFuncPricer{T, CR, LewisContour, Q},
    isCall::Bool, strike::T, forward::T, τ::T, discountDf::T,
) where {T, CR, Q}
    checkJYMaturity(p, τ)
    freq = log(strike / forward)
    integral = sum([wi * real(phii * exp(-xi * freq * 1im)) for (phii, xi, wi) in zip(p.phi, p.x, p.w)])
    correction = -discountDf * sqrt(strike * forward) / p.pi * integral
    return blackScholes(isCall, strike, forward, p.vControl * p.τ, discountDf) + correction
end

function priceEuropean(
    p::JoshiYangCharFuncPricer{T, CR, AttariContour, Q},
    isCall::Bool, strike::T, forward::T, τ::T, discountDf::T,
) where {T, CR, Q}
    checkJYMaturity(p, τ)
    logMoneyness = log(strike / forward)
    integral = zero(Q)
    @inbounds for (phii, xi, wi) in zip(p.phi, p.x, p.w)
        c, s = cos(xi * logMoneyness), sin(xi * logMoneyness)
        a = (real(phii) + imag(phii) / xi) * c + (imag(phii) - real(phii) / xi) * s
        integral += wi * a
    end
    correction = -discountDf * strike / p.pi * integral
    return blackScholes(isCall, strike, forward, p.vControl * p.τ, discountDf) + correction
end


# Characteristic functions computed by explicit schemes may be non-finite only
# in the far tail. Drop those nodes only when their weighted contribution is negligible.
function zeroNonFiniteTail!(phi::AbstractVector, x::AbstractVector, w::AbstractVector)
    bad = findall(v -> !isfinite(v), phi)
    isempty(bad) && return phi
    good = findall(isfinite, phi)
    isempty(good) && throw(DomainError(x[bad[1]], "the characteristic function is not finite at any node"))
    xLast = maximum(x[good])
    if minimum(x[bad]) <= xLast
        throw(DomainError(minimum(x[bad]), "the characteristic function is not finite at a node below a finite one"))
    end
    iLast = good[argmax(x[good])]
    scale = maximum(i -> abs(w[i] * phi[i]), good)
    if abs(w[iLast] * phi[iLast]) > sqrt(eps(real(eltype(phi)))) * scale
        throw(DomainError(minimum(x[bad]), "the characteristic function is not finite while the integrand is not negligible, increase its accuracy"))
    end
    phi[bad] .= zero(eltype(phi))
    return phi
end
