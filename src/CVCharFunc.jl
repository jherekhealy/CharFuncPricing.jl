export CVCharFunc, CVKind, InitialControlVariance, FullControlVariance, JoshiYangControlVariance

abstract type AbstractTransformation end
struct ALTransformation <: AbstractTransformation
end
transform(::ALTransformation, z::T) where {T} = (1 + z) / (1 - z)
inverseTransform(::ALTransformation, x::T) where {T} = (x - 1) / (x + 1)
transformDerivative(::ALTransformation, z::T) where {T} = 2 / (1 - z)^2
interval(::ALTransformation, ::Type{T}) where {T} = (-one(T), one(T))
isinfTransform(::ALTransformation, z::T) where {T} = z == one(T)
#u = s (1+z)/(1-z): the map of Andersen and Lake with the point u = s at the middle z = 0. A scale of the order of
#1/√(total variance) follows the width of the Lewis integrand, which grows at short maturities.
struct ScaledALTransformation{T} <: AbstractTransformation
	s::T
end
transform(t::ScaledALTransformation, z) = t.s * (1 + z) / (1 - z)
inverseTransform(t::ScaledALTransformation, x) = (x - t.s) / (x + t.s)
transformDerivative(t::ScaledALTransformation, z) = 2 * t.s / (1 - z)^2
interval(::ScaledALTransformation, ::Type{T}) where {T} = (-one(T), one(T))
isinfTransform(::ScaledALTransformation, z::T) where {T} = z == one(T)
struct LogTransformation{T} <: AbstractTransformation
	c∞::T
end
transform(t::LogTransformation, z::T) where {T} = -log(-z) / t.c∞
inverseTransform(t::LogTransformation, x::T) where {T} = -exp(-x * t.c∞)
transformDerivative(t::LogTransformation, z::T) where {T} = -one(T) / (z * t.c∞)
interval(::LogTransformation{T}, ::Type{T}) where {T} = (-one(T), zero(T))
isinfTransform(::LogTransformation, z::T) where {T} = z == zero(T)
struct IdentityTransformation{T} <: AbstractTransformation
	a::T
	b::T
end
transform(t::IdentityTransformation, z::T) where {T} = z
inverseTransform(t::IdentityTransformation, x::T) where {T} = x
transformDerivative(t::IdentityTransformation, z::T) where {T} = one(T)
interval(t::IdentityTransformation{T}, ::Type{T}) where {T} = (t.a, t.b)
isinfTransform(::IdentityTransformation, z::T) where {T} = false

struct LinearTransformation{T} <: AbstractTransformation
	slope::T
	ordinate::T
end

transform(t::LinearTransformation, z::T) where {T} = t.slope * z + t.ordinate
inverseTransform(t::LinearTransformation, x::T) where {T} = (x - t.ordinate) / t.slope
transformDerivative(t::LinearTransformation, z::T) where {T} = t.slope
interval(t::LinearTransformation{T}, ::Type{T}) where {T} = (t.a, t.b)
isinfTransform(::LinearTransformation, z::T) where {T} = false



struct BlackParams{T}
	σ::T
end

abstract type CVKind end
struct InitialControlVariance <: CVKind end
struct FullControlVariance <: CVKind end
struct JoshiYangControlVariance <: CVKind end
struct AttariControlVariance <: CVKind end

struct CVCharFunc{MAINT, CONTROLT, CR, MF <: CharFunc{MAINT, CR}, CF <: CharFunc{CONTROLT, CR}} <: CharFunc{MAINT, CR}
	main::MF
	control::CF
end
CVCharFunc{MAINT, CONTROLT, CR}(main::MF, control::CF) where {MAINT, CONTROLT, CR, MF <: CharFunc{MAINT, CR}, CF <: CharFunc{CONTROLT, CR}} =
	CVCharFunc{MAINT, CONTROLT, CR, MF, CF}(main, control)

model(cf::CVCharFunc) = model(cf.main)
oneim(cf::CVCharFunc) = oneim(cf.main)


#variance of the Black-Scholes control variate included in the characteristic function, zero when there is none.
getControlVariance(::CharFunc{MT}) where {MT} = 0.0
getControlVariance(cf::CharFunc, τ) = getControlVariance(cf)

@inline function getControlVariance(
	cf::CVCharFunc{MT, BlackParams{T}})::T where {MT, T}
	return model(cf.control).σ^2
end


function evaluateCharFunc(
	p::CVCharFunc{MAINT, CONTROLT, CR},
	z::CT,
	τ::TTIME) where {TTIME, CR, CT, MAINT, CONTROLT}
	phi = evaluateCharFunc(p.main, z, τ)
	phiB = evaluateCharFunc(p.control, z, τ)
	return phi - phiB
end

function evaluateCharFuncAndDerivative(
	p::CVCharFunc{MAINT, CONTROLT, CR},
	z::CT,
	τ::TTIME,
)::Tuple{CR, CR} where {TTIME, CR, CT, MAINT, CONTROLT}
	phi, phi_d = evaluateCharFuncAndDerivative(p.main, z, τ)
	phiB, phiB_d = evaluateCharFuncAndDerivative(p.control, z, τ)
	return (phi - phiB, phi_d - phiB_d)
end



DefaultCharFunc(params::BlackParams{T}) where {T} = DefaultCharFunc{BlackParams{T}, Complex{T}}(params)

function evaluateLogCharFunc(
	p::CVCharFunc{MAINT, CONTROLT, CR},
	z::CT,
	τ::TTIME) where {TTIME, CR, CT, MAINT, CONTROLT}
	return log(evaluateCharFunc(p, z, τ))
end

function evaluateLogCharFunc(
	cf::CharFunc{BlackParams{T}, CR},
	z::CT,
	τ::TTIME,
) where {T, CR, CT, TTIME}
	cc1 = oneim(cf)
	p = cf.model
	return -p.σ^2 * τ / 2 * z * (z + cc1)
end

function evaluateLogCharFuncAndDerivative(
	cf::CharFunc{BlackParams{T}, CR},
	z::CT,
	τ::TTIME,
)::Tuple{CR, CR} where {T, CR, CT, TTIME}
	cc1 = oneim(cf)
	p = cf.model
	phi = -p.σ^2 * τ / 2 * z * (z + cc1)
	phi_d = -p.σ^2 * τ / 2 * (2 * z + cc1)
	return phi, phi_d
end



function computeControlVariance(
	cf::CharFunc,
	τ::T, ::JoshiYangControlVariance,
) where {T}
	phid0 = imag(derivative(u -> evaluateCharFunc(cf, u - 1im, τ), eps(T))) #ForwardDiff at zero(T)wrong due to ifelse in charfunc eval
	#println("phi'(-i)=", phid0)
	return 2phid0 / τ
end

function computeControlVariance(
	cf::CharFunc,
	τ::T, ::AttariControlVariance,
) where {T}
	phid0 = -imag(derivative(u -> evaluateCharFunc(cf, u, τ), eps(T))) #ForwardDiff at zero(T)wrong due to ifelse in charfunc eval
	return 2phid0 / τ
end

normcdf(z::T) where {T} = erfc(-z / sqrt(T(2))) / 2

function blackScholes(isCall::Bool, strike, forward, variance, discountDf)
	sign = if isCall
		1
	else
		-1
	end
	sqrtVar = sqrt(variance)
	d1 = log(forward / strike) / sqrtVar + sqrtVar / 2
	d2 = d1 - sqrtVar
	nd1 = normcdf(sign * d1)
	nd2 = normcdf(sign * d2)
	price = discountDf * sign * (forward * nd1 - strike * nd2)
	return price
end

#Call or put price from the Lewis integral I = ∫_0^∞ Re[exp(-iu log(K/F)) φ(u - i/2)]/(u² + 1/4) du,
#where φ may include a Black-Scholes control variate of variance vControl (zero when there is none).
function lewisPrice(isCall::Bool, integral, strike, forward, τ, discountDf, vControl, piValue)
    correction = -discountDf * sqrt(strike * forward) / piValue * integral
    if vControl != 0
        blackPrice = blackScholes(isCall, strike, forward, vControl * τ, discountDf)
        return blackPrice + correction
    else
        callPrice = correction + discountDf * forward
        return isCall ? callPrice : callPrice - (forward - strike) * discountDf
    end
end

struct CharFuncDerivativeTag end
#log φ(z) and its derivative with respect to the real part of z, by one forward differentiation along the real axis (φ is analytic).
#Fallback for the models without an explicit derivative (the Flinn quadrature needs it). The parameters may themselves be dual numbers.
function evaluateLogCharFuncAndDerivative(p::CharFunc{MT,CR}, z, τ) where {MT,CR}
    V = promote_type(typeof(real(z)), typeof(real(zero(CR)))) #nest inside the dual numbers of the parameters, if any
    TAG = typeof(ForwardDiff.Tag(CharFuncDerivativeTag(), V))
    r = evaluateLogCharFunc(p, V(real(z)) + ForwardDiff.Dual{TAG}(zero(V), one(V)) + oneim(p) * V(imag(z)), τ)
    return complex(ForwardDiff.value(TAG, real(r)), ForwardDiff.value(TAG, imag(r))),
        complex(ForwardDiff.partials(TAG, real(r), 1), ForwardDiff.partials(TAG, imag(r), 1))
end
