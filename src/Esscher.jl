"""Characteristic function under the Esscher tilt `alpha` of a base model."""
struct EsscherCharFunc{MT,CR,CF<:CharFunc{MT,CR},T} <: CharFunc{MT,CR}
    cf::CF
    alpha::T
    normalizer::CR
end

model(cf::EsscherCharFunc) = model(cf.cf)

function EsscherCharFunc(cf::CharFunc{MT,CR}, alpha::T, τ) where {MT,CR,T}
    normalizer = evaluateCharFunc(cf, -oneim(cf) * alpha, τ)
    return EsscherCharFunc{MT,CR,typeof(cf),T}(cf, alpha, normalizer)
end

@inline evaluateCharFunc(cf::EsscherCharFunc, z, τ) =
    evaluateCharFunc(cf.cf, z - oneim(cf) * cf.alpha, τ) / cf.normalizer
@inline evaluateLogCharFunc(cf::EsscherCharFunc, z, τ) =
    evaluateLogCharFunc(cf.cf, z - oneim(cf) * cf.alpha, τ) - log(cf.normalizer)

function computeCumulants(cf::EsscherCharFunc, τ::T; n=4, method=:auto) where {T}
    n in (2, 4) || throw(DomainError(n, "n must be 2 or 4"))
    method in (:auto, :closed, :ad, :fft) || throw(ArgumentError("cumulant method must be :auto, :closed, :ad, or :fft"))
    m = model(cf.cf)
    isHalfHeston = cf.alpha == T(0.5) && m isa HestonParams
    if method === :closed || method === :auto
        values = tiltedCumulants(m, cf.alpha, τ)
        if values !== nothing
            return n == 4 ? values : values[1:2]
        end
        method === :closed && throw(ArgumentError(string("no closed cumulant formula for ", nameof(typeof(m)), " at alpha=", cf.alpha)))
    end
    if method === :ad
        isHalfHeston || throw(ArgumentError("the :ad cumulant route is available for Heston at alpha=0.5"))
        values = hestonHalfTiltCumulants(m, τ)
        return n == 4 ? values : values[1:2]
    end
    if method === :fft || (method === :auto && zero(T) < cf.alpha < one(T))
        cf.alpha < one(T) || throw(ArgumentError("Cauchy/FFT cumulants require an interior Esscher tilt"))
        # Taylor propagation through some model-specific square-root branches can
        # select the wrong local branch. Extract the local log-CF coefficients on
        # a small Cauchy circle instead; alpha=1 retains the one-sided Taylor path.
        nfft = 16
        radius = min(T(0.1), T(0.2) * min(cf.alpha, one(T) - cf.alpha))
        samples = [log(evaluateCharFunc(cf, radius * cis(2 * T(pi) * j / nfft), τ)) for j in 0:nfft-1]
        if eltype(samples) <: Complex{<:Union{Float32,Float64}}
            fft!(samples)
            samples ./= nfft
            coeff = j -> samples[j + 1]
        else
            #other number types (e.g. dual numbers when differentiating with respect to the model parameters): direct sums
            coeff = j -> sum(samples[k + 1] * cis(-2 * T(pi) * j * k / nfft) for k in 0:nfft-1) / nfft
        end
        values = (imag(coeff(1)) / radius,
            -2 * real(coeff(2)) / radius^2,
            24 * real(coeff(4)) / radius^4)
        return n == 4 ? values : values[1:2]
    end
    t = Taylor1(T, n + 1)
    cft = evaluateLogCharFunc(cf, t, τ)
    (cft isa Taylor1 && length(cft.coeffs) >= n + 1) ||
        throw(ArgumentError("cumulants are unavailable for the Esscher tilted characteristic function"))
    if n == 4
        return (imag(cft.coeffs[2]), -real(cft.coeffs[3]) * 2,
            real(cft.coeffs[5]) * 24)
    elseif n == 2
        return (imag(cft.coeffs[2]), -real(cft.coeffs[3]) * 2)
    end
    throw(DomainError(n, "n must be 2 or 4"))
end

"""
    tiltedCumulants(model, α, τ)

Cumulants `(K'(α), K''(α), K''''(α))` of the Esscher tilted density in closed form, where `K(s) = log E[e^{sX_τ}]` is the
cumulant generating function of the log-forward, or `nothing` when the model has no such formula at `α`.
`α = 0` gives the cumulants of the density itself.
"""
tiltedCumulants(m, α, τ) = nothing
function tiltedCumulants(m::HestonParams, α, τ)
    iszero(α) && return computeCumulants(m, τ)
    α == one(α) / 2 || return nothing
    #dual numbers or other number types: nested derivatives of the explicit log-mgf
    return m isa HestonParams{Float64} && τ isa Float64 ? hestonHalfTiltCumulantsRobust(m, τ) : hestonHalfTiltCumulants(m, τ)
end
tiltedCumulants(m::HestonTSParams{Float64,Float64}, α, τ::Float64) = α == one(α) / 2 ? hestonHalfTiltCumulantsRobust(m, τ) : nothing
#SVCJ: its log characteristic function is an explicit formula without branch, regular on the real axis of the mgf
tiltedCumulants(m::SVCJParams, α, τ) = logMgfCumulants(s -> logMgfFromCharFunc(DefaultCharFunc(m), s, τ), α)

# Closed-form Heston log-mgf K(s) = log E[exp(s X_T)]. The half-tilt
# cumulants are K'(1/2), K''(1/2), and K''''(1/2), evaluated by nested dual
# numbers on this explicit affine formula (rather than differentiating through
# the characteristic-function square-root branch selector).
@inline function hestonLogMgf(p::HestonParams, s, τ)
    κ, θ, σ, ρ, v0 = p.κ, p.θ, p.σ, p.ρ, p.v0
    β = κ - ρ * σ * s
    d = sqrt(β^2 + σ^2 * s * (one(s) - s))
    αterm = -σ^2 * s * (one(s) - s)
    γ = ForwardDiff.value(real(β)) >= 0 ? αterm / (β + d) : β - d
    g = γ / (β + d)
    e = exp(-d * τ)
    logRatio = log1p(-g * e) - log1p(-g)
    A = κ * θ / σ^2 * (γ * τ - 2 * logRatio)
    B = γ / σ^2 * (one(e) - e) / (one(e) - g * e)
    return A + v0 * B
end

hestonHalfTiltCumulants(p::HestonParams, τ) = logMgfCumulants(s -> hestonLogMgf(p, s, τ), one(τ) / 2)

"""
    logMgfCumulants(K, s)

`(K'(s), K''(s), K''''(s))` of a cumulant generating function `K`, evaluated on the real axis, by nested dual numbers.
`K` must be an explicit formula, regular at `s`: no branch on the value of its argument, no removable singularity.
"""
function logMgfCumulants(K, s)
    K1(x) = derivative(K, x)
    K2(x) = derivative(K1, x)
    K3(x) = derivative(K2, x)
    K4(x) = derivative(K3, x)
    return (K1(s), K2(s), K4(s))
end

#log E[e^{sX}] = log φ(-is), real for real s in the strip of the moment generating function
logMgfFromCharFunc(cf::CharFunc, s, τ) = real(evaluateLogCharFunc(cf, -oneim(cf) * s, τ))
