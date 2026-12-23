export VarianceGammaParams, DefaultCharFunc
struct VarianceGammaParams{T}
    θ::T
    σ::T
    ν::T
end

DefaultCharFunc(params::VarianceGammaParams{Float64}) = DefaultCharFunc{VarianceGammaParams{Float64},Complex{Float64}}(params)
DefaultCharFunc(params::VarianceGammaParams{T}) where {T} = DefaultCharFunc{VarianceGammaParams{T},Complex{T}}(params)

function evaluateCharFunc(cf::CharFunc{VarianceGammaParams{T},CR}, z::CT, τ::TT) where {T,CR,CT,TT}
    p = model(cf)
    cc1 = oneim(cf)
    iz = cc1 * z
    return (1 - iz * p.ν * (p.θ + p.σ^2 * iz / 2))^(-τ / p.ν) *exp(iz*τ/p.ν*log(1+0*cc1-p.θ*p.ν-p.σ^2*p.ν/2))
    #return (1/(1 - iz*p.θ*p.ν + p.σ^2 * z^2 * p.ν / 2))^(τ/p.ν)
end

function evaluateLogCharFunc(cf::CharFunc{VarianceGammaParams{T},CR}, z::CT, τ::TT) where {T,CR,CT,TT}
    p = model(cf)
    cc1 = oneim(cf)
    iz = cc1 * z
    logValue = (-τ / p.ν) * log(1 - iz * p.ν * (p.θ + p.σ^2 * iz / 2)) +iz*τ/p.ν*log(1+0*cc1-p.θ*p.ν-p.σ^2*p.ν/2)
    #return log(return (1/(1 - iz*p.θ*p.ν + p.σ^2 * z^2 * p.ν / 2))^(τ/p.ν))
    return logValue
end

#K(s) = log E[e^{sX_τ}] = -(τ/ν) log(1 - θνs - σ²νs²/2) + sτ/ν log(1 - θν - σ²ν/2), explicit and regular where the argument
#of the first log is positive; its derivatives by dual numbers (logMgfCumulants of Swift.jl): the cumulants of the density at
#s = 0, of the Esscher tilted density at s equal to the tilt
varianceGammaLogMgf(p::VarianceGammaParams, s, τ) =
    (-τ / p.ν) * log(1 - s * p.ν * (p.θ + p.σ^2 * s / 2)) + s * τ / p.ν * log(1 - p.θ * p.ν - p.σ^2 * p.ν / 2)
tiltedCumulants(p::VarianceGammaParams, s, τ) = logMgfCumulants(x -> varianceGammaLogMgf(p, x, τ), s)
computeCumulants(cf::CharFunc{VarianceGammaParams{T},CR}, τ::TT) where {T,CR,TT} = computeCumulants(model(cf), τ)
computeCumulants(p::VarianceGammaParams, τ) = tiltedCumulants(p, zero(τ), τ)

#truncation of the Fourier integral of Filon: |φ(u)| decays as (νσ²u²/2)^(-τ/ν), and the integrand as |φ|/u²
function computeTruncation(cf::CharFunc{VarianceGammaParams{T1}}, τ::T, tol::T) where {T,T1}
    p = model(cf)
    e = τ / p.ν
    return max(((p.ν * p.σ^2 / 2)^(-e) / tol)^(1 / (2 + 2e)), T(10))
end

asymptoticLogOrder(model::VarianceGammaParams{T}) where {T} = one(T) #not true but ok for SWIFT.