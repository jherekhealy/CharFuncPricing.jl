export SwiftParsevalCharFuncPricer, makeSwiftParsevalCharFuncPricer, makeAdaptiveSwiftParsevalCharFuncPricer

"""
FFT-free SWIFT on the contour `Im(z) = -α`, with the damped covered-call payoff.

With the same quadrature rule for the density and the payoff coefficients of SWIFT and as many wavelets as
frequencies, the wavelet sum collapses to a quadrature of step `h = 2π/(b-a)` on Parseval's identity
`∫_a^b f_α(y) ṽ(y) dy = (1/π) ∫_0^∞ Re[f̂_α(u) conj(G(u))] du`, where `G` is the transform of the damped payoff
truncated to `[a,b]`. The trapezoidal frequencies `u_j = (j-1)h` (default, `grid=:trapezoidal`) imply a periodic
extension of the truncated payoff, the mid-point frequencies `u_j = (j-1/2)h` (`grid=:midpoint`) an anti-periodic one,
which is much more sensitive to the truncation of the density. The frequencies do not depend on the number of terms `J`.
Each strike costs `J` complex multiplications (`blockTrigSum`).
"""
struct SwiftParsevalCharFuncPricer{T}
    τ::T
    a::T
    b::T
    α::T
    h::T
    u::Vector{T}
    w::Vector{Complex{T}}    # f̂_j conj(1/q1 - 1/q2): strike-dependent part
    fhat::Vector{Complex{T}} # f̂_j = ϕ(u_j - iα)/ϕ(-iα)
    sA::T                    # Σ Re[f̂_j conj(-e^{q1 a}/q1)]
    sB::T                    # Σ Re[f̂_j conj(e^{q2 b}/q2)], multiplied by K/F
    sBelow::T                # Σ Re[f̂_j conj((e^{q2 b} - e^{q2 a})/q2)]: strike below the interval, multiplied by K/F
    sAbove::T                # Σ Re[f̂_j conj((e^{q1 b} - e^{q1 a})/q1)]: strike above the interval
    normalizer::Complex{T}
end

Base.length(p::SwiftParsevalCharFuncPricer) = length(p.u)

"""Interval `c1 ± L sqrt(|c2| + sqrt(|c4|))` from the cumulants of the tilted density."""
function swiftParsevalInterval(tilted, τ, L; cumulantMethod=:auto)
    c1, c2, c4 = computeCumulants(tilted, τ; method=cumulantMethod)
    width = L * sqrt(abs(c2) + sqrt(abs(c4)))
    return c1 - width, c1 + width
end

"""
    makeSwiftParsevalCharFuncPricer(cf, τ, J, a, b, α)
    makeSwiftParsevalCharFuncPricer(cf, τ, J, L, α)

FFT-free SWIFT with `J` frequencies on the interval `[a,b]`, or on the cumulant interval of width parameter `L`.
Keyword `smooth=true` (trapezoidal grid only) makes the periodic extension of the payoff C¹, by a cosine correction at the
frequency π/(b-a) of exactly known value: one more evaluation of the characteristic function, no extra cost per strike.
"""
function makeSwiftParsevalCharFuncPricer(cf::CharFunc, τ::T, J::Int, L::Real, α::T; cumulantMethod=:auto, kwargs...) where {T}
    tilted = EsscherCharFunc(cf, α, τ)
    a, b = swiftParsevalInterval(tilted, τ, L; cumulantMethod=cumulantMethod)
    return makeSwiftParsevalCharFuncPricer(cf, τ, J, a, b, α; kwargs...)
end

function makeSwiftParsevalCharFuncPricer(cf::CharFunc, τ::T, J::Int, a::Real, b::Real, α::T; gridFactor::Real=1, grid::Symbol=:trapezoidal, smooth::Bool=false) where {T}
    smooth && (grid != :trapezoidal || gridFactor != 1) && throw(ArgumentError("smooth=true requires grid=:trapezoidal and gridFactor=1"))
    0 < α < 1 || throw(DomainError(α, "the Esscher tilt must lie strictly between 0 and 1"))
    a < b || throw(DomainError((a, b), "the interval must have positive width"))
    J >= 1 || throw(DomainError(J, "J must be positive"))
    tilted = EsscherCharFunc(cf, α, τ)
    S = promote_type(T, typeof(a), typeof(b), real(typeof(tilted.normalizer)))
    gridFactor >= 1 || throw(DomainError(gridFactor, "the grid half-width must not be smaller than the payoff half-width"))
    h = 2 * S(pi) / (gridFactor * (S(b) - S(a))) #aliasing images at the distance gridFactor (b-a)
    offset = swiftGridOffset(S, grid)
    u = [(j - offset) * h for j in 1:J]
    psi = map(x -> evaluateCharFunc(cf, x - im * S(α), S(τ)), u)
    half = smooth ? evaluateCharFunc(cf, h / 2 - im * S(α), S(τ)) : zero(eltype(psi))
    return swiftParsevalFromSamples(tilted.normalizer, S(τ), S(a), S(b), S(α), h, u, psi; smooth=smooth, half=half)
end

#mid-point frequencies (j-1/2)h, of anti-periodic extension, or trapezoidal frequencies (j-1)h, of periodic extension
function swiftGridOffset(S, grid::Symbol)
    grid in (:midpoint, :trapezoidal) || throw(ArgumentError("unknown grid $grid, expected :midpoint or :trapezoidal"))
    return grid == :midpoint ? S(0.5) : one(S)
end

#smooth=true: C¹ periodic extension. g = A cos(ω(y-a)) + B sin(ω(y-a)), ω = π/(b-a) = h/2, 2A = ṽ(b) - ṽ(a),
#2ωB = ṽ'(b) - ṽ'(a), is added to the payoff: as g(b) = -g(a) and g'(b) = -g'(a), the periodic extension of ṽ + g is C¹.
#Its exact value Re[(A - iB) e^{-iωa} ϕ(ω-iα)]/ϕ(-iα) is subtracted, with one evaluation `half = ϕ(ω-iα)`. For a strike
#inside [a,b], A and B are linear in e^{(1-α)a} and K/F: the correction only changes the constants sA and sB.
function swiftParsevalFromSamples(norm, τ::T, a::T, b::T, α::T, h::T, u::Vector{T}, psi; smooth::Bool=false, half=zero(eltype(psi))) where {T}
    invNorm = inv(norm)
    J = length(u)
    w = Vector{Complex{T}}(undef, J)
    fhat = Vector{Complex{T}}(undef, J)
    ea, eb = exp((1 - α) * a), exp(-α * b)
    sA, sB = zero(T), zero(T)
    sBelow, sAbove = zero(T), zero(T)
    eaα, ebα, ea1, eb1 = exp(-α * a), exp(-α * b), exp((1 - α) * a), exp((1 - α) * b)
    p1, p2 = zero(T), zero(T) #Σ Re[f̂ conj(G)] for the payoffs cos(ω(y-a)) and sin(ω(y-a)) on [a,b]
    ω = pi / (b - a)
    ema = cis(-ω * a)
    ewa, ewb = cis(ω * a), cis(ω * b)
    @inbounds for j in 1:J
        uj = u[j]
        f = psi[j] * invNorm
        iszero(uj) && (f /= 2) #trapezoidal weight of the zero frequency
        fhat[j] = f
        q1 = complex(1 - α, uj)
        q2 = complex(-α, uj)
        iq1, iq2 = inv(q1), inv(q2) #two inversions, the divisions below are multiplications
        w[j] = f * conj(iq1 - iq2)
        ca, cb = cis(uj * a), cis(uj * b)
        ca1, cb1, ca2, cb2 = ca * iq1, cb * iq1, ca * iq2, cb * iq2
        sA -= ea * real(f * conj(ca1))
        sB += eb * real(f * conj(cb2))
        sBelow += real(f * conj(ebα * cb2 - eaα * ca2))
        sAbove += real(f * conj(eb1 * cb1 - ea1 * ca1))
        if smooth #transforms on [a,b] of cos(ω(y-a)) and sin(ω(y-a)), from E(s) = ∫_a^b e^{isy} dy
            Ep = (cb * ewb - ca * ewa) * complex(zero(T), -inv(uj + ω)) #1/(i s) = -i/s, s real
            Em = (cb * conj(ewb) - ca * conj(ewa)) * complex(zero(T), -inv(uj - ω))
            p1 += real(f * conj((ema * Ep + conj(ema) * Em) / 2))
            p2 += real(f * conj((ema * Ep - conj(ema) * Em) / (2im)))
        end
    end
    if smooth #the integral is the sum times h/π
        z = ema * half * invNorm
        qc, qs = p1 - pi / h * real(z), p2 - pi / h * imag(z) #sum minus exact value, for cos and sin
        #ṽ(a) = e^{(1-α)a}, ṽ'(a) = (1-α)ṽ(a); ṽ(b) = (K/F)e^{-αb}, ṽ'(b) = -αṽ(b)
        sA += ea * (-qc / 2 - (1 - α) / (2ω) * qs)
        sB += eb * (qc / 2 - α / (2ω) * qs)
    end
    return SwiftParsevalCharFuncPricer{T}(τ, a, b, α, h, u, w, fhat, sA, sB, sBelow, sAbove, Complex{T}(norm))
end

"""Σ_j Re[w_j e^{-i u_j k}] on the uniform frequencies u_j = u_1 + (j-1)h, by `blockTrigSum`."""
swiftParsevalStrikeSum(p::SwiftParsevalCharFuncPricer, k) = isempty(p.u) ? zero(p.h) : blockTrigSum(p.w, eachindex(p.w), -p.u[1] * k, -p.h * k)

function priceEuropean(p::SwiftParsevalCharFuncPricer{T}, isCall::Bool, strike::Real,
        forward::Real, τ::Real, discountDf::Real) where {T}
    τ == p.τ || throw(DomainError(τ, "maturity is different from pricer maturity $(p.τ)"))
    a, b, α = p.a, p.b, p.α
    k = log(strike / forward)
    ratio = strike / forward
    e = if k <= a #damped payoff (K/F) e^{-αy} on the whole interval
        ratio * p.sBelow
    elseif k >= b #damped payoff e^{(1-α)y} on the whole interval
        p.sAbove
    else
        exp((1 - α) * k) * swiftParsevalStrikeSum(p, k) + p.sA + ratio * p.sB
    end
    capRatio = real(p.normalizer) * e * p.h / pi
    call = discountDf * forward * (1 - capRatio)
    put = discountDf * (strike - forward * capRatio)
    return isCall ? call : put
end

"""
    makeAdaptiveSwiftParsevalCharFuncPricer(cf, τ; α=0.5, tol=1e-8, relStrike=1.0, L=8, maxJ=8192, rule=:geometric, interval=:cumulants, grid=:trapezoidal)

FFT-free SWIFT on the cumulant interval of width parameter `L`, with an adaptive number of frequencies.
`relStrike` bounds `(K/F)^(1-α)` over the strikes to be priced, as for `makeAdaptiveCosAlphaCharFuncPricer`.

- `rule=:cos`: cut-off frequency of the checked adaptive COS rule, that is `J = ⌈N/2⌉` where `N` is the COS term count.
- `rule=:geometric`: model-free. The frequencies are appended one at a time, and the evaluation stops when the
  geometric estimate of the remaining terms, `t_J ρ/(1-ρ)` with the local decay ratio `ρ` of `|ϕ(u_j - iα)|`
  over the last 8 frequencies, falls below `tol` (on the scale of the price divided by the forward).
  The frequencies are evaluated by blocks of 16, and the estimate checked at the end of each block.
  The term bound `t_j` includes the `1/u²` strike part and the `1/u` part of the payoff jumps at `a` and `b`.

`interval=:checked` (with `grid=:midpoint` only) verifies the interval a posteriori: the damped payoff is bounded by `relStrike`, so the truncation
error, divided by the forward, is bounded by `relStrike |ϕ(-iα)|` times the mass of the tilted density outside `[a,b]`.
The mid-point rule applied to the indicator of `[a,b]` underestimates the mass by about twice the mass outside
(the first aliasing images have a negative sign). While `relStrike |ϕ(-iα)| (1 - mass) > tol`, the half-width is
multiplied by `widen` (at most `maxWiden` times) and the frequencies are evaluated again.
"""
function makeAdaptiveSwiftParsevalCharFuncPricer(cf::CharFunc, τ::T; α::Real=0.5, tol::Real=1e-8, relStrike::Real=1.0,
        L::Real=8.0, maxJ::Int=8192, minJ::Int=16, rule::Symbol=:geometric, cumulantMethod=:auto,
        interval::Symbol=:cumulants, widen::Real=1.5, maxWiden::Int=6, grid::Symbol=:trapezoidal, smooth::Bool=false) where {T}
    smooth && grid != :trapezoidal && throw(ArgumentError("smooth=true requires grid=:trapezoidal"))
    α, tol, relStrike = T(α), T(tol), T(relStrike)
    rule in (:cos, :geometric) || throw(ArgumentError("unknown rule $rule, expected :geometric or :cos"))
    interval in (:cumulants, :checked) || throw(ArgumentError("unknown interval $interval, expected :cumulants or :checked"))
    #the periodic aliasing images of the trapezoidal grid add up to the whole mass: the mass check needs the mid-point grid
    interval == :checked && grid != :midpoint && throw(ArgumentError("interval=:checked requires grid=:midpoint"))
    tilted = EsscherCharFunc(cf, α, τ)
    a, b = swiftParsevalInterval(tilted, τ, L; cumulantMethod=cumulantMethod)
    p = swiftParsevalAdaptiveSample(cf, tilted, τ, a, b, α, tol, relStrike, maxJ, minJ, rule, grid; smooth=smooth)
    interval == :cumulants && return p
    scale = abs(ForwardDiff.value(real(tilted.normalizer))) * ForwardDiff.value(relStrike)
    for _ in 1:maxWiden
        scale * swiftParsevalMassGap(p) > ForwardDiff.value(tol) || break
        center, half = (a + b) / 2, (b - a) / 2 * widen
        a, b = center - half, center + half
        p = swiftParsevalAdaptiveSample(cf, tilted, τ, a, b, α, tol, relStrike, maxJ, minJ, rule, grid; smooth=smooth)
    end
    return p
end

"""`1 -` the mass of the tilted density on `[a,b]`, by the mid-point rule of the pricer (about twice the mass outside)."""
function swiftParsevalMassGap(p::SwiftParsevalCharFuncPricer)
    a, b = ForwardDiff.value(p.a), ForwardDiff.value(p.b)
    s = 0.0
    @inbounds for j in eachindex(p.u)
        uj = ForwardDiff.value(p.u[j])
        f = complex(ForwardDiff.value(real(p.fhat[j])), ForwardDiff.value(imag(p.fhat[j])))
        s += iszero(uj) ? real(f) * (b - a) : real(f * conj((cis(uj * b) - cis(uj * a)) / (im * uj)))
    end
    return abs(1 - s * ForwardDiff.value(p.h) / pi)
end

function swiftParsevalAdaptiveSample(cf::CharFunc, tilted, τ::T, a, b, α::T, tol::T, relStrike::T, maxJ::Int, minJ::Int, rule::Symbol, grid::Symbol; smooth::Bool=false) where {T}
    if rule == :cos
        width = (b - a) / 2
        N = adaptiveCosTermCount(cf, tilted, τ, α, tol, relStrike, width, 2maxJ, false, :checked)
        return makeSwiftParsevalCharFuncPricer(cf, τ, min(maxJ, cld(N, 2)), a, b, α; grid=grid, smooth=smooth)
    end
    S = promote_type(T, typeof(a), typeof(b), real(typeof(tilted.normalizer)))
    a, b = S(a), S(b)
    h = 2 * S(pi) / (b - a)
    av, bv, αv = Float64(ForwardDiff.value(a)), Float64(ForwardDiff.value(b)), Float64(ForwardDiff.value(α))
    c = (bv - av) / 2
    r = Float64(ForwardDiff.value(relStrike))
    jumps = exp((1 - αv) * av) + r^(1 / (1 - αv)) * exp(-αv * bv) #payoff jumps at a and b
    offset = swiftGridOffset(S, grid)
    first = evaluateCharFunc(cf, (1 - offset) * h - im * S(α), S(τ))
    S = promote_type(S, real(typeof(first)))
    h, offset = S(h), S(offset)
    u = S[(1 - offset) * h]
    psi = Complex{S}[first]
    mags = Float64[abs(complex(ForwardDiff.value(real(first)), ForwardDiff.value(imag(first))))]
    block, lag = 16, 8
    #frequencies are evaluated by blocks of 16, the tail estimate is checked at the end of each block
    while length(u) < maxJ
        j0 = length(u)
        jn = min(j0 + block, maxJ)
        for j in j0+1:jn
            uj = (j - offset) * h
            push!(u, uj)
            v = evaluateCharFunc(cf, uj - im * S(α), S(τ))
            push!(psi, v)
            push!(mags, abs(complex(ForwardDiff.value(real(v)), ForwardDiff.value(imag(v)))))
        end
        jn >= max(minJ, lag + 1) || continue
        ρ = (mags[jn] / mags[jn-lag])^(1 / lag)
        ρ < 1 || continue
        ujv = Float64(ForwardDiff.value(u[jn]))
        t = mags[jn] * (r / ujv^2 + jumps / ujv) / c
        t * ρ / (1 - ρ) < tol && break
    end
    half = smooth ? evaluateCharFunc(cf, h / 2 - im * S(α), S(τ)) : zero(eltype(psi))
    return swiftParsevalFromSamples(tilted.normalizer, S(τ), S(a), S(b), S(α), h, u, psi; smooth=smooth, half=half)
end
