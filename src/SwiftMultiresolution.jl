export MultiresolutionSwiftCharFuncPricer, makeMultiresolutionSwiftCharFuncPricer

"""
Multiresolution FFT-free SWIFT on the contour `Im(z) = -α`, with the damped covered-call payoff.

The frequency axis is split by a smooth partition of unity `Σ_l χ_l(u) = 1` into a coarse band `[0, U_1]` and dyadic
detail bands `[U_l, U_{l+1}]`, `U_{l+1} = ratio U_l`, with transitions of relative width `β` (Meyer-type windows cos²(πν/2) with the C³ polynomial ν of Meyer, hence C⁷).
The part `χ_l f̂_α` of the transform corresponds to the density seen at the scale of the band `l`: the coarse part
carries the tails, and the details at fine scales only live near the peak. Each band is the FFT-free SWIFT of
Proposition 4.1 (trapezoidal rule of step `π/c_l`) on its own truncation interval, of half-width `c_0` (cumulant
interval) for the coarse band, and `c_l = min(c_0, A/U_l)` for the detail band `l`, so that each detail band holds
about `(1+β)A/π` frequencies, and the cost grows with `log(U)` instead of `U c_0`.
The cut-off frequency `U` is where the tail estimate `relStrike^(1-α) |ϕ(-U-iα)| / (|q₁q₂| λ)`, with `λ` the local
decay rate of `|ϕ|`, falls below `tol`. A band whose interval does not contain the log-moneyness contributes a
strike-independent sum (times `K/F` below the interval), computed once: each strike only sums the bands around it.
With `smooth=true`, the periodic extension of the payoff of each band is made C¹ by a cosine correction at the frequency
`π/(2c_l)` (see `makeSwiftParsevalCharFuncPricer`): its exact value vanishes for the detail bands, where `χ_l = 0` at this
frequency, and costs one evaluation of `ϕ` for the coarse band.
"""
struct MultiresolutionSwiftCharFuncPricer{T}
    τ::T
    α::T
    u::Vector{T}
    coef::Vector{Complex{T}}  # trapezoidal weight × χ_l(u) × f̂_α(u) / c_l
    d::Vector{Complex{T}}     # 1/q₁ - 1/q₂
    cd::Vector{Complex{T}}    # coef × d: strike-dependent part of a strike inside the interval of its band
    e1a::Vector{Complex{T}}   # e^{q₁a}/q₁, e^{q₁b}/q₁, e^{q₂a}/q₂, e^{q₂b}/q₂ on the interval of the band
    e1b::Vector{Complex{T}}
    e2a::Vector{Complex{T}}
    e2b::Vector{Complex{T}}
    first::Vector{Int}        # first index of each band
    a::Vector{T}              # interval of each band
    b::Vector{T}
    h::Vector{T}              # frequency step of each band
    below::Vector{T}          # Σ Re[coef (e^{q₂b}/q₂ - e^{q₂a}/q₂)] of each band: its sum for a strike below its interval, over K/F
    above::Vector{T}          # Σ Re[coef (e^{q₁b}/q₁ - e^{q₁a}/q₁)] of each band: its sum for a strike above its interval
    insideA::Vector{T}        # strike-independent part of each band for a strike inside its interval: insideA + (K/F) insideB,
                              # -Σ Re[coef e^{q₁a}/q₁] and Σ Re[coef e^{q₂b}/q₂], plus the C¹ correction
    insideB::Vector{T}
    U::T                      # cut-off frequency
    normalizer::Complex{T}
end

Base.length(p::MultiresolutionSwiftCharFuncPricer) = length(p.u)

#C³ polynomial step of Meyer, ν(t) + ν(1-t) = 1. A C^∞ step (1 + exp(1/t - 1/(1-t)))^{-1} is steeper in the middle of
#the transition, and its kernels leak more at the distances that matter here.
multiresolutionMeyerν(t) = t <= 0 ? zero(t) : t >= 1 ? one(t) : t^4 * (35 - 84t + 70t^2 - 20t^3)
#1 below U, 0 above (1+β)U
multiresolutionFalling(u, U, β) = cospi(multiresolutionMeyerν((u - U) / (β * U)) / 2)^2

"""
Smallest cut-off `U` with `relStrike^(1-α) |ϕ(-U-iα)| / (|q₁q₂| λ) < tol`, by Newton steps on the logarithm of the
estimate (two values of `ϕ` per step, steps limited to a factor 4, stop within about 10%).
"""
function multiresolutionCutoff(cf::CharFunc, τ, α, tol, relStrike; U0=10.0, maxit=24, maxU=1e9)
    m(u) = (z = evaluateCharFunc(cf, -u - im * α, τ); abs(complex(Float64(ForwardDiff.value(real(z))), Float64(ForwardDiff.value(imag(z))))))
    scale = Float64(ForwardDiff.value(relStrike))^(1 - Float64(ForwardDiff.value(α)))
    av = Float64(ForwardDiff.value(α))
    lt = log(Float64(ForwardDiff.value(tol)))
    U = U0
    for _ in 1:maxit
        m0 = m(U)
        if !(m0 > 0) || !isfinite(m0)
            U /= 2
            continue
        end
        m1 = m(1.1U)
        λ = (m1 > 0 && isfinite(m1)) ? max(log(m0 / m1) / (0.1U), 1 / U) : 10 / U
        g = log(scale * m0 / (abs(complex(1 - av, U) * complex(-av, U)) * λ)) - lt
        abs(g) < 0.1 && break
        U = clamp(U + g / (λ + 2 / U), U / 4, min(4U, maxU))
    end
    return U
end

"""
    makeMultiresolutionSwiftCharFuncPricer(cf, τ; α=0.5, tol=1e-8, relStrike=10.0, L=12, smooth=true, wideStrikes=false, A=35(1e-8/tol)^(1/12), U0c=128, ratio=2, β=1, maxU=1e9, cutoff=:adaptive, recenter=true, maxWiden=4)

Multiresolution FFT-free SWIFT (see `MultiresolutionSwiftCharFuncPricer`). `L` is the width parameter of the cumulant
interval of the coarse band, `U0c/c_0` the end of the coarse band, `A` the product `c_l U_l` of the detail bands, which
controls the part of each detail band left outside its interval: the mass of the kernel of a detail band beyond the
distance `A/U_l` decays as `A^{-8}` (1e-7 at `A=50`). The default `A = 35 (1e-8/tol)^{1/12}` (`50 (1e-8/tol)^{1/8}` with
`smooth=false`) follows the median decay of the price error, measured on hard cases of several models.
The tolerance is relative to the forward for strikes near the money. Far from the money, where the kink of the payoff may
lie just outside the interval of a detail band, the error grows with `(K/F)^{1-α}`: on extreme Heston parameters, it
reaches about 200 `tol F` for `K/F = 100` (2 `tol K`) with `tol = 1e-8`. `wideStrikes=true` multiplies the default `A`
by `10/7`: on the Andersen-Lake corpus with strikes up to `K/F = 100`, the maximum error falls from `1.9e-6 F` to
`3.3e-8 F` at `tol = 1e-8`, for about 20% more time. At `tol = 1e-10`, the default `A` already suffices.
`relStrike` bounds `K/F` for the cut-off estimate `relStrike^(1-α) |ϕ(-U-iα)| / (|q₁q₂| λ) < tol`. With `cutoff=:adaptive`
the last band stops where this estimate, with the decay rate `λ` from the band's own samples, falls below `tol`: the
cut-off costs no evaluation of `ϕ`. `cutoff=:newton` finds it first by Newton steps (`multiresolutionCutoff`), a number
fixes it. Where the grids of two detail bands nest (`h_{l+1} = 2h_l`), the shared frequencies are evaluated once.

The coarse interval is checked a posteriori: an FFT of the coarse band samples the smoothed density on its period,
and the half-width `c_0` is doubled (at most `maxWiden` times) while `|ϕ(-iα)| c_0` times its largest value within `c_0/8` of
the ends of the period exceeds `tol`, unless this boundary value is below 100 times the leakage of the smoothing window (its value
for a point mass, relative to the peak): it is then the leakage of the window, not the tail of the density. As the coarse band holds about `(1+β)U0c/π` frequencies whatever `c_0`, a wider
interval only adds one detail band.

With `recenter=true`, the interval of each detail band is centered on the maximum of the absolute value of the part of
the density in the previous band (the smoothed density for the coarse band), sampled by the same kind of FFT:
the details at fine scales follow the peak or the singularity of the density, which may lie far from its mean.
Otherwise, all the intervals are centered on the cumulant interval.
"""
function makeMultiresolutionSwiftCharFuncPricer(cf::CharFunc, τ::T; α::Real=0.5, tol::Real=1e-8, relStrike::Real=10.0,
        L::Real=12.0, smooth::Bool=true, wideStrikes::Bool=false, A::Real=multiresolutionDefaultA(tol, smooth) * (wideStrikes ? 10 / 7 : 1), U0c::Real=128.0, ratio::Real=2.0, β::Real=1.0, maxU::Real=1e9, cutoff=:adaptive, recenter::Bool=true,
        maxWiden::Int=4, cumulantMethod=:auto) where {T}
    0 < α < 1 || throw(DomainError(α, "the Esscher tilt must lie strictly between 0 and 1"))
    ratio > 1 || throw(DomainError(ratio, "the band ratio must exceed 1"))
    0 < β <= ratio - 1 || throw(DomainError(β, "the transition width must lie in (0, ratio - 1], for a partition of unity"))
    tilted = EsscherCharFunc(cf, α, τ)
    a0, b0 = swiftParsevalInterval(tilted, τ, L; cumulantMethod=cumulantMethod)
    S = promote_type(T, typeof(a0), real(typeof(tilted.normalizer)))
    αS, βS = S(α), S(β)
    c0, m = (S(b0) - S(a0)) / 2, (S(a0) + S(b0)) / 2
    invNorm = inv(tilted.normalizer)
    normAbs = abs(Float64(ForwardDiff.value(real(tilted.normalizer))))
    adaptive = cutoff === :adaptive
    U = cutoff isa Real ? S(cutoff) : adaptive ? S(maxU) : cutoff === :newton ? S(multiresolutionCutoff(cf, τ, α, tol, relStrike; maxU=Float64(maxU))) :
        throw(ArgumentError("unknown cutoff $cutoff, expected :newton, :adaptive or a number"))
    #tail estimate relStrike^(1-α) |ϕ(-x-iα)| / (|q₁q₂| λ) from the magnitudes of two samples `lag` steps of `h` apart
    tailScale = Float64(ForwardDiff.value(relStrike))^(1 - Float64(ForwardDiff.value(α))) * normAbs
    tolv = Float64(ForwardDiff.value(tol))
    tailSmall(x, f, fLag, span) = begin
        mv, ml = abs(ForwardDiff.value(real(f)) + im * ForwardDiff.value(imag(f))), abs(ForwardDiff.value(real(fLag)) + im * ForwardDiff.value(imag(fLag)))
        xv, av = Float64(ForwardDiff.value(x)), Float64(ForwardDiff.value(α))
        mv < ml || return false
        λ = max(log(ml / mv) / span, 1 / xv)
        tailScale * mv / (abs(complex(1 - av, xv) * complex(-av, xv)) * λ) < tolv
    end
    #coarse band on [m - c0, m + c0], widened while the smoothed density is not negligible at the boundary
    edges, u, coef, peak, gap, fv = multiresolutionCoarse(cf, S(τ), αS, invNorm, normAbs, c0, m, U, S(U0c), S(ratio), βS, Complex{S}[])
    for _ in 1:maxWiden
        gap <= tol && break
        c0 *= 2
        edges, u, coef, peak, gap, fv = multiresolutionCoarse(cf, S(τ), αS, invNorm, normAbs, c0, m, U, S(U0c), S(ratio), βS, fv)
    end
    lag = 8
    if adaptive #stop inside the coarse band: no detail band, the coarse band cut at the stop
        h0 = S(pi) / c0
        for j in 2lag:lag:length(fv)-1
            if j * h0 <= edges[1] && tailSmall(j * h0, fv[j+1], fv[j+1-lag], lag * Float64(ForwardDiff.value(h0)))
                U = j * h0
                edges = S[]
                u = S[i * h0 for i in 0:j]
                coef = Complex{S}[(i == 0 ? S(0.5) : one(S)) / c0 * fv[i+1] for i in 0:j]
                break
            end
        end
    end
    nb = length(edges)
    first, as, bs, hs = [1], [m - c0], [m + c0], [S(pi) / c0]
    m = (recenter && nb > 0) ? S(peak) : m
    previous, previousH = Dict{Int,Complex{S}}(), zero(S) #samples of the previous band, reused where the grids nest
    for l in 1:nb
        c = min(c0, S(A) / edges[l])
        h = S(pi) / c
        last = l == nb
        hi = last ? U : (1 + βS) * edges[l+1]
        nest = ForwardDiff.value(2previousH) == ForwardDiff.value(h)
        js = ceil(Int, ForwardDiff.value(edges[l] / h)):floor(Int, ForwardDiff.value(hi / h))
        xs, fs, current = S[], Complex{S}[], Dict{Int,Complex{S}}()
        for j in js
            x = j * h
            f = (nest && haskey(previous, 2j)) ? previous[2j] : evaluateCharFunc(cf, -x - im * αS, S(τ)) * invNorm
            push!(xs, x)
            push!(fs, f)
            current[j] = f
            k = length(fs)
            if adaptive && k > lag && k % lag == 0 && tailSmall(x, f, fs[k-lag], lag * Float64(ForwardDiff.value(h)))
                last, U = true, x
                break
            end
        end
        start = length(u) + 1
        push!(first, start)
        push!(as, m - c)
        push!(bs, m + c)
        push!(hs, h)
        for (x, f) in zip(xs, fs)
            χ = (1 - multiresolutionFalling(x, edges[l], βS)) * (last ? one(S) : multiresolutionFalling(x, edges[l+1], βS))
            χ > 0 || continue
            push!(u, x)
            push!(coef, χ / c * f)
        end
        if last
            nb = l
            break
        end
        previous, previousH = current, h
        if recenter && length(u) - start >= 2
            m = S(multiresolutionPeak(u, coef, start:length(u), h, m - c, c)[1])
        end
    end
    push!(first, length(u) + 1)
    n = length(u)
    d, e1a, e1b, e2a, e2b = (Vector{Complex{S}}(undef, n) for _ in 1:5)
    for l in 1:nb+1, i in first[l]:first[l+1]-1
        q1, q2 = complex(1 - αS, u[i]), complex(-αS, u[i])
        d[i] = inv(q1) - inv(q2)
        e1a[i], e1b[i] = exp(q1 * as[l]) / q1, exp(q1 * bs[l]) / q1
        e2a[i], e2b[i] = exp(q2 * as[l]) / q2, exp(q2 * bs[l]) / q2
    end
    below, above = zeros(S, nb + 1), zeros(S, nb + 1) #plain loops: u and coef are reassigned above, closures would box them
    for l in 1:nb+1, i in first[l]:first[l+1]-1
        below[l] += real(coef[i] * (e2b[i] - e2a[i]))
        above[l] += real(coef[i] * (e1b[i] - e1a[i]))
    end
    insideA, insideB = zeros(S, nb + 1), zeros(S, nb + 1)
    if smooth
        #g = A cos(ω(y-a)) + B sin(ω(y-a)), ω = h/2: Σ Re[coef G_g] minus the exact value ∫ d_l g, linear in A and B
        for l in 1:nb+1
            a, b, ω = as[l], bs[l], hs[l] / 2
            ea, eb = cis(-ω * a), cis(-ω * b)
            pc, ps = zero(S), zero(S)
            for i in first[l]:first[l+1]-1
                Ep = (cis((u[i] + ω) * b) - cis((u[i] + ω) * a)) * complex(zero(S), -inv(u[i] + ω)) #∫_a^b e^{isy} dy
                Em = (cis((u[i] - ω) * b) - cis((u[i] - ω) * a)) * complex(zero(S), -inv(u[i] - ω))
                pc += real(coef[i] * (ea * Ep + conj(ea) * Em)) / 2
                ps += real(coef[i] * (ea * Ep - conj(ea) * Em) / (2im))
            end
            #exact value: χ_l(ω) = 0 for a detail band (ω = πU_l/(2 c_l U_l) < U_l), 1 for the coarse band
            z = l == 1 ? ea * evaluateCharFunc(cf, ω - im * αS, S(τ)) * invNorm : zero(Complex{S})
            qc, qs = pc - real(z), ps - imag(z)
            #A = (ṽ(b) - ṽ(a))/2, B = (ṽ'(b) - ṽ'(a))/(2ω), with ṽ = e^{(1-α)y} left of the strike, (K/F) e^{-αy} right of it
            insideA[l] = -exp((1 - αS) * a) * (qc / 2 + (1 - αS) * qs / (2ω))
            insideB[l] = exp(-αS * b) * (qc / 2 - αS * qs / (2ω))
            below[l] += (exp(-αS * b) - exp(-αS * a)) * (qc / 2 - αS * qs / (2ω))
            above[l] += (exp((1 - αS) * b) - exp((1 - αS) * a)) * (qc / 2 + (1 - αS) * qs / (2ω))
        end
    end
    for l in 1:nb+1, i in first[l]:first[l+1]-1
        insideA[l] -= real(coef[i] * e1a[i])
        insideB[l] += real(coef[i] * e2b[i])
    end
    cd = coef .* d
    return MultiresolutionSwiftCharFuncPricer{S}(S(τ), αS, u, coef, d, cd, e1a, e1b, e2a, e2b, first, as, bs, hs, below, above, insideA, insideB, U, Complex{S}(tilted.normalizer))
end

#A = c_l U_l for the tolerance: the error of the detail bands decays as A^{-8} with the periodic extension, as A^{-12}
#with the C¹ extension
multiresolutionDefaultA(tol, smooth::Bool) = (t = 1e-8 / Float64(ForwardDiff.value(tol));
    smooth ? clamp(35 * t^(1 / 12), 20.0, 200.0) : clamp(50 * t^(1 / 8), 30.0, 200.0))

#band edges U_1 = U0c/c, U_{l+1} = ratio U_l, below the cut-off U
function multiresolutionEdges(c::S, U::S, U0c::S, ratio::S) where {S}
    e = S[]
    v = U0c / c
    while v < U
        push!(e, v)
        v *= ratio
    end
    return e
end

#coarse band of half-width c: band edges, frequencies, coefficients, peak and boundary value of the smoothed density,
#and the values of f̂ at all the multiples of π/c (the band of 2c reuses them at its even multiples)
function multiresolutionCoarse(cf, τ::S, α::S, invNorm, normAbs, c::S, m::S, U::S, U0c::S, ratio::S, β::S, previous::Vector{Complex{S}}) where {S}
    e = multiresolutionEdges(c, U, U0c, ratio)
    h = S(pi) / c
    hi = isempty(e) ? U : (1 + β) * e[1]
    jmax = floor(Int, ForwardDiff.value(hi / h))
    fv = Vector{Complex{S}}(undef, jmax + 1)
    uc, cc = S[], Complex{S}[]
    for j in 0:jmax
        x = j * h
        fv[j+1] = (iseven(j) && j ÷ 2 < length(previous)) ? previous[j÷2+1] : evaluateCharFunc(cf, -x - im * α, τ) * invNorm
        χ = isempty(e) ? one(S) : multiresolutionFalling(x, e[1], β)
        χ > 0 || continue
        push!(uc, x)
        push!(cc, (j == 0 ? S(0.5) : one(S)) * χ / c * fv[j+1])
    end
    pk, edge, top = multiresolutionPeak(uc, cc, eachindex(uc), h, m - c, c)
    #a boundary value within 100 times the leakage of the window (its value for a point mass) is not a tail of the density
    tail = edge > 100 * multiresolutionLeakage(Float64(ForwardDiff.value(U0c)), Float64(ForwardDiff.value(β))) * top
    #truncation error estimate |ϕ(-iα)| c max|d̃₀| near the ends: the boundary value of the smoothed density over a length c
    return e, uc, cc, pk, tail ? normAbs * edge * Float64(ForwardDiff.value(c)) : 0.0, fv
end

#boundary value over peak value of the smoothed point mass (the kernel of the coarse window), by (U0c, β), computed once
const MULTIRESOLUTION_LEAKAGE = Dict{Tuple{Float64,Float64},Float64}()
const MULTIRESOLUTION_LEAKAGE_LOCK = ReentrantLock()
function multiresolutionLeakage(U0c::Float64, β::Float64)
    v = lock(() -> get(MULTIRESOLUTION_LEAKAGE, (U0c, β), NaN), MULTIRESOLUTION_LEAKAGE_LOCK)
    isnan(v) || return v
    h = Float64(pi)
    js = 0:floor(Int, (1 + β) * U0c / h)
    u = [j * h for j in js]
    co = [complex((j == 0 ? 0.5 : 1.0) * multiresolutionFalling(j * h, U0c, β)) for j in js]
    _, edge, top = multiresolutionPeak(u, co, eachindex(u), h, -1.0, 1.0)
    v = edge / top
    lock(() -> (MULTIRESOLUTION_LEAKAGE[(U0c, β)] = v), MULTIRESOLUTION_LEAKAGE_LOCK)
    return v
end

#in-place backward FFT plans by size, created once (FFTW planning costs more than the transforms of these sizes)
const MULTIRESOLUTION_PLANS = Dict{Int,Any}()
const MULTIRESOLUTION_PLANS_LOCK = ReentrantLock()
multiresolutionPlan(N::Int) = lock(MULTIRESOLUTION_PLANS_LOCK) do
    get!(() -> plan_bfft!(zeros(ComplexF64, N); flags=FFTW.ESTIMATE), MULTIRESOLUTION_PLANS, N)
end

#Re Σ_j coef_j e^{i u_j y} (u_j = j h, h = π/c) sampled on [a, a+2c) by an FFT: location of the maximum of its absolute
#value, its largest absolute value within c/8 of the ends of the period (the samples cover several oscillations of the
#kernel of the window there: their maximum follows its envelope, not a zero), and its maximum
function multiresolutionPeak(u, coef, r, h, a, c)
    hv, av, cv = Float64(ForwardDiff.value(h)), Float64(ForwardDiff.value(a)), Float64(ForwardDiff.value(c))
    jmax = round(Int, Float64(ForwardDiff.value(u[last(r)])) / hv)
    N = max(64, nextpow(2, 2 * (jmax + 1)))
    buf = zeros(ComplexF64, N)
    for i in r
        uv = Float64(ForwardDiff.value(u[i]))
        z = coef[i]
        buf[round(Int, uv / hv)+1] += complex(Float64(ForwardDiff.value(real(z))), Float64(ForwardDiff.value(imag(z)))) * cis(uv * av)
    end
    multiresolutionPlan(N) * buf
    f = abs.(real.(buf))
    k = argmax(f)
    edge = max(maximum(@view f[1:N÷16]), maximum(@view f[N-N÷16+1:N]))
    return av + (k - 1) * 2cv / N, edge, f[k]
end

function priceEuropean(p::MultiresolutionSwiftCharFuncPricer{T}, isCall::Bool, strike::Real,
        forward::Real, τ::Real, discountDf::Real) where {T}
    τ == p.τ || throw(DomainError(τ, "maturity is different from pricer maturity $(p.τ)"))
    x = log(strike / forward)
    ratio = strike / forward
    ex = exp((1 - p.α) * x)
    s = zero(T)
    @inbounds for l in eachindex(p.h)
        r = p.first[l]:p.first[l+1]-1
        isempty(r) && continue
        if x <= p.a[l] #damped payoff (K/F) e^{-αy} on the whole interval
            s += ratio * p.below[l]
        elseif x >= p.b[l] #damped payoff e^{(1-α)y} on the whole interval
            s += p.above[l]
        else #the frequencies of a band are consecutive multiples of its step
            s += p.insideA[l] + ratio * p.insideB[l] + ex * blockTrigSum(p.cd, r, p.u[first(r)] * x, p.h[l] * x)
        end
    end
    call = discountDf * forward * (1 - real(p.normalizer) * s)
    return isCall ? call : call - discountDf * (forward - strike)
end
