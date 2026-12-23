"""
    blockTrigSum(c, r, θ0, θ)

`Re Σ_{k∈r} c_k e^{i(θ0 + (k - first(r)) θ)}`, the strike sum of the Fourier pricers on a uniform frequency grid.

The sum is split into blocks of `P` terms, with `P` the power of two nearest to `√n`, between 8 and 64:
`e^{i(θ0 + (bP + q)θ)} = e^{i(θ0 + bPθ)} e^{iqθ}`. The `P` inner factors `e^{iqθ}` are computed once, by a recurrence,
and each block is a plain dot product with them, rotated once by its first factor. The block rotations follow the
same recurrence, with the step `e^{iPθ}`, restarted from an exact value every 16 blocks. Unlike a recurrence over all
the terms, where each term waits for the previous one, the dot products are independent and vectorize: the sum is
2 to 5 times faster, and the rounding error is that of short recurrences and of short partial sums.
"""
function blockTrigSum(c::AbstractVector, r::AbstractUnitRange, θ0, θ)
    n = length(r)
    T = promote_type(eltype(c), typeof(cis(θ0 + θ)))
    n == 0 && return zero(real(T))
    P = clamp(1 << round(Int, log2(sqrt(n))), 8, 64)
    step = cis(θ)
    inner = Vector{typeof(step)}(undef, P)
    z = one(step)
    @inbounds for q in 1:P
        inner[q] = z
        z *= step
    end
    blockStep = cis(P * θ)
    i0 = first(r)
    s = zero(real(T))
    o = cis(θ0)
    i = i0
    b = 0
    @inbounds while i <= last(r)
        iEnd = min(i + P - 1, last(r))
        acc = zero(T)
        @simd for k in i:iEnd
            acc += c[k] * inner[k-i+1]
        end
        s += real(o * acc)
        b += 1
        i = iEnd + 1
        o = b % 16 == 0 ? cis(θ0 + (i - i0) * θ) : o * blockStep
    end
    return s
end
