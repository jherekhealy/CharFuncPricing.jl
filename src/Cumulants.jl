#Cumulants c1, c2 (and c4) of the log-forward from the Taylor expansion of the log characteristic function at 0.
#Models with closed-form cumulants (Heston, Schobel-Zhu, CGMY, ...) specialize computeCumulants.
function computeCumulants(cf::CharFunc{MT,CR}, τ::T; n=4) where {MT,CR,T}
    t = Taylor1(T, n + 1)
    cft = evaluateLogCharFunc(cf, t, τ)
    if !(cft isa Taylor1) || length(cft.coeffs) < n + 1
        throw(ArgumentError(string("cumulants are not available for ", nameof(typeof(cf)), ", use an explicit truncation range [a, b] instead")))
    end
    if n == 2
        return (imag(cft.coeffs[2]), -real(cft.coeffs[3]) * 2)
    elseif n == 4
        return (imag(cft.coeffs[2]), -real(cft.coeffs[3]) * 2, real(cft.coeffs[5] * 2 * 3 * 4))
    else
        throw(DomainError(n, "n must be 2 or 4 for cumulants, got $n"))
    end
end

"""Scale `sqrt(|c2| + sqrt(|c4|))` of the truncation range of a density, from its second and fourth cumulants."""
cumulantWidth(c2, c4) = sqrt(abs(c2) + sqrt(abs(c4)))

"""Truncation range `c1 ± l sqrt(|c2| + sqrt(|c4|))` of the density of characteristic function `cf`."""
function cumulantRange(cf::CharFunc, τ, l; kwargs...)
    c1, c2, c4 = computeCumulants(cf, τ; kwargs...)
    width = l * cumulantWidth(c2, c4)
    return c1 - width, c1 + width
end
