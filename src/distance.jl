# Weighted ECDF of ASCENDING `sx` with aligned weights at `v` (right
# continuous, matching priorsense `ewcdf`). `cw` is the cumulative weight
# vector, so each query is a binary search, not a scan.
_ewcdf_at(sx::Vector{Float64}, cw::Vector{Float64}, total::Float64, v::Float64) =
    (i = searchsortedlast(sx, v); i == 0 ? 0.0 : cw[i] / total)

# Combine the two directions within a bin. With t = (p-q)/(p+q), the
# weighted logs of 1±t reduce to two terms of order t² near equality.
# Use the original masses away from equality, where t can round to ±1.
function _cjs_bin(p, q, difference)
    s = p + q
    (iszero(p) || iszero(q)) && return s
    t = difference / s
    if abs(t) <= 0.5
        return s * (t * atanh(t) + log1p(-t^2) / 2) / log(2)
    end
    return p * log2(2p / s) + q * log2(2q / s)
end

# One-sided CJS(P || Q) + CJS(Q || P), bound-normalised and square-rooted —
# the priorsense `.cjs_dist` body. `wx`/`wy` are normalised inside, exactly
# as there. A zero-width support (every draw identical on both sides) is a
# point mass compared against itself: distance 0. R priorsense returns NaN
# there (0/0 over an empty bin set); 0.0 is the mathematically correct value.
function _cjs_onesided(sx::Vector{Float64}, wx::Vector{Float64},
                           sy::Vector{Float64}, wy::Vector{Float64})
    lo = min(first(sx), first(sy))
    hi = max(last(sx), last(sy))
    span = hi - lo
    if span > sqrt(floatmax(Float64)) || 0 < span < sqrt(floatmin(Float64))
        # CJS is invariant to a common positive affine transformation. Move
        # extreme supports to [0, 1] before forming widths and integrals.
        # Halving first also handles finite endpoints whose difference overflows.
        scale = isfinite(span) ? 1.0 : 0.5
        origin = lo * scale
        span = hi * scale - origin
        return _cjs_onesided((sx .* scale .- origin) ./ span, wx,
                             (sy .* scale .- origin) ./ span, wy)
    end
    wx_sum, wy_sum = sum(wx), sum(wy)
    if sx == sy
        bins = diff(sx)
        all(iszero, bins) && return 0.0
        # Two uniform samples agree exactly even when their weight units differ.
        all(==(first(wy)), wy) && all(==(first(wx)), wx) && return 0.0
        px, qx = cumsum(wx), cumsum(wy)
        px ./= wx_sum
        qx ./= wy_sum
        # Subtract at the draw level before accumulating nearly equal CDFs.
        # For R = cumsum(wx - c*wy), Pᵢ-Qᵢ = (Rᵢ-Qᵢ*Rₙ)/sum(wx)
        # for any c. Fused subtraction keeps even a tiny tilt resolvable.
        residual = cumsum(fma.(-wx_sum / wy_sum, wy, wx))
    else
        nbins = max(length(sx), length(sy))
        # A large offset can round interior grid points onto an endpoint.
        # Translate the support if the spacing is smaller than one ulp there.
        if span / (nbins - 1) < max(eps(lo), eps(hi))
            sx, sy = sx .- lo, sy .- lo
            lo, hi = 0.0, span
        end
        grid = range(lo, hi; length=nbins)
        cw_x = cumsum(wx)
        cw_y = cumsum(wy)
        px = [_ewcdf_at(sx, cw_x, wx_sum, v) for v in grid]
        qx = [_ewcdf_at(sy, cw_y, wy_sum, v) for v in grid]
        bins = fill(step(grid), nbins)
        residual = nothing
    end
    divergence = bound = 0.0
    for i in eachindex(bins)
        pxi, qxi, w = px[i], qx[i], bins[i]
        difference = isnothing(residual) ? pxi - qxi :
            fma(-qxi, last(residual), residual[i]) / wx_sum
        divergence += w * _cjs_bin(pxi, qxi, difference)
        bound += w * (pxi + qxi)
    end
    # Zero bound happens only on the identical-support path, where it means
    # both weight vectors concentrate on the final draw: two point masses at
    # the same point, distance 0. (R priorsense NaNs here, like the constant
    # case above.)
    bound > 0 || return 0.0
    sqrt(divergence / bound)
end

function _cjs_weights(w, n::Int, what::String)
    isnothing(w) && return fill(1.0 / n, n)
    wv = Float64.(vec(collect(w)))
    length(wv) == n || throw(DimensionMismatch(
        "cjs_dist: $what has $(length(wv)) weights for $n draws"))
    all(isfinite, wv) || throw(ArgumentError("cjs_dist: $what must be finite"))
    all(>=(0), wv) || throw(ArgumentError("cjs_dist: $what must be nonnegative"))
    largest = maximum(wv)
    largest > 0 || throw(ArgumentError("cjs_dist: $what is all zero"))
    # A power-of-two scale avoids overflow without rounding nearby weights.
    wv .= ldexp.(wv, -exponent(largest))
    wv
end

"""
    cjs_dist(x, y; x_weights=nothing, y_weights=nothing)

Cumulative Jensen-Shannon distance between two samples, following R
priorsense `cjs_dist` (base-2 logs, upper-bound normalisation, square-root
metric, unsigned max over `x`/`-x`). Weights default to uniform. `x` and `y`
are usually the SAME posterior draws with uniform versus power-scaling
weights, in which case the weighted-ECDF fast path applies. Unequal supports
use an equally spaced grid with `max(length(x), length(y))` bins including
both endpoints. This approximates the continuous distance.

Inputs must be finite with at least two draws each; weights must be finite,
nonnegative, and not all zero. A point mass compared against itself is
distance 0.0 (R priorsense returns NaN there, an arithmetic artifact).
"""
function cjs_dist(x::AbstractVector, y::AbstractVector;
                      x_weights=nothing, y_weights=nothing)
    xv = Float64.(vec(collect(x)))
    yv = Float64.(vec(collect(y)))
    length(xv) >= 2 || throw(ArgumentError("cjs_dist needs at least two draws in `x`"))
    length(yv) >= 2 || throw(ArgumentError("cjs_dist needs at least two draws in `y`"))
    all(isfinite, xv) || throw(ArgumentError("cjs_dist needs finite draws in `x`"))
    all(isfinite, yv) || throw(ArgumentError("cjs_dist needs finite draws in `y`"))
    wx = _cjs_weights(x_weights, length(xv), "`x_weights`")
    wy = _cjs_weights(y_weights, length(yv), "`y_weights`")
    # The unsigned max needs its OWN sort: negating a sorted vector reverses
    # it, and the one-sided body requires ascending inputs (priorsense
    # re-sorts inside each call for the same reason).
    fwd = _cjs_sorted(xv, wx, yv, wy)
    bwd = _cjs_sorted(-xv, wx, -yv, wy)
    max(_cjs_onesided(fwd...), _cjs_onesided(bwd...))
end

function _cjs_sorted(xv::Vector{Float64}, wx::Vector{Float64},
                          yv::Vector{Float64}, wy::Vector{Float64})
    ox, oy = sortperm(xv), sortperm(yv)
    (xv[ox], wx[ox], yv[oy], wy[oy])
end
