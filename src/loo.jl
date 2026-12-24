"""
    LOOEstimate

Leave-one-out predictive scores, returned by [`psis_loo`](@ref).

- `elpd` and `se_elpd`: the sum of the pointwise scores (expected log
  predictive density) and its standard error, `sqrt(n) * std(pointwise)` over
  `n` observations. The error is `NaN` for a single observation.
- `observations`: the observation IDs. All vectors below follow their order.
- `pointwise`: the log predictive density of each observation given the others.
- `weights`: normalized importance weights in the shape of `log_lik`. Those of
  one observation sum to one over all draws and turn the posterior draws into
  draws without that observation, e.g. for calibration checks.
- `reff`: the relative efficiency used for each observation.
- `pareto_k` and `reliable`: the Pareto shape and whether it is finite and at
  most `min(1 - 1/log10(n), 0.7)` for `n` draws over all chains. These flags
  assess importance sampling, not convergence of the posterior draws.
- `failed`: the IDs of observations without a usable Pareto fit. Their scores
  and weights, `elpd` and `se_elpd` are `NaN`.

`r.observations[.!r.reliable]` lists every observation that needs another
method, such as a refit that leaves out only that observation.
"""
struct LOOEstimate{T,N}
    elpd::Float64
    se_elpd::Float64
    observations::Vector{T}
    pointwise::Vector{Float64}
    weights::Array{Float64,N}
    reff::Vector{Float64}
    pareto_k::Vector{Float64}
    reliable::Vector{Bool}
    failed::Vector{T}
end

function Base.show(io::IO, ::MIME"text/plain", r::LOOEstimate)
    nobs, nfailed = length(r.observations), length(r.failed)
    ndraws = length(r.weights) ÷ nobs
    # Two significant digits of the standard error.
    digits = isfinite(r.se_elpd) && r.se_elpd > 0 ? 1 - floor(Int, log10(r.se_elpd)) : 2
    println(io, "PSIS leave-one-out (", nobs, " observations, ", ndraws, " draws)")
    println(io, "elpd: ", round(r.elpd; digits), " (SE ", round(r.se_elpd; digits), ")")
    print(io, "Pareto k: ", count(r.reliable), " reliable, ",
          nobs - count(r.reliable) - nfailed, " above ",
          round(_pareto_k_limit(ndraws); digits=3), ", ", nfailed, " failed")
end

_total_and_se(x) = (sum(x), sqrt(length(x)) * std(x))
_short(ids) = repr(ids; context=:limit => true)

_loo_reff(reff::Real, nobs) = fill(_positive_reff(reff), nobs)
function _loo_reff(reff::AbstractVector, nobs)
    length(reff) == nobs || throw(DimensionMismatch("reff must be a number or have one value per observation"))
    return map(_positive_reff, collect(reff))
end

# The efficiency PosteriorStats.loo would estimate, except for constants. Theirs
# is undefined and comes out as NaN or roundoff. Their weights are uniform at
# any efficiency.
function _estimate_reff(ll)
    likelihood = softmax(ll; dims=(1, 2))
    reff = ess(likelihood; kind=:basic, split_chains=1, relative=true)
    for i in eachindex(reff)
        allequal(view(likelihood, :, :, i)) && (reff[i] = 1)
    end
    return reff
end

"""
    psis_loo(log_lik; reff, observations=axes(log_lik, ndims(log_lik)), strict=false)

Pareto-smoothed importance sampling leave-one-out scores (Vehtari et al.,
2017), computed by `PosteriorStats.loo`. `log_lik` holds the finite log
likelihood of each observation at each posterior draw, as **draws × chains ×
observations** or, for pooled draws, **draws × observations**.

`reff` is the relative efficiency of the likelihood values
`exp.(log_lik)`, as one positive number or one per observation. With separate
chains it can be omitted and is estimated from their autocorrelation, which
takes more than four draws per chain. A matrix has no chain information, so it
needs an explicit value: use `reff=1` for independent draws.

`observations` gives each observation a unique ID. [`loo_difference`](@ref)
compares the IDs of two models, and warnings and errors name them.

A finite Pareto k above the limit for the number of draws gives a warning, and
the score stays available with `reliable` set to `false`. If the fit fails, for
example because the smallest likelihoods are tied, the function warns and
withholds that observation's score and weights and the total as `NaN`. Other
observations keep their results. To replace a failed score, refit the model
without that one observation. `strict=true` throws an error instead if any
observation is unreliable.

An observation with the same likelihood at every draw gets uniform weights and
that likelihood as its score. Its undefined efficiency is estimated as 1.

Constant offsets per observation shift its score and leave its weights
unchanged. At least 21 draws are required. Inputs are never modified. Returns a
[`LOOEstimate`](@ref).
"""
function psis_loo(log_lik::Union{AbstractMatrix,AbstractArray{<:Any,3}};
                  reff::Union{Nothing,Real,AbstractVector}=nothing,
                  observations=axes(log_lik, ndims(log_lik)), strict::Bool=false)
    ndraws, nobs = size(log_lik, 1), size(log_lik, ndims(log_lik))
    ids = collect(observations)
    length(ids) == nobs || throw(DimensionMismatch("observations must have one ID per observation"))
    allunique(ids) || throw(ArgumentError("observation IDs must be unique"))
    ll = reshape(_finite_vector(log_lik, "log_lik"), ndraws, :, nobs)
    n = ndraws * size(ll, 2)
    n >= 21 || throw(ArgumentError("PSIS needs at least 21 draws, got $n"))
    if isnothing(reff)
        ndims(log_lik) == 3 || throw(ArgumentError(
            "a draws × observations matrix needs reff. Use reff=1 for independent " *
            "draws or pass draws × chains × observations to estimate it"))
        ndraws > 4 || throw(ArgumentError(
            "estimating reff takes more than four draws per chain, got $ndraws. Supply reff"))
    end
    # Offsets cancel from the weights. PSIS loses precision under large ones,
    # so remove them first and return them to the scores.
    offsets = minimum(ll; dims=(1, 2))
    ll .-= offsets
    all(isfinite, ll) || throw(ArgumentError("the range of log_lik overflows"))

    used_reff = isnothing(reff) ? _estimate_reff(ll) : _loo_reff(reff, nobs)
    fit = PosteriorStats.loo(ll; reff=used_reff, warn=false)
    pointwise = fit.pointwise.elpd .+ vec(offsets)
    pareto_k = fit.pointwise.pareto_shape
    weights = reshape(fit.psis_result.weights, size(log_lik))
    # After a failed fit PSIS returns a corrupted tail.
    failed = .!(isfinite.(pareto_k) .& isfinite.(used_reff))
    pointwise[failed] .= NaN
    selectdim(weights, ndims(weights), failed) .= NaN

    limit = _pareto_k_limit(n)
    reliable = .!failed .& (pareto_k .<= limit)
    failed_ids, high_ids = ids[failed], ids[.!failed .& .!reliable]
    if strict && !all(reliable)
        error("leave-one-out scores are unreliable. Failed Pareto fits: ", _short(failed_ids),
              ". Pareto k above ", round(limit; digits=3), ": ", _short(high_ids))
    end
    isempty(failed_ids) || @warn "Pareto fits failed. Scores and weights of these observations and the total are withheld." observations=failed_ids
    isempty(high_ids) || @warn "Pareto k is above $(round(limit; digits=3)). Scores of these observations are unreliable." observations=high_ids
    return LOOEstimate(_total_and_se(pointwise)..., ids, pointwise, weights,
                       used_reff, pareto_k, Vector{Bool}(reliable), failed_ids)
end

"""
    loo_difference(a, b; strict=false)

Difference in expected log predictive density between two [`psis_loo`](@ref)
results, **`a` minus `b`**: positive values favor `a`. Both must score the same
observations in the same order, which is checked by their IDs. Default IDs are
positions and only reveal different lengths, so pass `observations` to
`psis_loo` to catch reordered data. The numbers of draws may differ.

Returns a named tuple with the total `elpd_diff`, its paired standard error
`se_elpd_diff = sqrt(n) * std(pointwise)` over `n` observations, `observations`,
the `pointwise` differences, and per observation whether both scores are
`reliable`. `failed` lists the IDs whose Pareto fit failed in either model.
Their differences, the total and its standard error are `NaN`. `strict=true`
throws an error if any observation is unreliable in either model.
"""
function loo_difference(a::LOOEstimate, b::LOOEstimate; strict::Bool=false)
    ids = a.observations
    length(ids) == length(b.observations) || throw(DimensionMismatch(
        "the estimates have $(length(ids)) and $(length(b.observations)) observations"))
    i = findfirst(map(!isequal, ids, b.observations))
    isnothing(i) || throw(ArgumentError(
        "observations must match in order, but number $i is $(repr(ids[i])) and $(repr(b.observations[i]))"))
    reliable = a.reliable .& b.reliable
    if strict && !all(reliable)
        error("leave-one-out scores are unreliable for observations ", _short(ids[.!reliable]))
    end
    pointwise = a.pointwise .- b.pointwise
    elpd_diff, se_elpd_diff = _total_and_se(pointwise)
    return (; elpd_diff, se_elpd_diff, observations=copy(ids), pointwise,
            reliable=Vector{Bool}(reliable), failed=ids[isnan.(pointwise)])
end
