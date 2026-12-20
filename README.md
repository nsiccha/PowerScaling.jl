# PowerScaling.jl

How much would your posterior change if you gave the prior or the likelihood
slightly more weight? PowerScaling estimates both sensitivities from existing
draws using [power-scaling](https://doi.org/10.1007/s11222-023-10366-5)
and [PSIS.jl](https://julia.arviz.org/PSIS/stable/).

## Quick start

Consider a coin with a Beta(2, 1) prior on its probability of heads. After
two heads the posterior is Beta(4, 1), with CDF `p^4`. Invert that CDF to
get independent posterior draws. The prior density is proportional to `p`
and the likelihood to `p^2`.

```julia
using PowerScaling, Random

p = rand(Xoshiro(42), 4_000) .^ 0.25
log_prior = log.(p)
log_lik = 2 .* log.(p)
result = powerscale_sensitivity(reshape(p, :, 1), log_prior, log_lik; names=[:p])
display(result)
```

Here the likelihood contributes twice as much as the prior on the log scale,
so its sensitivity is about twice as large. Both scores exceed the default
threshold. The `:prior_data_conflict` flag warrants a closer look even though
both components favor larger values of `p`.

For your own model, put one draw in each row and one variable in each column.
Supply one joint log prior and log likelihood per row in the same order.
Check `result.reliable` before interpreting either sensitivity. A failed
Pareto fit leaves the affected component unreliable even if its score is finite.

The [worked Normal example](docs/src/index.md) explains the diagnoses,
correlated draws, and how to use `powerscale_weights` to estimate a
reweighted mean. See the [API reference](https://nsiccha.github.io/PowerScaling.jl/dev/api)
for variable selection and distance calculations.

## Installation and tests

PowerScaling is unregistered. Pin a reviewed commit from
`https://github.com/nsiccha/PowerScaling.jl` in your environment.
The [package guide](docs/src/index.md) lists the Julia 1.10 and 1.11+
installation options and the compatibility bound.

Run the package tests with `julia --project=. -e 'using Pkg; Pkg.test()'`.
See the [validation notes](validation/README.md) for independent reference checks.

The generic analysis was extracted from BayesianRegressionModels.jl.
MIT licensed. The original BRM notice is retained in [LICENSE](LICENSE).
