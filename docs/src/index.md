# PowerScaling.jl

Prior and likelihood sensitivity analysis from posterior draws, using
[power-scaling](https://doi.org/10.1007/s11222-023-10366-5) and
[PSIS.jl](https://julia.arviz.org/PSIS/stable/). The same importance sampling
gives [leave-one-out predictive scores](@ref "Leave-one-out scores").

## Prior and likelihood sensitivity

```@example normal
using PowerScaling, Random

# Prior μ ~ Normal(0, 1), one observation y = 2 with standard error 1.
# The posterior is Normal(1, 1/√2), so no model-fitting dependency is needed.
mu = 1 .+ randn(Xoshiro(42), 4_000) ./ sqrt(2)
log_prior = -mu.^2 ./ 2
log_lik = -(mu .- 2).^2 ./ 2
result = powerscale_sensitivity(reshape(mu, :, 1), log_prior, log_lik;
                              names=[:mu])
display(result)
result.prior       # CJS distance gradient under prior perturbation
result.likelihood  # CJS distance gradient under likelihood perturbation
result.reliable    # Check both components before interpreting the diagnosis

weights = powerscale_weights(log_prior; alpha=1.01)
sum(weights.weights .* mu) # Mean under the strengthened prior
```

Inputs use **draws × variables** orientation. Log densities contain one joint
component value per draw, in the same order. The package does not fit models
or reconstruct priors. For a hierarchical model, explicitly choose which
prior levels to perturb and pass their log-density contribution.

The summary averages the two CJS distance gradients at `lower_alpha=0.99`
and `upper_alpha=1.01`. At the default threshold of 0.05, sensitivity to both
components flags potential prior-data conflict; prior sensitivity with a weak
likelihood response flags potential strong-prior/weak-likelihood behavior.
These are diagnostic indications, not hypothesis tests.

Inspect all four `pareto_k` values and `reliable`. A nonfinite k or k above
`min(1 - 1/log10(n), 0.7)` for `n` draws means reweighting is unreliable. This
is the limit of R `priorsense`: 0.5 for 100 draws, 0.67 for 1,000 and 0.7 from
about 2,150 draws. Do not interpret that component's
sensitivity as evidence either way. If the Pareto fit returns a nonfinite k,
for example with tied ratios, PowerScaling warns and uses normalized raw
importance ratios for that perturbation. The other component keeps its own
diagnostic. `reff=1` assumes independent draws. For correlated
draws, supply the relative efficiency of the inverse importance ratios as
described by PSIS.jl; the summary accepts a common conservative value.
Moment matching and refitting are outside this package.

## Leave-one-out scores

`psis_loo` estimates how well a model predicts each observation from all the
others, without refitting. `loo_difference` compares two models on the same
observations. Here seven of ten coin tosses are heads, and a uniform prior on
the probability of heads competes with a Beta(4, 4) prior.

```@example loo
using PowerScaling, Distributions, Random

rng = Xoshiro(42)
heads = vcat(trues(7), falses(3))
# draws × chains × observations
function log_likelihood(a, b)
    p = rand(rng, Beta(a + 7, b + 3), 1_000, 4)
    return [y ? log(p[d, c]) : log1p(-p[d, c]) for d in 1:1_000, c in 1:4, y in heads]
end
tosses = ["toss $i" for i in 1:10]
uniform = psis_loo(log_likelihood(1, 1); observations=tosses)
informed = psis_loo(log_likelihood(4, 4); observations=tosses)
```

```@example loo
difference = loo_difference(uniform, informed)
all(difference.reliable), difference.elpd_diff, difference.se_elpd_diff
```

The difference is the first model minus the second, so a negative value favors
the Beta(4, 4) prior. Its exact value is -0.223 with a standard error of 0.514.
The estimate above differs because it uses 4,000 random draws per model. The
standard error is much larger than the difference, so ten tosses do not
separate the two priors.

- With separate chains, `psis_loo` estimates the relative efficiency `reff` of
  each observation's likelihood. A **draws × observations** matrix of pooled
  draws needs an explicit `reff`, which is 1 for independent draws.
- `weights` has the shape of the log likelihood. For each observation the
  weights sum to one and turn posterior draws into draws without it. For example,
  `sum(uniform.weights[:, :, i] .* (y_rep[:, :, i] .<= y[i]))` is its
  leave-one-out calibration value for replicated data `y_rep`.
- A finite Pareto k above the limit described above gives a warning and keeps
  the score, with `reliable[i] == false`.
- If a Pareto fit fails, its observation appears in `failed`. Its score and
  weights, the total and any comparison are `NaN`. Other observations keep
  their results. To replace a failed score, refit the model without that one
  observation. Several failures need one refit each.
- `strict=true` throws an error instead of returning unreliable results.

Pass `observations` IDs whenever two models could have loaded the data in a
different order. `loo_difference` refuses IDs that do not match in order.

## Installation

PowerScaling is unregistered. Install the latest reviewed release
commit from `https://github.com/nsiccha/PowerScaling.jl`; pin its commit in the
consumer's resolver and use `[compat] PowerScaling = "0.1.4"`.
Julia 1.10 users need `Pkg.add(url=..., rev=...)` or `Pkg.develop(path=...)`;
Julia 1.11+ also supports a corresponding `[sources.PowerScaling]` entry.

Registered PosteriorStats 0.4.14 does not allow DocStringExtensions 0.10.
PowerScaling's `[sources]` therefore names the commit of the open
[PosteriorStats.jl#126](https://github.com/arviz-devs/PosteriorStats.jl/pull/126),
which lifts that bound. Julia 1.13 follows this entry when you add PowerScaling
by URL. Julia 1.11 and 1.12 follow it only after `Pkg.develop(path=...)`, and
Julia 1.10 never does. Where it is not followed and your environment needs
DocStringExtensions 0.10, add PosteriorStats at that commit too.

Run the package tests with `julia --project=. -e 'using Pkg; Pkg.test()'`.
Independent reference checks are recorded in the repository validation directory.

The generic analysis was extracted from BayesianRegressionModels.jl. Model
assembly stays with the calling package; Pareto smoothing is supplied entirely
by PSIS.jl and leave-one-out scoring by PosteriorStats.jl. MIT licensed; the original BRM notice is retained in `LICENSE`.
