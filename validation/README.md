# Numerical validation

The package tests check CJS identities and invariances, input preservation,
validation failures, agreement with PSIS.jl, and an analytic conjugate Normal
model. The analytic CJS oracle integrates the two closed-form posterior CDFs
on the empirical sample's finite support, independently of importance weights.
CI runs these tests with the maintained PrecompileTools and RecipesBase
revisions in [`ci/current_dependencies.jl`](../ci/current_dependencies.jl),
because their registered releases require Julia 1.12.

## Comparison with R

`references.jl` compares a synthetic Normal model with R `priorsense`. With
R `priorsense` installed, run from the repository root:

```julia
using Pkg
Pkg.test(; test_args=["references", "/path/to/output"])
```

R receives Julia's draws and smoothed weights, so the first CJS comparison is
independent of the PSIS implementations. A second one compares samples with
different supports and sizes. Both use `atol=1e-10, rtol=1e-8`. The complete
summaries are compared with `atol=5e-4, rtol=0.005`, because R `priorsense`
and Julia `PSIS` smooth the tails differently.

Last run on 2026-12-22 with Julia 1.10.12, PSIS 0.9.10, R 4.5.2, priorsense
1.4.0 and posterior 1.7.0:

| R comparison | Julia | R priorsense |
| --- | ---: | ---: |
| CJS using the same weights | 0.0017880402235185486 | 0.0017880402235212003 |
| CJS on different supports | 0.1578166454631059 | 0.15781664546310656 |
| Prior sensitivity | 0.12457191859565378 | 0.12456797051043805 |
| Likelihood sensitivity | 0.13629035617550156 | 0.13627758078567165 |

These comparisons cover synthetic Normal models, not every posterior geometry
or severe importance-sampling failure.

## Extraction from BayesianRegressionModels.jl (2026-11-02)

PowerScaling 0.1.0 matched the generic implementation it was extracted from,
at BRM commit `9b56261dbb2d6140c8c1040be9663b9c87a53e38`, over 36 comparisons.
BRM has called this package since, so there is no second implementation left
to compare. The comparison code is in the history at `6e80b42`.

| BRM comparison | Maximum absolute error |
| --- | ---: |
| Sensitivity | 4.599521935197415e-12 |
| Normalized PSIS weights | 9.75781955236954e-19 |
| Pareto-k | 7.951972413877684e-15 |
