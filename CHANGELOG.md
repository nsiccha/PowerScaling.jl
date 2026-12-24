# Changelog

## 0.1.4

- Add `psis_loo` for leave-one-out predictive scores with normalized weights,
  relative efficiency, Pareto k and a reliability flag per observation. It
  uses `PosteriorStats.loo` and the same Pareto-k limit as the sensitivities.
  Separate chains allow `reff` to be estimated. Pooled draws need it.
- Withhold the scores and weights of observations whose Pareto fit failed,
  together with the total. `strict=true` refuses any unreliable observation.
- Add `loo_difference(a, b)` for the paired difference of two models and its
  standard error, with a check that both score the same observations in order.
- Depend on PosteriorStats.jl and MCMCDiagnosticTools.jl. Sensitivity results are unchanged.
  `[sources]` names the PosteriorStats commit that allows DocStringExtensions 0.10.

## 0.1.3

- Lower the Pareto-k limit behind `reliable` for small samples to
  `min(1 - 1/log10(n), 0.7)` for `n` draws, as in R `priorsense`. Fits with
  fewer than about 2,150 draws can newly report an unreliable component.
- Count the mass on both grid endpoints for every pair of different supports,
  including those where rounding moved an endpoint of the grid.

## 0.1.2

- Stabilize CJS distances for nearly equal distributions so rounding in
  the divergence no longer dominates sensitivity at powers close to one.
- Include both endpoints of the grid when comparing different supports.
- Center log densities before scaling to preserve normalized weights under
  large common offsets.
- Warn and use normalized unsmoothed ratios when the Pareto fit returns a
  nonfinite shape. The affected component remains unreliable.
- Derive default names from the column indices of Base views without
  requiring OffsetArrays.

## 0.1.1

- Recognize nonconstant log-density components by distinct values, including
  small components whose variation becomes resolvable under a large power.
- Preserve named column selection for matrices whose column indices do not
  start at one, including reordered selections and default names.
- Rescale extreme finite supports before CJS arithmetic, avoiding overflow
  and underflow in distances and sensitivity summaries. Ordinary supports
  retain the existing arithmetic and PSIS behavior.

## 0.1.0

- Extract model-independent prior/likelihood power-scaling sensitivity from
  BayesianRegressionModels.jl.
- Expose `cjs_dist`, `powerscale_weights`, `powerscale_sensitivity`, and
  `PowerscaleSensitivity`, with Pareto-k and reliability diagnostics.
- Use PSIS.jl for all Pareto smoothing; sort each variable once per summary.
- Validate finite powers, efficiencies, thresholds, and named draw alignment.
- Include synthetic conjugate-model tests and reproducible reference checks.
