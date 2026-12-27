args <- commandArgs(trailingOnly = TRUE)
out <- args[[1]]
library(priorsense)
library(posterior)
library(loo)
d <- read.csv(file.path(out, "draws.csv"))
draws <- as_draws_matrix(d[, c("mu", "lprior", "log_lik")])
s <- powerscale_sensitivity(draws, variable = "mu", moment_match = FALSE)

# One row per draw and one column per observation, with independent draws.
scores <- function(name) loo(as.matrix(read.csv(file.path(out, name))), r_eff = 1)
flagged <- suppressWarnings(scores("flagged.csv"))
comparison <- loo_compare(list(a = scores("uniform.csv"), b = scores("informed.csv")))
a <- comparison$model == "a"

values <- list(
  distance = cjs_dist(d$mu, d$mu, y_weights = d$julia_weights),
  # Different supports use the common grid instead of the shared draws.
  shifted = cjs_dist(d$mu, 0.3 + 1.2 * d$mu[1:3001]),
  prior = s$prior[[1]],
  likelihood = s$likelihood[[1]],
  pareto_k = flagged$diagnostics$pareto_k,
  pointwise = flagged$pointwise[, "elpd_loo"],
  elpd = flagged$estimates["elpd_loo", "Estimate"],
  se_elpd = flagged$estimates["elpd_loo", "SE"],
  # a minus b. R lists each model relative to the best one, which is b.
  elpd_diff = comparison$elpd_diff[a],
  se_elpd_diff = comparison$se_diff[a]
)
writeLines(sprintf("%s,%s", names(values), sapply(values, function(v) paste(sprintf("%.17g", v), collapse = ","))),
           file.path(out, "r_values.csv"))
cat("R_VERSIONS", R.version.string,
    "priorsense=", as.character(packageVersion("priorsense")),
    "posterior=", as.character(packageVersion("posterior")),
    "loo=", as.character(packageVersion("loo")), "\n")
print(s)
