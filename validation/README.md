# Numerical validation

## Current dependency acceptance (2026-12-02)

All 207 portable package assertions passed on Julia 1.10.12 with the maintained
PrecompileTools 1.4.0 and RecipesBase 1.4.0 revisions in
[`ci/current_dependencies.jl`](../ci/current_dependencies.jl). These forks extend
the current releases to Julia 1.10; their registered releases require Julia 1.12.
CI installs both revisions before running the package tests. This setup adds
the two transitive dependencies to the disposable CI project.

The docs manifest records the same public revisions, replacing PrecompileTools
1.2.1 and RecipesBase 1.3.4. The acceptance run checked their versions and exact
git revisions, then ran `Pkg.test("PowerScaling"; allow_reresolve=false)`.
It exited successfully in 84 seconds, including dependency setup and compilation.
Expected PSIS warnings came from the deliberately short-tail and unstable-weight
test cases. This check did not rerun the optional R/BRM comparison or render docs.

### Documentation runtime and rendering

The docs environment pins DocumenterVitepress 0.3.14 and NodeJS 2.0.2 from
their maintained forks, which supply Node 26.14.0 and npm 12.2.3. The 0.3.14
production and development checks below passed on Julia 1.10.12. The earlier
0.3.13 checks also passed on Julia 1.13.4 from a clean checkout using the Docs
workflow's dependency installation command. Those earlier results do not
establish 0.3.14 acceptance on Julia 1.13.4. No deployment was performed by
these local checks.

Browser checks exercised local search, version selection and API navigation at 1400 and
980 pixels in light and dark themes. All four views were inspected, with no
page errors or page-wide horizontal overflow. The VitePress 2 configuration
awaits MathJax initialization and preserves Documenter's case-sensitive anchors.

The 0.3.12 renderer writes `siteinfo.js` into each rendered output directory.
Standalone builds use an empty current-version marker and omit `versions.js`,
which deployment creates at the assembled site's root. The matching config and
version picker use that metadata instead of the preview hostname. Both Julia
versions passed checks of all three HTML pages and 79 local asset, link and
fragment references. Browser checks on `powerscaling-preview.test` passed all
four theme/width combinations, local search and API navigation, with no failed
requests or HTTP errors. The 0.3.12 clean Julia 1.13.4 run exited successfully in
166 seconds. These checks cover standalone output; deployed version metadata
and navigation require a separate check after publication.

The subsequent npm 12 adoption passed the actual Julia 1.10 docs build and
the same 79 reference checks in 36 seconds. A clean Julia 1.13.4 checkout
installed its npm dependencies with a fresh cache and Git configuration
rewrites disabled, then built the site and passed the reference and four-view
browser checks in 69 seconds. Both runs reported Node 26.14.0 and npm 12.2.3.
They used the ordinary `DocumenterVitepress.npm_cmd()` provider, which supplies
npm 12's root Git-dependency permission. No global npm installation or site
executable override was used. All four final screenshots were inspected.

The 0.3.14 follow-up uses published renderer revision
`35f9df9da53662dfc20d7ee2f7dcc0d243e60073` and its matching version picker.
On Julia 1.10.12, strict npm installation, the actual site build and all 79
production reference checks passed. The renderer generated authoritative
`build/.documenter/public/siteinfo.js` with the empty local-version marker.
The declared `docs:dev` command then served that generated development tree.
Production and development each passed local search, API and version
navigation in both themes at both widths, without page or network errors;
all eight captures were inspected. The complete check exited successfully
in 87 seconds and stopped its own development server. This exercised the
repository's normal full `makedocs` followed by `docs:dev`; it did not test
`build_vitepress=false`. Hosted checks and deployed metadata remain separate
acceptance steps after landing.

The maintained VitePress 2.0.0-alpha.21+compat.1 revision
`53a9ed7a6cd3b5e9b493bce186c028e8b9f62ad4` resolves DocSearch's JavaScript,
CSS and side-panel packages to 5.2.0. The clean Julia 1.13.4 check installed
from the public Git URL with a fresh npm cache and no Git configuration
rewrites, then built the site and passed the browser checks. The existing
local search and custom MathJax 4 adapter remain in use.

The warning banner layers its warning tint over the opaque theme background,
so page text does not show through. Its compiled CSS was checked, and an
isolated preview using the exact CSS over the deployed page passed both
themes and widths. This preview did not publish the change.

## Reference checks

The package tests check CJS identities and invariances, input preservation,
validation failures, agreement with PSIS.jl, and an analytic conjugate Normal
model. The analytic CJS oracle integrates the two closed-form posterior CDFs
on the empirical sample's finite support, independently of importance weights.

`references.jl` adds a comparison to the original BRM generic implementation
and to R `priorsense`, using only synthetic Normal models. It reads BRM's
generic definitions directly from a caller-supplied checkout; no BRM code or
model dependencies are bundled into this package.

With R `priorsense` installed, run from the repository root:

```julia
using Pkg
Pkg.test(; test_args=["references", "/path/to/BayesianRegressionModels.jl", "/path/to/output"])
```

The BRM acceptance tolerance is `atol=rtol=1e-8` for sensitivity and Pareto-k;
weight tolerance is `atol=1e-12, rtol=1e-8`. The R check passes Julia's weights
to R for a separate CJS comparison (`atol=1e-10, rtol=1e-8`), then compares the
complete R and Julia summaries (`atol=5e-4, rtol=0.005`) to accommodate the
different PSIS implementations used by R `priorsense` and Julia `PSIS`.

## Verification receipt (2026-11-02)

The command above passed offline on Julia 1.10.12 with PowerScaling 0.1.0,
PSIS 0.9.10, R 4.5.2, priorsense 1.4.0, and posterior 1.7.0: 116 portable
Julia assertions, 36 BRM comparisons, and 3 R comparisons (155 total).
The BRM checkout was `9b56261dbb2d6140c8c1040be9663b9c87a53e38`;
the two reference source files were unchanged from the original extraction
checkout `9210eeb2271dfbfade66361a99e6626edbfb8f77`.

| BRM comparison | Maximum absolute error |
| --- | ---: |
| Sensitivity | 4.599521935197415e-12 |
| Normalized PSIS weights | 9.75781955236954e-19 |
| Pareto-k | 7.951972413877684e-15 |

| R comparison | Julia | R priorsense |
| --- | ---: | ---: |
| CJS using the same weights | 0.0017880402235187765 | 0.0017880402235180347 |
| Prior sensitivity | 0.12457191859556127 | 0.12456797051043805 |
| Likelihood sensitivity | 0.13629035617558058 | 0.13627758078567165 |

CI runs the portable Julia suite; the optional cross-language check requires
R and an external BRM checkout. These comparisons cover synthetic Normal
models, not every posterior geometry or severe importance-sampling failure.

The docs environment was resolved offline with Documenter 1.19.0 and
DocumenterVitepress 0.3.9. Documenter's executable example, cross-references,
and `checkdocs=:exports` passed with `build_vitepress=false` and remote source
links disabled for the local check. The VitePress bundle and deployment are
left to the repository's Docs workflow after publication.
