---
title: ivx
type: project
status: active
created: 2026-12-27
updated: 2026-12-27
sources: []
tags: [project, tool]
verified_commit: f54bb860447966972bb9ddd5792fd90d1b0a7754
files: [DESCRIPTION, R, src, .github/workflows]
---
# ivx

R package on CRAN for predictive regressions with persistent regressors, using the IVX method and its extensions.

## Stack
R with Rcpp and RcppArmadillo. Imports: `DESCRIPTION`.

## Run and test
`devtools::load_all()`, `devtools::test()`, `devtools::check()`, `devtools::document()`. The repo `CLAUDE.md` has the local toolchain for `--as-cran` checks, and `cran-release.md` the release checklist. CI is GitHub Actions from the r-lib/actions v2 templates (`.github/workflows/`).

## Layout
The repo `CLAUDE.md` maps every file to the paper it implements.
- `R/`, `src/` estimators, bootstrap and subsample tests, non-IVX benchmarks
- `research/` literature and replications, not part of the built package
- `tools/version-consistency.R` keeps `DESCRIPTION`, `NEWS.md` and `CITATION.cff` in step; a workflow runs it
- Workflows also deploy the site to `gh-pages`, re-render the README and check that Zenodo archived each release

Related: [[projects/ivx-project/ivx-project]] is the umbrella repo with the paper; [[projects/exuber/exuber]] is the sister package on bubbles. [[conventions]].
