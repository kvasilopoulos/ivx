# ivx

R package: IVX (extended instrumental variable) inference for predictive regressions with
persistent regressors. Rcpp/Armadillo backend.

## Map
- `R/ivx.R` — `ivx()` / `ivx_fit()` (Kostakis, Magdalinos & Stamatogiannis 2015); core is
  `src/ivx_fit_cpp.cpp`. Tuning via `beta`, `cz`, `bandwidth`; `robust = TRUE` for Eicker-White;
  `lag_y = TRUE` lag-augmented (Demetrescu 2014).
- `R/ivx-ar.R` — `ivx_ar()` IVX-AR (Yang, Long, Peng & Cai 2020).
- `R/ivx-ra.R` — `ivx_ra()` residual-augmented IVX (Demetrescu & Rodrigues 2022);
  `horizon > 1` is the transformed-regression test (Demetrescu, Rodrigues & Taylor 2023).
- `R/ivx-qr.R` — `ivx_qr()` IVX quantile regression (Lee 2016), `ivx_qr_boot()` block
  bootstrap (Fan & Lee 2019); uses `quantreg`.
- `R/ivx-sys.R` — `ivx_sys()` systems IVX (Kostakis, Magdalinos & Stamatogiannis 2023); `src/ivx_sys_fit_cpp.cpp`.
- `R/ivx-boot.R` — `ivx_boot()` residual / fixed-regressor wild bootstrap (DGRT 2023);
  `src/var_sim.cpp` for the regressor recursion.
- `R/ivx-episodic.R` — `ivx_episodic()` subsample sup/ave tests (DGRT 2022); `src/sub_ivx.cpp`.
- `R/ivx-iv.R` — `ivx_iv()` 2SLS with sine/fractional/long-difference instruments
  (Breitung & Demetrescu 2015).
- Non-IVX benchmarks: `R/cy-test.R` (`cy_test()`, Campbell-Yogo 2006; DF-GLS quantile table
  `dfgls_q` and CY Table 2 in `R/sysdata.rda`, built by `data-raw/dfgls-quantiles.R`),
  `R/arm.R` (`arm()`, Amihud-Hurvich-Wang 2009), `R/elliott-cf.R` (`elliott_cf()`, Elliott 2011),
  `R/hlt-test.R` (`hlt_test()`, Harvey-Leybourne-Taylor 2021), `R/el-test.R` (`el_test()`,
  Liu-Yang-Cai-Peng 2019; `el_ratio()` is a generic Owen EL solver).
- `R/utils.R` — `ivx_frame()` / `ivx_finish()` (model-frame boilerplate shared by every formula
  interface; the intercept is always dropped from the terms), `adf_lag()` (ADF regression with
  BIC/MBIC lag choice, used by `cy_test` and `hlt_test`).
- `R/ac_test.R` — serial-correlation diagnostics. `R/methods*.R`, `R/extract-texreg-methods.R` —
  S3 / texreg support. `R/auto-ar.R` — AR order selection helper.
- `tests/testthat/test-<file>.R` mirrors each `R/` file.
- `research/` — literature for extensions (not built). See `research/CLAUDE.md`.

## Git
- Never add a `Co-Authored-By` trailer or any AI-attribution line to commit messages.

## Changelog
- Every user-visible change (new function/argument, changed output, bug fix,
  breaking change) gets a bullet in `NEWS.md` under the current development
  version, in the same commit as the change.

## Release / CRAN
- `cran-release.md` is the pre-submission checklist; `cran-comments.md` goes to CRAN.
  Both are build-ignored.
- `DESCRIPTION` Description stays short: the two founding IVX citations plus one
  sentence on extensions — do not cite every implemented paper there (citations
  belong in the Rd `@references` and vignettes).
- Local toolchain for `R CMD build`/`check --as-cran`: pandoc from RStudio
  (`RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"`, put it
  on PATH) and TinyTeX (`C:/Users/User/AppData/Roaming/TinyTeX/bin/windows`) for the PDF
  manual (needs the `courier`, `psnfss`, `helvetic`, `times`, `makeindex` TeX packages; tlmgr
  repository set to the texlive.info 2026 archive). Build and check the tarball in a scratch directory, not in the repo.
- Never write R source or vignette text through Python string literals: `\b`, `\t`, `\r`,
  `\a`, `\v` in LaTeX macros (`\beta`, `\tilde`, `\rho`, `\alpha`, `\varepsilon`) become
  control characters and break the manual. Use Edit/Write, or raw strings.
- Language is en-GB (`spelling::spell_check_package()`, `inst/WORDLIST`).
- Deprecated: `drop1()`/`add1()`/`step()` on ivx objects (RSS-based, not valid for an IV
  estimator). Keep them warning; do not extend them.

<!-- knowledge:start -->
## Knowledge wiki
This repo's wiki lives in `./wiki` (committed with the code; overview: `wiki/ivx.md`). It is linked into the
shared vault at `./knowledge` (-> C:\Users\User\knowledge), where `knowledge/CLAUDE.md` holds the rules (frontmatter, wikilinks, INGEST/QUERY/LINT).
- Open work: skill `task`, board `knowledge/tasks/ivx/BOARD.md`. No other task or todo list. Work for another repo: `python knowledge/scripts/tasks.py add --repo <name> --group Triage "..."`.
- Write the wiki to the repo wiki standard: `knowledge/REPO-WIKI.md` (layout, page types, frontmatter, links). Scaffold pages with `python knowledge/scripts/new_page.py ivx architecture|decision|runbook|integration|concept "<Title>"`.
- Update the wiki page that describes a behaviour in the same change that alters it; then run `python knowledge/scripts/reindex.py` and `python knowledge/scripts/lint.py`.
- Find things with `python knowledge/scripts/search.py "<terms>"` before browsing `knowledge/wiki/INDEX.md`. Never edit `knowledge/raw/`.
<!-- knowledge:end -->
