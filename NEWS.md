# gamlssTFCE 0.4.0

## Compiled code: native fit engine (opt-in) and C++ TFCE kernel

* New `fit_engine` setting (`tfce_config()`, `tfce_correct_one_effect()`,
  `tfce_correct_subgroup()`, the LRT-map functions). The default,
  `"gamlss"`, is unchanged: every result is byte-identical to 0.3.0.
  `fit_engine = "native"` fits the models inside the test (reduced fits,
  observed map, every permutation) with a compiled maximum-likelihood
  routine instead of `gamlss::gamlss()`. It fits the same model (`mu` on a
  linear predictor with the family's default link, the other parameters
  constant) and applies to the families `NO`, `LOGNO`, `LO`, `TF`, `GA`,
  `IG`, `IGAMMA` (both built-in pools) with formulas free of smoother,
  random-effect and offset terms; any other
  electrode is fitted by `gamlss()` for the whole run, and a formula it
  cannot handle switches the run back to `"gamlss"` with a warning. See
  `?native_engine`.
* Speed, 128 electrodes x 40 subjects, 500 permutations, 10 workers
  (`tests/comparison/`): Smith 10.7 s -> 0.27 s, Freedman-Lane 21 s -> 0.72 s,
  labels 10.5 s -> 1.5 s (main effects). Under Smith with every electrode
  native, the whole permutation loop (design permutation, fit, LRT, TFCE,
  maximum) runs in compiled code.
* Accuracy, two-parameter families: both engines maximise the same
  likelihood; the native routine converges more tightly (`1e-9` on the global deviance against gamlss's
  `0.001`), so deviances agree to rounding for `NO`/`LOGNO`, typically to
  `1e-5` or better otherwise, and are not bit-identical. In the
  128-electrode comparison study every significance decision and every
  minimum p-value was the same under both engines for all three permutation
  methods (`tests/comparison/REPORT.md`, section 6).
* Accuracy, `TF`: the t family's likelihood is unbounded on samples of this
  size (`nu` and `sigma` can collapse onto a few points), so what `gamlss()`
  returns is where its RS algorithm stops, plus a convergence flag. The
  native `TF` routine therefore reproduces that algorithm step for step
  (same starting values, inner iterations, step halving, `c.crit`, `n.cyc`
  and convergence rule) rather than maximising harder. In 1800 simulated
  fits it gave the same convergence flag as `gamlss()` every time and, on
  converged fits, the same deviance to `1e-9`; null distributions and
  p-values were identical in all 24 pipeline configurations tested, 5-20x
  faster (`dev/compare_native_tf.R`).
* `dev/compare_native_estimates.R` compares coefficients, `sigma` and
  deviance of the native fits with `gamlss()` family by family.
* New exported functions `native_fit()` and `native_families()`.
* `tfce_enhance()` is now compiled (C++) and bit-identical to the pure-R
  kernel of 0.1.0-0.3.0 (kept in the tests as a reference), about 8-14x
  faster. One behaviour change: a map whose maximum is positive but below
  `deltah` now scores zero everywhere instead of stopping with
  `"wrong sign in 'by' argument"`.
* The package now contains compiled code: installing from source needs a
  C++ toolchain (Rtools on Windows, Xcode command line tools on macOS).
  New dependency: `Rcpp`.
* `dev/benchmark.R` gains native tiers and an opt-in 128-electrode tier
  (`GAMLSSTFCE_BENCH_LARGE=1`); `tests/comparison/` gains
  `GAMLSSTFCE_CMP_ENGINE`.

# gamlssTFCE 0.3.0

## Smith permutation (new default)

* New permutation method `permutation_method = "smith"` (Winkler et al.,
  2014, NeuroImage 92:381-397, Table 2 "Smith"): the tested design columns
  are residualised on the nuisance design with the reduced fit's working
  weights, `X_Z = X - Z (Z'WZ)^-1 Z'W X`, and exchanged between subjects
  with one permutation shared by all electrodes; the response and the
  covariates never move. Because `span(Z, X_Z) = span(Z, X)` the observed
  LRT map is unchanged (checked at run time), and because the reduced fit
  never sees the permuted columns it is cached: one GAMLSS fit per electrode
  per permutation for main effects *and* interactions, i.e. the cost of
  label shuffling with the covariate protection of Freedman-Lane. See
  `?smith_permutation`.
* `"smith"` is now the default of `tfce_correct_one_effect()`,
  `tfce_correct_subgroup()`, `run_gamlss_tfce()` and `tfce_config()`;
  `"freedman_lane"` and `"labels"` are unchanged and still selectable. New
  `smith_weighted` argument / config field (default `TRUE`).
* New exported building blocks: `residualise_term_columns()`,
  `smith_tested_terms()`, `prepare_smith_electrodes()`,
  `permute_frames_smith()`, `smith_lrt_map()`.
* Internal: the Freedman-Lane and Smith schemes share one pre-drawn
  subject-permutation engine; Freedman-Lane and label results are
  byte-identical to 0.2.0.
* `tests/comparison/` compares the three schemes on 128-electrode scalps
  (speed, FWER, power, p-value agreement); see its `REPORT.md`.

# gamlssTFCE 0.2.0

## Freedman-Lane permutation (new default)

* New permutation method `permutation_method = "freedman_lane"` (Freedman &
  Lane, 1983, on the quantile scale via the randomised quantile residuals of
  Dunn & Smyth, 1996): the reduced model of the likelihood-ratio test is
  fitted once, its PIT residuals are exchanged between subjects with one
  permutation shared by all electrodes, each subject's response is rebuilt
  from its own null-model parameters and the donor's residual, and both
  models are refitted. Nuisance covariates stay attached to their subjects
  and the interaction is tested under "main effects, no interaction". See
  `?freedman_lane`.
* The previous label-shuffling scheme is kept as `permutation_method =
  "labels"` and is byte-identical to 0.1.0 for a given `(seed, n_cores)`.
* `permutation_method` is available on `tfce_correct_one_effect()`,
  `tfce_correct_subgroup()`, `run_gamlss_tfce()` and, through
  `tfce_config()`, `run_hierarchical_tfce()`. Every result now carries a
  `permutation_method` element.
* Under `"freedman_lane"` the null depends on `seed` only, not on
  `n_cores`; the caller's RNG stream is left untouched.
* New exported building blocks: `compute_pit_residuals()`,
  `fit_null_reference_models()`, `draw_subject_permutation_matrix()`,
  `permute_frames_freedman_lane()`.

## Input checks for other designs

* `assert_tfce_inputs()` now rejects any model variable with a single value
  with a message naming it (previously every fit failed silently, giving NA
  statistics or `object 'NA' not found` after family selection), and warns
  when two categorical model terms are perfectly confounded at the subject
  level (the confounded main effect has LRT 0 everywhere). It gains
  `formula_rhs` and `check_aliasing` arguments and is run by
  `run_gamlss_tfce()`, `run_gamlss_raw_pvalues()` and
  `run_hierarchical_tfce()` before family selection.
* `run_hierarchical_tfce()` no longer aborts the whole run at the split
  stage: a split whose subset leaves the permuted factor with fewer than two
  levels is skipped with a warning, the split stage is skipped altogether
  (with a warning) when `factor1` or `factor2` is continuous, and the
  skipped names are returned in `.meta$skipped_splits`.

# gamlssTFCE 0.1.0

* Initial release: per-electrode GAMLSS family selection, likelihood-ratio
  maps for main effects and interactions, TFCE enhancement, subject-level
  label-permutation FWER correction, hierarchical testing, raw p-values and
  scalp topoplots (static and interactive HTML).
