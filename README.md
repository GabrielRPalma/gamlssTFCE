# gamlssTFCE

**GAMLSS-based Threshold-Free Cluster Enhancement for EEG / ERP data.**

`gamlssTFCE` provides a spatially-corrected hypothesis-testing pipeline for
scalp EEG. For each electrode it selects the best-fitting
[GAMLSS](https://www.gamlss.com/) response distribution, computes a
likelihood-ratio statistic for the effect of interest, enhances that statistic
map with Threshold-Free Cluster Enhancement (TFCE) over the electrode
neighbourhood, and controls the family-wise error rate with a subject-level
permutation null. By default the null is generated with the **Smith
permutation** (the tested design columns, residualised on the nuisance
covariates, are exchanged between subjects: one model fit per permutation
and no covariate leakage); a Freedman–Lane permutation on the quantile scale
and the classic label shuffle are one argument away.

The package was built from the GAMLSS-TFCE code of the SART replication study
and generalises it so that:

1. **You choose the pool of candidate distributions.** `distribution_pool()`
   ships real-valued (`NO`, `LO`, `TF`) and positive (`GA`, `IGAMMA`, `IG`,
   `LOGNO`) pools, or pass your own vector of family codes.
2. **You choose the model equation.** The right-hand side of the GAMLSS formula
   (e.g. `"group + sex + age"` or `"group * sex + age"`) is a free argument.
3. **A single wrapper returns corrected p-values.** `run_gamlss_tfce()` takes the
   EEG settings (data, electrode positions, response, equation, distribution
   pool, and the effect to test) and returns TFCE-corrected p-values plus the
   observed LRT / TFCE statistics and significance flags.
4. **Hierarchical testing is built in.** `run_hierarchical_tfce()` walks the
   decision flow from the interaction, to the main effects, to the split
   (sub-group) effects (e.g. the group effect within females, within males).
5. **Three permutation methods.** `permutation_method = "smith"` (default)
   permutes the nuisance-residualised design columns of the tested term
   (Winkler et al., 2014) and refits only the full model;
   `"freedman_lane"` permutes probability-integral-transform residuals of
   the null model and refits both models on the rebuilt response;
   `"labels"` shuffles the design labels between subjects.

## Installation

```r
# install.packages("devtools")
devtools::install_github("GabrielRPalma/gamlssTFCE")
```

The heavy statistical dependency is `gamlss` (with `gamlss.dist`); parallel
permutation uses `future` + `furrr`. The package contains C++ code (via
`Rcpp`), so installing from source needs a compiler toolchain: Rtools on
Windows, the Xcode command line tools on macOS.

## Data format

The pipeline expects **long-format** data: one row per `(subject, electrode)`,
with the response column, an integer `electrode` column, a `subject` column, and
one column per factor referenced in your equation. Every factor must be
**subject-constant** (the same value across all of a subject's electrode rows) —
this is what makes the subject-level permutation valid, and it is checked by
`assert_tfce_inputs()`. The same check runs before any model is fitted in
every driver and stops with a clear message if a model variable takes a
single value (e.g. every participant in the same group), and warns if two
categorical terms are perfectly confounded (e.g. `group` identical to
`sex`), since the confounded main effect is then not identifiable. Models
need not contain `group` at all: any factor or continuous covariate in
`formula_rhs` can be the `effect`, alone or in a two-term interaction such
as `c("age", "sex")`.

Electrode positions are supplied either as an EEGLAB `.ced` file (via
`electrode_file`, parsed by `parse_electrode_positions()`), or directly as a
pre-built neighbour matrix `NNmatrix` and area-weight vector `A`.

## Quick start (single effect)

```r
library(gamlssTFCE)

# Synthetic scalp dataset with a real electrode topology (no .ced needed)
sim <- simulate_scalp_dataset(n_subjects = 30, n_electrodes = 16,
                              n_signal = 4, seed = 1)

res <- run_gamlss_tfce(
  data        = sim$data,
  response    = "y",
  formula_rhs = "group + sex + age",  # (2) the equation
  effect      = "group",              # the effect to test
  families    = "real",               # (1) the distribution pool
  NNmatrix    = sim$NNmatrix, A = sim$A,
  cfg = tfce_config(list(n_permutations = 500, n_cores = 4)))

res$pvalues        # TFCE-corrected p-value per electrode
res$observed_lrt   # observed likelihood-ratio statistic per electrode
res$observed_tfce  # TFCE-enhanced observed statistic per electrode
res$null_max_tfce  # permutation null distribution (max TFCE per permutation)
res$significant    # logical vector at alpha = 0.05
```

Each corrected p-value is the position of the electrode's observed TFCE score
within `null_max_tfce`, the permutation distribution of the scalp-wide maximum
TFCE score — so the full null distribution behind the correction is always
part of the result. To additionally keep the permuted TFCE statistics of
*every* electrode (not just the per-permutation maximum), set
`return_null_tfce = TRUE`:

```r
res <- run_gamlss_tfce(
  data        = sim$data,
  response    = "y",
  formula_rhs = "group + sex + age",
  effect      = "group",
  families    = "real",
  NNmatrix    = sim$NNmatrix, A = sim$A,
  return_null_tfce = TRUE,
  cfg = tfce_config(list(n_permutations = 500, n_cores = 4)))

dim(res$null_tfce)                    # n_permutations x n_electrodes
all(apply(res$null_tfce, 1, max) == res$null_max_tfce)  # TRUE
```

The p-values, the null distribution and the RNG stream are identical with and
without the flag; it only controls whether the per-electrode permuted maps are
retained instead of discarded after taking their maximum.

### Choosing the permutation method

```r
# Default: Smith residualised-regressor permutation (see "Method notes").
res_sm <- run_gamlss_tfce(
  data = sim$data, response = "y", formula_rhs = "group + sex + age",
  effect = "group", families = "real", NNmatrix = sim$NNmatrix, A = sim$A,
  cfg = tfce_config(list(n_permutations = 500, n_cores = 4)))

# Freedman-Lane on the quantile scale, or the original label shuffle:
res_fl <- run_gamlss_tfce(
  data = sim$data, response = "y", formula_rhs = "group + sex + age",
  effect = "group", families = "real", NNmatrix = sim$NNmatrix, A = sim$A,
  permutation_method = "freedman_lane",   # or cfg$permutation_method
  cfg = tfce_config(list(n_permutations = 500, n_cores = 4)))
res_lab <- run_gamlss_tfce(
  data = sim$data, response = "y", formula_rhs = "group + sex + age",
  effect = "group", families = "real", NNmatrix = sim$NNmatrix, A = sim$A,
  permutation_method = "labels",
  cfg = tfce_config(list(n_permutations = 500, n_cores = 4)))

res_sm$permutation_method   # "smith"
res_fl$permutation_method   # "freedman_lane"
res_lab$permutation_method  # "labels"
```

The method can also be set once in the configuration
(`tfce_config(list(permutation_method = "labels"))`), which is how
`run_hierarchical_tfce()` picks it up for every effect of the hierarchy.

With a real electrode file:

```r
res <- run_gamlss_tfce(
  data           = my_eeg,
  response       = "peak_amp",
  formula_rhs    = "group + sex + age",
  effect         = "group",
  families       = "real",
  electrode_file = "biosemi128_eeglab.ced")
```

## Raw (uncorrected) p-values

`run_gamlss_tfce()` returns TFCE- and permutation-corrected p-values -
answering "does a spatially-extended effect survive multiple-comparison
correction across electrodes?" Many write-ups also want the raw, per-electrode
likelihood-ratio p-value alongside the corrected one - "what did the
likelihood-ratio test say at this electrode, before any correction?"
`run_gamlss_raw_pvalues()` answers that second question. It runs the same
per-electrode family selection and likelihood-ratio test as
`run_gamlss_tfce()`, but skips TFCE and the permutation null entirely, so it
needs no electrode topology (no `.ced` file, no `NNmatrix`/`A`) and returns
immediately after fitting.

To keep the two results directly comparable, pass `run_gamlss_tfce()`'s
`family_per_electrode` back into `run_gamlss_raw_pvalues()`, so both use the
identical winning family per electrode instead of selecting twice:

```r
tfce_res <- run_gamlss_tfce(
  data        = sim$data,
  response    = "y",
  formula_rhs = "group + sex + age",
  effect      = "group",
  families    = "real",
  NNmatrix    = sim$NNmatrix, A = sim$A,
  cfg = tfce_config(list(n_permutations = 500, n_cores = 4)))

raw_res <- run_gamlss_raw_pvalues(
  data        = sim$data,
  response    = "y",
  formula_rhs = "group + sex + age",
  effect      = "group",
  family_per_electrode = tfce_res$family_per_electrode)

tfce_res$pvalues     # TFCE + permutation FWER-corrected
raw_res$raw_pvalues  # uncorrected per-electrode LRT p-value
raw_res$gaics             # same family-selection diagnostics as tfce_res$gaics
raw_res$wp_out_percentage
raw_res$tail_residual
```

**`raw_pvalues` (and `raw_significant`) are not corrected for multiple
comparisons across electrodes.** Thresholding them electrode-by-electrode to
declare significance inflates the family-wise false-positive rate; use
`run_gamlss_tfce()`'s `pvalues` / `significant` for that decision. Report both
numbers side by side, but only the TFCE-corrected one should drive a
significance claim.

## Visualising results: scalp topoplots

The package renders EEGLAB-style topographic maps natively in R (base
graphics, no extra dependencies), following the same conventions as the
project's interactive dashboard: electrode positions are projected onto the
unit head disc, the statistic is interpolated with inverse-distance
weighting, coloured with the MATLAB parula colormap, and clipped at the head
circle; **filled amber dots** mark raw-significant electrodes and **white
rings** mark TFCE-significant ones, so the uncorrected and corrected
inference can be read from a single map.

```r
# The dashboard view for one effect: raw p-value field + both marker sets,
# a colorbar with a tick at 0.05, and a significant-electrode count line.
plot_gamlss_topoplot(sim$positions, tfce = tfce_res, raw = raw_res,
                     main = "Group effect")

# Corrected p-values only (white rings mark significant electrodes).
plot_gamlss_topoplot(sim$positions, tfce = tfce_res, what = "pvalues")

# Other fields: "observed_lrt", "observed_tfce", "LRT" (raw), "raw_pvalues".
plot_gamlss_topoplot(sim$positions, tfce = tfce_res, what = "observed_tfce")
```

Several maps go on one page with `plot_gamlss_topoplots()` — it accepts a
whole `run_hierarchical_tfce()` result (one map per effect), a named list of
`run_gamlss_tfce()` / `run_gamlss_raw_pvalues()` results, or a named list of
plain per-electrode vectors:

```r
plot_gamlss_topoplots(hres, sim$positions)          # one map per effect
plot_gamlss_topoplots(list(N2 = res_n2, P300 = res_p300), sim$positions)
```

Electrode positions come from `parse_electrode_positions("....ced")`, from
`simulate_scalp_dataset()$positions`, or any data frame with `theta`/`radius`
(EEGLAB polar), `X`/`Y`/`Z` (Cartesian), or ready-made `x`/`y` columns —
see `topoplot_layout()`. The low-level `plot_topoplot()` draws any named
per-electrode vector, and `parula_palette()` exposes the colormap.

### Interactive HTML dashboard

`plot_gamlss_topoplot(..., interactive = TRUE)` trades the static plot for a
self-contained HTML page you open in any browser — no extra R packages, no
server, no other files, just one file you can copy anywhere or attach to an
email. It embeds every statistic already on `tfce`/`raw` for every
electrode, so you can:

- pick which statistic drives the map from a feature selector (raw p-value,
  TFCE-corrected p-value, observed LRT, observed TFCE score), recolouring
  the field and updating the colourbar range/label instantly, client-side;
- hover (or tap, to pin) any electrode for its full statistics — raw
  LRT/df/p-value, TFCE score/corrected p-value, and the GAMLSS fit
  diagnostics (family, GAIC, worm-plot outliers, tail residual) when
  available;
- toggle a dark/light theme, defaulting to your OS preference.

```r
html_file <- plot_gamlss_topoplot(
  sim$positions, tfce = tfce_res, raw = raw_res,
  main = "Group effect", interactive = TRUE)
# writes and opens a self-contained HTML file (tempfile() by default);
# pass file = "report.html", open = FALSE for a batch/report workflow.
```

`plot_gamlss_topoplots(..., interactive = TRUE)` does the same for a whole
page of maps — a `run_hierarchical_tfce()` result (one map per effect), a
named list of results, or plain per-electrode vectors — with three controls
on top of the shared theme toggle:

- **Maps** — multi-select pills toggling any subset of the maps on and off;
- **Statistic** — switch which statistic drives every visible map at once
  ("Auto" keeps each map's own default); and
- **Columns** — organise the grid (Auto packs responsively; 1–4 force a
  fixed column count).

```r
plot_gamlss_topoplots(hres, sim$positions, interactive = TRUE,
                      main = "SART hierarchy")
```

## Interaction test

```r
res_int <- run_gamlss_tfce(
  data = sim$data, response = "y",
  formula_rhs = "group + sex + age",
  effect = c("group", "sex"), is_interaction = TRUE,
  families = "real", NNmatrix = sim$NNmatrix, A = sim$A)
```

## Hierarchical testing (interaction -> main -> split)

```r
hres <- run_hierarchical_tfce(
  data = sim$data, response = "y",
  factor1 = "group", factor2 = "sex", covariate = "age",
  families = "real", NNmatrix = sim$NNmatrix, A = sim$A,
  cfg = tfce_config(list(n_permutations = 500, n_cores = 4)))

names(hres)
# "interaction", "group", "sex", "age",
# "group_for_sex_0", "group_for_sex_1",   # group effect within each sex
# "sex_for_group_0", "sex_for_group_1",   # sex effect within each group
# ".meta"

hres$interaction$pvalues
hres$group_for_sex_0$significant
hres$.meta$skipped_splits   # splits that could not be run (e.g. confounded factors)
```

The split stage is only run for categorical factors; a split whose subset
leaves the permuted factor with a single level is skipped with a warning and
listed in `.meta$skipped_splits`, so the interaction and main effects are
never lost.

## Configuration

`tfce_config()` collects the TFCE and permutation controls (with sensible
defaults):

| Field | Default | Meaning |
|-------|---------|---------|
| `neighbourhood_mm` | 40 | Electrode neighbour radius (mm) |
| `n_permutations` | 1000 | Permutations for the FWER null |
| `E`, `H` | 0.5, 2 | TFCE extent / height exponents |
| `deltah` | 0.1 | Height-integration step |
| `seed` | 42 | RNG seed |
| `n_cores` | 8 | Parallel workers |
| `alpha` | 0.05 | Significance level |
| `permutation_method` | "smith" | `"smith"`, `"freedman_lane"` or `"labels"` |
| `fit_engine` | "gamlss" | `"gamlss"` or `"native"` (compiled fits, much faster; see below) |
| `smith_weighted` | TRUE | Residualise with the reduced fit's working weights |
| `interaction_scheme` | "pair" | Label-permutation scheme for interactions |
| `verbose` | TRUE | Print progress messages |

Override any subset:

```r
cfg <- tfce_config(list(n_permutations = 5000, H = 1, n_cores = 16))
```

### Faster permutations: the native fit engine

Every model fitted inside the test has the same simple shape (`mu` on a
linear predictor, constant `sigma`), and only its deviance is used.
`fit_engine = "native"` fits those models with a compiled routine instead
of `gamlss()`:

```r
res <- run_gamlss_tfce(
  data = sim$data, response = "y",
  formula_rhs = "group + sex + age", effect = "group",
  family_per_electrode = "NO", NNmatrix = sim$NNmatrix, A = sim$A,
  cfg = tfce_config(list(n_permutations = 5000, fit_engine = "native")))
```

| 128 electrodes, 40 subjects, 500 permutations, 10 workers | `"gamlss"` | `"native"` |
|---|---|---|
| Smith (default) | 10.7 s | 0.27 s |
| Freedman-Lane | 21 s | 0.72 s |
| labels | 10.5 s | 1.5 s |

* **Same model, same likelihood.** The native routine converges more
  tightly than `gamlss()`, so statistics agree up to gamlss's convergence
  tolerance, not bit for bit; in the 128-electrode comparison study the two
  engines gave the same decisions and minimum p-values throughout.
* **Where it applies.** Families `NO`, `LOGNO`, `LO`, `TF`, `GA`, `IG`,
  `IGAMMA` (`native_families()`, both built-in pools), formulas without
  smoother, random-effect or offset terms. Electrodes with any other family
  are fitted with `gamlss()` for the whole run, so the observed statistic
  and its null always come from the same engine.
* **`TF` is a special case.** Its likelihood is unbounded on small samples,
  so the native routine reproduces gamlss's own algorithm and convergence
  flag step for step instead of maximising harder; nulls and p-values
  matched `gamlss()` exactly in simulation, at 5-20x the speed.
* **The default is unchanged.** With `fit_engine = "gamlss"` results are
  byte-identical to earlier versions.

Family selection always uses `gamlss()`. See `?native_engine`.

## Method notes

- **TFCE.** Above-threshold electrodes are clustered on the neighbour matrix
  (via an internal union-find pass, recomputed only at heights where the
  above-threshold set changes); each electrode accumulates
  `(extent^E) * (thr^H) * deltah` integrated over the height range
  (Smith & Nichols, 2009).
- **Permutation null, `"smith"` (default).** Winkler et al. (2014, Table 2,
  "Smith"), adapted to GAMLSS. At every electrode the design of the mean is
  split into the tested columns `X` (the factor's dummy columns, or the
  interaction's product columns) and the nuisance columns `Z` (intercept,
  other factors, covariates); `X` is residualised on `Z` with the reduced
  fit's working weights, `X_Z = X - Z (Z'WZ)^-1 Z'W X`. A single
  subject-level permutation, shared by all electrodes, hands each subject
  the residualised row of another subject while the response and `Z` stay
  put; the full model `y ~ Z + X_Z*` is refitted and compared with the
  *cached* reduced fit `y ~ Z`, which never changes. Because
  `span(Z, X_Z) = span(Z, X)` the observed statistics are exactly the usual
  ones (the package checks this at run time). One GAMLSS fit per electrode
  per permutation for main effects and interactions, nuisance covariates
  cannot leak into the null, and the result depends on `seed` only.
  Requires every subject at every electrode.
- **Permutation null, `"freedman_lane"`.** Freedman & Lane (1983)
  adapted to GAMLSS via the randomised quantile residuals of Dunn & Smyth
  (1996). At every electrode the *reduced* model of the likelihood-ratio test
  (full model minus the tested factor; the main-effects model for an
  interaction) is fitted once on the observed data, and each subject's
  probability-integral-transform residual `u = F(y | theta_hat)` is computed
  (a uniform draw on `(F(y - 1), F(y)]` for discrete families, drawn once
  before the loop). A single subject-level permutation, shared by all
  electrodes, then hands each receiver the donor's residual, and the
  pseudo-response is `y* = F^{-1}(u_donor | theta_hat_receiver)`: every
  subject keeps its own covariates and null-model parameters. Both models
  are refitted on `y*` and the LRT map is TFCE-enhanced exactly as for the
  observed data (which corresponds to the identity permutation). Nuisance
  covariates stay attached to their subjects, and the interaction is tested
  under "main effects present, no interaction". Costs two GAMLSS fits per
  electrode per permutation and needs every subject at every electrode.
- **Permutation null, `"labels"`.** Labels are shuffled **per subject**
  (constant across a subject's electrode rows) and the models are refitted
  on the relabelled data; the reduced fit of a main effect is cached, which
  makes this roughly twice as fast. For interactions the joint
  `(factor1, factor2)` pairing is shuffled ("pair" scheme), preserving both
  marginals so only the interaction is broken.
- **FWER p-values.** Each electrode's corrected p-value is
  `(#{null max TFCE >= observed} + 1) / (n_permutations + 1)`, using the
  maximum TFCE across electrodes per permutation. The null distribution is
  returned as `null_max_tfce`, and `return_null_tfce = TRUE` additionally
  returns the per-electrode permuted TFCE maps as `null_tfce`.
- **Reproducibility.** Under `"smith"` and `"freedman_lane"` the result
  depends on `seed` only: the permutation matrix (and the residual
  randomisation) is drawn up front and the workers never touch the RNG, so
  `n_cores` is free to change.
  Under `"labels"` results are exactly reproducible for a fixed
  `(seed, n_cores)` pair; the permutation RNG streams come from L'Ecuyer-CMRG
  seeding and the per-worker chunk layout, not from scheduling order.

## Citation

If you use `gamlssTFCE` in your work, please cite the paper that introduces
the method:

> Palma, G. R., Ferguson, J., & McMackin, R. (2026). gamlssTFCE: Tailored
> distributional regression of spatially-interdependent electrophysiological
> measures. *medRxiv*. https://doi.org/10.64898/2026.12.15.26370551

```bibtex
@article{palma2026gamlsstfce,
  title   = {{gamlssTFCE}: Tailored distributional regression of
             spatially-interdependent electrophysiological measures},
  author  = {Palma, G. R. and Ferguson, J. and McMackin, R.},
  year    = {2026},
  journal = {medRxiv},
  doi     = {10.64898/2026.12.15.26370551},
  url     = {https://www.medrxiv.org/content/10.64898/2026.12.15.26370551v1},
  note    = {Preprint}
}
```

## References

- Winkler, A. M., Ridgway, G. R., Webster, M. A., Smith, S. M., & Nichols,
  T. E. (2014). Permutation inference for the general linear model.
  *NeuroImage*, 92, 381–397. https://doi.org/10.1016/j.neuroimage.2014.01.060
- Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of reported
  significance levels. *Journal of Business & Economic Statistics*, 1(4),
  292–298. https://doi.org/10.1080/07350015.1983.10509354
- Dunn, P. K., & Smyth, G. K. (1996). Randomized quantile residuals. *Journal
  of Computational and Graphical Statistics*, 5(3), 236–244.
- Smith, S. M., & Nichols, T. E. (2009). Threshold-free cluster enhancement.
  *NeuroImage*, 44(1), 83–98.
- Rigby, R. A., & Stasinopoulos, D. M. (2005). Generalized additive models for
  location, scale and shape. *JRSS-C*, 54(3), 507–554.

## Author

Developed and maintained by **Dr. Gabriel R. Palma** ([www.gabrielrpalma.com](https://www.gabrielrpalma.com)).

## License

Copyright (c) 2026 Gabriel Rodrigues Palma. Licensed under the
[GNU General Public License, version 3 or later](https://www.gnu.org/licenses/gpl-3.0.html)
(GPL >= 3). See `LICENSE.md`.
