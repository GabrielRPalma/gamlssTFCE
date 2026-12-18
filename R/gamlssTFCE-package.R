#' gamlssTFCE: GAMLSS-based Threshold-Free Cluster Enhancement for EEG
#'
#' A flexible pipeline for spatially-corrected hypothesis testing of EEG / ERP
#' data. For each electrode it selects the best-fitting Generalised Additive
#' Model for Location, Scale and Shape (GAMLSS) response distribution from a
#' user-chosen pool, computes a likelihood-ratio statistic for the effect of
#' interest, enhances the resulting statistic map with Threshold-Free Cluster
#' Enhancement (TFCE) over the electrode neighbourhood, and controls the
#' family-wise error rate with a subject-level permutation null. The null is
#' generated, by default, with the Smith residualised-regressor permutation
#' ([smith_permutation]); a Freedman-Lane permutation on the quantile scale
#' ([freedman_lane]) and the classic label shuffle are available through
#' `permutation_method`.
#'
#' @section Main entry points:
#' \itemize{
#'   \item [run_gamlss_tfce()] - corrected p-values for a single effect (the
#'     main wrapper). Returns the observed LRT map, the TFCE-enhanced map, the
#'     max-TFCE permutation null distribution and, optionally, the full
#'     permuted TFCE statistics.
#'   \item [run_gamlss_raw_pvalues()] - raw (uncorrected) per-electrode
#'     likelihood-ratio p-values and family-selection diagnostics, without
#'     TFCE/permutation correction; contrast with [run_gamlss_tfce()].
#'   \item [run_hierarchical_tfce()] - interaction -> main -> split-effect flow
#'     for a two-factor design.
#'   \item [tfce_config()] - the TFCE / permutation control parameters.
#'   \item [simulate_scalp_dataset()] - synthetic data (with electrode
#'     topology) for examples and tests.
#' }
#'
#' @section Building blocks:
#' Every stage of the pipeline is exported and can be used on its own:
#' \itemize{
#'   \item Electrode topology: [parse_electrode_positions()],
#'     [build_nn_matrix()], [compute_electrode_areas()].
#'   \item Family selection: [distribution_pool()], [fit_gamlss_models()],
#'     [select_best_gamlss()], [select_family_per_electrode()].
#'   \item Likelihood-ratio testing: [compare_gamlss_main_effect()],
#'     [test_gamlss_interaction()], [compute_lrt_map_for_effect()],
#'     [compute_lrt_map_for_interaction()].
#'   \item TFCE and permutation correction: [tfce_enhance()],
#'     [tfce_correct_one_effect()], [tfce_correct_subgroup()].
#'   \item Smith permutation pieces: [residualise_term_columns()],
#'     [smith_tested_terms()], [prepare_smith_electrodes()],
#'     [permute_frames_smith()], [smith_lrt_map()] (see [smith_permutation]).
#'   \item Freedman-Lane permutation pieces: [compute_pit_residuals()],
#'     [fit_null_reference_models()], [draw_subject_permutation_matrix()],
#'     [permute_frames_freedman_lane()] (see [freedman_lane]).
#'   \item Visualisation: [plot_gamlss_topoplot()] (one EEGLAB-style scalp
#'     map straight from the result objects, with raw- and TFCE-significance
#'     markers), [plot_gamlss_topoplots()] (a page of maps, e.g. one per
#'     hierarchical effect), [plot_topoplot()] (any per-electrode vector),
#'     plus [topoplot_layout()] and [parula_palette()].
#' }
#'
#' @section Data format:
#' The pipeline expects long-format data: one row per `(subject, electrode)`,
#' with the response column, an integer `electrode` column, a `subject`
#' column, and one column per factor referenced in the model equation. Every
#' factor must be subject-constant, which is what makes the subject-level
#' permutation valid; [assert_tfce_inputs()] checks these assumptions.
#'
#' @section Permutation methods:
#' \describe{
#'   \item{`"smith"` (default)}{The tested design columns are residualised
#'     on the nuisance design (Winkler et al., 2014, "Smith") and exchanged
#'     between subjects with one permutation shared by all electrodes; the
#'     response and the covariates never move, so the reduced fit is cached
#'     and each permutation costs one fit per electrode, while covariate
#'     confounding cannot leak into the null. Requires a complete subject x
#'     electrode design.}
#'   \item{`"freedman_lane"`}{The reduced (null) model is fitted
#'     once per electrode, its probability-integral-transform residuals
#'     (Dunn & Smyth, 1996) are exchanged between subjects with one
#'     permutation shared by all electrodes, each subject's response is
#'     rebuilt from its own null-model parameters and the donor's residual
#'     (Freedman & Lane, 1983), and both models are refitted. Nuisance
#'     covariates stay attached to their subjects and the interaction test
#'     conditions on the main effects. Requires a complete subject x
#'     electrode design.}
#'   \item{`"labels"`}{The design labels are shuffled between subjects and
#'     the models refitted on the relabelled data; for a main effect the
#'     reduced fit is cached, which makes it roughly twice as fast.}
#' }
#'
#' @section Reproducibility:
#' Under `"smith"` and `"freedman_lane"` the permutation results depend on `seed` only: the
#' permutation matrix (and the residual randomisation for discrete families)
#' is drawn up front and the workers never touch the RNG. Under `"labels"`
#' they are exactly reproducible for a fixed `(seed, n_cores)` pair: the RNG
#' streams are derived from the seed and the per-worker chunk layout via
#' L'Ecuyer-CMRG, independent of scheduling order.
#'
#' @references Smith, S. M., & Nichols, T. E. (2009). Threshold-free cluster
#'   enhancement: addressing problems of smoothing, threshold dependence and
#'   localisation in cluster inference. NeuroImage, 44(1), 83-98.
#'
#'   Rigby, R. A., & Stasinopoulos, D. M. (2005). Generalized additive models
#'   for location, scale and shape. Journal of the Royal Statistical Society:
#'   Series C (Applied Statistics), 54(3), 507-554.
#'
#'   Winkler, A. M., Ridgway, G. R., Webster, M. A., Smith, S. M., & Nichols,
#'   T. E. (2014). Permutation inference for the general linear model.
#'   NeuroImage, 92, 381-397.
#'
#'   Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of
#'   reported significance levels. Journal of Business & Economic Statistics,
#'   1(4), 292-298.
#'
#'   Dunn, P. K., & Smyth, G. K. (1996). Randomized quantile residuals.
#'   Journal of Computational and Graphical Statistics, 5(3), 236-244.
#'
#' @keywords internal
#' @importFrom rlang :=
#' @importFrom stats deviance pchisq as.formula terms setNames residuals sd
#' @importFrom stats rbinom rnorm dist qnorm pnorm dnorm approx spline lm
#' @importFrom stats qqnorm coef fitted spline
#' @importFrom utils read.table head browseURL
#' @importFrom grDevices pdf dev.off
#' @importFrom Rcpp sourceCpp
#' @useDynLib gamlssTFCE, .registration = TRUE
"_PACKAGE"

# Quiet R CMD check NOTEs for non-standard-evaluation column names used with
# dplyr verbs, and the internal accumulators of the ported worm-plot helper.
utils::globalVariables(c("subject", "electrode", "n", "total.points", "coef1"))
