#' Run the full GAMLSS-TFCE correction for one selected effect
#'
#' The main user-facing wrapper of the package. You supply the EEG settings -
#' the long-format data, the electrode `.ced` file (or a pre-built neighbour
#' matrix), the response variable, the model equation (right-hand side), the
#' candidate distribution pool, and the effect to test - and it returns
#' TFCE-corrected p-values together with every statistic used to produce them:
#' the observed likelihood-ratio map, its TFCE enhancement, the permutation
#' null distribution and, optionally, the full permuted TFCE maps.
#'
#' @details
#' The pipeline has four stages, each of which can also be run separately
#' through the exported building blocks:
#' \enumerate{
#'   \item **Electrode topology.** The neighbour matrix and area weights are
#'         built from `electrode_file` (via [parse_electrode_positions()],
#'         [build_nn_matrix()] and [compute_electrode_areas()]) unless
#'         `NNmatrix` and `A` are supplied directly.
#'   \item **Family selection.** Unless `family_per_electrode` is supplied, the
#'         best-fitting GAMLSS family at each electrode is chosen from the
#'         `families` pool by [select_family_per_electrode()], which scores
#'         candidates on generalised AIC plus worm-plot diagnostics.
#'   \item **Observed statistic map.** A likelihood-ratio test of `effect` is
#'         performed at every electrode ([compute_lrt_map_for_effect()] or
#'         [compute_lrt_map_for_interaction()]) and the resulting map is
#'         TFCE-enhanced ([tfce_enhance()]).
#'   \item **Permutation correction.** A subject-level permutation null with
#'         `cfg$n_permutations` draws is built by [tfce_correct_one_effect()]:
#'         each permutation is refitted, enhanced, and reduced to its
#'         scalp-wide maximum TFCE score, yielding the null distribution
#'         against which the corrected p-values are computed. By default the
#'         permutation is the Smith scheme (the tested design columns,
#'         residualised on the nuisance design, are exchanged between
#'         subjects, see [smith_permutation]); `"freedman_lane"` exchanges
#'         null-model residuals and rebuilds the response ([freedman_lane]);
#'         `"labels"` shuffles the design labels.
#' }
#'
#' The three main modelling choices map onto arguments as follows: the
#' *distribution pool* is `families` (a name understood by
#' [distribution_pool()] or a custom character vector), the *model equation* is
#' `formula_rhs` (e.g. `"group + sex + age"` or `"group * sex + age"`), and the
#' *effect to test* is `effect` (with `is_interaction = TRUE` for a two-factor
#' interaction).
#'
#' Reproducibility: under `"smith"` and `"freedman_lane"` the result depends
#' on `cfg$seed` only. Under `"labels"` it is reproducible for a fixed
#' `(cfg$seed, cfg$n_cores)` pair, because the permutation RNG streams are
#' derived from the seed and the per-worker chunk layout.
#'
#' @param data Long-format EEG data with columns `subject`, `electrode`, the
#'   response, and every factor referenced in `formula_rhs`. One row per
#'   `(subject, electrode)` pair; all factors must be subject-constant (checked
#'   by [assert_tfce_inputs()]).
#' @param response Response variable name (character), e.g. `"mean_amp"`.
#' @param formula_rhs Right-hand side of the model formula (character).
#' @param effect The term to test. For a main effect give its name (e.g.
#'   `"group"`); for the interaction give the two factors as `c("group", "sex")`
#'   and set `is_interaction = TRUE`.
#' @param families Distribution pool: a name for [distribution_pool()]
#'   (`"real"`, `"positive"`, `"all"`) or a custom character vector of family
#'   codes. Ignored when `family_per_electrode` is supplied.
#' @param family_per_electrode Optional pre-computed named vector of GAMLSS
#'   families (names = electrode IDs) or a single family string. If `NULL`, the
#'   best family per electrode is selected from `families`. When supplied
#'   directly, family selection (and therefore the `gaics`, `wp_out_percentage`
#'   and `tail_residual` diagnostics in the return value) is skipped.
#' @param electrode_file Path to an EEGLAB `.ced` electrode-position file. Either
#'   this or both `NNmatrix` and `A` must be supplied.
#' @param NNmatrix,A Optional pre-built neighbour matrix and area weights (used
#'   instead of `electrode_file`); see [build_nn_matrix()] and
#'   [compute_electrode_areas()].
#' @param electrodes Optional numeric vector of electrode IDs to analyse.
#'   Defaults to all electrodes in the topology / data.
#' @param is_interaction Set `TRUE` to test the `effect[1] * effect[2]`
#'   interaction.
#' @param permutation_method `"smith"`, `"freedman_lane"` or `"labels"`,
#'   passed to [tfce_correct_one_effect()] (see its "Permutation methods"
#'   section). Defaults to `cfg$permutation_method`, normally `"smith"`.
#' @param permutation_scheme Passed to [tfce_correct_one_effect()]. Defaults to
#'   `"simple"` for main effects and `cfg$interaction_scheme` (normally
#'   `"pair"`) for interactions. Selects the label shuffle under `"labels"`;
#'   under the residual-based methods only `"restricted"` has an effect.
#' @param observed_lrt Optional pre-computed observed LRT map. If `NULL`, it is
#'   computed from the data.
#' @param return_null_tfce Logical (default `FALSE`). If `TRUE`, the result
#'   additionally contains `null_tfce`, the full matrix of permuted TFCE
#'   statistics (one row per permutation, one named column per electrode) whose
#'   row-wise maxima are `null_max_tfce`. The permutations, `null_max_tfce` and
#'   `pvalues` are identical whichever value is used; the flag only keeps the
#'   per-electrode permuted maps instead of discarding them after taking their
#'   maximum.
#' @param cfg A configuration list from [tfce_config()] holding the TFCE and
#'   permutation controls (`n_permutations`, `E`, `H`, `deltah`, `seed`,
#'   `n_cores`, ...).
#' @param verbose Print progress.
#'
#' @return A named list combining the TFCE correction results with the
#'   settings that produced them:
#'   \describe{
#'     \item{observed_lrt}{Named numeric vector (names = electrode IDs) of the
#'       observed likelihood-ratio statistics (`NA` where a fit failed).}
#'     \item{observed_tfce}{Named numeric vector of the TFCE-enhanced observed
#'       statistics.}
#'     \item{pvalues}{Named numeric vector of TFCE- and permutation-corrected
#'       (family-wise error controlled) p-values, computed as
#'       `(#\{null_max_tfce >= observed_tfce\} + 1) / (n_permutations + 1)`.}
#'     \item{null_max_tfce}{Numeric vector of length `cfg$n_permutations`: the
#'       maximum TFCE score across electrodes in each permutation - the null
#'       distribution the corrected `pvalues` are computed against.}
#'     \item{null_tfce}{Only when `return_null_tfce = TRUE`: numeric matrix
#'       (`cfg$n_permutations` rows, one named column per electrode) of the
#'       full permuted TFCE statistics, with
#'       `null_max_tfce == apply(null_tfce, 1, max)`.}
#'     \item{significant}{Named logical vector, `pvalues < 0.05`.}
#'     \item{permutation_method}{`"smith"`, `"freedman_lane"` or `"labels"`:
#'       the scheme that generated the null.}
#'     \item{fit_engine}{Only present when `cfg$fit_engine = "native"` was
#'       used: `"native"` (see [native_engine]).}
#'     \item{family_per_electrode}{The GAMLSS family used at each electrode
#'       (as selected, or as supplied).}
#'     \item{gaics, wp_out_percentage, tail_residual}{Per-electrode
#'       model-selection diagnostics of the *winning* family: generalised AIC,
#'       worm-plot out-of-envelope percentage, and worm-plot tail-residual
#'       fraction. Named numeric vectors aligned with `electrodes`, `NA` where
#'       selection failed; all three are `NULL` when `family_per_electrode`
#'       was supplied directly, because selection never ran.}
#'     \item{electrodes, response, formula_rhs, effect}{Echoed back for
#'       reference.}
#'   }
#'
#' @family pipeline drivers
#' @seealso [run_gamlss_raw_pvalues()] for the matching uncorrected
#'   per-electrode p-values; [run_hierarchical_tfce()] for the full
#'   interaction -> main -> split-effect flow; [tfce_config()] for the control
#'   parameters.
#'
#' @examples
#' \donttest{
#' sim <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 8, seed = 1)
#' res <- run_gamlss_tfce(
#'   data        = sim$data,
#'   response    = "y",
#'   formula_rhs = "group + sex + age",
#'   effect      = "group",
#'   families    = "real",
#'   NNmatrix    = sim$NNmatrix, A = sim$A,
#'   cfg = tfce_config(list(n_permutations = 20, n_cores = 2, verbose = FALSE)))
#' res$pvalues        # corrected p-value per electrode
#' res$null_max_tfce  # permutation null distribution behind those p-values
#' res$gaics          # family-selection diagnostics
#'
#' # Freedman-Lane or the original label shuffle instead of the Smith default:
#' res_lab <- run_gamlss_tfce(
#'   data        = sim$data,
#'   response    = "y",
#'   formula_rhs = "group + sex + age",
#'   effect      = "group",
#'   families    = "real",
#'   NNmatrix    = sim$NNmatrix, A = sim$A,
#'   permutation_method = "labels",
#'   cfg = tfce_config(list(n_permutations = 20, n_cores = 2, verbose = FALSE)))
#'
#' # Keep the full permuted TFCE maps as well (one row per permutation):
#' res2 <- run_gamlss_tfce(
#'   data        = sim$data,
#'   response    = "y",
#'   formula_rhs = "group + sex + age",
#'   effect      = "group",
#'   families    = "real",
#'   NNmatrix    = sim$NNmatrix, A = sim$A,
#'   return_null_tfce = TRUE,
#'   cfg = tfce_config(list(n_permutations = 20, n_cores = 2, verbose = FALSE)))
#' dim(res2$null_tfce)
#' all.equal(apply(res2$null_tfce, 1, max), res2$null_max_tfce)
#' }
#'
#' @export
run_gamlss_tfce <- function(data, response, formula_rhs, effect,
                            families = "real", family_per_electrode = NULL,
                            electrode_file = NULL, NNmatrix = NULL, A = NULL,
                            electrodes = NULL, is_interaction = FALSE,
                            permutation_method = NULL,
                            permutation_scheme = NULL, observed_lrt = NULL,
                            return_null_tfce = FALSE,
                            cfg = tfce_config(), verbose = TRUE) {

  if (is.null(permutation_method)) permutation_method <- cfg$permutation_method
  permutation_method <- match.arg(permutation_method,
                                  c("smith", "freedman_lane", "labels"))
  # One engine for every fit that enters the test (reduced fits, observed
  # map, permutations); see ?native_engine.
  fit_engine <- resolve_fit_engine(
    if (is.null(cfg$fit_engine)) "gamlss" else cfg$fit_engine, formula_rhs)

  # ---- Electrode topology ----
  if (is.null(NNmatrix) || is.null(A)) {
    if (is.null(electrode_file)) {
      stop("Provide either `electrode_file` or both `NNmatrix` and `A`.")
    }
    pos <- parse_electrode_positions(electrode_file)
    if (is.null(electrodes)) electrodes <- pos$Number
    NNmatrix <- build_nn_matrix(pos, radius = cfg$neighbourhood_mm)
    A        <- compute_electrode_areas(pos)
  }
  if (is.null(electrodes)) electrodes <- sort(unique(data$electrode))

  # One worker pool for the whole run (family selection + permutations),
  # instead of one per stage. A plan the user already set is respected.
  restore_plan <- ensure_parallel_plan(cfg$n_cores)
  on.exit(restore_plan(), add = TRUE)

  # ---- Determine effect / factor names ----
  if (is_interaction) {
    if (length(effect) != 2) {
      stop("For an interaction, `effect` must be a length-2 vector, e.g. c('group','sex').")
    }
    factor_to_test <- effect[1]
    factor2_name   <- effect[2]
    scheme <- if (is.null(permutation_scheme)) cfg$interaction_scheme else permutation_scheme
  } else {
    factor_to_test <- effect[1]
    factor2_name   <- NULL
    scheme <- if (is.null(permutation_scheme)) "simple" else permutation_scheme
  }

  # ---- Input checks before any model is fitted ----
  # A constant factor or a missing column fails inside every gamlss() call
  # (and family selection then returns NA families); catch it here instead.
  assert_tfce_inputs(data, electrodes, response, effect,
                     family_per_electrode = NULL, formula_rhs = formula_rhs)

  # ---- Resolve the distribution pool -> per-electrode families ----
  gaics <- wp_out_percentage <- tail_residual <- NULL

  if (is.null(family_per_electrode)) {
    fam_pool <- if (length(families) == 1 &&
                    families %in% c("real", "positive", "all")) {
      distribution_pool(families)
    } else {
      families
    }
    if (verbose) cat("Selecting best GAMLSS family per electrode from pool: ",
                     paste(fam_pool, collapse = ", "), "\n")
    sel <- select_family_per_electrode(
      data, response, formula_rhs, families = fam_pool, verbose = verbose,
      return_metrics = TRUE)
    family_per_electrode <- sel$family_per_electrode
    gaics                <- sel$gaics
    wp_out_percentage    <- sel$wp_out_percentage
    tail_residual        <- sel$tail_residual
  }
  fam <- family_per_electrode
  if (!(is.character(fam) && length(fam) == 1)) {
    fam <- fam[as.character(electrodes)]
  }
  if (!is.null(gaics)) {
    gaics             <- gaics[as.character(electrodes)]
    wp_out_percentage <- wp_out_percentage[as.character(electrodes)]
    tail_residual     <- tail_residual[as.character(electrodes)]
  }

  # ---- Reduced fits (permutation-invariant for main effects) ----
  # Fitted once and shared by the observed LRT map and, under the "labels"
  # method, the permutation null, instead of once by each.
  reduced_stats <- if (!is_interaction) {
    compute_reduced_fit_stats(data, electrodes, response, formula_rhs,
                              factor_to_test, fam, verbose = verbose,
                              fit_engine = fit_engine)
  } else {
    NULL
  }

  # ---- Observed LRT map (computed if not supplied) ----
  if (is.null(observed_lrt)) {
    if (verbose) cat("Computing observed LRT map for effect: ",
                     paste(effect, collapse = " x "), "\n")
    observed_lrt <- if (is_interaction) {
      compute_lrt_map_for_interaction(
        data, electrodes, response, formula_rhs,
        factor_to_test, factor2_name, fam, verbose = verbose,
        fit_engine = fit_engine)
    } else {
      compute_lrt_map_for_effect(
        data, electrodes, response, formula_rhs,
        factor_to_test, fam, verbose = verbose,
        reduced_stats = reduced_stats, fit_engine = fit_engine)
    }
  }

  # ---- TFCE correction ----
  res <- tfce_correct_one_effect(
    observed_lrt         = observed_lrt,
    data                 = data,
    electrodes           = electrodes,
    response_var         = response,
    formula_rhs          = formula_rhs,
    factor_to_test       = factor_to_test,
    family_per_electrode = fam,
    NNmatrix = NNmatrix, A = A,
    is_interaction       = is_interaction,
    factor2_name         = factor2_name,
    permutation_method   = permutation_method,
    permutation_scheme   = scheme,
    smith_weighted       = isTRUE(cfg$smith_weighted),
    n_permutations = cfg$n_permutations, n_cores = cfg$n_cores,
    E = cfg$E, H = cfg$H, deltah = cfg$deltah,
    seed = cfg$seed, verbose = verbose,
    reduced_stats = reduced_stats,
    return_null_tfce = return_null_tfce,
    fit_engine = fit_engine)

  # Recorded only when it is not the default, so default results keep their
  # exact shape.
  if (fit_engine != "gamlss") res$fit_engine <- fit_engine
  res$family_per_electrode <- fam
  res$electrodes           <- electrodes
  res$response             <- response
  res$formula_rhs          <- formula_rhs
  res$effect               <- effect
  res$gaics                <- gaics
  res$wp_out_percentage    <- wp_out_percentage
  res$tail_residual        <- tail_residual
  res
}
