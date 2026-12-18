#' Raw (uncorrected) per-electrode GAMLSS likelihood-ratio p-values
#'
#' Many scientific write-ups want to report both the raw per-electrode
#' likelihood-ratio p-value *and* the spatially-corrected one, rather than the
#' corrected p-value alone. [run_gamlss_tfce()] answers "does a
#' spatially-extended effect survive Threshold-Free Cluster Enhancement and
#' permutation-based multiple-comparison correction across electrodes?". This
#' function answers the narrower question "what did the likelihood-ratio test
#' say at this electrode, before any spatial or multiple-comparison
#' correction?" It performs the same per-electrode GAMLSS family selection and
#' likelihood-ratio testing that [run_gamlss_tfce()] uses internally, but
#' returns the raw p-value directly and does **not** run TFCE or a permutation
#' null - so it needs no electrode topology (`electrode_file`/`NNmatrix`/`A`)
#' and no permutation controls.
#'
#' @section Raw vs TFCE-corrected p-values:
#' `raw_pvalues` (and the convenience flag `raw_significant`) are **not**
#' corrected for multiple comparisons across electrodes. Thresholding
#' `raw_pvalues` electrode-by-electrode to declare significance inflates the
#' family-wise false-positive rate; use [run_gamlss_tfce()]'s `pvalues` /
#' `significant` for that decision. The intended use of this function is
#' side-by-side scientific reporting of both numbers, not as a substitute for
#' the corrected test.
#'
#' @section Sharing family selection with `run_gamlss_tfce()`:
#' To keep the raw and corrected results directly comparable, run
#' [run_gamlss_tfce()] first and pass its `family_per_electrode` back into
#' this function's `family_per_electrode` argument, so both use the exact same
#' winning family at every electrode instead of selecting twice:
#' \preformatted{
#' tfce_res <- run_gamlss_tfce(..., families = "real", NNmatrix = nn, A = a)
#' raw_res  <- run_gamlss_raw_pvalues(
#'   ..., family_per_electrode = tfce_res$family_per_electrode)
#' tfce_res$pvalues     # TFCE + permutation FWER-corrected
#' raw_res$raw_pvalues  # uncorrected per-electrode LRT p-value
#' }
#'
#' @section Parallel electrode loop:
#' Each electrode's likelihood-ratio test is an independent, deterministic
#' computation (no permutation, no randomness), so - exactly as in
#' [select_family_per_electrode()] - electrodes are processed in parallel when
#' a non-sequential \pkg{future} plan is active, and the result is identical to
#' the sequential one.
#'
#' @param data Long-format EEG data with columns `subject`, `electrode`, the
#'   response, and every factor referenced in `formula_rhs`.
#' @param response Response variable name (character), e.g. `"mean_amp"`.
#' @param formula_rhs Right-hand side of the model formula (character).
#' @param effect The term to test. For a main effect give its name (e.g.
#'   `"group"`); for the interaction give the two factors as `c("group", "sex")`
#'   and set `is_interaction = TRUE`.
#' @param families Distribution pool: a name for [distribution_pool()]
#'   (`"real"`, `"positive"`, `"all"`) or a custom character vector of family
#'   codes. Ignored when `family_per_electrode` is supplied.
#' @param family_per_electrode Optional pre-computed named vector of GAMLSS
#'   families (names = electrode IDs) or a single family string - typically the
#'   `family_per_electrode` already returned by a [run_gamlss_tfce()] call, so
#'   both share an identical family selection. If `NULL`, the best family per
#'   electrode is selected from `families`. When supplied directly, family
#'   selection (and therefore the `gaics`, `wp_out_percentage` and
#'   `tail_residual` diagnostics in the return value) is skipped.
#' @param electrodes Optional numeric vector of electrode IDs to analyse.
#'   Defaults to all electrodes in the data.
#' @param is_interaction Set `TRUE` to test the `effect[1] * effect[2]`
#'   interaction.
#' @param alpha Significance level used only for the convenience
#'   `raw_significant` flag (`raw_pvalues < alpha`); does not affect
#'   `raw_pvalues` itself.
#' @param verbose Print progress.
#'
#' @return A list with:
#'   \describe{
#'     \item{raw_pvalues}{Named numeric vector (names = electrode IDs), the
#'       uncorrected likelihood-ratio p-value at each electrode. `NA` where the
#'       required GAMLSS fit(s) failed to converge or threw an error - see
#'       `converged`.}
#'     \item{raw_significant}{Named logical vector, `raw_pvalues < alpha`;
#'       `NA` where `raw_pvalues` is `NA`. Not multiple-comparison corrected -
#'       see the "Raw vs TFCE-corrected p-values" section.}
#'     \item{LRT}{Named numeric vector, the likelihood-ratio chi-square
#'       statistic at each electrode. `NA` on failure/non-convergence.}
#'     \item{df}{Named numeric vector, the degrees of freedom of the
#'       likelihood-ratio test at each electrode. `NA` on failure/non-convergence.}
#'     \item{converged}{Named logical vector, `TRUE` iff every sub-model needed
#'       for that electrode's test converged.}
#'     \item{model_full_converged, model_reduced_converged}{Named logical
#'       vectors (main-effect calls only), convergence of the full and reduced
#'       models.}
#'     \item{model_with_interaction_converged, model_no_interaction_converged}{
#'       Named logical vectors (interaction calls only), convergence of the
#'       with- and without-interaction models.}
#'     \item{family_per_electrode}{The GAMLSS family used at each electrode
#'       (as supplied, or as selected).}
#'     \item{gaics, wp_out_percentage, tail_residual}{Named numeric vectors,
#'       the GAIC / worm-plot out-of-envelope percentage / tail-residual
#'       fraction of the winning model at each electrode (see
#'       [select_family_per_electrode()]). `NULL` when `family_per_electrode`
#'       was supplied directly, since selection - and therefore these
#'       diagnostics - never ran.}
#'     \item{electrodes, response, formula_rhs, effect, is_interaction, alpha}{
#'       Echoed back for reference.}
#'   }
#'
#' @seealso [run_gamlss_tfce()] for the TFCE- and permutation-corrected
#'   p-values; [select_family_per_electrode()] for the family-selection
#'   diagnostics on their own; [compare_gamlss_main_effect()] and
#'   [test_gamlss_interaction()] for the single-electrode tests this function
#'   loops over.
#'
#' @family pipeline drivers
#'
#' @examples
#' \donttest{
#' sim <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 8, seed = 1)
#'
#' # Raw p-values on their own.
#' raw_res <- run_gamlss_raw_pvalues(
#'   data        = sim$data,
#'   response    = "y",
#'   formula_rhs = "group + sex + age",
#'   effect      = "group",
#'   families    = "real")
#' raw_res$raw_pvalues
#'
#' # Recommended: share family selection with run_gamlss_tfce() so the raw
#' # and corrected results are directly comparable.
#' tfce_res <- run_gamlss_tfce(
#'   data        = sim$data,
#'   response    = "y",
#'   formula_rhs = "group + sex + age",
#'   effect      = "group",
#'   families    = "real",
#'   NNmatrix    = sim$NNmatrix, A = sim$A,
#'   cfg = tfce_config(list(n_permutations = 20, n_cores = 2, verbose = FALSE)))
#' raw_res2 <- run_gamlss_raw_pvalues(
#'   data        = sim$data,
#'   response    = "y",
#'   formula_rhs = "group + sex + age",
#'   effect      = "group",
#'   family_per_electrode = tfce_res$family_per_electrode)
#'
#' tfce_res$pvalues     # TFCE + permutation FWER-corrected
#' raw_res2$raw_pvalues # uncorrected per-electrode LRT p-value
#' }
#'
#' @export
run_gamlss_raw_pvalues <- function(data, response, formula_rhs, effect,
                                   families = "real", family_per_electrode = NULL,
                                   electrodes = NULL, is_interaction = FALSE,
                                   alpha = 0.05, verbose = TRUE) {

  if (is.null(electrodes)) electrodes <- sort(unique(data$electrode))

  # ---- Determine effect / factor names ----
  if (is_interaction) {
    if (length(effect) != 2) {
      stop("For an interaction, `effect` must be a length-2 vector, e.g. c('group','sex').")
    }
    factor_to_test <- effect[1]
    factor2_name   <- effect[2]
  } else {
    factor_to_test <- effect[1]
    factor2_name   <- NULL
  }

  # ---- Input checks before any model is fitted ----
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

  formula_obj <- stats::as.formula(paste0(response, " ~ ", formula_rhs))

  # ---- Per-electrode raw LRT + p-value ----
  if (is_interaction) {
    reduced_stats <- NULL
    one_elec <- function(elec) {
      filtered <- dplyr::filter(data, electrode == elec)
      family   <- get_family_for_electrode(elec, fam)
      tryCatch({
        res <- test_gamlss_interaction(
          family = family, formula = formula_obj,
          factor1_name = factor_to_test, factor2_name = factor2_name,
          data = filtered, verbose = FALSE)
        conv_with <- isTRUE(res$model_with_interaction$converged)
        conv_no   <- isTRUE(res$model_no_interaction$converged)
        conv      <- conv_with && conv_no
        list(p_value = if (conv) res$p_value else NA_real_,
             LRT     = if (conv) res$LRT     else NA_real_,
             df      = if (conv) res$df      else NA_real_,
             converged = conv,
             flag1 = conv_with, flag2 = conv_no)
      }, error = function(e) {
        list(p_value = NA_real_, LRT = NA_real_, df = NA_real_,
             converged = FALSE, flag1 = NA, flag2 = NA)
      })
    }
    flag1_name <- "model_with_interaction_converged"
    flag2_name <- "model_no_interaction_converged"
  } else {
    reduced_stats <- compute_reduced_fit_stats(
      data, electrodes, response, formula_rhs, factor_to_test, fam,
      verbose = verbose)
    one_elec <- function(elec) {
      key      <- as.character(elec)
      filtered <- dplyr::filter(data, electrode == elec)
      family   <- get_family_for_electrode(elec, fam)
      tryCatch({
        res <- compare_gamlss_main_effect(
          family = family, formula = formula_obj,
          factor_to_test = factor_to_test, data = filtered,
          alpha = alpha, verbose = FALSE,
          reduced_stats = reduced_stats[[key]])
        conv <- isTRUE(res$model_full_converged) &&
          isTRUE(res$model_reduced_converged)
        list(p_value = if (conv) res$p_value else NA_real_,
             LRT     = if (conv) res$LRT     else NA_real_,
             df      = if (conv) res$df      else NA_real_,
             converged = conv,
             flag1 = isTRUE(res$model_full_converged),
             flag2 = isTRUE(res$model_reduced_converged))
      }, error = function(e) {
        list(p_value = NA_real_, LRT = NA_real_, df = NA_real_,
             converged = FALSE, flag1 = NA, flag2 = NA)
      })
    }
    flag1_name <- "model_full_converged"
    flag2_name <- "model_reduced_converged"
  }

  # Each electrode's test is independent and deterministic (no RNG), so
  # parallel and sequential runs give identical results.
  res_list <- if (inherits(future::plan(), "sequential")) {
    lapply(electrodes, function(elec) {
      if (verbose) cat("  Electrode:", elec, "\n")
      one_elec(elec)
    })
  } else {
    furrr::future_map(electrodes, one_elec,
                      .options = furrr::furrr_options(seed = NULL))
  }

  elec_names <- as.character(electrodes)
  raw_pvalues <- vapply(res_list, `[[`, numeric(1), "p_value")
  LRT         <- vapply(res_list, `[[`, numeric(1), "LRT")
  df          <- vapply(res_list, `[[`, numeric(1), "df")
  converged   <- vapply(res_list, `[[`, logical(1), "converged")
  flag1       <- vapply(res_list, `[[`, logical(1), "flag1")
  flag2       <- vapply(res_list, `[[`, logical(1), "flag2")

  names(raw_pvalues) <- names(LRT) <- names(df) <- names(converged) <-
    names(flag1) <- names(flag2) <- elec_names

  raw_significant <- ifelse(converged, raw_pvalues < alpha, NA)
  names(raw_significant) <- elec_names

  out <- list(
    raw_pvalues     = raw_pvalues,
    raw_significant = raw_significant,
    LRT             = LRT,
    df              = df,
    converged       = converged)
  out[[flag1_name]] <- flag1
  out[[flag2_name]] <- flag2

  out$family_per_electrode <- fam
  out$gaics                <- gaics
  out$wp_out_percentage    <- wp_out_percentage
  out$tail_residual        <- tail_residual
  out$electrodes           <- electrodes
  out$response             <- response
  out$formula_rhs          <- formula_rhs
  out$effect               <- effect
  out$is_interaction       <- is_interaction
  out$alpha                <- alpha
  out
}
