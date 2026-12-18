#' Resolve the GAMLSS family for a single electrode
#'
#' Looks up which GAMLSS family to use at one electrode. A single (unnamed)
#' family string applies to every electrode; a named vector is indexed by the
#' electrode ID.
#'
#' @param electrode_id Numeric or character electrode ID.
#' @param family_per_electrode Either a single family string (used for all
#'   electrodes) or a vector of family codes named by electrode ID.
#' @return The family code (character) for that electrode; `NA` if a named
#'   vector has no entry for it.
#'
#' @examples
#' get_family_for_electrode(3, "NO")
#' get_family_for_electrode(3, c("1" = "NO", "2" = "GA", "3" = "TF"))
#'
#' @export
get_family_for_electrode <- function(electrode_id, family_per_electrode) {
  if (is.character(family_per_electrode) && length(family_per_electrode) == 1) {
    return(family_per_electrode)
  }
  as.character(family_per_electrode[as.character(electrode_id)])
}

#' Pre-compute the permutation-invariant reduced fits for a main effect
#'
#' Fits, once per electrode, the reduced model that [compare_gamlss_main_effect()]
#' would fit - the full model with every term mentioning `factor_to_test` dropped
#' - and returns just the three scalars the likelihood-ratio test needs.
#'
#' The point is the permutation loop. A main-effect permutation shuffles only
#' `factor_to_test`, leaving the response, every other predictor and the row order
#' untouched, so the reduced model does not reference a single column that the
#' permutation changed: its fit is identical in every permutation, and identical
#' to the fit on the unpermuted data. Computing it once here and passing the
#' result to [compute_lrt_map_for_effect()] halves the number of GAMLSS fits in
#' the permutation loop.
#'
#' This does **not** hold for interaction tests, where the no-interaction model
#' contains the permuted factors and must be refitted - see
#' [tfce_correct_one_effect()].
#'
#' @inheritParams compute_lrt_map_for_effect
#'
#' @return A named list (names = electrode IDs) whose elements are lists with
#'   `deviance`, `df_fit`, `converged` and `error` (the error message if the fit
#'   threw, otherwise `NULL`). Returns `NULL` if `factor_to_test` survives into
#'   the reduced formula, so that callers fall back to refitting.
#'
#' @family likelihood-ratio tests
#'
#' @export
compute_reduced_fit_stats <- function(data, electrodes, response_var,
                                      formula_rhs, factor_to_test,
                                      family_per_electrode, verbose = FALSE,
                                      fit_engine = "gamlss") {
  formula_full    <- stats::as.formula(paste0(response_var, " ~ ", formula_rhs))
  formula_reduced <- reduced_formula_dropping(formula_full, factor_to_test)

  # Defensive: the whole optimization rests on the permuted factor being absent
  # from the reduced model. `reduced_formula_dropping()` guarantees that today,
  # so this should be unreachable - it is here so that a future change to the
  # term-dropping rule degrades to refitting rather than to silently wrong LRTs.
  red_labels <- attr(stats::terms(formula_reduced), "term.labels")
  pattern    <- paste0("(^|:)\\Q", factor_to_test, "\\E($|:)")
  if (any(grepl(pattern, red_labels))) return(NULL)

  stats_list <- lapply(electrodes, function(elec) {
    filtered <- dplyr::filter(data, electrode == elec)
    family   <- get_family_for_electrode(elec, family_per_electrode)

    tryCatch({
      if (use_native(fit_engine, family)) {
        nf <- native_fit(formula_reduced, family, filtered)
        return(list(deviance = nf$deviance, df_fit = nf$df_fit,
                    converged = isTRUE(nf$converged), error = NULL))
      }
      fit <- gamlss::gamlss(formula_reduced, family = family,
                            data = filtered, trace = FALSE)
      list(deviance  = stats::deviance(fit),
           df_fit    = fit$df.fit,
           converged = isTRUE(fit$converged),
           error     = NULL)
    }, error = function(e) {
      list(deviance  = NA_real_,
           df_fit    = NA_real_,
           converged = FALSE,
           error     = conditionMessage(e))
    })
  })

  names(stats_list) <- as.character(electrodes)

  if (verbose) {
    n_bad <- sum(!vapply(stats_list, function(s) isTRUE(s$converged), logical(1)))
    cat(sprintf("    Pre-computed %d reduced fits (%d unusable).\n",
                length(stats_list), n_bad))
  }
  stats_list
}

#' Per-electrode LRT map for a main effect
#'
#' Computes the likelihood-ratio statistic for a single main effect at every
#' requested electrode. `NA` is returned for any electrode whose full or reduced
#' fit fails or fails to converge; the failing electrode IDs are recorded as
#' attributes on the returned vector.
#'
#' @param data Long-format data frame with an `electrode` column.
#' @param electrodes Numeric vector of electrode IDs.
#' @param response_var Response column name.
#' @param formula_rhs RHS string, e.g. `"group + sex + age"` or `"group * sex + age"`.
#' @param factor_to_test Factor dropped for the reduced model.
#' @param family_per_electrode Single string or named vector of GAMLSS families.
#' @param verbose Print per-electrode progress.
#' @param reduced_stats Optional output of [compute_reduced_fit_stats()]. When
#'   supplied, the reduced model is not refitted at any electrode - see that
#'   function for when this is valid.
#' @param elec_frames Optional named list of data frames already split by
#'   electrode (names = electrode IDs), used instead of filtering `data`. Lets a
#'   permutation loop split the data once rather than once per electrode per
#'   permutation. When supplied, `data` is ignored.
#' @param fit_engine `"gamlss"` (default) or `"native"`; see [native_engine].
#'   Electrodes whose family the native engine does not support are fitted
#'   with `gamlss()`. `reduced_stats`, when supplied, must have been computed
#'   with the same engine.
#'
#' @return A named numeric vector of LRT statistics (names = electrode IDs),
#'   `NA` at electrodes whose fits failed or did not converge, with attributes
#'   `failed_electrodes` (IDs whose fit threw an error) and
#'   `nonconv_electrodes` (IDs whose fit did not converge).
#'
#' @family likelihood-ratio tests
#'
#' @examples
#' \donttest{
#' sim <- simulate_scalp_dataset(n_subjects = 15, n_electrodes = 4, seed = 1)
#' compute_lrt_map_for_effect(sim$data, sim$electrodes, "y",
#'                            "group + sex + age", "group", "NO")
#' }
#'
#' @export
compute_lrt_map_for_effect <- function(data, electrodes, response_var,
                                       formula_rhs, factor_to_test,
                                       family_per_electrode, verbose = FALSE,
                                       reduced_stats = NULL,
                                       elec_frames = NULL,
                                       fit_engine = "gamlss") {
  # Parsed once here rather than once per electrode (per permutation);
  # every model variable lives in `data`, so the formula environment is inert.
  formula_obj <- stats::as.formula(paste0(response_var, " ~ ", formula_rhs))
  failed  <- integer(0)
  nonconv <- integer(0)

  lrt_map <- vapply(electrodes, function(elec) {
    if (verbose) cat("  Electrode:", elec, "\n")
    key      <- as.character(elec)
    filtered <- if (is.null(elec_frames)) {
      dplyr::filter(data, electrode == elec)
    } else {
      elec_frames[[key]]
    }
    family   <- get_family_for_electrode(elec, family_per_electrode)

    tryCatch({
      res <- compare_gamlss_main_effect(
        family = family, formula = formula_obj,
        factor_to_test = factor_to_test, data = filtered, verbose = FALSE,
        reduced_stats = if (is.null(reduced_stats)) NULL else reduced_stats[[key]],
        fit_engine = fit_engine)
      if (!isTRUE(res$model_full_converged) || !isTRUE(res$model_reduced_converged)) {
        nonconv <<- c(nonconv, elec)
        NA_real_
      } else {
        res$LRT
      }
    }, error = function(e) {
      failed <<- c(failed, elec)
      NA_real_
    })
  }, FUN.VALUE = numeric(1))

  names(lrt_map) <- as.character(electrodes)
  attr(lrt_map, "failed_electrodes")  <- failed
  attr(lrt_map, "nonconv_electrodes") <- nonconv
  lrt_map
}

#' Per-electrode LRT map for a two-factor interaction
#'
#' Computes the interaction likelihood-ratio statistic at every requested
#' electrode. On fit failure or non-convergence the electrode contributes an LRT
#' of 0 (no evidence for the interaction) so TFCE does not promote it.
#'
#' Note there is deliberately no `reduced_stats` argument here. The reduced model
#' for an interaction test is the no-interaction model `y ~ rhs`, which contains
#' both factors; every interaction permutation scheme in this package changes at
#' least one of them, so that fit is not permutation-invariant and must be
#' recomputed each time.
#'
#' @inheritParams compute_lrt_map_for_effect
#' @param factor1_name,factor2_name The two interacting factors.
#' @param require_convergence If `TRUE`, set LRT to 0 when either model fails to converge.
#'
#' @return A named numeric vector of LRT statistics (names = electrode IDs;
#'   0 rather than `NA` at failed/non-converged electrodes), with
#'   `failed_electrodes` and `nonconv_electrodes` attributes as in
#'   [compute_lrt_map_for_effect()].
#'
#' @family likelihood-ratio tests
#'
#' @export
compute_lrt_map_for_interaction <- function(data, electrodes, response_var,
                                            formula_rhs, factor1_name,
                                            factor2_name, family_per_electrode,
                                            require_convergence = TRUE,
                                            verbose = FALSE,
                                            elec_frames = NULL,
                                            fit_engine = "gamlss") {
  # Build the two formulas once, with the same string surgery that
  # test_gamlss_interaction() performs, so the fitted models are identical.
  formula_str   <- paste0(response_var, " ~ ", formula_rhs)
  formula_parts <- strsplit(formula_str, "~")[[1]]
  int_formula   <- stats::as.formula(paste(
    trimws(formula_parts[1]), "~", trimws(formula_parts[2]), "+",
    paste0(factor1_name, "*", factor2_name)))
  no_int_formula <- stats::as.formula(formula_str)

  failed  <- integer(0)
  nonconv <- integer(0)

  lrt_map <- vapply(electrodes, function(elec) {
    if (verbose) cat("  Electrode:", elec, "\n")
    filtered <- if (is.null(elec_frames)) {
      dplyr::filter(data, electrode == elec)
    } else {
      elec_frames[[as.character(elec)]]
    }
    family   <- get_family_for_electrode(elec, family_per_electrode)

    tryCatch({
      st <- interaction_lrt_stats(family, int_formula, no_int_formula, filtered,
                                  fit_engine = fit_engine)
      # A native fit that did not converge has no LRT at all (NA), whatever
      # `require_convergence` says.
      if ((require_convergence || is.na(st$LRT)) &&
          (!st$conv_with || !st$conv_no)) {
        nonconv <<- c(nonconv, elec)
        0
      } else {
        max(0, st$LRT)
      }
    }, error = function(e) {
      failed <<- c(failed, elec)
      0
    })
  }, FUN.VALUE = numeric(1))

  names(lrt_map) <- as.character(electrodes)
  attr(lrt_map, "failed_electrodes")  <- failed
  attr(lrt_map, "nonconv_electrodes") <- nonconv
  lrt_map
}
