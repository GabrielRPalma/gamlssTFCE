#' Standard error of a numeric vector
#'
#' @param x A numeric vector (no `NA` handling is performed).
#' @return The standard error of the mean, `sd(x) / sqrt(length(x))`.
#' @examples
#' se(c(1, 2, 3, 4, 5))
#' @export
se <- function(x) {
  stats::sd(x) / sqrt(length(x))
}

#' Fit a pool of candidate GAMLSS models
#'
#' Fits every GAMLSS family in `families` to the supplied `mu_formula` and
#' keeps the fits that succeeded. Families that are prone to non-convergence
#' (e.g. `IGAMMA`, `IG`) are guarded with [base::tryCatch()] and silently
#' dropped if they error, warn, or fail to converge, so the returned list may
#' be shorter than the requested pool.
#'
#' @param mu_formula A formula or character string for the mean (mu) model.
#' @param data A data frame with the response and predictors.
#' @param families Character vector of GAMLSS family codes to fit, e.g.
#'   [distribution_pool()] (e.g. the `"real"` pool) or a custom vector such as
#'   `c("NO", "GA")`.
#' @param n_cyc Maximum number of `gamlss` outer cycles.
#'
#' @return A named list of fitted, converged `gamlss` objects with a valid
#'   AIC. Names follow the `"*_model"` convention (e.g. `"no_model"`).
#'   Non-converged / failed families are dropped; the list is empty if nothing
#'   converged.
#'
#' @family model selection
#'
#' @examples
#' \donttest{
#' df <- data.frame(y = abs(rnorm(60)) + 0.1, x = rnorm(60))
#' models <- fit_gamlss_models("y ~ x", df, families = c("GA", "LOGNO"))
#' names(models)
#' }
#'
#' @export
fit_gamlss_models <- function(mu_formula, data,
                              families = distribution_pool("real"),
                              n_cyc = 100) {
  mu_formula <- stats::as.formula(mu_formula)

  fit_one <- function(fam) {
    tryCatch(
      {
        fit <- gamlss::gamlss(
          mu_formula, data = data,
          family = fam, trace = FALSE,
          control = gamlss::gamlss.control(n.cyc = n_cyc, trace = FALSE)
        )
        if (isTRUE(fit$converged)) fit else NULL
      },
      error   = function(e) NULL,
      warning = function(w) NULL
    )
  }

  models <- stats::setNames(lapply(families, fit_one),
                            family_to_model_name(families))

  # Keep only fitted, converged models with a valid AIC.
  models <- models[!vapply(models, is.null, logical(1))]
  models <- models[!vapply(models, function(x) is.null(x$aic) || length(x$aic) == 0,
                           logical(1))]
  models
}

#' Generalised AIC for a list of models
#'
#' Applies [gamlss::GAIC()] to every model in the list. Lower values indicate
#' a better fit; the GAIC is one of the three ingredients of the combined
#' model-selection score in [get_top_3_gamlss()].
#'
#' @param models A named list of fitted `gamlss` models, e.g. from
#'   [fit_gamlss_models()].
#' @return A named list of GAIC values, one per model, same names as `models`.
#' @family model selection
#' @export
get_gaic <- function(models) {
  lapply(models, gamlss::GAIC)
}

#' Worm-plot out-of-envelope percentage for a single model
#'
#' Computes the fraction of (quantile) residuals falling outside the simulated
#' 95\% worm-plot envelope, plus the fraction attributable to the two tails.
#' Both are goodness-of-fit diagnostics: for a well-specified model roughly
#' 5\% of residuals fall outside the envelope, and systematic tail departures
#' signal a mis-specified response distribution. Infinite residuals (which
#' arise for badly mis-specified models) are counted as outside. The
#' computation is device-free (nothing is drawn).
#'
#' @param model A fitted `gamlss` model.
#' @return A list with `percentage` (fraction of residuals outside the
#'   envelope, in \eqn{[0, 1]}) and `tail_residuals` (summed absolute
#'   worm-plot deviations in the two tails, divided by the number of
#'   residuals).
#' @family model selection
#' @export
get_wp_outenvelope_percentage <- function(model) {
  qres <- stats::residuals(model, what = "z-scores")
  updated_resid <- qres[is.finite(qres)]
  infinity_points <- sum(is.infinite(qres))
  if (length(updated_resid) == 0) {
    percentage <- 1
    tail_residuals <- 1
  } else {
    wp_metrics <- wp_envelope_stats(updated_resid)
    percentage <- (wp_metrics$n_outside + infinity_points) / length(qres)
    tail_residuals <- (wp_metrics$left_tail_residual +
                         wp_metrics$right_tail_residual) / length(qres)
  }
  list(percentage = percentage, tail_residuals = tail_residuals)
}

#' Worm-plot performance for a list of models
#'
#' Applies [get_wp_outenvelope_percentage()] to every model in the list.
#'
#' @param models A named list of fitted `gamlss` models, e.g. from
#'   [fit_gamlss_models()].
#' @return A named list of [get_wp_outenvelope_percentage()] results (each a
#'   list with `percentage` and `tail_residuals`), same names as `models`.
#' @family model selection
#' @export
get_wp_performance <- function(models) {
  lapply(models, get_wp_outenvelope_percentage)
}

#' Select the top three GAMLSS models by combined GAIC + worm-plot score
#'
#' Ranks candidate models by a combined goodness-of-fit score and returns the
#' best three. Each of the three criteria - GAIC, worm-plot out-of-envelope
#' percentage, and worm-plot tail residual - is min-max normalised to
#' \eqn{[0, 1]} across the candidates and the three are summed, so the
#' combined score weights them equally and lower is better.
#'
#' @param models Named list of fitted models (only the names are used for
#'   labelling).
#' @param gaics List of GAIC values (from [get_gaic()]).
#' @param wp_out_percentage List of out-of-envelope percentages (from
#'   [get_wp_performance()]).
#' @param tail_residual List of tail-residual fractions (from
#'   [get_wp_performance()]).
#'
#' @return A list of five parallel vectors - `model_name`, `combined_score`,
#'   `gaic`, `wp_out` and `tail_residual` - ordered best-first and truncated
#'   to (at most) the top three models.
#' @family model selection
#' @export
get_top_3_gamlss <- function(models, gaics, wp_out_percentage, tail_residual) {
  model_names <- names(models)

  model_comparison <- data.frame(
    model_name    = model_names,
    gaic          = unlist(gaics),
    wp_out        = unlist(wp_out_percentage),
    tail_residual = unlist(tail_residual),
    stringsAsFactors = FALSE
  )

  norm01 <- function(v) {
    rng <- max(v) - min(v)
    if (rng == 0) rep(0, length(v)) else (v - min(v)) / rng
  }

  model_comparison$gaic_norm          <- norm01(model_comparison$gaic)
  model_comparison$wp_out_norm        <- norm01(model_comparison$wp_out)
  model_comparison$tail_residual_norm <- norm01(model_comparison$tail_residual)
  model_comparison$combined_score <- with(model_comparison,
                                          gaic_norm + wp_out_norm + tail_residual_norm)
  model_comparison <- model_comparison[order(model_comparison$combined_score), ]

  filtered <- model_comparison[seq_len(min(3, nrow(model_comparison))), ]
  list(
    model_name     = filtered$model_name,
    combined_score = filtered$combined_score,
    gaic           = filtered$gaic,
    wp_out         = filtered$wp_out,
    tail_residual  = filtered$tail_residual
  )
}

#' Fit a distribution pool and return the best-fitting families
#'
#' Wrapper that fits every family in the pool to `mu_formula`
#' ([fit_gamlss_models()]), scores the converged fits by GAIC + worm-plot
#' performance ([get_gaic()], [get_wp_performance()]), and returns the top
#' three ([get_top_3_gamlss()]). This is the single-dataset selection step
#' that [select_family_per_electrode()] repeats at every electrode.
#'
#' @param mu_formula Formula or character string for the mean model.
#' @param data A data frame.
#' @param families Character vector of GAMLSS family codes (the distribution
#'   pool). Defaults to the real-valued pool.
#'
#' @return The list returned by [get_top_3_gamlss()]: the (up to) three best
#'   models' names and scores, ordered best-first. Errors if no candidate
#'   family converged.
#'
#' @family model selection
#'
#' @examples
#' \donttest{
#' df <- data.frame(y = rnorm(80), x = rnorm(80))
#' best <- select_best_gamlss("y ~ x", df, families = distribution_pool("real"))
#' best$model_name
#' }
#'
#' @export
select_best_gamlss <- function(mu_formula, data,
                               families = distribution_pool("real")) {
  models <- fit_gamlss_models(mu_formula = mu_formula, data = data,
                              families = families)
  if (length(models) == 0) {
    stop("No candidate model converged for the supplied formula / data / pool.")
  }
  gaics <- get_gaic(models)
  performance <- get_wp_performance(models)
  wp_out_percentage <- lapply(performance, function(m) m[["percentage"]])
  tail_residual     <- lapply(performance, function(m) m[["tail_residuals"]])
  get_top_3_gamlss(models, gaics, wp_out_percentage, tail_residual)
}

#' Select the best GAMLSS family per electrode
#'
#' Runs [select_best_gamlss()] for every unique electrode and returns a named
#' character vector giving the winning GAMLSS family code for each electrode.
#' This vector is exactly the `family_per_electrode` argument consumed by the
#' TFCE routines.
#'
#' @details
#' Electrodes are processed in parallel when a non-sequential \pkg{future}
#' plan is active (as set up by [run_gamlss_tfce()] / [run_hierarchical_tfce()]
#' or by the user); each electrode's selection is an independent deterministic
#' computation, so the result is identical to the sequential one.
#'
#' @param data Long-format data with an `electrode` column.
#' @param response Response variable name (character).
#' @param formula_rhs Right-hand side of the model formula (character), e.g.
#'   `"group + sex + age"`.
#' @param families Character vector of candidate GAMLSS families (the pool),
#'   e.g. from [distribution_pool()].
#' @param verbose Print per-electrode progress (sequential runs only).
#' @param return_metrics Logical (default `FALSE`, preserving the original
#'   plain-vector contract). If `TRUE`, also return the GAIC, worm-plot
#'   out-of-envelope percentage and tail-residual fraction of the *winning*
#'   model at each electrode. These come for free from the fits already made
#'   to select the family, so no model is refit.
#'
#' @return If `return_metrics = FALSE` (default), a named character vector of
#'   family codes, names = electrode IDs. If `return_metrics = TRUE`, a named
#'   list `list(family_per_electrode, gaics, wp_out_percentage, tail_residual)`,
#'   each element a vector of the same length and names (electrode IDs) as
#'   `family_per_electrode`. Electrodes for which selection failed get `NA` in
#'   all four vectors.
#'
#' @family model selection
#'
#' @examples
#' \donttest{
#' sim <- simulate_scalp_dataset(n_subjects = 15, n_electrodes = 3, seed = 1)
#' select_family_per_electrode(sim$data, "y", "group + sex + age",
#'                             families = c("NO", "GA"), verbose = FALSE)
#' }
#'
#' @export
select_family_per_electrode <- function(data, response, formula_rhs,
                                         families = distribution_pool("real"),
                                         verbose = TRUE,
                                         return_metrics = FALSE) {
  mu_formula <- paste(response, "~", formula_rhs)
  electrodes <- sort(unique(data$electrode))

  one_elec <- function(elec) {
    sub <- data[data$electrode == elec, , drop = FALSE]
    best <- tryCatch(
      select_best_gamlss(mu_formula, sub, families = families),
      error = function(e) NULL
    )
    if (is.null(best)) {
      list(fam = NA_character_, gaic = NA_real_,
           wp = NA_real_, tail = NA_real_)
    } else {
      list(fam  = model_name_to_family(best$model_name[1]),
           gaic = best$gaic[1],
           wp   = best$wp_out[1],
           tail = best$tail_residual[1])
    }
  }

  # Each electrode's selection is independent and deterministic (no RNG), so
  # parallel and sequential runs give identical results.
  res_list <- if (inherits(future::plan(), "sequential")) {
    lapply(electrodes, function(elec) {
      if (verbose) cat("Selecting family for electrode:", elec, "\n")
      one_elec(elec)
    })
  } else {
    furrr::future_map(electrodes, one_elec,
                      .options = furrr::furrr_options(seed = NULL))
  }

  fams          <- vapply(res_list, function(r) r$fam,  NA_character_)
  gaics         <- vapply(res_list, function(r) r$gaic, NA_real_)
  wp_out        <- vapply(res_list, function(r) r$wp,   NA_real_)
  tail_residual <- vapply(res_list, function(r) r$tail, NA_real_)

  elec_names           <- as.character(electrodes)
  names(fams)          <- elec_names
  names(gaics)         <- elec_names
  names(wp_out)        <- elec_names
  names(tail_residual) <- elec_names

  if (!return_metrics) return(fams)

  list(
    family_per_electrode = fams,
    gaics                = gaics,
    wp_out_percentage    = wp_out,
    tail_residual        = tail_residual
  )
}
