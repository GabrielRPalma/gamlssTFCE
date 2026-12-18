#' Likelihood-ratio arithmetic from summary statistics (internal)
#'
#' The numeric core of [my_LR_test()], expressed in terms of the four scalars the
#' test actually needs. Splitting it out lets the permutation loop reuse a
#' reduced-model fit that it computed once, instead of refitting the model just
#' to read its deviance and `df.fit` back out again.
#'
#' @param D0,df0 Global deviance and fitted df of the null (reduced) model.
#' @param D1,df1 Global deviance and fitted df of the alternative (full) model.
#'
#' @return A list with `chi`, `df` and `p.val`.
#'
#' @keywords internal
#' @noRd
lr_test_from_stats <- function(D0, df0, D1, df1) {
  if (round(D1, 4) > round(D0, 4))
    stop("The null model has smaller deviance than the alternative \n",
         "The models should be nested")
  chi <- D0 - D1
  df  <- df1 - df0
  if (df < 0)
    stop("The difference in df's is negative. \n", "Are the models nested? \n")
  list(chi = chi, df = df, p.val = 1 - stats::pchisq(chi, df))
}

#' Drop every term mentioning a factor from a formula (internal)
#'
#' Builds the reduced-model formula used by the main-effect LRT: the full model
#' minus every term that mentions `factor_to_test`, whether as a main effect or
#' inside an interaction. Shared by [compare_gamlss_main_effect()] and
#' [compute_reduced_fit_stats()] so the two can never disagree about what the
#' reduced model is.
#'
#' @param formula A `formula` object.
#' @param factor_to_test Character name of the predictor to drop.
#'
#' @return A `formula`. The RHS is `1` if nothing survives.
#'
#' @keywords internal
#' @noRd
reduced_formula_dropping <- function(formula, factor_to_test) {
  tt      <- stats::terms(formula)
  tlabels <- attr(tt, "term.labels")
  pattern <- paste0("(^|:)\\Q", factor_to_test, "\\E($|:)")
  keep    <- tlabels[!grepl(pattern, tlabels)]

  resp    <- as.character(formula)[2]
  rhs_red <- if (length(keep) > 0) paste(keep, collapse = " + ") else "1"
  stats::as.formula(paste(resp, "~", rhs_red))
}

#' Likelihood-ratio test for two nested GAMLSS models
#'
#' Computes the likelihood-ratio statistic, degrees of freedom and p-value for
#' a pair of nested `gamlss` models: `chi` is the difference in global
#' deviances, `df` the difference in fitted degrees of freedom, and `p.val`
#' the upper-tail \eqn{\chi^2} probability. This mirrors `gamlss::LR.test()`
#' but returns a plain list and performs no automatic printing when
#' `print = FALSE`. Whether the models are actually nested is not verified
#' beyond checking that the deviance and df differences have the right signs.
#'
#' @param null The (nested) null-hypothesis `gamlss` model.
#' @param alternative The alternative `gamlss` model.
#' @param print Logical; if `TRUE` (default), print a human-readable summary
#'   and return nothing; if `FALSE`, return the test statistics as a list.
#'
#' @return When `print = FALSE`, a list with elements `chi` (likelihood-ratio
#'   statistic), `df` (degrees of freedom) and `p.val` (p-value). When
#'   `print = TRUE`, the summary is printed and `NULL` is returned invisibly.
#'
#' @family likelihood-ratio tests
#'
#' @examples
#' \donttest{
#' df <- data.frame(y = rnorm(80), x = rnorm(80), g = gl(2, 40))
#' m0 <- gamlss::gamlss(y ~ x,     data = df, trace = FALSE)
#' m1 <- gamlss::gamlss(y ~ x + g, data = df, trace = FALSE)
#' my_LR_test(m0, m1, print = FALSE)
#' }
#'
#' @export
my_LR_test <- function(null, alternative, print = TRUE) {
  if (!("gamlss" %in% class(null)))
    stop("the null model is not a gamlss model")
  if (!("gamlss" %in% class(alternative)))
    stop("the alternative model is not a gamlss model")
  D0  <- stats::deviance(null)
  D1  <- stats::deviance(alternative)
  df0 <- null$df.fit
  df1 <- alternative$df.fit

  res   <- lr_test_from_stats(D0, df0, D1, df1)
  chi   <- res$chi
  df    <- res$df
  p.val <- res$p.val

  if (print) {
    cat(" Likelihood Ratio Test for nested GAMLSS models. \n",
        "(No check whether the models are nested is performed). \n \n",
        "      Null model: deviance=", D0, "with ", df0,
        "deg. of freedom \n", "Altenative model: deviance=",
        D1, "with ", df1, "deg. of freedom \n \n", "LRT =",
        chi, "with", df, "deg. of freedom and p-value=", p.val, "\n")
    invisible(NULL)
  } else {
    list(chi = chi, df = df, p.val = p.val)
  }
}

#' Likelihood-ratio test for a single main effect
#'
#' Compares the full GAMLSS model against a reduced model in which every term
#' that mentions `factor_to_test` (as a main effect or inside an interaction)
#' is dropped, and returns the likelihood-ratio statistic, degrees of freedom
#' and p-value. Uses [stats::terms()] parsing so additive, interaction and
#' mixed right-hand sides are all handled correctly. This is the
#' single-electrode test that [compute_lrt_map_for_effect()] applies across
#' the scalp.
#'
#' @param family GAMLSS family code (e.g. `"NO"`, `"GA"`).
#' @param formula Formula or character string, e.g. `"y ~ age + group + sex"`.
#' @param factor_to_test Character name of the predictor to drop.
#' @param data Data frame used to fit the models.
#' @param alpha Significance level for the convenience `significant` flag.
#' @param verbose Print a short summary.
#' @param reduced_stats Optional pre-computed summary of the reduced fit, as
#'   returned per electrode by [compute_reduced_fit_stats()]: a list with
#'   `deviance`, `df_fit`, `converged` and `error`. When supplied the reduced
#'   model is **not** refitted; only the full model is. This is exact whenever the
#'   data differs from the data used for `reduced_stats` only in columns that the
#'   reduced formula does not reference - which is precisely the situation in a
#'   main-effect permutation loop, where only `factor_to_test` is shuffled.
#'   Defaults to `NULL`, which refits the reduced model as before.
#' @param fit_engine `"gamlss"` (default) or `"native"`; see [native_engine].
#'   Under `"native"` a supported `family` is fitted by the compiled routine
#'   and any other family by `gamlss()`. `reduced_stats`, when supplied, must
#'   come from the same engine.
#'
#' @return A list with:
#'   \describe{
#'     \item{LRT}{The likelihood-ratio chi-square statistic, floored at 0.}
#'     \item{df}{Degrees of freedom of the test.}
#'     \item{p_value}{The (uncorrected) p-value.}
#'     \item{significant}{`p_value < alpha`.}
#'     \item{model_full_converged, model_reduced_converged}{Convergence flags
#'       of the two fits.}
#'   }
#'
#' @family likelihood-ratio tests
#'
#' @examples
#' \donttest{
#' df <- data.frame(y = rnorm(80), x = rnorm(80), g = gl(2, 40))
#' compare_gamlss_main_effect("NO", "y ~ x + g", factor_to_test = "g",
#'                            data = df)
#' }
#'
#' @export
compare_gamlss_main_effect <- function(family, formula, factor_to_test,
                                       data, alpha = 0.05, verbose = FALSE,
                                       reduced_stats = NULL,
                                       fit_engine = "gamlss") {
  if (is.character(formula)) formula <- stats::as.formula(formula)
  native <- use_native(fit_engine, family)

  if (!is.null(reduced_stats)) {
    # The reduced fit is deterministic across permutations, so a failure or a
    # non-convergence is one too. Reproduce it without paying for the full fit,
    # which cannot change the outcome (both are mapped to NA upstream).
    if (!is.null(reduced_stats$error)) stop(reduced_stats$error)
    if (!isTRUE(reduced_stats$converged)) {
      return(list(
        LRT                     = NA_real_,
        df                      = NA_real_,
        p_value                 = NA_real_,
        significant             = NA,
        model_full_converged    = NA,
        model_reduced_converged = FALSE
      ))
    }
  }

  if (native) {
    nf        <- native_fit(formula, family, data)
    D1        <- nf$deviance
    df1       <- nf$df_fit
    full_conv <- isTRUE(nf$converged)
  } else {
    fit_full  <- gamlss::gamlss(formula, family = family, data = data, trace = FALSE)
    D1        <- stats::deviance(fit_full)
    df1       <- fit_full$df.fit
    full_conv <- isTRUE(fit_full$converged)
  }

  if (!is.null(reduced_stats)) {
    D0       <- reduced_stats$deviance
    df0      <- reduced_stats$df_fit
    red_conv <- TRUE
  } else if (native) {
    nr       <- native_fit(reduced_formula_dropping(formula, factor_to_test),
                           family, data)
    D0       <- nr$deviance
    df0      <- nr$df_fit
    red_conv <- isTRUE(nr$converged)
  } else {
    formula_reduced <- reduced_formula_dropping(formula, factor_to_test)
    fit_reduced <- gamlss::gamlss(formula_reduced, family = family,
                                  data = data, trace = FALSE)
    D0       <- stats::deviance(fit_reduced)
    df0      <- fit_reduced$df.fit
    red_conv <- isTRUE(fit_reduced$converged)
  }

  if (native && !(full_conv && red_conv)) {
    return(list(LRT = NA_real_, df = NA_real_, p_value = NA_real_,
                significant = NA, model_full_converged = full_conv,
                model_reduced_converged = red_conv))
  }

  lrt <- tryCatch(
    lr_test_from_stats(D0, df0, D1, df1),
    error = function(e) list(chi = 0, df = 0, p.val = 1)
  )

  if (verbose) {
    cat(sprintf("Main effect %s: LRT = %.3f, df = %g, p = %.4g\n",
                factor_to_test, max(0, lrt$chi), lrt$df, lrt$p.val))
  }

  list(
    LRT                     = max(0, lrt$chi),
    df                      = lrt$df,
    p_value                 = lrt$p.val,
    significant             = lrt$p.val < alpha,
    model_full_converged    = full_conv,
    model_reduced_converged = red_conv
  )
}

#' Interaction LRT numeric core (internal)
#'
#' Fits the with- and without-interaction models and returns the likelihood
#' ratio scalars plus convergence flags. The permutation loop calls this
#' directly with pre-built formulas so the fitted `gamlss` objects never cross
#' a closure boundary; [test_gamlss_interaction()] wraps it with
#' `return_fits = TRUE` to preserve its public contract.
#'
#' @param family GAMLSS family code.
#' @param interaction_formula,no_interaction_formula The two model formulas.
#' @param data Data frame.
#' @param return_fits Attach the two fitted models to the result.
#' @param verbose Print progress.
#' @param fit_engine `"gamlss"` or `"native"` (ignored, i.e. gamlss, when
#'   `return_fits = TRUE`).
#'
#' @return A list with `LRT`, `df`, `p_value`, `conv_with`, `conv_no` and,
#'   when `return_fits = TRUE`, `fit_with` and `fit_no`.
#'
#' @keywords internal
#' @noRd
interaction_lrt_stats <- function(family, interaction_formula,
                                  no_interaction_formula, data,
                                  return_fits = FALSE, verbose = FALSE,
                                  fit_engine = "gamlss") {
  if (!return_fits && use_native(fit_engine, family)) {
    f1 <- native_fit(interaction_formula, family, data)
    f0 <- native_fit(no_interaction_formula, family, data)
    if (!isTRUE(f1$converged) || !isTRUE(f0$converged)) {
      return(list(LRT = NA_real_, df = NA_real_, p_value = NA_real_,
                  conv_with = isTRUE(f1$converged),
                  conv_no   = isTRUE(f0$converged)))
    }
    lr <- lr_test_from_stats(f0$deviance, f0$df_fit, f1$deviance, f1$df_fit)
    return(list(LRT = lr$chi, df = lr$df, p_value = lr$p.val,
                conv_with = TRUE, conv_no = TRUE))
  }
  if (verbose) cat("Fitting model with interaction...\n")
  fit_with <- gamlss::gamlss(
    formula = interaction_formula, family = family, data = data, trace = FALSE)
  if (verbose) cat("Fitting model without interaction...\n")
  fit_no <- gamlss::gamlss(
    formula = no_interaction_formula, family = family, data = data, trace = FALSE)

  if (verbose) cat("\nPerforming Likelihood Ratio Test...\n")
  lr_result <- my_LR_test(fit_no, fit_with, print = FALSE)

  out <- list(
    LRT       = lr_result$chi,
    df        = lr_result$df,
    p_value   = lr_result$p.val,
    conv_with = isTRUE(fit_with$converged),
    conv_no   = isTRUE(fit_no$converged)
  )
  if (return_fits) {
    out$fit_with <- fit_with
    out$fit_no   <- fit_no
  }
  out
}

#' Likelihood-ratio test for a two-factor interaction
#'
#' Fits a model with the `factor1 * factor2` interaction added to the supplied
#' base formula and a model without it, then compares the two with a
#' likelihood-ratio test. This is the single-electrode test that
#' [compute_lrt_map_for_interaction()] applies across the scalp.
#'
#' @param family GAMLSS family code.
#' @param formula Base (no-interaction) formula or character string; the
#'   interaction term is appended to its right-hand side.
#' @param factor1_name,factor2_name Names of the two interacting factors.
#' @param data Data frame.
#' @param verbose Print progress.
#'
#' @return A list of class `gamlss_interaction_test` with:
#'   \describe{
#'     \item{interaction_formula, no_interaction_formula}{The two model
#'       formulas that were fitted.}
#'     \item{model_with_interaction, model_no_interaction}{The two fitted
#'       `gamlss` objects.}
#'     \item{LRT, df, p_value}{The likelihood-ratio statistic, its degrees of
#'       freedom, and the (uncorrected) p-value.}
#'     \item{significant}{`p_value < 0.05`.}
#'   }
#'
#' @family likelihood-ratio tests
#'
#' @examples
#' \donttest{
#' df <- data.frame(y = rnorm(100), g1 = gl(2, 50), g2 = gl(2, 25, 100))
#' res <- test_gamlss_interaction("NO", "y ~ g1 + g2",
#'                                factor1_name = "g1", factor2_name = "g2",
#'                                data = df)
#' res$p_value
#' }
#'
#' @export
test_gamlss_interaction <- function(family, formula, factor1_name,
                                    factor2_name, data, verbose = FALSE) {
  formula_char <- if (inherits(formula, "formula")) deparse(formula) else as.character(formula)
  formula_parts <- strsplit(formula_char, "~")[[1]]
  response  <- trimws(formula_parts[1])
  predictors <- trimws(formula_parts[2])

  interaction_term <- paste0(factor1_name, "*", factor2_name)
  interaction_formula    <- stats::as.formula(paste(response, "~", predictors, "+", interaction_term))
  no_interaction_formula <- stats::as.formula(formula_char)

  st <- interaction_lrt_stats(family, interaction_formula,
                              no_interaction_formula, data,
                              return_fits = TRUE, verbose = verbose)

  result <- list(
    interaction_formula    = interaction_formula,
    no_interaction_formula = no_interaction_formula,
    model_with_interaction = st$fit_with,
    model_no_interaction   = st$fit_no,
    LRT                    = st$LRT,
    df                     = st$df,
    p_value                = st$p_value,
    significant            = st$p_value < 0.05
  )
  class(result) <- "gamlss_interaction_test"
  result
}
