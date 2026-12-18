#' Native (compiled) fit engine
#'
#' @description
#' Every model the permutation loop fits has the same shape: the location
#' parameter `mu` depends on a linear predictor, every other distribution
#' parameter is a constant, and only the global deviance is used. With
#' `fit_engine = "native"` those fits are done by a small compiled
#' maximum-likelihood routine instead of [gamlss::gamlss()], which removes
#' the formula, model-frame and interpreter overhead that dominates the cost
#' of a GAMLSS fit on a few dozen observations.
#'
#' @details
#' \strong{What is fitted.} The same model as `gamlss(y ~ rhs, family = F)`:
#' the density, default link functions and starting values of the family are
#' those of \pkg{gamlss.dist}.
#'
#' \strong{Two-parameter families} (`NO`, `LOGNO`, `LO`, `GA`, `IG`,
#' `IGAMMA`) are fitted to the maximum of the likelihood: in closed form for
#' the normal and log-normal, otherwise by RS-type scoring cycles with step
#' halving. `gamlss()` stops when a cycle changes the global deviance by less
#' than `c.crit = 0.001`; the native routine iterates to `1e-9` and so ends
#' at, or marginally below, the gamlss deviance. The two agree exactly (to
#' rounding) for `NO` and `LOGNO`, typically to `1e-5` or better for the
#' other families, and to a few hundredths in the worst cases, where
#' `gamlss()` converges slowly and stops early. They are not bit-identical,
#' and p-values from the two engines can differ slightly.
#'
#' \strong{The t family (`TF`)} is handled differently, because its
#' likelihood is unbounded on samples of the size fitted here: with a few
#' dozen observations the fit can collapse onto a handful of points (`nu` and
#' `sigma` going to zero). What `gamlss()` returns for `TF` is therefore not
#' "the maximum" but the point where its RS algorithm stops, together with a
#' convergence flag that the package uses to discard fits that have not
#' settled. For `TF` the native routine reproduces that algorithm step for
#' step: the same starting values, inner GLIM iterations, step halving,
#' `c.crit = 0.001`, `n.cyc = 20`, `cc = 0.001`, `cyc = 50` and convergence
#' rule. In simulation it returned the same convergence flag and iteration
#' count as `gamlss()` in every fit, and on converged fits the same deviance
#' to about `1e-9` (see `dev/compare_native_tf.R`).
#'
#' \strong{When it applies.} The native engine is used at an electrode when
#' \itemize{
#'   \item its family is one of `NO`, `LOGNO`, `LO`, `TF`, `GA`, `IG`,
#'         `IGAMMA` (the package's two built-in pools), and
#'   \item the formula has no smoother, random-effect or offset term.
#' }
#' Any other electrode is fitted with `gamlss()` throughout the run (observed
#' map, reduced fits and every permutation), so the observed statistic and
#' its null are always computed the same way. A formula the native engine
#' cannot handle switches the whole run back to `"gamlss"` with a warning.
#'
#' \strong{Consistency.} Use one engine for everything that enters a test:
#' an observed LRT map or `reduced_stats` computed with one engine should not
#' be combined with a null from the other. [run_gamlss_tfce()] and
#' [run_hierarchical_tfce()] take care of this through `cfg$fit_engine`.
#'
#' Family selection ([select_family_per_electrode()]) always uses `gamlss()`.
#'
#' @name native_engine
#' @family native engine
#' @seealso [tfce_config()] for the `fit_engine` setting.
NULL

# Family codes shared with src/fit.cpp, and the number of distribution
# parameters besides mu (each an intercept, one df).
native_family_codes <- c(NO = 0L, LOGNO = 1L, LO = 2L, GA = 3L, IG = 4L,
                         IGAMMA = 5L, TF = 6L)
native_family_extra_df <- c(NO = 1L, LOGNO = 1L, LO = 1L, GA = 1L, IG = 1L,
                            IGAMMA = 1L, TF = 2L)

# Additive / random / offset terms of gamlss formulas that model.matrix()
# cannot represent.
native_unsupported_calls <- c(
  "pb", "pbo", "pbm", "pbz", "pbc", "pbp", "pvc", "ps", "cs", "scs", "cy",
  "lo", "fp", "bfp", "pp", "fk", "random", "ra", "re", "ri", "rc", "nl",
  "ga", "ba", "nn", "tr", "gmrf", "pcat", "lasso", "ridge", "s", "te", "ti",
  "offset")

#' Families the native engine can fit
#'
#' @param family Optional family code(s) to test.
#' @return With no argument, the character vector of supported family codes;
#'   otherwise a logical vector, `TRUE` where `family` is supported.
#' @family native engine
#' @examples
#' native_families()
#' native_families(c("NO", "BCT"))
#' @export
native_families <- function(family = NULL) {
  if (is.null(family)) return(names(native_family_codes))
  is.character(family) & !is.na(family) & family %in% names(native_family_codes)
}

#' Can the native engine handle this formula? (internal)
#' @param formula A formula or a right-hand-side string.
#' @return `TRUE`/`FALSE`.
#' @keywords internal
#' @noRd
native_formula_ok <- function(formula) {
  if (is.character(formula)) {
    formula <- stats::as.formula(paste("~", formula))
  }
  rhs <- formula[[length(formula)]]
  !any(all.names(rhs) %in% native_unsupported_calls)
}

#' Settle the engine for a run (internal)
#'
#' @param fit_engine Requested engine.
#' @param formula_rhs Right-hand side(s) of the model formula(s).
#' @return `"gamlss"` or `"native"`.
#' @keywords internal
#' @noRd
resolve_fit_engine <- function(fit_engine, formula_rhs) {
  fit_engine <- match.arg(fit_engine, c("gamlss", "native"))
  if (fit_engine == "native" &&
      !all(vapply(formula_rhs, native_formula_ok, logical(1)))) {
    warning("fit_engine = \"native\" cannot handle smoother, random-effect or ",
            "offset terms; using fit_engine = \"gamlss\" for this run.",
            call. = FALSE)
    return("gamlss")
  }
  fit_engine
}

#' Is this (engine, family) pair fitted natively? (internal)
#' @keywords internal
#' @noRd
use_native <- function(fit_engine, family) {
  identical(fit_engine, "native") && length(family) == 1L &&
    isTRUE(native_families(family))
}

#' Response vector and design matrix of a formula (internal)
#'
#' Incomplete rows are an error, as they are for `gamlss()`.
#' @keywords internal
#' @noRd
native_design <- function(formula, data) {
  mf <- stats::model.frame(formula, data, na.action = stats::na.fail)
  y  <- stats::model.response(mf)
  if (!is.numeric(y) || is.matrix(y))
    stop("The native engine needs a numeric vector response.")
  X <- stats::model.matrix(attr(mf, "terms"), mf)
  if (!all(is.finite(y)) || !all(is.finite(X)))
    stop("Non-finite values in the response or the design matrix.")
  list(y = as.numeric(y), X = X)
}

#' Fit one model with the native engine
#'
#' Fit of `formula` with a constant scale (and shape), by the compiled
#' routine described in [native_engine]. Returns the scalars the
#' likelihood-ratio tests of this package need, plus the fitted parameters.
#'
#' @param formula Model formula for `mu`.
#' @param family One of [native_families()].
#' @param data Data frame.
#'
#' @return A list with `deviance` (global deviance, `-2 logLik`), `df_fit`
#'   (rank of the design plus one per constant parameter), `converged`, `mu`
#'   (fitted values of the `mu` parameter), `sigma`, `nu` (`NA` unless the
#'   family is `TF`), `mu_wt` (working weights of the `mu` fit) and
#'   `iterations`. A fit that ran but did not converge has `converged = FALSE`
#'   and reports where it stopped; the package never uses such a fit.
#'
#' @family native engine
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(y = rgamma(60, shape = 4, rate = 2), x = rnorm(60))
#' fit <- native_fit(y ~ x, "GA", d)
#' fit$deviance
#' \donttest{
#' # the same model through gamlss, converged tightly
#' ref <- gamlss::gamlss(y ~ x, family = "GA", data = d, trace = FALSE,
#'                       control = gamlss::gamlss.control(c.crit = 1e-10,
#'                                                        n.cyc = 200,
#'                                                        trace = FALSE))
#' deviance(ref) - fit$deviance
#' }
#'
#' @export
native_fit <- function(formula, family, data) {
  if (!isTRUE(native_families(family)) || length(family) != 1L)
    stop("Family '", paste(family, collapse = ", "),
         "' is not supported by the native engine; see native_families().")
  if (is.character(formula)) formula <- stats::as.formula(formula)
  d <- native_design(formula, data)
  native_fit_xy(d$y, d$X, family)
}

#' Native fit from a response vector and design matrix (internal)
#' @keywords internal
#' @noRd
native_fit_xy <- function(y, X, family) {
  r <- native_fit_cpp(y, X, native_family_codes[[family]])
  list(deviance   = r$deviance,
       df_fit     = if (r$converged) r$rank + native_family_extra_df[[family]] else NA_real_,
       converged  = r$converged,
       mu         = r$mu,
       sigma      = r$sigma,
       nu         = r$nu,
       mu_wt      = r$mu_wt,
       iterations = r$iterations)
}
