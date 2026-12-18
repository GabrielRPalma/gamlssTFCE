#' Built-in candidate distribution pools
#'
#' Convenience accessor for the built-in pools of candidate GAMLSS response
#' distributions. Throughout the package, wherever a `families` argument is
#' accepted (e.g. [run_gamlss_tfce()], [select_family_per_electrode()],
#' [fit_gamlss_models()]), you may pick one of these pools by name or supply
#' your own character vector of GAMLSS family codes.
#'
#' \describe{
#'   \item{real}{Real-valued responses (support \eqn{(-\infty, \infty)}):
#'         Normal (`NO`), Logistic (`LO`), Student-t (`TF`).}
#'   \item{positive}{Strictly-positive responses (support \eqn{(0, \infty)}):
#'         Gamma (`GA`), Inverse Gamma (`IGAMMA`), Inverse Gaussian (`IG`),
#'         Log-Normal (`LOGNO`).}
#'   \item{all}{The union of the two pools above.}
#' }
#'
#' @param pool Character; either `"real"`, `"positive"`, or `"all"`.
#'
#' @return A character vector of GAMLSS family codes, as accepted by
#'   [gamlss::gamlss()]'s `family` argument.
#'
#' @family model selection
#'
#' @examples
#' distribution_pool("real")
#' distribution_pool("positive")
#' distribution_pool("all")
#'
#' @export
distribution_pool <- function(pool = c("real", "positive", "all")) {
  pool <- match.arg(pool)
  real     <- c("NO", "LO", "TF")
  positive <- c("GA", "IGAMMA", "IG", "LOGNO")
  switch(pool,
         real     = real,
         positive = positive,
         all      = unique(c(real, positive)))
}

#' Map a GAMLSS family code to a model name and back
#'
#' Helpers that convert between GAMLSS family codes (e.g. `"NO"`) and the
#' `"*_model"` naming convention (e.g. `"no_model"`) used throughout the
#' selection routines. Both are vectorised.
#'
#' @param family Character GAMLSS family code(s) (e.g. `"NO"`).
#' @param model_name Character model name(s) (e.g. `"no_model"`).
#'
#' @return `family_to_model_name()` returns the model name(s);
#'   `model_name_to_family()` returns the family code(s).
#'
#' @family model selection
#'
#' @examples
#' family_to_model_name("GA")
#' model_name_to_family("no_model")
#'
#' @name family_naming
NULL

#' @rdname family_naming
#' @export
family_to_model_name <- function(family) {
  paste0(tolower(family), "_model")
}

#' @rdname family_naming
#' @export
model_name_to_family <- function(model_name) {
  toupper(gsub("_model$", "", model_name))
}

#' Convert a vector of model names into a named list of GAMLSS family codes
#'
#' @param model_names Character vector of model names (e.g.
#'   `c("no_model", "ga_model")`).
#'
#' @return A named list; names are the model names and values the family codes
#'   (e.g. `list(no_model = "NO", ga_model = "GA")`).
#'
#' @family model selection
#'
#' @examples
#' gamlss_family_list(c("no_model", "ga_model"))
#'
#' @export
gamlss_family_list <- function(model_names) {
  family_names <- toupper(gsub("_model$", "", model_names))
  result <- as.list(family_names)
  names(result) <- model_names
  result
}

# Human-readable label for a GAMLSS family code (internal).
#
# Used by the interactive topoplot dashboard (plot_gamlss_topoplot()) to show
# a friendly name alongside the raw family code in the per-electrode tooltip.
# Falls back to the code itself for anything not in the lookup, so an unknown
# or custom family code is displayed rather than erroring.
.family_labels <- c(
  GA     = "Gamma",
  IGAMMA = "Inverse Gamma",
  IG     = "Inverse Gaussian",
  LOGNO  = "Log-Normal",
  NO     = "Normal",
  LO     = "Logistic",
  TF     = "t Family"
)

family_label <- function(code) {
  code <- as.character(code)
  lbl  <- unname(.family_labels[code])
  ifelse(is.na(lbl), code, lbl)
}
