#' Default configuration for the GAMLSS-TFCE pipeline
#'
#' Builds the list of control parameters consumed by [run_gamlss_tfce()] and
#' [run_hierarchical_tfce()]. Any element can be overridden by passing a named
#' list to `overrides`, which is merged on top of the defaults via
#' [utils::modifyList()]; elements not mentioned keep their default value.
#'
#' Under the default `permutation_method = "smith"` (and under
#' `"freedman_lane"`) the permutation results depend on `seed` alone (the
#' permutations are drawn up front and the workers never touch the RNG).
#' Under `"labels"` they are exactly
#' reproducible for a fixed `(seed, n_cores)` pair; changing `n_cores`
#' changes how the permutations are chunked across parallel RNG streams and
#' therefore yields a different (but equally valid) null sample.
#'
#' @param overrides A named list of parameters to override the defaults, e.g.
#'   `list(n_permutations = 5000, n_cores = 16)`.
#'
#' @return A named list with the following elements (defaults in parentheses):
#'   \describe{
#'     \item{neighbourhood_mm}{Fixed radius in mm used to define electrode
#'           neighbours when the topology is built from a `.ced` file (40).}
#'     \item{n_permutations}{Number of permutations for the FWER null
#'           distribution (1000).}
#'     \item{E, H}{TFCE extent and height exponents (0.5 and 2, the standard
#'           EEG values).}
#'     \item{deltah}{Step size of the TFCE height integral (0.1).}
#'     \item{seed}{Random seed (42). Seeds the permutation matrix (and the
#'           residual randomisation) under `"smith"` / `"freedman_lane"`; the
#'           L'Ecuyer-CMRG worker streams under `"labels"`.}
#'     \item{n_cores}{Number of workers for the permutation loop (8). Under
#'           `"labels"` it is also the number of permutation chunks, so it
#'           takes part in the RNG layout; under `"smith"` / `"freedman_lane"`
#'           it does not affect the result.}
#'     \item{alpha}{Significance threshold for the corrected p-values (0.05).}
#'     \item{permutation_method}{How the permutation null is generated:
#'           \code{"smith"} (default; residualised-regressor shuffle, see
#'           [smith_permutation]), \code{"freedman_lane"} (residual exchange
#'           on the quantile scale, see [freedman_lane]) or \code{"labels"}
#'           (shuffle the design labels). See [tfce_correct_one_effect()].}
#'     \item{fit_engine}{How the models inside the test are fitted:
#'           \code{"gamlss"} (default; [gamlss::gamlss()], results unchanged
#'           from earlier versions) or \code{"native"} (the compiled routine
#'           of [native_engine]: much faster, used wherever the family and
#'           formula allow it, statistics equal to `gamlss()` up to its
#'           convergence tolerance).}
#'     \item{smith_weighted}{Under \code{"smith"}, residualise with the
#'           reduced fit's working weights (`TRUE`).}
#'     \item{interaction_scheme}{Label-permutation scheme for interaction
#'           tests, \code{"pair"} or \code{"restricted"} (\code{"pair"}).
#'           Under \code{"smith"} / \code{"freedman_lane"} only
#'           \code{"restricted"} has an effect (exchange within levels of the
#'           second factor).}
#'     \item{verbose}{Whether to print progress messages (`TRUE`).}
#'   }
#'
#' @seealso [run_gamlss_tfce()] and [run_hierarchical_tfce()], which consume
#'   this configuration.
#'
#' @examples
#' cfg <- tfce_config()
#' cfg2 <- tfce_config(list(n_permutations = 2000, H = 1))
#' cfg2$n_permutations
#'
#' @export
tfce_config <- function(overrides = list()) {
  defaults <- list(
    neighbourhood_mm   = 40,
    n_permutations     = 1000,
    E                  = 0.5,
    H                  = 2,
    deltah             = 0.1,
    seed               = 42,
    n_cores            = 8,
    alpha              = 0.05,
    permutation_method = "smith",
    fit_engine         = "gamlss",
    smith_weighted     = TRUE,
    interaction_scheme = "pair",
    verbose            = TRUE
  )
  cfg <- utils::modifyList(defaults, overrides)
  cfg$permutation_method <- match.arg(cfg$permutation_method,
                                      c("smith", "freedman_lane", "labels"))
  cfg$fit_engine <- match.arg(cfg$fit_engine, c("gamlss", "native"))
  cfg
}
