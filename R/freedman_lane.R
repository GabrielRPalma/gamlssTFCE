#' Freedman-Lane permutation on the quantile (PIT) scale
#'
#' @description
#' The package's default permutation scheme. Instead of shuffling the design
#' labels (see [make_permute_fun()]), it follows Freedman & Lane (1983): the
#' response is rebuilt from the residuals of the *null* (reduced) model, those
#' residuals are exchanged between subjects, and both models are refitted on
#' the pseudo-response. Because a GAMLSS response can live on any scale
#' (positive, discrete, bounded), the residuals used are the probability
#' integral transform (PIT) residuals of Dunn & Smyth (1996), which are
#' uniform on `(0, 1)` under the null model whatever the family.
#'
#' @details
#' For every electrode \eqn{e}, with null-model fitted parameters
#' \eqn{\hat\theta_{ie}} (mu, sigma, nu, tau as applicable) for subject
#' \eqn{i}:
#' \enumerate{
#'   \item \strong{Null reference fit (once).} The reduced model of the
#'         likelihood-ratio test (the full model minus every term mentioning
#'         the tested factor; for an interaction, the no-interaction model) is
#'         fitted on the observed data.
#'   \item \strong{PIT residuals (once).}
#'         \eqn{u_{ie} = F(y_{ie} \mid \hat\theta_{ie})} for continuous
#'         families; for discrete families
#'         \eqn{u_{ie} \sim U\big(F(y_{ie} - 1 \mid \hat\theta_{ie}),\,
#'         F(y_{ie} \mid \hat\theta_{ie})\big]}, the randomised quantile
#'         residual of Dunn & Smyth (1996). The randomisation is drawn once,
#'         before the permutation loop, from `seed`.
#'   \item \strong{Permutation.} A subject-level permutation \eqn{\pi} is
#'         drawn (optionally within strata). It is *shared by all electrodes*,
#'         so a donor subject's whole residual profile travels together -
#'         which is what keeps the scalp-wide max-TFCE statistic valid.
#'   \item \strong{Pseudo-response.} Receiver \eqn{i} keeps its own
#'         covariates and its own null-model parameters, and receives the
#'         donor's residual:
#'         \eqn{y^*_{ie} = F^{-1}(u_{\pi(i) e} \mid \hat\theta_{ie})}.
#'         This is the GAMLSS analogue of Freedman & Lane's
#'         \eqn{y^* = Z\hat\gamma + P\hat\epsilon_Z}.
#'   \item \strong{Statistic.} The full and reduced models are both refitted
#'         on the pseudo-response, exactly as on the observed data, and the
#'         likelihood-ratio statistic is TFCE-enhanced as usual.
#' }
#' The identity permutation reproduces the observed response (up to floating
#' point), so the observed statistic is one draw from the same distribution.
#'
#' Compared with label shuffling this scheme (a) conditions on the nuisance
#' covariates rather than breaking their association with the response,
#' (b) makes the interaction test a genuine test of "no interaction given the
#' main effects", and (c) costs about twice as many GAMLSS fits per
#' permutation for a main effect, because the reduced model can no longer be
#' cached (it sees a new response every time).
#'
#' All subjects must be present at every electrode (a balanced
#' subject x electrode design); an incomplete design is reported as an error
#' at set-up time. Use `permutation_method = "labels"` for incomplete designs.
#'
#' @references
#' Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of
#'   reported significance levels. *Journal of Business & Economic
#'   Statistics*, 1(4), 292-298. \doi{10.1080/07350015.1983.10509354}
#'
#' Dunn, P. K., & Smyth, G. K. (1996). Randomized quantile residuals.
#'   *Journal of Computational and Graphical Statistics*, 5(3), 236-244.
#'
#' @name freedman_lane
#' @family Freedman-Lane permutation
NULL

#' Evaluate an expression under a local RNG seed (internal)
#'
#' Runs `expr` after `set.seed(seed)` and restores the caller's `.Random.seed`
#' afterwards, so package functions can draw reproducible numbers without
#' disturbing the user's RNG stream.
#'
#' @param seed Integer seed.
#' @param expr Expression to evaluate.
#' @return The value of `expr`.
#' @keywords internal
#' @noRd
with_local_seed <- function(seed, expr) {
  genv <- globalenv()
  had  <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old  <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = genv)
    } else if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
      rm(".Random.seed", envir = genv)
    }
  }, add = TRUE)
  set.seed(seed)
  expr
}

#' Distribution functions and parameter names of a GAMLSS family (internal)
#'
#' @param family A family code (e.g. `"GA"`), a `gamlss.family` object, or a
#'   family-generating function.
#' @return A list with `fam` (the `gamlss.family` object), `p` and `q` (its
#'   cumulative distribution and quantile functions), `params` (the names of
#'   its parameters, e.g. `c("mu", "sigma")`) and `type` (`"Continuous"`,
#'   `"Discrete"` or `"Mixed"`).
#' @keywords internal
#' @noRd
family_functions <- function(family) {
  fam   <- gamlss.dist::as.gamlss.family(family)
  fname <- fam$family[1]
  ns    <- asNamespace("gamlss.dist")
  list(
    fam    = fam,
    p      = get(paste0("p", fname), envir = ns, mode = "function"),
    q      = get(paste0("q", fname), envir = ns, mode = "function"),
    params = names(fam$parameters),
    type   = fam$type
  )
}

#' Per-observation fitted distribution parameters of a gamlss fit (internal)
#'
#' @param fit A `gamlss` object.
#' @param params Parameter names, e.g. `c("mu", "sigma")`.
#' @return A named list of unnamed numeric vectors, one per parameter.
#' @keywords internal
#' @noRd
fitted_parameters <- function(fit, params) {
  stats::setNames(lapply(params, function(p) {
    unname(as.numeric(stats::fitted(fit, what = p)))
  }), params)
}

#' Probability-integral-transform (randomised quantile) residuals
#'
#' Computes the residuals of Dunn & Smyth (1996) on the uniform scale for any
#' `gamlss.family`: `u_i = F(y_i | theta_i)` for a continuous response, and
#' for a discrete or mixed response a uniform draw on
#' `(F(y_i^- | theta_i), F(y_i | theta_i)]`, where `F(y^-)` is the left limit
#' of the fitted distribution function (`F(y - 1)` for the integer-valued
#' GAMLSS families; the point mass is removed numerically for the mixed
#' families). Under a correctly specified model the `u_i` are i.i.d.
#' uniform, which is what makes them exchangeable between subjects in the
#' Freedman-Lane scheme. `qnorm(u)` gives the usual normal-scale residual.
#'
#' The randomisation for non-continuous families consumes the RNG; the
#' permutation driver calls this **once** per run, under `seed`, before the
#' permutation loop.
#'
#' @param y Numeric response vector.
#' @param theta Named list of fitted parameter vectors (`mu`, `sigma`, ...),
#'   each of `length(y)`, as fitted by the null model.
#' @param family A GAMLSS family code (e.g. `"NO"`, `"NBI"`) or
#'   `gamlss.family` object.
#' @param eps Residuals are clamped to `[eps, 1 - eps]` so that the quantile
#'   function stays finite on the way back.
#'
#' @return A numeric vector of PIT residuals in `(0, 1)`, one per element of
#'   `y`.
#'
#' @family Freedman-Lane permutation
#' @seealso [fit_null_reference_models()], which computes these residuals per
#'   electrode from the reduced fits; [permute_frames_freedman_lane()].
#'
#' @examples
#' set.seed(1)
#' d   <- data.frame(y = rgamma(60, shape = 4, rate = 2), x = rnorm(60))
#' fit <- gamlss::gamlss(y ~ x, family = "GA", data = d, trace = FALSE)
#' theta <- list(mu = fitted(fit, "mu"), sigma = fitted(fit, "sigma"))
#' u <- compute_pit_residuals(d$y, theta, "GA")
#' range(u)              # inside (0, 1)
#' qqnorm(qnorm(u))      # normal-scale quantile residuals
#'
#' @export
compute_pit_residuals <- function(y, theta, family, eps = 1e-10) {
  ff <- if (is.list(family) && !inherits(family, "gamlss.family") &&
            all(c("p", "q", "type") %in% names(family))) {
    family
  } else {
    family_functions(family)
  }
  n    <- length(y)
  u_hi <- do.call(ff$p, c(list(q = y), theta))

  if (identical(ff$type, "Continuous")) {
    u <- u_hi
  } else {
    # Left limit of the fitted CDF at y: F(y - 1) on the integer support of
    # the discrete families; F(y - delta) for the mixed families, whose point
    # masses sit at isolated points (0 and/or 1) of a continuous support. At
    # the lower end of the support (y = 0 for every such gamlss.dist family)
    # the left limit is 0, and the p-functions reject negative arguments, so
    # it is not evaluated there.
    u_lo <- numeric(n)
    pos  <- y > 0
    if (any(pos)) {
      theta_pos <- lapply(theta, function(v) if (length(v) == n) v[pos] else v)
      y_left    <- if (identical(ff$type, "Discrete")) y[pos] - 1 else y[pos] - 1e-8
      u_lo[pos] <- do.call(ff$p, c(list(q = y_left), theta_pos))
    }
    u_lo <- pmin(pmax(u_lo, 0), u_hi)
    u    <- u_lo + stats::runif(n) * (u_hi - u_lo)
  }
  pmin(pmax(u, eps), 1 - eps)
}

#' Rebuild a response from PIT residuals (internal)
#'
#' `y*_i = F^{-1}(u_i | theta_i)`: the receiver's own fitted null parameters
#' evaluated at a (permuted) PIT residual.
#'
#' @param u PIT residuals in `(0, 1)`.
#' @param theta Named list of fitted parameter vectors.
#' @param ff Family functions from `family_functions()`.
#' @return Numeric pseudo-response.
#' @keywords internal
#' @noRd
generate_pseudo_response <- function(u, theta, ff) {
  as.numeric(do.call(ff$q, c(list(p = u), theta)))
}

#' Null reference models for the Freedman-Lane permutation
#'
#' Fits, once per electrode, the reduced (null) model of the likelihood-ratio
#' test on the observed data and extracts everything the permutation loop
#' needs from it: the per-subject fitted distribution parameters (the
#' "receiver" parameters) and the PIT residuals ([compute_pit_residuals()]).
#' The residual randomisation for non-continuous families happens here, under
#' `seed`, so the permutation loop itself is RNG-free.
#'
#' An electrode whose reduced fit fails or does not converge is flagged
#' (`ok = FALSE`) with a warning; the permutation driver then assigns it an
#' LRT of 0 in every permutation, which is also what the observed map does at
#' such an electrode.
#'
#' @param frames Named list of per-electrode data frames (names = electrode
#'   IDs), e.g. `prepare_electrode_splits()$frames`.
#' @param response_var Response column name.
#' @param null_formula The reduced-model formula, e.g. `y ~ sex + age` for a
#'   test of `group` in `y ~ group + sex + age`; `y ~ group + sex + age` for
#'   the `group:sex` interaction. Must be exactly the reduced model of the
#'   LRT.
#' @param family_per_electrode Single family code or a vector named by
#'   electrode ID.
#' @param seed Seed for the residual randomisation (discrete / mixed
#'   families). The caller's RNG state is left untouched.
#' @param fit_engine `"gamlss"` (default) or `"native"`; see [native_engine].
#'
#' @return A named list (names = electrode IDs) whose elements are lists with
#'   `ok` (logical), `theta` (named list of fitted parameter vectors, in the
#'   row order of the electrode's frame), `u` (PIT residuals in that order),
#'   `family` (the family functions, internal) and `error` (a message when
#'   `ok` is `FALSE`).
#'
#' @family Freedman-Lane permutation
#' @seealso [freedman_lane] for the method; [permute_frames_freedman_lane()]
#'   for the step that consumes this object.
#'
#' @export
fit_null_reference_models <- function(frames, response_var, null_formula,
                                      family_per_electrode, seed = 42,
                                      fit_engine = "gamlss") {
  if (is.character(null_formula)) null_formula <- stats::as.formula(null_formula)

  fit_one <- function(e) {
    df <- frames[[e]]
    fam_code <- get_family_for_electrode(e, family_per_electrode)
    ff <- family_functions(fam_code)
    res <- tryCatch({
      if (use_native(fit_engine, fam_code)) {
        nf <- native_fit(null_formula, fam_code, df)
        if (!isTRUE(nf$converged)) stop("reduced model did not converge")
        n_obs <- length(nf$mu)
        theta <- stats::setNames(lapply(ff$params, function(p) {
          if (p == "mu") nf$mu else rep(nf[[p]], n_obs)
        }), ff$params)
      } else {
        fit <- gamlss::gamlss(null_formula, family = ff$fam, data = df,
                              trace = FALSE)
        if (!isTRUE(fit$converged)) stop("reduced model did not converge")
        theta <- fitted_parameters(fit, ff$params)
      }
      if (any(vapply(theta, length, integer(1)) != nrow(df)))
        stop("reduced fit dropped rows (NA in the data?); ",
             "remove incomplete rows before fitting")
      list(ok = TRUE, theta = theta,
           u = compute_pit_residuals(df[[response_var]], theta, ff),
           family = ff, error = NULL)
    }, error = function(err) {
      list(ok = FALSE, theta = NULL, u = NULL, family = ff,
           error = conditionMessage(err))
    })
    res
  }

  refs <- with_local_seed(seed, lapply(names(frames), fit_one))
  names(refs) <- names(frames)

  bad <- names(refs)[!vapply(refs, `[[`, logical(1), "ok")]
  if (length(bad) > 0) {
    warning(sprintf(
      "Freedman-Lane null fit unusable at %d electrode(s) (%s); they enter every permutation with LRT = 0.",
      length(bad), paste(utils::head(bad, 10), collapse = ", ")), call. = FALSE)
  }
  refs
}

#' Draw a matrix of subject-level permutations
#'
#' Draws `n_permutations` permutations of `n` subjects up front, under `seed`,
#' optionally restricted to shuffle within strata. One column is one
#' permutation; column `b` says that subject `i` receives the residual of
#' subject `perm[i, b]`. Drawing the whole matrix in the main session is what
#' makes the Freedman-Lane null independent of the number of workers: the
#' workers only consume columns, never the RNG.
#'
#' @param n Number of subjects.
#' @param n_permutations Number of permutations.
#' @param seed Seed. The caller's RNG state is left untouched.
#' @param strata Optional vector of length `n`; subjects are exchanged only
#'   within equal values. A stratum of size 1 maps to itself.
#'
#' @return An integer matrix with `n` rows and `n_permutations` columns, each
#'   column a permutation of `seq_len(n)`.
#'
#' @family Freedman-Lane permutation
#'
#' @examples
#' draw_subject_permutation_matrix(6, 3, seed = 1)
#' draw_subject_permutation_matrix(6, 3, seed = 1, strata = c(1, 1, 1, 2, 2, 2))
#'
#' @export
draw_subject_permutation_matrix <- function(n, n_permutations, seed = 42,
                                            strata = NULL) {
  n <- as.integer(n)
  if (!is.null(strata) && length(strata) != n)
    stop("`strata` must have one entry per subject.")
  groups <- if (is.null(strata)) NULL else split(seq_len(n), strata)

  one_draw <- function() {
    if (is.null(groups)) return(sample.int(n))
    idx <- seq_len(n)
    # sample.int(k) (not sample(x)) so a stratum of size 1 stays put instead
    # of being drawn from 1:x.
    for (g in groups) idx[g] <- g[sample.int(length(g))]
    idx
  }
  with_local_seed(seed, {
    m <- vapply(seq_len(n_permutations), function(b) one_draw(), integer(n))
    matrix(m, nrow = n, ncol = n_permutations)
  })
}

#' Precompute the donor lookup for the subject-level permutation loops (internal)
#'
#' For each electrode frame, the position in that frame of every subject of
#' the subject table, so that a subject-level permutation can be turned into a
#' row-level donor index with one subsetting operation.
#'
#' @param splits Output of [prepare_electrode_splits()].
#' @return A named list (per electrode) of integer vectors of length
#'   `nrow(splits$subj_tbl)`, or an error if the design is incomplete.
#' @keywords internal
#' @noRd
subject_receiver_maps <- function(splits) {
  n_subj <- nrow(splits$subj_tbl)
  maps <- lapply(splits$idx, function(i) match(seq_len(n_subj), i))
  incomplete <- names(maps)[vapply(maps, anyNA, logical(1))]
  if (length(incomplete) > 0) {
    stop(sprintf(paste0(
      "This permutation method needs every subject at every electrode, ",
      "but %d electrode(s) (%s) are missing subjects. Complete the design ",
      "or use permutation_method = \"labels\"."),
      length(incomplete), paste(utils::head(incomplete, 10), collapse = ", ")),
      call. = FALSE)
  }
  maps
}

#' Build the pseudo-response frames for one Freedman-Lane permutation
#'
#' Receiver `i` keeps its covariates and its own null-model parameters and
#' receives the PIT residual of donor `perm[i]`; the response column is
#' replaced by `F^{-1}(u_donor | theta_receiver)` at every electrode. Nothing
#' else in the frames changes. Electrodes whose null fit is unusable
#' (`refs[[e]]$ok == FALSE`) are returned untouched; the driver zeroes their
#' LRT.
#'
#' @param frames Per-electrode data frames, as in [prepare_electrode_splits()].
#' @param refs Output of [fit_null_reference_models()] for those frames.
#' @param response_var Response column name.
#' @param idx Per-electrode row index into the subject table
#'   (`prepare_electrode_splits()$idx`).
#' @param perm An integer permutation of the subject-table rows (one column of
#'   [draw_subject_permutation_matrix()]).
#' @param receiver_maps Optional precomputed lookup (internal); computed from
#'   `idx` when `NULL`.
#'
#' @return `frames` with the response column replaced by the pseudo-response.
#'
#' @family Freedman-Lane permutation
#'
#' @export
permute_frames_freedman_lane <- function(frames, refs, response_var, idx, perm,
                                         receiver_maps = NULL) {
  if (is.null(receiver_maps)) {
    receiver_maps <- subject_receiver_maps(
      list(subj_tbl = data.frame(.n = seq_along(perm)), idx = idx))
  }
  out <- lapply(names(frames), function(e) {
    ref <- refs[[e]]
    if (!isTRUE(ref$ok)) return(frames[[e]])
    df        <- frames[[e]]
    donor_row <- receiver_maps[[e]][perm[idx[[e]]]]
    df[[response_var]] <- generate_pseudo_response(ref$u[donor_row],
                                                   ref$theta, ref$family)
    df
  })
  names(out) <- names(frames)
  out
}

#' Run the Freedman-Lane permutation null for one effect (internal)
#'
#' Shared engine of [tfce_correct_one_effect()] and [tfce_correct_subgroup()]
#' under `permutation_method = "freedman_lane"`: fits the null reference
#' models, draws the permutation matrix, and hands the pseudo-response
#' builder and the refit-both LRT map to `subject_permutation_null()`.
#'
#' @param splits Output of [prepare_electrode_splits()] for the analysis data.
#' @param electrodes Electrode IDs (in the order of the result vectors).
#' @param response_var Response column name.
#' @param null_formula Reduced-model formula of the LRT.
#' @param family_per_electrode Family code(s).
#' @param lrt_fun Function `(perm_frames, electrodes) -> named LRT vector`
#'   that refits both models on the pseudo-response frames.
#' @param strata Optional per-subject stratification vector (length
#'   `nrow(splits$subj_tbl)`).
#' @param n_permutations,n_cores,seed,A,NNmatrix,E,H,deltah,progress,verbose,
#'   return_null_tfce As in [tfce_correct_one_effect()].
#'
#' @return A list with `null_max_tfce` and, when requested, `null_tfce`.
#' @keywords internal
#' @noRd
freedman_lane_null <- function(splits, electrodes, response_var, null_formula,
                               family_per_electrode, lrt_fun, strata,
                               n_permutations, n_cores, seed, A, NNmatrix,
                               E, H, deltah, progress, verbose,
                               return_null_tfce, fit_engine = "gamlss") {
  receiver_maps <- subject_receiver_maps(splits)

  if (verbose) cat("    Fitting Freedman-Lane null reference models...\n")
  refs <- fit_null_reference_models(splits$frames, response_var, null_formula,
                                    family_per_electrode, seed = seed,
                                    fit_engine = fit_engine)
  ok <- vapply(refs[as.character(electrodes)], `[[`, logical(1), "ok")

  perms <- draw_subject_permutation_matrix(nrow(splits$subj_tbl),
                                           n_permutations, seed = seed + 1L,
                                           strata = strata)
  subject_permutation_null(
    electrodes = electrodes, ok = ok, perms = perms,
    build_frames = function(perm) permute_frames_freedman_lane(
      splits$frames, refs, response_var, splits$idx, perm,
      receiver_maps = receiver_maps),
    lrt_fun = lrt_fun,
    n_cores = n_cores, A = A, NNmatrix = NNmatrix, E = E, H = H,
    deltah = deltah, progress = progress, verbose = verbose,
    return_null_tfce = return_null_tfce, label = "Freedman-Lane")
}

#' Evaluate a pre-drawn subject-level permutation null in parallel (internal)
#'
#' Common loop of the Freedman-Lane and Smith schemes: the permutation
#' matrix was drawn up front, so the workers only build frames for their
#' columns, compute the LRT map on the usable electrodes, TFCE-enhance it
#' and keep the scalp-wide maximum. No RNG is used inside the workers, which
#' is what makes the result independent of `n_cores`.
#'
#' @param electrodes Electrode IDs (result order).
#' @param ok Logical, per electrode: whether it can be evaluated. Others
#'   enter every permutation with LRT 0.
#' @param perms Integer matrix, one permutation per column.
#' @param build_frames Function `(perm) -> named list of frames`.
#' @param lrt_fun Function `(frames, electrodes_ok) -> named LRT vector`.
#' @param n_cores,A,NNmatrix,E,H,deltah,progress,verbose,return_null_tfce As
#'   in [tfce_correct_one_effect()].
#' @param label Scheme name for the progress message.
#' @return A list with `null_max_tfce` and, when requested, `null_tfce`.
#' @keywords internal
#' @noRd
subject_permutation_null <- function(electrodes, ok, perms, build_frames,
                                     lrt_fun, n_cores, A, NNmatrix, E, H,
                                     deltah, progress, verbose,
                                     return_null_tfce, label) {
  elec_keys      <- as.character(electrodes)
  elec_ok        <- electrodes[ok]
  n_permutations <- ncol(perms)

  base <- n_permutations %/% n_cores
  rem  <- n_permutations %%  n_cores
  chunk_sizes <- base + ifelse(seq_len(n_cores) <= rem, 1L, 0L)
  chunk_sizes <- chunk_sizes[chunk_sizes > 0]
  chunk_cols  <- split(seq_len(n_permutations),
                       rep(seq_along(chunk_sizes), chunk_sizes))

  if (verbose) {
    cat(sprintf("    Running %d %s permutations across %d cores (%s)...\n",
                n_permutations, label, length(chunk_sizes),
                paste(chunk_sizes, collapse = "+")))
  }

  run_chunk <- function(cols) {
    out <- numeric(length(cols))
    tfce_rows <- if (return_null_tfce) {
      matrix(NA_real_, nrow = length(cols), ncol = length(electrodes))
    } else {
      NULL
    }
    for (p in seq_along(cols)) {
      perm_frames <- build_frames(perms[, cols[p]])
      perm_lrt <- stats::setNames(numeric(length(electrodes)), elec_keys)
      if (length(elec_ok) > 0) {
        lrt <- lrt_fun(perm_frames, elec_ok)
        lrt[is.na(lrt)] <- 0
        perm_lrt[ok] <- lrt
      }
      perm_tfce <- get_tfce_scores(perm_lrt, A, NNmatrix, E, H, deltah)
      if (return_null_tfce) tfce_rows[p, ] <- perm_tfce
      out[p] <- max(perm_tfce, na.rm = TRUE)
    }
    if (return_null_tfce) list(max = out, tfce = tfce_rows) else out
  }

  # seed = NULL: the workers draw nothing; every random quantity was fixed
  # in the main session from `seed`.
  null_chunks <- furrr::future_map(
    chunk_cols, run_chunk,
    .options  = furrr::furrr_options(seed = NULL),
    .progress = progress)

  collect_null_chunks(null_chunks, electrodes, return_null_tfce)
}

#' LRT-map function on fixed designs for the native engine (internal)
#'
#' Under Freedman-Lane only the response changes between permutations, so the
#' full and reduced design matrices can be built once per electrode. Returns
#' a function `(perm_frames, electrodes) -> named LRT vector` that fits both
#' models natively on the permuted response, or `NULL` when some electrode's
#' family is not supported (the caller then uses the general per-fit path).
#'
#' @param frames Per-electrode data frames (observed).
#' @param response_var Response column name.
#' @param full_formula,reduced_formula The two formulas of the LRT.
#' @param family_per_electrode Family code(s).
#' @return A function or `NULL`.
#' @keywords internal
#' @noRd
native_fixed_design_lrt <- function(frames, response_var, full_formula,
                                    reduced_formula, family_per_electrode) {
  fams <- vapply(names(frames), get_family_for_electrode, character(1),
                 family_per_electrode = family_per_electrode)
  if (!all(native_families(fams))) return(NULL)
  designs <- tryCatch(lapply(names(frames), function(e) {
    list(X1  = unname(native_design(full_formula, frames[[e]])$X),
         X0  = unname(native_design(reduced_formula, frames[[e]])$X),
         fam = native_family_codes[[fams[[e]]]])
  }), error = function(err) NULL)
  if (is.null(designs)) return(NULL)
  names(designs) <- names(frames)

  function(perm_frames, elec) {
    out <- vapply(as.character(elec), function(e) {
      d <- designs[[e]]
      y <- as.numeric(perm_frames[[e]][[response_var]])
      if (!all(is.finite(y))) return(NA_real_)
      native_lrt_cpp(y, d$X0, d$X1, d$fam)
    }, numeric(1))
    names(out) <- as.character(elec)
    out
  }
}
