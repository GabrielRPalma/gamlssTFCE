#' Smith permutation: residualised-regressor shuffle (default scheme)
#'
#' @description
#' The package's default permutation scheme. It keeps the response and the
#' nuisance covariates fixed, as label shuffling does, but what is shuffled
#' between subjects is not the raw design labels: it is the tested columns
#' of the design matrix *after residualising them on the nuisance design*
#' (Winkler et al., 2014, Table 2, "Smith"). The reduced (null) model never
#' sees the permuted columns, so its fit is cached and each permutation costs
#' one GAMLSS fit per electrode, exactly as label shuffling; unlike label
#' shuffling, the permuted regressor carries no covariate signal, so a
#' covariate that is correlated with the tested factor cannot leak into the
#' null distribution.
#'
#' @details
#' Write the mean design at one electrode as `[Z, X]`, where `X` holds the
#' columns of the tested term (the factor's dummy columns, or the
#' interaction's product columns) and `Z` everything else including the
#' intercept. With the working weights `W` of the reduced fit (constant for
#' the normal and log-link gamma families; varying for e.g. negative
#' binomial), the residualised columns are
#' \deqn{X_Z = X - Z (Z^\top W Z)^{-1} Z^\top W X,}
#' i.e. the part of `X` that is orthogonal to the nuisance design. Then:
#' \enumerate{
#'   \item \strong{Reduced fit (once).} `y ~ Z` is fitted on the observed data
#'         and its global deviance cached; it is permutation-invariant because
#'         neither `y` nor `Z` ever changes.
#'   \item \strong{Observed statistic.} Because `span(Z, X_Z) = span(Z, X)`,
#'         the full model `y ~ Z + X_Z` has the same likelihood as `y ~ Z + X`,
#'         so the observed LRT map is the one the package already computes
#'         (checked at run time; a discrepancy beyond GAMLSS's convergence
#'         tolerance raises a warning).
#'   \item \strong{Permutation.} One subject-level permutation, shared by all
#'         electrodes, moves each subject's row of `X_Z` to another subject;
#'         `y` and `Z` stay with their owner.
#'   \item \strong{Statistic.} `y ~ Z + X_Z^*` is refitted and
#'         `LRT = G.dev(reduced) - G.dev(full)` is TFCE-enhanced as usual.
#' }
#' Under the null the permuted `X_Z^*` is independent of `y` given `Z`, and
#' because it is orthogonal to `Z` the fitted nuisance effects are not
#' disturbed. In Winkler et al.'s simulations the Smith scheme and
#' Freedman-Lane were the two methods with the best overall control of the
#' error rate and power across designs, with Smith being the simpler of the
#' two. Its cost here is that of label shuffling (one fit per electrode per
#' permutation) and about half that of Freedman-Lane.
#'
#' For an interaction the tested columns are those of `factor1:factor2` and
#' `Z` contains both main effects, so the null is "main effects present, no
#' interaction". All subjects must be present at every electrode. The null
#' depends on `seed` only, not on `n_cores`.
#'
#' @references
#' Winkler, A. M., Ridgway, G. R., Webster, M. A., Smith, S. M., & Nichols,
#'   T. E. (2014). Permutation inference for the general linear model.
#'   *NeuroImage*, 92, 381-397. \doi{10.1016/j.neuroimage.2014.01.060}
#'
#' Nichols, T. E., Ridgway, G. R., Webster, M. G., & Smith, S. M. (2008).
#'   GLM permutation: nonparametric inference for arbitrary general linear
#'   models. *NeuroImage*, 41(S1), S72.
#'
#' O'Gorman, T. W. (2005). The performance of randomization tests that use
#'   permutations of independent variables. *Communications in Statistics -
#'   Simulation and Computation*, 34(4), 895-908.
#'
#' @name smith_permutation
#' @family Smith permutation
#' @seealso [freedman_lane] for the residual-exchange alternative;
#'   [tfce_correct_one_effect()] for how to select a scheme.
NULL

#' Residualise the tested columns of a design on the nuisance columns
#'
#' Builds the mean design matrix of `full_formula` on `data`, splits it into
#' the columns of the tested term(s) (`X`) and the rest (`Z`, intercept
#' included), and returns `X - Z (Z'WZ)^{-1} Z'W X`: the part of `X` that is
#' orthogonal to the nuisance design under weights `W`. This is the quantity
#' the Smith permutation shuffles between subjects ([smith_permutation]).
#'
#' @param full_formula Model formula of the full model, e.g.
#'   `y ~ group + sex + age` or `y ~ group + sex + age + group * sex`.
#' @param tested Character vector of the term labels to residualise (as in
#'   `attr(terms(full_formula), "term.labels")`), e.g. `"group"` or
#'   `"group:sex"`. Use [smith_tested_terms()] to obtain them from a factor
#'   name or a pair of factor names.
#' @param data Data frame.
#' @param weights Optional working weights (one per row); `NULL` means equal
#'   weights.
#' @param prefix Column-name prefix of the result.
#'
#' @return A numeric matrix with one row per row of `data` and one column per
#'   tested design column, named `<prefix>1`, `<prefix>2`, ...; near-zero
#'   entries are snapped to 0. Attribute `tested_columns` holds the original
#'   design column names.
#'
#' @family Smith permutation
#'
#' @examples
#' sim <- simulate_scalp_dataset(n_subjects = 12, n_electrodes = 1, seed = 1)
#' d   <- sim$data
#' Xz  <- residualise_term_columns(y ~ group + sex + age, "group", d)
#' # orthogonal to the nuisance design (intercept, sex, age):
#' crossprod(model.matrix(~ sex + age, d), Xz)
#'
#' @export
residualise_term_columns <- function(full_formula, tested, data, weights = NULL,
                                     prefix = "smith_tz_") {
  tt  <- stats::delete.response(stats::terms(full_formula))
  Xf  <- stats::model.matrix(tt, data)
  if (nrow(Xf) != nrow(data))
    stop("model.matrix() dropped rows (NA in the data?); remove incomplete rows first.")
  tl  <- attr(tt, "term.labels")
  idx <- match(tested, tl)
  if (anyNA(idx))
    stop("Tested term(s) not in the formula: ",
         paste(tested[is.na(idx)], collapse = ", "))
  is_tested <- attr(Xf, "assign") %in% idx
  if (!any(is_tested)) stop("The tested term contributes no design columns.")
  Z <- Xf[, !is_tested, drop = FALSE]
  X <- Xf[,  is_tested, drop = FALSE]
  w <- if (is.null(weights)) rep(1, nrow(Z)) else as.numeric(weights)
  sw <- sqrt(w)
  B  <- qr.coef(qr(Z * sw), X * sw)
  B[is.na(B)] <- 0                          # aliased nuisance columns
  Xz <- X - Z %*% B
  Xz[abs(Xz) < 1e-12] <- 0
  dimnames(Xz) <- list(NULL, paste0(prefix, seq_len(ncol(Xz))))
  attr(Xz, "tested_columns") <- colnames(X)
  Xz
}

#' Term labels of the tested effect in a full formula
#'
#' For a main effect, every term mentioning the factor (its main effect and
#' any interaction it takes part in, matching the reduced model of
#' [compare_gamlss_main_effect()]); for an interaction, the single
#' `factor1:factor2` term.
#'
#' @param full_formula The full model formula.
#' @param factor_to_test Factor name.
#' @param factor2_name Second factor for an interaction, else `NULL`.
#' @return Character vector of term labels.
#' @family Smith permutation
#' @export
smith_tested_terms <- function(full_formula, factor_to_test, factor2_name = NULL) {
  tl <- attr(stats::terms(full_formula), "term.labels")
  if (is.null(factor2_name)) {
    pattern <- paste0("(^|:)\\Q", factor_to_test, "\\E($|:)")
    out <- tl[grepl(pattern, tl)]
  } else {
    parts <- strsplit(tl, ":", fixed = TRUE)
    out <- tl[vapply(parts, function(p) setequal(p, c(factor_to_test, factor2_name)),
                     logical(1))]
  }
  if (length(out) == 0)
    stop("No term for the tested effect in ", deparse(full_formula))
  out
}

#' Prepare every electrode for the Smith permutation
#'
#' Fits the reduced model once per electrode, residualises the tested columns
#' on the nuisance design (with the reduced fit's working weights when
#' `weighted = TRUE`), appends them to the electrode's frame, and builds the
#' full formula that uses them in place of the original term. The cached
#' reduced deviance is what makes each permutation a single fit.
#'
#' @param frames Named list of per-electrode data frames
#'   (`prepare_electrode_splits()$frames`).
#' @param full_formula,reduced_formula The two formulas of the LRT.
#' @param tested Term labels to residualise (see [smith_tested_terms()]).
#' @param family_per_electrode Family code(s).
#' @param weighted Use the reduced fit's working weights for the
#'   residualisation (default `TRUE`; equal weights for families whose
#'   working weights are constant, such as `NO` or log-link `GA`).
#' @param fit_engine `"gamlss"` (default) or `"native"`; see [native_engine].
#'   Under `"native"`, electrodes with a supported family get their reduced
#'   fit from the compiled routine and additionally carry the matrices the
#'   compiled permutation loop needs (`native = TRUE`, `y`, `Z`, `Tz`).
#'
#' @return A named list (per electrode) of lists with `ok`, `frame` (the
#'   electrode data plus the residualised columns), `tz_cols`,
#'   `full_formula` (`y ~ nuisance + tz columns`), `reduced_deviance`,
#'   `reduced_df`, `family` and `error`. An electrode whose reduced fit fails
#'   or does not converge is flagged `ok = FALSE` with a warning and enters
#'   every permutation with LRT 0, as in the observed map.
#'
#' @family Smith permutation
#' @export
prepare_smith_electrodes <- function(frames, full_formula, reduced_formula,
                                     tested, family_per_electrode,
                                     weighted = TRUE, fit_engine = "gamlss") {
  red_rhs <- as.character(reduced_formula)[3]
  prep_one <- function(e) {
    df  <- frames[[e]]
    fam <- get_family_for_electrode(e, family_per_electrode)
    native <- use_native(fit_engine, fam)
    tryCatch({
      if (native) {
        des <- native_design(reduced_formula, df)
        red <- native_fit_xy(des$y, des$X, fam)
        if (!isTRUE(red$converged)) stop("reduced model did not converge")
        w       <- if (weighted) red$mu_wt else NULL
        red_dev <- red$deviance
        red_df  <- red$df_fit
      } else {
        red <- gamlss::gamlss(reduced_formula, family = fam, data = df, trace = FALSE)
        if (!isTRUE(red$converged)) stop("reduced model did not converge")
        w       <- if (weighted) red$mu.wt else NULL
        red_dev <- stats::deviance(red)
        red_df  <- red$df.fit
      }
      if (!is.null(w) && length(w) != nrow(df)) w <- NULL
      Xz <- residualise_term_columns(full_formula, tested, df, weights = w)
      fr <- cbind(df, as.data.frame(Xz))
      # Every model variable lives in the frame, so the formula needs no
      # environment; a closure environment here would drag the reduced fit
      # into every worker payload.
      ff <- stats::as.formula(paste(
        as.character(full_formula)[2], "~", red_rhs, "+",
        paste(colnames(Xz), collapse = " + ")), env = baseenv())
      out <- list(ok = TRUE, frame = fr, tz_cols = colnames(Xz),
                  full_formula = ff, reduced_deviance = red_dev,
                  reduced_df = red_df, family = fam, error = NULL)
      if (native) {
        out$native <- TRUE
        out$y  <- des$y
        out$Z  <- unname(des$X)
        out$Tz <- matrix(as.numeric(Xz), nrow = nrow(Xz))
      }
      out
    }, error = function(err) {
      list(ok = FALSE, frame = df, tz_cols = character(0), full_formula = NULL,
           reduced_deviance = NA_real_, reduced_df = NA_real_,
           family = fam, error = conditionMessage(err))
    })
  }
  prep <- lapply(names(frames), prep_one)
  names(prep) <- names(frames)
  bad <- names(prep)[!vapply(prep, `[[`, logical(1), "ok")]
  if (length(bad) > 0) {
    warning(sprintf(
      "Smith reduced fit unusable at %d electrode(s) (%s); they enter every permutation with LRT = 0.",
      length(bad), paste(utils::head(bad, 10), collapse = ", ")), call. = FALSE)
  }
  prep
}

#' Permute the residualised columns between subjects
#'
#' Receiver `i` keeps its response and covariates and takes the residualised
#' design row of donor `perm[i]` at every electrode (one permutation shared
#' across electrodes). Electrodes flagged unusable are returned untouched.
#'
#' @param prep Output of [prepare_smith_electrodes()].
#' @param idx Per-electrode row index into the subject table
#'   (`prepare_electrode_splits()$idx`).
#' @param perm Integer permutation of the subject-table rows.
#' @param receiver_maps Optional precomputed lookup (internal).
#' @return Named list of per-electrode frames with the `smith_tz_*` columns
#'   permuted.
#' @family Smith permutation
#' @export
permute_frames_smith <- function(prep, idx, perm, receiver_maps = NULL) {
  if (is.null(receiver_maps)) {
    receiver_maps <- subject_receiver_maps(
      list(subj_tbl = data.frame(.n = seq_along(perm)), idx = idx))
  }
  out <- lapply(names(prep), function(e) {
    p <- prep[[e]]
    if (!isTRUE(p$ok)) return(p$frame)
    donor_row <- receiver_maps[[e]][perm[idx[[e]]]]
    f <- p$frame
    # Column-wise vector indexing: a data-frame row subset per electrode per
    # permutation is an order of magnitude slower.
    for (cc in p$tz_cols) f[[cc]] <- p$frame[[cc]][donor_row]
    f
  })
  names(out) <- names(prep)
  out
}

#' LRT map from prepared Smith frames
#'
#' Fits `y ~ nuisance + tz columns` at each requested electrode and returns
#' `G.dev(reduced, cached) - G.dev(full)`, floored at 0; `NA` where the full
#' fit fails or does not converge. Electrodes prepared with the native engine
#' are fitted natively.
#'
#' @param prep Output of [prepare_smith_electrodes()].
#' @param frames Frames to fit (observed `prep[[e]]$frame`, or the output of
#'   [permute_frames_smith()]).
#' @param electrodes Electrode IDs to evaluate.
#' @return Named numeric vector of LRT statistics.
#' @family Smith permutation
#' @export
smith_lrt_map <- function(prep, frames, electrodes) {
  out <- vapply(as.character(electrodes), function(e) {
    p <- prep[[e]]
    if (!isTRUE(p$ok)) return(NA_real_)
    if (isTRUE(p$native)) {
      Tz <- vapply(p$tz_cols, function(cc) as.numeric(frames[[e]][[cc]]),
                   numeric(nrow(p$Z)))
      nf <- native_fit_cpp(p$y, cbind(p$Z, matrix(Tz, nrow = nrow(p$Z))),
                           native_family_codes[[p$family]])
      if (!isTRUE(nf$converged)) return(NA_real_)
      return(max(p$reduced_deviance - nf$deviance, 0))
    }
    fit <- tryCatch(
      gamlss::gamlss(p$full_formula, family = p$family, data = frames[[e]],
                     trace = FALSE),
      error = function(err) NULL)
    if (is.null(fit) || !isTRUE(fit$converged)) return(NA_real_)
    max(p$reduced_deviance - stats::deviance(fit), 0)
  }, numeric(1))
  names(out) <- as.character(electrodes)
  out
}

#' Warn if the residualised observed LRT map disagrees with the package's
#' (internal)
#'
#' `span(Z, X_Z) = span(Z, X)`, so the two maps must agree up to GAMLSS's
#' convergence tolerance on the global deviance. A larger gap means the
#' tested term or the formulas were mis-specified.
#'
#' @param prep Output of [prepare_smith_electrodes()].
#' @param observed_lrt The package's observed LRT map (names = electrodes).
#' @param tol Absolute tolerance on the LRT.
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
check_smith_observed_identity <- function(prep, observed_lrt, tol = 0.05) {
  ok   <- names(prep)[vapply(prep, `[[`, logical(1), "ok")]
  if (length(ok) == 0) return(invisible(NULL))
  mine <- smith_lrt_map(prep, lapply(prep[ok], `[[`, "frame"), ok)
  ref  <- observed_lrt[ok]
  both <- !is.na(mine) & !is.na(ref)
  gap  <- abs(mine[both] - ref[both])
  bad  <- names(gap)[gap > tol]
  if (length(bad) > 0) {
    warning(sprintf(paste0(
      "Smith residualised observed LRT differs from the package LRT by more ",
      "than %g at %d electrode(s) (%s; max gap %.3g). The two parametrisations ",
      "span the same model, so this points at a mis-specified term or formula."),
      tol, length(bad), paste(utils::head(bad, 10), collapse = ", "), max(gap)),
      call. = FALSE)
  }
  invisible(NULL)
}

#' Run the Smith permutation null for one effect (internal)
#'
#' Shared engine of the correctors under `permutation_method = "smith"`.
#'
#' @inheritParams freedman_lane_null
#' @param full_formula,reduced_formula The two LRT formulas.
#' @param tested Tested term labels (see [smith_tested_terms()]).
#' @param observed_lrt The package's observed LRT map, for the identity check.
#' @param weighted Passed to [prepare_smith_electrodes()].
#' @return A list with `null_max_tfce` and, when requested, `null_tfce`.
#' @keywords internal
#' @noRd
smith_null <- function(splits, electrodes, full_formula, reduced_formula,
                       tested, family_per_electrode, observed_lrt, weighted,
                       strata, n_permutations, n_cores, seed, A, NNmatrix,
                       E, H, deltah, progress, verbose, return_null_tfce,
                       fit_engine = "gamlss") {
  receiver_maps <- subject_receiver_maps(splits)
  if (verbose) cat("    Fitting reduced models and residualising the tested columns (Smith)...\n")
  prep <- prepare_smith_electrodes(splits$frames, full_formula, reduced_formula,
                                   tested, family_per_electrode, weighted,
                                   fit_engine = fit_engine)
  check_smith_observed_identity(prep, observed_lrt)
  ok <- vapply(prep[as.character(electrodes)], `[[`, logical(1), "ok")

  perms <- draw_subject_permutation_matrix(nrow(splits$subj_tbl),
                                           n_permutations, seed = seed + 1L,
                                           strata = strata)

  # Every usable electrode native: the whole permutation loop runs in
  # compiled code. A mixed map goes through the general loop below, where
  # smith_lrt_map() picks the engine per electrode.
  all_native <- all(vapply(prep[as.character(electrodes)][ok],
                           function(p) isTRUE(p$native), logical(1)))
  if (identical(fit_engine, "native") && any(ok) && all_native) {
    return(smith_native_null(prep, splits, receiver_maps, electrodes, perms,
                             n_cores, A, NNmatrix, E, H, deltah, progress,
                             verbose, return_null_tfce))
  }
  subject_permutation_null(
    electrodes = electrodes, ok = ok, perms = perms,
    build_frames = function(perm) permute_frames_smith(prep, splits$idx, perm,
                                                       receiver_maps),
    lrt_fun = function(frames, elec) smith_lrt_map(prep, frames, elec),
    n_cores = n_cores, A = A, NNmatrix = NNmatrix, E = E, H = H,
    deltah = deltah, progress = progress, verbose = verbose,
    return_null_tfce = return_null_tfce, label = "Smith")
}

#' Smith permutation null in compiled code (internal)
#'
#' Used when every usable electrode is fitted by the native engine: each
#' worker receives the per-electrode matrices and its block of pre-drawn
#' permutations and returns the scalp-wide TFCE maxima. Same chunk layout and
#' the same pre-drawn permutations as `subject_permutation_null()`, so the
#' null depends on `seed` only.
#'
#' @param prep Output of [prepare_smith_electrodes()] with `fit_engine =
#'   "native"`.
#' @param splits,receiver_maps,electrodes,perms As in `smith_null()`.
#' @param n_cores,A,NNmatrix,E,H,deltah,progress,verbose,return_null_tfce As
#'   in [tfce_correct_one_effect()].
#' @return A list with `null_max_tfce` and, when requested, `null_tfce`.
#' @keywords internal
#' @noRd
smith_native_null <- function(prep, splits, receiver_maps, electrodes, perms,
                              n_cores, A, NNmatrix, E, H, deltah, progress,
                              verbose, return_null_tfce) {
  elec_keys <- as.character(electrodes)
  elecs <- lapply(elec_keys, function(e) {
    p <- prep[[e]]
    if (!isTRUE(p$ok)) return(list(ok = FALSE))
    list(ok = TRUE, y = p$y, Z = p$Z, Tz = p$Tz,
         fam = native_family_codes[[p$family]],
         reduced_deviance = p$reduced_deviance,
         idx = as.integer(splits$idx[[e]]),
         rmap = as.integer(receiver_maps[[e]]))
  })
  NNmatrix <- as.matrix(NNmatrix)
  nn1 <- as.integer(NNmatrix[, 1])
  nn2 <- as.integer(NNmatrix[, 2])
  A   <- as.numeric(A)
  n_permutations <- ncol(perms)

  base <- n_permutations %/% n_cores
  rem  <- n_permutations %%  n_cores
  chunk_sizes <- base + ifelse(seq_len(n_cores) <= rem, 1L, 0L)
  chunk_sizes <- chunk_sizes[chunk_sizes > 0]
  chunk_perms <- lapply(
    split(seq_len(n_permutations), rep(seq_along(chunk_sizes), chunk_sizes)),
    function(cols) perms[, cols, drop = FALSE])

  if (verbose) {
    cat(sprintf("    Running %d Smith permutations across %d cores (%s), native engine...\n",
                n_permutations, length(chunk_sizes),
                paste(chunk_sizes, collapse = "+")))
  }

  run_chunk <- function(pm) {
    r <- smith_null_cpp(elecs, pm, A, nn1, nn2, E, H, deltah,
                        return_null_tfce, FALSE)
    if (return_null_tfce) list(max = r$max, tfce = r$tfce) else r$max
  }
  # A single chunk needs no worker: the compiled loop is faster than the
  # round trip to another process.
  null_chunks <- if (length(chunk_perms) == 1L) {
    list(run_chunk(chunk_perms[[1]]))
  } else {
    furrr::future_map(chunk_perms, run_chunk,
                      .options  = furrr::furrr_options(seed = NULL),
                      .progress = progress)
  }
  collect_null_chunks(unname(null_chunks), electrodes, return_null_tfce)
}
