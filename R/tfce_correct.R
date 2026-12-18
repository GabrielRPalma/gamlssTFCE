#' Create a multisession plan only if none is set (internal)
#'
#' If the current \pkg{future} plan is sequential, sets up a multisession plan
#' and returns a function that restores the previous plan; if a non-sequential
#' plan is already active (set by a caller or by the user), it is respected and
#' the returned restore function is a no-op. Lets the drivers spin the worker
#' pool up once per run instead of once per effect - the permutation results
#' are unaffected either way, because the RNG streams come from
#' `furrr_options(seed = )` and the chunk layout, not from the plan.
#'
#' @param workers Number of workers if a plan has to be created.
#' @return A zero-argument restore function for use with `on.exit()`.
#' @keywords internal
#' @noRd
ensure_parallel_plan <- function(workers) {
  if (inherits(future::plan(), "sequential")) {
    old_plan <- future::plan(future::multisession, workers = workers)
    function() future::plan(old_plan)
  } else {
    function() invisible(NULL)
  }
}

#' Apply TFCE correction to a single effect
#'
#' Given a pre-computed observed LRT map, runs a permutation null (refitting the
#' GAMLSS models inside the permutation loop, in parallel via \pkg{furrr}) and
#' returns FWER-corrected p-values. The observed LRT is **not** recomputed here;
#' that is the whole point of the observed-LRT shortcut.
#'
#' @section Permutation methods:
#' Three ways of generating the permutation null are available, selected by
#' `permutation_method`:
#' \describe{
#'   \item{`"smith"` (default)}{Residualised-regressor permutation (Winkler
#'     et al., 2014, "Smith"), see [smith_permutation]. The response and the
#'     nuisance covariates stay with their subjects; the tested design
#'     columns, residualised on the nuisance design with the reduced fit's
#'     working weights, are exchanged between subjects with one permutation
#'     shared by all electrodes. The reduced fit is cached, so each
#'     permutation costs one GAMLSS fit per electrode (as `"labels"`), while
#'     covariates correlated with the tested factor cannot leak into the
#'     null (as `"freedman_lane"`). The null depends on `seed` only, not on
#'     `n_cores`. Requires every subject at every electrode. `reduced_stats`
#'     is ignored; `permutation_scheme = "restricted"` and `within_strata`
#'     restrict the exchange to within strata.}
#'   \item{`"freedman_lane"`}{Freedman-Lane permutation on the
#'     quantile scale, see [freedman_lane]. The reduced (null) model is fitted
#'     once on the observed data, its PIT residuals (Dunn & Smyth, 1996) are
#'     exchanged between subjects, each subject's pseudo-response is rebuilt
#'     from its own null-model parameters and the donor's residual, and both
#'     models are refitted on the pseudo-response. The design labels are never
#'     touched, so nuisance covariates stay attached to their subjects, and an
#'     interaction is tested under "main effects present, no interaction". The
#'     null depends on `seed` only, not on `n_cores`. Requires every subject
#'     at every electrode. Under this method `reduced_stats` is ignored and
#'     `permutation_scheme` only matters for interactions, where
#'     `"restricted"` confines the residual exchange to within levels of
#'     `factor2_name`.}
#'   \item{`"labels"`}{The original scheme: the design labels are shuffled
#'     between subjects (`factor_to_test`, or for an interaction the
#'     `(factor_to_test, factor2_name)` pair under `"pair"` /
#'     `factor_to_test` within `factor2_name` under `"restricted"`) and the
#'     models are refitted on the relabelled data. The null depends on the
#'     `(seed, n_cores)` pair, because the RNG streams are laid out per
#'     worker chunk.}
#' }
#'
#' @section GAMLSS fits per permutation:
#' Under `"labels"`, for a **main effect** the reduced model is the full
#' model with every term mentioning `factor_to_test` dropped, and the
#' permutation shuffles only `factor_to_test`. The reduced model therefore
#' references no column that the permutation touches, so its fit is identical
#' in every permutation. It is fitted once up front by
#' [compute_reduced_fit_stats()] and reused, leaving one GAMLSS fit per
#' electrode per permutation instead of two.
#'
#' For an **interaction** this does not apply: the reduced model is the
#' no-interaction model `y ~ formula_rhs`, which contains both factors, and both
#' the `"pair"` and `"restricted"` schemes change at least one of them. That fit
#' genuinely varies with the permutation and is recomputed, so interaction tests
#' still cost two fits per electrode per permutation.
#'
#' Under `"freedman_lane"` the response itself changes in every permutation,
#' so both models are always refitted: two fits per electrode per permutation
#' for every kind of effect (about twice the cost of `"labels"` for a main
#' effect, the same cost for an interaction).
#'
#' Under `"smith"` the response and the nuisance columns never change, so the
#' reduced fit is cached for main effects *and* interactions: one fit per
#' electrode per permutation for every kind of effect.
#'
#' @param observed_lrt Named numeric vector (length = `length(electrodes)`). NAs
#'   are allowed and treated as 0 for TFCE.
#' @param data Long-format data frame used for the permutation refits.
#' @param electrodes Numeric vector of electrode IDs.
#' @param response_var Response column name.
#' @param formula_rhs RHS of the GAMLSS formula (e.g. `"group + sex + age"`).
#' @param factor_to_test Main-effect factor to permute/test (e.g. `"group"`).
#' @param family_per_electrode Single string or named vector of GAMLSS families.
#' @param NNmatrix,A Electrode topology (neighbour matrix and area weights).
#' @param is_interaction `TRUE` for an interaction test, `FALSE` for a main effect.
#' @param factor2_name Second factor (only when `is_interaction = TRUE`).
#' @param permutation_method `"smith"` (default), `"freedman_lane"` or
#'   `"labels"`; see the "Permutation methods" section.
#' @param smith_weighted Under `"smith"`, residualise the tested columns with
#'   the reduced fit's working weights (default `TRUE`); `FALSE` uses equal
#'   weights. Identical for families with constant working weights (`NO`,
#'   log-link `GA`).
#' @param fit_engine `"gamlss"` (default) or `"native"`. `"native"` fits the
#'   permutation models with the compiled routine described in
#'   [native_engine] wherever the family and formula allow it, which is much
#'   faster; statistics agree with `gamlss()` to about its convergence
#'   tolerance rather than bit for bit. `observed_lrt` (and `reduced_stats`,
#'   if supplied) should have been computed with the same engine.
#' @param permutation_scheme `"pair"` (default, interaction), `"restricted"`, or
#'   `"simple"` (unstratified shuffle of one factor, used for main effects).
#'   Selects how the labels are shuffled under `"labels"`; under `"smith"`
#'   and `"freedman_lane"` only `"restricted"` has an effect (interactions
#'   only).
#' @param within_strata Optional stratification for the main-effect
#'   permutation: labels (or, under `"smith"` / `"freedman_lane"`, the
#'   residualised columns / residuals) are exchanged only between subjects
#'   with the same value of this column.
#' @param n_permutations,E,H,deltah,seed,verbose Standard TFCE controls.
#' @param n_cores Number of parallel workers. If a non-sequential \pkg{future}
#'   plan is already active it is respected; otherwise a multisession plan is
#'   created for the duration of the call. Under `"labels"` it is also the
#'   number of permutation chunks and so takes part in the RNG layout (results
#'   are identical for a given `(seed, n_cores)`); under `"smith"` and
#'   `"freedman_lane"` it does not affect the result at all.
#' @param progress Show a \pkg{furrr} progress bar.
#' @param reduced_stats Optional pre-computed output of
#'   [compute_reduced_fit_stats()] for this data / formula / factor, letting a
#'   caller that already fitted the reduced models (e.g. for the observed LRT
#'   map) share them instead of refitting here. Only used by
#'   `permutation_method = "labels"` for main effects; ignored otherwise.
#'   Default `NULL` computes them internally as before.
#' @param return_null_tfce Logical (default `FALSE`). If `TRUE`, the full
#'   permuted TFCE statistics are kept and returned as the `null_tfce` matrix
#'   (one row per permutation, one column per electrode) in addition to the
#'   per-permutation maxima in `null_max_tfce`. The permutations themselves,
#'   the RNG stream, `null_max_tfce` and `pvalues` are identical whichever
#'   value is used; the flag only controls whether the per-electrode permuted
#'   maps are retained (at a memory cost of
#'   `n_permutations * length(electrodes)` doubles) instead of discarded after
#'   taking their maximum.
#'
#' @return A named list with the following components:
#'   \describe{
#'     \item{observed_lrt}{Named numeric vector (names = electrode IDs) of the
#'       observed likelihood-ratio statistics, exactly as supplied (`NA`s
#'       preserved).}
#'     \item{observed_tfce}{Named numeric vector of the TFCE-enhanced observed
#'       statistics (`NA` LRTs enter the enhancement as 0).}
#'     \item{pvalues}{Named numeric vector of FWER-corrected p-values. Each is
#'       `(#\{null_max_tfce >= observed_tfce\} + 1) / (n_permutations + 1)`,
#'       i.e. the position of the electrode's observed TFCE score within the
#'       permutation null distribution of the scalp-wide maximum.}
#'     \item{null_max_tfce}{Numeric vector of length `n_permutations`: the
#'       maximum TFCE score across electrodes in each permutation. This is the
#'       null distribution that the corrected `pvalues` are computed against.}
#'     \item{null_tfce}{Only present when `return_null_tfce = TRUE`: a numeric
#'       matrix of the permuted TFCE statistics with `n_permutations` rows and
#'       one named column per electrode, satisfying
#'       `null_max_tfce == apply(null_tfce, 1, max)`. Row order matches
#'       `null_max_tfce`.}
#'     \item{significant}{Named logical vector, `pvalues < 0.05`.}
#'     \item{permutation_method}{The method that produced the null,
#'       `"smith"`, `"freedman_lane"` or `"labels"`.}
#'   }
#'
#' @references
#' Winkler, A. M., Ridgway, G. R., Webster, M. A., Smith, S. M., & Nichols,
#'   T. E. (2014). Permutation inference for the general linear model.
#'   *NeuroImage*, 92, 381-397.
#'
#' Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of
#'   reported significance levels. *Journal of Business & Economic
#'   Statistics*, 1(4), 292-298.
#'
#' Dunn, P. K., & Smyth, G. K. (1996). Randomized quantile residuals.
#'   *Journal of Computational and Graphical Statistics*, 5(3), 236-244.
#'
#' @family TFCE correction
#' @seealso [run_gamlss_tfce()] for the user-facing wrapper that computes the
#'   observed LRT map and calls this function; [tfce_enhance()] for the TFCE
#'   kernel itself; [smith_permutation] and [freedman_lane] for the two
#'   residual-based permutation methods.
#'
#' @export
tfce_correct_one_effect <- function(observed_lrt, data, electrodes, response_var,
                                    formula_rhs, factor_to_test,
                                    family_per_electrode, NNmatrix, A,
                                    is_interaction = FALSE, factor2_name = NULL,
                                    permutation_method = c("smith", "freedman_lane", "labels"),
                                    permutation_scheme = c("pair", "restricted", "simple"),
                                    within_strata = NULL, n_permutations = 1000,
                                    n_cores = 8, E = 0.5, H = 2, deltah = 0.1,
                                    seed = 42, verbose = TRUE, progress = FALSE,
                                    reduced_stats = NULL,
                                    return_null_tfce = FALSE,
                                    smith_weighted = TRUE,
                                    fit_engine = c("gamlss", "native")) {

  permutation_method <- match.arg(permutation_method)
  permutation_scheme <- match.arg(permutation_scheme)
  fit_engine <- resolve_fit_engine(fit_engine, formula_rhs)

  factor_names <- unique(c(factor_to_test,
                           if (!is.null(factor2_name)) factor2_name,
                           if (!is.null(within_strata)) within_strata))
  assert_tfce_inputs(data, electrodes, response_var, factor_names,
                     family_per_electrode, check_aliasing = FALSE)

  observed_lrt <- stats::setNames(observed_lrt, as.character(electrodes))
  obs_lrt      <- observed_lrt
  obs_for_tfce <- obs_lrt
  obs_for_tfce[is.na(obs_for_tfce)] <- 0

  if (verbose) cat("    Computing observed TFCE scores...\n")
  obs_tfce <- get_tfce_scores(obs_for_tfce, A, NNmatrix, E, H, deltah)

  # Columns the permutation rewrites; everything else is carried over untouched.
  perm_cols <- if (is_interaction && permutation_scheme == "pair") {
    c(factor_to_test, factor2_name)
  } else {
    factor_to_test
  }

  # Split by electrode once, rather than once per electrode per permutation.
  splits   <- prepare_electrode_splits(data, electrodes)
  subj_tbl <- splits$subj_tbl

  restore_plan <- ensure_parallel_plan(min(n_cores, n_permutations))
  on.exit(restore_plan(), add = TRUE)

  # Strata for the residual-based schemes: residuals / residualised columns
  # are exchanged within strata only.
  strata <- if (is_interaction) {
    if (permutation_scheme == "restricted") subj_tbl[[factor2_name]] else NULL
  } else if (!is.null(within_strata)) {
    subj_tbl[[within_strata]]
  } else {
    NULL
  }

  if (permutation_method == "smith") {
    base_formula <- stats::as.formula(paste0(response_var, " ~ ", formula_rhs))
    if (is_interaction) {
      full_formula    <- stats::as.formula(paste0(
        response_var, " ~ ", formula_rhs, " + ", factor_to_test, "*", factor2_name))
      reduced_formula <- base_formula
    } else {
      full_formula    <- base_formula
      reduced_formula <- reduced_formula_dropping(full_formula, factor_to_test)
    }
    tested <- smith_tested_terms(full_formula, factor_to_test, factor2_name)
    null <- smith_null(
      splits, electrodes, full_formula, reduced_formula, tested,
      family_per_electrode, obs_lrt, smith_weighted, strata,
      n_permutations, n_cores, seed, A, NNmatrix,
      E, H, deltah, progress, verbose, return_null_tfce,
      fit_engine = fit_engine)
    return(finish_tfce_result(obs_lrt, obs_tfce, null, electrodes,
                              permutation_method, return_null_tfce))
  }

  if (permutation_method == "freedman_lane") {
    full_formula <- stats::as.formula(paste0(response_var, " ~ ", formula_rhs))
    null_formula <- if (is_interaction) {
      full_formula
    } else {
      reduced_formula_dropping(full_formula, factor_to_test)
    }
    lrt_fun <- if (is_interaction) {
      function(perm_frames, elec) {
        compute_lrt_map_for_interaction(
          NULL, elec, response_var, formula_rhs,
          factor_to_test, factor2_name, family_per_electrode,
          elec_frames = perm_frames, fit_engine = fit_engine)
      }
    } else {
      function(perm_frames, elec) {
        compute_lrt_map_for_effect(
          NULL, elec, response_var, formula_rhs,
          factor_to_test, family_per_electrode,
          reduced_stats = NULL, elec_frames = perm_frames,
          fit_engine = fit_engine)
      }
    }
    if (fit_engine == "native") {
      # The designs never change under Freedman-Lane; build them once.
      lrt_full <- if (is_interaction) {
        stats::as.formula(paste0(response_var, " ~ ", formula_rhs, " + ",
                                 factor_to_test, "*", factor2_name))
      } else {
        full_formula
      }
      fixed <- native_fixed_design_lrt(splits$frames, response_var, lrt_full,
                                       null_formula, family_per_electrode)
      if (!is.null(fixed)) lrt_fun <- fixed
    }
    null <- freedman_lane_null(
      splits, electrodes, response_var, null_formula, family_per_electrode,
      lrt_fun, strata, n_permutations, n_cores, seed, A, NNmatrix,
      E, H, deltah, progress, verbose, return_null_tfce,
      fit_engine = fit_engine)
    return(finish_tfce_result(obs_lrt, obs_tfce, null, electrodes,
                              permutation_method, return_null_tfce))
  }

  # ---- permutation_method == "labels" ----
  # The fast closures draw the same labels as the dplyr closures from
  # make_permute_fun()/make_pair_permute_fun(), seed for seed, but skip the
  # per-permutation validation (done once by assert_tfce_inputs() above) and
  # the join.
  permute_fun <- if (is_interaction && permutation_scheme == "pair") {
    make_fast_pair_permute_fun(factor_to_test, factor2_name)
  } else if (is_interaction) {
    make_fast_permute_fun(subj_tbl, factor_to_test, within_strata = factor2_name)
  } else {
    make_fast_permute_fun(subj_tbl, factor_to_test, within_strata)
  }

  # The reduced model is permutation-invariant for main effects only; see the
  # "GAMLSS fits per permutation" section above.
  reduced_stats <- if (is_interaction) {
    NULL
  } else if (!is.null(reduced_stats)) {
    reduced_stats
  } else {
    compute_reduced_fit_stats(data, electrodes, response_var, formula_rhs,
                              factor_to_test, family_per_electrode,
                              verbose = verbose, fit_engine = fit_engine)
  }

  base <- n_permutations %/% n_cores
  rem  <- n_permutations %%  n_cores
  chunk_sizes <- base + ifelse(seq_len(n_cores) <= rem, 1L, 0L)
  chunk_sizes <- chunk_sizes[chunk_sizes > 0]

  if (verbose) {
    cat(sprintf("    Running %d permutations across %d cores (%s)...\n",
                n_permutations, length(chunk_sizes), paste(chunk_sizes, collapse = "+")))
  }

  run_chunk <- function(n_in_chunk) {
    out <- numeric(n_in_chunk)
    tfce_rows <- if (return_null_tfce) {
      matrix(NA_real_, nrow = n_in_chunk, ncol = length(electrodes))
    } else {
      NULL
    }
    for (p in seq_len(n_in_chunk)) {
      # Permuting the subject-level table draws the same labels as permuting the
      # whole long frame, for a fraction of the work. The fast closure keeps the
      # subj_tbl row order, so no reordering is needed before the push-back.
      perm_subj   <- permute_fun(subj_tbl)
      perm_frames <- apply_perm_to_frames(splits$frames, splits$idx,
                                          perm_subj, perm_cols)

      perm_lrt <- if (is_interaction) {
        compute_lrt_map_for_interaction(
          NULL, electrodes, response_var, formula_rhs,
          factor_to_test, factor2_name, family_per_electrode,
          elec_frames = perm_frames, fit_engine = fit_engine)
      } else {
        compute_lrt_map_for_effect(
          NULL, electrodes, response_var, formula_rhs,
          factor_to_test, family_per_electrode,
          reduced_stats = reduced_stats, elec_frames = perm_frames,
          fit_engine = fit_engine)
      }
      perm_lrt[is.na(perm_lrt)] <- 0
      perm_tfce <- get_tfce_scores(perm_lrt, A, NNmatrix, E, H, deltah)
      if (return_null_tfce) tfce_rows[p, ] <- perm_tfce
      out[p]    <- max(perm_tfce, na.rm = TRUE)
    }
    if (return_null_tfce) list(max = out, tfce = tfce_rows) else out
  }

  null_chunks <- furrr::future_map(
    chunk_sizes, run_chunk,
    .options  = furrr::furrr_options(seed = seed),
    .progress = progress)

  null <- collect_null_chunks(null_chunks, electrodes, return_null_tfce)
  finish_tfce_result(obs_lrt, obs_tfce, null, electrodes,
                     permutation_method, return_null_tfce)
}

#' Gather the per-chunk permutation output (internal)
#'
#' @param null_chunks List returned by the `future_map()` over chunks: numeric
#'   vectors of maxima, or lists with `max` and `tfce` when the full permuted
#'   maps were kept.
#' @param electrodes Electrode IDs (column names of `null_tfce`).
#' @param return_null_tfce Whether the chunks carry the full maps.
#' @return A list with `null_max_tfce` and, if kept, `null_tfce`.
#' @keywords internal
#' @noRd
collect_null_chunks <- function(null_chunks, electrodes, return_null_tfce) {
  if (return_null_tfce) {
    null_max_tfce <- unlist(lapply(null_chunks, `[[`, "max"), use.names = FALSE)
    null_tfce     <- do.call(rbind, lapply(null_chunks, `[[`, "tfce"))
    dimnames(null_tfce) <- list(NULL, as.character(electrodes))
    list(null_max_tfce = null_max_tfce, null_tfce = null_tfce)
  } else {
    list(null_max_tfce = unlist(null_chunks, use.names = FALSE))
  }
}

#' Assemble the result list of a TFCE correction (internal)
#'
#' @param obs_lrt,obs_tfce Observed LRT and TFCE maps.
#' @param null List with `null_max_tfce` (and optionally `null_tfce`).
#' @param electrodes Electrode IDs.
#' @param permutation_method The method that produced `null`.
#' @param return_null_tfce Whether to attach `null_tfce`.
#' @return The result list documented in [tfce_correct_one_effect()].
#' @keywords internal
#' @noRd
finish_tfce_result <- function(obs_lrt, obs_tfce, null, electrodes,
                               permutation_method, return_null_tfce) {
  null_max_tfce <- null$null_max_tfce
  pvalues <- vapply(obs_tfce, function(s) {
    (sum(null_max_tfce >= s) + 1) / (length(null_max_tfce) + 1)
  }, FUN.VALUE = numeric(1))
  names(pvalues) <- as.character(electrodes)

  res <- list(observed_lrt  = obs_lrt,
              observed_tfce = obs_tfce,
              pvalues       = pvalues,
              null_max_tfce = null_max_tfce,
              significant   = pvalues < 0.05)
  # Appended (rather than always present as NULL) so the default return shape
  # is unchanged for callers that compare whole result lists.
  if (return_null_tfce) res$null_tfce <- null$null_tfce
  res$permutation_method <- permutation_method
  res
}

#' Apply TFCE correction to a post-hoc sub-group (split) effect
#'
#' Subsets the data to one level of `subset_factor`, shuffles `permute_factor`
#' inside that subset, and runs a permutation null using a simplified formula
#' (`permute_factor + covariate`). Used for the split (sub-group) effects of a
#' hierarchical analysis, such as "sex within controls" or "group within
#' females"; [run_hierarchical_tfce()] calls it for every level of each factor.
#'
#' @param observed_lrt Named numeric vector of observed LRTs (NA allowed).
#' @param data Full long-format data frame.
#' @param electrodes Numeric vector of electrode IDs.
#' @param response_var Response column name.
#' @param subset_factor Column used to subset the data (e.g. `"group"`).
#' @param subset_level Level of `subset_factor` to keep (e.g. `"control"`).
#' @param permute_factor Column shuffled inside the subset (e.g. `"sex"`).
#' @param family_per_electrode Single string or named vector of families.
#' @param NNmatrix,A Electrode topology.
#' @param covariate Optional covariate kept in the simplified formula (default `"age"`).
#' @param permutation_method `"smith"` (default), `"freedman_lane"` or
#'   `"labels"`, with the meaning documented in [tfce_correct_one_effect()].
#'   Under the residual-based methods the null model is `y ~ covariate` (or
#'   `y ~ 1`) fitted on the subset, and the residualised columns / PIT
#'   residuals are exchanged between the subjects of the subset.
#' @param smith_weighted,fit_engine See [tfce_correct_one_effect()].
#' @param n_permutations,n_cores,E,H,deltah,seed,verbose,progress Standard
#'   controls. Parallelism follows the same plan-reuse rule as
#'   [tfce_correct_one_effect()].
#' @param reduced_stats Optional pre-computed output of
#'   [compute_reduced_fit_stats()]. It must have been computed on the
#'   *subsetted* data (`subset_factor == subset_level`) with the simplified
#'   formula (`permute_factor + covariate`) that this function builds
#'   internally. Only used under `permutation_method = "labels"`. Default
#'   `NULL` computes it internally as before.
#' @param return_null_tfce Logical (default `FALSE`). If `TRUE`, also return
#'   the full permuted TFCE statistics as the `null_tfce` matrix — see
#'   [tfce_correct_one_effect()] for the exact semantics; they are identical
#'   here.
#'
#' @return A named list with `observed_lrt`, `observed_tfce`, `pvalues`,
#'   `null_max_tfce`, `significant`, `permutation_method` and (when
#'   `return_null_tfce = TRUE`) `null_tfce`, with the same structure and
#'   meaning as the return value of [tfce_correct_one_effect()].
#'
#' @family TFCE correction
#' @seealso [run_hierarchical_tfce()], which drives this function for every
#'   sub-group of a two-factor design.
#'
#' @export
tfce_correct_subgroup <- function(observed_lrt, data, electrodes, response_var,
                                  subset_factor, subset_level, permute_factor,
                                  family_per_electrode, NNmatrix, A,
                                  covariate = "age",
                                  permutation_method = c("smith", "freedman_lane", "labels"),
                                  n_permutations = 1000, n_cores = 8,
                                  E = 0.5, H = 2, deltah = 0.1, seed = 42,
                                  verbose = TRUE, progress = FALSE,
                                  reduced_stats = NULL,
                                  return_null_tfce = FALSE,
                                  smith_weighted = TRUE,
                                  fit_engine = c("gamlss", "native")) {
  permutation_method <- match.arg(permutation_method)
  sub_data <- dplyr::filter(data, !!rlang::sym(subset_factor) == subset_level)
  if (nrow(sub_data) == 0) {
    stop(sprintf("Subset %s == '%s' is empty.", subset_factor, subset_level))
  }
  if (length(unique(sub_data[[permute_factor]])) < 2) {
    stop(sprintf("After subsetting to %s == '%s', the permute factor '%s' has only one level.",
                 subset_factor, subset_level, permute_factor))
  }
  assert_tfce_inputs(sub_data, electrodes, response_var, permute_factor,
                     family_per_electrode, check_aliasing = FALSE)

  formula_rhs <- if (is.null(covariate) || covariate == "") {
    permute_factor
  } else {
    paste(permute_factor, "+", covariate)
  }
  fit_engine <- resolve_fit_engine(fit_engine, formula_rhs)

  observed_lrt <- stats::setNames(observed_lrt, as.character(electrodes))
  obs_lrt      <- observed_lrt
  obs_for_tfce <- obs_lrt
  obs_for_tfce[is.na(obs_for_tfce)] <- 0

  if (verbose) cat(sprintf("    [Sub-group %s==%s, testing %s] observed TFCE...\n",
                           subset_factor, subset_level, permute_factor))
  obs_tfce <- get_tfce_scores(obs_for_tfce, A, NNmatrix, E, H, deltah)

  splits   <- prepare_electrode_splits(sub_data, electrodes)
  subj_tbl <- splits$subj_tbl

  restore_plan <- ensure_parallel_plan(min(n_cores, n_permutations))
  on.exit(restore_plan(), add = TRUE)

  if (permutation_method == "smith") {
    full_formula    <- stats::as.formula(paste0(response_var, " ~ ", formula_rhs))
    reduced_formula <- reduced_formula_dropping(full_formula, permute_factor)
    tested <- smith_tested_terms(full_formula, permute_factor)
    null <- smith_null(
      splits, electrodes, full_formula, reduced_formula, tested,
      family_per_electrode, obs_lrt, smith_weighted, strata = NULL,
      n_permutations, n_cores, seed, A, NNmatrix,
      E, H, deltah, progress, verbose, return_null_tfce,
      fit_engine = fit_engine)
    return(finish_tfce_result(obs_lrt, obs_tfce, null, electrodes,
                              permutation_method, return_null_tfce))
  }

  if (permutation_method == "freedman_lane") {
    full_formula <- stats::as.formula(paste0(response_var, " ~ ", formula_rhs))
    null_formula <- reduced_formula_dropping(full_formula, permute_factor)
    lrt_fun <- function(perm_frames, elec) {
      compute_lrt_map_for_effect(
        NULL, elec, response_var, formula_rhs,
        permute_factor, family_per_electrode,
        reduced_stats = NULL, elec_frames = perm_frames,
        fit_engine = fit_engine)
    }
    if (fit_engine == "native") {
      fixed <- native_fixed_design_lrt(splits$frames, response_var, full_formula,
                                       null_formula, family_per_electrode)
      if (!is.null(fixed)) lrt_fun <- fixed
    }
    null <- freedman_lane_null(
      splits, electrodes, response_var, null_formula, family_per_electrode,
      lrt_fun, strata = NULL, n_permutations, n_cores, seed, A, NNmatrix,
      E, H, deltah, progress, verbose, return_null_tfce,
      fit_engine = fit_engine)
    return(finish_tfce_result(obs_lrt, obs_tfce, null, electrodes,
                              permutation_method, return_null_tfce))
  }

  # ---- permutation_method == "labels" ----
  # Same labels as make_permute_fun(permute_factor), seed for seed, minus the
  # per-permutation validation and join (see tfce_correct_one_effect).
  permute_fun <- make_fast_permute_fun(subj_tbl, permute_factor)

  # Reduced model here is `y ~ covariate` (or `y ~ 1`), which the shuffle of
  # `permute_factor` cannot touch - so it is fitted once and reused.
  if (is.null(reduced_stats)) {
    reduced_stats <- compute_reduced_fit_stats(
      sub_data, electrodes, response_var, formula_rhs,
      permute_factor, family_per_electrode, verbose = verbose,
      fit_engine = fit_engine)
  }

  base <- n_permutations %/% n_cores
  rem  <- n_permutations %%  n_cores
  chunk_sizes <- base + ifelse(seq_len(n_cores) <= rem, 1L, 0L)
  chunk_sizes <- chunk_sizes[chunk_sizes > 0]

  if (verbose) {
    cat(sprintf("    Running %d permutations across %d cores (%s)...\n",
                n_permutations, length(chunk_sizes), paste(chunk_sizes, collapse = "+")))
  }

  run_chunk <- function(n_in_chunk) {
    out <- numeric(n_in_chunk)
    tfce_rows <- if (return_null_tfce) {
      matrix(NA_real_, nrow = n_in_chunk, ncol = length(electrodes))
    } else {
      NULL
    }
    for (p in seq_len(n_in_chunk)) {
      perm_subj   <- permute_fun(subj_tbl)
      perm_frames <- apply_perm_to_frames(splits$frames, splits$idx,
                                          perm_subj, permute_factor)

      perm_lrt <- compute_lrt_map_for_effect(
        NULL, electrodes, response_var, formula_rhs,
        permute_factor, family_per_electrode,
        reduced_stats = reduced_stats, elec_frames = perm_frames,
        fit_engine = fit_engine)
      perm_lrt[is.na(perm_lrt)] <- 0
      perm_tfce <- get_tfce_scores(perm_lrt, A, NNmatrix, E, H, deltah)
      if (return_null_tfce) tfce_rows[p, ] <- perm_tfce
      out[p]    <- max(perm_tfce, na.rm = TRUE)
    }
    if (return_null_tfce) list(max = out, tfce = tfce_rows) else out
  }

  null_chunks <- furrr::future_map(
    chunk_sizes, run_chunk,
    .options  = furrr::furrr_options(seed = seed),
    .progress = progress)

  null <- collect_null_chunks(null_chunks, electrodes, return_null_tfce)
  finish_tfce_result(obs_lrt, obs_tfce, null, electrodes,
                     permutation_method, return_null_tfce)
}
