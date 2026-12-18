#' Permute a subject-level factor in long-format EEG data
#'
#' Shuffles a subject-constant factor once per subject and maps the shuffled
#' label consistently across all of that subject's electrode rows, preserving
#' the electrode-level structure. This is the exchangeability unit of the
#' package's permutation tests: labels move between subjects, never between a
#' subject's own electrode rows. Optionally permutes within strata (each
#' stratum's labels are shuffled among the subjects of that stratum only).
#' Errors if `factor_name` is not subject-constant.
#'
#' @param data Long-format data frame (one row per subject x electrode).
#' @param factor_name Name of the column to permute.
#' @param within_strata Optional stratification column.
#'
#' @return A data frame with the same rows as `data` but with `factor_name`
#'   carrying the permuted labels.
#'
#' @family permutation utilities
#'
#' @examples
#' d <- data.frame(subject   = rep(1:4, each = 2),
#'                 electrode = rep(1:2, times = 4),
#'                 group     = rep(c("a", "a", "b", "b"), each = 2),
#'                 y         = rnorm(8))
#' permute_subject_level_labels(d, "group")
#'
#' @export
permute_subject_level_labels <- function(data, factor_name, within_strata = NULL) {
  cols <- c("subject", factor_name)
  if (!is.null(within_strata)) cols <- c(cols, within_strata)

  per_subj <- dplyr::distinct(dplyr::select(data, dplyr::all_of(cols)))
  n_labels <- dplyr::pull(dplyr::count(per_subj, subject), n)
  if (any(n_labels > 1)) {
    stop(sprintf("Factor '%s' is not subject-constant (%d subjects have multiple labels).",
                 factor_name, sum(n_labels > 1)))
  }

  subj_info <- dplyr::select(dplyr::distinct(data, subject, .keep_all = TRUE),
                             dplyr::all_of(cols))

  if (is.null(within_strata)) {
    subj_info[[factor_name]] <- sample(subj_info[[factor_name]])
  } else {
    subj_info <- dplyr::ungroup(dplyr::mutate(
      dplyr::group_by(subj_info, !!rlang::sym(within_strata)),
      !!factor_name := sample(!!rlang::sym(factor_name))))
  }

  dplyr::left_join(
    dplyr::select(data, -dplyr::all_of(factor_name)),
    dplyr::select(subj_info, subject, dplyr::all_of(factor_name)),
    by = "subject"
  )
}

#' Build a subject-level permutation closure
#'
#' Returns a function `(data) -> permuted_data` that shuffles `factor_name` at
#' the subject level (optionally within strata), by calling
#' [permute_subject_level_labels()]. Used to package a permutation scheme as a
#' single argument.
#'
#' @param factor_name Column to permute.
#' @param within_strata Optional stratification column.
#' @return A one-argument closure that permutes a long-format data frame.
#' @family permutation utilities
#' @export
make_permute_fun <- function(factor_name, within_strata = NULL) {
  function(data) permute_subject_level_labels(data, factor_name, within_strata)
}

#' Build a joint-pair permutation closure (for interaction tests)
#'
#' Returns a function that moves each subject's `(factor1, factor2)` pair to
#' another subject as a unit. The joint distribution of the label pairs across
#' subjects - and hence each marginal - is preserved exactly.
#'
#' Note that this preserves the *label* distributions, not the effects: because
#' the pair is reassigned to a different subject, each factor's association with
#' the response is broken along with the interaction. Consequently the
#' no-interaction model `y ~ factor1 + factor2 + ...` is **not** invariant under
#' this scheme, which is why interaction permutations cannot reuse a
#' pre-computed reduced fit the way main-effect permutations can (see
#' [compute_reduced_fit_stats()]).
#'
#' @param factor1_name,factor2_name Column names of the two factors.
#' @return A one-argument closure `(data) -> permuted_data` that reassigns
#'   the label pairs between subjects.
#' @family permutation utilities
#' @export
make_pair_permute_fun <- function(factor1_name, factor2_name) {
  function(data) {
    subj_info <- dplyr::select(
      dplyr::distinct(data, subject, .keep_all = TRUE),
      dplyr::all_of(c("subject", factor1_name, factor2_name)))
    idx <- sample(seq_len(nrow(subj_info)))
    subj_info[[factor1_name]] <- subj_info[[factor1_name]][idx]
    subj_info[[factor2_name]] <- subj_info[[factor2_name]][idx]
    dplyr::left_join(
      dplyr::select(data, -dplyr::all_of(c(factor1_name, factor2_name))),
      subj_info, by = "subject")
  }
}

#' Fast subject-level permutation closure (internal)
#'
#' Drop-in replacement for [make_permute_fun()] inside the permutation loop,
#' for callers that (a) feed the closure the one-row-per-subject table from
#' [prepare_electrode_splits()] and (b) have already validated
#' subject-constancy via [assert_tfce_inputs()]. Validation, `distinct()` and
#' the `left_join` are then per-permutation no-ops, so the closure does only
#' the label shuffle.
#'
#' Draw-for-draw RNG equivalence with the dplyr closure: `sample(x)` consumes
#' the stream exactly like `x[sample.int(length(x))]`, and a grouped
#' `mutate(sample(...))` draws per group in group order, which is the order
#' `dplyr::group_rows()` returns. Rows come back in `subj_tbl` order, so no
#' reordering is needed afterwards.
#'
#' @param subj_tbl One-row-per-subject table from
#'   [prepare_electrode_splits()]; used to precompute the strata indices.
#' @param factor_name Column to permute.
#' @param within_strata Optional stratification column.
#' @return A closure `(subj_tbl) -> subj_tbl` with `factor_name` shuffled.
#' @keywords internal
#' @noRd
make_fast_permute_fun <- function(subj_tbl, factor_name, within_strata = NULL) {
  if (is.null(within_strata)) {
    function(si) {
      si[[factor_name]] <- si[[factor_name]][sample.int(nrow(si))]
      si
    }
  } else {
    gidx <- dplyr::group_rows(dplyr::group_by(subj_tbl,
                                              !!rlang::sym(within_strata)))
    function(si) {
      g <- si[[factor_name]]
      for (rows in gidx) g[rows] <- g[rows][sample.int(length(rows))]
      si[[factor_name]] <- g
      si
    }
  }
}

#' Fast joint-pair permutation closure (internal)
#'
#' Drop-in replacement for [make_pair_permute_fun()] under the same conditions
#' as `make_fast_permute_fun()`. `sample(seq_len(n))` and `sample.int(n)`
#' consume the RNG stream identically, so the draws match the dplyr closure.
#'
#' @param factor1_name,factor2_name Column names of the two factors.
#' @return A closure `(subj_tbl) -> subj_tbl` with the pair shuffled.
#' @keywords internal
#' @noRd
make_fast_pair_permute_fun <- function(factor1_name, factor2_name) {
  function(si) {
    idx <- sample.int(nrow(si))
    si[[factor1_name]] <- si[[factor1_name]][idx]
    si[[factor2_name]] <- si[[factor2_name]][idx]
    si
  }
}

#' Split the data by electrode once, ahead of a permutation loop
#'
#' The permutation runners used to permute the whole long data frame and then
#' scan it once per electrode, on every permutation. Both costs are avoidable:
#' the electrode split never changes, and the permutation only ever rewrites a
#' couple of subject-level columns.
#'
#' This returns the pieces needed to do it the cheap way: the subject-level table
#' to hand to a permutation closure (instead of the full long frame), the
#' per-electrode frames, and, for each frame, the row index into the subject-level
#' table. Feeding a closure the subject-level table draws the identical
#' `sample()` sequence, because `distinct(subject, .keep_all = TRUE)` yields the
#' same subjects in the same first-occurrence order either way - so permutations
#' are unchanged, seed for seed.
#'
#' @param data Long-format data frame.
#' @param electrodes Numeric vector of electrode IDs.
#'
#' @return A list with:
#'   \describe{
#'     \item{subj_tbl}{One-row-per-subject table (first occurrence of each
#'       subject), the input for the permutation closures.}
#'     \item{frames}{Per-electrode data frames, named by electrode ID.}
#'     \item{idx}{For each frame, the row index of each of its rows in
#'       `subj_tbl`, named by electrode ID; consumed by
#'       [apply_perm_to_frames()].}
#'   }
#'
#' @family permutation utilities
#'
#' @export
prepare_electrode_splits <- function(data, electrodes) {
  subj_tbl <- dplyr::distinct(data, subject, .keep_all = TRUE)

  frames <- lapply(electrodes, function(e) dplyr::filter(data, electrode == e))
  names(frames) <- as.character(electrodes)

  idx <- lapply(frames, function(df) match(df$subject, subj_tbl$subject))

  list(subj_tbl = subj_tbl, frames = frames, idx = idx)
}

#' Push permuted subject-level labels back onto the per-electrode frames
#'
#' Companion to [prepare_electrode_splits()]. Exported because the permutation
#' loop calls it inside \pkg{furrr} workers, which resolve it through the package
#' namespace.
#'
#' @param frames Per-electrode data frames from [prepare_electrode_splits()].
#' @param idx Matching row indices into `perm_subj`.
#' @param perm_subj Subject-level table with the permuted labels, in the same row
#'   order as the `subj_tbl` that `idx` was built against.
#' @param perm_cols Character vector of the columns the permutation rewrote.
#'
#' @return `frames` with the `perm_cols` columns replaced by the permuted
#'   labels; everything else is untouched.
#'
#' @family permutation utilities
#'
#' @export
apply_perm_to_frames <- function(frames, idx, perm_subj, perm_cols) {
  Map(function(df, i) {
    for (cc in perm_cols) df[[cc]] <- perm_subj[[cc]][i]
    df
  }, frames, idx)
}

#' Pre-flight assertions for the TFCE pipeline
#'
#' Validates the assumptions the permutation machinery relies on before any
#' model is fitted: all required columns are present, every model variable
#' takes at least two distinct values (a constant factor makes every GAMLSS
#' fit fail with a "contrasts" error and would otherwise surface as `NA`
#' statistics or a cryptic `object 'NA' not found`), every permuted factor is
#' subject-constant (a prerequisite for subject-level permutation), no
#' `(subject, electrode)` cell has more than one row, and
#' `family_per_electrode` covers every requested electrode. Optionally warns
#' when two categorical model terms are perfectly confounded at the subject
#' level (e.g. `group` identical to `sex`), because the effect of one given
#' the other is then not identifiable and its likelihood-ratio statistic is
#' 0 at every electrode. Called once per run by the TFCE drivers; a clear
#' error here is much cheaper than a cryptic failure inside the permutation
#' loop.
#'
#' @param data Long-format data frame.
#' @param electrodes Numeric vector of electrode IDs.
#' @param response_var Response column name.
#' @param factor_names Character vector of the factor columns the permutation
#'   touches (tested factor, second factor, strata). These must be
#'   subject-constant.
#' @param family_per_electrode Single string or named vector of GAMLSS
#'   families, or `NULL` to skip the coverage check (before family selection).
#' @param formula_rhs Optional right-hand side of the model formula. When
#'   supplied, every variable it references is also checked for presence and
#'   for having at least two distinct values, and takes part in the aliasing
#'   check.
#' @param check_aliasing Logical (default `TRUE`): warn about perfectly
#'   confounded categorical model terms. The drivers run this check once;
#'   the correctors pass `FALSE` to avoid repeating the warning.
#'
#' @return `invisible(TRUE)` if all checks pass, otherwise an error describing
#'   the first violated assumption is raised.
#' @family permutation utilities
#' @export
assert_tfce_inputs <- function(data, electrodes, response_var,
                               factor_names, family_per_electrode = NULL,
                               formula_rhs = NULL, check_aliasing = TRUE) {
  model_vars <- factor_names
  if (!is.null(formula_rhs) && nzchar(formula_rhs)) {
    model_vars <- c(model_vars,
                    all.vars(stats::as.formula(paste("~", formula_rhs))))
  }
  model_vars <- unique(model_vars)

  needed <- c("subject", "electrode", response_var, model_vars)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing columns in data: ", paste(missing_cols, collapse = ", "))
  }

  # A model term with a single value cannot be fitted: gamlss() throws
  # "contrasts can be applied only to factors with 2 or more levels" for a
  # one-level factor, and a constant numeric is aliased with the intercept.
  for (v in model_vars) {
    vals <- unique(data[[v]][!is.na(data[[v]])])
    if (length(vals) < 2) {
      stop(sprintf(paste0(
        "Model variable '%s' takes a single value (%s) across all rows, so no ",
        "GAMLSS model containing it can be fitted. Drop it from `formula_rhs` ",
        "(and from `effect`) or use data in which it varies."),
        v, if (length(vals) == 1) paste0("'", vals, "'") else "all NA"))
    }
  }

  for (f in factor_names) {
    per_subj <- dplyr::distinct(dplyr::select(data, subject, !!rlang::sym(f)))
    n_labels <- dplyr::pull(dplyr::count(per_subj, subject), n)
    if (any(n_labels > 1)) {
      stop(sprintf("Factor '%s' is not subject-constant: %d subjects have multiple labels.",
                   f, sum(n_labels > 1)))
    }
  }

  dup_check <- dplyr::filter(dplyr::count(data, subject, electrode), n > 1)
  if (nrow(dup_check) > 0) {
    stop(sprintf("Data has %d (subject, electrode) cells with more than one row.",
                 nrow(dup_check)))
  }

  if (!is.null(family_per_electrode) &&
      !(is.character(family_per_electrode) && length(family_per_electrode) == 1)) {
    fpe <- stats::setNames(family_per_electrode, as.character(electrodes))
    miss <- setdiff(as.character(electrodes), names(fpe))
    if (length(miss) > 0) {
      stop(sprintf("family_per_electrode missing %d electrodes: %s",
                   length(miss), paste(utils::head(miss, 10), collapse = ", ")))
    }
  }

  if (check_aliasing) warn_confounded_terms(data, model_vars)
  invisible(TRUE)
}

#' Is a column categorical for the purposes of the pipeline? (internal)
#'
#' Factors, characters and logicals are categorical; a numeric column counts
#' as categorical when it has at most `max_levels` distinct values (e.g. sex
#' coded 0/1), so that a continuous covariate such as age is never treated
#' as a grouping variable.
#'
#' @param x A vector.
#' @param max_levels Maximum number of distinct values for a numeric column
#'   to count as categorical.
#' @return Logical scalar.
#' @keywords internal
#' @noRd
is_categorical_column <- function(x, max_levels = 10) {
  !is.numeric(x) || length(unique(x[!is.na(x)])) <= max_levels
}

#' Warn about perfectly confounded categorical model terms (internal)
#'
#' For every pair of categorical model variables, checks at the subject level
#' whether one is constant within every level of the other. If so, the effect
#' of the dependent term given the other is not identifiable: gamlss drops
#' the aliased column, and the main-effect likelihood-ratio statistic of that
#' term is 0 everywhere. One warning per confounded pair.
#'
#' @param data Long-format data frame.
#' @param model_vars Character vector of model variable names.
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
warn_confounded_terms <- function(data, model_vars) {
  cat_vars <- model_vars[vapply(model_vars, function(v) {
    is_categorical_column(data[[v]])
  }, logical(1))]
  if (length(cat_vars) < 2) return(invisible(NULL))

  subj_tbl <- dplyr::distinct(data, subject, .keep_all = TRUE)
  is_function_of <- function(b, a) {
    n_b_within_a <- tapply(subj_tbl[[b]], subj_tbl[[a]],
                           function(v) length(unique(v[!is.na(v)])))
    all(n_b_within_a <= 1)
  }
  pairs <- utils::combn(cat_vars, 2, simplify = FALSE)
  for (pr in pairs) {
    a <- pr[1]; b <- pr[2]
    b_of_a <- is_function_of(b, a)
    a_of_b <- is_function_of(a, b)
    if (b_of_a && a_of_b) {
      warning(sprintf(paste0(
        "Model terms '%s' and '%s' are identical up to relabelling at the ",
        "subject level: neither main effect is identifiable given the other, ",
        "and their likelihood-ratio statistics will be 0 at every electrode."),
        a, b), call. = FALSE)
    } else if (b_of_a || a_of_b) {
      dep <- if (b_of_a) b else a
      ind <- if (b_of_a) a else b
      warning(sprintf(paste0(
        "Model term '%s' is constant within every level of '%s' (perfectly ",
        "confounded): the effect of '%s' given '%s' is not identifiable and ",
        "its likelihood-ratio statistic will be 0 at every electrode."),
        dep, ind, dep, ind), call. = FALSE)
    }
  }
  invisible(NULL)
}
