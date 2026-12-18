# The interaction fast path (formulas built once per map, gamlss objects kept
# out of the hot loop) must be bit-identical to the original per-electrode
# test_gamlss_interaction() route, kept verbatim below as the reference.

legacy_compute_lrt_map_for_interaction <- function(data, electrodes, response_var,
                                                   formula_rhs, factor1_name,
                                                   factor2_name, family_per_electrode,
                                                   require_convergence = TRUE,
                                                   verbose = FALSE,
                                                   elec_frames = NULL) {
  formula_str <- paste0(response_var, " ~ ", formula_rhs)
  failed  <- integer(0)
  nonconv <- integer(0)

  lrt_map <- vapply(electrodes, function(elec) {
    filtered <- if (is.null(elec_frames)) {
      dplyr::filter(data, electrode == elec)
    } else {
      elec_frames[[as.character(elec)]]
    }
    family <- get_family_for_electrode(elec, family_per_electrode)

    tryCatch({
      result <- test_gamlss_interaction(
        family = family, formula = formula_str,
        factor1_name = factor1_name, factor2_name = factor2_name,
        data = filtered, verbose = FALSE)
      conv_full <- isTRUE(result$model_with_interaction$converged)
      conv_red  <- isTRUE(result$model_no_interaction$converged)
      if (require_convergence && (!conv_full || !conv_red)) {
        nonconv <<- c(nonconv, elec)
        0
      } else {
        max(0, result$LRT)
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

test_that("interaction_lrt_stats matches test_gamlss_interaction scalar for scalar", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 3,
                                n_signal = 1, seed = 4)
  d1  <- dplyr::filter(sim$data, electrode == 1)

  ref <- test_gamlss_interaction("NO", "y ~ group + sex + age",
                                 "group", "sex", d1)

  parts <- strsplit("y ~ group + sex + age", "~")[[1]]
  int_f <- stats::as.formula(paste(trimws(parts[1]), "~", trimws(parts[2]),
                                   "+", paste0("group", "*", "sex")))
  st <- interaction_lrt_stats("NO", int_f,
                              stats::as.formula("y ~ group + sex + age"), d1)

  expect_identical(st$LRT,     ref$LRT)
  expect_identical(st$df,      ref$df)
  expect_identical(st$p_value, ref$p_value)
  expect_identical(st$conv_with, isTRUE(ref$model_with_interaction$converged))
  expect_identical(st$conv_no,   isTRUE(ref$model_no_interaction$converged))
  # The hot path must not carry the fitted models around.
  expect_null(st$fit_with)
  expect_null(st$fit_no)
})

test_that("compute_lrt_map_for_interaction is identical to the legacy route", {
  skip_on_cran()
  sim  <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 4,
                                 n_signal = 2, seed = 4)
  elec <- sort(unique(sim$data$electrode))

  expect_identical(
    compute_lrt_map_for_interaction(sim$data, elec, "y", "group + sex + age",
                                    "group", "sex", "NO"),
    legacy_compute_lrt_map_for_interaction(sim$data, elec, "y",
                                           "group + sex + age",
                                           "group", "sex", "NO"))

  # Same through the pre-split frames route the permutation loop uses.
  splits <- prepare_electrode_splits(sim$data, elec)
  set.seed(11)
  perm <- make_fast_pair_permute_fun("group", "sex")(splits$subj_tbl)
  frames <- apply_perm_to_frames(splits$frames, splits$idx, perm,
                                 c("group", "sex"))
  expect_identical(
    compute_lrt_map_for_interaction(NULL, elec, "y", "group + sex + age",
                                    "group", "sex", "NO",
                                    elec_frames = frames),
    legacy_compute_lrt_map_for_interaction(NULL, elec, "y", "group + sex + age",
                                           "group", "sex", "NO",
                                           elec_frames = frames))
})
