make_raw_pvalue_toy <- function(seed = 21, n_subjects = 16, n_electrodes = 4) {
  simulate_scalp_dataset(n_subjects = n_subjects, n_electrodes = n_electrodes,
                         n_signal = 2, seed = seed)
}

test_that("run_gamlss_raw_pvalues (main effect) matches direct compare_gamlss_main_effect calls", {
  skip_on_cran()
  sim  <- make_raw_pvalue_toy()
  elec <- sort(unique(sim$data$electrode))

  res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = "group", family_per_electrode = "NO", verbose = FALSE)

  formula_obj <- y ~ group + sex + age
  for (e in elec) {
    sub <- dplyr::filter(sim$data, electrode == e)
    ref <- compare_gamlss_main_effect("NO", formula_obj, "group", sub, verbose = FALSE)
    key <- as.character(e)
    expect_equal(res$raw_pvalues[[key]], ref$p_value)
    expect_equal(res$LRT[[key]], ref$LRT)
    expect_equal(res$df[[key]], ref$df)
    expect_identical(res$converged[[key]],
                     isTRUE(ref$model_full_converged) && isTRUE(ref$model_reduced_converged))
  }
})

test_that("run_gamlss_raw_pvalues (interaction) matches direct test_gamlss_interaction calls", {
  skip_on_cran()
  sim  <- make_raw_pvalue_toy(seed = 22)
  elec <- sort(unique(sim$data$electrode))

  res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = c("group", "sex"), is_interaction = TRUE,
    family_per_electrode = "NO", verbose = FALSE)

  for (e in elec) {
    sub <- dplyr::filter(sim$data, electrode == e)
    ref <- test_gamlss_interaction("NO", "y ~ group + sex + age", "group", "sex", sub)
    key <- as.character(e)
    expect_equal(res$raw_pvalues[[key]], ref$p_value)
    expect_equal(res$LRT[[key]], ref$LRT)
    expect_equal(res$df[[key]], ref$df)
    expect_identical(res$model_with_interaction_converged[[key]],
                     isTRUE(ref$model_with_interaction$converged))
    expect_identical(res$model_no_interaction_converged[[key]],
                     isTRUE(ref$model_no_interaction$converged))
  }
})

test_that("run_gamlss_raw_pvalues leaves gaics/wp_out_percentage/tail_residual NULL when family_per_electrode is supplied", {
  skip_on_cran()
  sim  <- make_raw_pvalue_toy(seed = 23)
  elec <- sort(unique(sim$data$electrode))

  res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = "group", family_per_electrode = "NO", verbose = FALSE)

  expect_null(res$gaics)
  expect_null(res$wp_out_percentage)
  expect_null(res$tail_residual)
  expect_identical(res$family_per_electrode, "NO")
  expect_identical(res$electrodes, elec)
})

test_that("run_gamlss_raw_pvalues exposes per-electrode gaics/wp_out_percentage/tail_residual when selecting", {
  skip_on_cran()
  sim  <- make_raw_pvalue_toy(seed = 24, n_electrodes = 3)
  elec <- sort(unique(sim$data$electrode))

  res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = "group", families = c("NO", "GA"), verbose = FALSE)

  expect_length(res$gaics, length(elec))
  expect_length(res$wp_out_percentage, length(elec))
  expect_length(res$tail_residual, length(elec))
  expect_identical(names(res$gaics), as.character(elec))
  expect_identical(names(res$gaics), names(res$family_per_electrode))
  expect_identical(names(res$gaics), names(res$raw_pvalues))
})

test_that("run_gamlss_raw_pvalues NAs out a broken electrode without disturbing the others (main effect)", {
  skip_on_cran()
  sim  <- make_raw_pvalue_toy(seed = 25)
  elec <- sort(unique(sim$data$electrode))
  fake_elec <- max(elec) + 1L  # not present in sim$data -> empty-data fit failure

  res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = "group", family_per_electrode = "NO",
    electrodes = c(elec, fake_elec), verbose = FALSE)

  bad_key <- as.character(fake_elec)
  expect_true(is.na(res$raw_pvalues[[bad_key]]))
  expect_true(is.na(res$LRT[[bad_key]]))
  expect_true(is.na(res$df[[bad_key]]))
  expect_false(res$converged[[bad_key]])

  good_keys <- as.character(elec)
  expect_true(all(!is.na(res$raw_pvalues[good_keys])))
  expect_true(all(res$converged[good_keys]))
})

test_that("run_gamlss_raw_pvalues NAs out a broken electrode (interaction) instead of substituting LRT = 0", {
  skip_on_cran()
  sim  <- make_raw_pvalue_toy(seed = 26)
  elec <- sort(unique(sim$data$electrode))
  fake_elec <- max(elec) + 1L

  res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = c("group", "sex"), is_interaction = TRUE,
    family_per_electrode = "NO",
    electrodes = c(elec, fake_elec), verbose = FALSE)

  bad_key <- as.character(fake_elec)
  # Deliberately NOT compute_lrt_map_for_interaction()'s TFCE-only convention
  # of substituting LRT = 0 for a failed fit - that would silently imply p = 1
  # to a reader of raw diagnostics.
  expect_true(is.na(res$raw_pvalues[[bad_key]]))
  expect_true(is.na(res$LRT[[bad_key]]))
  expect_false(res$converged[[bad_key]])
})

test_that("raw_significant is exactly raw_pvalues < alpha, NA-safe", {
  skip_on_cran()
  sim  <- make_raw_pvalue_toy(seed = 27)
  elec <- sort(unique(sim$data$electrode))
  fake_elec <- max(elec) + 1L

  res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = "group", family_per_electrode = "NO", alpha = 0.1,
    electrodes = c(elec, fake_elec), verbose = FALSE)

  expected <- ifelse(res$converged, res$raw_pvalues < 0.1, NA)
  names(expected) <- names(res$raw_significant)
  expect_identical(res$raw_significant, expected)
})

test_that("run_gamlss_raw_pvalues is identical under sequential and multisession plans", {
  skip_on_cran()
  sim <- make_raw_pvalue_toy(seed = 28, n_electrodes = 3)

  expect_s3_class(future::plan(), "sequential")
  seq_res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = "group", families = c("NO", "GA"), verbose = FALSE)

  future::plan(future::multisession, workers = 2)
  on.exit(future::plan(future::sequential), add = TRUE)
  par_res <- run_gamlss_raw_pvalues(
    data = sim$data, response = "y", formula_rhs = "group + sex + age",
    effect = "group", families = c("NO", "GA"), verbose = FALSE)

  expect_identical(seq_res, par_res)
})
