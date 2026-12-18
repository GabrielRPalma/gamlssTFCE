test_that("run_gamlss_tfce returns corrected p-values in [0,1]", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 6,
                                n_signal = 3, seed = 3)
  res <- run_gamlss_tfce(
    data = sim$data, response = "y",
    formula_rhs = "group + sex + age", effect = "group",
    family_per_electrode = "NO",           # skip family selection for speed
    NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 30, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)

  expect_length(res$pvalues, 6)
  expect_true(all(res$pvalues >= 0 & res$pvalues <= 1))
  expect_true(all(is.finite(res$observed_tfce)))
  expect_type(res$significant, "logical")
})

test_that("run_gamlss_tfce leaves gaics/wp_out_percentage/tail_residual NULL when family_per_electrode is supplied", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 6,
                                n_signal = 3, seed = 3)
  res <- run_gamlss_tfce(
    data = sim$data, response = "y",
    formula_rhs = "group + sex + age", effect = "group",
    family_per_electrode = "NO",           # skip family selection for speed
    NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 30, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)

  expect_null(res$gaics)
  expect_null(res$wp_out_percentage)
  expect_null(res$tail_residual)
})

test_that("run_gamlss_tfce exposes per-electrode gaics/wp_out_percentage/tail_residual", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 15, n_electrodes = 3,
                                n_signal = 1, seed = 12)
  res <- run_gamlss_tfce(
    data = sim$data, response = "y",
    formula_rhs = "group + sex + age", effect = "group",
    families = c("NO", "GA"),                 # real selection, small/fast pool
    NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 10, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)

  expect_length(res$gaics, length(res$electrodes))
  expect_length(res$wp_out_percentage, length(res$electrodes))
  expect_length(res$tail_residual, length(res$electrodes))
  expect_identical(names(res$gaics), as.character(res$electrodes))
  expect_identical(names(res$wp_out_percentage), as.character(res$electrodes))
  expect_identical(names(res$tail_residual), as.character(res$electrodes))
  expect_identical(names(res$gaics), names(res$family_per_electrode))
})

test_that("select_family_per_electrode(return_metrics = TRUE) matches the plain-vector call", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 15, n_electrodes = 3,
                                n_signal = 1, seed = 11)
  plain <- select_family_per_electrode(
    sim$data, "y", "group + sex + age",
    families = c("NO", "GA"), verbose = FALSE)
  rich <- select_family_per_electrode(
    sim$data, "y", "group + sex + age",
    families = c("NO", "GA"), verbose = FALSE, return_metrics = TRUE)

  expect_identical(names(rich), c("family_per_electrode", "gaics",
                                  "wp_out_percentage", "tail_residual"))
  expect_identical(rich$family_per_electrode, plain)
  expect_identical(names(rich$gaics), names(plain))
  expect_identical(names(rich$wp_out_percentage), names(plain))
  expect_identical(names(rich$tail_residual), names(plain))
  expect_true(all(is.finite(rich$gaics)))
  expect_true(all(rich$wp_out_percentage >= 0 & rich$wp_out_percentage <= 1))
  expect_true(all(rich$tail_residual >= 0 & rich$tail_residual <= 1))
})

test_that("family selection is identical under sequential and multisession plans", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 15, n_electrodes = 3,
                                n_signal = 1, seed = 11)

  expect_s3_class(future::plan(), "sequential")
  seq_res <- select_family_per_electrode(
    sim$data, "y", "group + sex + age",
    families = c("NO", "GA"), verbose = FALSE, return_metrics = TRUE)

  future::plan(future::multisession, workers = 2)
  on.exit(future::plan(future::sequential), add = TRUE)
  par_res <- select_family_per_electrode(
    sim$data, "y", "group + sex + age",
    families = c("NO", "GA"), verbose = FALSE, return_metrics = TRUE)

  expect_identical(seq_res, par_res)
})

test_that("run_hierarchical_tfce produces the expected effect names", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 5,
                                n_signal = 2, seed = 4)
  hres <- run_hierarchical_tfce(
    data = sim$data, response = "y",
    factor1 = "group", factor2 = "sex", covariate = "age",
    family_per_electrode = "NO",
    NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 20, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)

  expect_true(all(c("interaction", "group", "sex", "age") %in% names(hres)))
  expect_true(any(grepl("^group_for_sex_", names(hres))))
  expect_true(any(grepl("^sex_for_group_", names(hres))))
  expect_true(all(hres$group$pvalues >= 0 & hres$group$pvalues <= 1))
})
