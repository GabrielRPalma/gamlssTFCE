# return_null_tfce: the opt-in return of the full permuted TFCE statistics.
# The flag must be purely additive: same permutations, same RNG stream, same
# null_max_tfce and pvalues, with the per-electrode permuted maps retained
# instead of discarded after taking their maximum.

test_that("run_gamlss_tfce omits null_tfce by default", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 6,
                                n_signal = 3, seed = 3)
  res <- run_gamlss_tfce(
    data = sim$data, response = "y",
    formula_rhs = "group + sex + age", effect = "group",
    family_per_electrode = "NO",
    NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 30, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)

  expect_false("null_tfce" %in% names(res))
  expect_length(res$null_max_tfce, 30)
})

test_that("run_gamlss_tfce(return_null_tfce = TRUE) returns the permuted TFCE matrix", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 6,
                                n_signal = 3, seed = 3)

  args <- list(
    data = sim$data, response = "y",
    formula_rhs = "group + sex + age", effect = "group",
    family_per_electrode = "NO",
    NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 30, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)

  res_off <- do.call(run_gamlss_tfce, args)
  res_on  <- do.call(run_gamlss_tfce, c(args, list(return_null_tfce = TRUE)))

  # Shape: one row per permutation, one named column per electrode.
  expect_true(is.matrix(res_on$null_tfce))
  expect_identical(dim(res_on$null_tfce), c(30L, 6L))
  expect_identical(colnames(res_on$null_tfce),
                   as.character(res_on$electrodes))
  expect_true(all(is.finite(res_on$null_tfce)))

  # The row-wise maxima are exactly the null distribution of the p-values.
  expect_identical(unname(apply(res_on$null_tfce, 1, max)),
                   res_on$null_max_tfce)

  # The flag is purely additive: everything else is byte-identical.
  expect_identical(res_on$null_max_tfce, res_off$null_max_tfce)
  expect_identical(res_on$pvalues,       res_off$pvalues)
  expect_identical(res_on$observed_lrt,  res_off$observed_lrt)
  expect_identical(res_on$observed_tfce, res_off$observed_tfce)
  expect_identical(res_on$significant,   res_off$significant)
})

test_that("tfce_correct_subgroup(return_null_tfce = TRUE) matches its null_max_tfce", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 5,
                                n_signal = 2, seed = 5)
  obs <- compute_lrt_map_for_effect(
    dplyr::filter(sim$data, sex == 0), sim$electrodes, "y",
    "group + age", "group", "NO")

  args <- list(
    observed_lrt = obs, data = sim$data, electrodes = sim$electrodes,
    response_var = "y", subset_factor = "sex", subset_level = "0",
    permute_factor = "group", family_per_electrode = "NO",
    NNmatrix = sim$NNmatrix, A = sim$A, covariate = "age",
    n_permutations = 20, n_cores = 2, seed = 42, verbose = FALSE)

  res_off <- do.call(tfce_correct_subgroup, args)
  res_on  <- do.call(tfce_correct_subgroup,
                     c(args, list(return_null_tfce = TRUE)))

  expect_false("null_tfce" %in% names(res_off))
  expect_identical(dim(res_on$null_tfce), c(20L, 5L))
  expect_identical(unname(apply(res_on$null_tfce, 1, max)),
                   res_on$null_max_tfce)
  expect_identical(res_on$null_max_tfce, res_off$null_max_tfce)
  expect_identical(res_on$pvalues,       res_off$pvalues)
})

test_that("run_hierarchical_tfce threads return_null_tfce to every effect", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 4,
                                n_signal = 2, seed = 4)
  hres <- run_hierarchical_tfce(
    data = sim$data, response = "y",
    factor1 = "group", factor2 = "sex", covariate = "age",
    family_per_electrode = "NO",
    NNmatrix = sim$NNmatrix, A = sim$A,
    return_null_tfce = TRUE,
    cfg = tfce_config(list(n_permutations = 10, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)

  effects <- setdiff(names(hres), ".meta")
  for (nm in effects) {
    expect_true(is.matrix(hres[[nm]]$null_tfce), info = nm)
    expect_identical(dim(hres[[nm]]$null_tfce), c(10L, 4L), info = nm)
    expect_identical(unname(apply(hres[[nm]]$null_tfce, 1, max)),
                     hres[[nm]]$null_max_tfce, info = nm)
  }
})
