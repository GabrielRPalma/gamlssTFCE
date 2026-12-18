# The corrector must produce the identical null distribution whether it
# creates its own multisession plan (sequential state on entry) or reuses a
# plan the caller already set: the RNG streams come from furrr_options(seed=)
# and the chunk layout, not from the plan object.

test_that("null distribution is identical with an internal or a pre-set plan", {
  skip_on_cran()
  sim  <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 5,
                                 n_signal = 2, seed = 3)
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")

  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 8,
               n_cores = 2, seed = 7, verbose = FALSE)

  # Sequential state on entry -> the corrector creates (and removes) its own
  # plan.
  expect_s3_class(future::plan(), "sequential")
  r_internal <- do.call(tfce_correct_one_effect, args)
  expect_s3_class(future::plan(), "sequential")

  # Pre-set plan on entry -> respected, and still in place afterwards.
  future::plan(future::multisession, workers = 2)
  on.exit(future::plan(future::sequential), add = TRUE)
  r_reused <- do.call(tfce_correct_one_effect, args)
  expect_s3_class(future::plan(), "multisession")

  expect_identical(r_internal$null_max_tfce, r_reused$null_max_tfce)
  expect_identical(r_internal$pvalues,       r_reused$pvalues)
})
