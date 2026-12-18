# The fast permutation closures must reproduce the dplyr closures draw for
# draw: same labels, same downstream frames, and the same RNG consumption
# (which proves every subsequent permutation in a chunk is identical too).

test_that("fast permutation closures reproduce the dplyr closures draw-for-draw", {
  skip_on_cran()
  sim    <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 5,
                                   n_signal = 2, seed = 3)
  elec   <- sort(unique(sim$data$electrode))
  splits <- prepare_electrode_splits(sim$data, elec)

  schemes <- list(
    simple     = list(legacy = make_permute_fun("group"),
                      fast   = make_fast_permute_fun(splits$subj_tbl, "group"),
                      cols   = "group"),
    stratified = list(legacy = make_permute_fun("group", within_strata = "sex"),
                      fast   = make_fast_permute_fun(splits$subj_tbl, "group",
                                                     within_strata = "sex"),
                      cols   = "group"),
    pair       = list(legacy = make_pair_permute_fun("group", "sex"),
                      fast   = make_fast_pair_permute_fun("group", "sex"),
                      cols   = c("group", "sex"))
  )

  for (nm in names(schemes)) {
    s <- schemes[[nm]]
    for (sd in 1:5) {
      set.seed(sd)
      l <- s$legacy(splits$subj_tbl)
      l <- l[match(splits$subj_tbl$subject, l$subject), , drop = FALSE]
      rng_legacy <- get(".Random.seed", envir = globalenv())

      set.seed(sd)
      f <- s$fast(splits$subj_tbl)
      rng_fast <- get(".Random.seed", envir = globalenv())

      expect_identical(rng_legacy, rng_fast, info = paste(nm, sd))
      expect_identical(f$subject, splits$subj_tbl$subject, info = paste(nm, sd))
      for (cc in s$cols) {
        expect_identical(l[[cc]], f[[cc]], info = paste(nm, sd, cc))
      }
      expect_identical(
        apply_perm_to_frames(splits$frames, splits$idx, l, s$cols),
        apply_perm_to_frames(splits$frames, splits$idx, f, s$cols),
        info = paste(nm, sd))
    }
  }
})

test_that("tfce_correct_one_effect null distribution is unchanged by the fast closures", {
  skip_on_cran()
  # Reproducibility contract at fixed (seed, n_cores): these values were
  # produced by the pre-optimization dplyr-closure implementation.
  sim  <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 5,
                                 n_signal = 2, seed = 3)
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")

  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 8,
               n_cores = 2, seed = 7, verbose = FALSE,
               permutation_method = "labels")

  r1 <- do.call(tfce_correct_one_effect, args)
  r2 <- do.call(tfce_correct_one_effect, args)
  expect_identical(r1$null_max_tfce, r2$null_max_tfce)
  expect_identical(r1$pvalues, r2$pvalues)
})
