make_cache_toy <- function(seed = 3) {
  simulate_scalp_dataset(n_subjects = 20, n_electrodes = 5, n_signal = 2,
                         seed = seed)
}

# ---------------------------------------------------------------------------
# The claim the optimization rests on: for a main effect, the reduced model
# never sees a column the permutation touched, so its fit does not move.
# ---------------------------------------------------------------------------

test_that("the reduced fit is invariant under permutation of the tested factor", {
  skip_on_cran()
  sim  <- make_cache_toy()
  elec <- sort(unique(sim$data$electrode))

  cached <- compute_reduced_fit_stats(sim$data, elec, "y", "group + sex + age",
                                      "group", "NO")

  set.seed(99)
  perm <- make_permute_fun("group")(sim$data)
  refit <- compute_reduced_fit_stats(perm, elec, "y", "group + sex + age",
                                     "group", "NO")

  expect_identical(cached, refit)
  expect_true(all(vapply(cached, function(s) isTRUE(s$converged), logical(1))))
})

test_that("the reduced fit stays invariant when the RHS contains an interaction", {
  skip_on_cran()
  # Reduced model for `group` must drop both `group` and `group:sex`, leaving
  # `sex + age` - still untouched by a shuffle of `group`.
  sim  <- make_cache_toy()
  elec <- sort(unique(sim$data$electrode))

  cached <- compute_reduced_fit_stats(sim$data, elec, "y", "group * sex + age",
                                      "group", "NO")
  set.seed(5)
  perm <- make_permute_fun("group")(sim$data)
  expect_identical(cached,
                   compute_reduced_fit_stats(perm, elec, "y", "group * sex + age",
                                             "group", "NO"))

  # ...and the cached map matches the refitting map on that RHS too.
  splits <- prepare_electrode_splits(sim$data, elec)
  set.seed(77)
  legacy <- compute_lrt_map_for_effect(make_permute_fun("group")(sim$data), elec,
                                       "y", "group * sex + age", "group", "NO")
  set.seed(77)
  ps <- make_permute_fun("group")(splits$subj_tbl)
  ps <- ps[match(splits$subj_tbl$subject, ps$subject), , drop = FALSE]
  fast <- compute_lrt_map_for_effect(
    NULL, elec, "y", "group * sex + age", "group", "NO",
    reduced_stats = cached,
    elec_frames = apply_perm_to_frames(splits$frames, splits$idx, ps, "group"))
  expect_identical(legacy, fast)
})

# ---------------------------------------------------------------------------
# End-to-end: the cached path must reproduce the uncached path exactly.
# ---------------------------------------------------------------------------

test_that("cached LRT map is identical to the refitting map, permutation by permutation", {
  skip_on_cran()
  sim    <- make_cache_toy()
  elec   <- sort(unique(sim$data$electrode))
  splits <- prepare_electrode_splits(sim$data, elec)
  cache  <- compute_reduced_fit_stats(sim$data, elec, "y", "group + sex + age",
                                      "group", "NO")
  pfun <- make_permute_fun("group")

  for (p in 1:3) {
    set.seed(1000 + p)
    legacy_data <- pfun(sim$data)
    legacy <- compute_lrt_map_for_effect(legacy_data, elec, "y",
                                         "group + sex + age", "group", "NO")

    set.seed(1000 + p)
    perm_subj <- pfun(splits$subj_tbl)
    perm_subj <- perm_subj[match(splits$subj_tbl$subject, perm_subj$subject), ,
                           drop = FALSE]
    frames <- apply_perm_to_frames(splits$frames, splits$idx, perm_subj, "group")
    fast <- compute_lrt_map_for_effect(NULL, elec, "y", "group + sex + age",
                                       "group", "NO",
                                       reduced_stats = cache,
                                       elec_frames = frames)
    expect_identical(legacy, fast)
  }
})

test_that("tfce_correct_one_effect and tfce_correct_subgroup are reproducible", {
  skip_on_cran()
  sim  <- make_cache_toy()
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
  expect_true(all(r1$pvalues >= 0 & r1$pvalues <= 1))
})

# ---------------------------------------------------------------------------
# Permutation plumbing: the subject-level shortcut must reproduce the old
# permute-the-whole-frame-then-filter behaviour, including the RNG draw.
# ---------------------------------------------------------------------------

test_that("subject-level permutation reproduces the long-frame permutation", {
  skip_on_cran()
  sim    <- make_cache_toy()
  elec   <- sort(unique(sim$data$electrode))
  splits <- prepare_electrode_splits(sim$data, elec)

  schemes <- list(
    simple     = list(fun = make_permute_fun("group"), cols = "group"),
    stratified = list(fun = make_permute_fun("group", within_strata = "sex"),
                      cols = "group"),
    pair       = list(fun = make_pair_permute_fun("group", "sex"),
                      cols = c("group", "sex"))
  )

  for (nm in names(schemes)) {
    pfun <- schemes[[nm]]$fun
    cols <- schemes[[nm]]$cols

    set.seed(42)
    legacy <- pfun(sim$data)

    set.seed(42)
    perm_subj <- pfun(splits$subj_tbl)
    perm_subj <- perm_subj[match(splits$subj_tbl$subject, perm_subj$subject), ,
                           drop = FALSE]
    frames <- apply_perm_to_frames(splits$frames, splits$idx, perm_subj, cols)

    for (e in elec) {
      ref <- dplyr::filter(legacy, electrode == e)
      got <- frames[[as.character(e)]]
      expect_equal(nrow(ref), nrow(got), info = nm)
      expect_identical(ref$subject, got$subject, info = nm)
      for (cc in c(cols, "y", "age")) {
        expect_identical(as.character(ref[[cc]]), as.character(got[[cc]]),
                         info = paste(nm, cc, e))
      }
    }
  }
})

# ---------------------------------------------------------------------------
# Sharing the reduced fits between the observed map and the corrector must
# change nothing.
# ---------------------------------------------------------------------------

test_that("observed LRT map with pre-computed reduced_stats matches the refitting map", {
  skip_on_cran()
  sim  <- make_cache_toy()
  elec <- sort(unique(sim$data$electrode))
  rs   <- compute_reduced_fit_stats(sim$data, elec, "y", "group + sex + age",
                                    "group", "NO")

  expect_identical(
    compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                               "group", "NO"),
    compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                               "group", "NO", reduced_stats = rs))
})

test_that("tfce_correct_one_effect(reduced_stats=) matches computing them internally", {
  skip_on_cran()
  sim  <- make_cache_toy()
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")

  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 8,
               n_cores = 2, seed = 7, verbose = FALSE,
               permutation_method = "labels")

  r_internal <- do.call(tfce_correct_one_effect, args)
  rs <- compute_reduced_fit_stats(sim$data, elec, "y", "group + sex + age",
                                  "group", "NO")
  r_supplied <- do.call(tfce_correct_one_effect,
                        c(args, list(reduced_stats = rs)))
  expect_identical(r_internal, r_supplied)
})

test_that("tfce_correct_subgroup(reduced_stats=) matches computing them internally", {
  skip_on_cran()
  sim  <- make_cache_toy()
  elec <- sort(unique(sim$data$electrode))
  lev  <- levels(sim$data$sex)[1]

  sub_data <- dplyr::filter(sim$data, sex == lev)
  obs <- compute_lrt_map_for_effect(sub_data, elec, "y", "group + age",
                                    "group", "NO")

  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", subset_factor = "sex", subset_level = lev,
               permute_factor = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, covariate = "age",
               n_permutations = 6, n_cores = 2, seed = 9, verbose = FALSE,
               permutation_method = "labels")

  r_internal <- do.call(tfce_correct_subgroup, args)
  rs_sub <- compute_reduced_fit_stats(sub_data, elec, "y", "group + age",
                                      "group", "NO")
  r_supplied <- do.call(tfce_correct_subgroup,
                        c(args, list(reduced_stats = rs_sub)))
  expect_identical(r_internal, r_supplied)
})

# ---------------------------------------------------------------------------
# my_LR_test() must be unchanged by the refactor.
# ---------------------------------------------------------------------------

test_that("lr_test_from_stats agrees with my_LR_test and keeps its error paths", {
  skip_on_cran()
  sim <- make_cache_toy()
  d   <- dplyr::filter(sim$data, electrode == sim$data$electrode[1])

  full <- gamlss::gamlss(y ~ group + sex + age, family = "NO", data = d,
                         trace = FALSE)
  red  <- gamlss::gamlss(y ~ sex + age, family = "NO", data = d, trace = FALSE)

  expect_identical(
    my_LR_test(red, full, print = FALSE),
    lr_test_from_stats(stats::deviance(red), red$df.fit,
                       stats::deviance(full), full$df.fit))

  # deviances the wrong way round
  expect_error(lr_test_from_stats(stats::deviance(full), full$df.fit,
                                  stats::deviance(red), red$df.fit),
               "smaller deviance")
  # negative df difference
  expect_error(lr_test_from_stats(stats::deviance(red), full$df.fit,
                                  stats::deviance(full), red$df.fit),
               "negative")
})
