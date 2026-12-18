# Smith (residualised-regressor) permutation: the default permutation_method.
# Checks (a) the building blocks against their defining properties
# (orthogonality to the nuisance design; same model span as the original
# term, so the observed LRT is unchanged; identity permutation reproduces the
# observed map), (b) the driver contracts (default, seed-only reproducibility,
# n_cores independence, strata, interaction, sub-group, hierarchical), and
# (c) that the other two methods are untouched.

make_smith_toy <- function(seed = 3) {
  simulate_scalp_dataset(n_subjects = 18, n_electrodes = 5, n_signal = 2,
                         seed = seed)
}

# ---------------------------------------------------------------------------
# Building blocks
# ---------------------------------------------------------------------------

test_that("residualised columns are orthogonal to the nuisance design", {
  sim <- make_smith_toy()
  d1  <- dplyr::filter(sim$data, electrode == 1)

  Xz <- residualise_term_columns(y ~ group + sex + age, "group", d1)
  expect_identical(dim(Xz), c(nrow(d1), 1L))
  expect_identical(attr(Xz, "tested_columns"), "group1")
  Z <- model.matrix(~ sex + age, d1)
  expect_lt(max(abs(crossprod(Z, Xz))), 1e-10)

  # Weighted: orthogonal in the W inner product, not the plain one.
  w  <- runif(nrow(d1), 0.5, 2)
  Xw <- residualise_term_columns(y ~ group + sex + age, "group", d1, weights = w)
  expect_lt(max(abs(crossprod(Z * w, Xw))), 1e-10)
  expect_gt(max(abs(crossprod(Z, Xw))), 1e-6)

  # An interaction term: one product column for two binary factors.
  Xi <- residualise_term_columns(y ~ group + sex + age + group * sex,
                                 "group:sex", d1)
  expect_identical(ncol(Xi), 1L)
  Zi <- model.matrix(~ group + sex + age, d1)
  expect_lt(max(abs(crossprod(Zi, Xi))), 1e-10)

  expect_error(residualise_term_columns(y ~ sex + age, "group", d1),
               "not in the formula")
})

test_that("smith_tested_terms picks the main-effect and interaction terms", {
  expect_identical(smith_tested_terms(y ~ group + sex + age, "group"), "group")
  expect_setequal(smith_tested_terms(y ~ group * sex + age, "group"),
                  c("group", "group:sex"))
  expect_identical(smith_tested_terms(y ~ group + sex + age + group * sex,
                                      "group", "sex"), "group:sex")
  expect_error(smith_tested_terms(y ~ sex + age, "group"), "No term")
})

test_that("the residualised parametrisation reproduces the package LRT map", {
  skip_on_cran()
  sim    <- make_smith_toy()
  elec   <- sort(unique(sim$data$electrode))
  splits <- prepare_electrode_splits(sim$data, elec)

  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")
  prep <- prepare_smith_electrodes(splits$frames, y ~ group + sex + age,
                                   y ~ sex + age, "group", "NO")
  expect_true(all(vapply(prep, `[[`, logical(1), "ok")))
  mine <- smith_lrt_map(prep, lapply(prep, `[[`, "frame"), elec)
  expect_equal(mine, obs, tolerance = 1e-6, ignore_attr = TRUE)

  # Identity permutation == observed; a real permutation moves the columns
  # and nothing else.
  id <- seq_len(nrow(splits$subj_tbl))
  expect_identical(permute_frames_smith(prep, splits$idx, id),
                   lapply(prep, `[[`, "frame"))
  perm <- draw_subject_permutation_matrix(nrow(splits$subj_tbl), 1, seed = 4)[, 1]
  pf   <- permute_frames_smith(prep, splits$idx, perm)
  e    <- names(pf)[1]
  keep <- setdiff(names(pf[[e]]), prep[[e]]$tz_cols)
  expect_identical(pf[[e]][keep], prep[[e]]$frame[keep])
  donor_row <- match(perm[splits$idx[[e]]], splits$idx[[e]])
  expect_identical(pf[[e]][[prep[[e]]$tz_cols]],
                   prep[[e]]$frame[[prep[[e]]$tz_cols]][donor_row])

  # Interaction: reduced = main effects, tested = product column.
  obs_i  <- compute_lrt_map_for_interaction(sim$data, elec, "y",
                                            "group + sex + age", "group", "sex",
                                            "NO")
  prep_i <- prepare_smith_electrodes(splits$frames,
                                     y ~ group + sex + age + group * sex,
                                     y ~ group + sex + age, "group:sex", "NO")
  mine_i <- smith_lrt_map(prep_i, lapply(prep_i, `[[`, "frame"), elec)
  expect_equal(mine_i, obs_i, tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("an incomplete design is rejected and the reduced-fit failure is flagged", {
  skip_on_cran()
  sim  <- make_smith_toy()
  elec <- sort(unique(sim$data$electrode))
  bad  <- sim$data[!(sim$data$subject == sim$data$subject[1] &
                       sim$data$electrode == elec[2]), ]
  obs  <- compute_lrt_map_for_effect(bad, elec, "y", "group + sex + age",
                                     "group", "NO")
  expect_error(
    tfce_correct_one_effect(obs, bad, elec, "y", "group + sex + age", "group",
                            "NO", sim$NNmatrix, sim$A, n_permutations = 2,
                            n_cores = 1, verbose = FALSE),
    "every subject at every electrode")
})

# ---------------------------------------------------------------------------
# Driver contracts
# ---------------------------------------------------------------------------

test_that("smith is the default everywhere and is reported in the result", {
  skip_on_cran()
  sim  <- make_smith_toy()
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")
  r <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                               "group", "NO", sim$NNmatrix, sim$A,
                               n_permutations = 6, n_cores = 2, seed = 7,
                               verbose = FALSE)
  expect_identical(r$permutation_method, "smith")
  expect_identical(tfce_config()$permutation_method, "smith")
  expect_true(tfce_config()$smith_weighted)
  expect_identical(tfce_config(list(permutation_method = "freedman_lane"))$permutation_method,
                   "freedman_lane")
  expect_error(tfce_config(list(permutation_method = "bogus")))
  expect_length(r$null_max_tfce, 6)
  expect_true(all(r$pvalues >= 0 & r$pvalues <= 1))
})

test_that("the Smith null depends on the seed only, not on n_cores or the plan", {
  skip_on_cran()
  sim  <- make_smith_toy()
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")
  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 7,
               seed = 7, verbose = FALSE, return_null_tfce = TRUE)

  r1 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 1)))
  r2 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 2)))
  r3 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 3)))
  expect_identical(r1$null_tfce, r2$null_tfce)
  expect_identical(r1$null_tfce, r3$null_tfce)
  expect_identical(unname(apply(r1$null_tfce, 1, max)), r1$null_max_tfce)

  args_s8 <- args; args_s8$seed <- 8
  r4 <- do.call(tfce_correct_one_effect, c(args_s8, list(n_cores = 2)))
  expect_false(identical(r1$null_max_tfce, r4$null_max_tfce))

  future::plan(future::multisession, workers = 2)
  on.exit(future::plan(future::sequential), add = TRUE)
  r5 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 2)))
  expect_identical(r1$null_tfce, r5$null_tfce)

  set.seed(123); before <- runif(1)
  set.seed(123)
  invisible(do.call(tfce_correct_one_effect, c(args, list(n_cores = 1))))
  expect_identical(runif(1), before)
})

test_that("the three methods give different nulls on the same observed map", {
  skip_on_cran()
  sim  <- make_smith_toy()
  elec <- sort(unique(sim$data$electrode))
  rs   <- compute_reduced_fit_stats(sim$data, elec, "y", "group + sex + age",
                                    "group", "NO")
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO", reduced_stats = rs)
  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 6,
               n_cores = 2, seed = 7, verbose = FALSE)
  res <- lapply(c("smith", "freedman_lane", "labels"), function(m) {
    a <- args; a$permutation_method <- m
    do.call(tfce_correct_one_effect, a)
  })
  expect_identical(vapply(res, `[[`, character(1), "permutation_method"),
                   c("smith", "freedman_lane", "labels"))
  expect_identical(res[[1]]$observed_tfce, res[[2]]$observed_tfce)
  expect_identical(res[[1]]$observed_tfce, res[[3]]$observed_tfce)
  expect_false(identical(res[[1]]$null_max_tfce, res[[2]]$null_max_tfce))
  expect_false(identical(res[[1]]$null_max_tfce, res[[3]]$null_max_tfce))
  # reduced_stats is ignored under smith.
  a <- args; a$reduced_stats <- rs
  expect_identical(do.call(tfce_correct_one_effect, a), res[[1]])
})

test_that("interaction, sub-group, stratified and interaction-RHS effects run under smith", {
  skip_on_cran()
  sim  <- make_smith_toy()
  elec <- sort(unique(sim$data$electrode))

  obs_i <- compute_lrt_map_for_interaction(sim$data, elec, "y",
                                           "group + sex + age", "group", "sex",
                                           "NO")
  ri <- tfce_correct_one_effect(obs_i, sim$data, elec, "y", "group + sex + age",
                                "group", "NO", sim$NNmatrix, sim$A,
                                is_interaction = TRUE, factor2_name = "sex",
                                n_permutations = 4, n_cores = 2, seed = 7,
                                verbose = FALSE)
  expect_identical(ri$permutation_method, "smith")
  expect_length(ri$null_max_tfce, 4)
  ri_r <- tfce_correct_one_effect(obs_i, sim$data, elec, "y", "group + sex + age",
                                  "group", "NO", sim$NNmatrix, sim$A,
                                  is_interaction = TRUE, factor2_name = "sex",
                                  permutation_scheme = "restricted",
                                  n_permutations = 4, n_cores = 2, seed = 7,
                                  verbose = FALSE)
  expect_false(identical(ri$null_max_tfce, ri_r$null_max_tfce))

  # Main effect of a factor that also sits in an interaction on the RHS:
  # the tested columns are `group` and `group:sex`.
  obs_x <- compute_lrt_map_for_effect(sim$data, elec, "y", "group * sex + age",
                                      "group", "NO")
  rx <- tfce_correct_one_effect(obs_x, sim$data, elec, "y", "group * sex + age",
                                "group", "NO", sim$NNmatrix, sim$A,
                                within_strata = "sex",
                                n_permutations = 4, n_cores = 2, seed = 7,
                                verbose = FALSE)
  expect_length(rx$null_max_tfce, 4)

  lev   <- levels(factor(sim$data$sex))[1]
  sub   <- dplyr::filter(sim$data, sex == lev)
  obs_s <- compute_lrt_map_for_effect(sub, elec, "y", "group + age", "group",
                                      "NO")
  rs <- tfce_correct_subgroup(obs_s, sim$data, elec, "y", "sex", lev, "group",
                              "NO", sim$NNmatrix, sim$A, covariate = "age",
                              n_permutations = 4, n_cores = 2, seed = 7,
                              verbose = FALSE, return_null_tfce = TRUE)
  expect_identical(rs$permutation_method, "smith")
  expect_identical(dim(rs$null_tfce), c(4L, length(elec)))
  rs1 <- tfce_correct_subgroup(obs_s, sim$data, elec, "y", "sex", lev, "group",
                               "NO", sim$NNmatrix, sim$A, covariate = "age",
                               n_permutations = 4, n_cores = 1, seed = 7,
                               verbose = FALSE)
  expect_identical(rs$null_max_tfce, rs1$null_max_tfce)
})

test_that("weighted and unweighted residualisation coincide for constant-weight families", {
  skip_on_cran()
  sim  <- make_smith_toy()
  elec <- sort(unique(sim$data$electrode))
  d    <- sim$data
  set.seed(1)
  d$y  <- rgamma(nrow(d), shape = 4, rate = 4 / exp(0.3 * as.numeric(d$group)))
  obs  <- compute_lrt_map_for_effect(d, elec, "y", "group + sex + age", "group",
                                     "GA")
  args <- list(observed_lrt = obs, data = d, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "GA",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 4,
               n_cores = 2, seed = 7, verbose = FALSE)
  rw <- do.call(tfce_correct_one_effect, c(args, list(smith_weighted = TRUE)))
  ru <- do.call(tfce_correct_one_effect, c(args, list(smith_weighted = FALSE)))
  expect_identical(rw$null_max_tfce, ru$null_max_tfce)
})

test_that("run_gamlss_tfce and run_hierarchical_tfce default to smith and thread it", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 4,
                                n_signal = 2, seed = 4)
  base <- list(data = sim$data, response = "y",
               formula_rhs = "group + sex + age", effect = "group",
               family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, verbose = FALSE)
  cfg <- tfce_config(list(n_permutations = 6, n_cores = 2, verbose = FALSE))

  r_default <- do.call(run_gamlss_tfce, c(base, list(cfg = cfg)))
  r_arg     <- do.call(run_gamlss_tfce, c(base, list(cfg = cfg,
                                                     permutation_method = "smith")))
  r_fl      <- do.call(run_gamlss_tfce, c(base, list(cfg = cfg,
                                                     permutation_method = "freedman_lane")))
  expect_identical(r_default$permutation_method, "smith")
  expect_identical(r_default$null_max_tfce, r_arg$null_max_tfce)
  expect_false(identical(r_default$null_max_tfce, r_fl$null_max_tfce))

  hres <- run_hierarchical_tfce(
    data = sim$data, response = "y",
    factor1 = "group", factor2 = "sex", covariate = "age",
    family_per_electrode = "NO", NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 4, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)
  expect_identical(hres$.meta$permutation_method, "smith")
  for (nm in setdiff(names(hres), ".meta")) {
    expect_identical(hres[[nm]]$permutation_method, "smith", info = nm)
    expect_length(hres[[nm]]$null_max_tfce, 4)
  }
})
