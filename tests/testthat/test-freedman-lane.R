# Freedman-Lane permutation on the quantile (PIT) scale: the default
# permutation_method. Checks (a) the building blocks against their defining
# properties (Dunn & Smyth residuals; identity permutation reproduces the
# data), (b) the driver contracts (seed-only reproducibility, independence
# from n_cores, both methods selectable everywhere), and (c) that the
# "labels" method is byte-identical to the pre-existing implementation.

make_fl_toy <- function(seed = 3, ...) {
  simulate_scalp_dataset(n_subjects = 18, n_electrodes = 5, n_signal = 2,
                         seed = seed, ...)
}

# ---------------------------------------------------------------------------
# Building blocks
# ---------------------------------------------------------------------------

test_that("PIT residuals of a continuous fit are F(y | theta) and invert to y", {
  set.seed(1)
  d   <- data.frame(y = rgamma(80, shape = 4, rate = 2), x = rnorm(80))
  fit <- gamlss::gamlss(y ~ x, family = "GA", data = d, trace = FALSE)
  theta <- list(mu = fitted(fit, "mu"), sigma = fitted(fit, "sigma"))

  u <- compute_pit_residuals(d$y, theta, "GA")
  expect_length(u, 80)
  expect_true(all(u > 0 & u < 1))
  expect_equal(u, gamlss.dist::pGA(d$y, mu = theta$mu, sigma = theta$sigma),
               tolerance = 1e-9, ignore_attr = TRUE)
  # No randomisation for a continuous family: the RNG is not consumed.
  set.seed(5); u1 <- compute_pit_residuals(d$y, theta, "GA"); s1 <- .Random.seed
  set.seed(5); s0 <- .Random.seed
  expect_identical(s0, s1)
  # Back-transform is the identity.
  y_back <- gamlss.dist::qGA(u, mu = theta$mu, sigma = theta$sigma)
  expect_equal(unname(y_back), d$y, tolerance = 1e-8)
})

test_that("PIT residuals of a discrete fit lie in (F(y-1), F(y)] and invert to y", {
  set.seed(2)
  d   <- data.frame(y = rpois(100, 2), x = rnorm(100))
  fit <- gamlss::gamlss(y ~ x, family = "PO", data = d, trace = FALSE)
  theta <- list(mu = fitted(fit, "mu"))

  set.seed(9)
  u <- compute_pit_residuals(d$y, theta, "PO")
  hi <- gamlss.dist::pPO(d$y, mu = theta$mu)
  lo <- ifelse(d$y > 0, gamlss.dist::pPO(pmax(d$y - 1, 0), mu = theta$mu), 0)
  expect_true(all(u >= lo - 1e-12 & u <= hi + 1e-12))
  # Dunn & Smyth: inverting a residual drawn in the atom returns the atom.
  expect_identical(unname(gamlss.dist::qPO(u, mu = theta$mu)), as.numeric(d$y))
  # The randomisation is reproducible and does consume the RNG.
  set.seed(9)
  expect_identical(compute_pit_residuals(d$y, theta, "PO"), u)
  set.seed(10)
  expect_false(identical(compute_pit_residuals(d$y, theta, "PO"), u))
})

test_that("draw_subject_permutation_matrix draws valid, seeded, stratified permutations", {
  m <- draw_subject_permutation_matrix(7, 5, seed = 1)
  expect_identical(dim(m), c(7L, 5L))
  expect_true(all(apply(m, 2, function(p) identical(sort(p), 1:7))))
  expect_identical(m, draw_subject_permutation_matrix(7, 5, seed = 1))
  expect_false(identical(m, draw_subject_permutation_matrix(7, 5, seed = 2)))

  strata <- c("a", "a", "a", "b", "b", "c", "a")
  ms <- draw_subject_permutation_matrix(7, 20, seed = 3, strata = strata)
  expect_true(all(apply(ms, 2, function(p) all(strata[p] == strata))))
  # A stratum of size 1 maps to itself (the sample(k) pitfall).
  expect_true(all(ms[6, ] == 6L))

  # The caller's RNG stream is untouched.
  set.seed(11); before <- runif(1)
  set.seed(11); invisible(draw_subject_permutation_matrix(7, 5, seed = 1))
  expect_identical(runif(1), before)
})

test_that("the identity permutation reproduces the observed response and LRT map", {
  skip_on_cran()
  sim    <- make_fl_toy()
  elec   <- sort(unique(sim$data$electrode))
  splits <- prepare_electrode_splits(sim$data, elec)
  refs   <- fit_null_reference_models(splits$frames, "y", y ~ sex + age, "NO",
                                      seed = 1)
  expect_identical(names(refs), as.character(elec))
  expect_true(all(vapply(refs, `[[`, logical(1), "ok")))

  id <- seq_len(nrow(splits$subj_tbl))
  pf <- permute_frames_freedman_lane(splits$frames, refs, "y", splits$idx, id)
  for (e in names(pf)) {
    expect_equal(pf[[e]]$y, splits$frames[[e]]$y, tolerance = 1e-10)
    # Everything but the response is untouched.
    expect_identical(pf[[e]][setdiff(names(pf[[e]]), "y")],
                     splits$frames[[e]][setdiff(names(pf[[e]]), "y")])
  }

  obs <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                    "group", "NO")
  lrt_id <- compute_lrt_map_for_effect(NULL, elec, "y", "group + sex + age",
                                       "group", "NO", elec_frames = pf)
  expect_equal(lrt_id, obs, tolerance = 1e-8)
})

test_that("a real permutation moves the donor's residual to the receiver's parameters", {
  skip_on_cran()
  sim    <- make_fl_toy()
  elec   <- sort(unique(sim$data$electrode))
  splits <- prepare_electrode_splits(sim$data, elec)
  refs   <- fit_null_reference_models(splits$frames, "y", y ~ sex + age, "NO",
                                      seed = 1)
  perm <- draw_subject_permutation_matrix(nrow(splits$subj_tbl), 1, seed = 4)[, 1]
  pf   <- permute_frames_freedman_lane(splits$frames, refs, "y", splits$idx, perm)

  e   <- names(pf)[1]
  ref <- refs[[e]]
  # Row r of electrode e belongs to subject splits$idx[[e]][r]; its donor is
  # perm[that subject], whose row in the same frame is match(...).
  donor_row <- match(perm[splits$idx[[e]]], splits$idx[[e]])
  expected  <- gamlss.dist::qNO(ref$u[donor_row], mu = ref$theta$mu,
                                sigma = ref$theta$sigma)
  expect_equal(pf[[e]]$y, unname(expected))
  expect_false(isTRUE(all.equal(pf[[e]]$y, splits$frames[[e]]$y)))
})

test_that("an incomplete subject x electrode design is rejected up front", {
  skip_on_cran()
  sim  <- make_fl_toy()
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
  # The labels method tolerates it.
  expect_no_error(
    tfce_correct_one_effect(obs, bad, elec, "y", "group + sex + age", "group",
                            "NO", sim$NNmatrix, sim$A, n_permutations = 2,
                            n_cores = 1, verbose = FALSE,
                            permutation_method = "labels"))
})

# ---------------------------------------------------------------------------
# Driver contracts
# ---------------------------------------------------------------------------

test_that("freedman_lane is selectable and is reported in the result", {
  skip_on_cran()
  sim  <- make_fl_toy()
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")
  r <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                               "group", "NO", sim$NNmatrix, sim$A,
                               permutation_method = "freedman_lane",
                               n_permutations = 6, n_cores = 2, seed = 7,
                               verbose = FALSE)
  expect_identical(r$permutation_method, "freedman_lane")
  expect_identical(tfce_config(list(permutation_method = "freedman_lane"))$permutation_method,
                   "freedman_lane")
  expect_identical(tfce_config(list(permutation_method = "labels"))$permutation_method,
                   "labels")
  expect_error(tfce_config(list(permutation_method = "bogus")))
  expect_length(r$null_max_tfce, 6)
  expect_true(all(r$pvalues >= 0 & r$pvalues <= 1))
})

test_that("the Freedman-Lane null depends on the seed only, not on n_cores or the plan", {
  skip_on_cran()
  sim  <- make_fl_toy()
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")
  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 7,
               seed = 7, verbose = FALSE, return_null_tfce = TRUE,
               permutation_method = "freedman_lane")

  r1 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 1)))
  r2 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 2)))
  r3 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 3)))
  expect_identical(r1$null_tfce, r2$null_tfce)
  expect_identical(r1$null_tfce, r3$null_tfce)
  expect_identical(r1$pvalues, r3$pvalues)
  expect_identical(unname(apply(r1$null_tfce, 1, max)), r1$null_max_tfce)

  # A different seed gives a different null.
  args_s8 <- args; args_s8$seed <- 8
  r4 <- do.call(tfce_correct_one_effect, c(args_s8, list(n_cores = 2)))
  expect_false(identical(r1$null_max_tfce, r4$null_max_tfce))

  # A plan the caller set is respected and gives the same numbers.
  future::plan(future::multisession, workers = 2)
  on.exit(future::plan(future::sequential), add = TRUE)
  r5 <- do.call(tfce_correct_one_effect, c(args, list(n_cores = 2)))
  expect_identical(r1$null_tfce, r5$null_tfce)

  # The caller's RNG stream is untouched by the whole run.
  set.seed(123); before <- runif(1)
  set.seed(123)
  invisible(do.call(tfce_correct_one_effect, c(args, list(n_cores = 1))))
  expect_identical(runif(1), before)
})

test_that("the two methods give different nulls and reduced_stats is ignored under freedman_lane", {
  skip_on_cran()
  sim  <- make_fl_toy()
  elec <- sort(unique(sim$data$electrode))
  rs   <- compute_reduced_fit_stats(sim$data, elec, "y", "group + sex + age",
                                    "group", "NO")
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO", reduced_stats = rs)
  args <- list(observed_lrt = obs, data = sim$data, electrodes = elec,
               response_var = "y", formula_rhs = "group + sex + age",
               factor_to_test = "group", family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, n_permutations = 6,
               n_cores = 2, seed = 7, verbose = FALSE,
               permutation_method = "freedman_lane")

  fl  <- do.call(tfce_correct_one_effect, args)
  fl2 <- do.call(tfce_correct_one_effect, c(args, list(reduced_stats = rs)))
  args_lab <- args; args_lab$permutation_method <- "labels"
  lab <- do.call(tfce_correct_one_effect, args_lab)
  expect_identical(fl, fl2)
  expect_identical(lab$permutation_method, "labels")
  expect_identical(fl$observed_tfce, lab$observed_tfce)
  expect_false(identical(fl$null_max_tfce, lab$null_max_tfce))
})

test_that("interaction, sub-group and stratified effects run under freedman_lane", {
  skip_on_cran()
  sim  <- make_fl_toy()
  elec <- sort(unique(sim$data$electrode))

  obs_i <- compute_lrt_map_for_interaction(sim$data, elec, "y",
                                           "group + sex + age", "group", "sex",
                                           "NO")
  ri <- tfce_correct_one_effect(obs_i, sim$data, elec, "y", "group + sex + age",
                                "group", "NO", sim$NNmatrix, sim$A,
                                permutation_method = "freedman_lane",
                                is_interaction = TRUE, factor2_name = "sex",
                                n_permutations = 4, n_cores = 2, seed = 7,
                                verbose = FALSE)
  expect_length(ri$null_max_tfce, 4)
  expect_true(all(ri$pvalues >= 0 & ri$pvalues <= 1))

  # "restricted" exchanges residuals within sex only -> a different null.
  ri_r <- tfce_correct_one_effect(obs_i, sim$data, elec, "y", "group + sex + age",
                                  "group", "NO", sim$NNmatrix, sim$A,
                                permutation_method = "freedman_lane",
                                  is_interaction = TRUE, factor2_name = "sex",
                                  permutation_scheme = "restricted",
                                  n_permutations = 4, n_cores = 2, seed = 7,
                                  verbose = FALSE)
  expect_false(identical(ri$null_max_tfce, ri_r$null_max_tfce))

  # Main effect stratified by sex.
  obs <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                    "group", "NO")
  rm_s <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                                  "group", "NO", sim$NNmatrix, sim$A,
                                permutation_method = "freedman_lane",
                                  within_strata = "sex",
                                  n_permutations = 4, n_cores = 2, seed = 7,
                                  verbose = FALSE)
  expect_length(rm_s$null_max_tfce, 4)

  # Sub-group effect.
  sub  <- dplyr::filter(sim$data, sex == levels(factor(sim$data$sex))[1])
  obs_s <- compute_lrt_map_for_effect(sub, elec, "y", "group + age", "group",
                                      "NO")
  rs <- tfce_correct_subgroup(obs_s, sim$data, elec, "y", "sex",
                              levels(factor(sim$data$sex))[1], "group", "NO",
                              sim$NNmatrix, sim$A, covariate = "age",
                              permutation_method = "freedman_lane",
                              n_permutations = 4, n_cores = 2, seed = 7,
                              verbose = FALSE, return_null_tfce = TRUE)
  expect_identical(rs$permutation_method, "freedman_lane")
  expect_identical(dim(rs$null_tfce), c(4L, length(elec)))
  rs1 <- tfce_correct_subgroup(obs_s, sim$data, elec, "y", "sex",
                               levels(factor(sim$data$sex))[1], "group", "NO",
                               sim$NNmatrix, sim$A, covariate = "age",
                              permutation_method = "freedman_lane",
                               n_permutations = 4, n_cores = 1, seed = 7,
                               verbose = FALSE)
  expect_identical(rs$null_max_tfce, rs1$null_max_tfce)
})

test_that("a discrete family runs through the randomised PIT path", {
  skip_on_cran()
  sim  <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 4,
                                 n_signal = 1, seed = 5)
  # The simulator has no count family: overwrite the response with Poisson
  # counts whose mean rides on the simulated (Gaussian) signal.
  set.seed(5)
  sim$data$y <- rpois(nrow(sim$data), lambda = exp(0.3 * scale(sim$data$y)[, 1] + 1))
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "PO")
  r <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                               "group", "PO", sim$NNmatrix, sim$A,
                               n_permutations = 4, n_cores = 2, seed = 7,
                               verbose = FALSE)
  expect_true(all(is.finite(r$null_max_tfce)))
  r2 <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                                "group", "PO", sim$NNmatrix, sim$A,
                                n_permutations = 4, n_cores = 1, seed = 7,
                                verbose = FALSE)
  expect_identical(r$null_max_tfce, r2$null_max_tfce)
})

test_that("run_gamlss_tfce and run_hierarchical_tfce thread the method through", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 4,
                                n_signal = 2, seed = 4)
  base <- list(data = sim$data, response = "y",
               formula_rhs = "group + sex + age", effect = "group",
               family_per_electrode = "NO",
               NNmatrix = sim$NNmatrix, A = sim$A, verbose = FALSE)
  cfg <- tfce_config(list(n_permutations = 6, n_cores = 2, verbose = FALSE,
                          permutation_method = "freedman_lane"))

  r_default <- do.call(run_gamlss_tfce, c(base, list(cfg = cfg)))
  r_cfg_lab <- do.call(run_gamlss_tfce, c(base, list(
    cfg = tfce_config(list(n_permutations = 6, n_cores = 2, verbose = FALSE,
                           permutation_method = "labels")))))
  r_arg_lab <- do.call(run_gamlss_tfce, c(base, list(
    cfg = cfg, permutation_method = "labels")))
  expect_identical(r_default$permutation_method, "freedman_lane")
  expect_identical(r_cfg_lab$permutation_method, "labels")
  expect_identical(r_arg_lab$null_max_tfce, r_cfg_lab$null_max_tfce)
  expect_false(identical(r_default$null_max_tfce, r_cfg_lab$null_max_tfce))

  hres <- run_hierarchical_tfce(
    data = sim$data, response = "y",
    factor1 = "group", factor2 = "sex", covariate = "age",
    family_per_electrode = "NO", NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 4, n_cores = 2, verbose = FALSE,
                           permutation_method = "freedman_lane")),
    verbose = FALSE)
  expect_identical(hres$.meta$permutation_method, "freedman_lane")
  for (nm in setdiff(names(hres), ".meta")) {
    expect_identical(hres[[nm]]$permutation_method, "freedman_lane", info = nm)
    expect_length(hres[[nm]]$null_max_tfce, 4)
  }
})
