# fit_engine = "native": the compiled engine must (a) leave the default
# engine untouched, (b) reproduce the gamlss engine's statistics up to
# gamlss's own convergence tolerance, (c) keep the reproducibility contracts
# of each permutation method, and (d) fall back to gamlss per electrode.

make_native_toy <- function(seed = 4, n_electrodes = 6) {
  simulate_scalp_dataset(n_subjects = 18, n_electrodes = n_electrodes,
                         n_signal = 2, seed = seed)
}

one_effect <- function(sim, obs, method, engine, family = "NO", ...,
                       n_permutations = 12, n_cores = 2) {
  elec <- sort(unique(sim$data$electrode))
  tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                          "group", family, sim$NNmatrix, sim$A,
                          permutation_method = method,
                          n_permutations = n_permutations, n_cores = n_cores,
                          seed = 7, verbose = FALSE, fit_engine = engine, ...)
}

test_that("the default engine is gamlss and naming it changes nothing", {
  skip_on_cran()
  sim  <- make_native_toy()
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO")
  expect_identical(
    compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                               "group", "NO", fit_engine = "gamlss"), obs)
  for (m in c("smith", "freedman_lane", "labels")) {
    r_default <- tfce_correct_one_effect(
      obs, sim$data, elec, "y", "group + sex + age", "group", "NO",
      sim$NNmatrix, sim$A, permutation_method = m, n_permutations = 6,
      n_cores = 2, seed = 7, verbose = FALSE)
    expect_identical(one_effect(sim, obs, m, "gamlss", n_permutations = 6),
                     r_default)
  }
})

test_that("native observed LRT maps agree with the gamlss engine", {
  skip_on_cran()
  sim  <- make_native_toy()
  elec <- sort(unique(sim$data$electrode))
  pos  <- sim; pos$data$y <- exp(pos$data$y / 4)
  for (case in list(list(sim, "NO"), list(sim, "LO"), list(pos, "GA"),
                    list(pos, "LOGNO"))) {
    d <- case[[1]]$data; fam <- case[[2]]
    main_g <- compute_lrt_map_for_effect(d, elec, "y", "group + sex + age",
                                         "group", fam)
    main_n <- compute_lrt_map_for_effect(d, elec, "y", "group + sex + age",
                                         "group", fam, fit_engine = "native")
    expect_equal(as.numeric(main_n), as.numeric(main_g), tolerance = 1e-3,
                 info = fam)
    expect_identical(names(main_n), names(main_g))

    rs_n <- compute_reduced_fit_stats(d, elec, "y", "group + sex + age",
                                      "group", fam, fit_engine = "native")
    expect_identical(
      compute_lrt_map_for_effect(d, elec, "y", "group + sex + age", "group",
                                 fam, reduced_stats = rs_n,
                                 fit_engine = "native"), main_n)

    int_g <- compute_lrt_map_for_interaction(d, elec, "y", "group + sex + age",
                                             "group", "sex", fam)
    int_n <- compute_lrt_map_for_interaction(d, elec, "y", "group + sex + age",
                                             "group", "sex", fam,
                                             fit_engine = "native")
    expect_equal(as.numeric(int_n), as.numeric(int_g), tolerance = 1e-3,
                 info = fam)
  }
})

test_that("native and gamlss nulls agree for every permutation method", {
  skip_on_cran()
  sim  <- make_native_toy()
  elec <- sort(unique(sim$data$electrode))
  obs_g <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                      "group", "NO")
  obs_n <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                      "group", "NO", fit_engine = "native")
  for (m in c("smith", "freedman_lane", "labels")) {
    rg <- one_effect(sim, obs_g, m, "gamlss", return_null_tfce = TRUE)
    rn <- one_effect(sim, obs_n, m, "native", return_null_tfce = TRUE)
    expect_equal(rn$null_max_tfce, rg$null_max_tfce, tolerance = 1e-6, info = m)
    expect_equal(rn$null_tfce, rg$null_tfce, tolerance = 1e-6, info = m)
    expect_equal(rn$pvalues, rg$pvalues, info = m)
    expect_identical(rn$permutation_method, m)
  }
  # interaction
  io_g <- compute_lrt_map_for_interaction(sim$data, elec, "y",
                                          "group + sex + age", "group", "sex", "NO")
  io_n <- compute_lrt_map_for_interaction(sim$data, elec, "y",
                                          "group + sex + age", "group", "sex", "NO",
                                          fit_engine = "native")
  for (m in c("smith", "freedman_lane", "labels")) {
    rg <- one_effect(sim, io_g, m, "gamlss", is_interaction = TRUE,
                     factor2_name = "sex")
    rn <- one_effect(sim, io_n, m, "native", is_interaction = TRUE,
                     factor2_name = "sex")
    expect_equal(rn$null_max_tfce, rg$null_max_tfce, tolerance = 1e-6, info = m)
  }
})

test_that("the compiled Smith loop equals the per-permutation native path", {
  skip_on_cran()
  sim    <- make_native_toy()
  elec   <- sort(unique(sim$data$electrode))
  splits <- prepare_electrode_splits(sim$data, elec)
  full   <- y ~ group + sex + age
  prep   <- prepare_smith_electrodes(splits$frames, full, y ~ sex + age,
                                     "group", "NO", fit_engine = "native")
  expect_true(all(vapply(prep, function(p) isTRUE(p$native), logical(1))))
  perms <- draw_subject_permutation_matrix(nrow(splits$subj_tbl), 10,
                                           seed = 7 + 1L)
  by_hand <- t(vapply(seq_len(ncol(perms)), function(b) {
    fr  <- permute_frames_smith(prep, splits$idx, perms[, b])
    lrt <- smith_lrt_map(prep, fr, elec)
    lrt[is.na(lrt)] <- 0
    unname(tfce_enhance(lrt, sim$A, sim$NNmatrix))
  }, numeric(length(elec))))

  obs <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                    "group", "NO", fit_engine = "native")
  r <- one_effect(sim, obs, "smith", "native", n_permutations = 10,
                  return_null_tfce = TRUE)
  expect_identical(unname(r$null_tfce), by_hand)
  expect_identical(r$null_max_tfce, apply(by_hand, 1, max))
  expect_identical(colnames(r$null_tfce), as.character(elec))
})

test_that("native nulls depend on the seed only for smith and freedman_lane", {
  skip_on_cran()
  sim  <- make_native_toy()
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "NO", fit_engine = "native")
  for (m in c("smith", "freedman_lane")) {
    r1 <- one_effect(sim, obs, m, "native", n_cores = 1)
    r2 <- one_effect(sim, obs, m, "native", n_cores = 2)
    r3 <- one_effect(sim, obs, m, "native", n_cores = 3)
    expect_identical(r1$null_max_tfce, r2$null_max_tfce, info = m)
    expect_identical(r1$null_max_tfce, r3$null_max_tfce, info = m)
    expect_identical(r1$pvalues, r3$pvalues, info = m)
  }
  # labels: reproducible for a fixed (seed, n_cores)
  l1 <- one_effect(sim, obs, "labels", "native")
  l2 <- one_effect(sim, obs, "labels", "native")
  expect_identical(l1, l2)
})

test_that("unsupported families fall back to gamlss electrode by electrode", {
  skip_on_cran()
  sim  <- make_native_toy()
  elec <- sort(unique(sim$data$electrode))
  # GU (Gumbel) is a real-line family the native engine does not implement.
  fam  <- stats::setNames(rep(c("NO", "GU"), length.out = length(elec)),
                          elec)
  obs_g <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                      "group", fam)
  obs_n <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                      "group", fam, fit_engine = "native")
  is_gu <- fam == "GU"
  expect_false(native_families("GU"))
  expect_identical(obs_n[is_gu], obs_g[is_gu])          # gamlss on both sides
  expect_equal(as.numeric(obs_n), as.numeric(obs_g), tolerance = 1e-6)

  for (m in c("smith", "freedman_lane", "labels")) {
    rg <- suppressWarnings(one_effect(sim, obs_g, m, "gamlss", family = fam,
                                      n_permutations = 6))
    rn <- suppressWarnings(one_effect(sim, obs_n, m, "native", family = fam,
                                      n_permutations = 6))
    expect_equal(rn$null_max_tfce, rg$null_max_tfce, tolerance = 1e-6, info = m)
  }
})

test_that("a smoother in the formula switches the run back to gamlss", {
  skip_on_cran()
  sim  <- make_native_toy(n_electrodes = 3)
  elec <- sort(unique(sim$data$electrode))
  obs  <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + pb(age)",
                                     "group", "NO")
  args <- list(obs, sim$data, elec, "y", "group + pb(age)", "group", "NO",
               sim$NNmatrix, sim$A, permutation_method = "labels",
               n_permutations = 4, n_cores = 2, seed = 7, verbose = FALSE)
  rg <- do.call(tfce_correct_one_effect, args)
  expect_warning(
    rn <- do.call(tfce_correct_one_effect, c(args, list(fit_engine = "native"))),
    "using fit_engine = \"gamlss\"")
  expect_identical(rn, rg)
})

test_that("run_gamlss_tfce and run_hierarchical_tfce thread cfg$fit_engine", {
  skip_on_cran()
  sim <- make_native_toy()
  base <- list(n_permutations = 8, n_cores = 2, verbose = FALSE)
  run <- function(cfg) {
    run_gamlss_tfce(data = sim$data, response = "y",
                    formula_rhs = "group + sex + age", effect = "group",
                    family_per_electrode = "NO", NNmatrix = sim$NNmatrix,
                    A = sim$A, cfg = tfce_config(cfg), verbose = FALSE)
  }
  rg <- run(base)
  rn <- run(c(base, list(fit_engine = "native")))
  expect_null(rg$fit_engine)                  # default result shape unchanged
  expect_identical(rn$fit_engine, "native")
  expect_equal(rn$observed_lrt, rg$observed_lrt, tolerance = 1e-6)
  expect_equal(rn$null_max_tfce, rg$null_max_tfce, tolerance = 1e-6)
  expect_equal(rn$pvalues, rg$pvalues)

  hier <- function(cfg) {
    run_hierarchical_tfce(sim$data, "y", "group", "sex", covariate = "age",
                          family_per_electrode = "NO",
                          NNmatrix = sim$NNmatrix, A = sim$A,
                          cfg = tfce_config(cfg), verbose = FALSE)
  }
  hg <- hier(c(base, list(n_permutations = 4)))
  hn <- hier(c(base, list(n_permutations = 4, fit_engine = "native")))
  expect_null(hg$.meta$fit_engine)
  expect_identical(hn$.meta$fit_engine, "native")
  expect_identical(setdiff(names(hn), ".meta"), setdiff(names(hg), ".meta"))
  for (nm in setdiff(names(hg), ".meta")) {
    expect_equal(hn[[nm]]$null_max_tfce, hg[[nm]]$null_max_tfce,
                 tolerance = 1e-6, info = nm)
    expect_equal(hn[[nm]]$pvalues, hg[[nm]]$pvalues, info = nm)
  }
})
