# Pre-flight input checks for designs other than the one the package was
# built around: a constant factor, two confounded factors, a model with no
# `group` term, and a continuous variable in the hierarchical driver. Each
# of these used to surface as silent NA statistics, a cryptic
# `object 'NA' not found`, or an abort that discarded completed effects.

make_check_toy <- function(seed = 3, n_subjects = 20) {
  simulate_scalp_dataset(n_subjects = n_subjects, n_electrodes = 4,
                         n_signal = 1, seed = seed)
}

# ---------------------------------------------------------------------------
# Constant factor
# ---------------------------------------------------------------------------

test_that("a model variable with a single value is rejected with a clear message", {
  sim  <- make_check_toy()
  elec <- sort(unique(sim$data$electrode))
  bad  <- sim$data
  bad$group <- factor("control")

  expect_error(
    assert_tfce_inputs(bad, elec, "y", "sex", NULL,
                       formula_rhs = "group + sex + age"),
    "'group' takes a single value \\('control'\\)")
  # The tested factor itself is checked even without a formula.
  expect_error(assert_tfce_inputs(bad, elec, "y", "group", "NO"),
               "'group' takes a single value")
  # All-NA is reported as such.
  bad$group <- NA
  expect_error(assert_tfce_inputs(bad, elec, "y", "group", "NO"), "all NA")
  # A clean design still passes.
  expect_true(assert_tfce_inputs(sim$data, elec, "y", c("group", "sex"), "NO",
                                 formula_rhs = "group + sex + age"))
})

test_that("the drivers stop before family selection when a factor is constant", {
  skip_on_cran()
  sim <- make_check_toy()
  bad <- sim$data
  bad$group <- factor("control")

  # Previously: NA families, then `object 'NA' not found`.
  expect_error(
    run_gamlss_tfce(bad, "y", "group + sex + age", "sex", families = "real",
                    NNmatrix = sim$NNmatrix, A = sim$A,
                    cfg = tfce_config(list(n_permutations = 2, n_cores = 1,
                                           verbose = FALSE)),
                    verbose = FALSE),
    "'group' takes a single value")
  # Previously: all-NA raw p-values.
  expect_error(
    run_gamlss_raw_pvalues(bad, "y", "group + sex + age", "sex",
                           family_per_electrode = "NO", verbose = FALSE),
    "'group' takes a single value")
  expect_error(
    run_hierarchical_tfce(bad, "y", "group", "sex", covariate = "age",
                          family_per_electrode = "NO",
                          NNmatrix = sim$NNmatrix, A = sim$A,
                          cfg = tfce_config(list(n_permutations = 2, n_cores = 1,
                                                 verbose = FALSE)),
                          verbose = FALSE),
    "'group' takes a single value")
})

# ---------------------------------------------------------------------------
# Confounded factors
# ---------------------------------------------------------------------------

test_that("perfectly confounded categorical terms trigger one warning per pair", {
  sim  <- make_check_toy()
  elec <- sort(unique(sim$data$electrode))
  d    <- sim$data
  d$group <- factor(ifelse(d$sex == "1", "patient", "control"))

  expect_warning(
    assert_tfce_inputs(d, elec, "y", c("group", "sex"), "NO",
                       formula_rhs = "group + sex + age"),
    "identical up to relabelling")
  # The continuous covariate never takes part in the aliasing check.
  expect_no_warning(
    assert_tfce_inputs(sim$data, elec, "y", c("group", "sex"), "NO",
                       formula_rhs = "group + sex + age"))
  # One-way nesting: `site` is constant within `group` but not vice versa.
  d2 <- sim$data
  subj <- unique(d2$subject)
  site_of <- stats::setNames(ifelse(d2$group[match(subj, d2$subject)] == "1",
                                    "A", sample(c("B", "C"), length(subj), TRUE)),
                             subj)
  d2$site <- factor(site_of[as.character(d2$subject)])
  expect_warning(
    assert_tfce_inputs(d2, elec, "y", "group", "NO",
                       formula_rhs = "group + site + age"),
    "perfectly confounded")
  # The correctors do not repeat the warning.
  expect_no_warning(
    assert_tfce_inputs(d, elec, "y", c("group", "sex"), "NO",
                       formula_rhs = "group + sex + age",
                       check_aliasing = FALSE))
})

test_that("run_gamlss_tfce warns once about confounding and still runs", {
  skip_on_cran()
  sim <- make_check_toy()
  d   <- sim$data
  d$group <- factor(ifelse(d$sex == "1", "patient", "control"))

  warns <- character(0)
  res <- withCallingHandlers(
    run_gamlss_tfce(d, "y", "group + sex + age", c("age", "sex"),
                    is_interaction = TRUE, family_per_electrode = "NO",
                    NNmatrix = sim$NNmatrix, A = sim$A,
                    cfg = tfce_config(list(n_permutations = 4, n_cores = 2,
                                           verbose = FALSE)),
                    verbose = FALSE),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(grep("identical up to relabelling", warns), 1)
  expect_true(all(res$pvalues >= 0 & res$pvalues <= 1))
})

# ---------------------------------------------------------------------------
# Hierarchical driver: degenerate and non-categorical splits
# ---------------------------------------------------------------------------

test_that("run_hierarchical_tfce skips degenerate splits and keeps the rest", {
  skip_on_cran()
  sim <- make_check_toy()
  d   <- sim$data
  d$group <- factor(ifelse(d$sex == "1", "patient", "control"))

  warns <- character(0)
  hres <- withCallingHandlers(
    run_hierarchical_tfce(d, "y", "group", "sex", covariate = "age",
                          family_per_electrode = "NO",
                          NNmatrix = sim$NNmatrix, A = sim$A,
                          cfg = tfce_config(list(n_permutations = 4, n_cores = 2,
                                                 verbose = FALSE)),
                          verbose = FALSE),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  # Interaction and main effects are still there...
  expect_true(all(c("interaction", "group", "sex", "age") %in% names(hres)))
  # ...every split was skipped (each subset leaves one level), and recorded.
  expect_false(any(grepl("_for_", names(hres))))
  expect_length(hres$.meta$skipped_splits, 4)
  expect_length(grep("Skipping split effect", warns), 4)
  expect_setequal(hres$.meta$skipped_splits,
                  c("group_for_sex_0", "group_for_sex_1",
                    "sex_for_group_control", "sex_for_group_patient"))
})

test_that("run_hierarchical_tfce skips the split stage for a continuous factor", {
  skip_on_cran()
  sim <- make_check_toy()
  expect_warning(
    hres <- run_hierarchical_tfce(
      sim$data, "y", "age", "sex", covariate = NULL,
      family_per_electrode = "NO", NNmatrix = sim$NNmatrix, A = sim$A,
      cfg = tfce_config(list(n_permutations = 4, n_cores = 2, verbose = FALSE)),
      verbose = FALSE),
    "not categorical")
  expect_identical(setdiff(names(hres), ".meta"), c("interaction", "age", "sex"))
  expect_identical(hres$.meta$skipped_splits, character(0))
  expect_true(all(hres$interaction$pvalues >= 0 & hres$interaction$pvalues <= 1))
})

test_that("a clean two-factor hierarchy has no skipped splits", {
  skip_on_cran()
  sim  <- make_check_toy()
  hres <- run_hierarchical_tfce(
    sim$data, "y", "group", "sex", covariate = "age",
    family_per_electrode = "NO", NNmatrix = sim$NNmatrix, A = sim$A,
    cfg = tfce_config(list(n_permutations = 4, n_cores = 2, verbose = FALSE)),
    verbose = FALSE)
  expect_identical(hres$.meta$skipped_splits, character(0))
  expect_length(grep("_for_", names(hres)), 4)
})

# ---------------------------------------------------------------------------
# Models without `group`
# ---------------------------------------------------------------------------

test_that("effects other than group run: a factor, a covariate, and their interaction", {
  skip_on_cran()
  sim <- make_check_toy()
  cfg <- tfce_config(list(n_permutations = 4, n_cores = 2, verbose = FALSE))
  for (eff in list("sex", "age")) {
    r <- run_gamlss_tfce(sim$data, "y", "sex + age", eff,
                         family_per_electrode = "NO",
                         NNmatrix = sim$NNmatrix, A = sim$A, cfg = cfg,
                         verbose = FALSE)
    expect_true(all(r$pvalues >= 0 & r$pvalues <= 1), info = eff)
  }
  for (method in c("freedman_lane", "labels")) {
    r <- run_gamlss_tfce(sim$data, "y", "sex + age", c("age", "sex"),
                         is_interaction = TRUE, permutation_method = method,
                         family_per_electrode = "NO",
                         NNmatrix = sim$NNmatrix, A = sim$A, cfg = cfg,
                         verbose = FALSE)
    expect_length(r$null_max_tfce, 4)
    expect_identical(r$permutation_method, method)
  }
})
