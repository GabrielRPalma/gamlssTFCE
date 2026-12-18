# The native fitter maximises the same likelihood as gamlss(): compared here
# against gamlss() run to a tight tolerance, family by family.

tight_gamlss <- function(formula, family, data) {
  gamlss::gamlss(formula, family = family, data = data, trace = FALSE,
                 control = gamlss::gamlss.control(c.crit = 1e-11, n.cyc = 2000,
                                                  trace = FALSE))
}

native_test_sims <- list(
  NO     = function(m, n) stats::rnorm(n, m, 1.3),
  LO     = function(m, n) stats::rlogis(n, m, 0.8),
  LOGNO  = function(m, n) exp(stats::rnorm(n, m / 3, 0.4)),
  GA     = function(m, n) stats::rgamma(n, 5, 5 / exp(m / 3)),
  IG     = function(m, n) gamlss.dist::rIG(n, exp(m / 3), 0.4),
  IGAMMA = function(m, n) gamlss.dist::rIGAMMA(n, exp(m / 3), 0.5)
)

test_that("every built-in native family is covered by the test simulations", {
  # TF is tested separately below: it reproduces gamlss's algorithm rather
  # than converging to the maximum.
  expect_setequal(native_families(), c(names(native_test_sims), "TF"))
  expect_identical(native_families(c("NO", "TF", "BCT", NA)),
                   c(TRUE, TRUE, FALSE, FALSE))
})

test_that("native deviance, df and fitted parameters match a tight gamlss fit", {
  skip_on_cran()
  set.seed(101)
  for (fam in names(native_test_sims)) {
    for (rep in 1:6) {
      n <- sample(c(20L, 30L, 60L), 1)
      d <- data.frame(g = gl(2, n / 2),
                      s = factor(sample(c("a", "b"), n, TRUE)),
                      age = stats::rnorm(n, 40, 10))
      d$y <- native_test_sims[[fam]](1 + 0.5 * (d$g == 2) + 0.02 * d$age, n)

      ref <- suppressWarnings(tight_gamlss(y ~ g + s + age, fam, d))
      nf  <- native_fit(y ~ g + s + age, fam, d)

      expect_true(nf$converged, info = fam)
      expect_equal(nf$deviance, stats::deviance(ref), tolerance = 1e-7,
                   info = fam)
      expect_equal(nf$df_fit, ref$df.fit, info = fam)
      expect_equal(nf$mu, unname(as.numeric(stats::fitted(ref, "mu"))),
                   tolerance = 1e-4, info = fam)
      expect_equal(nf$sigma, unname(stats::fitted(ref, "sigma")[1]),
                   tolerance = 1e-4, info = fam)
    }
  }
})

test_that("native fit is never worse than a default gamlss fit", {
  skip_on_cran()
  set.seed(102)
  for (fam in c("LO", "GA", "IG", "IGAMMA")) {
    d <- data.frame(g = gl(2, 12), age = stats::rnorm(24, 40, 10))
    d$y <- native_test_sims[[fam]](1 + 0.02 * d$age, 24)
    ref <- gamlss::gamlss(y ~ g + age, family = fam, data = d, trace = FALSE)
    nf  <- native_fit(y ~ g + age, fam, d)
    # Same maximum, reached at least as closely. gamlss() stops once a cycle
    # changes the deviance by < 0.001, which for slowly converging families
    # can leave it a few hundredths short of the maximum.
    expect_lte(nf$deviance, stats::deviance(ref) + 1e-8)
    expect_lt(stats::deviance(ref) - nf$deviance, 0.05)
  }
})

test_that("aliased design columns are dropped as gamlss drops them", {
  set.seed(103)
  d <- data.frame(g = gl(2, 15), age = stats::rnorm(30))
  d$age2 <- 2 * d$age                     # exactly collinear
  d$y <- stats::rnorm(30, 1 + 0.4 * d$age)
  full <- native_fit(y ~ g + age + age2, "NO", d)
  ok   <- native_fit(y ~ g + age, "NO", d)
  expect_equal(full$deviance, ok$deviance, tolerance = 1e-12)
  expect_identical(full$df_fit, ok$df_fit)

  d$yp <- exp(d$y / 3)
  expect_equal(native_fit(yp ~ g + age + age2, "GA", d)$deviance,
               native_fit(yp ~ g + age, "GA", d)$deviance, tolerance = 1e-9)
})

test_that("intercept-only models and closed forms are exact", {
  set.seed(104)
  d <- data.frame(y = stats::rnorm(25, 3, 2))
  nf <- native_fit(y ~ 1, "NO", d)
  s2 <- mean((d$y - mean(d$y))^2)
  expect_equal(nf$deviance, 25 * (log(2 * pi * s2) + 1), tolerance = 1e-13)
  expect_equal(nf$sigma, sqrt(s2), tolerance = 1e-13)
  expect_equal(nf$df_fit, 2)
})

test_that("invalid inputs fail or flag non-convergence instead of returning numbers", {
  d <- data.frame(y = c(-1, 2, 3, 4, 5, 6), x = 1:6)
  expect_false(native_fit(y ~ x, "GA", d)$converged)       # non-positive response
  expect_true(is.na(native_fit(y ~ x, "GA", d)$deviance))
  expect_error(native_fit(y ~ x, "BCT", d), "not supported")
  d$y[2] <- NA
  expect_error(native_fit(y ~ x, "NO", d))                 # incomplete rows
  # a perfect fit has no finite normal likelihood
  d2 <- data.frame(y = c(1, 2, 3, 4), x = 1:4)
  expect_false(native_fit(y ~ x, "NO", d2)$converged)
})

test_that("formulas with smoothers or offsets are refused by the engine switch", {
  expect_true(gamlssTFCE:::native_formula_ok("group + sex + age"))
  expect_true(gamlssTFCE:::native_formula_ok("group * sex + log(age) + I(age^2)"))
  expect_false(gamlssTFCE:::native_formula_ok("group + pb(age)"))
  expect_false(gamlssTFCE:::native_formula_ok("group + random(site)"))
  expect_false(gamlssTFCE:::native_formula_ok("group + offset(age)"))
  expect_warning(
    eng <- gamlssTFCE:::resolve_fit_engine("native", "group + pb(age)"),
    "using fit_engine = \"gamlss\"")
  expect_identical(eng, "gamlss")
  expect_identical(gamlssTFCE:::resolve_fit_engine("native", "group + age"),
                   "native")
  expect_identical(tfce_config()$fit_engine, "gamlss")
  expect_identical(tfce_config(list(fit_engine = "native"))$fit_engine, "native")
  expect_error(tfce_config(list(fit_engine = "fast")))
})

# ---------------------------------------------------------------------------
# TF: the native routine reproduces gamlss's RS algorithm (default controls),
# including its convergence flag, instead of maximising an unbounded
# likelihood harder.
# ---------------------------------------------------------------------------

test_that("native TF reproduces default gamlss fits, flag and iterations included", {
  skip_on_cran()
  set.seed(105)
  gens <- list(function(n) stats::rnorm(n), function(n) stats::rt(n, 3),
               function(n) { e <- stats::rnorm(n); e[1:2] <- e[1:2] + c(6, -6); e })
  n_conv <- 0L; n_nonconv <- 0L
  for (rep in 1:45) {
    n <- c(18L, 24L, 40L)[rep %% 3 + 1]
    d <- data.frame(group = factor(sample(rep(1:2, n / 2))),
                    sex = factor(sample(rep(c("f", "m"), n / 2))),
                    age = stats::rnorm(n, 40, 10))
    d$y <- 1 + 0.3 * (d$sex == "m") + 0.02 * d$age + gens[[rep %% 3 + 1]](n)
    f   <- if (rep %% 2) y ~ group + sex + age else y ~ group * sex + age
    ref <- suppressWarnings(gamlss::gamlss(f, family = "TF", data = d,
                                           trace = FALSE))
    nf  <- native_fit(f, "TF", d)

    expect_identical(nf$converged, isTRUE(ref$converged))
    expect_equal(nf$iterations, ref$iter)
    if (nf$converged) {
      n_conv <- n_conv + 1L
      expect_equal(nf$deviance, stats::deviance(ref), tolerance = 1e-8)
      expect_equal(nf$mu, unname(as.numeric(stats::fitted(ref, "mu"))),
                   tolerance = 1e-7)
      expect_equal(nf$sigma, unname(stats::fitted(ref, "sigma")[1]),
                   tolerance = 1e-7)
      expect_equal(nf$df_fit, ref$df.fit)
      if (stats::fitted(ref, "nu")[1] < 1e4)
        expect_equal(nf$nu, unname(stats::fitted(ref, "nu")[1]),
                     tolerance = 1e-4)
    } else {
      n_nonconv <- n_nonconv + 1L
    }
  }
  expect_gt(n_conv, 30L)
})

test_that("TF nulls and p-values match the gamlss engine", {
  skip_on_cran()
  sim  <- simulate_scalp_dataset(n_subjects = 18, n_electrodes = 5,
                                 n_signal = 2, seed = 4)
  elec <- sort(unique(sim$data$electrode))
  obs <- lapply(c(gamlss = "gamlss", native = "native"), function(en)
    suppressWarnings(compute_lrt_map_for_effect(
      sim$data, elec, "y", "group + sex + age", "group", "TF",
      fit_engine = en)))
  expect_identical(is.na(obs$native), is.na(obs$gamlss))
  expect_equal(as.numeric(obs$native), as.numeric(obs$gamlss), tolerance = 1e-7)
  for (m in c("smith", "freedman_lane", "labels")) {
    r <- lapply(c(gamlss = "gamlss", native = "native"), function(en)
      suppressWarnings(tfce_correct_one_effect(
        obs[[en]], sim$data, elec, "y", "group + sex + age", "group", "TF",
        sim$NNmatrix, sim$A, permutation_method = m, n_permutations = 12,
        n_cores = 2, seed = 7, verbose = FALSE, fit_engine = en)))
    expect_equal(r$native$null_max_tfce, r$gamlss$null_max_tfce,
                 tolerance = 1e-6, info = m)
    expect_equal(r$native$pvalues, r$gamlss$pvalues, info = m)
  }
})
