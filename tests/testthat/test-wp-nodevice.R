# get_wp_outenvelope_percentage() now computes the worm-plot envelope
# statistics without opening a graphics device. The reference below is the
# pre-change implementation: my_wp() drawing into a throwaway pdf(NULL).

legacy_get_wp_outenvelope_percentage <- function(model) {
  qres <- stats::residuals(model, what = "z-scores")
  updated_resid <- qres[is.finite(qres)]
  infinity_points <- sum(is.infinite(qres))
  if (length(updated_resid) == 0) {
    percentage <- 1
    tail_residuals <- 1
  } else {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    wp_metrics <- my_wp(resid = updated_resid)
    percentage <- (wp_metrics$n_outside + infinity_points) / length(qres)
    tail_residuals <- (wp_metrics$left_tail_residual +
                         wp_metrics$right_tail_residual) / length(qres)
  }
  list(percentage = percentage, tail_residuals = tail_residuals)
}

test_that("device-free worm-plot stats match my_wp() drawing into pdf(NULL)", {
  skip_on_cran()
  sim <- simulate_scalp_dataset(n_subjects = 25, n_electrodes = 3,
                                n_signal = 1, seed = 12)

  devices_before <- grDevices::dev.cur()
  for (e in 1:3) {
    d <- sim$data[sim$data$electrode == e, , drop = FALSE]
    for (fam in c("NO", "TF")) {
      m <- gamlss::gamlss(y ~ group + sex + age, family = fam, data = d,
                          trace = FALSE)
      expect_identical(get_wp_outenvelope_percentage(m),
                       legacy_get_wp_outenvelope_percentage(m),
                       info = paste("electrode", e, fam))
    }
  }
  # The new path must not have opened any graphics device.
  expect_identical(grDevices::dev.cur(), devices_before)
})

test_that("wp_envelope_stats matches my_wp on raw residual vectors", {
  skip_on_cran()
  set.seed(21)
  for (n in c(15, 40, 100)) {
    r <- rnorm(n)
    grDevices::pdf(NULL)
    ref <- my_wp(resid = r)
    grDevices::dev.off()
    expect_identical(wp_envelope_stats(r), ref)
  }
})

test_that("the all-infinite-residuals branch is unchanged", {
  skip_on_cran()
  # A model whose z-scores are all infinite yields percentage = 1 without ever
  # reaching the envelope computation; fake it with a minimal residuals method.
  fake <- structure(list(), class = "fake_allinf")
  assign("residuals.fake_allinf",
         function(object, ...) rep(Inf, 10), envir = globalenv())
  on.exit(rm("residuals.fake_allinf", envir = globalenv()), add = TRUE)

  expect_identical(get_wp_outenvelope_percentage(fake),
                   list(percentage = 1, tail_residuals = 1))
})
