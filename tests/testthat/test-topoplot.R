# Topoplot visualisation: layout projection, parula palette, IDW field, and
# smoke tests of the plotting functions against fake result objects (no
# GAMLSS fits needed, so these stay fast).
#
# Fixtures (ring_positions(), fake_tfce(), fake_raw()) live in
# helper-topoplot.R, shared with test-topoplot-interactive.R.

test_that("parula_palette matches the MATLAB control points at its ends", {
  pal <- parula_palette(64)
  expect_length(pal, 64)
  expect_equal(unname(grDevices::col2rgb(pal[1])[, 1]),
               round(255 * c(0.2081, 0.1663, 0.5292)))
  expect_equal(unname(grDevices::col2rgb(pal[64])[, 1]),
               round(255 * c(0.9763, 0.9831, 0.0538)))
  expect_length(parula_palette(7), 7)
})

test_that("topoplot_layout projects polar .ced coordinates nose-up", {
  pos <- data.frame(Number = 1:4, labels = c("nose", "right", "back", "vtx"),
                    theta = c(0, 90, -180, 0), radius = c(0.5, 0.5, 0.5, 0))
  lay <- topoplot_layout(pos)

  expect_identical(lay$electrode, 1:4)
  expect_identical(lay$label, c("nose", "right", "back", "vtx"))

  sq <- 1 / 1.02  # outermost radius after the EEGLAB squeeze
  expect_equal(lay$x[1], 0, tolerance = 1e-12)
  expect_equal(lay$y[1], sq, tolerance = 1e-12)   # theta 0: front, plotted up
  expect_equal(lay$x[2], sq, tolerance = 1e-12)   # theta 90: right side
  expect_equal(lay$y[2], 0, tolerance = 1e-12)
  expect_equal(lay$y[3], -sq, tolerance = 1e-12)  # theta -180: back of head
  expect_equal(unname(unlist(lay[4, c("x", "y")])), c(0, 0))  # vertex

  # Everything ends up inside the unit head circle.
  expect_true(all(sqrt(lay$x^2 + lay$y^2) <= 1))
})

test_that("topoplot_layout falls back to Cartesian X/Y/Z positions", {
  pos <- data.frame(X = c(0, 10, 0), Y = c(0, 0, 10), Z = c(10, 0, 0))
  lay <- topoplot_layout(pos)

  sq <- 1 / 1.02
  expect_equal(unname(unlist(lay[1, c("x", "y")])), c(0, 0))  # vertex
  expect_equal(lay$x[2], 0, tolerance = 1e-12)                # nose plots up
  expect_equal(lay$y[2], sq, tolerance = 1e-12)
  expect_equal(lay$x[3], -sq, tolerance = 1e-12)              # left ear
  expect_equal(lay$y[3], 0, tolerance = 1e-12)
  expect_identical(lay$electrode, 1:3)  # row order when Number is absent
})

test_that("topoplot_layout passes a ready-made x/y layout through", {
  pos <- data.frame(Number = 1:2, x = c(-0.5, 0.5), y = c(0.1, -0.1))
  lay <- topoplot_layout(pos)
  expect_identical(lay$x, pos$x)
  expect_identical(lay$y, pos$y)
  expect_error(topoplot_layout(data.frame(a = 1)), "positions")
})

test_that("the IDW field honours exact hits, the rim mask and NA values", {
  lay <- data.frame(electrode = 1:2, label = c("a", "b"),
                    x = c(0, 0.5), y = c(0, 0))
  # Odd grid size puts a grid point exactly on (0, 0).
  fld <- gamlssTFCE:::topoplot_idw_field(lay, c(5, 1), grid_n = 161)

  centre <- (161 + 1) / 2
  expect_equal(fld$z[centre, centre], 5)          # exact-hit rule
  expect_true(is.na(fld$z[1, 1]))                 # corner: outside the rim
  expect_equal(fld$alpha[centre, centre], 1)
  expect_equal(fld$alpha[1, 1], 0)
  inside <- is.finite(fld$z)
  expect_true(all(fld$z[inside] >= 1 & fld$z[inside] <= 5))

  # NA electrodes are excluded from the interpolation entirely: with one
  # finite electrode left, the whole field collapses to its value.
  fld2 <- gamlssTFCE:::topoplot_idw_field(lay, c(NA, 3), grid_n = 21)
  expect_true(all(abs(fld2$z[is.finite(fld2$z)] - 3) < 1e-9))
})

test_that("plot_topoplot draws and returns its layout, field and zlim", {
  tf <- tempfile(fileext = ".pdf")
  grDevices::pdf(tf)
  on.exit(grDevices::dev.off(), add = TRUE)

  pos <- ring_positions()
  v <- stats::setNames(c(0.01, 0.2, 0.4, 0.6, 0.8, NA), 1:6)

  out <- plot_topoplot(v, pos, zlim = c(0, 1), colorbar_mark = 0.05,
                       colorbar_label = "p-value", main = "test",
                       filled = v < 0.05, ringed = c(TRUE, rep(FALSE, 5)),
                       labels = TRUE)
  expect_named(out, c("layout", "field", "zlim"))
  expect_identical(out$zlim, c(0, 1))
  expect_identical(nrow(out$layout), 6L)
  expect_identical(dim(out$field$z), c(160L, 160L))

  # Unnamed values of the right length are accepted; wrong length errors.
  expect_silent(plot_topoplot(runif(6), pos, colorbar = FALSE))
  expect_error(plot_topoplot(runif(4), pos), "electrode")
})

test_that("plot_gamlss_topoplot wires up result objects like the dashboard", {
  tf <- tempfile(fileext = ".pdf")
  grDevices::pdf(tf)
  on.exit(grDevices::dev.off(), add = TRUE)

  pos  <- ring_positions()
  tfce <- fake_tfce()
  raw  <- fake_raw()

  # Both results: raw p-value field with both marker sets.
  out <- plot_gamlss_topoplot(pos, tfce = tfce, raw = raw)
  expect_identical(out$zlim, c(0, 1))

  # Single-result calls and every `what`.
  expect_silent(plot_gamlss_topoplot(pos, tfce = tfce))
  expect_silent(plot_gamlss_topoplot(pos, raw = raw))
  for (w in c("pvalues", "observed_lrt", "observed_tfce")) {
    expect_silent(plot_gamlss_topoplot(pos, tfce = tfce, what = w))
  }
  for (w in c("raw_pvalues", "LRT")) {
    expect_silent(plot_gamlss_topoplot(pos, raw = raw, what = w))
  }

  # Defaults are overridable through `...`.
  out2 <- plot_gamlss_topoplot(pos, tfce = tfce, zlim = c(0, 0.5),
                               counts = FALSE)
  expect_identical(out2$zlim, c(0, 0.5))

  expect_error(plot_gamlss_topoplot(pos), "Supply")
  expect_error(plot_gamlss_topoplot(pos, tfce = tfce, what = "raw_pvalues"),
               "raw")
})

test_that("plot_gamlss_topoplots handles numeric/result/hierarchical input", {
  tf <- tempfile(fileext = ".pdf")
  grDevices::pdf(tf)
  on.exit(grDevices::dev.off(), add = TRUE)

  pos <- ring_positions()

  maps <- list("A" = stats::setNames(runif(6), 1:6),
               "B" = stats::setNames(runif(6), 1:6),
               "C" = stats::setNames(runif(6), 1:6))
  expect_silent(plot_gamlss_topoplots(maps, pos, zlim = c(0, 1)))

  # Mixed result objects, and a hierarchical-shaped list (.meta dropped).
  mixed <- list(group = fake_tfce(), raw = fake_raw())
  expect_silent(plot_gamlss_topoplots(mixed, pos))

  hres <- list(interaction = fake_tfce(), group = fake_tfce(),
               .meta = list(response = "y"))
  expect_silent(plot_gamlss_topoplots(hres, pos, ncol = 2))

  expect_error(plot_gamlss_topoplots(list(bad = "nope"), pos), "neither")
})
