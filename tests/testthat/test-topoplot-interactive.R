# plot_gamlss_topoplot(interactive = TRUE): the self-contained interactive
# HTML dashboard. Every call here passes open = FALSE so a real browser is
# never launched during tests. Fixtures (ring_positions(), fake_tfce(),
# fake_raw()) live in helper-topoplot.R.

test_that("interactive = TRUE keeps the same validation as the static path", {
  pos <- ring_positions()
  expect_error(
    plot_gamlss_topoplot(pos, interactive = TRUE, open = FALSE),
    "Supply")
  expect_error(
    plot_gamlss_topoplot(pos, tfce = fake_tfce(), what = "raw_pvalues",
                         interactive = TRUE, open = FALSE),
    "raw")
})

test_that("interactive = TRUE writes a well-formed, invisible HTML file path", {
  pos <- ring_positions()
  out <- withVisible(
    plot_gamlss_topoplot(pos, tfce = fake_tfce(), raw = fake_raw(),
                         interactive = TRUE, open = FALSE))
  expect_false(out$visible)

  file <- out$value
  expect_type(file, "character")
  expect_length(file, 1)
  expect_true(file.exists(file))
  expect_match(file, "\\.html$")

  html <- paste(readLines(file, warn = FALSE), collapse = "\n")
  expect_match(html, "<!DOCTYPE html>", fixed = TRUE)
  expect_match(html, "</html>", fixed = TRUE)
  expect_match(html, "<style>", fixed = TRUE)
  expect_match(html, "<script>", fixed = TRUE)
  expect_match(html, "fonts.googleapis.com", fixed = TRUE)
  expect_match(html, "fonts.gstatic.com", fixed = TRUE)
  expect_match(html, "Space Grotesk", fixed = TRUE)
  expect_match(html, "Inter", fixed = TRUE)

  unlink(file)
})

test_that("an explicit `file` path is honoured", {
  pos <- ring_positions()
  target <- tempfile(fileext = ".html")
  on.exit(unlink(target), add = TRUE)

  out <- plot_gamlss_topoplot(pos, tfce = fake_tfce(),
                              interactive = TRUE, file = target,
                              open = FALSE)
  expect_identical(out, target)
  expect_true(file.exists(target))
})

test_that("open's default only auto-opens in an interactive R session", {
  expect_identical(deparse(formals(plot_gamlss_topoplot)$open),
                   "base::interactive()")
})

test_that("both design-token sets and literal marker colors are embedded", {
  pos <- ring_positions()
  file <- plot_gamlss_topoplot(pos, tfce = fake_tfce(), raw = fake_raw(),
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")

  # Both token sets present (dark and light).
  expect_match(html, "#cdfb43", fixed = TRUE)
  expect_match(html, "#556d00", fixed = TRUE)
  # Guarded media-query + explicit override pattern.
  expect_match(html, "prefers-color-scheme: dark", fixed = TRUE)
  expect_match(html, "data-theme=\"light\"", fixed = TRUE)
  expect_match(html, "data-theme=\"dark\"", fixed = TRUE)
  # Marker colors stay literal hex, not tokenized.
  expect_match(html, "#c98500", fixed = TRUE)
  expect_match(html, "#ffffff", fixed = TRUE)
})

test_that("the feature list matches what was supplied: tfce-only", {
  pos <- ring_positions()
  file <- plot_gamlss_topoplot(pos, tfce = fake_tfce(),
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")

  expect_match(html, "\"key\":\"pvalues\"", fixed = TRUE)
  expect_match(html, "\"key\":\"observed_lrt\"", fixed = TRUE)
  expect_match(html, "\"key\":\"observed_tfce\"", fixed = TRUE)
  expect_no_match(html, "\"key\":\"raw_pvalues\"", fixed = TRUE)
  expect_no_match(html, "\"key\":\"LRT\"", fixed = TRUE)
  # No raw source -> no raw tooltip group anywhere; every electrode should
  # show the "not computed" fallback via a null "raw" tooltip field.
  expect_match(html, "\"raw\":null", fixed = TRUE)
})

test_that("the feature list matches what was supplied: raw-only", {
  pos <- ring_positions()
  file <- plot_gamlss_topoplot(pos, raw = fake_raw(),
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")

  expect_match(html, "\"key\":\"raw_pvalues\"", fixed = TRUE)
  expect_match(html, "\"key\":\"LRT\"", fixed = TRUE)
  expect_no_match(html, "\"key\":\"pvalues\"", fixed = TRUE)
  expect_no_match(html, "\"key\":\"observed_lrt\"", fixed = TRUE)
  expect_no_match(html, "\"key\":\"observed_tfce\"", fixed = TRUE)
  expect_match(html, "\"tfce\":null", fixed = TRUE)
})

test_that("the feature list matches what was supplied: both", {
  pos <- ring_positions()
  file <- plot_gamlss_topoplot(pos, tfce = fake_tfce(), raw = fake_raw(),
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")

  for (key in c("raw_pvalues", "pvalues", "observed_lrt",
               "observed_tfce", "LRT")) {
    expect_match(html, sprintf("\"key\":\"%s\"", key), fixed = TRUE)
  }
  # Every electrode has both tooltip groups computed - no "not computed"
  # fallback markers anywhere.
  expect_no_match(html, "\"raw\":null", fixed = TRUE)
  expect_no_match(html, "\"tfce\":null", fixed = TRUE)
})

test_that("GAMLSS-fit diagnostics appear only when supplied, and fall back gracefully", {
  pos  <- ring_positions()
  tfce <- fake_tfce()
  raw  <- fake_raw()

  # Default fixtures carry no fit diagnostics.
  file0 <- plot_gamlss_topoplot(pos, tfce = tfce, raw = raw,
                                interactive = TRUE, open = FALSE)
  on.exit(unlink(file0), add = TRUE)
  html0 <- paste(readLines(file0, warn = FALSE), collapse = "\n")
  # "familyLabel" itself always appears as a bare JS identifier in the
  # static dashboard script (e.g. `e.tooltip.fit.familyLabel`); what must be
  # absent is the JSON-shaped key, i.e. actual fit data in the payload.
  expect_no_match(html0, "\"familyLabel\":", fixed = TRUE)
  expect_match(html0, "\"fit\":null", fixed = TRUE)

  # Augmented tfce carries recognized and unrecognized family codes.
  n <- length(tfce$pvalues)
  fam <- rep(c("NO", "XYZ"), length.out = n)
  tfce_fit <- utils::modifyList(tfce, list(
    family_per_electrode = stats::setNames(fam, seq_len(n)),
    gaics                = stats::setNames(seq_len(n) * 10, seq_len(n)),
    wp_out_percentage    = stats::setNames(rep(0.05, n), seq_len(n)),
    tail_residual        = stats::setNames(rep(0.02, n), seq_len(n))))

  file1 <- plot_gamlss_topoplot(pos, tfce = tfce_fit, raw = raw,
                                interactive = TRUE, open = FALSE)
  on.exit(unlink(file1), add = TRUE)
  html1 <- paste(readLines(file1, warn = FALSE), collapse = "\n")
  expect_match(html1, "\"familyLabel\":\"Normal\"", fixed = TRUE)
  expect_match(html1, "\"family\":\"NO\"", fixed = TRUE)
  # Unrecognized code falls back to itself, not an error.
  expect_match(html1, "\"familyLabel\":\"XYZ\"", fixed = TRUE)
  expect_match(html1, "\"family\":\"XYZ\"", fixed = TRUE)
})

test_that("gamlss_topoplot_annotation() is reused verbatim by the dashboard", {
  pos  <- ring_positions()
  tfce <- fake_tfce()
  raw  <- fake_raw()

  ann <- gamlssTFCE:::gamlss_topoplot_annotation(tfce, raw, nrow(ring_positions()))
  file <- plot_gamlss_topoplot(pos, tfce = tfce, raw = raw,
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")

  expect_match(html, ann, fixed = TRUE)
})

test_that("title defaults and is HTML-escaped when overridden", {
  pos  <- ring_positions()
  tfce <- fake_tfce()

  file0 <- plot_gamlss_topoplot(pos, tfce = tfce,
                                interactive = TRUE, open = FALSE)
  on.exit(unlink(file0), add = TRUE)
  html0 <- paste(readLines(file0, warn = FALSE), collapse = "\n")
  expect_match(html0, "p-value (TFCE-corrected)", fixed = TRUE)

  file1 <- plot_gamlss_topoplot(pos, tfce = tfce, main = "A & B < C",
                                interactive = TRUE, open = FALSE)
  on.exit(unlink(file1), add = TRUE)
  html1 <- paste(readLines(file1, warn = FALSE), collapse = "\n")
  expect_match(html1, "A &amp; B &lt; C", fixed = TRUE)
  expect_no_match(html1, "A & B < C", fixed = TRUE)
})

test_that("to_json() escapes strings correctly", {
  to_json <- gamlssTFCE:::to_json

  expect_identical(to_json(NULL), "null")
  expect_identical(to_json(NA), "null")
  expect_identical(to_json(NA_real_), "null")
  expect_identical(to_json(NaN), "null")
  expect_identical(to_json(Inf), "null")
  expect_identical(to_json(-Inf), "null")
  expect_identical(to_json(TRUE), "true")
  expect_identical(to_json(FALSE), "false")
  expect_identical(to_json(5), "5")
  expect_identical(to_json(5L), "5")
  expect_identical(to_json(2.5), "2.5")
  expect_identical(to_json(""), "\"\"")
  expect_identical(to_json("hi"), "\"hi\"")
  expect_identical(to_json("a\"b"), "\"a\\\"b\"")
  expect_identical(to_json("a\\b"), "\"a\\\\b\"")
  expect_identical(to_json("a\nb"), "\"a\\nb\"")
  expect_identical(to_json("a\tb"), "\"a\\tb\"")
  expect_identical(to_json("a\rb"), "\"a\\rb\"")

  # A literal "</script>" must not survive as a raw closing sequence, since
  # the payload is spliced directly into a <script> element.
  escaped <- to_json("</script>alert(1)</script>")
  expect_false(grepl("</script", escaped, fixed = TRUE))

  # Named/unnamed atomic vectors.
  expect_identical(to_json(c(a = 1, b = 2)), "{\"a\":1,\"b\":2}")
  expect_identical(to_json(c(1, 2, 3)), "[1,2,3]")
  expect_identical(to_json(character(0)), "[]")

  # Nested lists: unnamed list of named lists -> array of objects.
  expect_identical(
    to_json(list(list(a = 1), list(a = 2))),
    "[{\"a\":1},{\"a\":2}]")
  # Named list -> object.
  expect_identical(to_json(list(a = 1, b = "x")), "{\"a\":1,\"b\":\"x\"}")
  expect_identical(to_json(list()), "[]")
})

test_that("build_gamlss_topoplot_electrodes() handles a single electrode", {
  pos  <- ring_positions(n = 1)
  tfce <- fake_tfce(n = 1)
  raw  <- fake_raw(n = 1)

  file <- plot_gamlss_topoplot(pos, tfce = tfce, raw = raw,
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  expect_true(file.exists(file))
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")
  expect_match(html, "\"nElectrodes\":1", fixed = TRUE)
})

test_that("a feature with one or zero finite values still builds", {
  pos  <- ring_positions()
  tfce <- fake_tfce()

  # observed_lrt collapses to a single finite value, everything else NA.
  n <- length(tfce$observed_lrt)
  tfce_one <- tfce
  tfce_one$observed_lrt <- stats::setNames(c(3, rep(NA_real_, n - 1)), seq_len(n))
  file1 <- plot_gamlss_topoplot(pos, tfce = tfce_one,
                                interactive = TRUE, open = FALSE)
  on.exit(unlink(file1), add = TRUE)
  expect_true(file.exists(file1))

  tfce_zero <- tfce
  tfce_zero$observed_lrt <- stats::setNames(rep(NA_real_, n), seq_len(n))
  file2 <- plot_gamlss_topoplot(pos, tfce = tfce_zero,
                                interactive = TRUE, open = FALSE)
  on.exit(unlink(file2), add = TRUE)
  expect_true(file.exists(file2))
})

test_that("`what` sets the dashboard's initial feature and still validates", {
  pos  <- ring_positions()
  tfce <- fake_tfce()
  raw  <- fake_raw()

  file <- plot_gamlss_topoplot(pos, tfce = tfce, raw = raw, what = "LRT",
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")
  expect_match(html, "\"defaultFeature\":\"LRT\"", fixed = TRUE)

  expect_error(
    plot_gamlss_topoplot(pos, tfce = tfce, what = "LRT",
                         interactive = TRUE, open = FALSE),
    "raw")
})

test_that("fit diagnostics are sourced per-field across tfce and raw", {
  pos  <- ring_positions()
  n    <- 6

  # The recommended workflow's shape: family selection ran on the raw call
  # (so raw carries the diagnostics), and the winning family vector was
  # passed into the tfce call (so tfce carries family_per_electrode only).
  tfce <- utils::modifyList(fake_tfce(), list(family_per_electrode = "NO"))
  raw  <- utils::modifyList(fake_raw(), list(
    family_per_electrode = "NO",
    gaics                = stats::setNames(seq_len(n) * 10, seq_len(n)),
    wp_out_percentage    = stats::setNames(rep(0.05, n), seq_len(n)),
    tail_residual        = stats::setNames(rep(0.02, n), seq_len(n))))

  file <- plot_gamlss_topoplot(pos, tfce = tfce, raw = raw,
                               interactive = TRUE, open = FALSE)
  on.exit(unlink(file), add = TRUE)
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")

  # Family from tfce, diagnostics from raw - no nulled-out GAIC anywhere.
  expect_match(html, "\"familyLabel\":\"Normal\"", fixed = TRUE)
  expect_match(html, "\"gaic\":10", fixed = TRUE)
  expect_match(html, "\"wpOut\":0.05", fixed = TRUE)
  expect_match(html, "\"tailResidual\":0.02", fixed = TRUE)
  expect_no_match(html, "\"gaic\":null", fixed = TRUE)
  expect_no_match(html, "\"wpOut\":null", fixed = TRUE)
  expect_no_match(html, "\"tailResidual\":null", fixed = TRUE)
})

test_that("plot_gamlss_topoplots(interactive = TRUE) writes a multi-map dashboard", {
  pos <- ring_positions()
  x <- list(interaction = fake_tfce(), group = fake_tfce(),
            raw_map = fake_raw(),
            plain = stats::setNames(runif(6), 1:6),
            .meta = list(response = "y"))

  out <- withVisible(
    plot_gamlss_topoplots(x, pos, interactive = TRUE, open = FALSE))
  expect_false(out$visible)
  file <- out$value
  on.exit(unlink(file), add = TRUE)
  expect_true(file.exists(file))
  html <- paste(readLines(file, warn = FALSE), collapse = "\n")

  # One panel per element, .meta dropped, titled from the list names.
  expect_match(html, "\"nPanels\":4", fixed = TRUE)
  expect_no_match(html, ".meta", fixed = TRUE)
  for (nm in c("interaction", "group", "raw_map", "plain")) {
    expect_match(html, sprintf("\"title\":\"%s\"", nm), fixed = TRUE)
  }

  # The three control groups and the responsive grid CSS are present.
  expect_match(html, "topoMapPills", fixed = TRUE)
  expect_match(html, "topoFeaturePills", fixed = TRUE)
  expect_match(html, "topoColumnPills", fixed = TRUE)
  expect_match(html, "data-cols=\"auto\"", fixed = TRUE)
  expect_match(html, "auto-fill, minmax", fixed = TRUE)

  # Shared electrode base embedded once; panels carry per-map values.
  expect_match(html, "\"base\":", fixed = TRUE)
  expect_match(html, "\"key\":\"values\"", fixed = TRUE)   # numeric panel
  expect_match(html, "\"key\":\"pvalues\"", fixed = TRUE)  # tfce panels
  expect_match(html, "\"key\":\"raw_pvalues\"", fixed = TRUE)

  # Design tokens and fonts, same system as the single page.
  expect_match(html, "#cdfb43", fixed = TRUE)
  expect_match(html, "#556d00", fixed = TRUE)
  expect_match(html, "Space Grotesk", fixed = TRUE)
})

test_that("multi dashboard respects file/open/main/what and validates input", {
  pos <- ring_positions()
  x <- list(a = fake_tfce(), b = fake_tfce())

  target <- tempfile(fileext = ".html")
  on.exit(unlink(target), add = TRUE)
  out <- plot_gamlss_topoplots(x, pos, interactive = TRUE, file = target,
                               open = FALSE, main = "My dashboard",
                               what = "observed_tfce")
  expect_identical(out, target)
  html <- paste(readLines(target, warn = FALSE), collapse = "\n")
  expect_match(html, "My dashboard", fixed = TRUE)
  expect_match(html, "\"defaultFeature\":\"observed_tfce\"", fixed = TRUE)

  # Per-panel annotations appear via the shared helper.
  ann <- gamlssTFCE:::gamlss_topoplot_annotation(fake_tfce(), NULL, 6)
  expect_match(html, ann, fixed = TRUE)

  # open's default is pinned like the single-map function.
  expect_identical(deparse(formals(plot_gamlss_topoplots)$open),
                   "base::interactive()")

  # A bad element errors with the same message as the static path.
  expect_error(
    plot_gamlss_topoplots(list(bad = "nope"), pos,
                          interactive = TRUE, open = FALSE),
    "neither")

  # A `what` unavailable on some panels is a soft preference, not an error:
  # tfce-only panels asked for a raw-only statistic start on their default.
  out2 <- plot_gamlss_topoplots(x, pos, interactive = TRUE, open = FALSE,
                                what = "LRT")
  on.exit(unlink(out2), add = TRUE)
  html2 <- paste(readLines(out2, warn = FALSE), collapse = "\n")
  expect_match(html2, "\"defaultFeature\":\"pvalues\"", fixed = TRUE)
})
