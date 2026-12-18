# Shared fixtures for the topoplot tests (test-topoplot.R,
# test-topoplot-interactive.R). testthat sources every helper-*.R file
# before any test-*.R file, regardless of alphabetical order - which matters
# here because "test-topoplot-interactive.R" sorts before "test-topoplot.R"
# ("-" < "."), so these fixtures must live outside either test file to be
# available to both no matter the run order.

ring_positions <- function(n = 6, radius = 0.5) {
  data.frame(Number = seq_len(n), labels = paste0("E", seq_len(n)),
             theta = seq(0, 360 - 360 / n, length.out = n), radius = radius,
             stringsAsFactors = FALSE)
}

fake_tfce <- function(n = 6) {
  p <- stats::setNames(seq(0.01, 0.9, length.out = n), seq_len(n))
  list(pvalues = p,
       observed_lrt  = stats::setNames(rev(seq_len(n)) * 1.0, seq_len(n)),
       observed_tfce = stats::setNames(rev(seq_len(n)) * 2.0, seq_len(n)),
       null_max_tfce = runif(20),
       significant   = p < 0.05,
       electrodes    = seq_len(n))
}

fake_raw <- function(n = 6) {
  p <- stats::setNames(seq(0.02, 0.8, length.out = n), seq_len(n))
  list(raw_pvalues = p,
       raw_significant = p < 0.05,
       LRT = stats::setNames(seq_len(n) * 1.5, seq_len(n)))
}
