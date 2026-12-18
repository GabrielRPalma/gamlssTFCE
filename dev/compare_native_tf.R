# Simulation study of the native TF fitter against gamlss().
#
# TF's likelihood is unbounded on small samples, so the native routine does
# not maximise it: it reproduces gamlss's RS algorithm (default controls) and
# its convergence flag. This script checks how closely, in two parts.
#
#   Part 1  per-fit: 1800 fits (n = 18/24/40; normal, t5, t3 and outlier
#           errors; three mean models), comparing convergence flag, iteration
#           count, deviance, fitted mu, sigma and nu.
#   Part 2  pipeline: null distributions and p-values of the three
#           permutation methods under both engines, with timings.
#
# Run against the installed package:
#   R CMD INSTALL --no-docs . && Rscript dev/compare_native_tf.R
# GAMLSSTFCE_TF_PERMS (default 200) and GAMLSSTFCE_TF_CORES (default 4) size
# part 2; GAMLSSTFCE_TF_SKIP_PIPELINE=1 runs part 1 only.

suppressPackageStartupMessages({ library(gamlssTFCE); library(gamlss) })
sg <- function(x) sprintf("%.3g", x)

## ---- Part 1: per-fit agreement ---------------------------------------------
gens <- list(
  normal  = function(n) rnorm(n),
  t5      = function(n) rt(n, 5),
  t3      = function(n) rt(n, 3),
  outlier = function(n) { e <- rnorm(n); i <- sample(n, 2)
                          e[i] <- e[i] + sample(c(-6, 6), 2, TRUE); e })
set.seed(77)
rows <- list()
for (n in c(18L, 24L, 40L)) for (gn in names(gens)) for (r in 1:150) {
  d <- data.frame(group = factor(sample(rep(1:2, n / 2))),
                  sex = factor(sample(rep(c("f", "m"), n / 2))),
                  age = rnorm(n, 40, 10))
  d$y <- 1 + 0.3 * (d$sex == "m") + 0.02 * d$age + gens[[gn]](n)
  f <- switch(r %% 3 + 1, y ~ sex + age, y ~ group + sex + age,
              y ~ group * sex + age)
  g  <- tryCatch(suppressWarnings(gamlss(f, family = "TF", data = d, trace = FALSE)),
                 error = function(e) NULL)
  nf <- native_fit(f, "TF", d)
  ok <- !is.null(g)
  rows[[length(rows) + 1]] <- data.frame(
    n = n, errors = gn, gamlss_error = !ok,
    gamlss_conv = ok && g$converged, native_conv = nf$converged,
    same_iter = ok && identical(as.numeric(g$iter), as.numeric(nf$iterations)),
    d_dev   = if (ok) abs(nf$deviance - deviance(g)) else NA,
    d_mu    = if (ok) max(abs(nf$mu - fitted(g, "mu"))) else NA,
    d_sigma = if (ok) abs(nf$sigma / fitted(g, "sigma")[1] - 1) else NA,
    d_nu    = if (ok) abs(nf$nu / fitted(g, "nu")[1] - 1) else NA,
    nu      = if (ok) fitted(g, "nu")[1] else NA)
}
res <- do.call(rbind, rows)

cat("== Part 1: per-fit agreement,", nrow(res), "TF fits ==\n")
cat("gamlss errors:", sum(res$gamlss_error), "\n")
cat("convergence flag (rows gamlss, columns native):\n")
print(table(gamlss = res$gamlss_conv, native = res$native_conv))
cat("same number of RS iterations:", sg(100 * mean(res$same_iter)), "% of fits\n\n")

both <- res$gamlss_conv & res$native_conv
qq <- function(x) quantile(x, c(0.5, 0.9, 0.99, 1), na.rm = TRUE)
tab <- rbind(deviance = qq(res$d_dev[both]), `fitted mu` = qq(res$d_mu[both]),
             `sigma (relative)` = qq(res$d_sigma[both]),
             `nu (relative), nu < 1e4` = qq(res$d_nu[both & res$nu < 1e4]),
             `nu (relative), nu >= 1e4` = qq(res$d_nu[both & res$nu >= 1e4]))
cat("Gap between engines on the", sum(both), "fits both report as converged",
    "(quantiles):\n")
print(signif(tab, 2))
cat("\nShare of fits reported converged, by error distribution and n:\n")
print(aggregate(cbind(gamlss = gamlss_conv, native = native_conv) ~ errors + n,
                res, function(z) round(mean(z), 3)))

## ---- Part 2: the permutation pipeline --------------------------------------
if (!nzchar(Sys.getenv("GAMLSSTFCE_TF_SKIP_PIPELINE"))) {
  n_perm <- as.integer(Sys.getenv("GAMLSSTFCE_TF_PERMS", "200"))
  n_core <- as.integer(Sys.getenv("GAMLSSTFCE_TF_CORES", "4"))
  cat(sprintf("\n== Part 2: pipeline, %d permutations, %d workers, family TF ==\n",
              n_perm, n_core))
  out <- list()
  for (tail in c("normal", "t3")) for (ne in c(16L, 64L)) {
    sim <- simulate_scalp_dataset(n_subjects = 24, n_electrodes = ne,
                                  n_signal = 4, seed = 2)
    if (tail == "t3") { set.seed(9); sim$data$y <- sim$data$y + rt(nrow(sim$data), 3) }
    elec <- sort(unique(sim$data$electrode))
    for (inter in c(FALSE, TRUE)) {
      obs <- lapply(c(gamlss = "gamlss", native = "native"), function(en)
        suppressWarnings(if (inter) {
          compute_lrt_map_for_interaction(sim$data, elec, "y", "group + sex + age",
                                          "group", "sex", "TF", fit_engine = en)
        } else {
          compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                     "group", "TF", fit_engine = en)
        }))
      for (m in c("smith", "freedman_lane", "labels")) {
        r <- lapply(c(gamlss = "gamlss", native = "native"), function(en) {
          t <- system.time(x <- suppressWarnings(tfce_correct_one_effect(
            obs[[en]], sim$data, elec, "y", "group + sex + age", "group", "TF",
            sim$NNmatrix, sim$A, is_interaction = inter,
            factor2_name = if (inter) "sex" else NULL, permutation_method = m,
            n_permutations = n_perm, n_cores = n_core, seed = 42,
            verbose = FALSE, fit_engine = en)))[["elapsed"]]
          x$secs <- t; x })
        out[[length(out) + 1]] <- data.frame(
          errors = tail, electrodes = ne,
          effect = if (inter) "interaction" else "main", method = m,
          obs_lrt_gap = sg(max(abs(obs$gamlss - obs$native), na.rm = TRUE)),
          null_identical = sprintf("%d/%d", sum(r$gamlss$null_max_tfce ==
                                                  r$native$null_max_tfce), n_perm),
          max_p_gap = sg(max(abs(r$gamlss$pvalues - r$native$pvalues))),
          sig_gamlss = sum(r$gamlss$significant), sig_native = sum(r$native$significant),
          secs_gamlss = round(r$gamlss$secs, 1), secs_native = round(r$native$secs, 2),
          speedup = round(r$gamlss$secs / r$native$secs, 1))
      }
    }
  }
  print(do.call(rbind, out), row.names = FALSE)
}
