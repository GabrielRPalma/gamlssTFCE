# Benchmark + golden-number harness for the gamlssTFCE speed work.
#
# Run from the package root against the *installed* package (so that the
# multisession workers load the same code):
#   R CMD INSTALL --no-multiarch --no-docs . && Rscript dev/benchmark.R
#
# Timings go to stdout. The golden numbers (p-values and null distributions at
# fixed seeds) must be byte-identical prints before and after every
# optimization step; diff two runs to prove it.

library(gamlssTFCE)

g <- function(x) sprintf("%.17g", x)
timings <- list()

## Tier 1: tfce_enhance microbenchmark (no gamlss fits) ----------------------
for (n in c(32L, 64L, 128L)) {
  set.seed(1)
  pos <- data.frame(Number = 1:n, labels = paste0("E", 1:n), theta = 0, radius = 0,
                    X = rnorm(n, sd = 40), Y = rnorm(n, sd = 40), Z = rnorm(n, sd = 40))
  nn <- build_nn_matrix(pos, radius = 45)
  A  <- compute_electrode_areas(pos)
  h  <- stats::setNames(abs(rnorm(n, sd = 5)), 1:n)
  timings[[paste0("kernel_", n, "e_x200")]] <-
    system.time(for (i in 1:200) tfce_enhance(h, A, nn))["elapsed"]
  cat(sprintf("golden kernel %de: %s\n", n,
              paste(g(tfce_enhance(h, A, nn)), collapse = " ")))
}

## Tier 2: one main effect, permutation driver (the real hot path) -----------
sim <- simulate_scalp_dataset(n_subjects = 24, n_electrodes = 16, n_signal = 4, seed = 2)
elec <- sort(unique(sim$data$electrode))
obs <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                  "group", "NO")
timings$one_effect_16e_100p <- system.time(
  r2 <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                                "group", "NO", sim$NNmatrix, sim$A,
                                permutation_method = "labels",
                                permutation_scheme = "simple",
                                n_permutations = 100, n_cores = 2, seed = 42,
                                verbose = FALSE))["elapsed"]
cat("golden tier2 pvalues:", paste(g(r2$pvalues), collapse = " "), "\n")
cat("golden tier2 null:",    paste(g(r2$null_max_tfce), collapse = " "), "\n")

## Tier 2b: same effect under the Freedman-Lane method -----------------------
## Both models are refitted per permutation, so expect ~2x tier 2. The null
## depends on the seed only: n_cores = 2 and n_cores = 4 must print the same.
timings$one_effect_16e_100p_fl <- system.time(
  r2fl <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                                  "group", "NO", sim$NNmatrix, sim$A,
                                  permutation_method = "freedman_lane",
                                  n_permutations = 100, n_cores = 2, seed = 42,
                                  verbose = FALSE))["elapsed"]
cat("golden tier2b FL pvalues:", paste(g(r2fl$pvalues), collapse = " "), "\n")
cat("golden tier2b FL null:",    paste(g(r2fl$null_max_tfce), collapse = " "), "\n")

## Tier 2c: same effect under the Smith (default) method -------------------
## One fit per permutation (reduced fit cached), so expect ~tier 2 timings;
## seed-only reproducibility as tier 2b.
timings$one_effect_16e_100p_smith <- system.time(
  r2sm <- tfce_correct_one_effect(obs, sim$data, elec, "y", "group + sex + age",
                                  "group", "NO", sim$NNmatrix, sim$A,
                                  permutation_method = "smith",
                                  n_permutations = 100, n_cores = 2, seed = 42,
                                  verbose = FALSE))["elapsed"]
cat("golden tier2c Smith pvalues:", paste(g(r2sm$pvalues), collapse = " "), "\n")
cat("golden tier2c Smith null:",    paste(g(r2sm$null_max_tfce), collapse = " "), "\n")

## Tier 2n: the same three nulls under fit_engine = "native" -----------------
## Not byte-identical to the gamlss tiers by design (see ?native_engine); the
## prints below are the native engine's own golden numbers, and the max
## p-value gap to the gamlss engine is reported next to them.
obs_nat <- compute_lrt_map_for_effect(sim$data, elec, "y", "group + sex + age",
                                      "group", "NO", fit_engine = "native")
for (m in c("labels", "freedman_lane", "smith")) {
  ref <- switch(m, labels = r2, freedman_lane = r2fl, smith = r2sm)
  timings[[paste0("one_effect_16e_100p_", m, "_native")]] <- system.time(
    rn <- tfce_correct_one_effect(obs_nat, sim$data, elec, "y",
                                  "group + sex + age", "group", "NO",
                                  sim$NNmatrix, sim$A,
                                  permutation_method = m,
                                  permutation_scheme = "simple",
                                  n_permutations = 100, n_cores = 2, seed = 42,
                                  verbose = FALSE, fit_engine = "native"))["elapsed"]
  cat(sprintf("golden tier2n %s native pvalues: %s\n", m,
              paste(g(rn$pvalues), collapse = " ")))
  cat(sprintf("tier2n %s: max |p native - p gamlss| = %s\n", m,
              g(max(abs(rn$pvalues - ref$pvalues)))))
}

## Tier 3: hierarchical end-to-end (8 effects) -------------------------------
sim2 <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 8, n_signal = 2, seed = 3)
timings$hierarchical_8e_50p <- system.time(
  r3 <- run_hierarchical_tfce(sim2$data, "y", "group", "sex", covariate = "age",
                              family_per_electrode = "NO",
                              NNmatrix = sim2$NNmatrix, A = sim2$A,
                              cfg = tfce_config(list(n_permutations = 50, n_cores = 2,
                                                     permutation_method = "labels")),
                              verbose = FALSE))["elapsed"]
for (nm in setdiff(names(r3), ".meta")) {
  cat(sprintf("golden tier3 %s pvalues: %s\n", nm,
              paste(g(r3[[nm]]$pvalues), collapse = " ")))
}

## Tier 4: family selection --------------------------------------------------
timings$family_selection_8e <- system.time(
  s4 <- select_family_per_electrode(sim2$data, "y", "group + sex + age",
                                    families = c("NO", "LO", "TF"),
                                    verbose = FALSE, return_metrics = TRUE))["elapsed"]
cat("golden tier4 families:", paste(s4$family_per_electrode, collapse = " "), "\n")
cat("golden tier4 gaics:",    paste(g(s4$gaics), collapse = " "), "\n")
cat("golden tier4 wp:",       paste(g(s4$wp_out_percentage), collapse = " "), "\n")

## Tier 5 (opt-in): heavyweight one-effect confirmation, 32e x 200p ----------
## Enable with: GAMLSSTFCE_BENCH_FULL=1 Rscript dev/benchmark.R
if (nzchar(Sys.getenv("GAMLSSTFCE_BENCH_FULL"))) {
  sim5  <- simulate_scalp_dataset(n_subjects = 24, n_electrodes = 32,
                                  n_signal = 6, seed = 5)
  elec5 <- sort(unique(sim5$data$electrode))
  obs5  <- compute_lrt_map_for_effect(sim5$data, elec5, "y",
                                      "group + sex + age", "group", "NO")
  timings$one_effect_32e_200p <- system.time(
    r5 <- tfce_correct_one_effect(obs5, sim5$data, elec5, "y",
                                  "group + sex + age", "group", "NO",
                                  sim5$NNmatrix, sim5$A,
                                  permutation_method = "labels",
                                  permutation_scheme = "simple",
                                  n_permutations = 200, n_cores = 4, seed = 42,
                                  verbose = FALSE))["elapsed"]
  cat("golden tier5 pvalues:", paste(g(r5$pvalues), collapse = " "), "\n")
  cat("golden tier5 null:",    paste(g(r5$null_max_tfce), collapse = " "), "\n")
}

## Tier 6 (opt-in): realistic size, both engines, default (Smith) method ----
## 128 electrodes x 40 subjects. Enable with GAMLSSTFCE_BENCH_LARGE=1;
## GAMLSSTFCE_BENCH_PERMS (default 1000) and GAMLSSTFCE_BENCH_CORES (default 8).
if (nzchar(Sys.getenv("GAMLSSTFCE_BENCH_LARGE"))) {
  n_perm6 <- as.integer(Sys.getenv("GAMLSSTFCE_BENCH_PERMS", "1000"))
  n_core6 <- as.integer(Sys.getenv("GAMLSSTFCE_BENCH_CORES", "8"))
  sim6  <- simulate_scalp_dataset(n_subjects = 40, n_electrodes = 128,
                                  n_signal = 12, seed = 6)
  elec6 <- sort(unique(sim6$data$electrode))
  res6  <- list()
  for (en in c("gamlss", "native")) {
    timings[[sprintf("smith_128e_%dp_%dc_%s", n_perm6, n_core6, en)]] <- system.time({
      obs6 <- compute_lrt_map_for_effect(sim6$data, elec6, "y",
                                         "group + sex + age", "group", "NO",
                                         fit_engine = en)
      res6[[en]] <- tfce_correct_one_effect(
        obs6, sim6$data, elec6, "y", "group + sex + age", "group", "NO",
        sim6$NNmatrix, sim6$A, permutation_method = "smith",
        n_permutations = n_perm6, n_cores = n_core6, seed = 42,
        verbose = FALSE, fit_engine = en)
    })["elapsed"]
  }
  cat(sprintf("tier6: max |p native - p gamlss| = %s; significant electrodes %d vs %d\n",
              g(max(abs(res6$native$pvalues - res6$gamlss$pvalues))),
              sum(res6$native$significant), sum(res6$gamlss$significant)))
}

## Summary --------------------------------------------------------------------
cat("\n== timings (s) ==\n")
tm <- vapply(timings, identity, numeric(1))
for (nm in names(tm)) cat(sprintf("%-40s %8.2f\n", nm, tm[nm]))
