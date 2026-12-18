# =============================================================================
# Compare the three permutation schemes of gamlssTFCE on 128-electrode scalps
#
#   "smith"         : residualised-regressor shuffle, reduced fit cached (default)
#   "freedman_lane" : PIT-residual exchange, both models refitted
#   "labels"        : subject-level label shuffle (0.1.0 behaviour)
#
# Not a testthat file (too slow for R CMD check; this folder is build-ignored).
# Run from the package root against the *installed* package:
#   R CMD INSTALL --no-docs . && Rscript tests/comparison/compare_permutation_schemes.R
#
# Outputs go to tests/comparison/output/:
#   results.rds           every p-value map and null distribution
#   single_runs.csv       per-scenario summary of the single 128e runs
#   replicates.csv        FWER / power estimates over repeated datasets
#   *.png                 figures used by REPORT.md
#
# Tunables (environment): GAMLSSTFCE_CMP_PERMS (default 500),
# GAMLSSTFCE_CMP_REPS (default 12; 0 skips the replicate study),
# GAMLSSTFCE_CMP_WORKERS (default 8), GAMLSSTFCE_CMP_ONLY (comma-separated
# scenario names to run; outputs are then suffixed with "_subset"),
# GAMLSSTFCE_CMP_ENGINE ("gamlss", the default, or "native"; a native run
# suffixes its outputs with "_native" so the two can be compared).
# =============================================================================

suppressPackageStartupMessages({
  library(gamlssTFCE)
  library(dplyr)
})

n_perm    <- as.integer(Sys.getenv("GAMLSSTFCE_CMP_PERMS",   "500"))
n_reps    <- as.integer(Sys.getenv("GAMLSSTFCE_CMP_REPS",    "12"))
n_workers <- as.integer(Sys.getenv("GAMLSSTFCE_CMP_WORKERS", "8"))
only      <- Sys.getenv("GAMLSSTFCE_CMP_ONLY", "")
only      <- if (nzchar(only)) strsplit(only, ",")[[1]] else NULL
engine    <- match.arg(Sys.getenv("GAMLSSTFCE_CMP_ENGINE", "gamlss"),
                       c("gamlss", "native"))
suffix    <- paste0(if (is.null(only)) "" else "_subset",
                    if (engine == "native") "_native" else "")
rep_perms <- 100L                        # permutations per replicate run
n_subj    <- 40L
n_elec    <- 128L
out_dir   <- file.path("tests", "comparison", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

future::plan(future::multisession, workers = n_workers)
on.exit(future::plan(future::sequential), add = TRUE)

# -----------------------------------------------------------------------------
# A realistic 128-channel layout: Fibonacci points on the upper 85 % of a
# 90 mm sphere (~19 mm spacing, like a BioSemi 128 cap), neighbours within 30 mm.
# -----------------------------------------------------------------------------
make_topology <- function(n = 128, head_r = 90, nn_radius = 30) {
  i   <- seq_len(n) - 0.5
  z   <- 1 - 0.85 * i / n
  phi <- i * pi * (3 - sqrt(5))
  r   <- sqrt(1 - z^2)
  pos <- data.frame(Number = seq_len(n), labels = paste0("E", seq_len(n)),
                    theta = 0, radius = 0,
                    X = head_r * r * cos(phi), Y = head_r * r * sin(phi),
                    Z = head_r * z)
  nn <- build_nn_matrix(pos, radius = nn_radius)
  list(positions = pos, NNmatrix = nn, A = compute_electrode_areas(pos),
       n_neighbours = tabulate(c(nn[, 1], nn[, 2]), nbins = n))
}

# A contiguous signal cluster: the `k` electrodes nearest to a seed.
cluster_around <- function(pos, seed_elec, k) {
  d <- sqrt((pos$X - pos$X[seed_elec])^2 + (pos$Y - pos$Y[seed_elec])^2 +
              (pos$Z - pos$Z[seed_elec])^2)
  order(d)[seq_len(k)]
}

# -----------------------------------------------------------------------------
# Data generator. Subject design from the package, with two knobs the package
# simulator does not expose: a group -> age confound (age shifted by
# `age_confound` SDs in group 1) and free main-effect / interaction sizes.
# -----------------------------------------------------------------------------
gen_scalp <- function(seed, signal_elec = integer(0), delta = 0, family = "NO",
                      beta_sex = 0.3, beta_age = 0.2, age_confound = 0,
                      beta_group_all = 0, beta_int_elec = integer(0),
                      beta_int = 0) {
  subj <- simulate_subject_covariates(n_subj, mu_age = 60, sd_age = 5,
                                      theta = 0.3, seed = seed)
  subj$age <- subj$age + age_confound * 5 * subj$group
  frames <- lapply(seq_len(n_elec), function(e) {
    set.seed(seed * 1000L + e)
    ed <- simulate_electrode(
      subj, family = family,
      beta_group     = beta_group_all + if (e %in% signal_elec) delta else 0,
      beta_sex       = beta_sex,
      beta_age       = beta_age,
      beta_group_sex = if (e %in% beta_int_elec) beta_int else 0)
    ed$electrode <- e
    ed
  })
  d <- do.call(rbind, frames)
  names(d)[names(d) == "response"] <- "y"
  d$group   <- factor(d$group, levels = c(0, 1))
  d$sex     <- factor(d$sex,   levels = c(0, 1))
  d$subject <- factor(d$subject)
  d
}

methods <- c(smith = "smith", freedman_lane = "freedman_lane", labels = "labels")
method_cols <- c(smith = "#0F766E", freedman_lane = "#C98500", labels = "#334155")

run_both <- function(d, topo, effect, is_interaction, family, n_permutations,
                     seed = 42, return_null_tfce = FALSE) {
  lapply(methods, function(m) {
    t <- system.time(res <- suppressWarnings(run_gamlss_tfce(
      d, "y", "group + sex + age", effect, is_interaction = is_interaction,
      family_per_electrode = family, NNmatrix = topo$NNmatrix, A = topo$A,
      permutation_method = m, return_null_tfce = return_null_tfce,
      cfg = tfce_config(list(n_permutations = n_permutations,
                             n_cores = n_workers, seed = seed,
                             fit_engine = engine, verbose = FALSE)),
      verbose = FALSE)))["elapsed"]
    res$elapsed <- unname(t)
    res
  })
}

# -----------------------------------------------------------------------------
# Scenarios
# -----------------------------------------------------------------------------
topo    <- make_topology(n_elec)
cluster <- cluster_around(topo$positions, which.max(topo$positions$Z), 12)
cat(sprintf("Topology: %d electrodes, neighbours per electrode %d-%d (median %d); signal cluster = %s\n",
            n_elec, min(topo$n_neighbours), max(topo$n_neighbours),
            as.integer(median(topo$n_neighbours)), paste(cluster, collapse = ",")))

scenarios <- list(
  S1_null = list(
    label = "Null: no group effect anywhere (sex 0.3, age 0.2)",
    effect = "group", is_interaction = FALSE, family = "NO",
    gen = function(seed) gen_scalp(seed)),
  S2_cluster = list(
    label = "Cluster signal: group effect 0.8 on a 12-electrode vertex cluster",
    effect = "group", is_interaction = FALSE, family = "NO",
    gen = function(seed) gen_scalp(seed, signal_elec = cluster, delta = 0.8)),
  S3_confound_null = list(
    label = "Confounded covariate, null: age +1 SD in group 1, age effect 0.6, no group effect",
    effect = "group", is_interaction = FALSE, family = "NO",
    gen = function(seed) gen_scalp(seed, beta_age = 0.6, age_confound = 1)),
  S4_confound_signal = list(
    label = "Confounded covariate + cluster signal: as S3 with group effect 0.8 on the cluster",
    effect = "group", is_interaction = FALSE, family = "NO",
    gen = function(seed) gen_scalp(seed, signal_elec = cluster, delta = 0.8,
                                   beta_age = 0.6, age_confound = 1)),
  S5_interaction_null = list(
    label = "Interaction null: strong main effects (group 0.8, sex 0.8), no group x sex",
    effect = c("group", "sex"), is_interaction = TRUE, family = "NO",
    gen = function(seed) gen_scalp(seed, beta_group_all = 0.8, beta_sex = 0.8)),
  S6_interaction_signal = list(
    label = "Interaction signal: main effects as S5 plus group x sex = 1.0 on the cluster",
    effect = c("group", "sex"), is_interaction = TRUE, family = "NO",
    gen = function(seed) gen_scalp(seed, beta_group_all = 0.8, beta_sex = 0.8,
                                   beta_int_elec = cluster, beta_int = 1.0)),
  S7_gamma_cluster = list(
    label = "Gamma family (log link) with cluster signal: group effect 0.5 on the cluster",
    effect = "group", is_interaction = FALSE, family = "GA",
    gen = function(seed) gen_scalp(seed, signal_elec = cluster, delta = 0.5,
                                   family = "GA")),
  S8_strong_cluster = list(
    label = "Strong cluster signal: group effect 1.5 on the 12-electrode cluster",
    effect = "group", is_interaction = FALSE, family = "NO",
    gen = function(seed) gen_scalp(seed, signal_elec = cluster, delta = 1.5)),
  S9_strong_confound = list(
    label = "Strong cluster signal with confounded age: as S8 with age +1 SD in group 1, age effect 0.6",
    effect = "group", is_interaction = FALSE, family = "NO",
    gen = function(seed) gen_scalp(seed, signal_elec = cluster, delta = 1.5,
                                   beta_age = 0.6, age_confound = 1)),
  S10_strong_interaction = list(
    label = "Strong interaction: main effects as S5 plus group x sex = 2.0 on the cluster",
    effect = c("group", "sex"), is_interaction = TRUE, family = "NO",
    gen = function(seed) gen_scalp(seed, beta_group_all = 0.8, beta_sex = 0.8,
                                   beta_int_elec = cluster, beta_int = 2.0))
)
if (!is.null(only)) scenarios <- scenarios[intersect(names(scenarios), only)]
signal_scen <- c("S2_cluster", "S4_confound_signal", "S6_interaction_signal",
                 "S7_gamma_cluster", "S8_strong_cluster", "S9_strong_confound",
                 "S10_strong_interaction")

# -----------------------------------------------------------------------------
# Part 1: one 128-electrode dataset per scenario, n_perm permutations, both
# schemes on the same data, full permuted TFCE maps kept.
# -----------------------------------------------------------------------------
single <- list()
single_rows <- list()
for (nm in names(scenarios)) {
  sc <- scenarios[[nm]]
  d  <- sc$gen(seed = 101)
  cat(sprintf("\n[%s] %s\n", nm, sc$label))
  r  <- run_both(d, topo, sc$effect, sc$is_interaction, sc$family, n_perm,
                 return_null_tfce = TRUE)
  single[[nm]] <- r
  in_cluster <- seq_len(n_elec) %in% cluster
  truth <- if (nm %in% signal_scen) in_cluster else rep(FALSE, n_elec)
  per_method <- do.call(rbind, lapply(names(r), function(m) {
    x <- r[[m]]
    data.frame(scenario = nm, label = sc$label, method = m,
               n_sig = sum(x$significant),
               true_pos = sum(x$significant & truth),
               false_pos = sum(x$significant & !truth), n_true = sum(truth),
               min_p = min(x$pvalues),
               cluster_median_p = if (any(truth)) median(x$pvalues[truth]) else NA_real_,
               null_median = median(x$null_max_tfce),
               null_q95 = unname(quantile(x$null_max_tfce, 0.95)),
               secs = x$elapsed)
  }))
  pairs <- list(c("smith", "freedman_lane"), c("smith", "labels"),
                c("freedman_lane", "labels"))
  per_pair <- do.call(rbind, lapply(pairs, function(pr) {
    a <- r[[pr[1]]]; b <- r[[pr[2]]]
    data.frame(scenario = nm, a = pr[1], b = pr[2],
               identical_observed_tfce = isTRUE(all.equal(a$observed_tfce, b$observed_tfce)),
               sig_both = sum(a$significant & b$significant),
               sig_only_a = sum(a$significant & !b$significant),
               sig_only_b = sum(!a$significant & b$significant),
               spearman_p = suppressWarnings(cor(a$pvalues, b$pvalues, method = "spearman")),
               max_abs_dp = max(abs(a$pvalues - b$pvalues)))
  }))
  print(per_method[, c("method", "n_sig", "true_pos", "false_pos", "min_p",
                       "null_q95", "secs")], row.names = FALSE, digits = 3)
  print(per_pair[, c("a", "b", "sig_both", "sig_only_a", "sig_only_b",
                     "spearman_p", "max_abs_dp")], row.names = FALSE, digits = 3)
  single_rows[[nm]] <- list(methods = per_method, pairs = per_pair)
}
single_df   <- do.call(rbind, lapply(single_rows, `[[`, "methods"))
single_pair <- do.call(rbind, lapply(single_rows, `[[`, "pairs"))
write.csv(single_pair, file.path(out_dir, paste0("single_runs_pairs", suffix, ".csv")), row.names = FALSE)
write.csv(single_df, file.path(out_dir, paste0("single_runs", suffix, ".csv")), row.names = FALSE)

# -----------------------------------------------------------------------------
# Part 2: replicated datasets for FWER (null scenarios) and power (signal
# scenarios) at rep_perms permutations, both schemes on the same datasets.
# -----------------------------------------------------------------------------
rep_scen <- intersect(c("S1_null", "S3_confound_null", "S5_interaction_null",
                        "S2_cluster", "S4_confound_signal"), names(scenarios))
if (n_reps == 0) rep_scen <- character(0)
rep_rows <- list()
for (nm in rep_scen) {
  sc <- scenarios[[nm]]
  cat(sprintf("\n[replicates] %s x %d\n", nm, n_reps))
  for (i in seq_len(n_reps)) {
    d <- sc$gen(seed = 5000 + i)
    r <- run_both(d, topo, sc$effect, sc$is_interaction, sc$family, rep_perms,
                  seed = i)
    truth <- if (nm %in% c("S2_cluster", "S4_confound_signal")) seq_len(n_elec) %in% cluster else rep(FALSE, n_elec)
    for (m in names(r)) {
      p <- r[[m]]$pvalues
      rep_rows[[length(rep_rows) + 1]] <- data.frame(
        scenario = nm, rep = i, method = m,
        any_sig = any(p < 0.05),
        any_false_sig = any(p[!truth] < 0.05),
        n_true_detected = sum(p[truth] < 0.05),
        n_true = sum(truth),
        min_p = min(p), secs = r[[m]]$elapsed)
    }
    cat(sprintf("  rep %2d  %s\n", i, paste(sprintf("%s min_p=%.3f", names(r),
                vapply(r, function(x) min(x$pvalues), numeric(1))), collapse = " | ")))
  }
}
rep_df <- if (length(rep_rows)) do.call(rbind, rep_rows) else NULL
if (!is.null(rep_df)) {
write.csv(rep_df, file.path(out_dir, paste0("replicates", suffix, ".csv")), row.names = FALSE)

rep_summary <- rep_df %>%
  group_by(scenario, method) %>%
  summarise(n_reps = n(),
            fwer = mean(any_false_sig),
            fwer_se = sqrt(fwer * (1 - fwer) / n()),
            cluster_power = mean(n_true_detected / pmax(n_true, 1)),
            any_true_detected = mean(n_true_detected > 0),
            mean_secs = mean(secs), .groups = "drop")
print(as.data.frame(rep_summary))
write.csv(rep_summary, file.path(out_dir, paste0("replicates_summary", suffix, ".csv")), row.names = FALSE)
} else rep_summary <- NULL

saveRDS(list(topology = topo, cluster = cluster, single = single,
             single_df = single_df, single_pair = single_pair,
             rep_df = rep_df, rep_summary = rep_summary,
             n_perm = n_perm, n_reps = n_reps, rep_perms = rep_perms),
        file.path(out_dir, paste0("results", suffix, ".rds")))

# -----------------------------------------------------------------------------
# Figures
# -----------------------------------------------------------------------------
n_sc <- length(single)
png(file.path(out_dir, paste0("pvalue_scatter", suffix, ".png")),
    width = 1800, height = 600 * n_sc, res = 160)
op <- par(mfrow = c(n_sc, 3), mar = c(4, 4, 3, 1))
for (nm in names(single)) {
  r <- single[[nm]]
  for (pr in list(c("labels", "smith"), c("freedman_lane", "smith"),
                  c("labels", "freedman_lane"))) {
    plot(r[[pr[1]]]$pvalues, r[[pr[2]]]$pvalues, xlim = c(0, 1), ylim = c(0, 1),
         pch = 16, cex = 0.8,
         col = ifelse(seq_len(n_elec) %in% cluster, "#C98500", "#334155"),
         xlab = paste(pr[1], "p"), ylab = paste(pr[2], "p"), main = nm)
    abline(0, 1, col = "grey60"); abline(h = 0.05, v = 0.05, lty = 3, col = "grey60")
  }
}
par(op); dev.off()

png(file.path(out_dir, paste0("null_distributions", suffix, ".png")),
    width = 1800, height = 500 * ceiling((n_sc + 1) / 4), res = 160)
op <- par(mfrow = c(ceiling((n_sc + 1) / 4), 4), mar = c(4, 4, 3, 1))
for (nm in names(single)) {
  r <- single[[nm]]
  rng <- range(unlist(lapply(r, `[[`, "null_max_tfce")))
  brk <- seq(rng[1], rng[2], length.out = 40)
  first <- TRUE
  for (m in names(r)) {
    hist(r[[m]]$null_max_tfce, breaks = brk, col = adjustcolor(method_cols[m], 0.45),
         border = NA, main = nm, xlab = "max TFCE per permutation", add = !first)
    first <- FALSE
  }
  abline(v = max(r$smith$observed_tfce), col = "red", lwd = 2)
}
plot.new()
legend("center", c(paste(names(method_cols), "null"), "observed max TFCE"),
       fill = c(adjustcolor(method_cols, 0.45), NA), border = NA,
       lty = c(NA, NA, NA, 1), col = c(rep(NA, 3), "red"), bty = "n")
par(op); dev.off()

topo_sig  <- intersect(c("S8_strong_cluster", "S9_strong_confound", "S2_cluster",
                         "S4_confound_signal", "S7_gamma_cluster",
                         "S10_strong_interaction"), names(single))
topo_null <- intersect(c("S1_null", "S3_confound_null"), names(single))
n_rows <- length(topo_sig) + length(topo_null)
png(file.path(out_dir, paste0("topoplots", suffix, ".png")),
    width = 1500, height = 470 * n_rows, res = 150)
op <- par(mfrow = c(n_rows, 3), mar = c(1, 1, 4, 1))
for (nm in c(topo_sig, topo_null)) {
  for (m in names(methods)) {
    r <- single[[nm]][[m]]
    plot_topoplot(-log10(r$pvalues), topo$positions, zlim = c(0, 3),
                  ringed = r$significant,
                  filled = if (nm %in% topo_sig) seq_len(n_elec) %in% cluster else NULL,
                  main = sprintf("%s: %s\n-log10 p (rings = significant)", nm, m),
                  colorbar_label = "-log10 p")
  }
}
par(op); dev.off()

cat("\nDone. Outputs in", out_dir, "\n")
