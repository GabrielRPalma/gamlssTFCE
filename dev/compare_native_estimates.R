# Parameter-level comparison of the native (C++) fitter with gamlss().
#
# For every native family and two mean models, fits the same data with
#   (a) gamlss() at its default settings,
#   (b) gamlss() converged tightly (c.crit = 1e-11),
#   (c) native_fit(),
# and compares the mu coefficients, sigma, the global deviance and the time
# per fit. Run against the installed package:
#   R CMD INSTALL --no-docs . && Rscript dev/compare_native_estimates.R

suppressPackageStartupMessages({ library(gamlssTFCE); library(gamlss) })

sims <- list(
  NO     = function(m, n) rnorm(n, m, 1.3),
  LOGNO  = function(m, n) exp(rnorm(n, m / 3, 0.4)),
  LO     = function(m, n) rlogis(n, m, 0.8),
  GA     = function(m, n) rgamma(n, 5, 5 / exp(m / 3)),
  IG     = function(m, n) gamlss.dist::rIG(n, exp(m / 3), 0.4),
  IGAMMA = function(m, n) gamlss.dist::rIGAMMA(n, exp(m / 3), 0.5))
log_link <- c(NO = FALSE, LOGNO = FALSE, LO = FALSE, GA = TRUE, IG = TRUE,
              IGAMMA = TRUE)
models <- list(additive    = y ~ group + sex + age,
               interaction = y ~ group * sex + age)
tight <- gamlss.control(c.crit = 1e-11, n.cyc = 5000, trace = FALSE)

# mu coefficients of a native fit: the fitted linear predictor lies exactly in
# the column space of X, so solving X b = eta recovers them.
native_coef <- function(nf, formula, data, loglink) {
  X <- model.matrix(formula, data)
  stats::setNames(qr.coef(qr(X), if (loglink) log(nf$mu) else nf$mu), colnames(X))
}
time_us <- function(expr, reps) {
  expr <- substitute(expr); env <- parent.frame()
  1e6 * system.time(for (i in seq_len(reps)) eval(expr, env))[["elapsed"]] / reps
}

set.seed(2026)
rows <- list(); example <- NULL
for (n in c(24L, 40L)) for (fam in names(sims)) for (mod in names(models)) {
  d <- data.frame(group = gl(2, n / 2), sex = factor(rep(c("f", "m"), n / 2)),
                  age = round(rnorm(n, 40, 10)))
  d$y <- sims[[fam]](1 + 0.6 * (d$group == 2) + 0.3 * (d$sex == "m") +
                       0.02 * d$age, n)
  f  <- models[[mod]]
  g0 <- gamlss(f, family = fam, data = d, trace = FALSE)
  g1 <- suppressWarnings(gamlss(f, family = fam, data = d, control = tight))
  nf <- native_fit(f, fam, d)
  bn <- native_coef(nf, f, d, log_link[[fam]])
  b0 <- coef(g0, "mu"); b1 <- coef(g1, "mu")
  s0 <- exp(coef(g0, "sigma"))[[1]]; s1 <- exp(coef(g1, "sigma"))[[1]]
  rows[[length(rows) + 1]] <- data.frame(
    n = n, family = fam, model = mod, n_coef = length(bn),
    dbeta_default = max(abs(bn - b0)), dbeta_tight = max(abs(bn - b1)),
    dsigma_default = abs(nf$sigma - s0) / s0, dsigma_tight = abs(nf$sigma - s1) / s1,
    ddev_default = nf$deviance - deviance(g0), ddev_tight = nf$deviance - deviance(g1),
    gamlss_iter = g0$iter, native_iter = nf$iterations,
    us_gamlss = time_us(gamlss(f, family = fam, data = d, trace = FALSE), 20),
    us_native = time_us(native_fit(f, fam, d), 200))
  if (n == 24L && fam == "GA" && mod == "interaction")
    example <- rbind(`gamlss default` = c(b0, sigma = s0, deviance = deviance(g0)),
                     `gamlss tight`   = c(b1, sigma = s1, deviance = deviance(g1)),
                     native           = c(bn, sigma = nf$sigma, deviance = nf$deviance))
}
res <- do.call(rbind, rows)

cat("== Largest absolute gap in any mu coefficient, relative gap in sigma, gap in deviance ==\n")
cat("   (native minus gamlss; 'default' = gamlss as the package calls it, 'tight' = c.crit 1e-11)\n\n")
out <- res
for (cc in grep("^d", names(out), value = TRUE)) out[[cc]] <- formatC(out[[cc]], format = "e", digits = 1)
out$us_gamlss <- round(out$us_gamlss); out$us_native <- round(out$us_native)
print(out, row.names = FALSE)

cat("\n== Worst case per family over the four fits ==\n")
agg <- do.call(rbind, lapply(split(res, res$family), function(z) data.frame(
  family = z$family[1],
  dbeta_default = max(z$dbeta_default), dbeta_tight = max(z$dbeta_tight),
  dsigma_default = max(z$dsigma_default), dsigma_tight = max(z$dsigma_tight),
  ddev_default = min(z$ddev_default), ddev_tight = max(abs(z$ddev_tight)),
  speedup = round(median(z$us_gamlss / z$us_native)))))
for (cc in grep("^d", names(agg), value = TRUE)) agg[[cc]] <- formatC(agg[[cc]], format = "e", digits = 1)
print(agg[names(sims), ], row.names = FALSE)

cat("\n== One fit in full: GA, y ~ group * sex + age, n = 24 ==\n")
print(example, digits = 10)
