#' Worm-plot envelope diagnostics (internal)
#'
#' An adaptation of the `wp()` function from the \pkg{gamlss} package that, in
#' addition to drawing the worm plot, extracts the number of points falling
#' outside the simulated 95\% envelope and the summed residuals in each tail.
#' These summaries drive the model-selection score in [get_wp_performance()].
#'
#' This is an internal helper and is not exported.
#'
#' @param object Optional fitted model with a `resid()` method.
#' @param xvar Optional conditioning variable / formula.
#' @param resid Optional numeric vector of (quantile) residuals.
#' @param n.inter,xcut.points,overlap,xlim.all,xlim.worm,show.given,line Standard
#'   `wp()` layout controls.
#' @param ylim.all,ylim.worm,cex,cex.lab,pch,bg,col,bar.bg Standard `wp()`
#'   graphical parameters.
#' @param ... Passed through to `coplot()`.
#'
#' @return A list containing at least `n_outside` (points outside the envelope),
#'   `n_total`, and, where available, `right_tail_residual` and
#'   `left_tail_residual`.
#'
#' @keywords internal
#' @noRd
my_wp <- function(object = NULL, xvar = NULL, resid = NULL, n.inter = 4,
                  xcut.points = NULL, overlap = 0, xlim.all = 4, xlim.worm = 3.5,
                  show.given = TRUE, line = TRUE,
                  ylim.all = 12 * sqrt(1 / length(resid)),
                  ylim.worm = 12 * sqrt(n.inter / length(resid)), cex = 1,
                  cex.lab = 1, pch = 21, bg = "wheat", col = "red",
                  bar.bg = c(num = "light blue"), ...) {

  total_outside <- 0
  total.points <- 0

  panel.fun <- function(x, y, col = graphics::par("col"), bg = NA,
                        pch = graphics::par("pch"), cex = graphics::par("cex"),
                        col.smooth = "red", span = 2 / 3, iter = 3, ...) {
    qq <- as.data.frame(stats::qqnorm(y, plot = FALSE))
    if (any(is.infinite(qq$y))) line <- FALSE
    qq$y <- qq$y - qq$x
    graphics::grid(nx = NA, ny = NA, lwd = 2)
    graphics::points(qq$x, qq$y, pch = pch, col = col, bg = bg, cex = cex)
    graphics::abline(0, 0, lty = 2, col = col)
    graphics::abline(0, 1e+05, lty = 2, col = col)
    level <- 0.95
    lz <- -xlim.worm
    hz <- xlim.worm
    dz <- 0.25
    z <- seq(lz, hz, dz)
    p <- stats::pnorm(z)
    se <- (1 / stats::dnorm(z)) * (sqrt(p * (1 - p) / length(qq$y)))
    low <- stats::qnorm((1 - level) / 2) * se
    high <- -low

    lower_interp <- stats::approx(z, low, xout = qq$x)$y
    upper_interp <- stats::approx(z, high, xout = qq$x)$y
    outside <- (qq$y < lower_interp) | (qq$y > upper_interp)
    n_outside <- sum(outside, na.rm = TRUE)
    total_outside <- total_outside + n_outside

    {
      no.points <- length(qq$y)
      total.points <- total.points + no.points
    }
    graphics::lines(z, low, lty = 2, lwd = 0.5)
    graphics::lines(z, high, lty = 2, lwd = 0.5)
    if (line == TRUE) {
      fit <- stats::lm(y ~ x + I(x^2) + I(x^3), data = qq)
      s <- stats::spline(qq$x, stats::fitted(fit))
      flags <- s$x > -2.5 & s$x < 2.5
      graphics::lines(list(x = s$x[flags], y = s$y[flags]), col = col, lwd = 0.5)

      s_right <- abs(qq$y[qq$x > 0])
      s_left  <- abs(qq$y[qq$x < 0])

      assign("coef1", stats::coef(fit), envir = parent.frame(n = 3))
      assign("coef", c(coef, coef1), envir = parent.frame(n = 3))
    }
  }

  check.overlap <- function(interval) {
    if (!is.matrix(interval)) stop("The interval specified is not a matrix.")
    if (dim(interval)[2] != 2)
      stop("The interval specified is not a valid matrix.\nThe number of columns should be equal to 2.")
    crows <- dim(interval)[1]
    for (i in 1:(crows - 1)) {
      if (!(abs(interval[i, 2] - interval[i + 1, 1]) < 1e-04)) {
        interval[i + 1, 1] <- interval[i, 2]
      }
    }
    interval
  }

  get.intervals <- function(xvar, xcut.points) {
    if (!is.vector(xcut.points)) stop("The interval is not a vector.")
    if (any((xcut.points < min(xvar)) | any(xcut.points > max(xvar)))) {
      stop(paste("The specified `xcut.points' are not within the range of the x: (",
                 min(xvar), " , ", max(xvar), ")"))
    }
    extra <- (max(xvar) - min(xvar)) / 1e+05
    int <- c(min(xvar), xcut.points, (max(xvar) + 2 * extra))
    ii <- 1:(length(int) - 1)
    r <- 2:length(int)
    x1 <- int[ii]
    xr <- int[r] - extra
    if (any(x1 > xr)) stop("The interval is are not in a increasing order.")
    cbind(x1, xr)
  }

  deparen <- function(expr) {
    while (is.language(expr) && !is.name(expr) &&
           deparse(expr[[1L]])[1L] == "(") expr <- expr[[2L]]
    expr
  }

  if (is.null(object) && is.null(resid))
    stop("A fitted object with resid() method or the argument resid should be used \n")
  resid <- if (is.null(object)) resid else stats::resid(object)
  DataExist <- FALSE
  if (!is.null(object) && any(grepl("data", names(object$call))) &&
      !(object$call["data"] == "sys.parent()()")) {
    DaTa <- eval(object$call[["data"]])
    DataExist <- TRUE
  }
  if (!grepl("$", deparse(substitute(xvar)), fixed = TRUE) &&
      !grepl("~", deparse(substitute(xvar)), fixed = TRUE) && DataExist) {
    xvar <- eval(substitute(xvar), envir = as.environment(DaTa))
  }
  if (is.null(xvar)) {
    qq <- as.data.frame(stats::qqnorm(resid, plot = FALSE))
    qq$y <- qq$y - qq$x
    level <- 0.95
    lz <- -xlim.all
    hz <- xlim.all
    dz <- 0.25
    z <- seq(lz, hz, dz)
    p <- stats::pnorm(z)
    se <- (1 / stats::dnorm(z)) * (sqrt(p * (1 - p) / length(qq$y)))
    low <- stats::qnorm((1 - level) / 2) * se
    high <- -low

    lower_interp <- stats::approx(z, low, xout = qq$x)$y
    upper_interp <- stats::approx(z, high, xout = qq$x)$y
    outside <- (qq$y < lower_interp) | (qq$y > upper_interp)
    n_outside <- sum(outside, na.rm = TRUE)
    total_outside <- n_outside

    plot(qq$x, qq$y, ylab = "Deviation", xlab = "Unit normal quantile",
         xlim = c(-xlim.all, xlim.all), ylim = c(-ylim.all, ylim.all),
         cex = cex, pch = pch, bg = bg, cex.lab = cex.lab)
    graphics::grid(lty = "solid")
    graphics::abline(0, 0, lty = 2, col = col)
    graphics::abline(0, 1e+05, lty = 2, col = col)
    graphics::lines(z, low, lty = 2)
    graphics::lines(z, high, lty = 2)
    s_right <- 0
    s_left <- 0
    if (line == TRUE) {
      fit <- stats::lm(qq$y ~ qq$x + I(qq$x^2) + I(qq$x^3))
      s <- stats::spline(qq$x, stats::fitted(fit))
      flags <- s$x > -xlim.all & s$x < xlim.all
      graphics::lines(list(x = s$x[flags], y = s$y[flags]), col = col, lwd = 0.5)
      s_right <- abs(qq$y[qq$x > 0])
      s_left  <- abs(qq$y[qq$x < 0])
    }
    return(invisible(list(coef = stats::coef(fit), n_outside = total_outside,
                          n_total = length(qq$y),
                          right_tail_residual = sum(s_right),
                          left_tail_residual = sum(s_left))))
  }

  # Formula / factor conditioning branches (kept for completeness).
  stop("my_wp(): conditioning on xvar is not used by the gamlssTFCE pipeline.")
}

#' Worm-plot envelope statistics without a graphics device (internal)
#'
#' The computational core of `my_wp()`'s unconditional (`xvar = NULL`) branch,
#' with every drawing call removed: `qqnorm(plot = FALSE)`, the envelope
#' arithmetic, the out-of-envelope count, the cubic fit and the tail-residual
#' sums are expression-for-expression the same as in `my_wp()`, so the returned
#' numbers are bit-identical - but no device is opened. Used by
#' [get_wp_outenvelope_percentage()], which previously had to divert `my_wp()`'s
#' drawing to a throwaway `pdf(NULL)` device once per candidate model.
#'
#' @param resid Numeric vector of finite (quantile) residuals.
#' @param xlim.all Envelope half-width on the unit-normal-quantile axis.
#'
#' @return A list with `coef`, `n_outside`, `n_total`, `right_tail_residual`
#'   and `left_tail_residual`, exactly as `my_wp()` returns them.
#'
#' @keywords internal
#' @noRd
wp_envelope_stats <- function(resid, xlim.all = 4) {
  qq <- as.data.frame(stats::qqnorm(resid, plot = FALSE))
  qq$y <- qq$y - qq$x
  level <- 0.95
  lz <- -xlim.all
  hz <- xlim.all
  dz <- 0.25
  z <- seq(lz, hz, dz)
  p <- stats::pnorm(z)
  se <- (1 / stats::dnorm(z)) * (sqrt(p * (1 - p) / length(qq$y)))
  low <- stats::qnorm((1 - level) / 2) * se
  high <- -low

  lower_interp <- stats::approx(z, low, xout = qq$x)$y
  upper_interp <- stats::approx(z, high, xout = qq$x)$y
  outside <- (qq$y < lower_interp) | (qq$y > upper_interp)
  n_outside <- sum(outside, na.rm = TRUE)

  fit <- stats::lm(qq$y ~ qq$x + I(qq$x^2) + I(qq$x^3))
  s_right <- abs(qq$y[qq$x > 0])
  s_left  <- abs(qq$y[qq$x < 0])

  list(coef = stats::coef(fit), n_outside = n_outside,
       n_total = length(qq$y),
       right_tail_residual = sum(s_right),
       left_tail_residual = sum(s_left))
}
