# Scalp topoplot visualisation for the GAMLSS-TFCE results.
#
# The rendering follows the EEGLAB topoplot() conventions (and the project's
# interactive HTML dashboard, which emulates them): electrode positions are
# projected onto the unit head disc, the per-electrode statistic is
# interpolated over the disc with inverse-distance weighting, coloured with
# the MATLAB parula colormap, and clipped at the head circle with a soft rim.
# Raw-significant electrodes are drawn as filled amber dots and
# TFCE-significant electrodes as white rings, so the uncorrected and the
# corrected inference can be read from the same map.

# MATLAB parula colormap, 64 RGB control points in [0, 1].
.parula64 <- matrix(c(
  0.2081, 0.1663, 0.5292, 0.2116, 0.1898, 0.5777,
  0.2123, 0.2138, 0.6270, 0.2081, 0.2386, 0.6771,
  0.1959, 0.2645, 0.7279, 0.1707, 0.2919, 0.7792,
  0.1253, 0.3242, 0.8303, 0.0591, 0.3598, 0.8683,
  0.0117, 0.3875, 0.8820, 0.0060, 0.4086, 0.8828,
  0.0165, 0.4266, 0.8786, 0.0329, 0.4430, 0.8720,
  0.0498, 0.4586, 0.8641, 0.0629, 0.4737, 0.8554,
  0.0723, 0.4887, 0.8467, 0.0779, 0.5040, 0.8384,
  0.0793, 0.5200, 0.8312, 0.0749, 0.5375, 0.8263,
  0.0641, 0.5570, 0.8240, 0.0488, 0.5772, 0.8228,
  0.0343, 0.5966, 0.8199, 0.0265, 0.6137, 0.8135,
  0.0239, 0.6287, 0.8038, 0.0231, 0.6418, 0.7913,
  0.0228, 0.6535, 0.7768, 0.0267, 0.6642, 0.7607,
  0.0384, 0.6743, 0.7436, 0.0590, 0.6838, 0.7254,
  0.0843, 0.6928, 0.7062, 0.1133, 0.7015, 0.6859,
  0.1453, 0.7098, 0.6646, 0.1801, 0.7177, 0.6424,
  0.2178, 0.7250, 0.6193, 0.2586, 0.7317, 0.5954,
  0.3022, 0.7376, 0.5712, 0.3482, 0.7424, 0.5473,
  0.3953, 0.7459, 0.5244, 0.4420, 0.7481, 0.5033,
  0.4871, 0.7491, 0.4840, 0.5300, 0.7491, 0.4661,
  0.5709, 0.7485, 0.4494, 0.6099, 0.7473, 0.4337,
  0.6473, 0.7456, 0.4188, 0.6834, 0.7435, 0.4044,
  0.7184, 0.7411, 0.3905, 0.7525, 0.7384, 0.3768,
  0.7858, 0.7356, 0.3633, 0.8185, 0.7327, 0.3498,
  0.8507, 0.7299, 0.3360, 0.8824, 0.7274, 0.3217,
  0.9139, 0.7258, 0.3063, 0.9450, 0.7261, 0.2886,
  0.9739, 0.7314, 0.2666, 0.9938, 0.7455, 0.2403,
  0.9990, 0.7653, 0.2164, 0.9955, 0.7861, 0.1967,
  0.9880, 0.8066, 0.1794, 0.9789, 0.8271, 0.1633,
  0.9697, 0.8481, 0.1475, 0.9626, 0.8705, 0.1309,
  0.9589, 0.8949, 0.1132, 0.9598, 0.9218, 0.0948,
  0.9661, 0.9514, 0.0755, 0.9763, 0.9831, 0.0538
), ncol = 3, byrow = TRUE)

#' MATLAB parula colour palette
#'
#' Generates `n` colours by linear RGB interpolation of the 64 control points
#' of MATLAB's default `parula` colormap - the colormap used by EEGLAB
#' topoplots and by the topoplot functions of this package.
#'
#' @param n Number of colours to generate (default 256).
#'
#' @return A character vector of `n` hex colours running from dark blue
#'   (lowest values) through green to yellow (highest values).
#'
#' @family visualisation
#'
#' @examples
#' parula_palette(5)
#' image(matrix(1:100, ncol = 1), col = parula_palette(100), axes = FALSE)
#'
#' @export
parula_palette <- function(n = 256) {
  stopifnot(is.numeric(n), length(n) == 1, n >= 1)
  ramp <- grDevices::colorRampPalette(
    grDevices::rgb(.parula64[, 1], .parula64[, 2], .parula64[, 3]),
    space = "rgb")
  ramp(n)
}

#' Project electrode positions onto the unit head disc
#'
#' Converts electrode positions into the 2-D top-view layout used by scalp
#' topoplots, following the EEGLAB `topoplot()` conventions: the nose points
#' up, the left ear is on the left, and every radius is squeezed so the
#' outermost electrode sits just inside the head circle (drawn at radius 1).
#'
#' Three kinds of input are understood, tried in this order:
#' \enumerate{
#'   \item A data frame that already has `x` and `y` columns - taken as a
#'         ready-made layout in head-disc coordinates and passed through
#'         unchanged.
#'   \item A data frame with polar `theta` (degrees) and `radius` columns, as
#'         read from an EEGLAB `.ced` file by [parse_electrode_positions()]:
#'         projected as `x = r sin(theta)`, `y = r cos(theta)` and squeezed
#'         by `max(radius) * squeeze`.
#'   \item A data frame with Cartesian `X`, `Y`, `Z` columns (X towards the
#'         nose, Y towards the left ear, Z up), e.g. the `positions` element
#'         of [simulate_scalp_dataset()]: projected azimuthal-equidistantly
#'         from the vertex and squeezed the same way.
#' }
#'
#' @param positions Electrode positions data frame (see Details). If a
#'   `Number` column is present it provides the electrode IDs, otherwise the
#'   row order does; a `labels` column, if present, provides the labels.
#' @param squeeze Multiplier applied to the maximum electrode radius to set
#'   the plot radius (default 1.02, i.e. the outermost electrode ends up at
#'   normalised radius 1/1.02, just inside the head circle) - exactly the
#'   squeeze EEGLAB's `topoplot()` applies.
#'
#' @return A data frame with one row per electrode and columns `electrode`
#'   (ID), `label`, `x` and `y` (head-disc coordinates; the head circle has
#'   radius 1).
#'
#' @family visualisation
#'
#' @examples
#' pos <- data.frame(Number = 1:3, labels = c("Fz", "Cz", "Pz"),
#'                   theta = c(0, 0, -180), radius = c(0.25, 0, 0.25))
#' topoplot_layout(pos)
#'
#' @export
topoplot_layout <- function(positions, squeeze = 1.02) {
  stopifnot(is.data.frame(positions), nrow(positions) >= 1)

  electrode <- if ("Number" %in% names(positions)) {
    positions$Number
  } else {
    seq_len(nrow(positions))
  }
  label <- if ("labels" %in% names(positions)) {
    as.character(positions$labels)
  } else {
    as.character(electrode)
  }

  if (all(c("x", "y") %in% names(positions))) {
    return(data.frame(electrode = electrode, label = label,
                      x = positions$x, y = positions$y,
                      stringsAsFactors = FALSE))
  }

  has_polar <- all(c("theta", "radius") %in% names(positions)) &&
    any(is.finite(positions$radius) & positions$radius > 0)

  if (has_polar) {
    th <- positions$theta * pi / 180
    r  <- positions$radius
    x  <- r * sin(th)
    y  <- r * cos(th)
  } else if (all(c("X", "Y", "Z") %in% names(positions))) {
    d <- sqrt(positions$X^2 + positions$Y^2 + positions$Z^2)
    d[d == 0] <- 1                       # electrode at the origin -> vertex
    az   <- atan2(positions$Y, positions$X)
    elev <- asin(pmin(1, pmax(-1, positions$Z / d)))
    r    <- 0.5 - elev / pi              # vertex -> 0, equator -> 0.5
    x    <- -r * sin(az)                 # +Y (left ear) -> plotted left
    y    <-  r * cos(az)                 # +X (nose) -> plotted up
  } else {
    stop("`positions` needs either x/y, theta/radius, or X/Y/Z columns.")
  }

  plotrad <- max(sqrt(x^2 + y^2))
  if (!is.finite(plotrad) || plotrad <= 0) plotrad <- 1
  plotrad <- plotrad * squeeze

  data.frame(electrode = electrode, label = label,
             x = x / plotrad, y = y / plotrad,
             stringsAsFactors = FALSE)
}

#' Inverse-distance-weighted field over the head disc (internal)
#'
#' Interpolates per-electrode values onto a square grid covering the head
#' disc, exactly as the interactive dashboard does: inverse-distance
#' weighting with the given power over all finite-valued electrodes, `NA`
#' outside `rim`, and an alpha channel fading linearly from 1 at radius 1 to
#' 0 at `rim`. Grid rows run from the top of the head down, so the matrices
#' can be handed to [grDevices::as.raster()] directly.
#'
#' @param layout Layout data frame from [topoplot_layout()].
#' @param values Numeric vector aligned with `layout` rows (NAs allowed).
#' @param grid_n Grid resolution per axis.
#' @param half Half-width of the grid in head-disc units.
#' @param rim Radius at which the field is clipped.
#' @param power Inverse-distance weighting exponent.
#'
#' @return A list with `x`, `y` (grid axes; `y` descending), `z` and `alpha`
#'   (`grid_n` x `grid_n` matrices).
#'
#' @keywords internal
#' @noRd
topoplot_idw_field <- function(layout, values, grid_n = 160, half = 1.05,
                               rim = 1.02, power = 3) {
  gx <- seq(-half, half, length.out = grid_n)
  gy <- seq(half, -half, length.out = grid_n)
  px <- rep(gx, times = grid_n)          # x cycles fastest (row-major)
  py <- rep(gy, each = grid_n)
  rpix <- sqrt(px^2 + py^2)

  ok <- is.finite(values)
  z  <- rep(NA_real_, grid_n * grid_n)

  if (any(ok)) {
    ex <- layout$x[ok]
    ey <- layout$y[ok]
    ev <- values[ok]

    d2 <- outer(px, ex, "-")^2 + outer(py, ey, "-")^2
    w  <- d2^(-power / 2)
    z  <- as.vector(w %*% ev) / rowSums(w)

    # A grid point that lands on an electrode gets that electrode's value
    # (the general formula degenerates to Inf/Inf there).
    hits <- which(d2 < 1e-9, arr.ind = TRUE)
    if (nrow(hits) > 0) z[hits[, 1]] <- ev[hits[, 2]]
  }

  z[rpix > rim] <- NA_real_
  alpha <- pmax(0, pmin(1, 1 - (rpix - 1) / (rim - 1)))
  alpha[rpix <= 1] <- 1

  list(x = gx, y = gy,
       z     = matrix(z,     nrow = grid_n, byrow = TRUE),
       alpha = matrix(alpha, nrow = grid_n, byrow = TRUE))
}

#' Align a per-electrode vector with a topoplot layout (internal)
#'
#' Named vectors are matched to `layout$electrode` by name; unnamed vectors
#' of the right length are taken in layout order.
#'
#' @param v Numeric or logical vector (or `NULL`, passed through).
#' @param layout Layout data frame from [topoplot_layout()].
#' @param what Argument name for error messages.
#'
#' @return A vector of `nrow(layout)` values aligned with the layout rows.
#'
#' @keywords internal
#' @noRd
align_to_layout <- function(v, layout, what = "values") {
  if (is.null(v)) return(NULL)
  if (!is.null(names(v))) {
    out <- v[as.character(layout$electrode)]
  } else if (length(v) == nrow(layout)) {
    out <- v
  } else {
    stop(sprintf(
      "`%s` must be named by electrode ID or have one entry per electrode.",
      what))
  }
  unname(out)
}

#' Draw the head outline: circle, nose and ears (internal)
#'
#' @param col Line colour.
#' @param lwd Line width.
#'
#' @keywords internal
#' @noRd
draw_head_outline <- function(col = "grey25", lwd = 2) {
  t <- seq(0, 2 * pi, length.out = 181)
  graphics::lines(cos(t), sin(t), col = col, lwd = lwd)

  nose_th <- 10 * pi / 180                       # nose base at +/- 10 degrees
  graphics::lines(c(-sin(nose_th), 0, sin(nose_th)),
                  c(cos(nose_th), 1.105, cos(nose_th)),
                  col = col, lwd = lwd)

  te <- seq(-pi / 2, pi / 2, length.out = 31)    # ear half-ellipses
  for (side in c(-1, 1)) {
    graphics::lines(side * (1 + 0.066 * cos(te)), 0.145 * sin(te),
                    col = col, lwd = lwd)
  }
}

#' Scalp topoplot of a per-electrode statistic
#'
#' Draws a single EEGLAB-style topographic map of one per-electrode value
#' (a p-value map, an LRT map, a TFCE map, ...): the statistic is
#' interpolated over the head disc with inverse-distance weighting, coloured
#' with [parula_palette()] (by default), and clipped at the head circle with
#' a soft rim; the head outline (circle, nose, ears) and one marker per
#' electrode are drawn on top. Electrodes flagged in `filled` are drawn as
#' filled amber dots (the convention for raw-significant electrodes) and
#' electrodes flagged in `ringed` get a white ring (the convention for
#' TFCE-significant electrodes), so both inferences can be read from one
#' map. `NA` values are simply left out of the interpolation.
#'
#' This is the low-level workhorse; [plot_gamlss_topoplot()] wires it
#' directly to the result objects of [run_gamlss_tfce()] and
#' [run_gamlss_raw_pvalues()], and [plot_gamlss_topoplots()] arranges several
#' maps on one page.
#'
#' @param values Numeric vector of per-electrode values, named by electrode
#'   ID (or unnamed, in `positions` order).
#' @param positions Electrode positions (any format accepted by
#'   [topoplot_layout()]).
#' @param zlim Length-2 numeric giving the colour range; defaults to the
#'   finite range of `values`.
#' @param palette Either a function `n -> colours` or a vector of colours to
#'   interpolate. Default [parula_palette].
#' @param filled Optional logical vector (named by electrode ID or in
#'   `positions` order): electrodes drawn as filled amber dots, e.g.
#'   raw-significant electrodes.
#' @param ringed Optional logical vector, same conventions: electrodes
#'   marked with a white ring, e.g. TFCE-significant electrodes.
#' @param main Plot title.
#' @param labels `FALSE` (default) for no electrode labels, `TRUE` to print
#'   each electrode's label from the layout, or a character vector of custom
#'   labels.
#' @param colorbar Draw a horizontal colourbar under the head (default
#'   `TRUE`).
#' @param colorbar_label Text centred under the colourbar.
#' @param colorbar_mark Optional value marked with a tick on the colourbar
#'   (e.g. 0.05 on a p-value map).
#' @param annotation Optional single line of text drawn beneath the
#'   colourbar (used by [plot_gamlss_topoplot()] for the significant-count
#'   summary).
#' @param grid_n Interpolation grid resolution per axis (default 160, as in
#'   the reference implementation).
#' @param idw_power Inverse-distance weighting exponent (default 3).
#' @param head_col Colour of the head outline and markers' neutral parts.
#' @param dot_col Fill colour of the plain electrode markers.
#' @param filled_col Fill colour of the `filled` markers (default amber).
#' @param ring_col Colour of the `ringed` rings (default white).
#' @param cex Base size of the electrode markers.
#'
#' @return Invisibly, a list with `layout` (the projected electrode
#'   positions), `field` (the interpolation grid: `x`, `y`, `z`, `alpha`)
#'   and `zlim` (the colour range actually used).
#'
#' @family visualisation
#'
#' @examples
#' sim <- simulate_scalp_dataset(n_subjects = 12, n_electrodes = 16, seed = 1)
#' pvals <- setNames(runif(16), 1:16)
#' plot_topoplot(pvals, sim$positions,
#'               zlim = c(0, 1), colorbar_mark = 0.05,
#'               colorbar_label = "p-value", main = "Synthetic map",
#'               filled = pvals < 0.05)
#'
#' @export
plot_topoplot <- function(values, positions,
                          zlim = NULL, palette = parula_palette,
                          filled = NULL, ringed = NULL,
                          main = NULL, labels = FALSE,
                          colorbar = TRUE, colorbar_label = "",
                          colorbar_mark = NULL, annotation = NULL,
                          grid_n = 160, idw_power = 3,
                          head_col = "grey25", dot_col = "#0F172A",
                          filled_col = "#C98500", ring_col = "#FFFFFF",
                          cex = 1) {
  layout <- topoplot_layout(positions)
  v      <- as.numeric(align_to_layout(values, layout, "values"))
  fill   <- align_to_layout(filled, layout, "filled")
  ring   <- align_to_layout(ringed, layout, "ringed")

  if (is.null(zlim)) {
    fin <- v[is.finite(v)]
    zlim <- if (length(fin) > 0) range(fin) else c(0, 1)
  }
  lo <- zlim[1]
  hi <- if (zlim[2] > zlim[1]) zlim[2] else zlim[1] + 1

  pal <- if (is.function(palette)) {
    palette(256L)
  } else {
    grDevices::colorRampPalette(palette)(256L)
  }
  prgb <- grDevices::col2rgb(pal)

  fld <- topoplot_idw_field(layout, v, grid_n = grid_n, power = idw_power)

  # Field colours: palette index from the clamped value, alpha from the rim
  # fade; NA cells (outside the head, or no data at all) stay transparent.
  f   <- pmin(1, pmax(0, (fld$z - lo) / (hi - lo)))
  idx <- 1L + as.integer(round(f * 255))
  col <- matrix("#FFFFFF00", nrow = grid_n, ncol = grid_n)
  okc <- is.finite(idx)
  col[okc] <- grDevices::rgb(prgb[1, idx[okc]], prgb[2, idx[okc]],
                             prgb[3, idx[okc]],
                             alpha = round(255 * fld$alpha[okc]),
                             maxColorValue = 255)

  ybot <- -1.2
  if (colorbar) ybot <- -1.5
  if (!is.null(annotation)) ybot <- ybot - 0.16

  opar <- graphics::par(mar = c(0.2, 0.2, if (is.null(main)) 0.4 else 1.6,
                                0.2))
  on.exit(graphics::par(opar), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(-1.25, 1.25), ylim = c(ybot, 1.18),
                        asp = 1)

  graphics::rasterImage(grDevices::as.raster(col),
                        -1.05, -1.05, 1.05, 1.05, interpolate = TRUE)
  draw_head_outline(col = head_col)

  # Markers: rings first (under the dots), then amber / plain dots on top.
  if (!is.null(ring)) {
    k <- which(ring %in% TRUE)
    if (length(k) > 0) {
      graphics::points(layout$x[k], layout$y[k], pch = 1, cex = 2.1 * cex,
                       col = ring_col, lwd = 2)
    }
  }
  is_fill <- if (is.null(fill)) rep(FALSE, nrow(layout)) else fill %in% TRUE
  graphics::points(layout$x[!is_fill], layout$y[!is_fill], pch = 21,
                   cex = 0.7 * cex, bg = dot_col,
                   col = "#FFFFFF8C", lwd = 0.8)
  if (any(is_fill)) {
    graphics::points(layout$x[is_fill], layout$y[is_fill], pch = 21,
                     cex = 0.95 * cex, bg = filled_col,
                     col = "#FFFFFFE6", lwd = 1.2)
  }

  if (!identical(labels, FALSE)) {
    lab <- if (isTRUE(labels)) layout$label else as.character(labels)
    graphics::text(layout$x, layout$y + 0.06, lab, cex = 0.5 * cex,
                   col = head_col, pos = 3, offset = 0.15)
  }

  if (!is.null(main)) graphics::title(main = main, line = 0.4, cex.main = 1)

  if (colorbar) {
    graphics::rasterImage(grDevices::as.raster(matrix(pal, nrow = 1)),
                          -0.55, -1.31, 0.55, -1.24, interpolate = TRUE)
    graphics::rect(-0.55, -1.31, 0.55, -1.24, border = head_col, lwd = 0.6)
    if (!is.null(colorbar_mark) && colorbar_mark >= lo &&
        colorbar_mark <= hi) {
      mx <- -0.55 + 1.1 * (colorbar_mark - lo) / (hi - lo)
      graphics::segments(mx, -1.31, mx, -1.24, col = head_col, lwd = 1.6)
    }
    fmt <- function(x) format(signif(x, 4), trim = TRUE)
    graphics::text(-0.58, -1.275, fmt(lo), adj = c(1, 0.5), cex = 0.65)
    graphics::text(0.58, -1.275, fmt(hi), adj = c(0, 0.5), cex = 0.65)
    if (nzchar(colorbar_label)) {
      lab <- colorbar_label
      if (!is.null(colorbar_mark)) {
        lab <- sprintf("%s, tick at %s", lab, fmt(colorbar_mark))
      }
      graphics::text(0, -1.42, lab, cex = 0.65, col = head_col)
    }
  }

  if (!is.null(annotation)) {
    graphics::text(0, ybot + 0.05, annotation, cex = 0.7, col = head_col)
  }

  invisible(list(layout = layout, field = fld, zlim = c(lo, hi)))
}

#' Resolve which per-electrode statistic to interpolate (internal)
#'
#' The exact field-selection logic behind [plot_gamlss_topoplot()]'s `what`
#' argument (including the `"auto"` default and the two `stop()` messages),
#' factored out so the static base-R path and the interactive HTML dashboard
#' resolve a `what` identically and can never disagree about it.
#'
#' @param tfce,raw As in [plot_gamlss_topoplot()].
#' @param what One `plot_gamlss_topoplot()` `what` level (already passed
#'   through `match.arg()` by the caller; `"auto"` included).
#'
#' @return A list with `what` (the resolved level - never `"auto"`),
#'   `values`, `p_field` and `label`.
#'
#' @keywords internal
#' @noRd
resolve_gamlss_topoplot_field <- function(tfce, raw, what) {
  if (is.null(tfce) && is.null(raw)) {
    stop("Supply `tfce` (run_gamlss_tfce result), `raw` ",
         "(run_gamlss_raw_pvalues result), or both.")
  }
  if (what == "auto") what <- if (!is.null(raw)) "raw_pvalues" else "pvalues"

  need <- function(x, nm) {
    if (is.null(x)) {
      stop(sprintf("`what = \"%s\"` needs the `%s` result.", what, nm))
    }
    x
  }
  values <- switch(what,
    raw_pvalues   = need(raw, "raw")$raw_pvalues,
    LRT           = need(raw, "raw")$LRT,
    pvalues       = need(tfce, "tfce")$pvalues,
    observed_lrt  = need(tfce, "tfce")$observed_lrt,
    observed_tfce = need(tfce, "tfce")$observed_tfce)
  if (is.null(values)) {
    stop(sprintf("The supplied result has no `%s` element.", what))
  }

  p_field <- what %in% c("raw_pvalues", "pvalues")
  label <- switch(what,
    raw_pvalues   = "p-value (uncorrected)",
    pvalues       = "p-value (TFCE-corrected)",
    observed_lrt  = "observed LRT",
    observed_tfce = "observed TFCE score",
    LRT           = "observed LRT")

  list(what = what, values = values, p_field = p_field, label = label)
}

#' Significant-electrode count annotation (internal)
#'
#' The exact "significant electrodes - ..." summary line built by
#' [plot_gamlss_topoplot()], factored out so the static plot and the
#' interactive HTML dashboard show byte-identical wording.
#'
#' @param tfce,raw As in [plot_gamlss_topoplot()].
#' @param n_electrodes Total electrode count for the "(of %d)" suffix.
#'
#' @return A character scalar, or `NULL` if neither `tfce` nor `raw` is
#'   supplied (unreachable once `resolve_gamlss_topoplot_field()` has
#'   already run, since that errors first).
#'
#' @keywords internal
#' @noRd
gamlss_topoplot_annotation <- function(tfce, raw, n_electrodes) {
  parts <- character(0)
  if (!is.null(raw)) {
    parts <- c(parts, sprintf("raw: %d", sum(raw$raw_significant %in% TRUE)))
  }
  if (!is.null(tfce)) {
    parts <- c(parts, sprintf("TFCE: %d", sum(tfce$significant %in% TRUE)))
  }
  if (length(parts) == 0) return(NULL)
  sprintf("significant electrodes - %s (of %d)",
         paste(parts, collapse = ", "), n_electrodes)
}

#' Every per-electrode statistic available for the interactive dashboard (internal)
#'
#' Unlike `resolve_gamlss_topoplot_field()` (which resolves *one* `what`
#' level, erroring if it is unavailable), this lists *every* level that is
#' actually usable - i.e. its source object was supplied *and* has that
#' field - in the fixed enum order (`raw_pvalues`, `pvalues`, `observed_lrt`,
#' `observed_tfce`, `LRT`). Drives the interactive dashboard's feature
#' selector; not used by the static plotting path.
#'
#' @param tfce,raw As in [plot_gamlss_topoplot()].
#'
#' @return A named list (names = feature keys) of lists with `key`, `label`,
#'   `p_field`, `mark` and `source` (`"raw"` or `"tfce"`).
#'
#' @keywords internal
#' @noRd
gamlss_topoplot_feature_defs <- function(tfce, raw) {
  defs <- list()
  add <- function(key, label, p_field, mark, source) {
    defs[[key]] <<- list(key = key, label = label, p_field = p_field,
                         mark = mark, source = source)
  }
  if (!is.null(raw)  && !is.null(raw$raw_pvalues)) {
    add("raw_pvalues", "p-value (uncorrected)", TRUE, 0.05, "raw")
  }
  if (!is.null(tfce) && !is.null(tfce$pvalues)) {
    add("pvalues", "p-value (TFCE-corrected)", TRUE, 0.05, "tfce")
  }
  if (!is.null(tfce) && !is.null(tfce$observed_lrt)) {
    add("observed_lrt", "observed LRT", FALSE, NULL, "tfce")
  }
  if (!is.null(tfce) && !is.null(tfce$observed_tfce)) {
    add("observed_tfce", "observed TFCE score", FALSE, NULL, "tfce")
  }
  if (!is.null(raw)  && !is.null(raw$LRT)) {
    add("LRT", "observed LRT", FALSE, NULL, "raw")
  }
  defs
}

#' Topoplot of a GAMLSS-TFCE result (raw and/or corrected)
#'
#' Draws the same map the project's interactive dashboard shows for one
#' effect, straight from the result objects of this package: the interpolated
#' statistic field (by default the p-value map), filled amber dots on
#' raw-significant electrodes (uncorrected p < alpha, from a
#' [run_gamlss_raw_pvalues()] result), white rings on TFCE-significant
#' electrodes (from a [run_gamlss_tfce()] result), a parula colourbar with a
#' tick at 0.05 for p-value maps, and a significant-electrode count line.
#' Supply either result alone, or both to overlay the corrected inference on
#' the raw field exactly as the dashboard does.
#'
#' @param positions Electrode positions (any format accepted by
#'   [topoplot_layout()]), e.g. from [parse_electrode_positions()] or the
#'   `positions` element of [simulate_scalp_dataset()].
#' @param tfce Optional result of [run_gamlss_tfce()] (or
#'   [tfce_correct_one_effect()] / one effect of [run_hierarchical_tfce()]).
#'   Provides the `pvalues` / `observed_lrt` / `observed_tfce` fields and the
#'   white-ring `significant` markers.
#' @param raw Optional result of [run_gamlss_raw_pvalues()]. Provides the
#'   `raw_pvalues` / `LRT` fields and the amber-dot `raw_significant`
#'   markers.
#' @param what Which per-electrode statistic to interpolate:
#'   \describe{
#'     \item{`"auto"` (default)}{`raw_pvalues` when `raw` is supplied
#'       (matching the dashboard, which shows the raw p-value field with the
#'       TFCE inference overlaid), otherwise the corrected `pvalues`.}
#'     \item{`"raw_pvalues"`, `"LRT"`}{Fields of the `raw` result.}
#'     \item{`"pvalues"`, `"observed_lrt"`, `"observed_tfce"`}{Fields of the
#'       `tfce` result.}
#'   }
#'   When `interactive = TRUE`, `what` only sets the dashboard's *initial*
#'   feature - every available level is then switchable client-side.
#' @param main Plot title; defaults to a description of `what`.
#' @param counts Add the "significant electrodes" summary line under the
#'   colourbar (default `TRUE`).
#' @param interactive Logical (default `FALSE`). If `TRUE`, skip the base-R
#'   plot and instead build a self-contained interactive HTML dashboard -
#'   the parula field recomputed client-side for whichever statistic is
#'   selected, an SVG head outline, per-electrode hover/click tooltips (raw,
#'   TFCE-corrected and GAMLSS-fit diagnostics), a feature selector reusing
#'   the `what` levels, and a dark/light theme toggle - written to `file`.
#'   No extra package dependencies: the HTML/CSS/JS is generated entirely in
#'   R (a hand-rolled internal JSON serializer embeds the per-electrode
#'   data); the page pulls in only two Google Fonts over the network, with a
#'   system-font fallback if that fails. `...` is not forwarded when
#'   `interactive = TRUE` (its feature selector supersedes a single
#'   `what`/`zlim`/colour choice). See the "Interactive HTML dashboard"
#'   section below.
#' @param file Path the HTML file is written to when `interactive = TRUE`.
#'   Defaults to a fresh [tempfile()]. Ignored when `interactive = FALSE`.
#' @param open Open `file` in the system browser after writing it, via
#'   [utils::browseURL()]. Defaults to [base::interactive()], i.e. it
#'   auto-opens only in an interactive R session and never during
#'   `R CMD check`, `Rscript`, or other batch/automated runs. A failure to
#'   launch a browser (e.g. a headless environment) is downgraded to a
#'   `warning()`, not an error. Ignored when `interactive = FALSE`.
#' @param ... Further arguments passed on to [plot_topoplot()] (`zlim`,
#'   `labels`, `grid_n`, colours, ...) when `interactive = FALSE`. Defaults
#'   chosen here - `zlim = c(0, 1)` and a 0.05 colourbar mark for p-value
#'   maps, the field-appropriate colourbar label, and the significance
#'   markers - can all be overridden. Ignored when `interactive = TRUE`.
#'
#' @return When `interactive = FALSE` (default), invisibly the
#'   [plot_topoplot()] return value, as before. When `interactive = TRUE`,
#'   invisibly the character path of the HTML file written (`file`); no S3
#'   print method is attached - inspect or pass it on directly (e.g. to
#'   [utils::browseURL()] yourself).
#'
#' @section Interactive HTML dashboard:
#' Setting `interactive = TRUE` trades the static plot for a self-contained
#' HTML page you can open in any browser. It embeds every statistic already
#' present on `tfce`/`raw` for every electrode (not just the one selected by
#' `what`), so the feature selector, colourbar and tooltip can all update
#' client-side without contacting R again. The page needs no server and no
#' other files - copy it anywhere, or attach it to an email/report.
#'
#' @family visualisation
#'
#' @examples
#' \donttest{
#' sim <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 8, seed = 1)
#' tfce_res <- run_gamlss_tfce(
#'   data = sim$data, response = "y",
#'   formula_rhs = "group + sex + age", effect = "group",
#'   family_per_electrode = "NO",
#'   NNmatrix = sim$NNmatrix, A = sim$A,
#'   cfg = tfce_config(list(n_permutations = 20, n_cores = 2,
#'                          verbose = FALSE)),
#'   verbose = FALSE)
#' raw_res <- run_gamlss_raw_pvalues(
#'   data = sim$data, response = "y",
#'   formula_rhs = "group + sex + age", effect = "group",
#'   family_per_electrode = "NO", verbose = FALSE)
#'
#' # The dashboard view: raw p-value field, amber = raw-significant,
#' # white ring = TFCE-significant.
#' plot_gamlss_topoplot(sim$positions, tfce = tfce_res, raw = raw_res,
#'                      main = "Group effect")
#'
#' # Corrected p-values only.
#' plot_gamlss_topoplot(sim$positions, tfce = tfce_res, what = "pvalues")
#'
#' # Self-contained interactive HTML dashboard (never opens a browser here;
#' # in an interactive session, omit `open` to have it open automatically).
#' html_file <- plot_gamlss_topoplot(
#'   sim$positions, tfce = tfce_res, raw = raw_res,
#'   main = "Group effect", interactive = TRUE,
#'   file = tempfile(fileext = ".html"), open = FALSE)
#' file.exists(html_file)
#' }
#'
#' \dontrun{
#' # In an interactive session this opens the dashboard in your browser.
#' plot_gamlss_topoplot(sim$positions, tfce = tfce_res, raw = raw_res,
#'                      interactive = TRUE)
#' }
#'
#' @export
plot_gamlss_topoplot <- function(positions, tfce = NULL, raw = NULL,
                                 what = c("auto", "raw_pvalues", "pvalues",
                                          "observed_lrt", "observed_tfce",
                                          "LRT"),
                                 main = NULL, counts = TRUE,
                                 interactive = FALSE,
                                 file = tempfile(fileext = ".html"),
                                 open = base::interactive(), ...) {
  what <- match.arg(what)
  resolved <- resolve_gamlss_topoplot_field(tfce, raw, what)

  if (interactive) {
    html <- build_gamlss_topoplot_html(positions, tfce, raw, resolved, main,
                                       counts)
    return(write_topoplot_html(html, file, open))
  }

  annotation <- if (counts) {
    gamlss_topoplot_annotation(tfce, raw, length(resolved$values))
  } else {
    NULL
  }

  args <- list(...)
  defaults <- list(
    values         = resolved$values,
    positions      = positions,
    filled         = if (!is.null(raw)) raw$raw_significant,
    ringed         = if (!is.null(tfce)) tfce$significant,
    main           = if (is.null(main)) resolved$label else main,
    colorbar_label = resolved$label,
    annotation     = annotation)
  if (resolved$p_field) {
    defaults$zlim          <- c(0, 1)
    defaults$colorbar_mark <- 0.05
  }
  for (nm in names(defaults)) {
    if (!nm %in% names(args)) args[[nm]] <- defaults[[nm]]
  }
  invisible(do.call(plot_topoplot, args))
}

#' A page of topoplots (multiple effects or statistics)
#'
#' Arranges several topoplots on one page - the multi-map counterpart of
#' [plot_gamlss_topoplot()]. Accepts, as `x`:
#' \itemize{
#'   \item the result of [run_hierarchical_tfce()] - one map per effect
#'     (interaction, main effects, split effects; the `.meta` element is
#'     ignored);
#'   \item a named list of [run_gamlss_tfce()] / [run_gamlss_raw_pvalues()]
#'     results (they may be mixed);
#'   \item a named list of plain per-electrode numeric vectors.
#' }
#' List names become the panel titles.
#'
#' @param x What to plot (see above).
#' @param positions Electrode positions (any format accepted by
#'   [topoplot_layout()]), shared by all panels.
#' @param what Statistic passed on to [plot_gamlss_topoplot()] for
#'   result-object panels (default `"auto"`); ignored for plain numeric
#'   panels. When `interactive = TRUE` it only sets each map's *initial*
#'   statistic (maps that do not have it start on their own default instead
#'   of erroring); the dashboard's statistic selector takes over from there.
#' @param nrow,ncol Panel grid dimensions; by default close to square.
#'   Ignored when `interactive = TRUE` (the dashboard's Columns control
#'   replaces them).
#' @param titles Optional character vector of panel titles (recycled),
#'   overriding the list names.
#' @param interactive Logical (default `FALSE`). If `TRUE`, skip the base-R
#'   page and instead build a self-contained interactive HTML dashboard with
#'   one card per map, written to `file`: a **Maps** control toggles any
#'   subset of the maps on and off, a **Statistic** control switches which
#'   statistic drives every visible map at once (or "Auto", each map's own
#'   default; statistics sharing a label, such as the raw and TFCE runs'
#'   observed LRT, act as one option), and a **Columns** control arranges
#'   the grid (Auto packs responsively; 1-4 force a fixed column count).
#'   Every electrode keeps the full hover/click tooltip (raw, TFCE and
#'   GAMLSS-fit statistics), and the dark/light theme toggle works as in
#'   [plot_gamlss_topoplot()]. `...` is not forwarded when
#'   `interactive = TRUE`.
#' @param file Path the HTML file is written to when `interactive = TRUE`.
#'   Defaults to a fresh [tempfile()]. Ignored when `interactive = FALSE`.
#' @param open Open `file` in the system browser after writing it, via
#'   [utils::browseURL()]. Defaults to [base::interactive()], i.e. it
#'   auto-opens only in an interactive R session and never during batch or
#'   automated runs. Ignored when `interactive = FALSE`.
#' @param main Dashboard title when `interactive = TRUE` (defaults to
#'   "Scalp topoplots"). Ignored when `interactive = FALSE` (panel titles
#'   come from `titles`/`names(x)` either way).
#' @param ... Further arguments passed to every panel's
#'   [plot_gamlss_topoplot()] / [plot_topoplot()] call (`zlim`, `labels`,
#'   `grid_n`, colours, ...) when `interactive = FALSE`.
#'
#' @return When `interactive = FALSE` (default), invisibly `NULL`; called
#'   for its side effect of drawing the page, with the previous
#'   `par(mfrow)` setting restored on exit. When `interactive = TRUE`,
#'   invisibly the character path of the HTML file written (`file`).
#'
#' @family visualisation
#'
#' @examples
#' sim <- simulate_scalp_dataset(n_subjects = 12, n_electrodes = 16, seed = 1)
#' maps <- list(
#'   "map A" = setNames(runif(16), 1:16),
#'   "map B" = setNames(runif(16), 1:16))
#' plot_gamlss_topoplots(maps, sim$positions, zlim = c(0, 1))
#'
#' \donttest{
#' hres <- run_hierarchical_tfce(
#'   data = sim$data, response = "y",
#'   factor1 = "group", factor2 = "sex", covariate = "age",
#'   family_per_electrode = "NO",
#'   NNmatrix = sim$NNmatrix, A = sim$A,
#'   cfg = tfce_config(list(n_permutations = 20, n_cores = 2,
#'                          verbose = FALSE)),
#'   verbose = FALSE)
#' plot_gamlss_topoplots(hres, sim$positions)   # one map per effect
#'
#' # The same result as a self-contained interactive dashboard: toggle maps
#' # on/off, switch the statistic across all maps, control the grid.
#' html_file <- plot_gamlss_topoplots(hres, sim$positions,
#'                                    interactive = TRUE,
#'                                    file = tempfile(fileext = ".html"),
#'                                    open = FALSE)
#' file.exists(html_file)
#' }
#'
#' \dontrun{
#' # In an interactive session this opens the dashboard in your browser.
#' plot_gamlss_topoplots(hres, sim$positions, interactive = TRUE)
#' }
#'
#' @export
plot_gamlss_topoplots <- function(x, positions, what = "auto",
                                  nrow = NULL, ncol = NULL, titles = NULL,
                                  interactive = FALSE,
                                  file = tempfile(fileext = ".html"),
                                  open = base::interactive(), main = NULL,
                                  ...) {
  what <- match.arg(what, c("auto", "raw_pvalues", "pvalues",
                            "observed_lrt", "observed_tfce", "LRT"))
  if (is.list(x) && ".meta" %in% names(x)) {
    x <- x[setdiff(names(x), ".meta")]
  }
  stopifnot(is.list(x), length(x) >= 1)
  n <- length(x)

  if (is.null(titles)) {
    titles <- if (!is.null(names(x))) names(x) else paste("Map", seq_len(n))
  }
  titles <- rep_len(titles, n)

  # As in plot_gamlss_topoplot(), `interactive`/`file` shadow base R
  # function names inside this body - never call a bare interactive() or
  # file() here.
  if (interactive) {
    html <- build_gamlss_topoplots_html(x, positions, what = what,
                                        titles = titles, main = main)
    return(write_topoplot_html(html, file, open))
  }

  if (is.null(ncol)) ncol <- ceiling(sqrt(n))
  if (is.null(nrow)) nrow <- ceiling(n / ncol)

  opar <- graphics::par(mfrow = c(nrow, ncol))
  on.exit(graphics::par(opar), add = TRUE)

  for (i in seq_len(n)) {
    el <- x[[i]]
    if (is.numeric(el)) {
      plot_topoplot(el, positions, main = titles[i], ...)
    } else if (is.list(el) && !is.null(el$raw_pvalues)) {
      plot_gamlss_topoplot(positions, raw = el, what = what,
                           main = titles[i], ...)
    } else if (is.list(el) && !is.null(el$pvalues)) {
      plot_gamlss_topoplot(positions, tfce = el, what = what,
                           main = titles[i], ...)
    } else {
      stop(sprintf(paste0(
        "Element %d ('%s') is neither a numeric vector nor a ",
        "run_gamlss_tfce() / run_gamlss_raw_pvalues() result."),
        i, titles[i]))
    }
  }
  invisible(NULL)
}
