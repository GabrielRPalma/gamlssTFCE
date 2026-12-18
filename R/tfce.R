#' Parse an EEGLAB `.ced` electrode-position file
#'
#' Reads a tab-delimited BioSemi/EEGLAB `.ced` channel-location file into a
#' tidy data frame of electrode positions. The result feeds
#' [build_nn_matrix()] (neighbourhood construction) and
#' [compute_electrode_areas()] (area weights), which together define the
#' electrode topology used by the TFCE routines.
#'
#' @param filepath Path to the `.ced` file. The file must be tab-delimited
#'   with a header row containing at least the columns `Number`, `labels`,
#'   `theta`, `radius`, `X`, `Y` and `Z` (the standard EEGLAB export format).
#'
#' @return A data frame with one row per electrode and columns `Number`
#'   (integer electrode ID), `labels` (channel label), `theta`, `radius`
#'   (polar coordinates), and `X`, `Y`, `Z` (Cartesian coordinates in mm).
#'
#' @family electrode topology
#'
#' @examples
#' \dontrun{
#' pos <- parse_electrode_positions("biosemi128_eeglab.ced")
#' NNmatrix <- build_nn_matrix(pos, radius = 40)
#' A        <- compute_electrode_areas(pos)
#' }
#'
#' @export
parse_electrode_positions <- function(filepath) {
  df <- utils::read.table(filepath, header = TRUE, sep = "\t",
                          stringsAsFactors = FALSE, comment.char = "")
  df[, c("Number", "labels", "theta", "radius", "X", "Y", "Z")]
}

#' Per-electrode scalp-area weights
#'
#' Approximates the scalp area associated with each electrode, used as the
#' cluster-extent weight in [tfce_enhance()]. For a regular high-density
#' montage (e.g. BioSemi 128) equal-area weights are the standard
#' approximation used by most EEG TFCE implementations (e.g. EEGLAB LIMO), so
#' this returns uniform weights by design; supply your own vector to the TFCE
#' routines if a non-uniform weighting is required.
#'
#' @param electrodes A data frame of electrode positions, as returned by
#'   [parse_electrode_positions()] (only the number of rows is used).
#'
#' @return A numeric vector of area weights, one per electrode (all `1`).
#'
#' @family electrode topology
#'
#' @examples
#' pos <- data.frame(Number = 1:4, X = rnorm(4), Y = rnorm(4), Z = rnorm(4))
#' compute_electrode_areas(pos)
#'
#' @export
compute_electrode_areas <- function(electrodes) {
  rep(1, nrow(electrodes))
}

#' Build an electrode neighbourhood matrix
#'
#' Constructs the electrode adjacency (neighbour) list using a fixed 3-D
#' Euclidean radius: two electrodes are neighbours when the distance between
#' their `(X, Y, Z)` positions is at most `radius`. The resulting pair list
#' defines the spatial clusters that [tfce_enhance()] grows across the scalp.
#'
#' @param electrode_positions Data frame with (at least) numeric columns `X`,
#'   `Y`, `Z`, one row per electrode, e.g. from [parse_electrode_positions()].
#' @param radius Neighbourhood radius in the same units as the coordinates
#'   (mm for standard `.ced` files; default 40).
#'
#' @return A two-column integer matrix of neighbour pairs. Each row is one
#'   undirected edge `(i, j)` with `i < j`, where `i` and `j` are 1-based row
#'   indices into `electrode_positions`. Electrodes with no neighbour within
#'   `radius` simply appear in no row.
#'
#' @family electrode topology
#'
#' @examples
#' pos <- data.frame(X = c(0, 10, 100), Y = c(0, 0, 0), Z = c(0, 0, 0))
#' build_nn_matrix(pos, radius = 40)  # electrodes 1 and 2 are neighbours
#'
#' @export
build_nn_matrix <- function(electrode_positions, radius = 40) {
  xyz  <- as.matrix(electrode_positions[, c("X", "Y", "Z")])
  dmat <- as.matrix(stats::dist(xyz))
  diag(dmat) <- Inf
  pairs <- which(dmat <= radius, arr.ind = TRUE)
  pairs <- pairs[pairs[, 1] < pairs[, 2], , drop = FALSE]
  unname(pairs)
}

#' Threshold-Free Cluster Enhancement of a statistic map
#'
#' Computes the TFCE value (Smith & Nichols, 2009) at every electrode given
#' the full statistic map `h`, area weights `A` and the neighbour list
#' `NNmatrix`. The statistic map is thresholded at every height
#' `thr = deltah, 2 deltah, ...` up to `max(h)`; at each height the
#' above-threshold electrodes are grouped into connected clusters over the
#' neighbourhood graph, and every member of a cluster accumulates
#' \eqn{(\mathrm{extent}^E)(\mathrm{thr}^H)\,\Delta h}, where the extent is
#' the summed area weight of the cluster. An electrode supported by a broad,
#' spatially contiguous effect therefore scores higher than an isolated peak
#' of the same height - without ever fixing a cluster-forming threshold.
#'
#' Internally the connected components are computed with a union-find pass
#' over the above-threshold subgraph, and are only recomputed at heights where
#' the above-threshold set actually changes. The kernel is compiled (C++) and
#' reproduces the package's earlier pure-R implementation bit for bit. A map
#' whose maximum lies below `deltah` has no threshold to integrate over and
#' scores zero everywhere.
#'
#' @param h Named numeric vector of per-electrode statistics (non-negative for
#'   the one-sided LRT maps used in this package). `NA`s should be replaced
#'   (typically by 0) before calling.
#' @param A Numeric vector of area weights (same length as `h`), e.g. from
#'   [compute_electrode_areas()].
#' @param NNmatrix Two-column matrix of neighbour pairs, e.g. from
#'   [build_nn_matrix()].
#' @param E,H TFCE extent and height exponents. The EEG-standard values
#'   `E = 0.5`, `H = 2` are the defaults.
#' @param deltah Step size of the height integral. Smaller values integrate
#'   more finely at a linear cost in time.
#'
#' @return A named numeric vector of TFCE scores (same length and names as
#'   `h`). All zeros when `max(h) <= 0`.
#'
#' @references Smith, S. M., & Nichols, T. E. (2009). Threshold-free cluster
#'   enhancement: addressing problems of smoothing, threshold dependence and
#'   localisation in cluster inference. NeuroImage, 44(1), 83-98.
#'
#' @family TFCE correction
#'
#' @examples
#' h <- c(e1 = 0.2, e2 = 3.1, e3 = 2.8, e4 = 0.1)
#' nn <- rbind(c(1, 2), c(2, 3), c(3, 4))  # a chain of neighbours
#' tfce_enhance(h, A = rep(1, 4), NNmatrix = nn)
#'
#' @export
tfce_enhance <- function(h, A, NNmatrix, E = 0.5, H = 2, deltah = 0.1) {
  h_num <- as.numeric(h)
  # A map with nothing above zero returns unnamed zeros, as it always has.
  h_max <- max(h_num, na.rm = TRUE)
  if (!is.finite(h_max) || h_max <= 0) return(numeric(length(h_num)))
  NNmatrix <- as.matrix(NNmatrix)
  tfce <- tfce_enhance_cpp(h_num, as.numeric(A),
                           as.integer(NNmatrix[, 1]), as.integer(NNmatrix[, 2]),
                           as.numeric(E), as.numeric(H), as.numeric(deltah))
  names(tfce) <- names(h)
  tfce
}

#' TFCE scores (wrapper)
#'
#' A thin wrapper around [tfce_enhance()] kept for naming consistency across
#' the pipeline; the two functions are interchangeable.
#'
#' @inheritParams tfce_enhance
#' @return A named numeric vector of TFCE scores, identical to
#'   `tfce_enhance(h, A, NNmatrix, E, H, deltah)`.
#' @family TFCE correction
#' @export
get_tfce_scores <- function(h, A, NNmatrix, E = 0.5, H = 2, deltah = 0.1) {
  tfce_enhance(h, A, NNmatrix, E = E, H = H, deltah = deltah)
}
