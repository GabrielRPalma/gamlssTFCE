# The compiled tfce_enhance() must be bit-identical to its two predecessors,
# both kept verbatim below as references: the original igraph implementation
# and the pure-R union-find implementation it replaced in 0.4.0.

legacy_tfce_enhance <- function(h, A, NNmatrix, E = 0.5, H = 2, deltah = 0.1) {
  n_elec <- length(h)
  tfce   <- numeric(n_elec)

  h_min <- 0
  h_max <- max(h, na.rm = TRUE)
  if (!is.finite(h_max) || h_max <= h_min) return(tfce)

  thresholds <- seq(h_min + deltah, h_max, by = deltah)

  for (thr in thresholds) {
    above <- which(h >= thr)
    if (length(above) == 0) next

    edge_subset <- NNmatrix[
      NNmatrix[, 1] %in% above & NNmatrix[, 2] %in% above, , drop = FALSE
    ]

    g_full <- igraph::make_empty_graph(n = n_elec, directed = FALSE)
    if (nrow(edge_subset) > 0) {
      g_full <- igraph::add_edges(g_full, as.vector(t(edge_subset)))
    }
    comp <- igraph::components(g_full)$membership

    for (e in above) {
      cluster_ids <- which(comp == comp[e])
      cluster_ids <- intersect(cluster_ids, above)
      extent      <- sum(A[cluster_ids])
      tfce[e]     <- tfce[e] + (extent^E) * (thr^H) * deltah
    }
  }

  names(tfce) <- names(h)
  tfce
}

test_that("tfce_enhance is bit-identical to the igraph implementation", {
  skip_on_cran()
  skip_if_not_installed("igraph")
  set.seed(10)
  for (rep in 1:20) {
    n   <- sample(c(5L, 16L, 32L), 1)
    pos <- data.frame(Number = 1:n, labels = paste0("E", 1:n),
                      theta = 0, radius = 0,
                      X = rnorm(n, sd = 40), Y = rnorm(n, sd = 40),
                      Z = rnorm(n, sd = 40))
    nn <- build_nn_matrix(pos, radius = 45)
    A  <- if (rep %% 3 == 0) runif(n, 0.5, 2) else compute_electrode_areas(pos)
    h  <- stats::setNames(abs(rnorm(n, sd = 4)), 1:n)
    if (rep %% 5 == 0) h <- round(h, 1)          # values tied to the deltah grid
    if (rep %% 4 == 0) h[sample(n, 2)] <- NA

    expect_identical(tfce_enhance(h, A, nn),
                     legacy_tfce_enhance(h, A, nn))
    expect_identical(tfce_enhance(h, A, nn, E = 1, H = 1, deltah = 0.05),
                     legacy_tfce_enhance(h, A, nn, E = 1, H = 1, deltah = 0.05))
  }
})

test_that("tfce_enhance degenerate cases match the igraph implementation", {
  skip_if_not_installed("igraph")
  empty_nn <- matrix(integer(0), nrow = 0, ncol = 2)

  # Flat map: early return (unnamed, all zeros in both implementations).
  flat <- stats::setNames(rep(0, 5), 1:5)
  expect_identical(tfce_enhance(flat, rep(1, 5), empty_nn),
                   legacy_tfce_enhance(flat, rep(1, 5), empty_nn))

  # All-NA map: max(na.rm = TRUE) warns and yields -Inf -> early return.
  all_na <- stats::setNames(rep(NA_real_, 5), 1:5)
  expect_identical(suppressWarnings(tfce_enhance(all_na, rep(1, 5), empty_nn)),
                   suppressWarnings(legacy_tfce_enhance(all_na, rep(1, 5), empty_nn)))

  # No edges at all: every electrode is its own cluster.
  h <- stats::setNames(c(3, 0.4, 2.2, 0, 1), 1:5)
  expect_identical(tfce_enhance(h, rep(1, 5), empty_nn),
                   legacy_tfce_enhance(h, rep(1, 5), empty_nn))
})

# ---------------------------------------------------------------------------
# Pure-R union-find kernel (package versions 0.1.0 - 0.3.0), verbatim.
# ---------------------------------------------------------------------------

legacy_r_tfce_enhance <- function(h, A, NNmatrix, E = 0.5, H = 2, deltah = 0.1) {
  n_elec <- length(h)
  tfce   <- numeric(n_elec)

  h_min <- 0
  h_max <- max(h, na.rm = TRUE)
  if (!is.finite(h_max) || h_max <= h_min) return(tfce)

  thresholds <- seq(h_min + deltah, h_max, by = deltah)

  nn1 <- NNmatrix[, 1]
  nn2 <- NNmatrix[, 2]

  # The above-threshold set only shrinks as thr grows, so a change in its size
  # is exactly a change in the set: clusters and their extents need recomputing
  # only at those breakpoints (at most once per distinct value of h), not at
  # every threshold. Between breakpoints only thr^H varies.
  prev_n <- -1L
  above  <- integer(0)
  ext    <- numeric(0)

  for (thr in thresholds) {
    cur <- which(h >= thr)
    if (length(cur) == 0) next

    if (length(cur) != prev_n) {
      above  <- cur
      prev_n <- length(cur)
      k   <- length(above)
      pos <- integer(n_elec)
      pos[above] <- seq_len(k)
      keep <- pos[nn1] > 0L & pos[nn2] > 0L
      ea <- pos[nn1[keep]]
      eb <- pos[nn2[keep]]

      # Union-find (path halving) over the above-threshold subgraph.
      parent <- seq_len(k)
      for (i in seq_along(ea)) {
        ra <- ea[i]
        while (parent[ra] != ra) { parent[ra] <- parent[parent[ra]]; ra <- parent[ra] }
        rb <- eb[i]
        while (parent[rb] != rb) { parent[rb] <- parent[parent[rb]]; rb <- parent[rb] }
        if (ra != rb) parent[rb] <- ra
      }
      while (any(parent != parent[parent])) parent <- parent[parent]

      # split() keeps each cluster's members in increasing index order, so this
      # is the same sum(), over the same values in the same order, that the
      # per-member sum(A[cluster_ids]) performed; rowsum()/tabulate() would not
      # guarantee that.
      sums <- vapply(split(A[above], parent), sum, numeric(1))
      ext  <- unname(sums[as.character(parent)])
    }

    tfce[above] <- tfce[above] + (ext^E) * (thr^H) * deltah
  }

  names(tfce) <- names(h)
  tfce
}

test_that("compiled tfce_enhance is bit-identical to the pure-R kernel", {
  set.seed(11)
  for (rep in 1:60) {
    n   <- sample(c(4L, 16L, 64L, 128L), 1)
    pos <- data.frame(Number = 1:n, labels = paste0("E", 1:n),
                      theta = 0, radius = 0,
                      X = rnorm(n, sd = 40), Y = rnorm(n, sd = 40),
                      Z = rnorm(n, sd = 40))
    nn <- build_nn_matrix(pos, radius = sample(c(30, 45, 70), 1))
    A  <- if (rep %% 3 == 0) runif(n, 0.5, 2) else compute_electrode_areas(pos)
    h  <- stats::setNames(stats::rchisq(n, df = sample(1:3, 1)) *
                            sample(c(0.5, 1, 6), 1), 1:n)
    h[1] <- max(h[1], 0.6)                       # keep max(h) above every deltah
    if (rep %% 5 == 0) h <- round(h, 1)          # values tied to the deltah grid
    if (rep %% 4 == 0) h[sample(2:n, 2)] <- NA
    if (rep %% 7 == 0) h[sample(2:n, 2)] <- 0

    expect_identical(tfce_enhance(h, A, nn), legacy_r_tfce_enhance(h, A, nn))
    for (par in list(c(1, 1, 0.05), c(2 / 3, 1.5, 0.25), c(2, 0.5, 0.1))) {
      expect_identical(
        tfce_enhance(h, A, nn, E = par[1], H = par[2], deltah = par[3]),
        legacy_r_tfce_enhance(h, A, nn, E = par[1], H = par[2], deltah = par[3]))
    }
  }
})

test_that("a map entirely below deltah scores zero instead of failing", {
  # The R kernels stopped in seq() here ("wrong sign in 'by' argument");
  # there is simply no threshold to integrate over.
  h  <- c(a = 0.05, b = 0.02, c = 0)
  nn <- rbind(c(1, 2), c(2, 3))
  expect_error(legacy_r_tfce_enhance(h, rep(1, 3), nn))
  expect_identical(tfce_enhance(h, rep(1, 3), nn), c(a = 0, b = 0, c = 0))
  # max(h) exactly on the first threshold is integrated once.
  h2 <- c(a = 0.1, b = 0.02, c = 0)
  expect_identical(tfce_enhance(h2, rep(1, 3), nn),
                   legacy_r_tfce_enhance(h2, rep(1, 3), nn))
})
