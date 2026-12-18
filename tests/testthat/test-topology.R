test_that("distribution_pool returns the documented pools", {
  expect_setequal(distribution_pool("real"), c("NO", "LO", "TF"))
  expect_setequal(distribution_pool("positive"), c("GA", "IGAMMA", "IG", "LOGNO"))
  expect_true(all(distribution_pool("real") %in% distribution_pool("all")))
})

test_that("family <-> model-name round-trips", {
  expect_equal(family_to_model_name("GA"), "ga_model")
  expect_equal(model_name_to_family("no_model"), "NO")
})

test_that("build_nn_matrix returns an undirected pair list within radius", {
  pos <- data.frame(Number = 1:4, labels = paste0("E", 1:4),
                    theta = 0, radius = 0,
                    X = c(0, 10, 100, 105), Y = 0, Z = 0)
  nn <- build_nn_matrix(pos, radius = 40)
  expect_true(is.matrix(nn))
  expect_equal(ncol(nn), 2L)
  # (1,2) are 10 apart and (3,4) are 5 apart -> neighbours; cross pairs are not
  expect_true(any(nn[, 1] == 1 & nn[, 2] == 2))
  expect_true(any(nn[, 1] == 3 & nn[, 2] == 4))
  expect_false(any(nn[, 1] == 1 & nn[, 2] == 3))
})

test_that("tfce_enhance is non-negative and zero on a flat map", {
  pos <- data.frame(Number = 1:5, labels = paste0("E", 1:5),
                    theta = 0, radius = 0,
                    X = c(0, 10, 20, 30, 40), Y = 0, Z = 0)
  nn <- build_nn_matrix(pos, radius = 15)
  A  <- compute_electrode_areas(pos)
  flat <- setNames(rep(0, 5), 1:5)
  expect_true(all(get_tfce_scores(flat, A, nn) == 0))

  peaked <- setNames(c(5, 4, 0, 0, 0), 1:5)
  sc <- get_tfce_scores(peaked, A, nn)
  expect_true(all(sc >= 0))
  expect_gt(sc[["1"]], 0)
})
