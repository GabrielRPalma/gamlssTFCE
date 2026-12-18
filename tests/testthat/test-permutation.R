make_toy <- function(seed = 1) {
  simulate_scalp_dataset(n_subjects = 16, n_electrodes = 4, n_signal = 2,
                         seed = seed)
}

test_that("subject-level permutation keeps labels subject-constant", {
  sim <- make_toy()
  perm <- permute_subject_level_labels(sim$data, "group")
  per_subj <- dplyr::distinct(dplyr::select(perm, subject, group))
  counts <- dplyr::count(per_subj, subject)$n
  expect_true(all(counts == 1))
  # marginal composition is preserved (it is a relabelling)
  expect_setequal(table(per_subj$group), table(
    dplyr::distinct(dplyr::select(sim$data, subject, group))$group))
})

test_that("pair permutation preserves both marginals", {
  sim <- make_toy()
  pf <- make_pair_permute_fun("group", "sex")
  perm <- pf(sim$data)
  os <- dplyr::distinct(dplyr::select(sim$data, subject, group, sex))
  ps <- dplyr::distinct(dplyr::select(perm, subject, group, sex))
  expect_equal(sort(table(os$group)), sort(table(ps$group)))
  expect_equal(sort(table(os$sex)), sort(table(ps$sex)))
})

test_that("assert_tfce_inputs catches a non-subject-constant factor", {
  sim <- make_toy()
  bad <- sim$data
  bad$group[1] <- if (bad$group[1] == "0") "1" else "0"  # break subject 1
  expect_error(
    assert_tfce_inputs(bad, sim$electrodes, "y", "group", "NO"),
    "subject-constant")
})
