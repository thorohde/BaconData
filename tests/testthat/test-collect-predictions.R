test_that("negative predictions select the most negative scores and ties", {
  scores <- matrix(c(-0.9, -0.5, -0.9, 0.8), 2,
                   dimnames = list(c("a", "b"), c("c", "d")))

  top <- collect_predictions(scores, .which = "negative", pairs = 1)
  expect_equal(top$score, c(-0.9, -0.9))
  expect_equal(top$rank, 1:2)
  expect_equal(collect_predictions(scores, .which = "negative", pairs = 3)$score,
               c(-0.9, -0.9, -0.5))
})

test_that("reference matrices must match score matrix dimensions and names", {
  scores <- matrix(c(-0.9, -0.5, -0.1, 0.8), 2,
                   dimnames = list(c("a", "b"), c("c", "d")))
  reference <- matrix(1:4, 2, dimnames = dimnames(scores))

  expect_equal(collect_predictions(scores, reference_matrix = reference,
                                   pairs = 1)$reference, 4L)
  expect_error(collect_predictions(scores, reference_matrix = reference[2:1, ],
                                   pairs = 1), "same dimensions and dimension names")
  expect_error(collect_predictions(scores, reference_matrix = reference[, 1, drop = FALSE],
                                   pairs = 1), "same dimensions and dimension names")
})

test_that("prediction sign is validated", {
  scores <- matrix(c(-1, 1), 1, dimnames = list("a", c("b", "c")))

  expect_equal(collect_predictions(scores, pairs = 1)$score, 1)
  expect_equal(collect_predictions(scores, .which = "neg", pairs = 1)$score, -1)
  expect_error(collect_predictions(scores, .which = "invalid", pairs = 1),
               "positive.*negative")
})
