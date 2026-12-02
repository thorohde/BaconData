test_that("gene pairs are sorted in either orientation", {
  expect_equal(sort_gene_pairs(c("B", "A"), c("A", "C")), c("A;B", "A;C"))
  expect_equal(sort_gene_pairs(pairs = "B;A", invert = TRUE), "B;A")
})

test_that("proximity pairs respect chromosome arms and the distance threshold", {
  db <- data.table::data.table(
    symbol = c("A", "B", "C", "D"),
    chr = c("1", "1", "1", "1"),
    arm = c("p", "p", "p", "q"),
    position = c(0, 10, 21, 0)
  )

  expect_setequal(build_proximity_pairs(db, 10), "A;B")
  expect_length(build_proximity_pairs(db, 0), 0)
})
