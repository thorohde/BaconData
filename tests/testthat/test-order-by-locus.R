test_that("locus ordering adds chromosome arms and orders both dimensions", {
  db <- data.table::data.table(
    symbol = c("B", "A"), chr = c("2", "1"),
    arm = c("q", "p"), position = c(2, 1)
  )
  matrix <- matrix(1:4, 2, dimnames = list(c("B", "A"), c("B", "A")))

  result <- order_by_locus(matrix, db)

  expect_equal(db$chr_arm, c("2q", "1p"))
  expect_equal(rownames(result), c("A", "B"))
  expect_equal(colnames(result), c("A", "B"))
})
