test_that("paralog identities are combined by sorted pair at the inclusive cutoff", {
  homologies <- tempfile(fileext = ".tsv")
  genes <- tempfile(fileext = ".gtf")
  on.exit(unlink(c(homologies, genes)))

  writeLines(c(
    "species\thomology_species\tgene_stable_id\tidentity\thomology_type\thomology_gene_stable_id\thomology_identity\thomology_id",
    "homo_sapiens\thomo_sapiens\tidB\t20\tparalog\tidA\t19\t1",
    "homo_sapiens\thomo_sapiens\tidA\t24\tparalog\tidB\t25\t2",
    "homo_sapiens\thomo_sapiens\tidA\t20\tparalog\tidC\t18\t3",
    "homo_sapiens\thomo_sapiens\tidB\t19\tparalog\tidC\t19\t4"
  ), homologies)
  writeLines(c(
    "#!genome-build GRCh38.p14",
    '1\tEnsembl\tgene\t1\t10\t.\t+\t.\tgene_id "idA"; gene_name "A";',
    '1\tEnsembl\tgene\t1\t10\t.\t+\t.\tgene_id "idB"; gene_name "B";',
    '1\tEnsembl\tgene\t1\t10\t.\t+\t.\tgene_id "idC"; gene_name "C";'
  ), genes)

  result <- BaconData:::build_paralog_database(homologies, genes)
  result <- result[order(sorted_pair)]
  expect_equal(names(result), c("gene1", "gene2", "sorted_pair", "ident"))
  expect_equal(result$gene1, c("A", "A"))
  expect_equal(result$gene2, c("B", "C"))
  expect_equal(result$sorted_pair, c("A;B", "A;C"))
  expect_true(is.numeric(result$ident))
  expect_equal(result$ident, c(25, 20))
})
