#' NCBI coding and noncoding gene annotations
#'
#' NCBI GRCh38.p14 primary-assembly annotations prepared for the BaCoN
#' manuscript's noncoding reviewer-response analysis. Gene and ncRNA feature
#' records are included for the `protein_coding`, `lncRNA`, `miRNA`, `snRNA`,
#' and `ncRNA` classes. No expression-gene filter is applied.
#'
#' @format A data table with `class`, `chromosome`, `strand`, `arm`, `symbol`,
#'   `geneid`, `start`, `end`, `chromosome_arm`, and `position`. Records are
#'   grouped by the first six fields; `start` and `end` are their respective
#'   medians, and `position` is their rounded midpoint. Arms are assigned from
#'   UCSC intervals before aggregation, only when the entire feature lies in
#'   an interval. Following the manuscript workflow, duplicated X/Y coding-gene
#'   symbols are labeled `X/Y` for gene features. When `arm` is missing,
#'   `chromosome_arm` contains the literal suffix `NA`.
#' @source NCBI assembly GCF_000001405.40 (GRCh38.p14) feature table and
#'   [ucsc_cytobands]. The build script is `data-raw/gene_database_ncbi_rna.R`.
"gene_database_ncbi_rna"
