#' NCBI coding-gene database
#'
#' Protein-coding genes from the primary assembly of NCBI GRCh38.p14,
#' prepared using the BaCoN manuscript's NCBI annotation workflow. This
#' dataset is separate from the DepMap guide-position-based
#' [gene_database_coding].
#'
#' @format A data table with `geneid`, `symbol`, `chromosome`, `start`, `end`,
#'   `strand`, `description`, `class`, `arm`, `chromosome_arm`, and `position`.
#'   Position is the rounded midpoint of `start` and `end`. An arm is assigned
#'   only when the entire gene lies within a UCSC chromosome-arm interval.
#'   Following the manuscript workflow, duplicated X/Y coding-gene symbols
#'   are labeled `X/Y` and have no matching arm interval. When `arm` is missing,
#'   `chromosome_arm` contains the literal suffix `NA`.
#' @source NCBI assembly GCF_000001405.40 (GRCh38.p14) feature table and
#'   [ucsc_cytobands]. The build script is
#'   `data-raw/gene_database_ncbi_coding.R`.
"gene_database_ncbi_coding"
