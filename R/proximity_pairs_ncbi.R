#' NCBI same-arm gene pairs
#'
#' Unique pairs of protein-coding genes on the same chromosome arm, built
#' from [gene_database_ncbi_coding] using the BaCoN manuscript's NCBI midpoint
#' and chromosome-arm definitions. Genes without an assigned arm are omitted.
#' No distance cutoff or gene-universe filter is applied.
#'
#' @format A data table with `gene1`, `gene2`, `sorted_pair` (alphabetically
#'   sorted gene symbols separated by a semicolon), `arm` (chromosome and arm,
#'   such as `chr1p`), and `distance` (absolute midpoint distance in bases).
#'   To restrict a gene universe, filter both `gene1` and `gene2`.
#' @source [gene_database_ncbi_coding]; the build script is
#'   `data-raw/proximity_pairs_ncbi.R`.
"proximity_pairs_ncbi"
