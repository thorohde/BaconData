#' Human Ensembl paralog pairs
#'
#' Human gene pairs from Ensembl release 116 with a maximum reported sequence
#' identity of at least 20%, including pairs at exactly 20%. For each record,
#' the maximum of the two directional identities is used. If multiple records
#' map to the same gene-symbol pair, the highest identity is retained.
#'
#' @format A data table with one row per unique gene-symbol pair and columns
#'   `gene1`, `gene2`, `sorted_pair` (alphabetically sorted symbols separated
#'   by a semicolon), and numeric `ident` (sequence identity in percent).
#' @source Ensembl release 116 homology data and human gene annotations.
"ensembl_paralogs"
