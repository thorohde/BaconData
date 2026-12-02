#' Coding-gene database
#'
#' Gene annotations and median guide positions for protein-coding genes,
#' built from DepMap gene and guide-map files.
#'
#' @format A data table with 19,296 rows and nine columns: `symbol`,
#'   `ensembl_id`, `name`, `locus_group`, `locus_type`, `location`, `arm`,
#'   `chr`, and `position`. Positions are median guide alignment positions.
#' @source The project data-building notes in `package_management.qmd` name
#'   DepMap 26Q3 gene and Avana guide-map files as inputs.
"gene_database_coding"
