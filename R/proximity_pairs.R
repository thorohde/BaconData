#' Gene proximity pairs
#'
#' Gene pairs on the same chromosome arm within 10 million bases, built from
#' the coding-gene database using [build_proximity_pairs()].
#'
#' @format A character vector of 1,486,146 sorted gene pairs, each represented
#'   by two gene symbols separated by a semicolon.
#' @source The project data-building notes in `package_management.qmd` use
#'   `gene_database_coding` as input.
"proximity_pairs"
