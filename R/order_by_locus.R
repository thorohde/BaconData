#' Order a matrix by gene locus
#'
#' Keep genes present in both matrix dimensions and the database, and order
#' them by chromosome arm and position. A warning is issued when a matrix
#' dimension contains genes absent from the database.
#'
#' @param matrix A matrix with gene symbols as row and column names.
#' @param db A data table with `symbol`, `chr`, `arm`, and `position` columns.
#'   A `chr_arm` column is added by reference.
#'
#' @return The subset of `matrix` ordered by locus on both dimensions.
#' @export order_by_locus

order_by_locus <- function(matrix, db) {
  db[, chr_arm := paste0(chr, arm)]
  
  genes_in_database <- db[, get("symbol")]
  
  all_rownames <- rownames(matrix)
  all_colnames <- colnames(matrix)
  rownames_represented <- intersect(all_rownames, genes_in_database)
  colnames_represented <- intersect(all_colnames, genes_in_database)
  
  if (length(rownames_represented) != length(all_rownames)) {
    warning(stringr::str_c(length(dplyr::symdiff(all_rownames, rownames_represented)), 
                  " genes in rownames are not in the gene standard!"))
  }
  if (length(colnames_represented) != length(all_colnames)) {
    warning(stringr::str_c(length(dplyr::symdiff(all_colnames, colnames_represented)), 
                  " genes in colnames are not in the gene standard!"))
  }
  
  genes_to_use <- intersect(rownames_represented, colnames_represented)
  genes_to_use <- db[genes_to_use, on = "symbol"]
  genes_to_use <- genes_to_use[order(chr_arm, position), get("symbol")]
  
  return(matrix[genes_to_use,genes_to_use])
}
