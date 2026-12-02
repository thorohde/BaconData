#' @export order_by_locus

order_by_locus <- function(matrix, db) {
  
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
