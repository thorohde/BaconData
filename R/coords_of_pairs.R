#' Find matrix positions for gene pairs
#'
#' Find matrix entries matching either orientation of the supplied gene pairs.
#'
#' @param matrix A matrix with row and column names representing genes.
#' @param pairs Character vector of gene pairs joined by `sep`.
#' @param sep Separator between the two gene names in each pair.
#'
#' @return Integer linear indices into the matrix, in column-major order.
#' @export coords_of_pairs

coords_of_pairs <- function(matrix, pairs, sep = ";") {
  
  stopifnot("Check row- and column names!" = (!is.null(rownames(matrix)) & 
                                                !is.null(colnames(matrix))))
  
  .x <- data.table(gene1 = rep(rownames(matrix), ncol(matrix)), 
                  gene2 = rep(colnames(matrix), each = nrow(matrix)))
  
  return(.x[, .I[(paste0(gene1, sep, gene2) %in% pairs) | 
                  (paste0(gene2, sep, gene1) %in% pairs)]])
}
