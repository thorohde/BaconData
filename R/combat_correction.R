#' @importFrom stringr str_c
#' @export combat_correction

combat_correction <- function(matrix, method, axis = c("cell_lines", "genes"),
                              cell_line_covariates = covariates,
                              cell_line_column = "cell_line",
                              gene_covariates = gene_database,
                              gene_column = "symbol") {
  axis <- match.arg(axis)

  stopifnot("The matrix has to have cell lines as rows and genes as columns!" = nrow(matrix) <= ncol(matrix))

  if (axis == "cell_lines") {
    stopifnot("The chosen method is not found in the covariate file!" = method %in% names(cell_line_covariates),
              "Not all cell lines in covariate file!" = all(rownames(matrix) %in% cell_line_covariates[, get(cell_line_column)]))

    .batch <- cell_line_covariates[rownames(matrix), on = cell_line_column, get(method)]
    return(t(sva::ComBat(t(matrix), batch = .batch)))
  }

  if (method %in% c("chromosome", "chromosome_arm")) {
    .batch <- dplyr::distinct(gene_covariates[, .SD, .SDcols = c(gene_column, method)])
    .batch <- .batch[colnames(matrix), on = gene_column]
    data.table::setnames(.batch, method, "batch")
    .batch[is.na(batch), batch := "Unknown"]

    if (.batch[, any(duplicated(get(gene_column)))]) {
      warning(str_c("Duplicated genes in batch information!"))}

    .batch <- .batch[, get("batch")]
    return(sva::ComBat(matrix, batch = .batch))
  }
}
