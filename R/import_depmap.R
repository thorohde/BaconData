#' Import a DepMap matrix
#'
#' Read a DepMap file and convert gene columns to a matrix. Columns whose names
#' do not contain a space followed by an opening parenthesis are dropped by
#' default, except for the identifier column.
#'
#' @param file Path to a file readable by [data.table::fread()].
#' @param ID_col Name or numeric index of the column used as row names.
#' @param impute If `TRUE`, replace missing values in each gene column with
#'   that column's mean.
#' @param verbose If `TRUE`, report dropped columns and the proportion of
#'   missing values when imputing.
#' @param default_only If `TRUE`, keep only default entries for each model.
#' @param retain_unsuffixed If `TRUE`, also retain columns without a gene suffix.
#'
#' @return A matrix with identifiers as row names and gene symbols as column
#'   names, obtained by removing the parenthesized suffix from each gene column.
#' @export import_depmap

## ---- import_depmap function ----

import_depmap <- function(file, ID_col = 1, impute = FALSE, verbose = TRUE,
                          default_only = FALSE, retain_unsuffixed = FALSE) {
  
  .x <- data.table::fread(file)
  if (default_only) .x <- .x[IsDefaultEntryForModel == "Yes"]
  .x <- as.list(.x)
  
  if (is.numeric(ID_col)) {ID_col <- names(.x)[[ID_col]]}
  
  ID_col <- .x[ID_col]
  
  value_cols <- if (retain_unsuffixed) .x[setdiff(names(.x), names(ID_col))] else
    .x[grep(" \\(", names(.x), value = TRUE)]
  dropped_cols <- setdiff(names(.x), c(names(ID_col), names(value_cols)))
  
  names(value_cols) <- stringr::str_split_i(names(value_cols), " \\(", 1)
  
  if (verbose & length(dropped_cols) > 0) {
    message(paste0("Dropping columns: ", paste0(dropped_cols, collapse = ", ")))
  }
  .x <- data.frame(value_cols)
  .x <- as.matrix(.x)
  
  rownames(.x) <- ID_col[[1]]
  
  if (impute) {
    if (verbose) {
      na_perc <- sum(is.na(.x)) / length(.x)
      message(
        paste0(round(na_perc*100, 3), " percent of values are imputed."))
    }
    for (i in 1:ncol(.x)) {
      .x[,i][is.na(.x[,i])] <- mean(.x[,i], na.rm = TRUE)}
  }
  return(.x)
}
