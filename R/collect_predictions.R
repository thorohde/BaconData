#' Collect ranked predictions from a matrix
#'
#' Select matrix entries using a score threshold and return their gene pairs
#' and ranks. The threshold is the `pairs`-th most positive or most negative
#' score; entries tied at the threshold are included.
#'
#' @param matrix A named score matrix with genes on both dimensions.
#' @param row.name,col.name Names for the output columns holding row and
#'   column gene names.
#' @param value.name Name for the output score column.
#' @param reference_matrix Optional matrix aligned with `matrix`, used to
#'   add reference values and break score ties. Dimensions and dimension names
#'   must match `matrix` exactly.
#' @param ref.name Name for the output reference column.
#' @param .which Either `"positive"` or `"negative"`; selects scores at or
#'   above the positive threshold or at or below the negative threshold.
#' @param pairs Index of the threshold within the sorted scores of the chosen
#'   sign, not necessarily the number of rows returned.
#' @param verbose If `TRUE`, print progress messages.
#'
#' @return A data table containing matrix indices, gene names, scores, ranks,
#'   sorted gene pairs, and reference values if supplied.
#' @export collect_predictions

## ---- collect_predictions ----

collect_predictions <- function(
  matrix,
  row.name = "expression_gene",
  col.name = "fitness_gene",
  value.name = "score",
  reference_matrix = NULL,
  ref.name = "reference",
  .which = c("positive", "negative"),
  pairs,
  verbose = FALSE
) {
  .which <- match.arg(.which)

  if (
    !is.null(reference_matrix) &&
      (!is.matrix(reference_matrix) ||
        !identical(dim(reference_matrix), dim(matrix)) ||
        !identical(dimnames(reference_matrix), dimnames(matrix)))
  ) {
    stop(
      "reference_matrix must have the same dimensions and dimension names as matrix."
    )
  }

  if (verbose) {
    message(stringr::str_c(
      "Predicting",
      pairs,
      "pairs based on",
      .which,
      "scores...",
      sep = " "
    ))
    if (is.null(reference_matrix)) {
      message("No reference matrix provided.")
    }
  }

  if (.which == "positive") {
    th <- sort(matrix[matrix > 0], decreasing = TRUE)[pairs]
    i <- which(matrix >= th)
    i_arr_ind <- which(matrix >= th, arr.ind = TRUE)
  }

  if (.which == "negative") {
    th <- sort(matrix[matrix < 0])[pairs]
    i <- which(matrix <= th)
    i_arr_ind <- which(matrix <= th, arr.ind = TRUE)
  }

  x <- data.table(i_arr_ind, score = matrix[i])
  if (!is.null(reference_matrix)) {
    x[, reference := reference_matrix[i]]
  }

  x[, `:=`(rowname = rownames(matrix)[row], colname = colnames(matrix)[col])]

  if (is.null(reference_matrix)) {
    x <- x[order(
      score,
      decreasing = c("positive" = TRUE, "negative" = FALSE)[[.which]]
    )]
  }
  if (!is.null(reference_matrix)) {
    x <- x[order(
      score,
      reference,
      decreasing = c("positive" = TRUE, "negative" = FALSE)[[.which]]
    )]
  }

  x[, `:=`(rank = .I, sorted_pair = sort_gene_pairs(rowname, colname))]

  data.table::setnames(
    x,
    old = c("rowname", "colname", "score"),
    new = c(row.name, col.name, value.name)
  )
  if (!is.null(reference_matrix)) {
    data.table::setnames(x, old = "reference", new = ref.name)
  }

  return(x)
}
