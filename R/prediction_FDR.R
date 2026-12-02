#' Estimate cumulative prediction false discovery rates
#'
#' Flag proximity pairs and coexpressed expression genes sharing an effect
#' gene as false positives, except for entries marked to save. Cumulative
#' rates follow the order of the input predictions.
#'
#' @param exp_gene_col,eff_gene_col Vectors of expression and effect gene
#'   names for the ordered predictions.
#' @param TP_col Optional logical vector marking true positives. If omitted,
#'   entries not flagged as false positives are treated as true positives.
#' @param save_col Logical vector marking entries exempt from false-positive
#'   classification. Defaults to no exemptions.
#' @param proximity_col Logical vector marking proximity pairs. Defaults to
#'   no proximity pairs.
#' @param coex_z_matrix Named matrix of coexpression z-scores, indexed by
#'   expression gene names on both dimensions.
#' @param coex_z_score Minimum coexpression z-score used to flag a pair.
#' @param return_everything If `TRUE`, return the full table of flags and
#'   cumulative rates; otherwise return only the FDR vector.
#' @param verbose If `TRUE`, report when `TP_col` is omitted.
#'
#' @return A numeric vector of cumulative FDR values, or a data table when
#'   `return_everything` is `TRUE`. FDR is cumulative false positives divided
#'   by cumulative false plus true positives; FPR divides cumulative false
#'   positives by the number of predictions.
#'  @import data.table
#'  @export prediction_FDR

prediction_FDR <- \(
  exp_gene_col,
  eff_gene_col,
  TP_col,
  save_col = FALSE,
  proximity_col = FALSE,
  coex_z_matrix,
  coex_z_score = 3,
  return_everything = FALSE,
  verbose = TRUE
) {
  if (verbose) {
    if (missing(TP_col)) {
      message("No values provided to use as TP. Using all that are not FP.")
    }
  }

  output <- data.table::data.table(
    exp_genes = exp_gene_col,
    eff_genes = eff_gene_col
  )

  output[, `:=`(save = save_col, FP_proximity = proximity_col)]

  output[, FP := FALSE]
  duplicated_effect_genes <- output[, unique(eff_genes[duplicated(eff_genes)])]

  for (.g in duplicated_effect_genes) {
    .i <- output[, .I[eff_genes == .g]]
    .exp_genes_in_cluster <- output[.i, exp_genes]

    .coex_m <- coex_z_matrix[.exp_genes_in_cluster, .exp_genes_in_cluster]
    .coex_m[lower.tri(.coex_m, diag = TRUE)] <- NA

    .coex_m <- .coex_m >= coex_z_score

    output[.i, FP := colSums(.coex_m, na.rm = TRUE) != 0]
  }

  output[, FP := FP | FP_proximity]

  output[(save & FP), FP := FALSE]

  if (missing(TP_col)) {
    output[, TP := FALSE]
    output[!(FP), TP := TRUE]
  } else {
    output[, TP := TP_col]
  }

  output[, `:=`(FP_cs = cumsum(FP), FP_TP_cs = cumsum(FP + TP))]
  output[, `:=`(FDR = FP_cs / FP_TP_cs, FPR = FP_cs / .I)]

  if (return_everything) {
    return(output)
  } else {
    return(output[, FDR])
  }
}
