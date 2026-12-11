#' Calculate a diversity index for two gene sets
#'
#' Rank genes by their combined frequency and calculate the proportion of
#' the selected number of occurrences represented by those genes.
#'
#' @param set1,set2 Vectors of genes. A warning is issued if their lengths differ.
#' @param .i Fraction of the combined set lengths used as the occurrence cutoff.
#'
#' @return The number of genes within the cutoff divided by the cutoff.
#' @export
diversity_index <- \(set1, set2, .i = 0.5) {
  if (base::length(set1) != base::length(set2)) {
    warning("Set size is not equal!")
  }
  x <- cumsum(base::sort(table(c(set1, set2)), decreasing = TRUE))
  max_possible <- sum(base::length(set1), base::length(set2)) * .i
  return(base::length(x[which(x <= max_possible)]) / max_possible)
}
