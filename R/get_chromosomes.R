#' Get human chromosome labels
#'
#' Return labels for chromosomes 1 through 22, X, Y, and optionally MT.
#'
#' @param myto If `TRUE`, include the mitochondrial chromosome label `"MT"`.
#' @param arms If `TRUE`, append `"p"` and `"q"` to each chromosome label,
#'   including `"MT"` when selected.
#'
#' @return A character vector of chromosome or chromosome-arm labels.
#' @export get_chromosomes

get_chromosomes <- \(myto = TRUE, arms = FALSE) {
  if (myto) {
    x <- c(1:22, "X", "Y", "MT")
  } else {
    x <- c(1:22, "X", "Y")
  }

  if (arms) {
    return(paste0(rep(x, each = 2), rep(c("p", "q"), length(x))))
  }

  return(x)
}
