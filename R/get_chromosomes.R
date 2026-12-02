#' @export get_chromosomes

get_chromosomes <- \(myto = T, arms = F) {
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
