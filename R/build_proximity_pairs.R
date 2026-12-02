#' Build proximity pairs
#'
#' Find pairs of genes on the same chromosome arm within a given distance.
#'
#' @param db A data table with `chr`, `arm`, `position`, and `symbol` columns.
#'   Chromosome arms are identified as `"p"` or `"q"`, and positions are in
#'   bases.
#' @param proximity_threshold Maximum distance between gene positions, in bases.
#'
#' @return A character vector of unique gene pairs, with the two gene symbols
#'   sorted and separated by a semicolon.
#' @export build_proximity_pairs

build_proximity_pairs <- function(db, proximity_threshold = 1e7) {
  
  .chromosomes <- db[!is.na(chr), unique(chr)]
  
  output <- purrr::pmap(
    data.table::CJ(.c = .chromosomes, .a = c("p", "q")), 
    \(.c, .a) {
      
      .genes <- db[chr == .c & arm == .a & !is.na(position), get("position")]
      names(.genes) <- db[chr == .c & arm == .a & !is.na(position), get("symbol")]
      
      if (length(.genes) > 0) {
        
        .arr <- list(names(.genes), names(.genes), c("gene1", "gene2", "dist"))
        .arr <- array(dim = purrr::map_int(.arr, length), dimnames = .arr)
        
        purrr::walk(seq_along(.genes), \(.i) {
          .arr[.i,,"gene1"] <<- .genes[.i]
          .arr[,.i,"gene2"] <<- .genes[.i]
        })
        
        .arr[,,"dist"] <- abs(.arr[,,"gene1"] - .arr[,,"gene2"])
        
        .x <- data.table::data.table(
          gene1 = rep(rownames(.arr), ncol(.arr)), 
          gene2 = rep(colnames(.arr), each = nrow(.arr)), 
          dist = as.vector(.arr[,,"dist"]))
        
        
        .x <- .x[
          gene1 != gene2 & dist <= proximity_threshold, 
          .(chr = .c, arm = .a, 
            gene1, gene2, 
            sorted_pair = sort_gene_pairs(g1 = gene1, g2 = gene2), 
            distance = dist)]
      } else {
        .x <- NULL}
      
      .x}) |> data.table::rbindlist()

  if (ncol(output) == 0) {return(character())}

  output <- output[, unique(sorted_pair)]
  
  return(output)
}
