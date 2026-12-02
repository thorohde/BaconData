#' Build a coding-gene database
#'
#' Combine DepMap gene annotations with median guide alignment positions for
#' protein-coding genes. Only guides marked as used by Chronos are included.
#'
#' @param guide_map_file Path to a DepMap guide-map file containing
#'   `UsedByChronos`, `sgRNA`, `GenomeAlignment`, `Gene`, and `nAlignments`.
#' @param gene_file Path to a gene annotation file containing `symbol`,
#'   `ensembl_gene_id`, `name`, `locus_group`, `locus_type`, and `location`.
#'
#' @return A data table of protein-coding gene annotations with chromosome,
#'   chromosome arm, and median guide position where available.
#' @import data.table
#' @export build_gene_database

build_gene_database <- function(guide_map_file, gene_file) {
  stopifnot(
    "Guide map file does not exist." = file.exists(guide_map_file),
    "Gene file does not exist." = file.exists(gene_file)
  )

  gene_map <- data.table::fread(
    input = guide_map_file,
    select = c(
      "UsedByChronos",
      "sgRNA",
      "GenomeAlignment",
      "Gene",
      "nAlignments"
    ),
    col.names = c("UsedByChronos", "sgRNA", "alignment", "gene", "nAlignments")
  )

  gene_map <- gene_map[(UsedByChronos)]

  gene_map[, `:=`(
    symbol = stringr::str_split_i(gene, " \\(", 1),
    chr = gsub("chr", "", stringr::str_split_i(alignment, "_", 1)),
    position = as.integer(stringr::str_split_i(alignment, "_", 2))
  )]

  gene_map <- gene_map[,
    .(position = round(stats::median(position, na.rm = TRUE), 0)),
    by = .(symbol, chr)
  ]

  gene_database <- data.table::fread(
    input = gene_file,
    select = c(
      "symbol",
      "ensembl_gene_id",
      "name",
      "locus_group",
      "locus_type",
      "location"
    ),
    col.names = c(
      "symbol",
      "ensembl_id",
      "name",
      "locus_group",
      "locus_type",
      "location"
    )
  )

  gene_database[, `:=`(
    arm = data.table::fcase(
      grepl("p", location) , "p" ,
      grepl("q", location) , "q"
    )
  )]

  gene_database_coding <- data.table::merge.data.table(
    gene_database[locus_group == "protein-coding gene"],
    gene_map[, .(symbol, chr, position)],
    by = "symbol",
    all.x = TRUE
  )

  return(gene_database_coding)
}
