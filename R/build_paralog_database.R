#' Build a human paralog database
#'
#' Combine Ensembl homology data and gene annotations to produce human
#' paralog pairs filtered by sequence identity.
#'
#' @param homolog_file Path to an Ensembl Compara homologies TSV file,
#'   optionally gzip-compressed.
#' @param gene_db_file Path to a human Ensembl GTF gene annotation file.
#' @param min_identity Minimum of the maximum reported sequence identities
#'   for a pair, in percent. Pairs at the threshold are included.
#'
#' @return A data table with `gene1`, `gene2`, `sorted_pair`, and `ident` in
#'   percent. For each sorted pair, `ident` is the maximum directional identity
#'   across all matching records. Pairs without both gene names are omitted.
#' @keywords internal
build_paralog_database <- \(
  homolog_file,
  #https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz
  gene_db_file,
  #https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
  min_identity = 20
) {
  paralogs <- fread(
    homolog_file,
    select = c(
      "species",
      "homology_species",
      "gene_stable_id",
      "identity",
      "homology_type",
      "homology_gene_stable_id",
      "homology_identity",
      "homology_id"
    )
  )

  paralogs <- paralogs[
    species == "homo_sapiens" & homology_species == "homo_sapiens",
    .(
      homology_gene_stable_id,
      gene_stable_id,
      max_identity = pmax(identity, homology_identity)
    )
  ]

  #####

  gene_names <- fread(
    gene_db_file,
    sep = "\t",
    header = FALSE,
    skip = "#!",
    quote = ""
  )

  gene_names <- gene_names[V3 == "gene"]

  extract_attribute <- function(x, name) {
    pattern <- paste0('(?:^|; )', name, ' "([^"]+)"')
    match <- regexec(pattern, x, perl = TRUE)
    values <- regmatches(x, match)
    vapply(
      values,
      \(value) if (length(value) > 1) value[2] else NA_character_,
      ""
    )
  }

  gene_names <- gene_names[, .(
    ensembl_gene_id = extract_attribute(V9, "gene_id"),
    gene_name = extract_attribute(V9, "gene_name")
  )]
  gene_names <- gene_names[
    !is.na(gene_name),
    .N,
    by = .(ensembl_gene_id, gene_name)
  ][, .(ensembl_gene_id, gene_name)]

  output <- paralogs |>
    merge(
      gene_names,
      by.x = "gene_stable_id",
      by.y = "ensembl_gene_id",
      all.x = TRUE
    ) |>
    merge(
      gene_names[, .(ensembl_gene_id, homolog_name = gene_name)],
      by.x = "homology_gene_stable_id",
      by.y = "ensembl_gene_id",
      all.x = TRUE
    )

  output <- output[
    !is.na(gene_name) &
      !is.na(homolog_name) &
      max_identity >= min_identity,
    .(ident = max(max_identity)),
    by = .(sorted_pair = sort_gene_pairs(gene_name, homolog_name))
  ]
  output[, c("gene1", "gene2") := tstrsplit(sorted_pair, ";", fixed = TRUE)]
  setcolorder(output, c("gene1", "gene2", "sorted_pair", "ident"))

  return(output)
}
