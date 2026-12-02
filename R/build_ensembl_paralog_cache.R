#' Build an Ensembl paralog cache
#'
#' Download human protein-coding paralog attributes from Ensembl release 116
#' into separate RDS files. Existing files are reused.
#'
#' @param path Directory in which to store the cache. It is created if needed.
#' @param ensembl_infos Character vector of Ensembl attributes to retrieve.
#'   Each is requested alongside the two Ensembl gene identifiers.
#'
#' @return No useful return value. Successful requests are saved as RDS files
#'   in `path`; connection and request failures are reported by message.
#' @export build_ensembl_paralog_cache

build_ensembl_paralog_cache <- function(
  path,
  ensembl_infos = c(
    "external_gene_name",
    paste0(
      "hsapiens_paralog_",
      c(
        "associated_gene_name",
        "perc_id_r1",
        "perc_id",
        "subtype",
        "orthology_type"
      )
    )
  )
) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)

  all_files <- paste0("ensembl_info_", ensembl_infos)

  complete <- purrr::map_lgl(
    all_files,
    ~ file.exists(file.path(path, paste0(.x, ".rds")))
  )

  print(paste0(sum(complete, na.rm = T), " / ", length(all_files)))

  # each information type is queued independently, but together with
  # "ensembl_gene_id" and "hspapens_paralog_ensembl_gene". This allows
  # to clearly connect all collected information types to the respective pairs

  ensembl <- purrr::safely(biomaRt::useEnsembl)(
    biomart = "genes",
    dataset = "hsapiens_gene_ensembl",
    version = 116
    #host = "https://www.ensembl.org"
  )

  if (!is.null(ensembl$error)) {
    message(paste0(
      "Ensembl connection failed: ",
      conditionMessage(ensembl$error)
    ))
    return(invisible(NULL))
  }
  ensembl <- ensembl$result

  safe_getBM <- purrr::safely(biomaRt::getBM)

  for (.info in sample(ensembl_infos)) {
    .fpath <- file.path(path, paste0("ensembl_info_", .info, ".rds"))

    if (!file.exists(.fpath)) {
      message(paste0(.info, "..."))
      .d <- safe_getBM(
        useCache = FALSE,
        attributes = c(
          "ensembl_gene_id",
          "hsapiens_paralog_ensembl_gene",
          .info
        ),
        filters = c("with_hsapiens_paralog", "transcript_biotype"),
        values = list(TRUE, "protein_coding"),
        mart = ensembl
      )

      if (is.null(.d$error)) {
        saveRDS(.d$result, .fpath)
      } else {
        message(paste0(.info, " failed: ", conditionMessage(.d$error)))
      }
    } else {
      d <- readRDS(.fpath)
    }
  }
}

#build_ensembl_paralog_cache_chromosome_wise <- \(
#  path,
#  ensembl_infos = c("external_gene_name",
#                    paste0("hsapiens_paralog_",
#                          c("associated_gene_name",
#                            "perc_id_r1",
#                            "perc_id",
#                            "subtype",
#                            "orthology_type")))) {
#
#  if (!dir.exists(path)) {dir.create(path)}
#
#  all_files <- apply(expand.grid("ensembl_info", ensembl_infos, "chr", chromosomes),
#                     1, paste, collapse = "_")
#
#  complete <- sapply(all_files, \(.) file.exists(fp(path, paste0(., ".rds"))))
#
#  print(paste0(sum(complete, na.rm = T), " / ", length(all_files)))
#
#  ensembl <- biomaRt::useEnsembl(biomart = "ENSEMBL_MART_ENSEMBL",
#                                 dataset = "hsapiens_gene_ensembl",
#                                 host = "https://www.ensembl.org")
#
#  # each information type is queued independently, but together with
#  # "ensembl_gene_id" and "hspaoens_paralog_ensembl_gene". This allows
#  # to clearly connect all collected information types to the respective pairs
#  job::job({
#    for (.info in sample(ensembl_infos)) {
#
#      for (chr in sample(chromosomes)) {
#        message(paste0(.info, ", chromosome ", chr, "..."))
#        d <- biomaRt::getBM(
#          useCache = F,
#          attributes = c("ensembl_gene_id",
#                         "hsapiens_paralog_ensembl_gene", .info),
#          filters = c("with_hsapiens_paralog",
#                      "transcript_biotype", "chromosome_name"),
#          values = list(T, "protein_coding", chr),
#          mart = ensembl) %>%
#          cacheR(paste0("ensembl_info_", .info, "_chr_", chr), path)}}},
#    packages = c("biomaRt", "stringr"),
#    import = c(cacheR, ensembl_infos, chromosomes, ensembl, path),
#    title = paste0("Biomart call"))
#}
