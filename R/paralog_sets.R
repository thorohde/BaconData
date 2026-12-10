#' Manuscript paralog sets
#'
#' Paralog and ohnolog gene-pair sets used in the BaCoN manuscript. The sets
#' are derived from published supplementary data using the manuscript's
#' selection criteria.
#'
#' @format A named list of seven data tables. Each table contains `gene1`,
#'   `gene2`, `sorted_pair` (alphabetically sorted symbols separated by a
#'   semicolon), `chr1` and `chr2` (chromosomes from
#'   [gene_database_coding]). Additional columns are described below.
#' \describe{
#'   \item{ito}{Pairs with LFC > 0 and FDR <= 0.05 in at least one cell line.}
#'   \item{anvar_standard}{The published standard set, including `score`.}
#'   \item{ohnologs}{Protein-coding relaxed 2R ohnolog pairs with weighted
#'     global mean < 0.05 and self weighted global mean < 0.3.}
#'   \item{dekegel_val}{Validated pairs from the supplementary table.}
#'   \item{dekegel}{Pairs with A2 status coefficient < 0 and adjusted p < 0.1.}
#'   \item{anvar}{Pairs with an observed minus expected LFC <= -1 in at least
#'     one cell line. `n_ess` counts those cell lines; `A375`, `A549`, `K562`,
#'     and `Meljuso` contain the observed minus expected LFCs.}
#'   \item{thompson}{Pairs significant in more than one of A375, Mewo and RPE.
#'     The corresponding logical columns indicate membership, and
#'     `sign_cell_lines` counts the cell lines.}
#' }
#' @source The manuscript data-building script and supplementary data from
#'   [Ito et al. (2021)](https://doi.org/10.1038/s41588-021-00967-z),
#'   [Anvar et al.](https://doi.org/10.6084/m9.figshare.24243832.v1),
#'   [De Kegel et al. (2021)](https://doi.org/10.1016/j.cels.2021.08.006),
#'   [Thompson et al. (2021)](https://doi.org/10.1038/s41467-021-21478-9),
#'   and the OHNOLOGS database.
"paralog_sets"
