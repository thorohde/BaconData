# BaconData

BaconData prepares gene-pair data for the BaCoN package. It provides functions
to build proximity pairs from gene locations and retrieve human paralog pairs
from Ensembl, along with utilities for preparing and analyzing gene data.

## Installation

Install R (version 4.1.0 or later) and the dependencies listed in `DESCRIPTION`,
including the Bioconductor package `sva`. From the parent
directory of a local checkout, install the package with:

```sh
R CMD INSTALL BaconData
```

## Proximity pairs

The package includes a coding-gene database and precomputed proximity pairs.
To build pairs again using a distance threshold of 10 million bases:

```r
library(BaconData)

data("gene_database_coding", package = "BaconData")
pairs <- build_proximity_pairs(gene_database_coding, proximity_threshold = 1e7)
head(pairs)
```

Pairs are returned as gene symbols joined by a semicolon. Genes are paired
within the same chromosome arm when their positions are within the threshold.
To build a gene database from local DepMap guide-map and gene files, use
`build_gene_database(guide_map_file, gene_file)`.

## Ensembl paralog pairs

The package includes precomputed human paralog pairs from Ensembl release 116,
filtered to a maximum reported sequence identity of at least 20%, including
pairs at exactly 20%. The table contains `gene1`, `gene2`, semicolon-separated
`sorted_pair`, and `ident` in percent. For each pair, `ident` is the maximum
of both directional identities across all matching records:

```r
data("ensembl_paralogs", package = "BaconData")
head(ensembl_paralogs)
```

The internal `build_paralog_database()` function builds these pairs from local
Ensembl homology and gene annotation files. `package_management.qmd` contains
the data-building steps used in this project.
