# BaconData

BaconData prepares gene-pair data for the BaCoN package. It provides functions
to build proximity pairs from gene locations and retrieve human paralog pairs
from Ensembl, along with utilities for preparing and analyzing gene data.

## Installation

Install R (version 4.1.0 or later) and the dependencies listed in `DESCRIPTION`,
including the Bioconductor packages `biomaRt` and `sva`. From the parent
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

Build a local cache from Ensembl release 116, then read the pairs from it:

```r
cache <- "cache/ensembl_paralogs"
build_ensembl_paralog_cache(cache)
paralogs <- get_ensembl_paralogs(cache, min_identity = 20)
head(paralogs)
```

Building the cache requires an internet connection to Ensembl. The cache is
stored as RDS files in the chosen directory; existing files are reused.
`package_management.qmd` contains the data-building steps used in this project.
