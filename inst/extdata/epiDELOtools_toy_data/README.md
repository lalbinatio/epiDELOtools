# epiDELOtools synthetic example data

All files in this directory are synthetic and have no biological interpretation.
They are intended for epiDELOtools vignettes, tutorials and package tests.

## epiDELO_output/

- `shortreads_variableMCL.vcf`
  Synthetic epiDELO-style short-read VCF.
  `DP` and `AC` are stored in the INFO field.

- `MultiClusterRegions_ARI.txt`
  Synthetic multi-cluster epiDELO regions.

- `OneClusterRegions.txt`
  Synthetic one-cluster epiDELO regions.

## chromatin_states/

Headerless four-column BED files:
chromosome, 0-based start, end, chromatin state.

## WGBS/

- `WGBS_toy.tsv`  
  Synthetic WGBS methylation table containing genomic coordinates followed by
  methylation values for several example samples.

- `barcode_samples.txt`
  Synthetic WGBS sample metadata.

## Example

```r
library(epiDELOtools)

toy_dir <- system.file(
  "extdata",
  "epiDELOtools_toy_data",
  package = "epiDELOtools"
)

set_epidelo_path(
  file.path(toy_dir, "epiDELO_output")
)

variable <- read_variable_pos()
regions <- read_regions()
```
