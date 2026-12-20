# Grist et al., Cell 2025 — STAMPEDE tumor transcriptomes

- **Paper:** Grist E, Dutey-Magni P, Parry MA, et al. *Cell* 2025 (2 Oct).
  PMID [40865526](https://pubmed.ncbi.nlm.nih.gov/40865526/),
  <https://www.cell.com/cell/fulltext/S0092-8674(25)00864-5>
- **GEO:** [GSE224644](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224644)
  (BioProject PRJNA932000). This is the only GEO series for the paper.
- **Cohort:** FFPE diagnostic prostate tumors from the STAMPEDE abiraterone and
  docetaxel comparisons (high-risk localized and metastatic, starting ADT).
- **Platform:** GPL5175, Affymetrix Human Exon 1.0 ST (Veracyte/Decipher),
  transcript-cluster (gene) level.

## Download

```bash
datasets/grist_2025_cell/download.sh          # processed matrix + platform table (~285 MB)
datasets/grist_2025_cell/download.sh --raw    # additionally the raw CEL archive (31 GB)
```

Output in `$PROSTATE_CURATE_DATA/grist_2025_cell/`:

| File | Size | Contents |
|---|---|---|
| `geo/GSE224644_series_matrix.txt.gz` | 198 MB | SCAN-normalized expression, 22,011 transcript clusters x 1,531 samples, plus per-sample metadata in the header |
| `geo/GPL5175_platform_table.txt` | 87 MB | Platform table mapping transcript cluster ID -> gene assignment, coordinates (hg19) |
| `geo/GSE224644_RAW.tar` (`--raw`) | 31 GB (33,489,817,600 bytes) | One `GSM*_*.CEL.gz` per sample; left unextracted |
| `MANIFEST.tsv` | | bytes + sha256 of everything downloaded |

## What was verified (download of 2026-11-15)

- Matrix is 22,011 x 1,531 with no missing values; values range about -1.9 to 18.1
  (SCAN, `SCAN.UPC` Bioconductor package).
- All 22,011 row IDs are present in the platform table; 17,635 have a gene
  assignment. The rest are intronic/exonic normalization-control clusters,
  AFFX controls, or unannotated.
- GEO lists 1,531 samples, while the series description says 1,523 tumor
  transcriptomes. Which 8 samples account for the difference is not stated in
  GEO.

## Clinical annotation: what is and is not public

GEO carries only three clinical fields per sample:

| Field | Notes |
|---|---|
| `gleason score` | 6-10; `NA` for 64 samples |
| `age at randomization` | years |
| `psa at randomization (ng/ml)` | `NA` for 55 samples |

Not in GEO: trial arm, metastatic status/volume, survival or progression
outcomes, Decipher or other classifier calls, and any link to STAMPEDE patient
IDs (samples are titled `prostate_cancer_primary_<n> (STAMPEDE)`). Outcome
analyses from the paper cannot be reproduced from the public deposit alone;
see the paper's data availability statement for the controlled-access route.

## Loading

R:

```r
library(GEOquery)
gse  <- getGEO(filename = "~/prostate_curate_data/grist_2025_cell/geo/GSE224644_series_matrix.txt.gz",
               getGPL = FALSE)
expr <- exprs(gse)   # 22,011 x 1,531
pd   <- pData(gse)   # age, Gleason, PSA
```

Python:

```python
import pandas as pd
expr = pd.read_csv("~/prostate_curate_data/grist_2025_cell/geo/GSE224644_series_matrix.txt.gz",
                   sep="\t", comment="!", index_col=0)
```
