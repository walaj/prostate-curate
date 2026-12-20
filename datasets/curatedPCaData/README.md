# curatedPCaData — 19 harmonized prostate cancer cohorts

- **Paper:** Laajala TD, et al. *Scientific Data* 2023.
- **Package:** [Bioconductor curatedPCaData](https://bioconductor.org/packages/curatedPCaData/)
  ([GitHub](https://github.com/Syksy/curatedPCaData)), CC BY 4.0.
- **Hosting:** Bioconductor ExperimentHub, IDs EH7882-EH8065 (184 resources,
  all dated 2023-02-15).

Each cohort is split into per-data-type `.Rds` files: gene-level expression,
curated clinical table (`colData`), sample map, and where available copy
number, mutations, immune deconvolution and pathway/risk scores. Expression
files are plain matrices readable with base R `readRDS`; the clinical `colData`
tables are `DFrame` objects and need the Bioconductor `S4Vectors` package.

## Download

```bash
datasets/curatedPCaData/download.sh              # everything, ~343 MB
datasets/curatedPCaData/download.sh --list       # list files and sizes only
datasets/curatedPCaData/download.sh tcga taylor  # selected cohorts
```

The script reads the live ExperimentHub index to resolve file URLs and fetches
them with `curl`; R is not needed to download. Requires `sqlite3`.

Output in `$PROSTATE_CURATE_DATA/curatedPCaData/`:

- `rds/<cohort>_<datatype>_20230215.Rds`
- `experimenthub_index.tsv` — ExperimentHub ID, file, source URL
- `MANIFEST.tsv` — bytes + sha256

## Cohorts and sizes (measured 2026-11-15)

| Cohort | Total MB | Expression type | Other omics |
|---|---|---|---|
| weiner | 95.9 | `gex.rma` | |
| kim | 35.4 | `gex.rma` | |
| friedrich | 32.9 | `gex.logq` | |
| tcga | 27.9 | `gex.rsem.log` | CNA, mutations |
| icgcca | 27.6 | `gex.rma` | |
| abida | 26.2 | `gex.relz` | CNA, mutations |
| taylor | 25.7 | `gex.rma` | CNA (GISTIC + logR), mutations |
| wang | 14.3 | `gex.rma` | |
| chandran | 11.7 | `gex.rma` | |
| kunderfranco | 8.6 | `gex.logr` | |
| wallace | 8.6 | `gex.rma` | |
| igc | 7.9 | `gex.rma` | |
| sun | 7.6 | `gex.rma` | |
| ren | 6.0 | `gex.relz` | mutations |
| barbieri | 3.2 | `gex.relz` | CNA, mutations |
| baca | 1.8 | none | CNA, mutations |
| true | 0.9 | `gex.logr` | |
| barwick | 0.2 | `gex.logq` | |
| hieronymus | 0.1 | none | CNA |
| **Total** | **342.5** | | |

Expression plus clinical tables alone are about 320 MB of that.

## Caveats

- Expression is gene-level and already processed by the package authors; units
  differ by cohort (RMA, log-quantile, RSEM log, log-ratio).
- `abida`, `ren` and `barbieri` expression is the cBioPortal **relative
  z-score**, not abundance. For absolute expression of those cohorts go back to
  the original source.
- Coverage varies: `barwick` has only 482 genes and `true` 3,615; `tcga`
  expression covers 461 samples; `baca` and `hieronymus` have no expression.
- This is a 2023 snapshot. Raw data and anything published since are not here.

## Loading

Directly from the files (all 184 verified to load on 2026-11-15):

```r
d    <- "~/prostate_curate_data/curatedPCaData/rds"
expr <- readRDS(file.path(d, "tcga_gex.rsem.log_20230215.Rds"))
clin <- readRDS(file.path(d, "tcga_colData_20230215.Rds"))
```

As MultiAssayExperiment objects (downloads again into the ExperimentHub cache):

```r
BiocManager::install("curatedPCaData")
mae <- curatedPCaData::getPCa("tcga")
```
