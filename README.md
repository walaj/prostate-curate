# prostate-curate

Scripts and instructions for downloading publicly available prostate cancer
datasets. The repository holds only the recipes; the data itself is never
committed.

## Layout

```
datasets/<study>/download.sh   one downloader per study
datasets/<study>/README.md     what the study is, what is (and is not) public
scripts/lib/                   shared download helpers
scripts/ena_fastq.sh           FASTQ for any open run/study from ENA
scripts/sra_fastq.sh           same, via NCBI SRA on AWS + fasterq-dump
analysis/<topic>/              analyses run on the downloaded data
```

## Where data goes

Everything is written to `$PROSTATE_CURATE_DATA`, default `~/prostate_curate_data`,
in one subdirectory per study. Each study directory gets a `MANIFEST.tsv`
(file, bytes, sha256) after a successful run.

Downloaders are idempotent and resumable: re-running skips complete files and
resumes partial ones.

Requirements: `bash`, `curl`, `shasum`; `sqlite3` for curatedPCaData.

## Datasets

| Study | Data | Source | Command |
|---|---|---|---|
| [Grist et al., Cell 2025](datasets/grist_2025_cell/) (STAMPEDE) | Expression arrays, 1,531 tumors | GEO GSE224644 | `datasets/grist_2025_cell/download.sh [--raw]` |
| [curatedPCaData](datasets/curatedPCaData/) (Laajala et al., Sci Data 2023) | 19 harmonized cohorts: expression, clinical, some CNA/mutations | Bioconductor ExperimentHub | `datasets/curatedPCaData/download.sh [--list] [cohort ...]` |
| [TCGA-PRAD slides](datasets/tcga_prad_slides/) | H&E whole-slide images, 449 diagnostic (~438 GB) + 723 frozen (~151 GB) | NCI GDC, open access | `datasets/tcga_prad_slides/download.sh [--frozen] [--cases FILE]` |
| [CCLE prostate cell lines](datasets/ccle_prostate_rnaseq/) | RNA-seq FASTQ, 8 lines, 78.6 GB; fusion control set | SRA/ENA PRJNA523380 | `datasets/ccle_prostate_rnaseq/download.sh [--source sra] [LINE ...]` |
