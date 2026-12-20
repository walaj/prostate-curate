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

## Open follow-ups

Status as of 2026-12-20, when the project was paused. Everything in the table
above was downloaded and checksum-verified, except the 723 frozen TCGA slides,
which were not downloaded.

### Fusion pipeline inputs

- **Which fusion caller will be used?** Undecided. It determines whether FASTQ
  alone is enough or aligned BAMs are also needed.
- **Check the cell-line truth set.** The "Expected" fusions in
  [datasets/ccle_prostate_rnaseq](datasets/ccle_prostate_rnaseq/) are from the
  general literature. Compare against CCLE's published fusion calls before
  using them to score a pipeline.
- **Patient tumour RNA-seq.** Proposed next step: pull 10-20 samples from
  PRJNA624313 with `scripts/sra_fastq.sh` before committing to the full study.
  Open-access candidates checked at ENA on 2026-11-15:

  | Study | Runs | Layout | Size | Note |
  |---|---|---|---|---|
  | PRJNA624313 | 228 | paired 101 bp | 1,774 GB | rRNA-depleted, ~57 M reads per run; first choice |
  | PRJNA1217849 | 197 | paired 151 bp | 1,628 GB | |
  | PRJNA579899 | 105 | paired 126 bp | 989 GB | |
  | PRJNA520923, PRJNA820785 | | paired 50 bp | | include LuCaP PDX samples (mouse reads) |
  | PRJNA237581 | | paired 44 bp | | FFPE |
  | PRJNA614979 | | single-end | | unsuitable for fusion calling |

  Sample labels for PRJNA624313 and PRJNA579899 are uninformative in the
  archive, and the papers behind these studies have not been read; do that
  before choosing samples.

### Controlled-access data

Not attempted. Raw reads for the main patient cohorts need a dbGaP application
through an institution (eRA Commons PI account plus a Signing Official):
TCGA (phs000178), GTEx (phs000424), SU2C (phs000915), Beltran (phs000909),
WCDT (phs001648). European cohorts in EGA are a separate, slower process.
Whether an institutional route is available is still an open question.

### More open datasets to add

Suggested but not started, and the accessions have not been verified:

- TCGA-PRAD expression from the GDC and SU2C from cBioPortal, for absolute
  expression values (several curatedPCaData cohorts are relative z-scores).
- Decipher GEO cohorts: GSE46691, GSE62116, GSE62667, GSE72291, GSE79957.
- Taylor et al. GSE21032.
- Single-cell and spatial datasets: not yet decided whether these are in scope.

### Skipped on purpose

- Grist raw CEL archive (31 GB): `datasets/grist_2025_cell/download.sh --raw`.
- TCGA-PRAD frozen-section slides (723 slides, ~151 GB):
  `datasets/tcga_prad_slides/download.sh --frozen`.

### TLS analysis

See [analysis/tls](analysis/tls/). Still to do:

- Score the TCGA diagnostic slides for lymphoid aggregates and compare with
  the per-sample expression scores (`scores_per_sample.tsv`). Expression alone
  did not give a defensible prevalence estimate.
- Add spatial data, if it comes into scope.
- No figures have been made.

### Known issue

Two long background downloads (TCGA slides and the first CCLE run) exited
non-zero with log lines missing, although every file verified on re-run. The
cause was not found. If a run reports an error, re-run the same command: it
verifies what is present and resumes anything missing.
