# CCLE prostate cell line RNA-seq (fusion control set)

- **Source:** Cancer Cell Line Encyclopedia (Ghandi et al., Nature 2019),
  SRA/ENA study PRJNA523380. Open access.
- **Data:** one paired-end 101 bp run per line (HiSeq 2500), 78.6 GB of
  gzipped FASTQ in total.
- **Purpose:** known-answer inputs for testing a fusion-calling pipeline.

| Key | Cell line | Run | Read pairs | FASTQ | Expected |
|---|---|---|---|---|---|
| `VCAP` | VCaP | SRR8618305 | 136.2 M | 16.2 GB | TMPRSS2-ERG |
| `NCIH660` | NCI-H660 | SRR8616157 | 90.6 M | 11.5 GB | TMPRSS2-ERG |
| `LNCAP` | LNCaP clone FGC | SRR8615547 | 72.9 M | 8.0 GB | ETV1 rearrangement (genomic insertion; may not give a fusion transcript) |
| `22RV1` | 22Rv1 | SRR8616169 | 96.8 M | 11.6 GB | no ETS fusion |
| `PC3` | PC-3 | SRR8615641 | 71.0 M | 8.3 GB | no ETS fusion |
| `DU145` | DU145 | SRR8615300 | 63.7 M | 7.3 GB | no ETS fusion |
| `MDAPCA2B` | MDA-PCa-2b | SRR8615579 | 68.6 M | 7.5 GB | no ETS fusion |
| `PRECLH` | PrEC LH (immortalised normal epithelium) | SRR8615973 | 63.8 M | 8.2 GB | normal-like control |

The "Expected" column is from the general literature and was not verified
here. CCLE published fusion calls for these same runs, which make a fuller
truth set.

## Download

```bash
export PROSTATE_CURATE_DATA=/Volumes/wala24T/prostate_curate_data
datasets/ccle_prostate_rnaseq/download.sh                 # all eight, from ENA
datasets/ccle_prostate_rnaseq/download.sh VCAP NCIH660    # selected lines
datasets/ccle_prostate_rnaseq/download.sh --list          # manifest only

# when ENA is slow: fetch .sra from the NCBI bucket on AWS and convert
micromamba create -n sratools -c conda-forge -c bioconda sra-tools pigz
micromamba run -n sratools datasets/ccle_prostate_rnaseq/download.sh --source sra
```

Two routes to the same reads:

- `--source ena` (default): ready-made `fastq.gz`, md5-checked. No extra tools.
  On 2026-11-15 ENA served under 1 MB/s from the US, so it was not used.
- `--source sra`: downloads `.sra` files (72.9 GB, md5-checked), converts with
  `fasterq-dump`, checks the read-pair count against the archive record,
  gzips, and removes the `.sra`. Needs about 150 GB of scratch space in the
  output directory during conversion of the largest run.

Output in `$PROSTATE_CURATE_DATA/ccle_prostate_rnaseq/`:
`<run>_1.fastq.gz`, `<run>_2.fastq.gz`, a manifest, and `.verified/` markers.
The gzipped files from the two routes hold the same reads but are not
byte-identical.

The original CCLE BAMs (hg19) also exist in SRA's source-file bucket, but
fusion callers generally want FASTQ, so they are not fetched.
