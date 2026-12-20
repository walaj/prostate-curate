# TCGA-PRAD whole-slide H&E images

- **Source:** NCI Genomic Data Commons (GDC), project TCGA-PRAD, data type
  "Slide Image". Open access, no token.
- **Format:** Aperio `.svs`. View with QuPath; read in Python with OpenSlide.

| Set | Flag | Slides | Patients | Size | Notes |
|---|---|---|---|---|---|
| Diagnostic | (default) | 449 | 403 | ~438 GB | FFPE H&E, `-DX` in the file name; best morphology |
| Tissue | `--frozen` | 723 | 490 | ~151 GB | Frozen sections (`-TS`/`-BS`) cut from the block that was sequenced |

Counts and sizes as returned by the GDC API on 2026-11-15.

## Download

These do not fit on a laptop disk; point `PROSTATE_CURATE_DATA` at a large volume.

```bash
export PROSTATE_CURATE_DATA=/Volumes/wala24T/prostate_curate_data
datasets/tcga_prad_slides/download.sh                  # diagnostic slides
datasets/tcga_prad_slides/download.sh --frozen         # frozen-section slides
datasets/tcga_prad_slides/download.sh --list           # manifest only
datasets/tcga_prad_slides/download.sh --cases ids.txt  # only listed patients (TCGA-XX-XXXX per line)
datasets/tcga_prad_slides/download.sh --jobs 6         # parallel downloads (default 4)
```

Output in `$PROSTATE_CURATE_DATA/tcga_prad_slides/{diagnostic,tissue}/`:

- `*.svs` — one file per slide; the first 12 characters are the patient ID,
  which matches the TCGA expression sample IDs.
- `gdc_manifest.tsv` — GDC file ID, file name, md5, bytes, patient.
- `.verified/` — a marker per slide whose md5 matched the GDC record.

The script is resumable: re-running skips verified slides, resumes partial
ones, and re-downloads any that failed the md5 check.
