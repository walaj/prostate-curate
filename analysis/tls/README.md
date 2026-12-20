# TLS-like expression programmes in prostate cancer

Question: do the downloaded bulk expression cohorts show evidence of tertiary
lymphoid structures (TLS) in prostate cancer?

Bulk expression cannot show a TLS; only histology can. These scripts test
whether a TLS-like transcriptional programme exists, whether it is more than
generic T-cell inflammation, whether it is tumour-specific, and whether it
tracks grade or outcome.

## Run

Requires the Grist and curatedPCaData downloads, and R with `S4Vectors`,
`data.table`, `matrixStats`, `survival`.

```bash
Rscript --vanilla analysis/tls/01_prepare.R    # harmonise 18 cohorts -> cohorts.rds
Rscript --vanilla analysis/tls/02_analyze.R    # main tables
Rscript --vanilla analysis/tls/03_controls.R   # matched-null, lymph-node and TCGA controls
```

Outputs go to `$PROSTATE_CURATE_DATA/analysis/tls/` (`table_*.tsv`,
`scores_per_sample.tsv`, `results.rds`).

## Design

- 16 cohorts analysed (`barwick` and `true` dropped: too few genes), about
  4,300 primary tumours, 300 metastases, 370 benign samples.
- Gene sets are in `00_common.R`: published TLS signatures (12-chemokine, Tfh,
  Cabrita 9-gene, Meylan 29-gene), a composite lymphoid-follicle set (lymphoid
  chemokines + follicular B-cell genes, no immunoglobulins), germinal-centre
  genes, and T-cell / plasma-cell / interferon controls.
- Everything is computed within cohort; cohorts are combined only by
  random-effects meta-analysis of within-cohort effect sizes.
- Immunoglobulin-heavy signatures are reported but not relied on, because
  benign prostate is rich in IgA plasma cells.

## Known limits

- No histology, so no true prevalence. Mixture-model estimates of a "TLS-high"
  fraction ranged from 1% to 56% across cohorts and are not usable.
- Exon-array cohorts (`grist`, `weiner`, `taylor`, `kim`, `icgcca`) have strong
  platform-wide background correlation; matched random gene sets correlate
  almost as well as the real ones there, so those cohorts cannot confirm or
  refute specific B-cell/chemokine coupling.
- `abida`, `ren`, `barbieri` are relative z-scores.
- Outcome data usable for only three cohorts (`tcga`, `taylor` recurrence;
  `friedrich` survival).
