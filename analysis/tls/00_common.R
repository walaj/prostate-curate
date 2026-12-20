# Shared definitions for the TLS (tertiary lymphoid structure) expression analysis.

DATA <- Sys.getenv("PROSTATE_CURATE_DATA", file.path(path.expand("~"), "prostate_curate_data"))
OUT  <- file.path(DATA, "analysis", "tls")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- Gene sets --------------------------------------------------------------
# Published TLS signatures plus control sets used to separate a TLS-like
# programme from generic T-cell inflammation and from the plasma-cell / IgA
# compartment that is constitutively abundant in benign prostate.
GENESETS <- list(
  # Coppola et al. 2011, 12-chemokine TLS signature
  chemokine12 = c("CCL2", "CCL3", "CCL4", "CCL5", "CCL8", "CCL18", "CCL19", "CCL21",
                  "CXCL9", "CXCL10", "CXCL11", "CXCL13"),
  # Gu-Trantien et al. 2013, T follicular helper signature
  tfh8 = c("CXCL13", "CD200", "FBLN7", "ICOS", "SGPP2", "SH2D1A", "TIGIT", "PDCD1"),
  # Cabrita et al. 2020, 9-gene TLS signature
  cabrita9 = c("CD79B", "CD1D", "CCR6", "LAT", "SKAP1", "CETP", "EIF1AY", "RBP5", "PTGDS"),
  # Meylan et al. 2022, 29-gene TLS imprint (immunoglobulin heavy)
  meylan29 = c("IGHA1", "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHGP", "IGHM", "IGKC",
               "IGLC1", "IGLC2", "IGLC3", "JCHAIN", "CD79A", "FCRL5", "MZB1", "SSR4",
               "XBP1", "TRBC2", "IL7R", "CXCL12", "LUM", "C1QA", "C7", "CD52", "APOE",
               "PLTP", "PTGDS", "PIM2", "DERL3"),
  # Composite for this analysis: lymphoid-follicle organisation. Lymphoid
  # chemokines + their receptors + naive/follicular B-cell identity. Excludes
  # immunoglobulin genes and interferon chemokines on purpose.
  follicle = c("CXCL13", "CCL19", "CCL21", "LTB", "CXCR5", "CCR7", "SELL",
               "MS4A1", "CD19", "CD79A", "CD79B", "CD22", "CR2", "FCER2", "BANK1"),
  # Germinal-centre / follicular dendritic cell genes: mature TLS
  germinal = c("AICDA", "RGS13", "GCSAM", "MEF2B", "SERPINA9", "ELL3", "BCL6",
               "CR2", "FDCSP", "CXCL13"),
  # Controls
  tcell  = c("CD3D", "CD3E", "CD3G", "CD2", "CD5", "CD8A", "CD8B", "CD4", "GZMK", "TRAT1"),
  plasma = c("JCHAIN", "MZB1", "TNFRSF17", "SDC1", "IGKC", "IGHA1", "IGHG1", "IGLL5",
             "DERL3", "TXNDC5", "IGJ"),
  ifn    = c("CXCL9", "CXCL10", "CXCL11", "IDO1", "GBP5", "STAT1", "IFNG", "GBP4")
)

# z-score rows (genes) across the given columns
zrows <- function(m) {
  mu <- rowMeans(m, na.rm = TRUE)
  s  <- apply(m, 1, sd, na.rm = TRUE)
  s[!is.finite(s) | s == 0] <- NA
  (m - mu) / s
}

# Signature score: mean of gene z-scores. `ref` = columns used to centre/scale.
score_set <- function(m, genes, ref = seq_len(ncol(m))) {
  g <- intersect(genes, rownames(m))
  if (length(g) < 3) return(rep(NA_real_, ncol(m)))
  sub <- m[g, , drop = FALSE]
  mu <- rowMeans(sub[, ref, drop = FALSE], na.rm = TRUE)
  s  <- apply(sub[, ref, drop = FALSE], 1, sd, na.rm = TRUE)
  s[!is.finite(s) | s == 0] <- NA
  colMeans((sub - mu) / s, na.rm = TRUE)
}
