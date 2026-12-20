# Control analyses for the TLS programme results.
#  a) expression-matched random gene sets as the null for B-cell <-> lymphoid
#     chemokine coupling and for germinal-centre <-> follicle coupling
#     (guards against platform-wide background correlation)
#  b) metastases: is the signal just lymph-node tissue?
#  c) TCGA: absolute expression of hallmark genes, tumour vs adjacent normal
#
# Run: Rscript --vanilla analysis/tls/03_controls.R

args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "00_common.R"))
set.seed(2)
cohorts <- readRDS(file.path(OUT, "cohorts.rds"))
cohorts <- cohorts[setdiff(names(cohorts), c("barwick", "true"))]
options(width = 200, digits = 3)

B_GENES  <- c("MS4A1", "CD19", "CD79A", "CD79B", "CD22", "BANK1", "CR2", "FCER2")
CK_GENES <- c("CXCL13", "CCL19", "CCL21", "LTB", "CCR7", "CXCR5", "SELL")
GC_ONLY  <- c("AICDA", "RGS13", "GCSAM", "MEF2B", "SERPINA9", "ELL3")
IMMUNE   <- unique(unlist(GENESETS))

pc <- function(x, y, z) {  # partial Spearman given one covariate
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  cor(resid(lm(rank(x[ok]) ~ rank(z[ok]))), resid(lm(rank(y[ok]) ~ rank(z[ok]))))
}
matched_sets <- function(mu, genes, pool, k = 200) {  # random sets matched on mean expression
  r <- rank(mu[pool]); names(r) <- pool
  rg <- rank(mu)[genes] * length(pool) / length(mu)
  lapply(seq_len(k), function(i) unique(sapply(rg, function(t) {
    cand <- names(r)[abs(r - t) <= max(25, 0.01 * length(pool))]
    sample(cand, 1)
  })))
}

out <- list()
for (co in names(cohorts)) {
  x <- cohorts[[co]]$expr; st <- as.character(cohorts[[co]]$pheno$sample_type)
  tum <- which(st == "primary"); if (length(tum) < 20) tum <- which(st == "metastatic")
  xt <- x[, tum]; xt <- xt[rowSums(is.finite(xt)) >= 0.8 * ncol(xt), ]
  mu <- rowMeans(xt, na.rm = TRUE)
  pool <- setdiff(rownames(xt), IMMUNE)
  tc <- score_set(xt, GENESETS$tcell); ck <- score_set(xt, CK_GENES)
  fol <- score_set(xt, setdiff(GENESETS$follicle, "CR2")); bb <- score_set(xt, B_GENES)
  gco <- score_set(xt, GC_ONLY)
  obs_b <- pc(bb, ck, tc)
  nb <- sapply(matched_sets(mu, intersect(B_GENES, rownames(xt)), pool), function(g) pc(score_set(xt, g), ck, tc))
  if (all(is.na(gco))) { obs_g <- NA; ng <- NA } else {
    obs_g <- pc(gco, fol, tc)
    ng <- sapply(matched_sets(mu, intersect(GC_ONLY, rownames(xt)), pool), function(g) pc(score_set(xt, g), fol, tc))
  }
  out[[co]] <- data.frame(cohort = co, n = length(tum),
    B_chemo_partial = obs_b, null_mean = mean(nb), null_q99 = quantile(nb, 0.99), z = (obs_b - mean(nb)) / sd(nb),
    GC_follicle_partial = obs_g, gc_null_mean = mean(ng), gc_null_q99 = quantile(ng, 0.99, na.rm = TRUE),
    gc_z = (obs_g - mean(ng)) / sd(ng))
}
ctl <- do.call(rbind, out); rownames(ctl) <- NULL
cat("\n##### a) Coupling given T-cell score, vs 200 expression-matched random sets\n"); print(ctl, row.names = FALSE)
write.table(ctl, file.path(OUT, "table_controls_matched_null.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- b) metastases and lymph nodes -----------------------------------------
x <- cohorts$abida$expr; ph <- cohorts$abida$pheno
site <- as.character(ph$metastatic_site); ln <- site == "lymph_node"
fol <- score_set(x, GENESETS$follicle)
top <- fol >= quantile(fol, 0.9)
cat("\n##### b) SU2C mCRPC (abida): follicle score by biopsy site\n")
print(data.frame(site = names(table(site)), n = as.vector(table(site)),
                 n_in_top_decile = as.vector(table(site, top)[, "TRUE"]),
                 frac_in_top_decile = as.vector(table(site, top)[, "TRUE"] / table(site))), row.names = FALSE)
cat("Fisher test, lymph node vs other in top decile: p =", fisher.test(table(ln, top))$p.value, "\n")
mpc <- function(m) { cc <- cor(t(m), method = "spearman", use = "pair"); mean(cc[upper.tri(cc)], na.rm = TRUE) }
for (lab in c("lymph node", "non-lymph-node")) {
  idx <- if (lab == "lymph node") which(ln) else which(!ln)
  xs <- x[, idx]; g <- intersect(GENESETS$follicle, rownames(xs))
  null <- replicate(300, mpc(xs[sample(nrow(xs), length(g)), ]))
  tc <- score_set(xs, GENESETS$tcell)
  cat(sprintf("%-15s n=%3d follicle coherence rho=%.3f (null mean %.3f, z=%.1f); B~chemokine | T = %.3f\n", lab,
              length(idx), mpc(xs[g, ]), mean(null, na.rm = TRUE), (mpc(xs[g, ]) - mean(null, na.rm = TRUE)) / sd(null, na.rm = TRUE),
              pc(score_set(xs, B_GENES), score_set(xs, CK_GENES), tc)))
}

# ---- c) TCGA absolute levels -----------------------------------------------
x <- cohorts$tcga$expr; st <- as.character(cohorts$tcga$pheno$sample_type)
cat("\n##### c) TCGA-PRAD, expression (", cohorts$tcga$unit, ") quantiles; KLK3 and PTPRC for scale\n")
gs <- c("KLK3", "PTPRC", "CD3E", "MS4A1", "CD79A", "CXCL13", "CCL19", "CCL21", "CR2", "FDCSP", "AICDA", "JCHAIN")
q <- t(sapply(intersect(gs, rownames(x)), function(g) c(
  tumour = quantile(x[g, st == "primary"], c(0.1, 0.5, 0.9, 0.99), na.rm = TRUE),
  normal = quantile(x[g, st == "normal"], c(0.1, 0.5, 0.9, 0.99), na.rm = TRUE),
  frac_tumour_zero = mean(x[g, st == "primary"] <= min(x[g, ], na.rm = TRUE)))))
print(round(q, 2))

# ---- d) outcome field coding (why few cohorts enter survival models) -------
cat("\n##### d) outcome availability in primary tumours\n")
for (co in names(cohorts)) {
  p <- cohorts[[co]]$pheno; p <- p[which(p$sample_type == "primary"), ]
  f <- function(s, t) sprintf("%s events=%d/%d with time=%d", s, sum(p[[s]] == 1, na.rm = TRUE), sum(!is.na(p[[s]])),
                              sum(is.finite(suppressWarnings(as.numeric(p[[t]])))))
  if (nrow(p)) cat(sprintf("%-13s %s | %s\n", co, f("disease_specific_recurrence_status", "days_to_disease_specific_recurrence"),
                           f("overall_survival_status", "days_to_overall_survival")))
}
