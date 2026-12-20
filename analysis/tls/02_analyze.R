# TLS-like expression programmes in prostate cancer: main analysis.
# Input : cohorts.rds from 01_prepare.R
# Output: tables (TSV) + results.rds in $PROSTATE_CURATE_DATA/analysis/tls/
#
# Run: Rscript --vanilla analysis/tls/02_analyze.R

args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "00_common.R"))
suppressMessages(library(survival))
set.seed(1)

cohorts <- readRDS(file.path(OUT, "cohorts.rds"))
cohorts <- cohorts[setdiff(names(cohorts), c("barwick", "true"))]  # too few genes
wr <- function(d, name) write.table(d, file.path(OUT, name), sep = "\t", quote = FALSE, row.names = FALSE)

B_GENES   <- c("MS4A1", "CD19", "CD79A", "CD79B", "CD22", "BANK1", "CR2", "FCER2")
CK_GENES  <- c("CXCL13", "CCL19", "CCL21", "LTB", "CCR7", "CXCR5", "SELL")
GC_ONLY   <- c("AICDA", "RGS13", "GCSAM", "MEF2B", "SERPINA9", "ELL3")

mean_pair_cor <- function(m) {
  if (nrow(m) < 3) return(NA_real_)
  cc <- suppressWarnings(cor(t(m), method = "spearman", use = "pairwise"))
  mean(cc[upper.tri(cc)], na.rm = TRUE)
}
pcor <- function(x, y, Z) {  # partial Spearman correlation
  ok <- complete.cases(x, y, Z)
  if (sum(ok) < 20) return(c(r = NA, n = sum(ok)))
  rx <- resid(lm(rank(x[ok]) ~ apply(as.matrix(Z[ok, , drop = FALSE]), 2, rank)))
  ry <- resid(lm(rank(y[ok]) ~ apply(as.matrix(Z[ok, , drop = FALSE]), 2, rank)))
  c(r = cor(rx, ry), n = sum(ok))
}
em2 <- function(x, iters = 500) {  # 2-component Gaussian mixture, unequal variance
  x <- x[is.finite(x)]; n <- length(x)
  ll1 <- sum(dnorm(x, mean(x), sd(x), log = TRUE)); bic1 <- -2 * ll1 + 2 * log(n)
  q <- quantile(x, 0.85)
  p <- 0.15; m1 <- mean(x[x <= q]); m2 <- mean(x[x > q]); s1 <- sd(x[x <= q]); s2 <- sd(x[x > q])
  for (i in seq_len(iters)) {
    d1 <- (1 - p) * dnorm(x, m1, s1); d2 <- p * dnorm(x, m2, s2)
    r <- d2 / (d1 + d2); r[!is.finite(r)] <- 0
    p <- mean(r); m1 <- sum((1 - r) * x) / sum(1 - r); m2 <- sum(r * x) / sum(r)
    s1 <- sqrt(sum((1 - r) * (x - m1)^2) / sum(1 - r)); s2 <- max(sqrt(sum(r * (x - m2)^2) / sum(r)), 0.05 * sd(x))
  }
  ll2 <- sum(log((1 - p) * dnorm(x, m1, s1) + p * dnorm(x, m2, s2)))
  c(bic1 = bic1, bic2 = -2 * ll2 + 5 * log(n), p_high = p, sep = (m2 - m1) / sd(x))
}
skew <- function(x) { x <- x[is.finite(x)]; mean((x - mean(x))^3) / sd(x)^3 }
num_gleason <- function(g) {
  if (is.numeric(g)) return(g)
  g <- as.character(g)
  out <- suppressWarnings(as.numeric(g))
  pm <- grepl("^[0-9]\\+[0-9]$", g)
  out[pm] <- as.numeric(substr(g[pm], 1, 1)) + as.numeric(substr(g[pm], 3, 3))
  out
}
dl_meta <- function(est, se) {  # DerSimonian-Laird random effects
  ok <- is.finite(est) & is.finite(se) & se > 0; est <- est[ok]; se <- se[ok]; k <- length(est)
  w <- 1 / se^2; fe <- sum(w * est) / sum(w); Q <- sum(w * (est - fe)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  w2 <- 1 / (se^2 + tau2); re <- sum(w2 * est) / sum(w2); sre <- sqrt(1 / sum(w2))
  c(k = k, est = re, lo = re - 1.96 * sre, hi = re + 1.96 * sre, p = 2 * pnorm(-abs(re / sre)),
    I2 = if (k > 1 && Q > 0) max(0, (Q - (k - 1)) / Q) else 0)
}

res <- list()
scores_all <- list()

for (co in names(cohorts)) {
  x <- cohorts[[co]]$expr; ph <- cohorts[[co]]$pheno
  st <- as.character(ph$sample_type)
  prim <- which(st == "primary")
  # scores centred on primary tumours where they exist, else on all samples
  ref <- if (length(prim) >= 20) prim else seq_len(ncol(x))
  sc <- as.data.frame(sapply(GENESETS, function(g) score_set(x, g, ref)))
  sc$bcell <- score_set(x, B_GENES, ref); sc$lchemo <- score_set(x, CK_GENES, ref)
  sc$gconly <- score_set(x, GC_ONLY, ref)
  sc$cohort <- co; sc$sample <- colnames(x); sc$sample_type <- st
  sc$met_site <- if ("metastatic_site" %in% names(ph)) as.character(ph$metastatic_site) else NA
  sc$gleason <- num_gleason(ph$gleason_grade)
  for (g in c("CXCL13", "MS4A1", "CCL19", "CCL21", "CR2"))
    sc[[g]] <- if (g %in% rownames(x)) x[g, ] else NA
  scores_all[[co]] <- sc

  tum <- if (length(prim) >= 20) prim else which(st == "metastatic")
  tumlab <- if (length(prim) >= 20) "primary" else "metastatic"
  xt <- x[, tum, drop = FALSE]
  xt <- xt[rowSums(is.finite(xt)) >= 0.8 * ncol(xt), , drop = FALSE]

  # 1. coherence of each signature vs random gene sets of the same size
  for (gs in c("follicle", "germinal", "chemokine12", "tfh8", "cabrita9", "meylan29", "tcell", "plasma")) {
    g <- intersect(GENESETS[[gs]], rownames(xt))
    if (length(g) < 4) next
    obs <- mean_pair_cor(xt[g, ])
    null <- replicate(300, mean_pair_cor(xt[sample(nrow(xt), length(g)), ]))
    res$coherence[[paste(co, gs)]] <- data.frame(cohort = co, tissue = tumlab, n = length(tum), set = gs,
      genes = length(g), mean_rho = obs, null_mean = mean(null), null_q99 = quantile(null, 0.99),
      z = (obs - mean(null)) / sd(null))
  }

  # 2. is B-cell <-> lymphoid-chemokine coupling more than shared T-cell inflammation?
  s <- sc[tum, ]
  raw <- suppressWarnings(cor(s$bcell, s$lchemo, method = "spearman", use = "pair"))
  p1 <- pcor(s$bcell, s$lchemo, s[, "tcell", drop = FALSE])
  p2 <- pcor(s$bcell, s$lchemo, s[, c("tcell", "plasma", "ifn")])
  gc <- suppressWarnings(cor(s$gconly, s$follicle, method = "spearman", use = "pair"))
  fdc <- if (all(c("CR2", "CXCL13") %in% rownames(x)))
    suppressWarnings(cor(x["CR2", tum], x["CXCL13", tum], method = "spearman", use = "pair")) else NA
  res$specific[[co]] <- data.frame(cohort = co, tissue = tumlab, n = length(tum), rho_B_chemo = raw,
    partial_given_T = p1["r"], partial_given_T_plasma_IFN = p2["r"],
    rho_GConly_follicle = gc, rho_CR2_CXCL13 = fdc)

  # 3. distribution shape and co-occurrence in tumours
  f <- s$follicle; e <- em2(f)
  tq <- function(g) if (all(is.na(s[[g]]))) rep(NA, nrow(s)) else s[[g]] >= quantile(s[[g]], 0.75, na.rm = TRUE)
  trip <- tq("CXCL13") & tq("MS4A1") & tq("CCL19")
  res$shape[[co]] <- data.frame(cohort = co, tissue = tumlab, n = length(tum), skewness = skew(f),
    bic_gain_2comp = e["bic1"] - e["bic2"], frac_high_component = e["p_high"], separation_sd = e["sep"],
    frac_triple_top_quartile = mean(trip, na.rm = TRUE), fold_vs_independent = mean(trip, na.rm = TRUE) / 0.25^3)

  # 4. tumour vs benign, referenced to benign tissue
  ben <- which(st %in% c("normal", "BPH", "atrophic"))
  if (length(prim) >= 20 && length(ben) >= 14) {
    for (gs in c("follicle", "chemokine12", "tfh8", "tcell", "plasma")) {
      v <- score_set(x, GENESETS[[gs]], ben)
      a <- v[prim]; b <- v[ben]
      sp <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / (length(a) + length(b) - 2))
      d <- (mean(a) - mean(b)) / sp
      res$tumnorm[[paste(co, gs)]] <- data.frame(cohort = co, set = gs, n_tumor = length(a), n_benign = length(b),
        smd = d, se = sqrt(1 / length(a) + 1 / length(b) + d^2 / (2 * (length(a) + length(b)))),
        p_wilcox = wilcox.test(a, b)$p.value,
        frac_tumor_above_benign_p95 = mean(a > quantile(b, 0.95)),
        frac_tumor_above_benign_max = mean(a > max(b)))
    }
  }

  # 5. metastases
  met <- which(st == "metastatic")
  if (length(met) >= 15) {
    site <- sc$met_site[met]; site[is.na(site)] <- "unknown"
    v <- score_set(x, GENESETS$follicle, if (length(prim) >= 20) prim else met)
    for (sname in names(which(table(site) >= 5)))
      res$metsite[[paste(co, sname)]] <- data.frame(cohort = co, site = sname, n = sum(site == sname),
        follicle_median = median(v[met][site == sname]),
        tcell_median = median(sc$tcell[met][site == sname]),
        reference = if (length(prim) >= 20) "primary tumours (z=0)" else "all metastases (z=0)")
  }

  # 6. clinical associations in primary tumours
  if (length(prim) >= 20) {
    p <- ph[prim, ]; fz <- scale(sc$follicle[prim])[, 1]
    gl <- num_gleason(p$gleason_grade)
    if (sum(is.finite(gl)) >= 30 && length(unique(na.omit(gl))) >= 3) {
      ct <- suppressWarnings(cor.test(fz, gl, method = "spearman"))
      n <- sum(is.finite(gl) & is.finite(fz))
      res$gleason[[co]] <- data.frame(cohort = co, n = n, rho = unname(ct$estimate), p = ct$p.value,
        z = atanh(unname(ct$estimate)), se = 1 / sqrt(n - 3),
        frac_follicle_top_decile_G6_7 = mean(fz[which(gl <= 7)] > quantile(fz, 0.9, na.rm = TRUE)),
        frac_follicle_top_decile_G8_10 = mean(fz[which(gl >= 8)] > quantile(fz, 0.9, na.rm = TRUE)))
    }
    for (v in c("psa", "age_at_initial_diagnosis", "tumor_purity_pathology", "tumor_purity_absolute", "tumor_purity_demixt")) {
      y <- suppressWarnings(as.numeric(p[[v]]))
      if (!is.null(y) && sum(is.finite(y)) >= 50) {
        ct <- suppressWarnings(cor.test(fz, y, method = "spearman"))
        res$other[[paste(co, v)]] <- data.frame(cohort = co, variable = v, n = sum(is.finite(y)),
                                                rho = unname(ct$estimate), p = ct$p.value)
      }
    }
    for (ep in list(c("BCR", "days_to_disease_specific_recurrence", "disease_specific_recurrence_status"),
                    c("OS", "days_to_overall_survival", "overall_survival_status"))) {
      tm <- suppressWarnings(as.numeric(p[[ep[2]]])); ev <- suppressWarnings(as.numeric(p[[ep[3]]]))
      ok <- is.finite(tm) & tm > 0 & is.finite(ev) & is.finite(fz)
      if (sum(ok) >= 50 && sum(ev[ok] == 1) >= 15) {
        d <- data.frame(tm = tm[ok], ev = ev[ok], fz = fz[ok], gl = gl[ok])
        m1 <- summary(coxph(Surv(tm, ev) ~ fz, d))$coef
        adj <- sum(is.finite(d$gl)) >= 0.8 * nrow(d) && length(unique(na.omit(d$gl))) >= 3
        m2 <- if (adj) summary(coxph(Surv(tm, ev) ~ fz + gl, d))$coef else NULL
        res$surv[[paste(co, ep[1])]] <- data.frame(cohort = co, endpoint = ep[1], n = nrow(d), events = sum(d$ev == 1),
          loghr = m1["fz", "coef"], se = m1["fz", "se(coef)"], p = m1["fz", "Pr(>|z|)"],
          loghr_adj_gleason = if (adj) m2["fz", "coef"] else NA, se_adj = if (adj) m2["fz", "se(coef)"] else NA,
          p_adj = if (adj) m2["fz", "Pr(>|z|)"] else NA)
      }
    }
  }
}

tabs <- lapply(res, function(l) do.call(rbind, l))
for (n in names(tabs)) { rownames(tabs[[n]]) <- NULL; wr(tabs[[n]], paste0("table_", n, ".tsv")) }
scores <- do.call(rbind, lapply(scores_all, function(d) d[, c("cohort", "sample", "sample_type", "met_site", "gleason",
  names(GENESETS), "bcell", "lchemo", "gconly", "CXCL13", "MS4A1", "CCL19", "CCL21", "CR2")]))
wr(scores, "scores_per_sample.tsv")

# ---- meta-analyses ----------------------------------------------------------
meta <- list()
for (gs in unique(tabs$tumnorm$set)) {
  t <- tabs$tumnorm[tabs$tumnorm$set == gs, ]
  meta[[paste("tumour_vs_benign_SMD", gs)]] <- dl_meta(t$smd, t$se)
}
m <- dl_meta(tabs$gleason$z, tabs$gleason$se); m[c("est", "lo", "hi")] <- tanh(m[c("est", "lo", "hi")])
meta[["gleason_rho follicle"]] <- m
for (ep in unique(tabs$surv$endpoint)) {
  t <- tabs$surv[tabs$surv$endpoint == ep, ]
  meta[[paste("logHR_perSD", ep)]] <- dl_meta(t$loghr, t$se)
  meta[[paste("logHR_perSD_adjGleason", ep)]] <- dl_meta(t$loghr_adj_gleason, t$se_adj)
}
meta <- data.frame(analysis = names(meta), do.call(rbind, meta), row.names = NULL)
wr(meta, "table_meta.tsv")
saveRDS(list(tabs = tabs, meta = meta, scores = scores), file.path(OUT, "results.rds"))

options(width = 220, digits = 3)
pr <- function(title, d) { cat("\n#####", title, "\n"); print(d, row.names = FALSE) }
co <- tabs$coherence
pr("1. Coherence (mean pairwise Spearman; z vs 300 random sets)",
   reshape(co[, c("cohort", "n", "set", "mean_rho")], idvar = c("cohort", "n"), timevar = "set", direction = "wide"))
pr("   coherence z-scores", reshape(co[, c("cohort", "set", "z")], idvar = "cohort", timevar = "set", direction = "wide"))
cat("   null mean rho range:", range(co$null_mean), " null 99th pct range:", range(co$null_q99), "\n")
pr("2. Specificity beyond T-cell inflammation", tabs$specific)
pr("3. Distribution shape / co-occurrence (follicle score in tumours)", tabs$shape)
pr("4. Tumour vs benign", tabs$tumnorm)
pr("5. Metastatic sites", tabs$metsite)
pr("6a. Gleason", tabs$gleason)
pr("6b. Other covariates", tabs$other)
pr("6c. Survival (per SD of follicle score)", tabs$surv)
pr("Meta-analyses (random effects)", meta)
