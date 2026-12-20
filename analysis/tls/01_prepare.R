# Build one harmonised object per cohort: gene x sample expression + phenotype.
# Input : curatedPCaData Rds files and the Grist et al. GEO series matrix.
# Output: $PROSTATE_CURATE_DATA/analysis/tls/cohorts.rds
#
# Run: Rscript --vanilla analysis/tls/01_prepare.R

args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "00_common.R"))
suppressMessages(library(S4Vectors))
suppressMessages(library(data.table))

rds <- file.path(DATA, "curatedPCaData", "rds")
cohorts <- list()

# ---- curatedPCaData ---------------------------------------------------------
gex_files <- list.files(rds, pattern = "_gex\\.")
for (f in gex_files) {
  co  <- sub("_.*", "", f)
  typ <- sub("^[^_]+_(gex\\.[^_]+)_.*", "\\1", f)
  x   <- readRDS(file.path(rds, f))
  cl  <- as.data.frame(readRDS(file.path(rds, sprintf("%s_colData_20230215.Rds", co))))
  sm  <- as.data.frame(readRDS(file.path(rds, sprintf("%s_sampleMap_20230215.Rds", co))))
  sm  <- sm[sm$assay == typ, ]
  # sampleMap: primary = colData row (sample_name), colname = assay column
  idx <- match(colnames(x), sm$colname)
  ph  <- cl[match(sm$primary[idx], rownames(cl)), ]
  if (all(is.na(ph$sample_type))) ph <- cl[match(colnames(x), cl$sample_name), ]
  rownames(ph) <- colnames(x)
  x <- as.matrix(x)
  x <- x[!is.na(rownames(x)) & rownames(x) != "", , drop = FALSE]
  cohorts[[co]] <- list(expr = x, pheno = ph, unit = typ)
  cat(sprintf("%-13s %-13s %6d genes %4d samples | matched pheno %4d | %s\n", co, typ,
              nrow(x), ncol(x), sum(!is.na(ph$sample_type)),
              paste(names(table(ph$sample_type)), table(ph$sample_type), collapse = " ")))
}

# ---- Grist et al. 2025 (STAMPEDE, GSE224644) --------------------------------
gf <- file.path(DATA, "grist_2025_cell", "geo", "GSE224644_series_matrix.txt.gz")
hdr <- readLines(gzfile(gf), n = 200)
ch  <- hdr[grep("^!Sample_characteristics_ch1", hdr)]
gsm <- gsub('"', "", strsplit(hdr[grep("^!Sample_geo_accession", hdr)], "\t")[[1]][-1])
getch <- function(key) {
  line <- ch[grep(key, ch, fixed = TRUE)][1]
  v <- gsub('"', "", strsplit(line, "\t")[[1]][-1])
  suppressWarnings(as.numeric(sub("^[^:]*: ", "", v)))
}
gp <- data.frame(sample_name = gsm, sample_type = "primary",
                 gleason_grade = getch("gleason score"),
                 age_at_initial_diagnosis = getch("age at randomization"),
                 psa = getch("psa at randomization"),
                 tissue_source = "biopsy", row.names = gsm)
skip <- grep("^!series_matrix_table_begin", readLines(gzfile(gf), n = 200))
gx <- fread(cmd = paste("gzcat", shQuote(gf)), skip = skip, header = TRUE, fill = TRUE)
gx <- gx[!grepl("^!", gx[[1]]), ]
ids <- as.character(gx[[1]])
gm <- as.matrix(gx[, -1]); rownames(gm) <- ids; storage.mode(gm) <- "numeric"

pl <- fread(file.path(DATA, "grist_2025_cell", "geo", "GPL5175_platform_table.txt"),
            skip = "ID\tGB_LIST", sep = "\t", header = TRUE, fill = TRUE, quote = "")
sym <- sub("^[^/]* // ([^/ ]+) //.*", "\\1", pl$gene_assignment)
sym[pl$gene_assignment %in% c("---", "") | !grepl(" // ", pl$gene_assignment)] <- NA
names(sym) <- as.character(pl$ID)
gsym <- sym[rownames(gm)]
keep <- !is.na(gsym)
gm <- gm[keep, ]; gsym <- gsym[keep]
# one transcript cluster per gene: keep the most variable
v <- matrixStats::rowVars(gm)
o <- order(gsym, -v)
gm <- gm[o, ]; gsym <- gsym[o]
first <- !duplicated(gsym)
gm <- gm[first, ]; rownames(gm) <- gsym[first]
cohorts[["grist"]] <- list(expr = gm, pheno = gp[colnames(gm), ], unit = "gex.scan")
cat(sprintf("%-13s %-13s %6d genes %4d samples\n", "grist", "gex.scan", nrow(gm), ncol(gm)))

# ---- signature gene coverage ------------------------------------------------
cov <- sapply(cohorts, function(c) sapply(GENESETS, function(g) sum(g %in% rownames(c$expr))))
cat("\nSignature genes present (set size in first column):\n")
print(cbind(size = lengths(GENESETS), cov))

saveRDS(cohorts, file.path(OUT, "cohorts.rds"))
cat("\nwrote", file.path(OUT, "cohorts.rds"), "\n")
