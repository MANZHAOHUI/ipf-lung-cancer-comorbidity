# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 60: layer 6 (computational perturbation) -- calibration first: can in-silico knockouts predict the transcriptomic effects of real knockouts?
#
# Why calibrate first: recent independent benchmarks (Ahlmann-Eltze 2025 Nat Methods; Csendes 2025 BMC Genomics; Kedzierska 2025
#   Genome Biol) show that single-cell foundation models generally do not predict perturbation effects better than simple baselines. Layer 6 conclusions use only methods that beat the baselines in this calibration.
#
# Calibration data: Papalexi 2021 Nat Genet, ECCITE-seq of THP-1 (human monocytic cell line) after IFN-γ stimulation, 25 target genes + non-targeting controls (NT),
#   metadata with per-cell sgRNA assignment and biological replicate (rep1-3). Myeloid cells with real single-cell CRISPR knockouts, closest to the macrophage setting of this study.
#
# Observed effects: for each target gene, all sgRNA-carrying cells vs NT cells, pseudo-bulk by replicate (edgeR quasi-likelihood, design ~ replicate + group);
#   DE genes = FDR < 0.05. Target genes with >= 10 DE genes are "effective knockouts" and enter the evaluation.
# Predictions (all from NT cells only, no knockout cell is used):
#   (1) scTenifoldKnk 2.0 (Osorio 2022 Patterns; the 2026-10 version adds heat-kernel manifold alignment and direction prediction): gene regulatory network from NT cells,
#       whole-transcriptome mode reads out the knockout distance of each target gene in one run;
#   (2) Geneformer V2-104M zero-shot deletion (Theodoris 2023 Nature): cosine change of the embeddings of the remaining genes after deleting the target gene;
#   (3) co-expression baseline: |Spearman ρ| of each gene with the target gene in NT cells;
#   (4) expression baseline: mean log1p(CP10k) of each gene in NT cells (highly expressed genes are more easily detected as DE);
#   (5) training-mean baseline (the "mean of training perturbations" idea of Ahlmann-Eltze 2025): mean |logFC| over the other effective target genes (leave one target out),
#       representing genes that change "whichever gene is knocked out"; one of the hardest baselines to beat in such benchmarks.
# Evaluation: for each effective target gene, within the common gene universe (detected in >= 10% of NT cells, scored by all four methods, target itself removed),
#   AUROC of the predicted score for discriminating observed DE genes; methods compared by paired Wilcoxon over target genes.
# Pre-specified criterion: a method with median AUROC > 0.6 and paired Wilcoxon P < 0.05 against the best of the three baselines "passes calibration";
#   61 uses only results of methods that pass as evidence, and reports results of the other methods as exploratory.
#
# Input: DIRS$raw/GSE153056/ (07); PYTHON_EXE and the Geneformer model (GENEFORMER_DIR, see 00_config.R)
# Output: DIRS$tables/60_observed_de.csv, 60_auroc.csv, 60_calibration.csv; DIRS$figures/figS_perturb_calibration.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), needs a CUDA GPU. About 1-3 hours (mostly Geneformer).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "60_perturb_calibration"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "edgeR", "scTenifoldKnk", "BPCells"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells) })
say_config()
say("scTenifoldKnk ", as.character(packageVersion("scTenifoldKnk")), "; edgeR ", as.character(packageVersion("edgeR")))
if (packageVersion("scTenifoldKnk") < "2.0.0") stop("scTenifoldKnk should be >= 2.0.0 (heat-kernel manifold alignment of the whole-transcriptome mode)")

MIN_CELLS_TARGET <- 30L
MIN_DE   <- 10L
MIN_PCT  <- 0.10
GF_CELLS <- 500L
GF_BATCH <- 4L

f_cnt  <- file.path(DIRS$raw, "GSE153056", "GSM4633614_ECCITE_cDNA_counts.tsv.gz")
f_meta <- file.path(DIRS$raw, "GSE153056", "GSE153056_ECCITE_metadata.tsv.gz")
py_gf  <- file.path(PROJ_ROOT, "scripts", "python", "geneformer_perturb.py")
need <- c(f_cnt, f_meta, py_gf, PYTHON_EXE, file.path(GENEFORMER_DIR, "config.json"))
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing input:\n", paste(miss, collapse = "\n"))
wd <- file.path(DIRS$interim, "perturb60")
if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)
if (!dir.exists(wd)) stop("Failed to create directory: ", wd)

# ---------- (1) Data ----------
say("=== (1) Reading ECCITE-seq ===")
t0 <- Sys.time()
raw <- fread(f_cnt, showProgress = FALSE)
genes <- raw[[1]]; raw[, 1 := NULL]
cells <- names(raw)
m <- as(as.matrix(raw), "CsparseMatrix"); rm(raw); invisible(gc())
dimnames(m) <- list(genes, cells)
meta <- fread(f_meta)
setnames(meta, 1L, "cell")
if (!all(c("gene", "replicate", "crispr") %in% names(meta))) stop("Metadata lack the gene / replicate / crispr columns")
meta <- meta[cell %in% cells]
m <- m[, meta$cell]
say(sprintf("  %d genes x %d cells; NT cells: %d; target genes: %d; %.1f min", nrow(m), ncol(m), meta[gene == "NT", .N],
            uniqueN(meta[gene != "NT", gene]), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(meta[, .N, by = gene][order(-N)])

# ---------- (2) Observed effects ----------
say(""); say("=== (2) Observed knockout effects (pseudo-bulk, edgeR) ===")
nt <- meta[gene == "NT", cell]
expr_nt <- Matrix::rowMeans(m[, nt] > 0)
univ0 <- names(expr_nt)[expr_nt >= MIN_PCT]
targets <- meta[gene != "NT", .N, by = gene][N >= MIN_CELLS_TARGET, gene]
de <- rbindlist(lapply(targets, function(tg) {
  cl <- meta[gene %in% c(tg, "NT")]
  grp <- factor(fifelse(cl$gene == "NT", "NT", "KO"), c("NT", "KO"))
  pb_id <- paste(cl$replicate, grp, sep = "_")
  pb <- sapply(split(cl$cell, pb_id), function(cc) Matrix::rowSums(m[univ0, cc, drop = FALSE]))
  info <- data.table(id = colnames(pb))[, c("rep", "grp") := tstrsplit(id, "_")]
  y <- edgeR::DGEList(pb)
  y <- edgeR::normLibSizes(y)
  design <- model.matrix(~ factor(info$rep) + factor(info$grp, c("NT", "KO")))
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = ncol(design)), n = Inf)$table
  data.table(target = tg, gene = rownames(tt), logFC = tt$logFC, p = tt$PValue, fdr = tt$FDR, n_ko_cells = sum(grp == "KO"))
}))
de_n <- de[gene != target, .(n_de = sum(fdr < 0.05), n_ko_cells = n_ko_cells[1]), by = target][order(-n_de)]
print(de_n)
eff <- de_n[n_de >= MIN_DE, target]
say(sprintf("  Effective knockouts (DE genes >= %d): %d -- %s", MIN_DE, length(eff), paste(eff, collapse = ", ")))
if (length(eff) < 5L) stop("Fewer than 5 effective knockout target genes; calibration not possible")
fwrite(de, file.path(DIRS$tables, "60_observed_de.csv"))

# ---------- (3) Predictions ----------
say(""); say("=== (3) Predictions (NT cells only) ===")
x_nt <- m[univ0, nt]
ln <- log1p(t(t(x_nt) / Matrix::colSums(m[, nt])) * 1e4)
pred <- list()
# Baselines
for (tg in eff) {
  if (!tg %in% univ0) { say("  ", tg, " detected in < ", MIN_PCT, " of NT cells; co-expression baseline set to missing"); next }
  r <- suppressWarnings(cor(as.numeric(ln[tg, ]), t(as.matrix(ln)), method = "spearman")[1, ])
  pred[[paste("coexp", tg)]] <- data.table(method = "Co-expression baseline", target = tg, gene = univ0, score = abs(r))
}
mean_expr <- Matrix::rowMeans(ln)
for (tg in eff) pred[[paste("expr", tg)]] <- data.table(method = "Expression baseline", target = tg, gene = univ0, score = mean_expr)
for (tg in eff) pred[[paste("mean", tg)]] <- de[target %in% setdiff(eff, tg) & gene != target,
                                                .(method = "Training-mean baseline", target = tg, score = mean(abs(logFC))), by = gene]

# scTenifoldKnk (whole-transcriptome mode, knocking out effective target genes only)
t0 <- Sys.time()
ko_t <- intersect(eff, univ0)
x_knk <- x_nt[!grepl("^MT-|^RP[SL][0-9]|^RPLP[0-2]$", rownames(x_nt)), ]   # mitochondrial and ribosomal protein genes removed as in the scTenifoldKnk README
knk <- suppressMessages(scTenifoldKnk::scTenifoldKnk(as(x_knk, "CsparseMatrix"), gKO = ko_t, transcriptomeWide = TRUE,
                                                      qc_minPCT = MIN_PCT, nc_nNet = 10, nc_nCells = 500, nCores = N_CORES, seed = SEED))
pd_k <- knk$perturbationDistances
for (tg in intersect(rownames(pd_k), eff))
  pred[[paste("knk", tg)]] <- data.table(method = "scTenifoldKnk", target = tg, gene = colnames(pd_k), score = pd_k[tg, ])
say(sprintf("  scTenifoldKnk: network of %d genes, %d target genes knocked out; %.1f min", ncol(pd_k), nrow(pd_k),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# Geneformer
t0 <- Sys.time()
gf_dir <- file.path(wd, "geneformer"); gf_tok <- file.path(gf_dir, "tok")
f_h5 <- file.path(gf_dir, "nt_counts.h5ad")
if (!dir.exists(gf_dir)) dir.create(gf_dir, recursive = TRUE)
if (file.exists(f_h5) && !file.remove(f_h5)) stop("Cannot delete old file: ", f_h5)
invisible(write_matrix_anndata_hdf5(as(m[, nt], "IterableMatrix"), f_h5))   # BPCells accepts only IterableMatrix; dgCMatrix converts directly
fwrite(data.table(symbol = rownames(m)), file.path(gf_dir, "genes.csv"))
fwrite(data.table(cell = nt, state = "NT", n_counts = Matrix::colSums(m[, nt])), file.path(gf_dir, "obs.csv"))
fwrite(data.table(symbol = eff), file.path(gf_dir, "targets.csv"))
# Python output goes to the log (written straight to the console it would not show progress in the log under Rscript); nproc fixed at 1, see the Windows note at the top of geneformer_perturb.py
run_py <- function(args, what) {
  out <- suppressWarnings(system2(PYTHON_EXE, args, stdout = TRUE, stderr = TRUE))
  for (l in out) say("    [py] ", l)
  rc <- attr(out, "status"); if (!is.null(rc) && rc != 0) stop(what, " returned ", rc)
}
run_py(c(shQuote(py_gf), "tokenize", shQuote(f_h5), shQuote(file.path(gf_dir, "genes.csv")), shQuote(file.path(gf_dir, "obs.csv")),
         shQuote(gf_tok), 1), "geneformer tokenize")
f_gf <- file.path(gf_dir, "gene_shifts.csv")
run_py(c(shQuote(py_gf), "genes", shQuote(GENEFORMER_DIR), shQuote(gf_tok), shQuote(file.path(gf_dir, "targets.csv")), shQuote(f_gf),
         GF_CELLS, GF_BATCH, 1), "geneformer genes")
gf <- fread(f_gf)
pred$gf <- gf[gene %in% univ0, .(method = "Geneformer", target, gene, score = shift)]
say(sprintf("  Geneformer: %d target genes with results; %.1f min", uniqueN(gf$target), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
pred <- rbindlist(pred, use.names = TRUE)

# ---------- (4) Evaluation ----------
say(""); say("=== (4) AUROC ===")
auroc <- function(score, lab) {           # Mann-Whitney form
  r <- rank(score); n1 <- sum(lab); n0 <- sum(!lab)
  (sum(r[lab]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
au <- rbindlist(lapply(eff, function(tg) {
  p <- pred[target == tg]
  common <- Reduce(intersect, split(p$gene, p$method))
  common <- setdiff(common, tg)
  if (uniqueN(p$method) < 5L || length(common) < 100L) return(NULL)
  lab <- de[target == tg][match(common, gene), !is.na(fdr) & fdr < 0.05]
  if (sum(lab) < MIN_DE) return(NULL)
  p[gene %in% common, .(auroc = auroc(score[match(common, gene)], lab), n_genes = length(common), n_de = sum(lab)), by = method][, target := tg]
}))
fwrite(au, file.path(DIRS$tables, "60_auroc.csv"))
aw <- dcast(au, target ~ method, value.var = "auroc")
print(aw, digits = 3)
base <- c("Co-expression baseline", "Expression baseline", "Training-mean baseline")
best_base <- base[which.max(sapply(base, function(b) median(aw[[b]])))]
cal <- rbindlist(lapply(setdiff(unique(au$method), base), function(mt) {
  d <- aw[!is.na(get(mt)) & !is.na(get(best_base))]
  w <- if (nrow(d) >= 5) wilcox.test(d[[mt]], d[[best_base]], paired = TRUE, exact = FALSE) else NULL
  data.table(method = mt, n_targets = nrow(d), median_auroc = median(d[[mt]]), best_baseline = best_base,
             median_auroc_baseline = median(d[[best_base]]), p_vs_baseline = if (is.null(w)) NA_real_ else w$p.value)
}))
cal[, passed := median_auroc > 0.6 & median_auroc > median_auroc_baseline & !is.na(p_vs_baseline) & p_vs_baseline < 0.05]
cal <- rbind(cal, data.table(method = base, n_targets = sapply(base, function(b) sum(!is.na(aw[[b]]))),
                             median_auroc = sapply(base, function(b) median(aw[[b]], na.rm = TRUE)), best_baseline = NA_character_,
                             median_auroc_baseline = NA_real_, p_vs_baseline = NA_real_, passed = NA), fill = TRUE)
fwrite(cal, file.path(DIRS$tables, "60_calibration.csv"))
say("  Calibration (pre-specified: median AUROC > 0.6 and better than the best baseline ", best_base, ", paired Wilcoxon P < 0.05):")
print(cal, digits = 3)

# ---------- (5) Figure ----------
pd <- copy(au)
pd[, method := factor(method, c("scTenifoldKnk", "Geneformer", "Co-expression baseline", "Expression baseline", "Training-mean baseline"))]
p <- ggplot(pd, aes(method, auroc)) + geom_hline(yintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_line(aes(group = target), colour = "grey80", linewidth = 0.3) + geom_boxplot(width = 0.4, outlier.shape = NA, fill = NA) +
  geom_point(size = 1.2, colour = PAL[1]) +
  labs(x = NULL, y = "AUROC for observed DE genes", title = "Calibration on real CRISPR knockouts (THP-1 ECCITE-seq)",
       subtitle = sprintf("%d effective knockouts; predictions use non-targeting cells only", uniqueN(pd$target))) +
  theme_paper()
save_fig(p + theme(axis.text.x = element_text(angle = 20, hjust = 1)), "figS_perturb_calibration", width = 8, height = 4.8)
log_stop()
