# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 47d: spatially restricted ligand-receptor analysis, fibrotic lung (Xenium, GSE250346)
#
# Question: SPP1+ macrophages lie next to KRT5-/KRT17+ aberrant epithelial cells (45). Do receiving cells adjacent to SPP1+ macrophages express more SPP1 receptors
#   than cells of the same type adjacent only to other macrophages? The latter group removes the effect of proximity to macrophages as such.
#
# Design (fixed on 2026-12-14 before any outcome was examined, based on the data check of 47a):
#   Groups: within each ILD sample, the 10 nearest neighbours by cell centroid (as in 45 and 47a). An SPP1+ macrophage among the neighbours of a receiving cell -> near_SPP1;
#     no SPP1+ macrophage but another macrophage (interstitial, alveolar, interferon-activated, monocyte/MDM) -> near_other. Cells with neither are not used.
#   Measure: counts summed per "sample x receiving cell type x group" (pseudobulk); gene counts divided by the total counts of all genes of the group;
#     effect = log2(share in near_SPP1 / share in near_other), 0.5 added to counts. Only samples with at least 20 cells in both groups take part.
#   Unit of analysis: donor. Samples of the same donor are averaged; one-sample t test across donors (mean = 0), with the signed-rank test and the number of donors with a positive effect.
#     Combinations with fewer than 5 donors are not tested.
#   Primary end point (the only one): ITGB6 in KRT5-/KRT17+ cells. Reason (47a): ITGB6 is detected in the largest fraction of these cells (68.5%) and is hardly expressed in macrophages
#     (about 1%), so transcripts of neighbouring macrophages assigned to the receiving cell (segmentation spillover) cannot raise it; ITGB6 and ITGAV form αvβ6,
#     a receptor of osteopontin (SPP1).
#   Secondary end points: the other receptors (ITGAV, CD44, ITGB1) and the other receiving cell types; response gene sets (aberrant basaloid programme for epithelial receivers,
#     extracellular matrix for fibroblast receivers; gene sets listed in 47a). BH correction across the secondary end points.
#   Spillover indicators (not end points): pan-macrophage genes CD68, MS4A7, C1QC, MRC1, CD14 and PTPRC -- similar values in the two groups mean similar
#     spillover of macrophage transcripts; SPP1 itself -- expected to be higher in near_SPP1 (positive control of spillover). CD44 is detected in about 90% of every macrophage type,
#     so its result must be read against these indicators.
#   Calibration over all genes: for the primary receiving cell type the same effect is computed for every gene of the panel, giving the rank of the end point genes among all genes.
#   Sensitivity analyses: (a) IPF donors only; (b) excluding VUILD48, the donor overlapping with the single-cell discovery cohorts; (c) "share" replaced by "fraction of cells with the gene detected"
#     (difference in empirical logit); (d) both groups restricted to receiving cells with exactly one macrophage among their 10 nearest neighbours, equalising the number of macrophage neighbours;
#     (e) direct standardisation over the tissue niches given by the authors (TNiche; CNiche if absent), equalising the regional composition of the two groups.
#   Only the SPP1 axis can be tested in these data: the panel has no GPNMB or ITGB5 (47a).
#
# Input: Seurat object under DIRS$raw/GSE250346/ (07); DIRS$tables/45_samples.csv (45, donor and clinical diagnosis of each sample)
# Output: DIRS$tables/47d_xenium_units.csv      sample x receiving cell type x group: cells, total counts, counts and detecting cells of end point and indicator genes
#       DIRS$tables/47d_xenium_patient.csv    effect by analysis x receiving cell type x gene x donor
#       DIRS$tables/47d_xenium_tests.csv      test results of each analysis
#       DIRS$tables/47d_xenium_allgenes.csv   effects of all panel genes in the primary receiving cell type (for calibration)
# Environment: Windows + RStudio (project RStudio project). Reading the Xenium object needs about 10-15 GB of memory and about 18 minutes (measured in 47a); the rest a few minutes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "47d_spatial_lr_xenium"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "SeuratObject", "RANN"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
say_config()

SPP1_X      <- "SPP1+ Macrophages"
OTHER_MAC_X <- c("Interstitial Macrophages", "Alveolar Macrophages", "Macrophages - IFN-activated", "Monocytes/MDMs")
REC_EPI     <- c("KRT5-/KRT17+", "AT2", "Transitional AT2", "AT1", "Basal")
REC_FB      <- c("Activated Fibrotic FBs", "Alveolar FBs", "Inflammatory FBs")
REC_PRIMARY <- "KRT5-/KRT17+"
G_PRIMARY   <- "ITGB6"
G_REC       <- c("ITGB6", "ITGAV", "CD44", "ITGB1")
SET_EPI     <- c("MMP7", "SOX4", "SOX9", "SNAI1", "SNAI2", "TGFB1", "TGFB2", "KRT17", "CDKN2A", "VIM")     # epithelial response genes of 47a
SET_ECM     <- c("COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "CTHRC1")                                    # extracellular matrix genes of 47a (those on the panel)
G_SPILL     <- c("CD68", "MS4A7", "C1QC", "MRC1", "CD14", "PTPRC", "SPP1")
K_NB <- 10L; MIN_CELLS <- 20L; MIN_PAT <- 5L; MIN_STRATUM <- 5L
OVERLAP_DONORS <- "VUILD48"
elogit <- function(x, n) log((x + 0.5) / (n - x + 0.5))

# ---------- (1) Reading ----------
say("=== (1) Reading the Xenium object ===")
f_rds <- file.path(DIRS$raw, "GSE250346", "GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds")
f_smp <- file.path(DIRS$tables, "45_samples.csv")
if (!file.exists(f_rds)) stop("Missing ", f_rds, "; run 07_download_extra.R first")
if (!file.exists(f_smp)) stop("Missing ", f_smp, "; run 45_spatial_xenium.R first")
t0 <- Sys.time()
obj <- readRDS(f_rds)
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
cnt <- SeuratObject::LayerData(obj, assay = SeuratObject::DefaultAssay(obj), layer = "counts")
rm(obj); invisible(gc())
need <- c("sample", "patient", "final_CT", "x_centroid", "y_centroid")
if (length(setdiff(need, names(md)))) stop("Metadata lacks columns: ", paste(setdiff(need, names(md)), collapse = ", "))
if (!identical(md$cell, colnames(cnt))) stop("Cell order of the metadata differs from the columns of the count matrix")
if (!inherits(cnt, "dgCMatrix")) cnt <- as(cnt, "CsparseMatrix")
md[, `:=`(sample = as.character(sample), patient = as.character(patient), final_CT = as.character(final_CT), j = .I,
          tot = Matrix::colSums(cnt))]
say(sprintf("  %s cells, %d genes, %d samples; %.1f min", format(ncol(cnt), big.mark = ","), nrow(cnt), uniqueN(md$sample),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
smp <- fread(f_smp)
if (length(setdiff(unique(md$sample), smp$sample))) stop("Samples missing from 45_samples.csv: ", paste(setdiff(unique(md$sample), smp$sample), collapse = ", "))
md[smp, `:=`(dx = i.dx, control = i.control), on = "sample"]
miss <- setdiff(c(SPP1_X, OTHER_MAC_X, REC_EPI, REC_FB), unique(md$final_CT))
if (length(miss)) stop("These cell types are not in final_CT: ", paste(miss, collapse = "; "))
g_need <- unique(c(G_REC, SET_EPI, SET_ECM, G_SPILL))
if (length(setdiff(g_need, rownames(cnt)))) stop("These genes are not on the panel: ", paste(setdiff(g_need, rownames(cnt)), collapse = ", "))
niche_col <- intersect(c("TNiche", "CNiche"), names(md))[1]
if (is.na(niche_col)) { say("  No TNiche / CNiche column in the metadata; sensitivity analysis (e) cannot be done"); md[, niche := NA_character_]
} else { md[, niche := as.character(get(niche_col))]; say("  Niche column: ", niche_col, "; ", uniqueN(md$niche), " values") }

# ---------- (2) Grouping ----------
say(""); say("=== (2) Neighbours and groups (ILD samples) ===")
md[, `:=`(grp = NA_character_, n_mac = NA_integer_)]
for (s in unique(md[control == FALSE, sample])) {
  jj <- md[sample == s & is.finite(x_centroid) & is.finite(y_centroid), j]
  if (length(jj) <= K_NB) next
  idx <- RANN::nn2(as.matrix(md[jj, .(x_centroid, y_centroid)]), k = K_NB + 1L)$nn.idx[, -1, drop = FALSE]
  ctj <- md$final_CT[jj]
  ns <- rowSums(matrix(ctj[idx] == SPP1_X, nrow = nrow(idx)))
  no <- rowSums(matrix(ctj[idx] %in% OTHER_MAC_X, nrow = nrow(idx)))
  set(md, i = jj, j = "grp", value = fifelse(ns > 0, "near_SPP1", fifelse(no > 0, "near_other", "no_mac")))
  set(md, i = jj, j = "n_mac", value = as.integer(ns + no))
}
R <- md[control == FALSE & final_CT %in% c(REC_EPI, REC_FB) & grp %in% c("near_SPP1", "near_other"),
        .(j, sample, patient, dx, ct = final_CT, grp, n_mac, niche, tot)]
say(sprintf("  %s receiving cells taking part (%d samples, %d donors)", format(nrow(R), big.mark = ","), uniqueN(R$sample), uniqueN(R$patient)))
print(dcast(R[, .N, by = .(ct, grp)], ct ~ grp, value.var = "N"))

# ---------- (3) Computation of effects ----------
# sums(): rows = genes (plus the totals of the two gene sets), columns = units; with detect = TRUE it counts cells with the gene detected
sums <- function(D, unit, detect = FALSE) {
  f <- factor(unit)
  X <- cnt[, D$j, drop = FALSE]
  if (detect) X@x[] <- 1
  S <- as.matrix(X %*% sparseMatrix(i = seq_len(nrow(D)), j = as.integer(f), x = 1, dims = c(nrow(D), nlevels(f))))
  colnames(S) <- levels(f)
  if (!detect) S <- rbind(S, SET_EPI = colSums(S[SET_EPI, , drop = FALSE]), SET_ECM = colSums(S[SET_ECM, , drop = FALSE]))
  S
}
# effects(): effects with one row per "sample x receiving cell type" and one column per gene (only where both groups have >= MIN_CELLS)
effects <- function(D, metric = c("rate", "detect")) {
  metric <- match.arg(metric)
  D <- copy(D)[, unit := paste(sample, ct, grp, sep = "\t")]
  S <- sums(D, D$unit, detect = metric == "detect")
  u <- D[, .(n = .N, tot = sum(tot)), by = .(sample, patient, dx, ct, grp, unit)]
  w <- merge(u[grp == "near_SPP1"], u[grp == "near_other"], by = c("sample", "patient", "dx", "ct"), suffixes = c("1", "0"))
  w <- w[n1 >= MIN_CELLS & n0 >= MIN_CELLS]
  if (!nrow(w)) return(NULL)
  E <- if (metric == "rate") log2(t((t(S[, w$unit1, drop = FALSE]) + 0.5) / (w$tot1 + 1))) - log2(t((t(S[, w$unit0, drop = FALSE]) + 0.5) / (w$tot0 + 1)))
       else (t(elogit(t(S[, w$unit1, drop = FALSE]), w$n1)) - t(elogit(t(S[, w$unit0, drop = FALSE]), w$n0))) / log(2)
  cbind(w[, .(sample, patient, dx, ct, n1, n0)], as.data.table(t(E)))
}
# Direct standardisation: within sample x receiving cell type, only niches with cells in both groups and near_other >= MIN_STRATUM, weighted by the cell composition of the near_SPP1 group
effects_std <- function(D) {
  D <- copy(D)[!is.na(niche)][, unit := paste(sample, ct, niche, grp, sep = "\t")]
  S <- sums(D, D$unit)
  u <- D[, .(n = .N, tot = sum(tot)), by = .(sample, patient, dx, ct, niche, grp, unit)]
  w <- merge(u[grp == "near_SPP1"], u[grp == "near_other"], by = c("sample", "patient", "dx", "ct", "niche"), suffixes = c("1", "0"))
  w <- w[n0 >= MIN_STRATUM]
  w[, `:=`(N1 = sum(n1), N0 = sum(n0)), by = .(sample, ct)]
  w <- w[N1 >= MIN_CELLS & N0 >= MIN_CELLS]
  if (!nrow(w)) return(NULL)
  w[, `:=`(wt = n1 / N1, sc = paste(sample, ct, sep = "\t"))]
  k <- w[, .(n1 = N1[1], n0 = N0[1], eps = 0.5 / min(sum(tot1), sum(tot0))), by = .(sc, sample, patient, dx, ct)]     # order = first appearance of each "sample x type"
  G <- sparseMatrix(i = seq_len(nrow(w)), j = match(w$sc, k$sc), x = w$wt, dims = c(nrow(w), nrow(k)))                # niche -> sample x type, weights sum to 1
  r1 <- as.matrix(t(t(S[, w$unit1, drop = FALSE]) / w$tot1) %*% G)
  r0 <- as.matrix(t(t(S[, w$unit0, drop = FALSE]) / w$tot0) %*% G)
  E <- log2(t((t(r1) + k$eps) / (t(r0) + k$eps)))
  cbind(k[, .(sample, patient, dx, ct, n1, n0)], as.data.table(t(E)))
}
# Donor level: samples of the same donor averaged, then tested across donors
to_patient <- function(E, genes) {
  if (is.null(E)) return(NULL)
  melt(E, id.vars = c("sample", "patient", "dx", "ct", "n1", "n0"), measure.vars = genes, variable.name = "gene", value.name = "v")[
    , .(v = mean(v), samples = .N, cells_near_SPP1 = sum(n1), cells_near_other = sum(n0)), by = .(ct, gene, patient, dx)]
}
test_patient <- function(P) {
  if (is.null(P)) return(NULL)
  P[, {
    if (.N < MIN_PAT) NULL else {
      tt <- stats::t.test(v)
      list(n_patients = .N, n_samples = sum(samples), cells_near_SPP1 = sum(cells_near_SPP1), cells_near_other = sum(cells_near_other),
           log2_ratio = mean(v), ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2], p = tt$p.value,
           p_signed_rank = suppressWarnings(stats::wilcox.test(v, exact = FALSE)$p.value), n_positive = sum(v > 0))
    } }, by = .(ct, gene)]
}
role_of <- function(ct, gene) fifelse(ct == REC_PRIMARY & gene == G_PRIMARY, "primary",
  fifelse(gene %in% G_REC, "receptor", fifelse(gene %in% G_SPILL, "spillover indicator",
  fifelse((gene == "SET_EPI" & ct %in% REC_EPI) | (gene == "SET_ECM" & ct %in% REC_FB), "response set", "other"))))
GENES_OUT <- c(G_REC, "SET_EPI", "SET_ECM", G_SPILL)

say(""); say("=== (3) Tests ===")
ANALYSES <- list(
  main        = list(label = "main: all ILD donors, pseudobulk rate",          E = function() effects(R, "rate")),
  ipf_only    = list(label = "sensitivity (a): IPF donors only",              E = function() effects(R[dx == "IPF"], "rate")),
  no_overlap  = list(label = "sensitivity (b): excluding VUILD48",            E = function() effects(R[!patient %in% OVERLAP_DONORS], "rate")),
  detect      = list(label = "sensitivity (c): fraction of cells detected",   E = function() effects(R, "detect")),
  one_mac     = list(label = "sensitivity (d): exactly one macrophage among the 10 neighbours", E = function() effects(R[n_mac == 1L], "rate")),
  niche_std   = list(label = "sensitivity (e): standardised to the niche mix of the near-SPP1 group",
                     E = function() if (is.na(niche_col)) NULL else effects_std(R)))
PAT <- list(); TST <- list(); E_main <- NULL
for (a in names(ANALYSES)) {
  E <- ANALYSES[[a]]$E()
  if (a == "main") E_main <- E
  if (is.null(E)) { say("  ", ANALYSES[[a]]$label, ": no sample meets the conditions; not done"); next }
  g_out <- if (a == "detect") setdiff(GENES_OUT, c("SET_EPI", "SET_ECM")) else GENES_OUT
  P <- to_patient(E, g_out)
  PAT[[a]] <- cbind(analysis = a, P)
  tt <- test_patient(P)
  if (!is.null(tt) && nrow(tt)) TST[[a]] <- cbind(analysis = a, label = ANALYSES[[a]]$label, tt)
}
if (is.null(TST$main)) stop("No receiving cell type meets the conditions in the main analysis")
PAT <- rbindlist(PAT); TST <- rbindlist(TST)
TST[, gene := as.character(gene)][, role := role_of(ct, gene)]
TST <- TST[role != "other"]
TST[analysis == "main" & role %in% c("receptor", "response set"), q_bh := stats::p.adjust(p, "BH")]
setcolorder(TST, c("analysis", "label", "ct", "gene", "role"))
setorder(TST, analysis, ct, gene)
fwrite(TST, file.path(DIRS$tables, "47d_xenium_tests.csv"))
fwrite(PAT[, role := role_of(ct, as.character(gene))][role != "other"], file.path(DIRS$tables, "47d_xenium_patient.csv"))

# Unit table (for plotting and checking): counts and detecting cells
Ru <- copy(R)[, unit := paste(sample, ct, grp, sep = "\t")]
Sc <- sums(Ru, Ru$unit); Sd <- sums(Ru, Ru$unit, detect = TRUE)
U <- Ru[, .(cells = .N, total_counts = sum(tot)), by = .(sample, patient, dx, ct, grp, unit)]
for (g in GENES_OUT) set(U, j = paste0("count_", g), value = Sc[g, U$unit])
for (g in setdiff(GENES_OUT, c("SET_EPI", "SET_ECM"))) set(U, j = paste0("detected_", g), value = Sd[g, U$unit])
fwrite(U[, unit := NULL][order(ct, sample, grp)], file.path(DIRS$tables, "47d_xenium_units.csv"))

show <- function(d) print(d[, .(ct, gene, role, n_patients, n_positive, log2_ratio = round(log2_ratio, 3), ci_lo = round(ci_lo, 3),
                                ci_hi = round(ci_hi, 3), p = signif(p, 3), p_signed_rank = signif(p_signed_rank, 3),
                                q_bh = if ("q_bh" %in% names(d)) signif(q_bh, 3) else NA_real_)], nrows = 200)
say("  Primary end point (receiver ", REC_PRIMARY, ", gene ", G_PRIMARY, ") in each analysis:")
print(TST[role == "primary", .(analysis, n_patients, n_positive, log2_ratio = round(log2_ratio, 3), ci_lo = round(ci_lo, 3), ci_hi = round(ci_hi, 3),
                               p = signif(p, 3), p_signed_rank = signif(p_signed_rank, 3))])
say("  Donor effects of the primary end point (main analysis):"); print(PAT[analysis == "main" & ct == REC_PRIMARY & gene == G_PRIMARY, .(patient, dx, samples, cells_near_SPP1, cells_near_other, v = round(v, 3))][order(v)])
say("  Main analysis, all receptors and response gene sets:"); show(TST[analysis == "main" & role %in% c("primary", "receptor", "response set")][order(ct, role, gene)])
say("  Main analysis, spillover indicators:"); show(TST[analysis == "main" & role == "spillover indicator"][order(ct, gene)])

# ---------- (4) Calibration over all genes (primary receiving cell type) ----------
say(""); say("=== (4) Calibration over all genes: ", REC_PRIMARY, " ===")
all_genes <- rownames(cnt)
PA <- to_patient(E_main[ct == REC_PRIMARY], all_genes)
AG <- test_patient(PA)
if (is.null(AG) || !nrow(AG)) stop("Too few donors for the primary receiving cell type: fewer than ", MIN_PAT)
det <- Matrix::rowMeans(cnt[, md[final_CT == REC_PRIMARY & control == FALSE, j], drop = FALSE] > 0)
AG[, gene := as.character(gene)][, `:=`(detected_frac = round(det[gene], 4), q_bh = stats::p.adjust(p, "BH"),
                                        pct_rank = round(100 * frank(log2_ratio) / .N, 1))]
fwrite(AG[order(-log2_ratio)], file.path(DIRS$tables, "47d_xenium_allgenes.csv"))
say(sprintf("  %d genes; median effect %.3f, 5th-95th percentile %.3f to %.3f", nrow(AG), stats::median(AG$log2_ratio),
            stats::quantile(AG$log2_ratio, 0.05), stats::quantile(AG$log2_ratio, 0.95)))
say("  Rank of the end point and indicator genes among all genes (pct_rank: percentile, 100 = highest):")
print(AG[gene %in% c(G_REC, G_SPILL), .(gene, detected_frac, log2_ratio = round(log2_ratio, 3), p = signif(p, 3), q_bh = signif(q_bh, 3), pct_rank)][order(-log2_ratio)])
say("  The 15 genes with the highest and the lowest effects (detected in >= 5% of cells):")
print(AG[detected_frac >= 0.05][order(-log2_ratio)][c(1:15, (.N - 14):.N), .(gene, detected_frac, log2_ratio = round(log2_ratio, 3), p = signif(p, 3), q_bh = signif(q_bh, 3))], nrows = 40)

log_stop()
