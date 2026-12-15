# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 27: cellular layer -- is the transcriptional change of macrophages in fibrotic lung and in lung cancer tissue the same programme?
#
# Question: 26 shows that SPP1+ macrophages are expanded in IPF lung and in lung adenocarcinoma and squamous cell carcinoma tissue. Is the overall transcriptional change of macrophages
#           (diseased vs reference tissue) similar in the two tissues? Which genes make up the similar part? Is COPD, as a control, dissimilar?
#           No classifier is used in this step: cells are the macrophages annotated by the atlas authors, and pseudobulks of the whole macrophage population are compared.
#
# Data: DIRS$interim/bpcells/atlas26_HLCA, atlas26_LuCA (counts of the common genes of the discovery cohorts) and DIRS$interim/atlas26/cells.rds, written by 26.
#
# Methods:
#   (1) In each unit of analysis (study x donor x group; as in 26) the macrophages annotated in the atlas are combined into one pseudobulk; at least 20 cells required.
#   (2) The same five comparisons as in 26: IPF, other ILD and COPD each against control lung of the same study (two-group comparisons, >= 2 units per group);
#       tumour of lung adenocarcinoma and squamous cell carcinoma against adjacent lung of the same patient (paired, >= 2 pairs).
#   (3) Within each comparison: edgeR::filterByExpr gene filtering, TMM normalisation, limma-voom; design with study (or patient) fixed effects.
#       Model 1: one effect term per study, giving "study-level signatures" (log2 fold change of each gene).
#       Model 2: one effect term shared by all studies, giving the "pooled signature of the comparison" (log2 fold change, moderated t, FDR).
#       Model 2 is refitted on the studies without the discovery cohorts (Kaminski_2020, Banovich_Kropski_2020, Kim_Lee_2020).
#   (4) Similarity: Spearman correlation between pairs of signatures (study level and comparison level) on the genes passing the filter in all five comparisons.
#       within a study IPF, other ILD and COPD share the same controls; such pairs of correlations are not independent, are marked in the table and excluded from the summary;
#       HLCA and LuCA comparisons share no samples.
#   (5) Shared up-regulated genes: genes with FDR < 0.05 and log2 fold change >= 1 in both the IPF and the lung adenocarcinoma pooled signatures;
#       Fisher's exact test of whether the overlap exceeds chance (universe = genes tested in both comparisons); their direction in squamous cell carcinoma, other ILD and COPD is listed,
#       as well as the number of the 30 marker genes of the SPP1+ state of 23 among them.
#   Note: the pseudobulk of the whole macrophage population reflects both changes in subset composition and expression changes within subsets; the two are not separated here.
#
# Input: DIRS$interim/atlas26/cells.rds, DIRS$interim/bpcells/atlas26_HLCA, atlas26_LuCA (26);
#       DIRS$tables/23_spp1_state.csv, 23_state_markers.csv
# Output:
#   DIRS$tables/27_study_signatures.csv.gz   study-level signatures (gene x comparison x study)
#   DIRS$tables/27_pooled_signatures.csv.gz  pooled signatures of the comparisons (all studies, independent studies)
#   DIRS$tables/27_signature_correlation.csv pairwise Spearman correlations of signatures
#   DIRS$tables/27_correlation_summary.csv   correlations summarised by pair of comparisons (study-level median and range; comparison level)
#   DIRS$tables/27_shared_up_genes.csv       genes up-regulated in both IPF and lung adenocarcinoma, with their results in the other comparisons
#   DIRS$figures/fig_atlas_program.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), about 5-10 minutes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "27_atlas_program"
log_start(SCRIPT_NAME)
for (p in c("data.table", "BPCells", "limma", "edgeR", "ggrepel", "patchwork", "R.utils"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(BPCells); library(limma) })
say_config()
set.seed(SEED)

MIN_CELLS_UNIT <- 20L
FDR_CUT <- 0.05
LFC_CUT <- 1
DISCOVERY <- c("Kaminski_2020", "Banovich_Kropski_2020", "Kim_Lee_2020")
CONTRASTS <- list(
  IPF  = list(label = "IPF vs control lung", atlas = "HLCA", paired = FALSE, case = "IPF", ctrl = "Control", hist = NA),
  OILD = list(label = "Other ILD vs control lung", atlas = "HLCA", paired = FALSE, case = "Other ILD", ctrl = "Control", hist = NA),
  COPD = list(label = "COPD vs control lung", atlas = "HLCA", paired = FALSE, case = "COPD", ctrl = "Control", hist = NA),
  LUAD = list(label = "LUAD tumour vs adjacent lung", atlas = "LuCA", paired = TRUE, case = "Tumour", ctrl = "Adjacent lung", hist = "LUAD"),
  LUSC = list(label = "LUSC tumour vs adjacent lung", atlas = "LuCA", paired = TRUE, case = "Tumour", ctrl = "Adjacent lung", hist = "LUSC"))

f_cells <- file.path(DIRS$interim, "atlas26", "cells.rds")
d_cnt <- c(HLCA = file.path(DIRS$interim, "bpcells", "atlas26_HLCA"), LuCA = file.path(DIRS$interim, "bpcells", "atlas26_LuCA"))
need <- c(f_cells, d_cnt, file.path(DIRS$tables, c("23_spp1_state.csv", "23_state_markers.csv")))
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing input (run 26_atlas_meta.R first):\n", paste(miss, collapse = "\n"))
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state
if (length(SPP1_STATE) != 1L) stop("23_spp1_state.csv should have exactly one row")
MARKERS <- fread(file.path(DIRS$tables, "23_state_markers.csv"))[state == SPP1_STATE, gene]

# ---------- (1) Macrophage pseudobulks ----------
say("=== (1) Macrophage pseudobulks ===")
cm <- readRDS(f_cells)
PB <- list(); UN <- list()
for (tag in names(d_cnt)) {
  cnt <- open_matrix_dir(d_cnt[[tag]])
  x <- cm[atlas == tag & mac == TRUE]
  if (!all(x$cell %in% colnames(cnt))) stop(tag, ": cells of cells.rds and of the count matrix differ; re-run 26")
  u <- x[, .(n_mac = .N), by = .(unit, study, donor, grp, hist)][n_mac >= MIN_CELLS_UNIT]
  x <- x[unit %in% u$unit]
  pb <- pseudobulk_matrix(cnt[, x$cell], cell_groups = factor(x$unit, levels = u$unit), method = "sum")
  pb <- as.matrix(pb)
  if (!identical(colnames(pb), u$unit)) stop(tag, ": pseudobulk columns differ from the unit table")
  PB[[tag]] <- pb; UN[[tag]] <- cbind(atlas = tag, u)
  say(sprintf("  %s: %d units (>= %d macrophages), %s cells, %d genes; median counts per unit %.2e",
              tag, nrow(u), MIN_CELLS_UNIT, format(nrow(x), big.mark = ","), nrow(pb), median(colSums(pb))))
}
UN <- rbindlist(UN)

# ---------- (2)(3) Signatures of each comparison ----------
say(""); say("=== (2) Signatures (limma-voom) ===")
fit_contrast <- function(cid, studies_excl = character()) {
  ct <- CONTRASTS[[cid]]
  d <- UN[atlas == ct$atlas & grp %in% c(ct$case, ct$ctrl) & (is.na(ct$hist) | hist == ct$hist) & !study %in% studies_excl]
  d[, `:=`(case = grp == ct$case, pair = paste(study, donor, sep = "|"))]
  if (ct$paired) {
    okp <- d[, .(n = .N, k = uniqueN(case)), by = pair][n == 2L & k == 2L, pair]
    d <- d[pair %in% okp]
    keep <- d[, .(n = uniqueN(pair)), by = study][n >= 2L, study]
  } else keep <- d[, .(a = sum(case), b = sum(!case)), by = study][a >= 2L & b >= 2L, study]
  d <- d[study %in% keep]
  if (!nrow(d)) return(NULL)
  st <- sort(unique(d$study))
  fs <- factor(if (ct$paired) d$pair else d$study)
  S <- outer(as.integer(fs), seq_len(nlevels(fs)), "==") * 1; colnames(S) <- paste0("s", seq_len(ncol(S)))
  Z <- do.call(cbind, lapply(st, function(s) as.numeric(d$study == s & d$case))); colnames(Z) <- paste0("eff", seq_along(st))
  X1 <- cbind(S, Z); X2 <- cbind(S, eff = as.numeric(d$case))
  if (nrow(X1) - qr(X1)$rank < 1L || qr(X1)$rank < ncol(X1)) return(NULL)
  y <- edgeR::DGEList(PB[[ct$atlas]][, d$unit, drop = FALSE])
  y <- y[edgeR::filterByExpr(y, group = d$case), , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)
  f1 <- eBayes(lmFit(voom(y, X1), X1)); f2 <- eBayes(lmFit(voom(y, X2), X2))
  per <- rbindlist(lapply(seq_along(st), function(j) {
    cn <- paste0("eff", j)
    data.table(contrast = cid, study = st[j], gene = rownames(f1), logFC = f1$coefficients[, cn], t = f1$t[, cn])
  }))
  n <- d[, .(n_case = sum(case), n_ctrl = sum(!case)), by = study]
  pool <- data.table(contrast = cid, gene = rownames(f2), logFC = f2$coefficients[, "eff"], t = f2$t[, "eff"], p = f2$p.value[, "eff"])
  pool[, fdr := p.adjust(p, "BH")]
  list(per = per, pool = pool, n = cbind(contrast = cid, n), k = length(st), genes = nrow(y))
}
PER <- list(); POOL <- list(); NS <- list()
for (cid in names(CONTRASTS)) {
  r <- fit_contrast(cid)
  if (is.null(r)) { say(sprintf("  %s: no study meets the conditions", cid)); next }
  PER[[cid]] <- r$per; NS[[cid]] <- r$n
  POOL[[paste(cid, "all")]] <- cbind(set = "All studies", k = r$k, r$pool)
  say(sprintf("  %-4s %d studies (%s), %d genes tested; pooled signature FDR < %.2f and |log2 fold change| >= %g: %d up, %d down",
              cid, r$k, paste(sprintf("%s %d/%d", r$n$study, r$n$n_case, r$n$n_ctrl), collapse = "; "), r$genes, FDR_CUT, LFC_CUT,
              r$pool[fdr < FDR_CUT & logFC >= LFC_CUT, .N], r$pool[fdr < FDR_CUT & logFC <= -LFC_CUT, .N]))
  if (any(r$n$study %in% DISCOVERY) && any(!r$n$study %in% DISCOVERY)) {
    ri <- fit_contrast(cid, DISCOVERY)
    if (!is.null(ri)) POOL[[paste(cid, "ind")]] <- cbind(set = "Independent studies", k = ri$k, ri$pool)
  }
}
if (!length(PER)) stop("No comparison can be estimated")
PER <- rbindlist(PER); POOL <- rbindlist(POOL); NS <- rbindlist(NS)
fwrite(PER, file.path(DIRS$tables, "27_study_signatures.csv.gz"))
fwrite(POOL, file.path(DIRS$tables, "27_pooled_signatures.csv.gz"))

# ---------- (4) Similarity between signatures ----------
say(""); say("=== (3) Similarity of signatures ===")
done <- unique(PER$contrast)
common <- Reduce(intersect, lapply(done, function(cid) POOL[contrast == cid & set == "All studies", gene]))
say(sprintf("  Genes passing the filter in all %d comparisons: %d", length(done), length(common)))
if (length(common) < 1000L) stop("Fewer than 1000 genes shared by the comparisons; check the output of 26")
PER[, id := paste(contrast, study, sep = "|")]
W <- dcast(PER[gene %in% common], gene ~ id, value.var = "logFC")
ids <- setdiff(names(W), "gene")
R <- cor(as.matrix(W[, ..ids]), method = "spearman")
CR <- as.data.table(as.table(R)); setnames(CR, c("a", "b", "rho"))
CR[, c("contrast_a", "study_a") := tstrsplit(as.character(a), "|", fixed = TRUE)]
CR[, c("contrast_b", "study_b") := tstrsplit(as.character(b), "|", fixed = TRUE)]
CR <- CR[as.character(a) < as.character(b)]
HL <- names(CONTRASTS)[vapply(CONTRASTS, function(z) z$atlas == "HLCA", TRUE)]
CR[, `:=`(level = "study", shared_controls = study_a == study_b & contrast_a %in% HL & contrast_b %in% HL & contrast_a != contrast_b,
          n_genes = length(common))]
P2 <- dcast(POOL[gene %in% common], gene ~ contrast + set, value.var = "logFC", sep = "|")
pid <- setdiff(names(P2), "gene")
RP <- cor(as.matrix(P2[, ..pid]), method = "spearman", use = "pairwise.complete.obs")
CP <- as.data.table(as.table(RP)); setnames(CP, c("a", "b", "rho"))
CP[, c("contrast_a", "set_a") := tstrsplit(as.character(a), "|", fixed = TRUE)]
CP[, c("contrast_b", "set_b") := tstrsplit(as.character(b), "|", fixed = TRUE)]
CP <- CP[as.character(a) < as.character(b) & contrast_a != contrast_b]
CP[, `:=`(level = "pooled", n_genes = length(common))]
fwrite(rbind(CR[, .(level, contrast_a, study_a, contrast_b, study_b, rho, shared_controls, n_genes)],
             CP[, .(level, contrast_a, study_a = set_a, contrast_b, study_b = set_b, rho, shared_controls = NA, n_genes)]),
       file.path(DIRS$tables, "27_signature_correlation.csv"))
ord <- function(a, b) fifelse(match(a, names(CONTRASTS)) <= match(b, names(CONTRASTS)), paste(a, b, sep = " ~ "), paste(b, a, sep = " ~ "))
SM <- CR[shared_controls == FALSE, .(pairs = .N, rho_median = median(rho), rho_min = min(rho), rho_max = max(rho)), by = .(contrasts = ord(contrast_a, contrast_b))]
pl <- function(sa, sb) CP[(set_a == sa & set_b == sb) | (set_a == sb & set_b == sa), .(contrasts = ord(contrast_a, contrast_b), rho)]
pa <- pl("All studies", "All studies"); setnames(pa, "rho", "rho_pooled_all")
ind_of <- function(cid) if (POOL[contrast == cid & set == "Independent studies", .N]) "Independent studies" else if (!any(NS[contrast == cid, study] %in% DISCOVERY)) "All studies" else NA_character_
pind <- CP[set_a == vapply(contrast_a, ind_of, "") & set_b == vapply(contrast_b, ind_of, ""), .(contrasts = ord(contrast_a, contrast_b), rho_pooled_independent = rho)]
SM <- merge(merge(SM, pa, by = "contrasts", all = TRUE), pind, by = "contrasts", all = TRUE)
SM <- SM[order(-rho_pooled_all)]
fwrite(SM, file.path(DIRS$tables, "27_correlation_summary.csv"))
say("  Study level (pairs sharing controls excluded): median and range; comparison level (all studies, independent studies only):")
print(SM[, .(contrasts, pairs, rho_median = round(rho_median, 2), range = sprintf("%.2f to %.2f", rho_min, rho_max),
             rho_pooled_all = round(rho_pooled_all, 2), rho_pooled_independent = round(rho_pooled_independent, 2))])

# ---------- (5) Genes up-regulated in both IPF and lung adenocarcinoma ----------
say(""); say("=== (4) Shared up-regulated genes ===")
PA <- dcast(POOL[set == "All studies"], gene ~ contrast, value.var = c("logFC", "fdr"))
if (all(c("logFC_IPF", "logFC_LUAD") %in% names(PA))) {
  u <- PA[!is.na(logFC_IPF) & !is.na(logFC_LUAD)]
  u[, `:=`(up_ipf = fdr_IPF < FDR_CUT & logFC_IPF >= LFC_CUT, up_luad = fdr_LUAD < FDR_CUT & logFC_LUAD >= LFC_CUT)]
  ft <- fisher.test(table(factor(u$up_ipf, c(FALSE, TRUE)), factor(u$up_luad, c(FALSE, TRUE))))
  core <- u[up_ipf & up_luad]
  core[, marker := gene %in% MARKERS]
  for (cid in intersect(c("LUSC", "OILD", "COPD"), done)) {
    lf <- core[[paste0("logFC_", cid)]]; fd <- core[[paste0("fdr_", cid)]]
    core[, (paste0("status_", cid)) := fcase(is.na(lf), "not tested", fd < FDR_CUT & lf > 0, "up", fd < FDR_CUT & lf < 0, "down", default = "not significant")]
  }
  setorder(core, -logFC_IPF)
  fwrite(core, file.path(DIRS$tables, "27_shared_up_genes.csv"))
  say(sprintf("  %d genes tested in both comparisons: %d up in IPF, %d up in lung adenocarcinoma, %d up in both (odds ratio %.1f, 95%% CI %.1f-%.1f, P = %.2g)",
              nrow(u), sum(u$up_ipf), sum(u$up_luad), nrow(core), ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value))
  say(sprintf("  %d marker genes of the SPP1+ state: %d tested in both comparisons, %d of them up in both: %s", length(MARKERS), sum(MARKERS %in% u$gene), sum(core$marker),
              paste(core[marker == TRUE, gene], collapse = ", ")))
  for (cid in intersect(c("LUSC", "OILD", "COPD"), done)) {
    tb <- table(core[[paste0("status_", cid)]])
    say(sprintf("  Shared up-regulated genes in %s: %s", cid, paste(sprintf("%s %d", names(tb), as.integer(tb)), collapse = "; ")))
  }
  say("  Shared up-regulated genes (top 40 by log2 fold change in IPF): ", paste(head(core$gene, 40), collapse = ", "))
} else { core <- NULL; say("  IPF or lung adenocarcinoma comparison missing; not done") }

# ---------- Figures ----------
say(""); say("=== Figures ===")
lab_c <- vapply(CONTRASTS, `[[`, "", "label")
hid <- PER[, .(n = .N), by = .(contrast, study, id)][order(match(contrast, names(CONTRASTS)), study)]
hid[, lab := paste0(contrast, ": ", sub("_20[0-9]{2}$", "", study))]
hm <- as.data.table(as.table(R)); setnames(hm, c("a", "b", "rho"))
hm[, `:=`(a = factor(hid$lab[match(a, hid$id)], hid$lab), b = factor(hid$lab[match(b, hid$id)], rev(hid$lab)))]
pA <- ggplot(hm, aes(a, b, fill = rho)) + geom_tile() +
  scale_fill_gradient2(low = PAL[1], mid = "white", high = PAL[2], midpoint = 0, limits = c(-1, 1), name = "Spearman rho") +
  labs(x = NULL, y = NULL, title = "A  Study-level macrophage signatures") + theme_paper() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
sc <- function(cx, cy, tag) {
  if (!all(c(cx, cy) %in% done)) return(ggplot() + theme_void())
  d <- merge(POOL[contrast == cx & set == "All studies" & gene %in% common, .(gene, x = logFC)],
             POOL[contrast == cy & set == "All studies" & gene %in% common, .(gene, y = logFC)], by = "gene")
  d[, mk := gene %in% MARKERS]
  ggplot(d, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_point_big(data = d[mk == FALSE], colour = "grey65", size = 0.3, alpha = 0.5) +
    geom_point(data = d[mk == TRUE], colour = PAL[2], size = 1.3) +
    ggrepel::geom_text_repel(data = d[mk == TRUE], aes(label = gene), size = 2.3, colour = PAL[2], max.overlaps = 30, segment.size = 0.2) +
    labs(x = paste0(lab_c[[cx]], " (log2 FC)"), y = paste0(lab_c[[cy]], " (log2 FC)"),
         title = sprintf("%s  rho = %.2f (%s genes)", tag, cor(d$x, d$y, method = "spearman"), format(nrow(d), big.mark = ","))) + theme_paper()
}
save_fig(patchwork::wrap_plots(pA, sc("IPF", "LUAD", "B"), sc("IPF", "LUSC", "C"), sc("IPF", "COPD", "D"), ncol = 2),
         "fig_atlas_program", width = 13, height = 12)
log_stop()
