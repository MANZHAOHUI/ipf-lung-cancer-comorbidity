# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 28: sensitivity analysis of the influence of ambient RNA on the genes "up-regulated in both" IPF and lung adenocarcinoma in 27
#
# Question: in the macrophage pseudobulks of 27, 105 genes are up-regulated in both IPF and LUAD (odds ratio 29.8), mixed with transcripts clearly derived from other cells
#   (MMP7, immunoglobulin genes and others). Diseased tissue has more ambient RNA, and such transcripts enter the macrophage reads. After removing these genes,
#   is the shared up-regulation still significant, and are marker genes of the SPP1+ state still among them?
# Methods:
#   (1) Macrophage specificity: pseudobulks (summed counts -> CPM) of the 26 cell types of 22 in the discovery data (20-22, all classified cells of the three data sets, diseased and control tissue).
#       Ratio r = macrophage CPM / the highest CPM among non-myeloid cell types (epithelial, malignant, endothelial, stromal, lymphoid).
#       Genes with r >= 1 are "predominantly expressed by macrophages": no non-myeloid cell type expresses them more highly than macrophages, so ambient RNA cannot be the main source
#       of their increase in the macrophage pseudobulk. Genes with r < 1 (and genes absent from the discovery data) are removed in the sensitivity analysis.
#   (2) With the pooled signatures of 27 (all studies), the criterion of 27 (FDR < 0.05 and log2 fold change >= 1) and the Fisher test are repeated on two gene universes:
#       universe 1 = the universe of 27 (checks that the numbers of 27 are reproduced); universe 2 = genes of universe 1 with r >= 1.
# Input: DIRS$interim/sc_annotated.rds (22); DIRS$interim/bpcells/lung_counts (20);
#       DIRS$tables/27_pooled_signatures.csv.gz, 27_shared_up_genes.csv (27); DIRS$tables/23_state_markers.csv, 23_spp1_state.csv (23)
# Output: DIRS$tables/28_ambient_specificity.csv   for each gene the macrophage CPM, the non-myeloid cell type with the highest expression and its CPM, r, and whether it is kept
#       DIRS$tables/28_ambient_overlap.csv       up-regulated genes, shared up-regulated genes, odds ratio and P value in the two universes, and whether the 6 marker genes are kept
# Environment: Windows + RStudio (project RStudio project). About 5-15 minutes (pseudobulks of 450,000 cells).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "28_ambient_check"
log_start(SCRIPT_NAME)
for (p in c("data.table", "BPCells")) if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(BPCells) })
say_config()

FDR_CUT <- 0.05; LFC_CUT <- 1                    # as in 27
need <- c(file.path(DIRS$interim, "sc_annotated.rds"), file.path(DIRS$interim, "bpcells", "lung_counts"),
          file.path(DIRS$tables, c("27_pooled_signatures.csv.gz", "27_shared_up_genes.csv", "23_state_markers.csv", "23_spp1_state.csv")))
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing input:\n", paste(miss, collapse = "\n"))

# ---------- (1) Pseudobulks of each cell type and macrophage specificity ----------
t0 <- Sys.time()
mk <- readRDS(file.path(DIRS$interim, "sc_annotated.rds"))[celltype != "Unassigned", .(cell, dataset, celltype, compartment)]
counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
if (!all(mk$cell %in% colnames(counts))) stop("Some classified cells are not in lung_counts")
say(sprintf("Discovery data: %s classified cells, %d cell types, %s genes", format(nrow(mk), big.mark = ","), uniqueN(mk$celltype),
            format(nrow(counts), big.mark = ",")))
print(mk[, .N, by = .(compartment, celltype)][order(compartment, -N)])
pb <- pseudobulk_matrix(counts[, mk$cell], cell_groups = factor(mk$celltype), method = "sum", threads = N_CORES)
pb <- as.matrix(pb)
cpm <- t(t(pb) / colSums(pb)) * 1e6
comp <- unique(mk[, .(celltype, compartment)])
nonmy <- comp[!compartment %in% "Myeloid", celltype]
if (!"Macrophage" %in% colnames(cpm)) stop("No Macrophage column in the pseudobulks")
top_i <- max.col(cpm[, nonmy, drop = FALSE], ties.method = "first")
SP <- data.table(gene = rownames(cpm), cpm_macrophage = cpm[, "Macrophage"],
                 top_nonmyeloid = nonmy[top_i], cpm_top_nonmyeloid = cpm[, nonmy, drop = FALSE][cbind(seq_len(nrow(cpm)), top_i)])
SP[, ratio := cpm_macrophage / cpm_top_nonmyeloid]
SP[, macrophage_dominant := !is.na(ratio) & ratio >= 1]
say(sprintf("Pseudobulks: %.1f min; genes predominantly expressed by macrophages (r >= 1): %s (of %s)",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), format(sum(SP$macrophage_dominant), big.mark = ","),
            format(nrow(SP), big.mark = ",")))

# ---------- (2) Repeating the shared up-regulation criterion of 27 on two gene universes ----------
POOL <- fread(file.path(DIRS$tables, "27_pooled_signatures.csv.gz"))[set == "All studies" & contrast %in% c("IPF", "LUAD")]
PA <- dcast(POOL, gene ~ contrast, value.var = c("logFC", "fdr"))
u <- PA[!is.na(logFC_IPF) & !is.na(logFC_LUAD)]
u[, `:=`(up_ipf = fdr_IPF < FDR_CUT & logFC_IPF >= LFC_CUT, up_luad = fdr_LUAD < FDR_CUT & logFC_LUAD >= LFC_CUT)]
u <- SP[u, on = "gene"]
u[is.na(macrophage_dominant), macrophage_dominant := FALSE]
core27 <- fread(file.path(DIRS$tables, "27_shared_up_genes.csv"))$gene
st <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state[1]
markers <- fread(file.path(DIRS$tables, "23_state_markers.csv"))[state == st, gene]          # as in 27
overlap <- function(d, lab) {
  ft <- fisher.test(table(factor(d$up_ipf, c(FALSE, TRUE)), factor(d$up_luad, c(FALSE, TRUE))))
  both <- d[up_ipf & up_luad, gene]
  data.table(universe = lab, genes = nrow(d), up_ipf = sum(d$up_ipf), up_luad = sum(d$up_luad), both = length(both),
             odds_ratio = unname(ft$estimate), or_lo = ft$conf.int[1], or_hi = ft$conf.int[2], p = ft$p.value,
             markers_in_both = paste(intersect(markers, both), collapse = ";"))
}
OV <- rbind(overlap(u, "All genes tested in both contrasts (as in step 27)"),
            overlap(u[macrophage_dominant == TRUE], "Macrophage-dominant genes only (r >= 1)"))
if (OV$both[1] != length(core27) || !setequal(u[up_ipf & up_luad, gene], core27))
  stop("Universe 1 does not reproduce the shared up-regulated genes of 27 (", OV$both[1], " vs ", length(core27), ")")
fwrite(OV, file.path(DIRS$tables, "28_ambient_overlap.csv"))
say(""); say("=== Shared up-regulation (pooled signatures of IPF and LUAD) ===")
print(OV[, .(universe, genes, up_ipf, up_luad, both, OR = round(odds_ratio, 1), ci = sprintf("%.1f–%.1f", or_lo, or_hi), p = signif(p, 2), markers_in_both)])

out <- copy(SP)[, `:=`(shared_up_27 = gene %in% core27, state_marker = gene %in% markers)]
fwrite(out[order(-shared_up_27, ratio)], file.path(DIRS$tables, "28_ambient_specificity.csv"))
sh <- out[shared_up_27 == TRUE]
say(""); say(sprintf("The 105 shared up-regulated genes of 27: %d present in the discovery data; %d predominantly expressed by macrophages, %d not", nrow(sh),
                     sum(sh$macrophage_dominant), sum(!sh$macrophage_dominant)))
say("Genes not predominantly expressed by macrophages, counted by the non-myeloid cell type with the highest expression:")
print(sh[macrophage_dominant == FALSE, .N, by = top_nonmyeloid][order(-N)])
say(sprintf("%d marker genes of the SPP1+ state are among the 105 shared up-regulated genes:", sum(sh$state_marker)))
print(sh[state_marker == TRUE, .(gene, cpm_macrophage = round(cpm_macrophage, 1), top_nonmyeloid, cpm_top_nonmyeloid = round(cpm_top_nonmyeloid, 1),
                                 ratio = round(ratio, 2), macrophage_dominant)])
miss_sc <- setdiff(core27, out$gene)
if (length(miss_sc)) say("Shared up-regulated genes absent from the discovery data (removed in the sensitivity analysis): ", paste(miss_sc, collapse = ", "))
log_stop()
