# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 47a: data check before the spatially restricted ligand-receptor analysis (47d) -- only "what is in the data and is it enough to test"; no outcome is tested
#
# Background: two papers suggest that SPP1+/GPNMB+ macrophages may act on fibroblasts through GPNMB and increase and stiffen the extracellular matrix:
#   Du et al. 2025 Genome Med 17:136 (glioblastoma; the GPNMB-ITGB5 pair was nominated by intersecting three gene sets, with co-localisation and cilengitide as evidence,
#     no knock-down or binding experiment); Wang et al. 2023 Commun Biol (silicosis mouse model; macrophage-derived GPNMB, receptor suggested to be CD44, supported by siRNA knock-down).
#   GPNMB is one of the marker genes of the SPP1+ macrophage state identified in 23.
#
# Facts checked on 2026-12-14 (they determine what this script examines):
#   (a) The Xenium panel (GSE250346, 343 genes; 342 read one by one from the transcript files on GEO) contains SPP1, CD44, ITGAV, ITGB1, ITGB6,
#       COL1A1, COL1A2, COL3A1, FN1, POSTN, CTHRC1; it lacks GPNMB, ITGB5, APOE, CSTB, CTSL and MMP9.
#       -> The GPNMB axis cannot be tested in the spatial data of IPF, only the SPP1 axis; the GPNMB axis can only be examined in the single-cell data (pseudobulk of 40).
#   (b) Neighbourhood results of 45: among the 10 nearest neighbours of SPP1+ macrophages all fibroblast types are significantly depleted (log2 -1.1 to -2.0),
#       and KRT5-/KRT17+ cells are enriched (0.65). -> The premise "macrophages lie next to fibroblasts" does not hold in IPF; aberrant epithelial cells are the first receivers to examine.
#   (c) The prioritisation tables of 40 (MultiNicheNet) contain no combination with GPNMB as ligand (whether the prior network includes it is read directly by this script);
#       in the LUAD data set (GSE131907) fibroblasts and epithelial cells did not pass the sample filter and are not among the receivers,
#       so "consistent in all three data sets" in 40 can only hold for immune and vascular endothelial receivers.
#
# This script answers:
#   (1) Xenium: fraction of cells with each candidate gene detected in each author cell type; in each sample, how many cells of each receiving cell type lie "next to SPP1+ macrophages"
#       and how many "only next to other macrophages" (the two comparison groups of 47d) -- to judge for which receiving cell types 47d has enough cells. Cells are only counted; expression differences are not examined.
#   (2) Single cell (donor-level pseudobulk differential expression already computed by 40): case vs control logFC of the candidate ligands, receptors and response genes in each cell type;
#       the receptors of GPNMB and SPP1 in the NicheNet prior network.
#   Exploratory preparation and cell typing of a lung cancer CosMx data set (steps 47b and 47c) are not part of the manuscript and are not included in this repository.
#
# Input: Seurat object under DIRS$raw/GSE250346/ (07); DIRS$interim/multinichenet_<data set>.rds (40); DIRS$tools/nichenet/ (07)
# Output: DIRS$tables/47a_xenium_panel.csv        whether each candidate gene is on the panel, and the fraction of cells with it detected in each author cell type
#       DIRS$tables/47a_xenium_groups.csv       cells per sample x receiving cell type x group (near_SPP1 / near_other_mac / no_mac)
#       DIRS$tables/47a_sc_de_axes.csv          all rows of the candidate genes in the pseudobulk differential expression of 40 (three data sets, each cell type)
# Environment: Windows + RStudio (project RStudio project). Reading the Xenium object needs about 10-15 GB of memory and about 18 minutes (measured 2026-12-14); the rest 1 minute.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "47a_lr_probe"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "SeuratObject", "RANN"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
say_config()

LIG  <- c("SPP1", "GPNMB")
REC  <- c("CD44", "ITGAV", "ITGB1", "ITGB5", "ITGB6")
RESP <- c("COL1A1", "COL1A2", "COL3A1", "COL6A3", "FN1", "POSTN", "CTHRC1", "TNC", "SERPINE1", "SERPINB2",   # extracellular matrix
          "MMP7", "SOX4", "SOX9", "SNAI1", "SNAI2", "TGFB1", "TGFB2", "KRT17", "CDKN2A", "VIM")              # epithelial side (aberrant basaloid programme)
MAC  <- c("CD68", "CD163", "C1QA", "C1QB", "C1QC", "APOE", "MARCO", "FABP4", "CD14", "LYZ", "TREM2", "CSTB", "CTSL", "MRC1", "MS4A7")
OTH  <- c("EPCAM", "KRT5", "KRT8", "KRT19", "PTPRC", "ACTA2", "PDGFRA", "PDGFRB", "LUM", "DCN", "FAP", "PECAM1")   # marker genes of the main cell classes
CAND <- unique(c(LIG, REC, RESP, MAC, OTH))
SPP1_X <- "SPP1+ Macrophages"                                  # name in the authors' final_CT (as in 45)
OTHER_MAC_X <- c("Interstitial Macrophages", "Alveolar Macrophages", "Macrophages - IFN-activated", "Monocytes/MDMs")
K_NB <- 10L                                                    # as in 45

# ---------- (1) Xenium: panel, detection fractions, cells in the two comparison groups ----------
say("=== (1) Xenium (GSE250346) ===")
f_rds <- file.path(DIRS$raw, "GSE250346", "GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds")
if (!file.exists(f_rds)) stop("Missing ", f_rds, "; run 07_download_extra.R first")
t0 <- Sys.time()
obj <- readRDS(f_rds)
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
cnt <- SeuratObject::LayerData(obj, assay = SeuratObject::DefaultAssay(obj), layer = "counts")
rm(obj); invisible(gc())
need <- c("sample", "patient", "final_CT", "x_centroid", "y_centroid")
if (length(setdiff(need, names(md)))) stop("Metadata lacks columns: ", paste(setdiff(need, names(md)), collapse = ", "))
if (!identical(md$cell, colnames(cnt))) stop("Cell order of the metadata differs from the columns of the count matrix")
md[, `:=`(sample = as.character(sample), patient = as.character(patient), final_CT = as.character(final_CT))]
ct <- md$final_CT
say(sprintf("  %s cells, %d genes, %d samples; %.1f min", format(ncol(cnt), big.mark = ","), nrow(cnt), uniqueN(md$sample),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
miss_ct <- setdiff(c(SPP1_X, OTHER_MAC_X), unique(ct))
if (length(miss_ct)) stop("These macrophage types are not in final_CT: ", paste(miss_ct, collapse = ", "))
xp <- data.table(gene = CAND, on_panel = CAND %in% rownames(cnt))
say("  Candidate genes on the panel: ", paste(xp[on_panel == TRUE, gene], collapse = ", "))
say("  Candidate genes not on the panel: ", paste(xp[on_panel == FALSE, gene], collapse = ", "))
if (!"SPP1" %in% rownames(cnt)) stop("SPP1 is not on the panel")
g_on <- xp[on_panel == TRUE, gene]
det <- cnt[g_on, , drop = FALSE] > 0                                           # sparse logical matrix: genes x cells
fr <- sapply(split(seq_along(ct), ct), function(i) Matrix::rowMeans(det[, i, drop = FALSE]))
frt <- data.table(gene = g_on, round(fr, 3))
xp <- merge(xp, frt, by = "gene", all.x = TRUE, sort = FALSE)
fwrite(xp, file.path(DIRS$tables, "47a_xenium_panel.csv"))
REC_X <- grep("FBs$|Myofibroblasts|KRT5|Transitional AT2|^AT2$|^AT1$|^Basal$", sort(unique(ct)), value = TRUE)   # receiving cell types to examine
say("  Receiving cell types to examine: ", paste(REC_X, collapse = "; "))
say("  Detection fractions of ligands and receptors (all candidate genes and cell types in 47a_xenium_panel.csv):")
print(frt[gene %in% c(LIG, REC), c("gene", intersect(c(SPP1_X, OTHER_MAC_X, REC_X), names(frt))), with = FALSE], nrows = 100)
rm(cnt, det); invisible(gc())

# Cells in the two comparison groups: an SPP1+ macrophage among the 10 nearest neighbours of a receiving cell -> near_SPP1; no SPP1+ but another macrophage -> near_other_mac;
# neither -> no_mac. Counted only in ILD samples (donor IDs not starting with VUHD / THD), as in the neighbourhood analysis of 45.
md[, control := grepl("^(VUHD|THD)", patient)]
grp <- list(); d10 <- c()
for (s in unique(md[control == FALSE, sample])) {
  d <- md[sample == s & is.finite(x_centroid) & is.finite(y_centroid)]
  if (nrow(d) <= K_NB) next
  nn <- RANN::nn2(as.matrix(d[, .(x_centroid, y_centroid)]), k = K_NB + 1L)
  idx <- nn$nn.idx[, -1, drop = FALSE]
  d10 <- c(d10, stats::median(nn$nn.dists[, K_NB + 1L]))
  is_s <- d$final_CT == SPP1_X; is_o <- d$final_CT %in% OTHER_MAC_X
  near_s <- rowSums(matrix(is_s[idx], nrow = nrow(idx))) > 0
  near_o <- rowSums(matrix(is_o[idx], nrow = nrow(idx))) > 0
  d[, group := fifelse(near_s, "near_SPP1", fifelse(near_o, "near_other_mac", "no_mac"))]
  grp[[s]] <- d[final_CT %in% REC_X, .N, by = .(sample, patient, final_CT, group)]
}
grp <- rbindlist(grp)
fwrite(grp, file.path(DIRS$tables, "47a_xenium_groups.csv"))
say(sprintf("  %d ILD samples; distance to the %dth nearest neighbour (median of sample medians) %.1f micrometres", uniqueN(grp$sample), K_NB, stats::median(d10)))
gw <- dcast(grp, sample + patient + final_CT ~ group, value.var = "N", fill = 0)
for (x in setdiff(c("near_SPP1", "near_other_mac", "no_mac"), names(gw))) gw[, (x) := 0L]
feas <- gw[, .(samples = .N, cells_near_SPP1 = sum(near_SPP1), cells_near_other_mac = sum(near_other_mac),
               samples_both_ge20 = sum(near_SPP1 >= 20 & near_other_mac >= 20),
               patients_both_ge20 = uniqueN(patient[near_SPP1 >= 20 & near_other_mac >= 20])), by = final_CT][order(-samples_both_ge20)]
say("  Cells in the two groups for each receiving cell type (samples_both_ge20 = samples with at least 20 cells in both groups):"); print(feas, nrows = 100)

# ---------- (2) Single cell: pseudobulk differential expression of 40 and the NicheNet prior ----------
say(""); say("=== (2) Candidate genes in the single-cell data (donor-level pseudobulk differential expression of 40) ===")
DSN <- c("GSE136831", "GSE135893", "GSE131907")
de <- rbindlist(lapply(DSN, function(ds) {
  f <- file.path(DIRS$interim, sprintf("multinichenet_%s.rds", ds))
  if (!file.exists(f)) stop("Missing ", f, "; 40_communication.R has not been run")
  x <- as.data.table(readRDS(f)$de)
  need <- c("gene", "celltype", "logFC", "p_val", "p_adj", "dataset")
  if (length(setdiff(need, names(x)))) stop(ds, ": the differential expression table lacks columns: ", paste(setdiff(need, names(x)), collapse = ", "))
  x[gene %in% make.names(c(LIG, REC, RESP)), ..need]
}))
fwrite(de, file.path(DIRS$tables, "47a_sc_de_axes.csv"))
say("  Ligands in SPP1+ macrophages (case vs control):")
print(dcast(de[gene %in% LIG & celltype == "SPP1+ macrophage"], gene ~ dataset, value.var = c("logFC", "p_val")), digits = 3)
say("  Receptors in fibroblasts, myofibroblasts and epithelial cells (empty where these cell types did not pass the filter in the LUAD data set):")
print(dcast(de[gene %in% make.names(REC) & celltype %in% c("Fibroblast", "Myofibroblast", "Basal", "AT2", "AT1")],
            gene + celltype ~ dataset, value.var = "logFC"), digits = 2, nrows = 100)
f_lr <- file.path(DIRS$tools, "nichenet", "lr_network_human_allInfo_30112033.rds")
if (!file.exists(f_lr)) stop("Missing ", f_lr, "; run 07_download_extra.R first")
lr <- as.data.table(readRDS(f_lr))
say("  Receptors of GPNMB in the NicheNet prior network: ", paste(sort(unique(lr[ligand == "GPNMB", receptor])), collapse = ", "),
    if (!nrow(lr[ligand == "GPNMB"])) " (GPNMB not included as ligand)" else "")
say("  Receptors of SPP1 in the NicheNet prior network: ", paste(sort(unique(lr[ligand == "SPP1", receptor])), collapse = ", "))
rm(lr, de); invisible(gc())

log_stop()
