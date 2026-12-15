# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 22: cellular layer -- cell type annotation: harmonised naming of the authors' annotations + neighbour check in the integrated space + marker gene check
#
# Procedure:
#   (1) All three data sets carry the authors' cell annotations. An explicit crosswalk (XWALK in this script, listed entry by entry; any label not listed
#       stops the script) maps them to one nomenclature: 8 compartments and 26 cell types (celltype).
#       For GSE131907 Cell_subtype is used first, Cell_type if not found. Cells the authors could not classify are Unassigned.
#   (2) Neighbour check: on the 20-neighbour graph in the Harmony space of 21, the majority type among the classified neighbours of each cell's 19 neighbours (excluding itself).
#       Classified cells: agreement of own type with the neighbour majority is reported (by data set, by cell type), reported only, labels not changed;
#       Unassigned cells: take the neighbour majority (remain Unassigned if no neighbour is classified).
#   (3) Cluster check: majority cell type and its share in each Leiden cluster (resolution 0.5).
#   (4) Marker check: mean expression and fraction expressing of canonical markers by cell type x data set (dot plot).
#       CD68 and PDGFRA are absent from the GSE136831 gene table (missing in the files released by the authors) and are not used in the panel.
#   (5) External reference check: each cell is labelled with the CellTypist Human Lung Cell Atlas model (HLCA, Sikkema 2023 Nat Med; Human_Lung_Atlas v2, 61 classes)
#       (logistic regression, "best match", no majority voting). The authors' annotations come from different teams with different granularity;
#       labelling with one external reference answers "are annotations comparable across studies". Reported only, harmonised labels not changed:
#       the most frequent HLCA label and its share in each harmonised type (by data set); cell-level labels are stored in sc_annotated.rds for 23/24.
#       The CellTypist Human_IPF_Lung / Human_PF_Lung models are not used: they were trained on GSE136831 / GSE135893, which would be circular.
#
# Input: DIRS$interim/sc_integrated.rds (21), DIRS$interim/bpcells/lung_counts/ (20)
# Output:
#   DIRS$interim/sc_annotated.rds                 metadata of cells passing QC + compartment / celltype and other columns
#   DIRS$tables/22_crosswalk.csv                  author label -> harmonised name (with cell counts per class)
#   DIRS$tables/22_knn_agreement.csv              neighbour agreement
#   DIRS$tables/22_cluster_purity.csv             majority type and share of Leiden clusters
#   DIRS$tables/22_marker_expression.csv          mean expression and fraction expressing by marker x cell type x data set
#   DIRS$tables/22_composition_by_sample.csv      cells of each type per sample (for the compositional analysis in 23)
#   DIRS$tables/22_hlca_agreement.csv             cells and share of each HLCA label by harmonised type x data set
#   DIRS$figures/fig3_sc_celltypes.(png|pdf), figS_sc_markers.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project), about 15-30 minutes (CellTypist prediction about 10 minutes).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "22_sc_annotate"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells) })
say_config()

integ <- readRDS(file.path(DIRS$interim, "sc_integrated.rds"))
mk <- copy(integ$meta)
say(sprintf("Read: %d cells (passing QC and doublet removal)", nrow(mk)))

# ---------- (1) Crosswalk of author labels ----------
COMPARTMENT <- c(
  "AT1" = "Epithelial", "AT2" = "Epithelial", "Aberrant basaloid" = "Epithelial", "Basal" = "Epithelial",
  "Ciliated" = "Epithelial", "Secretory" = "Epithelial", "Goblet" = "Epithelial",
  "Airway rare (ionocyte/PNEC)" = "Epithelial", "Proliferating epithelial" = "Epithelial",
  "Malignant" = "Malignant",
  "Vascular EC" = "Endothelial", "Lymphatic EC" = "Endothelial",
  "Fibroblast" = "Stromal", "Myofibroblast" = "Stromal", "Pericyte" = "Stromal",
  "Smooth muscle" = "Stromal", "Mesothelial" = "Stromal",
  "Macrophage" = "Myeloid", "Monocyte" = "Myeloid", "cDC" = "Myeloid", "pDC" = "Myeloid", "Mast" = "Myeloid",
  "T cell" = "Lymphoid", "NK/ILC" = "Lymphoid", "B cell" = "Lymphoid", "Plasma cell" = "Lymphoid")
CELLTYPES <- names(COMPARTMENT)

XWALK <- rbind(
  data.table(dataset = "GSE136831", label = c(
    "ATI", "ATII", "Aberrant_Basaloid", "Basal", "Ciliated", "Club", "Goblet", "Ionocyte", "PNEC", "Mesothelial",
    "VE_Arterial", "VE_Capillary_A", "VE_Capillary_B", "VE_Peribronchial", "VE_Venous", "Lymphatic",
    "Fibroblast", "Myofibroblast", "Pericyte", "SMC",
    "Macrophage", "Macrophage_Alveolar", "cMonocyte", "ncMonocyte", "cDC1", "cDC2", "DC_Mature", "DC_Langerhans",
    "pDC", "Mast", "T", "T_Cytotoxic", "T_Regulatory", "NK", "ILC_A", "ILC_B", "B", "B_Plasma"),
    celltype = c(
    "AT1", "AT2", "Aberrant basaloid", "Basal", "Ciliated", "Secretory", "Goblet",
    "Airway rare (ionocyte/PNEC)", "Airway rare (ionocyte/PNEC)", "Mesothelial",
    rep("Vascular EC", 5), "Lymphatic EC",
    "Fibroblast", "Myofibroblast", "Pericyte", "Smooth muscle",
    "Macrophage", "Macrophage", "Monocyte", "Monocyte", "cDC", "cDC", "cDC", "cDC",
    "pDC", "Mast", "T cell", "T cell", "T cell", "NK/ILC", "NK/ILC", "NK/ILC", "B cell", "Plasma cell")),
  data.table(dataset = "GSE135893", label = c(
    "AT1", "AT2", "Transitional AT2", "KRT5-/KRT17+", "Basal", "Ciliated", "Differentiating Ciliated",
    "MUC5AC+ High", "MUC5B+", "SCGB3A2+", "SCGB3A2+ SCGB1A1+", "Proliferating Epithelial Cells",
    "Endothelial Cells", "Lymphatic Endothelial Cells",
    "Fibroblasts", "HAS1 High Fibroblasts", "PLIN2+ Fibroblasts", "Myofibroblasts", "Smooth Muscle Cells",
    "Mesothelial Cells",
    "Macrophages", "Proliferating Macrophages", "Monocytes", "cDCs", "pDCs", "Mast Cells",
    "T Cells", "Proliferating T Cells", "NK Cells", "B Cells", "Plasma Cells"),
    celltype = c(
    "AT1", "AT2", "AT2", "Aberrant basaloid", "Basal", "Ciliated", "Ciliated",
    "Goblet", "Goblet", "Secretory", "Secretory", "Proliferating epithelial",
    "Vascular EC", "Lymphatic EC",
    "Fibroblast", "Fibroblast", "Fibroblast", "Myofibroblast", "Smooth muscle", "Mesothelial",
    "Macrophage", "Macrophage", "Monocyte", "cDC", "pDC", "Mast",
    "T cell", "T cell", "NK/ILC", "B cell", "Plasma cell")),
  # GSE131907: looked up by Cell_subtype first
  data.table(dataset = "GSE131907", label = c(
    "AT1", "AT2", "Ciliated", "Club", "Malignant cells", "tS1", "tS2", "tS3",
    "EPCs", "Stalk-like ECs", "Tip-like ECs", "Tumor ECs", "Lymphatic ECs",
    "COL13A1+ matrix FBs", "COL14A1+ matrix FBs", "FB-like cells", "Myofibroblasts", "Pericytes",
    "Smooth muscle cells", "Mesothelial cells",
    "Alveolar Mac", "mo-Mac", "Pleural Mac", "Monocytes", "Activated DCs", "CD141+ DCs", "CD1c+ DCs",
    "CD163+CD14+ DCs", "CD207+CD1a+ LCs", "pDCs", "MAST",
    "CD4+ Th", "CD8 low T", "CD8+/CD4+ Mixed Th", "Cytotoxic CD8+ T", "Exhausted CD8+ T", "Exhausted Tfh",
    "Naive CD4+ T", "Naive CD8+ T", "Treg", "NK",
    "Follicular B cells", "GC B cells in the DZ", "GC B cells in the LZ", "GrB-secreting B cells", "MALT B cells",
    "Plasma cells"),
    celltype = c(
    "AT1", "AT2", "Ciliated", "Secretory", rep("Malignant", 4),
    rep("Vascular EC", 4), "Lymphatic EC",
    "Fibroblast", "Fibroblast", "Fibroblast", "Myofibroblast", "Pericyte", "Smooth muscle", "Mesothelial",
    "Macrophage", "Macrophage", "Macrophage", "Monocyte", rep("cDC", 5), "pDC", "Mast",
    rep("T cell", 9), "NK/ILC",
    rep("B cell", 5), "Plasma cell")))
# Where Cell_subtype of GSE131907 is NA or Undetermined, Cell_type is used; myeloid, epithelial and other cells that cannot be resolved to a specific type are Unassigned
FALLBACK_C <- c("T lymphocytes" = "T cell", "NK cells" = "NK/ILC", "B lymphocytes" = "B cell", "MAST cells" = "Mast")
if (!all(XWALK$celltype %in% CELLTYPES)) stop("Types in the crosswalk that are not in CELLTYPES: ",
                                              paste(setdiff(XWALK$celltype, CELLTYPES), collapse = ", "))
if (anyDuplicated(XWALK[, .(dataset, label)])) stop("Duplicated entries in the crosswalk")

mk[, author_key := fifelse(dataset == "GSE131907", author_subtype, author_celltype)]
mk[XWALK, celltype_author := i.celltype, on = .(dataset, author_key = label)]
c_fallback <- mk$dataset == "GSE131907" & is.na(mk$celltype_author) &
              (is.na(mk$author_subtype) | mk$author_subtype == "Undetermined")
mk[c_fallback, celltype_author := unname(FALLBACK_C[author_lineage])]
unmapped <- mk[is.na(celltype_author) & !(dataset == "GSE131907" & c_fallback)]
if (nrow(unmapped)) {
  print(unique(unmapped[, .(dataset, author_lineage, author_celltype, author_subtype)]))
  stop("The author labels above are not in the crosswalk; add them to XWALK")
}
mk[is.na(celltype_author), celltype_author := "Unassigned"]
xw_out <- mk[, .N, by = .(dataset, author_lineage, author_celltype, author_subtype, celltype_author)][
  order(dataset, celltype_author, -N)]
fwrite(xw_out, file.path(DIRS$tables, "22_crosswalk.csv"))
say("Cells per type after harmonisation of author labels (Unassigned = not classified by the authors):")
print(dcast(mk[, .N, by = .(celltype_author, dataset)], celltype_author ~ dataset, value.var = "N", fill = 0))

# ---------- (2) Neighbour check ----------
say(""); say("=== (2) Neighbour check in the Harmony space ===")
idx <- integ$knn$idx
if (nrow(idx) != nrow(mk) || !identical(rownames(idx), mk$cell)) stop("Cell order of the neighbour matrix differs from the metadata")
lev <- c(CELLTYPES, "Unassigned")
code <- match(mk$celltype_author, lev)
nb <- data.table(cell = rep(seq_len(nrow(idx)), ncol(idx) - 1L), lab = code[as.vector(idx[, -1L])])
nb <- nb[lab != length(lev)]                                     # only classified neighbours are counted
cnt <- nb[, .N, by = .(cell, lab)]
setorder(cnt, cell, -N, lab)
top <- cnt[, .(nb_lab = lab[1], nb_n = N[1], nb_tot = sum(N)), by = cell]
mk[, `:=`(nb_major = NA_character_, nb_share = NA_real_)]
mk[top$cell, `:=`(nb_major = lev[top$nb_lab], nb_share = top$nb_n / top$nb_tot)]
assigned <- mk$celltype_author != "Unassigned"
mk[, agree := celltype_author == nb_major]
agr_ds <- mk[assigned & !is.na(nb_major), .(cells = .N, agreement = mean(agree)), by = dataset]
agr_ct <- mk[assigned & !is.na(nb_major), .(cells = .N, agreement = mean(agree)), by = .(celltype_author, dataset)]
fwrite(rbind(agr_ds[, .(level = "dataset", celltype = "All", dataset, cells, agreement)],
             agr_ct[, .(level = "celltype", celltype = celltype_author, dataset, cells, agreement)]),
       file.path(DIRS$tables, "22_knn_agreement.csv"))
say(sprintf("  Agreement of labels of classified cells with the neighbour majority: %s", paste(sprintf("%s %.1f%%", agr_ds$dataset,
    100 * agr_ds$agreement), collapse = "; ")))
low <- agr_ct[cells >= 100 & agreement < 0.7][order(agreement)]
if (nrow(low)) {
  say("  Types with agreement below 70% (>= 100 cells):")
  print(low)
}
mk[, celltype := fifelse(assigned, celltype_author, fifelse(is.na(nb_major), "Unassigned", nb_major))]
say(sprintf("  %d cells not classified by the authors; %d assigned by neighbour majority, %d remain Unassigned",
            sum(!assigned), sum(!assigned & mk$celltype != "Unassigned"), sum(mk$celltype == "Unassigned")))
mk[, compartment := fifelse(celltype == "Unassigned", "Unassigned", unname(COMPARTMENT[celltype]))]

# ---------- (3) Cluster check ----------
say(""); say("=== (3) Majority type of each Leiden cluster at resolution 0.5 ===")
pur <- mk[, .N, by = .(cluster = leiden_0.5, celltype)][, share := N / sum(N), by = cluster]
pur <- pur[order(cluster, -N)][, .SD[1], by = cluster][, .(cluster, majority = celltype, share)]
pur[, n_cells := mk[, .N, by = leiden_0.5][match(pur$cluster, leiden_0.5)]$N]
setorder(pur, -n_cells)
fwrite(pur, file.path(DIRS$tables, "22_cluster_purity.csv"))
say(sprintf("  %d clusters; cell-weighted share of the majority type %.1f%%; %d clusters with a share < 60%% (%d cells in total)",
            nrow(pur), 100 * sum(pur$share * pur$n_cells) / sum(pur$n_cells),
            sum(pur$share < 0.6), sum(pur[share < 0.6]$n_cells)))
say(sprintf("  %d small clusters with < 100 cells, %d cells in total", sum(pur$n_cells < 100), sum(pur[n_cells < 100]$n_cells)))

# ---------- (4) Marker genes ----------
say(""); say("=== (4) Marker gene check ===")
MARKERS <- list(
  "AT1" = c("AGER", "RTKN2"), "AT2" = c("SFTPC", "LAMP3"), "Aberrant basaloid" = c("KRT17", "MMP7", "CDKN2A"),
  "Basal" = c("KRT5", "TP63"), "Ciliated" = c("FOXJ1", "CAPS"), "Secretory" = c("SCGB1A1", "SCGB3A2"),
  "Goblet" = c("MUC5B", "BPIFB1"), "Airway rare (ionocyte/PNEC)" = c("FOXI1", "ASCL1"),
  "Proliferating epithelial" = c("MKI67", "TOP2A"), "Malignant" = c("EPCAM", "CEACAM5"),
  "Vascular EC" = c("PECAM1", "VWF"), "Lymphatic EC" = c("CCL21", "PROX1"),
  "Fibroblast" = c("COL1A2", "DCN", "LUM"), "Myofibroblast" = c("ACTA2", "CTHRC1"),
  "Pericyte" = c("PDGFRB", "HIGD1B"), "Smooth muscle" = c("DES", "MYH11"), "Mesothelial" = c("MSLN", "UPK3B"),
  "Macrophage" = c("C1QA", "MARCO"), "Monocyte" = c("CD14", "FCN1"), "cDC" = c("CD1C", "CLEC9A"),
  "pDC" = c("LILRA4", "CLEC4C"), "Mast" = c("TPSAB1", "CPA3"), "T cell" = c("CD3E", "TRAC"),
  "NK/ILC" = c("NKG7", "GNLY"), "B cell" = c("MS4A1", "CD79A"), "Plasma cell" = c("JCHAIN", "MZB1"))
genes <- unique(unlist(MARKERS))
counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
miss <- setdiff(genes, rownames(counts))
if (length(miss)) stop("Marker genes not among the common genes: ", paste(miss, collapse = ", "))
keep_ct <- mk$celltype != "Unassigned"
mm <- counts[genes, mk$cell[keep_ct]]
mm <- log1p(multiply_cols(mm, 1e4 / mk$nCount[keep_ct]))
grp <- paste(mk$celltype[keep_ct], mk$dataset[keep_ct], sep = "|")
pb <- pseudobulk_matrix(mm, grp, method = c("mean", "nonzeros"), threads = N_CORES)
n_grp <- table(grp)[colnames(pb$mean)]
mexp <- data.table(gene = rep(rownames(pb$mean), ncol(pb$mean)),
                   group = rep(colnames(pb$mean), each = nrow(pb$mean)),
                   mean_logexp = as.vector(pb$mean),
                   pct = as.vector(sweep(pb$nonzeros, 2, as.numeric(n_grp), "/")))
mexp[, c("celltype", "dataset") := tstrsplit(group, "|", fixed = TRUE)]
mexp[, n_cells := as.integer(n_grp[group])]
fwrite(mexp[, .(celltype, dataset, n_cells, gene, mean_logexp, pct)], file.path(DIRS$tables, "22_marker_expression.csv"))
# whether each type's own markers are expressed in a larger fraction of that type than of every other type (by data set)
own <- rbindlist(lapply(names(MARKERS), function(ct) mexp[gene %in% MARKERS[[ct]], .(
  own_pct = mean(pct[celltype == ct]), other_max_pct = max(pct[celltype != ct & n_cells >= 50])),
  by = .(dataset, gene)][, celltype := ct]))
own <- own[is.finite(own_pct)]
say(sprintf("  Of %d (type x data set x marker) combinations, the fraction expressing was higher in that type than in all other types in %d (%.1f%%)",
            nrow(own), sum(own$own_pct > own$other_max_pct), 100 * mean(own$own_pct > own$other_max_pct)))

# ---------- (5) External reference check (CellTypist, HLCA model) ----------
say(""); say("=== (5) CellTypist Human Lung Cell Atlas model ===")
ct_model <- file.path(DIRS$tools, "celltypist", "Human_Lung_Atlas.pkl")
if (!file.exists(ct_model)) stop("Missing ", ct_model, "; run 07_download_extra.R first")
if (!file.exists(PYTHON_EXE)) stop("Missing Python environment: ", PYTHON_EXE)
py_ct <- file.path(PROJ_ROOT, "scripts", "python", "celltypist_predict.py")
wd <- file.path(DIRS$interim, "celltypist")
if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)
if (!dir.exists(wd)) stop("Failed to create directory: ", wd)
f_feat <- file.path(wd, "model_features.csv"); f_h5 <- file.path(wd, "expr_model_genes.h5ad"); f_lab <- file.path(wd, "labels.csv")
for (f in c(f_feat, f_h5, f_lab)) if (file.exists(f) && !file.remove(f)) stop("Cannot delete old file: ", f)
rc <- system2(PYTHON_EXE, c(shQuote(py_ct), "features", shQuote(ct_model), shQuote(f_feat)), stdout = "", stderr = "")
if (rc != 0) stop("celltypist_predict.py features returned ", rc)
feat <- intersect(fread(f_feat)$gene, rownames(counts))
say(sprintf("  Model genes present in these data: %d", length(feat)))
if (length(feat) < 1000L) stop("Too few genes shared with the model: ", length(feat))
t0 <- Sys.time()
xn <- log1p(multiply_cols(counts[feat, mk$cell], 1e4 / mk$nCount))      # scaled by the whole-transcriptome total, as CellTypist requires
write_matrix_anndata_hdf5(xn, f_h5)
rc <- system2(PYTHON_EXE, c(shQuote(py_ct), "predict", shQuote(ct_model), shQuote(f_h5), shQuote(f_lab)), stdout = "", stderr = "")
if (rc != 0) stop("celltypist_predict.py predict returned ", rc)
lab <- fread(f_lab)
if (!setequal(lab$cell, mk$cell) || anyDuplicated(lab$cell)) stop("Cells in the CellTypist output differ from the input")
mk[lab, `:=`(hlca_label = i.predicted_label, hlca_prob = i.max_prob), on = "cell"]
say(sprintf("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
agr <- mk[celltype != "Unassigned", .N, by = .(celltype, dataset, hlca_label)]
agr[, frac := N / sum(N), by = .(celltype, dataset)]
setorder(agr, celltype, dataset, -N)
fwrite(agr, file.path(DIRS$tables, "22_hlca_agreement.csv"))
top <- agr[, .SD[1], by = .(celltype, dataset)]
say("  Most frequent HLCA label and its share in each harmonised type (by data set):")
print(dcast(top[, .(celltype, dataset, txt = sprintf("%s (%.0f%%)", hlca_label, 100 * frac))], celltype ~ dataset, value.var = "txt"))

# ---------- Output ----------
comp <- mk[, .N, by = .(dataset, sample, donor, disease, diagnosis, control_type, celltype)]
fwrite(comp, file.path(DIRS$tables, "22_composition_by_sample.csv"))
saveRDS(mk, file.path(DIRS$interim, "sc_annotated.rds"))
say(""); say("Saved: ", file.path(DIRS$interim, "sc_annotated.rds"))
say("Cells per harmonised type:")
print(dcast(mk[, .N, by = .(celltype, dataset)], celltype ~ dataset, value.var = "N", fill = 0))

# ---------- Figures ----------
say(""); say("=== Figures ===")
set.seed(SEED)
pd <- mk[sample.int(.N)]
pd[, celltype := factor(celltype, c(CELLTYPES, "Unassigned"))]
ct_cols <- setNames(grDevices::hcl.colors(length(CELLTYPES), "Dynamic"), CELLTYPES)
ct_cols <- c(ct_cols, Unassigned = "grey80")
cent <- pd[celltype != "Unassigned", .(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)), by = celltype]
pa <- ggplot(pd, aes(UMAP_1, UMAP_2, colour = celltype)) +
  geom_point_big(size = 0.05, alpha = 0.5) +
  ggrepel::geom_text_repel(data = cent, aes(label = celltype), colour = "black", size = 2.6,
                           max.overlaps = 50, segment.size = 0.2, min.segment.length = 0) +
  scale_colour_manual(values = ct_cols, guide = "none") + coord_equal() +
  labs(title = "A  Harmonized cell types") + theme_paper() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
pb2 <- ggplot(pd, aes(UMAP_1, UMAP_2, colour = celltype)) +
  geom_point_big(size = 0.03, alpha = 0.4) +
  facet_wrap(~ disease, nrow = 2) +
  scale_colour_manual(values = ct_cols, guide = "none") + coord_equal() +
  labs(title = "B  By disease") + theme_paper() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
fig3 <- patchwork::wrap_plots(pa, pb2, ncol = 2, widths = c(1.15, 1))
save_fig(fig3, "fig3_sc_celltypes", width = 14, height = 7)

mexp[, gene := factor(gene, genes)]
mexp[, celltype := factor(celltype, rev(CELLTYPES))]
pm <- ggplot(mexp[n_cells >= 20], aes(gene, celltype)) +
  geom_point(aes(size = pct, colour = mean_logexp)) +
  facet_grid(. ~ dataset) +
  scale_size_area(max_size = 3, name = "Fraction\nexpressing", labels = scales::percent) +
  scale_colour_viridis_c(name = "Mean log\nexpression") +
  labs(x = NULL, y = NULL, title = "Canonical markers by harmonized cell type and dataset",
       caption = "Groups with fewer than 20 cells are not shown.") +
  theme_paper(base_size = 8) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5))
save_fig(pm, "figS_sc_markers", width = 16, height = 6.5)

log_stop()
