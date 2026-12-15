# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 21: cellular layer -- uniform QC, doublet removal, normalisation, highly variable genes, PCA, Harmony integration, clustering and UMAP
#
# The whole workflow runs on BPCells on-disk matrices, without down-sampling and without reading the full matrix into memory:
#   (1) QC metrics: nCount, nFeature, mitochondrial fraction; thresholds from QC in 00_config.R (300-6,000 genes per cell, mitochondrial <= 20%);
#       cells labelled Multiplet by the GSE136831 authors, and cells labelled as quality outliers in their subclasses, are also removed:
#       Subclass_Cell_Identity containing "Outlier" (Outlier A-F), "MT-tRNAs" (abnormally high mitochondrial tRNA reads) or "HSPs"
#       (heat-shock protein stress signal). These are technical outlier groups explicitly marked by the authors; kept, they would form spurious states and mix into macrophage subsets.
#   (2) Doublets: scDblFinder per sample (not run for samples with < 200 cells; recorded as NA and kept)
#   (3) Normalisation: scaled to 10,000 per cell, then log1p
#   (4) Highly variable genes: within each data set, 20 bins by mean, top 2,000 by dispersion z score within bins; when combining the three,
#       ranked by "number of data sets selecting the gene, then median rank" and top 2,000 taken (the rule of Seurat SelectIntegrationFeatures); mitochondrial and ribosomal protein genes excluded
#   (5) PCA: highly variable genes z-standardised over all cells, 50 components by BPCells::svds
#   (6) Harmony: sample (library) as batch variable
#   (7) Neighbour graph (HNSW, k = 20, search width ef = 100; neighbour recall is low with the BPCells default ef = 10) -> SNN ->
#       Leiden (iterated to convergence, n_iterations = -1; igraph iterates only twice by default), resolutions 0.2 / 0.5 / 1.0; UMAP reuses the same neighbour graph
#
# Input: DIRS$interim/bpcells/lung_counts/, DIRS$interim/sc_meta_raw.rds (20_sc_import.R)
# Output:
#   DIRS$interim/sc_meta_qc.rds            QC metrics, doublet calls and pass/fail of all cells
#   DIRS$interim/sc_integrated.rds         cells passing QC: metadata, highly variable genes, PCA, Harmony, UMAP, clusters
#   DIRS$tables/21_qc_by_sample.csv        QC summary per sample
#   DIRS$tables/21_qc_summary.csv          cells by data set x disease after each QC step
#   DIRS$figures/figS_sc_qc.(png|pdf), fig3_sc_umap_overview.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project), about 2-3 hours (mainly scDblFinder and UMAP).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "21_sc_qc_integrate"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(BPCells)
  library(SingleCellExperiment); library(scDblFinder); library(harmony); library(uwot)
})
say_config()
set.seed(SEED)

N_HVG        <- 2000L
N_PC         <- 50L
K_NN         <- 20L
HNSW_EF      <- 100L
AUTHOR_FLAG  <- "Outlier|MT-tRNAs|HSPs"      # technical outlier groups marked by the authors in Subclass_Cell_Identity of GSE136831
RESOLUTIONS  <- c(0.2, 0.5, 1.0)
MIN_CELLS_DBL <- 200L

counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
meta   <- readRDS(file.path(DIRS$interim, "sc_meta_raw.rds"))
if (!identical(colnames(counts), meta$cell)) stop("Column names of the count matrix differ from the metadata")
say(sprintf("Read: %d genes x %d cells, %d samples", nrow(counts), ncol(counts), uniqueN(meta$sample)))

# The authors' lineage labels are mapped to four main lineages (only for plots and checks, not used for any filtering; except Multiplet).
# Values present (checked 2026-10-26): GSE136831 Myeloid/Lymphoid/Epithelial/Stromal/Endothelial/Multiplet;
# GSE135893 Immune/Epithelial/Endothelial/Mesenchymal; GSE131907 lung samples T/B lymphocytes, NK cells,
# Myeloid cells, MAST cells, Epithelial cells, Fibroblasts, Endothelial cells, Undetermined (67 cells, kept)
unify_lineage <- function(x) {
  lx <- tolower(x)
  out <- fcase(grepl("multiplet", lx), "Multiplet",
               grepl("undetermined", lx), "Undetermined",
               grepl("epith", lx), "Epithelial",
               grepl("endoth", lx), "Endothelial",
               grepl("stromal|mesench|fibro", lx), "Stromal",
               grepl("myeloid|lymph|immune|nk|mast|t cell|b cell", lx), "Immune",
               default = NA_character_)
  if (anyNA(out)) stop("The following author lineage labels could not be mapped; add them to unify_lineage: ",
                       paste(unique(x[is.na(out)]), collapse = ", "))
  out
}
meta[, lineage_author := unify_lineage(author_lineage)]
say("Mapping of author lineage labels:")
print(unique(meta[, .(dataset, author_lineage, lineage_author)])[order(dataset, lineage_author)])

# ---------- (1) QC metrics ----------
say(""); say("=== (1) QC metrics ===")
mt_genes <- grep("^MT-", rownames(counts), value = TRUE)
say("Mitochondrial genes (among common genes): ", length(mt_genes), "")
if (length(mt_genes) < 10L) stop("Too few mitochondrial genes among common genes (", length(mt_genes), "); the mitochondrial fraction cannot be computed")
t0 <- Sys.time()
meta[, nCount := colSums(counts)]
meta[, nFeature := colSums(binarize(counts, threshold = 0))]
meta[, pct_mt := 100 * colSums(counts[mt_genes, ]) / pmax(nCount, 1)]
say(sprintf("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
meta[, author_flagged := dataset == "GSE136831" & !is.na(author_subtype) & grepl(AUTHOR_FLAG, author_subtype)]
say("  Outlier cells marked by the GSE136831 authors (by subclass):")
print(meta[author_flagged == TRUE, .N, by = .(author_subtype)][order(-N)])
say(sprintf("  %d in total", sum(meta$author_flagged)))
meta[, qc_pass := nFeature >= QC$min_genes & nFeature <= QC$max_genes & pct_mt <= QC$max_mt_pct &
                  lineage_author != "Multiplet" & !author_flagged]
say(sprintf("  Passing basic QC: %d / %d (%.1f%%)", sum(meta$qc_pass), nrow(meta), 100 * mean(meta$qc_pass)))

# ---------- (2) Doublets ----------
say(""); say("=== (2) scDblFinder per sample ===")
meta[, `:=`(dbl_score = NA_real_, dbl_class = NA_character_)]
samples <- meta[qc_pass == TRUE, .N, by = sample][order(sample)]
t0 <- Sys.time()
for (i in seq_len(nrow(samples))) {
  s <- samples$sample[i]
  idx <- which(meta$sample == s & meta$qc_pass)
  if (length(idx) < MIN_CELLS_DBL) next
  m <- as(counts[, meta$cell[idx]], "dgCMatrix")
  m <- m[Matrix::rowSums(m) > 0, , drop = FALSE]
  sce <- SingleCellExperiment(assays = list(counts = m))
  set.seed(SEED + i)
  sce <- scDblFinder(sce, verbose = FALSE)
  meta[idx, `:=`(dbl_score = sce$scDblFinder.score, dbl_class = as.character(sce$scDblFinder.class))]
  if (i %% 20L == 0L) say(sprintf("  %d / %d samples, %.1f min", i, nrow(samples),
                                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
n_skip <- samples[N < MIN_CELLS_DBL, .N]
say(sprintf("  Done: run on %d samples, %d samples with < %d cells not run; %d cells called doublets",
            nrow(samples) - n_skip, n_skip, MIN_CELLS_DBL, sum(meta$dbl_class == "doublet", na.rm = TRUE)))
meta[, keep := qc_pass & (is.na(dbl_class) | dbl_class == "singlet")]
saveRDS(meta, file.path(DIRS$interim, "sc_meta_qc.rds"))

qc_samp <- meta[, .(cells_in = .N, median_nCount = median(nCount), median_nFeature = median(nFeature),
                    median_pct_mt = median(pct_mt), pass_qc = sum(qc_pass),
                    doublets = sum(dbl_class == "doublet", na.rm = TRUE), kept = sum(keep)),
                by = .(dataset, sample, donor, disease, diagnosis)]
fwrite(qc_samp, file.path(DIRS$tables, "21_qc_by_sample.csv"))
qc_sum <- meta[, .(cells_in = .N, author_flagged = sum(author_flagged), pass_qc = sum(qc_pass), kept = sum(keep),
                   samples_kept = uniqueN(sample[keep]), donors_kept = uniqueN(donor[keep])),
               by = .(dataset, disease)][order(dataset, disease)]
fwrite(qc_sum, file.path(DIRS$tables, "21_qc_summary.csv"))
print(qc_sum)

pq <- function(v, lab, cut) {
  ggplot(meta, aes(dataset, .data[[v]], fill = dataset)) +
    geom_violin(scale = "width", linewidth = 0.2, alpha = 0.8) +
    { if (!is.null(cut)) geom_hline(yintercept = cut, linetype = 2, linewidth = 0.3, colour = "red3") } +
    scale_y_log10() + scale_fill_manual(values = PAL[1:3], guide = "none") +
    labs(x = NULL, y = lab) + theme_paper()
}
figS <- patchwork::wrap_plots(pq("nCount", "UMI per cell", NULL),
                              pq("nFeature", "Genes per cell", c(QC$min_genes, QC$max_genes)),
                              ggplot(meta, aes(dataset, pct_mt + 0.01, fill = dataset)) +
                                geom_violin(scale = "width", linewidth = 0.2, alpha = 0.8) +
                                geom_hline(yintercept = QC$max_mt_pct, linetype = 2, linewidth = 0.3, colour = "red3") +
                                scale_y_log10() + scale_fill_manual(values = PAL[1:3], guide = "none") +
                                labs(x = NULL, y = "Mitochondrial UMI, % (log scale)") + theme_paper(),
                              nrow = 1) +
  patchwork::plot_annotation(title = "Single-cell quality control", theme = theme_paper())
save_fig(figS, "figS_sc_qc", width = 11, height = 3.8)

# ---------- (3)(4) Normalisation and highly variable genes ----------
say(""); say("=== (3)(4) Normalisation and highly variable genes ===")
mk <- meta[keep == TRUE]
cnt <- counts[, mk$cell]
gene_ok <- rowSums(binarize(cnt, threshold = 0)) >= QC$min_cells_per_gene
say(sprintf("  Genes detected in >= %d cells: %d / %d", QC$min_cells_per_gene, sum(gene_ok), length(gene_ok)))
cnt <- cnt[gene_ok, ]
norm <- log1p(multiply_cols(cnt, 1e4 / mk$nCount))

hvg_rank <- list()
excl <- grepl("^MT-|^RPL[0-9]|^RPS[0-9]", rownames(norm))
for (ds in unique(mk$dataset)) {
  st <- matrix_stats(norm[, mk$dataset == ds], row_stats = "variance", threads = N_CORES)$row_stats
  mu <- st["mean", ]; vr <- st["variance", ]
  ok <- mu > 0 & !excl
  disp <- log(vr[ok] / mu[ok])
  bins <- cut(mu[ok], breaks = 20)
  z <- ave(disp, bins, FUN = function(x) if (length(x) > 1 && sd(x) > 0) (x - mean(x)) / sd(x) else 0)
  r <- rank(-z, ties.method = "first")
  hvg_rank[[ds]] <- data.table(gene = names(z), rank = r, dataset = ds)
}
hr <- rbindlist(hvg_rank)
hr[, hvg := rank <= N_HVG]
sel <- hr[, .(n_ds = sum(hvg), med_rank = median(rank)), by = gene][order(-n_ds, med_rank)]
hvg <- head(sel$gene, N_HVG)
say(sprintf("  %d highly variable genes; selected in 3 / 2 / 1 data sets: %d / %d / %d",
            length(hvg), sum(sel[gene %in% hvg]$n_ds == 3), sum(sel[gene %in% hvg]$n_ds == 2),
            sum(sel[gene %in% hvg]$n_ds == 1)))

# ---------- (5) PCA ----------
say(""); say("=== (5) PCA (BPCells::svds) ===")
t0 <- Sys.time()
nh <- write_matrix_memory(norm[hvg, ], compress = FALSE)
st <- matrix_stats(nh, row_stats = "variance", threads = N_CORES)$row_stats
nz <- (nh - st["mean", ]) / sqrt(st["variance", ])
sv <- svds(nz, k = N_PC, threads = N_CORES)
pca <- multiply_cols(sv$v, sv$d)
dimnames(pca) <- list(mk$cell, paste0("PC", seq_len(N_PC)))
var_expl <- sv$d^2 / (ncol(nh) - 1) / length(hvg)   # after z standardisation each gene has variance 1, total variance = number of highly variable genes
say(sprintf("  %.1f min; the first %d components explain %.1f%% of the total variance of the highly variable genes", as.numeric(difftime(Sys.time(), t0, units = "mins")),
            N_PC, 100 * sum(var_expl)))
rm(nh, nz); invisible(gc())

# ---------- (6) Harmony ----------
say(""); say("=== (6) Harmony (batch = sample) ===")
t0 <- Sys.time()
harm <- harmony::RunHarmony(pca, meta_data = as.data.frame(mk[, .(sample)]), vars_use = "sample",
                            ncores = N_CORES, verbose = FALSE)
if (!identical(dim(harm), dim(pca))) harm <- t(harm)
dimnames(harm) <- list(mk$cell, paste0("harmony_", seq_len(N_PC)))
say(sprintf("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---------- (7) Neighbour graph, clustering, UMAP ----------
say(""); say("=== (7) Neighbour graph, Leiden, UMAP ===")
t0 <- Sys.time()
# Multithreaded HNSW search is non-deterministic (stated in the BPCells documentation); only a single thread is reproducible run to run; a few extra minutes buy reproducibility
knn <- knn_hnsw(harm, k = K_NN, ef = HNSW_EF, threads = 1L, verbose = FALSE)
# BPCells::cluster_graph_leiden is not used: it builds the graph via igraph::graph_from_adjacency_matrix(mode = "lower"),
# which creates an n x n upper.tri logical matrix for sparse input (about 888 GB for 488,000 cells) and runs out of memory.
# Here the graph is built directly from the SNN edge list: BPCells returns the lower triangle with one edge per pair of cells, giving exactly the same graph
# (edge counts, weights and Leiden results checked one by one on simulated data).
snn <- knn_to_snn_graph(knn, return_type = "list")
g_snn <- igraph::make_graph(as.vector(rbind(snn$i + 1L, snn$j + 1L)), n = snn$dim, directed = FALSE)
igraph::E(g_snn)$weight <- snn$weight
say(sprintf("  SNN graph: %d cells, %d edges", igraph::vcount(g_snn), igraph::ecount(g_snn)))
res_arg <- if ("resolution" %in% names(formals(igraph::cluster_leiden))) "resolution" else "resolution_parameter"
leiden_at <- function(r) {
  set.seed(SEED)
  a <- list(g_snn, objective_function = "modularity", n_iterations = -1); a[[res_arg]] <- r
  as.character(igraph::membership(do.call(igraph::cluster_leiden, a)))
}
clus <- sapply(RESOLUTIONS, leiden_at)
colnames(clus) <- paste0("leiden_", RESOLUTIONS)
for (j in seq_along(RESOLUTIONS)) say(sprintf("  resolution %.1f: %d clusters", RESOLUTIONS[j], length(unique(clus[, j]))))
um <- uwot::umap(harm, nn_method = list(idx = knn$idx, dist = knn$dist), n_threads = N_CORES,
                 min_dist = 0.3, seed = SEED, verbose = FALSE)
dimnames(um) <- list(mk$cell, c("UMAP_1", "UMAP_2"))
say(sprintf("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
mk <- cbind(mk, as.data.table(clus), as.data.table(um))

saveRDS(list(meta = mk, hvg = hvg, genes_kept = rownames(cnt), pca = pca, harmony = harm,
             var_explained = var_expl, knn = knn, resolutions = RESOLUTIONS),
        file.path(DIRS$interim, "sc_integrated.rds"))
say("  Saved: ", file.path(DIRS$interim, "sc_integrated.rds"))

# ---------- Figures ----------
say(""); say("=== Figures ===")
set.seed(SEED)
pd <- mk[sample.int(.N)]                      # random drawing order, so that groups drawn later do not cover earlier ones
pu <- function(col, title, pal = NULL) {
  p <- ggplot(pd, aes(UMAP_1, UMAP_2, colour = .data[[col]])) +
    geom_point_big(size = 0.05, alpha = 0.5) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(title = title, colour = NULL) + coord_equal() + theme_paper() +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal)
  p
}
fig3 <- patchwork::wrap_plots(
  pu("dataset", "A  Dataset", PAL[1:3]),
  pu("disease", "B  Disease", c(Control = PAL[8], IPF = PAL[2], COPD = PAL[5], OtherILD = PAL[4], LUAD = PAL[1])),
  pu("lineage_author", "C  Author lineage", c(Epithelial = PAL[2], Endothelial = PAL[3], Stromal = PAL[5],
                                              Immune = PAL[1], Undetermined = PAL[8])),
  pu("leiden_0.2", "D  Leiden clusters (resolution 0.2)"),
  ncol = 2)
save_fig(fig3, "fig3_sc_umap_overview", width = 12, height = 11)

log_stop()
