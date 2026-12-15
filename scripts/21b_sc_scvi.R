# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 21b: cellular layer -- route B: scVI integration, for 24 to test whether the SPP1+ state depends on the integration method
#
# Why scVI: in the scIB benchmark (Luecken 2022 Nat Methods) scVI is in the top tier for complex integration tasks;
#   Kedzierska 2025 Genome Biol showed that zero-shot embeddings of scGPT and Geneformer are worse than scVI and Harmony at batch integration and cell type separation.
#   The second integration route therefore uses scVI, which works differently from route A (Harmony) (deep generative model vs linear correction).
# Procedure: raw counts of all cells passing QC in 21 and of the 2,000 highly variable genes of 21 are written to h5ad and trained with scvi-tools
#   in the Python environment (batch = sample, see python/scvi_integrate.py); back in R, the neighbour graph (HNSW, k = 20, ef = 100) and UMAP
#   are built with the same parameters as in 21. scVI training on GPU is not bitwise reproducible (non-determinism of cuDNN); the random seed is fixed.
#
# Input: DIRS$interim/sc_integrated.rds (21), bpcells/lung_counts (20); PYTHON_EXE (00_config.R)
# Output: DIRS$interim/sc_scvi.rds   list(cell, latent, knn, umap)
# Environment: Windows + RStudio; training takes about 0.5-1.5 hours on a GPU with 4 GB memory.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "21b_sc_scvi"
log_start(SCRIPT_NAME)
for (p in c("data.table", "BPCells", "arrow", "uwot"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p)
suppressPackageStartupMessages({ library(data.table); library(BPCells) })
say_config()
if (!file.exists(PYTHON_EXE)) stop("Missing Python environment: ", PYTHON_EXE)
if (!"ef" %in% names(formals(BPCells::knn_hnsw))) stop("knn_hnsw of the installed BPCells has no ef argument; update BPCells")

integ <- readRDS(file.path(DIRS$interim, "sc_integrated.rds"))
mk <- integ$meta
counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
wd <- file.path(DIRS$interim, "scvi")
if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)
if (!dir.exists(wd)) stop("Failed to create directory: ", wd)
h5 <- file.path(wd, "hvg_counts.h5ad"); obs_csv <- file.path(wd, "obs.csv"); out_pq <- file.path(wd, "scvi_latent.parquet")
for (f in c(h5, out_pq)) if (file.exists(f) && !file.remove(f)) stop("Cannot delete old file: ", f)

say(sprintf("Writing raw counts of %d cells x %d highly variable genes", nrow(mk), length(integ$hvg)))
t0 <- Sys.time()
m <- counts[integ$hvg, mk$cell]
write_matrix_anndata_hdf5(m, h5)
fwrite(mk[, .(cell, sample)], obs_csv)
say(sprintf("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

say("Calling scvi-tools for training")
py <- file.path(PROJ_ROOT, "scripts", "python", "scvi_integrate.py")
rc <- system2(PYTHON_EXE, c(shQuote(py), shQuote(h5), shQuote(obs_csv), shQuote(out_pq), SEED), stdout = "", stderr = "")
if (rc != 0) stop("scvi_integrate.py returned ", rc, " (see the Python output above)")
z <- as.data.table(arrow::read_parquet(out_pq))
if (!identical(z$cell, mk$cell)) stop("Cell order of the scVI output differs from 21")
lat <- as.matrix(z[, -1]); rownames(lat) <- z$cell
say(sprintf("Latent space %d x %d", nrow(lat), ncol(lat)))

say("Neighbour graph and UMAP (same parameters as 21)")
t0 <- Sys.time()
knn <- knn_hnsw(lat, k = 20L, ef = 100L, threads = 1L, verbose = FALSE)
um <- uwot::umap(lat, nn_method = list(idx = knn$idx, dist = knn$dist), n_threads = N_CORES, min_dist = 0.3, seed = SEED,
                 verbose = FALSE)
dimnames(um) <- list(mk$cell, c("UMAP_1", "UMAP_2"))
say(sprintf("  %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(list(cell = mk$cell, latent = lat, knn = knn, umap = um), file.path(DIRS$interim, "sc_scvi.rds"))
say("Saved: ", file.path(DIRS$interim, "sc_scvi.rds"))
log_stop()
