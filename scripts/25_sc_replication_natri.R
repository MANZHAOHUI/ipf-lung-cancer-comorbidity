# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 25: cellular layer -- replication of SPP1+ macrophages in an independent IPF cohort (Natri 2024, GSE227136)
#
# Question: is the SPP1+ macrophage state expanded in IPF relative to controls in the discovery cohorts (GSE136831, GSE135893) also expanded in an independent cohort
#           with donor-level annotation of the degree of fibrosis? Within the same IPF lung, is it more abundant in more fibrotic regions?
#
# Cohort: GSE227136 (Natri 2024 Nat Genet; explanted and control lungs from Vanderbilt and the Translational Genomics Research Institute),
#   127 libraries, 91 donors (checked in the series matrix: 42 controls, 28 IPF, 21 other ILD); ILD lungs are mostly sampled in two places,
#   "more fibrotic (More_fibrotic, MF)" and "less fibrotic (Less_fibrotic, LF)".
#   Donors whose names also occur in the discovery cohorts (earlier samples of the same centre) are removed: normalised donor IDs (upper case, non-alphanumerics removed, leading zeros of numbers removed)
#   are compared with the donors of the discovery cohorts of 20; the list of removed donors is written to the log and a table.
#
# Cell annotation (label transfer): a CellTypist model (Dominguez Conde 2022 Science; mini-batch SGD logistic regression, balanced by type, two rounds of feature selection)
#   is trained on the harmonised cell types of the discovery cohorts (22, cells of the SPP1+ state as a separate "SPP1+ macrophage" class, malignant and unannotated cells excluded),
#   then predicts every cell of this cohort. Training set: at most 2,000 cells per type (random, fixed seed);
#   genes = the 2,000 highly variable genes of 21 ∪ all state marker genes of 23 ∩ genes of this cohort, without mitochondrial, ribosomal protein, haemoglobin and
#   lung ambient RNA genes (as in 23); expression = log1p(scaled to 10,000 per cell over all common genes).
#   Transfer accuracy (pre-specified check): trained on GSE136831 and GSE131907 only, predicting all cells of GSE135893; precision and recall of the SPP1+ label
#   and the Spearman correlation of donor-level SPP1+ proportions (predicted vs original label) are reported; the final model is trained on all three data sets.
#
# QC as in 21: 300-6,000 genes per cell, mitochondrial <= 20%; scDblFinder per library (>= 200 cells).
#   Genes are matched by Ensembl ID through the gene table of 20 (GSE136831) to the harmonised symbols of the discovery cohorts, keeping only their common genes;
#   nCount is computed over these genes, consistent with the normalisation of the discovery cohorts.
#
# Tests (pre-specified):
#   Primary: IPF vs control, unit = donor (counts of a donor's libraries summed); SPP1+ cells as a share of the myeloid lineage (macrophages, monocytes, cDC, including SPP1+),
#         linear model of the empirical logit (0.5 added to counts), the same method as the denominator analysis in 23; difference, 95% CI and P reported.
#         Criterion for successful replication: difference > 0 and P < 0.05 (both IPF contrasts of the discovery cohorts showed expansion).
#   Secondary: (1) as above with age and sex as covariates (complete cases); (2) MF libraries only and LF libraries only, each against controls;
#         (3) paired comparison of MF vs LF within the same IPF donor (donor fixed effects); the same paired comparison in all ILD donors as sensitivity analysis;
#         (4) all cells as denominator; (5) UCell score of the top 30 marker genes of the SPP1+ state (donor mean over myeloid cells), IPF vs control.
#   At least 20 cells per unit for each myeloid denominator (as in 23).
#
# Input: DIRS$raw/GSE227136/mtx/ (barcodes / features / matrix per library unpacked by 07), GSE227136_series_matrix.txt.gz;
#       in DIRS$interim sc_meta_raw.rds (20), sc_integrated.rds (21), sc_annotated.rds (22), sc_states_*.rds (23),
#       bpcells/lung_counts (20); in DIRS$tables 20_gene_map.csv, 23_spp1_state.csv, 23_state_markers.csv; PYTHON_EXE
# Output:
#   DIRS$interim/bpcells/natri_counts/, DIRS$interim/natri_cells.rds   cells passing QC (counts and metadata, predicted labels)
#   DIRS$tables/25_samples.csv            library and donor information, reasons for exclusion, cells per library
#   DIRS$tables/25_transfer_check.csv     label transfer check (GSE135893 held out)
#   DIRS$tables/25_label_counts.csv       cells per predicted label in this cohort (by diagnosis and sampling site)
#   DIRS$tables/25_replication.csv        all pre-specified comparisons
#   DIRS$figures/figS_replication_natri.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project). About 2-3 hours (reading and scDblFinder about 1 hour, two model trainings of 10-20 minutes each).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "25_sc_replication_natri"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "BPCells", "SingleCellExperiment", "scDblFinder", "UCell", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells)
  library(SingleCellExperiment); library(scDblFinder) })
say_config()
set.seed(SEED)

SPP1_LABEL     <- "SPP1+ macrophage"
MYELOID        <- c("Macrophage", "Monocyte", "cDC", SPP1_LABEL)      # the same myeloid lineage as in 23, plus the SPP1+ label
MIN_CELLS_UNIT <- 20L
MIN_CELLS_DBL  <- 200L
N_TRAIN_MAX    <- 2000L
AMBIENT <- c("SFTPC", "SFTPB", "SFTPA1", "SFTPA2", "SFTPD", "SCGB1A1", "SCGB3A1", "SCGB3A2", "HBB", "HBA1", "HBA2")
drop_gene <- function(g) grepl("^MT-|^RPL[0-9]|^RPS[0-9]|^RPLP[0-2]$", g) | grepl("^HB[ABDEGMQZ][0-9]*$", g) | g %in% AMBIENT

mtx_dir <- file.path(DIRS$raw, "GSE227136", "mtx")
f_sm <- file.path(DIRS$raw, "GSE227136", "GSE227136_series_matrix.txt.gz")
py_tr <- file.path(PROJ_ROOT, "scripts", "python", "celltypist_train.py")
py_ct <- file.path(PROJ_ROOT, "scripts", "python", "celltypist_predict.py")
need <- c(f_sm, py_tr, py_ct, PYTHON_EXE,
          file.path(DIRS$interim, c("sc_meta_raw.rds", "sc_integrated.rds", "sc_annotated.rds", "sc_states_Myeloid.rds", "sc_states_Stromal.rds")),
          file.path(DIRS$tables, c("20_gene_map.csv", "23_spp1_state.csv", "23_state_markers.csv")))
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing input:\n", paste(miss, collapse = "\n"))
if (!dir.exists(mtx_dir)) stop("Missing ", mtx_dir, "; run 07_download_extra.R first")
wd <- file.path(DIRS$interim, "natri25")
if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)
if (!dir.exists(wd)) stop("Failed to create directory: ", wd)

# ---------- (1) Sample table ----------
say("=== (1) Sample table (series matrix) ===")
sm <- readLines(gzfile(f_sm), encoding = "UTF-8")
field <- function(key) lapply(grep(paste0("^", key, "\t"), sm, value = TRUE), function(x) gsub('^"|"$', "", strsplit(x, "\t")[[1]][-1]))
gsm <- field("!Sample_geo_accession")[[1]]; title <- field("!Sample_title")[[1]]
ch <- field("!Sample_characteristics_ch1")
char_of <- function(prefix) {
  out <- rep(NA_character_, length(gsm))
  for (r in ch) { hit <- startsWith(r, prefix); out[hit] <- sub("^[^:]*: ?", "", r[hit]) }
  out
}
smp <- data.table(gsm, title, diagnosis = char_of("disease state"), tissue = char_of("tissue type"), age = char_of("age"),
                  sex = char_of("Sex"), smoking = char_of("tobacco"), ethnicity = char_of("self-reported ethnicity"))
smp[, donor := sub("^([A-Za-z]+[0-9]+).*$", "\\1", title)]          # titles look like VUILD96-LF, THD0010, VUHD073-Control (F01495)
smp[, age := suppressWarnings(as.numeric(age))]
smp[sex %in% c("Unknown", "NA", ""), sex := NA]
say(sprintf("  %d libraries, %d donors", nrow(smp), uniqueN(smp$donor)))
print(smp[, .(libraries = .N, donors = uniqueN(donor)), by = .(diagnosis, tissue)][order(diagnosis, tissue)])

# Donors whose names also occur in the discovery cohorts
norm_id <- function(x) { x <- gsub("[^A-Z0-9]", "", toupper(x)); sub("^([A-Z]+)0*([0-9]+)$", "\\1\\2", x) }
disc <- unique(readRDS(file.path(DIRS$interim, "sc_meta_raw.rds"))[, .(dataset, donor)])
smp[, overlap_discovery := norm_id(donor) %in% norm_id(disc$donor)]
ov <- unique(smp[overlap_discovery == TRUE, donor])
say("  Donors removed because their names occur in the discovery cohorts: ", if (length(ov)) paste(ov, collapse = ", ") else "none")
for (d in ov) say("    ", d, " ↔ ", paste(disc[norm_id(donor) == norm_id(d), paste(dataset, donor)], collapse = "; "))

# Library files (file names start with the GSM accession)
fl <- list.files(mtx_dir, recursive = TRUE, full.names = TRUE)
pick <- function(g, pat) { x <- fl[startsWith(basename(fl), paste0(g, "_")) & grepl(pat, basename(fl))]; if (length(x) == 1L) x else NA_character_ }
smp[, `:=`(f_bc = vapply(gsm, pick, "", pat = "barcodes\\.tsv\\.gz$"), f_ft = vapply(gsm, pick, "", pat = "(features|genes)\\.tsv\\.gz$"),
           f_mx = vapply(gsm, pick, "", pat = "matrix\\.mtx\\.gz$"))]
if (smp[is.na(f_bc) | is.na(f_ft) | is.na(f_mx), .N]) stop("barcodes / features / matrix incomplete or not unique for the following libraries: ",
                                                        paste(smp[is.na(f_bc) | is.na(f_ft) | is.na(f_mx), gsm], collapse = ", "))

# ---------- (2) Reading, gene matching, QC, doublet removal ----------
say(""); say("=== (2) Reading and QC by library ===")
ref_counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
ref_genes <- rownames(ref_counts)
gm <- fread(file.path(DIRS$tables, "20_gene_map.csv"))
by_ens <- unique(gm[dataset == "GSE136831", .(key = sub("\\.\\d+$", "", original), symbol)])
by_sym <- unique(gm[dataset == "GSE135893", .(key = original, symbol)])
mt_genes <- grep("^MT-", ref_genes, value = TRUE)
bp_tmp <- file.path(wd, "lib"); if (dir.exists(bp_tmp)) unlink(bp_tmp, recursive = TRUE)
dir.create(bp_tmp, recursive = TRUE); if (!dir.exists(bp_tmp)) stop("Failed to create directory: ", bp_tmp)
lib_meta <- list(); lib_dirs <- character(0); map_log <- list()
t0 <- Sys.time()
for (i in seq_len(nrow(smp))) {
  s <- smp[i]
  if (s$overlap_discovery) next
  m <- as(Matrix::readMM(s$f_mx), "CsparseMatrix")
  ft <- fread(s$f_ft, header = FALSE); bc <- fread(s$f_bc, header = FALSE)$V1
  if (nrow(ft) != nrow(m) || length(bc) != ncol(m)) stop(s$gsm, ": matrix dimensions do not match features / barcodes")
  ens <- grepl("^ENSG", ft$V1[1])
  key <- if (ens) sub("\\.\\d+$", "", ft$V1) else ft$V1
  sym <- (if (ens) by_ens else by_sym)$symbol[match(key, (if (ens) by_ens else by_sym)$key)]
  keep_g <- !is.na(sym) & sym %in% ref_genes
  # rows with the same symbol are summed; rows ordered as the genes of the discovery cohorts (genes absent from this cohort are 0)
  agg <- sparseMatrix(i = match(sym[keep_g], ref_genes), j = which(keep_g), x = 1, dims = c(length(ref_genes), nrow(m)))
  m <- agg %*% m
  dimnames(m) <- list(ref_genes, paste0("N_", s$gsm, "_", bc))
  map_log[[s$gsm]] <- data.table(gsm = s$gsm, id_type = if (ens) "Ensembl" else "symbol", n_features = nrow(ft),
                                 n_mapped = sum(keep_g), n_ref_genes_present = uniqueN(sym[keep_g]))
  nc <- Matrix::colSums(m); nf <- Matrix::colSums(m > 0); mt <- 100 * Matrix::colSums(m[mt_genes, , drop = FALSE]) / pmax(nc, 1)
  qc <- nf >= QC$min_genes & nf <= QC$max_genes & mt <= QC$max_mt_pct
  dbl <- rep(NA_character_, ncol(m))
  if (sum(qc) >= MIN_CELLS_DBL) {
    mm <- m[, qc]; mm <- mm[Matrix::rowSums(mm) > 0, , drop = FALSE]
    set.seed(SEED + i)
    sce <- scDblFinder(SingleCellExperiment(assays = list(counts = mm)), verbose = FALSE)
    dbl[qc] <- as.character(sce$scDblFinder.class)
  }
  keep <- qc & (is.na(dbl) | dbl == "singlet")
  lib_meta[[s$gsm]] <- data.table(cell = colnames(m)[keep], gsm = s$gsm, nCount = nc[keep], nFeature = nf[keep], pct_mt = mt[keep])
  smp[i, `:=`(n_raw = ncol(m), n_qc = sum(qc), n_doublet = sum(dbl == "doublet", na.rm = TRUE), n_kept = sum(keep))]
  d <- file.path(bp_tmp, s$gsm)
  write_matrix_dir(convert_matrix_type(m[, keep, drop = FALSE], "uint32_t"), d)
  lib_dirs <- c(lib_dirs, d)
  if (i %% 10L == 0L) say(sprintf("  %d / %d libraries, %.1f min", i, nrow(smp), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
map_log <- rbindlist(map_log)
say(sprintf("  Gene matching: feature ID type %s; median per library of common genes of the discovery cohorts matched %d / %d",
            paste(unique(map_log$id_type), collapse = "/"), as.integer(median(map_log$n_ref_genes_present)), length(ref_genes)))
nm <- rbindlist(lib_meta)
out_bp <- file.path(DIRS$interim, "bpcells", "natri_counts")
if (dir.exists(out_bp)) unlink(out_bp, recursive = TRUE)
counts <- write_matrix_dir(do.call(cbind, lapply(lib_dirs, open_matrix_dir)), out_bp)
unlink(bp_tmp, recursive = TRUE)
if (!identical(colnames(counts), nm$cell)) stop("Cell order of the merged matrix differs from the metadata")
nm <- merge(nm, smp[, .(gsm, title, donor, diagnosis, tissue, age, sex, smoking, ethnicity)], by = "gsm", sort = FALSE)
if (!identical(nm$cell, colnames(counts))) stop("Cell order changed after merging the metadata")
say(sprintf("  Passing QC and doublet removal: %s cells, %d libraries; %.1f min", format(nrow(nm), big.mark = ","), uniqueN(nm$gsm),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---------- (3) Label transfer model ----------
say(""); say("=== (3) CellTypist label transfer ===")
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state
if (length(SPP1_STATE) != 1L) stop("23_spp1_state.csv should have exactly one row")
mk <- as.data.table(readRDS(file.path(DIRS$interim, "sc_annotated.rds")))
st <- rbindlist(lapply(c("Myeloid", "Stromal"), function(ln) as.data.table(readRDS(file.path(DIRS$interim, sprintf("sc_states_%s.rds", ln)))$meta)[, .(cell, state)]))
mk[st, state := i.state, on = "cell"]
mk[, label := fifelse(!is.na(state) & state == SPP1_STATE, SPP1_LABEL, celltype)]
mk <- mk[!label %in% c("Unassigned", "Malignant")]
marks <- fread(file.path(DIRS$tables, "23_state_markers.csv"))
spp1_markers <- marks[state == SPP1_STATE, gene]
genes_tr <- union(readRDS(file.path(DIRS$interim, "sc_integrated.rds"))$hvg, marks$gene)
present <- rownames(counts)[rowSums(counts) > 0]
genes_tr <- setdiff(intersect(genes_tr, present), genes_tr[drop_gene(genes_tr)])
say(sprintf("  %d training genes; %d reference labels", length(genes_tr), uniqueN(mk$label)))

set.seed(SEED)
mk[, rnd := runif(.N)]
draw <- function(d) { setorder(d, label, rnd); d[, head(.SD, N_TRAIN_MAX), by = label] }
write_expr <- function(cnt, cells, ncount, genes, f) {
  if (file.exists(f) && !file.remove(f)) stop("Cannot delete old file: ", f)
  write_matrix_anndata_hdf5(log1p(multiply_cols(cnt[genes, cells], 1e4 / ncount)), f)
}
run_py <- function(args, what) {
  rc <- system2(PYTHON_EXE, args, stdout = "", stderr = "")
  if (rc != 0) stop(what, " returned ", rc, " (see the Python output above)")
}
train_model <- function(tr, tag) {
  f_h5 <- file.path(wd, paste0("train_", tag, ".h5ad")); f_lab <- file.path(wd, paste0("train_", tag, "_labels.csv"))
  f_pkl <- file.path(wd, paste0("model_", tag, ".pkl"))
  write_expr(ref_counts, tr$cell, tr$nCount, genes_tr, f_h5)
  fwrite(tr[, .(cell, label)], f_lab)
  if (file.exists(f_pkl) && !file.remove(f_pkl)) stop("Cannot delete old model: ", f_pkl)
  run_py(c(shQuote(py_tr), shQuote(f_h5), shQuote(f_lab), shQuote(f_pkl), SEED), "celltypist_train.py")
  file.remove(f_h5)
  f_pkl
}
predict_cells <- function(f_pkl, cnt, cells, ncount, tag) {
  f_ft <- file.path(wd, paste0("features_", tag, ".csv")); f_h5 <- file.path(wd, paste0("query_", tag, ".h5ad"))
  f_lab <- file.path(wd, paste0("pred_", tag, ".csv"))
  run_py(c(shQuote(py_ct), "features", shQuote(f_pkl), shQuote(f_ft)), "celltypist_predict.py features")
  feat <- fread(f_ft)$gene
  if (length(setdiff(feat, rownames(cnt)))) stop("Model genes not in the matrix: ", paste(head(setdiff(feat, rownames(cnt))), collapse = ", "))
  write_expr(cnt, cells, ncount, feat, f_h5)
  run_py(c(shQuote(py_ct), "predict", shQuote(f_pkl), shQuote(f_h5), shQuote(f_lab)), "celltypist_predict.py predict")
  lab <- fread(f_lab)
  if (!setequal(lab$cell, cells) || anyDuplicated(lab$cell)) stop("Cells in the CellTypist output differ from the input")
  file.remove(f_h5)
  lab[match(cells, cell)]
}

# Transfer check: trained on GSE136831 + GSE131907, predicting all cells of GSE135893
t0 <- Sys.time()
m_chk <- train_model(draw(mk[dataset != "GSE135893"]), "check")
hold <- mk[dataset == "GSE135893"]
pr <- predict_cells(m_chk, ref_counts, hold$cell, hold$nCount, "check")
hold[, pred := pr$predicted_label]
tp <- hold[label == SPP1_LABEL & pred == SPP1_LABEL, .N]
prec <- tp / hold[pred == SPP1_LABEL, .N]; rec <- tp / hold[label == SPP1_LABEL, .N]
acc_all <- hold[, mean(label == pred)]
dl <- hold[label %in% MYELOID | pred %in% MYELOID, .(n_my_ref = sum(label %in% MYELOID), n_sp_ref = sum(label == SPP1_LABEL),
                                                   n_my_pred = sum(pred %in% MYELOID), n_sp_pred = sum(pred == SPP1_LABEL)), by = .(donor, disease)]
dl <- dl[n_my_ref >= MIN_CELLS_UNIT & n_my_pred >= MIN_CELLS_UNIT]
dl[, `:=`(f_ref = n_sp_ref / n_my_ref, f_pred = n_sp_pred / n_my_pred)]
rho <- suppressWarnings(cor.test(dl$f_ref, dl$f_pred, method = "spearman"))
chk_tab <- data.table(metric = c("overall accuracy (all labels)", "SPP1+ precision", "SPP1+ recall", "SPP1+ F1",
                                 "donor-level SPP1+ fraction of myeloid, Spearman rho", "donor-level Spearman P", "donors"),
                      value = c(acc_all, prec, rec, 2 * prec * rec / (prec + rec), unname(rho$estimate), rho$p.value, nrow(dl)))
fwrite(chk_tab, file.path(DIRS$tables, "25_transfer_check.csv"))
fwrite(dl, file.path(wd, "transfer_check_donors.csv"))
say(sprintf("  Transfer check (GSE135893 held out): overall accuracy %.3f; SPP1+ precision %.3f, recall %.3f; donor-level proportions Spearman rho = %.3f (%d donors); %.1f min",
            acc_all, prec, rec, rho$estimate, nrow(dl), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# Final model: trained on all three data sets, predicting this cohort
t0 <- Sys.time()
m_all <- train_model(draw(copy(mk)), "all")
pr <- predict_cells(m_all, counts, nm$cell, nm$nCount, "natri")
nm[, `:=`(pred = pr$predicted_label, pred_prob = pr$max_prob)]
say(sprintf("  Prediction for this cohort completed in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
lc <- nm[, .N, by = .(pred, diagnosis, tissue)][order(pred, diagnosis, tissue)]
fwrite(lc, file.path(DIRS$tables, "25_label_counts.csv"))
print(dcast(nm[, .N, by = .(pred, grp = fifelse(diagnosis == "Control", "Control", fifelse(diagnosis == "IPF", "IPF", "other ILD")))],
            pred ~ grp, value.var = "N", fill = 0))
spp1_expr <- nm[pred %in% c("Macrophage", SPP1_LABEL), .(cell, pred)]
sx <- as.numeric(Matrix::colSums(counts["SPP1", spp1_expr$cell, drop = FALSE] > 0))
say(sprintf("  Check: fraction with SPP1 detected -- cells predicted as SPP1+ macrophages %.3f, other macrophages %.3f",
            mean(sx[spp1_expr$pred == SPP1_LABEL]), mean(sx[spp1_expr$pred == "Macrophage"])))

# UCell: top 30 marker genes of the SPP1+ state (myeloid cells)
my_cells <- nm[pred %in% MYELOID, cell]
uc <- numeric(length(my_cells))
for (ch in split(seq_along(my_cells), ceiling(seq_along(my_cells) / 20000L)))   # UCell needs the ranks of all genes within each cell; read in chunks
  uc[ch] <- UCell::ScoreSignatures_UCell(as(counts[, my_cells[ch]], "dgCMatrix"), features = list(spp1 = spp1_markers),
                                         maxRank = 1500, ncores = 1)[, 1]
nm[match(my_cells, cell), ucell := uc]
saveRDS(nm, file.path(DIRS$interim, "natri_cells.rds"))

# ---------- (4) Tests ----------
say(""); say("=== (4) Pre-specified comparisons ===")
elogit <- function(x, n) log((x + 0.5) / (n - x + 0.5))
`%||%` <- function(a, b) if (is.null(a)) b else a
fit_row <- function(d, term, label, formula, extra = list()) {
  f <- lm(formula, data = d)
  co <- summary(f)$coefficients; ci <- confint(f)
  if (!term %in% rownames(co)) return(NULL)
  data.table(comparison = label, n_units = nrow(d), estimate = co[term, 1], ci_lo = ci[term, 1], ci_hi = ci[term, 2], p = co[term, 4],
             mean_case = extra$mean_case %||% NA_real_, mean_ctrl = extra$mean_ctrl %||% NA_real_)
}
units <- function(x, by, den) x[, .(n_den = sum(eval(den)), n_spp1 = sum(pred == SPP1_LABEL & eval(den)),
                                     ucell = mean(ucell[pred %in% MYELOID]), age = age[1], sex = sex[1], diagnosis = diagnosis[1]), by = by]
MYDEN <- quote(pred %in% MYELOID); ALLDEN <- quote(!is.na(pred))
res <- list()
icd <- function(d) {
  d <- d[diagnosis %in% c("IPF", "Control") & n_den >= MIN_CELLS_UNIT]
  d[, `:=`(y = elogit(n_spp1, n_den), ipf = diagnosis == "IPF", frac = n_spp1 / n_den)]
  d
}
d1 <- icd(units(nm, "donor", MYDEN))
res$primary <- fit_row(d1, "ipfTRUE", "Primary: IPF vs control, donor, SPP1+ / myeloid", y ~ ipf,
                       list(mean_case = d1[ipf == TRUE, mean(frac)], mean_ctrl = d1[ipf == FALSE, mean(frac)]))
if (is.null(res$primary) || sum(d1$ipf) < 3 || sum(!d1$ipf) < 3) stop("Too few donors for the primary comparison (at least 3 per group)")
res$adj <- fit_row(d1[!is.na(age) & !is.na(sex)], "ipfTRUE", "IPF vs control, adjusted for age and sex", y ~ ipf + age + sex)
for (tt in c("More_fibrotic", "Less_fibrotic")) {
  dt <- icd(units(nm[tissue %in% c(tt, "Control")], "donor", MYDEN))
  res[[tt]] <- fit_row(dt, "ipfTRUE", paste0("IPF (", tt, " samples only) vs control"), y ~ ipf,
                       list(mean_case = dt[ipf == TRUE, mean(frac)], mean_ctrl = dt[ipf == FALSE, mean(frac)]))
}
pair <- function(dx, label) {
  d <- units(nm[diagnosis %in% dx & tissue %in% c("More_fibrotic", "Less_fibrotic")], c("donor", "tissue"), MYDEN)
  d <- d[n_den >= MIN_CELLS_UNIT]
  d <- d[donor %in% d[, .N, by = donor][N == 2L, donor]]
  d[, `:=`(y = elogit(n_spp1, n_den), mf = tissue == "More_fibrotic", frac = n_spp1 / n_den)]
  if (uniqueN(d$donor) < 3) return(NULL)
  r <- fit_row(d, "mfTRUE", label, y ~ mf + factor(donor), list(mean_case = d[mf == TRUE, mean(frac)], mean_ctrl = d[mf == FALSE, mean(frac)]))
  r[, n_units := uniqueN(d$donor)]
  list(r = r, d = d)
}
pp <- pair("IPF", "Paired: More vs Less fibrotic, IPF donors")
res$pair_ipf <- pp$r
res$pair_ild <- pair(setdiff(unique(nm$diagnosis), "Control"), "Paired: More vs Less fibrotic, all ILD donors")$r
d4 <- icd(units(nm, "donor", ALLDEN))
res$allcells <- fit_row(d4, "ipfTRUE", "IPF vs control, SPP1+ / all cells", y ~ ipf,
                        list(mean_case = d4[ipf == TRUE, mean(frac)], mean_ctrl = d4[ipf == FALSE, mean(frac)]))
d5 <- d1[!is.na(ucell)]
res$ucell <- fit_row(d5, "ipfTRUE", "IPF vs control, SPP1+ state UCell score (myeloid mean)", ucell ~ ipf,
                     list(mean_case = d5[ipf == TRUE, mean(ucell)], mean_ctrl = d5[ipf == FALSE, mean(ucell)]))
rep_tab <- rbindlist(res)
rep_tab[, scale := fifelse(grepl("UCell", comparison), "difference in mean UCell score", "difference in empirical logit")]
fwrite(rep_tab, file.path(DIRS$tables, "25_replication.csv"))
print(rep_tab[, .(comparison, n_units, estimate = round(estimate, 3), ci = sprintf("%.3f to %.3f", ci_lo, ci_hi), p = signif(p, 3),
                  mean_case = signif(mean_case, 3), mean_ctrl = signif(mean_ctrl, 3))])
ok <- !is.null(res$primary) && res$primary$estimate > 0 && res$primary$p < 0.05
say("  Pre-specified replication criterion (primary difference > 0 and P < 0.05): ", if (ok) "met" else "not met")

smp_out <- merge(smp[, !c("f_bc", "f_ft", "f_mx")], map_log, by = "gsm", all.x = TRUE)
fwrite(smp_out, file.path(DIRS$tables, "25_samples.csv"))

# ---------- (5) Figures ----------
pa <- d1[, .(grp = factor(fifelse(ipf, "IPF", "Control"), c("Control", "IPF")), frac)]
pA <- ggplot(pa, aes(grp, 100 * frac)) + geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey40") +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.8, colour = PAL[1]) +
  labs(x = NULL, y = "SPP1+ macrophages (% of myeloid)", title = "A  Donor level, independent cohort",
       subtitle = sprintf("logit difference %.2f (%.2f to %.2f); P = %.2g",
                          res$primary$estimate, res$primary$ci_lo, res$primary$ci_hi, res$primary$p)) + theme_paper()
pB <- if (!is.null(pp)) ggplot(pp$d, aes(factor(tissue, c("Less_fibrotic", "More_fibrotic"), c("Less fibrotic", "More fibrotic")), 100 * frac, group = donor)) +
  geom_line(colour = "grey60", linewidth = 0.4) + geom_point(size = 1.2, colour = PAL[2]) +
  labs(x = NULL, y = "SPP1+ macrophages (% of myeloid)", title = "B  Paired regions within IPF lungs",
       subtitle = sprintf("n = %d donors; P = %.2g", uniqueN(pp$d$donor), pp$r$p)) + theme_paper() else patchwork::plot_spacer()
pC <- ggplot(dl, aes(100 * f_ref, 100 * f_pred, colour = disease)) + geom_abline(linetype = 2, colour = "grey60") + geom_point(size = 1.2) +
  scale_colour_manual(values = PAL, name = NULL) +
  labs(x = "Original label (% of myeloid)", y = "Transferred label (% of myeloid)", title = "C  Label-transfer check (GSE135893 held out)",
       subtitle = sprintf("Spearman rho = %.2f; SPP1+ precision %.2f, recall %.2f", rho$estimate, prec, rec)) + theme_paper() +
  theme(legend.position = "bottom")
save_fig(pA | pB | pC, "figS_replication_natri", width = 14, height = 4.6)
log_stop()
