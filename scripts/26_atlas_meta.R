# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 26: cellular layer -- cross-study meta-analysis of the SPP1+ macrophage state in two integrated atlases
#
# Question: is the expansion of the SPP1+ macrophage state in fibrotic lung (relative to control lung) and in lung cancer tissue (relative to adjacent lung of the same patient)
#           consistent in direction and similar in size across several independent studies? Does it hold after removing the three discovery cohorts of this project?
#           Is the expansion confined to fibrosis and tumours, and absent in COPD, which is equally smoking-related?
#
# Data (downloaded by 07 to DIRS$raw/atlas):
#   HLCA_full.h5ad      full Human Lung Cell Atlas (Sikkema 2023 Nat Med; CELLxGENE; 2,282,447 cells, core + extension)
#   LuCA_extended.h5ad  extended lung cancer atlas (Salcher 2022 Cancer Cell; CELLxGENE; 1,283,972 cells)
#   raw/X of both files holds raw counts; cell types are the harmonised annotation of the atlas authors.
#
# Cells and units:
#   Lung tissue only (HLCA: tissue lung / lung parenchyma, sampling methods without lavage, brushing or scraping; LuCA: tissue lung,
#   origin tumor_primary or normal_adjacent). Myeloid = macrophages, monocytes and classical dendritic cells of the atlas annotation
#   (HLCA level 3 annotation, manual annotation for the core and the atlas label transfer for the extension, plasmacytoid dendritic cells removed;
#   LuCA ann_fine, including dividing myeloid cells).
#   Units of analysis: HLCA = study x donor x diagnostic group; LuCA = study x patient x sampling site; several samples of a unit are combined.
#   HLCA diagnostic groups: IPF; other ILD (systemic sclerosis-associated ILD, hypersensitivity pneumonitis, NSIP, sarcoidosis, myositis-associated ILD, unclassifiable ILD,
#   end-stage pulmonary fibrosis of unknown cause); COPD; control (Healthy and Healthy (tumor adjacent)).
#
# Three end points (unit level):
#   share    SPP1+ macrophages as a share of myeloid cells, empirical logit (0.5 added to counts), as in 23 and 25; the SPP1+ label comes from the CellTypist model trained in 25
#            (on the three discovery cohorts). Model genes absent from an atlas are dropped automatically by CellTypist (equivalent to the training mean).
#   program  mean log2 CPM of the marker genes of the SPP1+ state (top 30 of 23, SPP1 itself removed) in the macrophage pseudobulk; independent of the classifier.
#   spp1     log2 CPM of SPP1 in the macrophage pseudobulk; independent of the classifier.
#   share requires >= 20 myeloid cells per unit; program and spp1 require >= 20 macrophages. The CPM denominator is the sum of counts of the common genes of the discovery cohorts.
#
# Comparisons (pre-specified; all within studies, absolute levels are never compared across studies):
#   IPF vs control, other ILD vs control, COPD vs control (HLCA, two-group comparisons; studies with at least 2 units per group);
#   tumour vs adjacent lung for LUAD and LUSC separately (LuCA, paired within patients; studies with at least 2 pairs).
#   Study-level estimates: one linear model fitted to all studies at once (study fixed effects for two-group comparisons, patient fixed effects for paired ones),
#   with one effect term per study and a residual variance shared by the studies -- studies with only two or three units need no separate variance estimate.
#   Pooling: random-effects model for >= 3 studies (REML, Hartung-Knapp adjustment with confidence intervals not narrower than the conventional method, test = "adhoc" in metafor),
#   with I², tau², prediction interval and leave-one-study-out range; common-effect model for 2 studies; the study itself for 1 study.
#   Independence: Kaminski_2020 (GSE136831) and Banovich_Kropski_2020 (GSE135893) of the HLCA and Kim_Lee_2020 (GSE131907) of the LuCA
#   are the discovery cohorts of this project (training data of the CellTypist model); pooled results without them are reported as well.
#   Criterion (share): pooled difference > 0 and P < 0.05 in both all studies and independent studies.
#   The difference between the pooled LUSC and LUAD effects treats the two as independent (descriptive).
#   Age, sex and smoking in control lung (HLCA control units, complete data and >= 5 donors in the study): linear model with study fixed effects (exploratory).
#
# Input: DIRS$raw/atlas/HLCA_full.h5ad, LuCA_extended.h5ad (07); DIRS$interim/natri25/model_all.pkl (25);
#       in DIRS$tables 20_gene_map.csv, 23_spp1_state.csv, 23_state_markers.csv; PYTHON_EXE;
#       scripts/python/atlas_obs.py, celltypist_predict.py
# Output:
#   DIRS$interim/bpcells/atlas26_HLCA, atlas26_LuCA   counts of the selected myeloid cells (common genes of the discovery cohorts)
#   DIRS$interim/atlas26/cells.rds        metadata and predicted labels of the selected cells
#   DIRS$tables/26_units.csv              cells and the three end points of each unit
#   DIRS$tables/26_label_check.csv        cells by atlas annotation x predicted label
#   DIRS$tables/26_study_estimates.csv    estimates for each comparison, end point and study
#   DIRS$tables/26_meta.csv               pooled results (all studies, independent studies), heterogeneity, leave-one-out range
#   DIRS$tables/26_controls.csv           age, sex and smoking in control lung
#   DIRS$figures/fig_atlas_meta.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project). About 1-1.5 hours (each atlas is read twice: once to write counts, once to check that counts are integers).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "26_atlas_meta"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "BPCells", "metafor", "patchwork", "R.utils"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells) })
say_config()
set.seed(SEED)

SPP1_LABEL     <- "SPP1+ macrophage"
MIN_CELLS_UNIT <- 20L
PRED_CHUNK     <- 200000L                      # CellTypist prediction makes the expression matrix dense; done in chunks to limit memory
DISCOVERY <- c(Kaminski_2020 = "GSE136831", Banovich_Kropski_2020 = "GSE135893", Kim_Lee_2020 = "GSE131907")
OTHER_ILD <- c("Systemic sclerosis-associated ILD", "HP", "NSIP", "Sarcoidosis", "Myositis-associated ILD", "ILD",
               "End-stage lung fibrosis, unknown etiology")
HLCA_COLS <- c("study", "donor_id", "sample", "lung_condition", "tissue", "tissue_sampling_method", "suspension_type",
               "core_or_extension", "ann_level_3", "ann_level_4", "transf_ann_level_3_label", "transf_ann_level_4_label",
               "age_or_mean_of_age_range", "sex", "smoking_status")
LUCA_COLS <- c("study", "dataset", "donor_id", "sample", "disease", "origin", "tissue", "ann_fine", "platform", "sex")
LUCA_MYELOID <- c("Macrophage", "Macrophage alveolar", "Monocyte classical", "Monocyte non-classical", "cDC1", "cDC2", "DC mature", "Myeloid dividing")

f_atlas <- c(HLCA = file.path(DIRS$raw, "atlas", "HLCA_full.h5ad"), LuCA = file.path(DIRS$raw, "atlas", "LuCA_extended.h5ad"))
f_model <- file.path(DIRS$interim, "natri25", "model_all.pkl")
py_obs <- file.path(PROJ_ROOT, "scripts", "python", "atlas_obs.py")
py_ct  <- file.path(PROJ_ROOT, "scripts", "python", "celltypist_predict.py")
need <- c(f_atlas, f_model, py_obs, py_ct, PYTHON_EXE, file.path(DIRS$tables, c("20_gene_map.csv", "23_spp1_state.csv", "23_state_markers.csv")))
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing input:\n", paste(miss, collapse = "\n"))
wd <- file.path(DIRS$interim, "atlas26")
if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)
if (!dir.exists(wd)) stop("Failed to create directory: ", wd)
run_py <- function(args, what) {
  rc <- system2(PYTHON_EXE, args, stdout = "", stderr = "")
  if (rc != 0) stop(what, " returned ", rc, " (see the Python output above)")
}
mins <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "mins"))

# ---------- (1) Cell metadata, selected cells and units of analysis ----------
say("=== (1) Cell metadata ===")
read_obs <- function(tag, cols) {
  f_obs <- file.path(wd, paste0(tag, "_obs.csv.gz")); f_var <- file.path(wd, paste0(tag, "_var.csv"))
  for (f in c(f_obs, f_var)) if (file.exists(f) && !file.remove(f)) stop("Cannot delete old file: ", f)
  run_py(c(shQuote(py_obs), shQuote(f_atlas[[tag]]), shQuote(f_obs), shQuote(f_var), paste(cols, collapse = ",")), "atlas_obs.py")
  obs <- fread(f_obs, na.strings = "", colClasses = list(character = c("cell", "study", "donor_id", "sample")))
  if (anyDuplicated(obs$cell)) stop(tag, ": duplicated cell IDs")
  obs[, row := .I]
  list(obs = obs, var = fread(f_var, na.strings = ""))
}
t0 <- Sys.time()
H <- read_obs("HLCA", HLCA_COLS); ho <- H$obs
ho[, core := core_or_extension == "core"]
ho[, `:=`(l3 = fifelse(core, ann_level_3, transf_ann_level_3_label), l4 = fifelse(core, ann_level_4, transf_ann_level_4_label))]
ho[, lung := tissue %in% c("lung", "lung parenchyma") & !grepl("balf|brush|scraping", tissue_sampling_method)]
ho[, grp := fcase(lung_condition == "IPF", "IPF", lung_condition %in% OTHER_ILD, "Other ILD", lung_condition == "COPD", "COPD",
                  lung_condition %in% c("Healthy", "Healthy (tumor adjacent)"), "Control", default = NA_character_)]
ho[, myeloid := lung & !is.na(grp) & l3 %in% c("Macrophages", "Monocytes", "Dendritic cells") & (is.na(l4) | l4 != "Plasmacytoid DCs")]
hc <- ho[myeloid == TRUE, .(atlas = "HLCA", row, cell, study, donor = donor_id, sample, grp, hist = NA_character_, atlas_label = l3,
                            mac = l3 == "Macrophages", age = as.numeric(age_or_mean_of_age_range), sex, smoking = smoking_status,
                            sampling = tissue_sampling_method, suspension = suspension_type, annotation = core_or_extension, platform = NA_character_)]
hc[, unit := paste("HLCA", study, donor, grp, sep = "|")]
say(sprintf("  HLCA: %s cells; %s from lung tissue in the four diagnostic groups; %s of them myeloid (%s macrophages)",
            format(nrow(ho), big.mark = ","), format(ho[lung & !is.na(grp), .N], big.mark = ","),
            format(nrow(hc), big.mark = ","), format(sum(hc$mac), big.mark = ",")))
n_all_h <- ho[lung & !is.na(grp), .(n_all = .N), by = .(unit = paste("HLCA", study, donor_id, grp, sep = "|"))]
var_h <- H$var; rm(H, ho); invisible(gc())

L <- read_obs("LuCA", LUCA_COLS); lo <- L$obs
lo[, hist := fcase(disease == "lung adenocarcinoma", "LUAD", disease == "squamous cell lung carcinoma", "LUSC", default = NA_character_)]
lo[, lung := tissue == "lung" & origin %in% c("tumor_primary", "normal_adjacent") & !is.na(hist)]
lo[, grp := fifelse(origin == "tumor_primary", "Tumour", "Adjacent lung")]
lc <- lo[lung & ann_fine %in% LUCA_MYELOID, .(atlas = "LuCA", row, cell, study, donor = donor_id, sample, grp, hist, atlas_label = ann_fine,
                                               mac = ann_fine %in% c("Macrophage", "Macrophage alveolar"), age = NA_real_, sex, smoking = NA_character_,
                                               sampling = NA_character_, suspension = NA_character_, annotation = NA_character_, platform)]
lc[, unit := paste("LuCA", study, donor, hist, grp, sep = "|")]
say(sprintf("  LuCA: %s cells; %s from tumour and adjacent lung of LUAD / LUSC; %s of them myeloid (%s macrophages)",
            format(nrow(lo), big.mark = ","), format(lo[lung == TRUE, .N], big.mark = ","), format(nrow(lc), big.mark = ","), format(sum(lc$mac), big.mark = ",")))
n_all_l <- lo[lung == TRUE, .(n_all = .N), by = .(unit = paste("LuCA", study, donor_id, hist, grp, sep = "|"))]
var_l <- L$var; rm(L, lo); invisible(gc())
if (!nrow(hc) || !nrow(lc)) stop("No myeloid cells selected; check the annotation columns of the atlases")
say(sprintf("  Metadata: %.1f min", mins(t0)))

# ---------- (2) Counts: selected cells and common genes of the discovery cohorts only ----------
say(""); say("=== (2) Reading counts (BPCells) ===")
gm <- fread(file.path(DIRS$tables, "20_gene_map.csv"))
by_ens <- unique(gm[dataset == "GSE136831" & in_common == TRUE, .(ens = sub("\\.\\d+$", "", original), symbol)])
load_counts <- function(tag, var, cells) {
  t0 <- Sys.time()
  m <- open_matrix_anndata_hdf5(f_atlas[[tag]], group = "raw/X")
  n_var <- nrow(var); n_obs <- max(cells$row)
  if (nrow(m) != n_var) { if (ncol(m) == n_var) m <- t(m) else stop(tag, ": number of genes in raw/X differs from raw/var") }
  if (ncol(m) < n_obs) stop(tag, ": raw/X has fewer cells than the metadata")
  if (!is.null(rownames(m)) && !identical(rownames(m), var$gene_id)) stop(tag, ": gene order of raw/X differs from raw/var")
  if (!is.null(colnames(m)) && !identical(colnames(m)[cells$row], cells$cell)) stop(tag, ": cell order of raw/X differs from obs")
  vv <- data.table(i = seq_len(n_var), ens = sub("\\.\\d+$", "", var$gene_id))
  vv[by_ens, symbol := i.symbol, on = "ens"]
  vv <- vv[!is.na(symbol)]
  dup <- vv[duplicated(symbol), unique(symbol)]
  vv <- vv[!duplicated(symbol)]                # where one symbol maps to several Ensembl IDs, the first row in the atlas is taken
  sub <- m[vv$i, cells$row]
  dimnames(sub) <- list(vv$symbol, cells$cell)
  out <- file.path(DIRS$interim, "bpcells", paste0("atlas26_", tag))
  if (dir.exists(out)) unlink(out, recursive = TRUE)
  if (dir.exists(out)) stop("Cannot delete old directory: ", out)
  cnt <- write_matrix_dir(convert_matrix_type(sub, "uint32_t"), out)
  nc <- colSums(cnt); nc_float <- colSums(sub)
  if (max(abs(nc - nc_float)) > 0.5) stop(tag, ": raw/X contains non-integer counts (largest difference in per-cell totals before and after rounding ", signif(max(abs(nc - nc_float)), 3), ")")
  say(sprintf("  %s: %d atlas genes, matched to %d / %d common genes of the discovery cohorts%s; %s cells; median counts per cell %.0f; %.1f min",
              tag, n_var, nrow(vv), nrow(by_ens), if (length(dup)) paste0(" (duplicated symbols ", paste(dup, collapse = ", "), ", first row taken)") else "",
              format(ncol(cnt), big.mark = ","), median(nc), mins(t0)))
  list(cnt = cnt, nCount = as.numeric(nc))
}
ch <- load_counts("HLCA", var_h, hc); hc[, nCount := ch$nCount]
cl <- load_counts("LuCA", var_l, lc); lc[, nCount := cl$nCount]
CNT <- list(HLCA = ch$cnt, LuCA = cl$cnt)
cm <- rbind(hc, lc); rm(hc, lc, ch, cl)
if (cm[nCount <= 0, .N]) { say("  Cells removed because counts of common genes are 0: ", cm[nCount <= 0, .N]); cm <- cm[nCount > 0] }

# ---------- (3) SPP1+ label: CellTypist model of 25 ----------
say(""); say("=== (3) CellTypist prediction (model of 25) ===")
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state
if (length(SPP1_STATE) != 1L) stop("23_spp1_state.csv should have exactly one row")
spp1_markers <- fread(file.path(DIRS$tables, "23_state_markers.csv"))[state == SPP1_STATE, gene]
if (!"SPP1" %in% spp1_markers) stop("SPP1 is not among the marker genes of the SPP1+ state of 23")
f_ft <- file.path(wd, "model_features.csv")
if (file.exists(f_ft) && !file.remove(f_ft)) stop("Cannot delete old file: ", f_ft)
run_py(c(shQuote(py_ct), "features", shQuote(f_model), shQuote(f_ft)), "celltypist_predict.py features")
feat <- fread(f_ft)$gene
cm[, `:=`(pred = NA_character_, pred_prob = NA_real_)]
for (tag in names(CNT)) {
  t0 <- Sys.time()
  cnt <- CNT[[tag]]
  fo <- intersect(feat, rownames(cnt)); fm <- setdiff(feat, rownames(cnt))
  say(sprintf("  %s: %d model genes, %d present in the atlas%s", tag, length(feat), length(fo),
              if (length(fm)) paste0("; ", length(fm), " missing: ", paste(head(fm, 30), collapse = ", "), if (length(fm) > 30) " …" else "") else ""))
  if (length(fm) > 0.1 * length(feat)) stop(tag, ": more than 10% of model genes missing; prediction unreliable")
  idx <- which(cm$atlas == tag)
  for (part in split(idx, ceiling(seq_along(idx) / PRED_CHUNK))) {
    f_h5 <- file.path(wd, paste0("query_", tag, ".h5ad")); f_lab <- file.path(wd, paste0("pred_", tag, ".csv"))
    for (f in c(f_h5, f_lab)) if (file.exists(f) && !file.remove(f)) stop("Cannot delete old file: ", f)
    write_matrix_anndata_hdf5(log1p(multiply_cols(cnt[fo, cm$cell[part]], 1e4 / cm$nCount[part])), f_h5)
    run_py(c(shQuote(py_ct), "predict", shQuote(f_model), shQuote(f_h5), shQuote(f_lab)), "celltypist_predict.py predict")
    lab <- fread(f_lab, colClasses = list(character = "cell"))
    if (!setequal(lab$cell, cm$cell[part]) || anyDuplicated(lab$cell)) stop("Cells in the CellTypist output differ from the input")
    lab <- lab[match(cm$cell[part], cell)]
    cm[part, `:=`(pred = lab$predicted_label, pred_prob = lab$max_prob)]
    file.remove(f_h5)
  }
  say(sprintf("  %s: prediction completed in %.1f min", tag, mins(t0)))
}
if (anyNA(cm$pred)) stop("Some cells have no predicted label")
if (!SPP1_LABEL %in% cm$pred) stop("No ", SPP1_LABEL, " label among the predictions; check the model")
chk <- cm[, .(cells = .N), by = .(atlas, atlas_label, pred)][order(atlas, atlas_label, -cells)]
fwrite(chk, file.path(DIRS$tables, "26_label_check.csv"))
MY_PRED <- c("Macrophage", "Monocyte", "cDC", SPP1_LABEL)
print(cm[, .(cells = .N, pred_myeloid = round(mean(pred %in% MY_PRED), 3), pred_spp1 = round(mean(pred == SPP1_LABEL), 3)), by = .(atlas, atlas_label)][order(atlas, -cells)])

# Marker gene counts (for the macrophage pseudobulk), and a check of predicted labels against SPP1 detection
mk_cnt <- list()
for (tag in names(CNT)) {
  g <- intersect(spp1_markers, rownames(CNT[[tag]]))
  say(sprintf("  %s: %d / %d marker genes of the SPP1+ state present in the atlas%s", tag, length(g), length(spp1_markers),
              if (length(g) < length(spp1_markers)) paste0(" (missing ", paste(setdiff(spp1_markers, g), collapse = ", "), ")") else ""))
  if (!"SPP1" %in% g || length(g) < 20L) stop(tag, ": too few marker genes")
  mk_cnt[[tag]] <- as(CNT[[tag]][g, cm[atlas == tag, cell]], "dgCMatrix")
}
for (tag in names(CNT)) {
  x <- cm[atlas == tag]; s <- mk_cnt[[tag]]["SPP1", ] > 0
  say(sprintf("  Check %s: fraction with SPP1 detected -- cells predicted as SPP1+ macrophages %.3f (%s cells), other cells among the atlas macrophages %.3f",
              tag, mean(s[x$pred == SPP1_LABEL]), format(sum(x$pred == SPP1_LABEL), big.mark = ","), mean(s[x$mac & x$pred != SPP1_LABEL])))
}
saveRDS(cm, file.path(wd, "cells.rds"))

# ---------- (4) Units of analysis and end points ----------
say(""); say("=== (4) Units of analysis ===")
elogit <- function(x, n) log((x + 0.5) / (n - x + 0.5))
one <- function(x) { x <- unique(x[!is.na(x)]); if (length(x) == 1L) as.character(x) else if (!length(x)) NA_character_ else paste(sort(x), collapse = "/") }
U <- cm[, .(n_my = .N, n_spp1 = sum(pred == SPP1_LABEL), n_mac = sum(mac), n_samples = uniqueN(sample), age = mean(age, na.rm = TRUE),
            sex = one(sex), smoking = one(smoking), sampling = one(sampling), suspension = one(suspension), annotation = one(annotation),
            platform = one(platform)), by = .(atlas, unit, study, donor, grp, hist)]
U[is.nan(age), age := NA]
pb <- rbindlist(lapply(names(CNT), function(tag) {
  x <- cm[atlas == tag]; k <- which(x$mac)
  uf <- factor(x$unit[k])
  ind <- sparseMatrix(i = seq_along(k), j = as.integer(uf), x = 1, dims = c(length(k), nlevels(uf)))
  s <- as.matrix(mk_cnt[[tag]][, k, drop = FALSE] %*% ind)                 # marker genes x units
  tot <- as.numeric(crossprod(ind, x$nCount[k]))
  l2 <- log2(sweep(s + 0.5, 2, tot + 1, "/") * 1e6)
  data.table(unit = levels(uf), mac_counts = tot, spp1 = l2["SPP1", ], program = colMeans(l2[rownames(l2) != "SPP1", , drop = FALSE]),
             n_program_genes = nrow(l2) - 1L)
}))
U <- merge(U, pb, by = "unit", all.x = TRUE, sort = FALSE)
U <- merge(U, rbind(n_all_h, n_all_l), by = "unit", all.x = TRUE, sort = FALSE)
U[, `:=`(frac = n_spp1 / n_my, share = fifelse(n_my >= MIN_CELLS_UNIT, elogit(n_spp1, n_my), NA_real_))]
U[n_mac < MIN_CELLS_UNIT | is.na(n_mac), `:=`(spp1 = NA_real_, program = NA_real_)]
U[, discovery := study %in% names(DISCOVERY)]
setorder(U, atlas, study, grp, hist, donor)
fwrite(U, file.path(DIRS$tables, "26_units.csv"))
print(dcast(U[!is.na(share), .N, by = .(atlas, study, g = fifelse(is.na(hist), grp, paste(hist, grp)))], atlas + study ~ g, value.var = "N", fill = 0))

# ---------- (5) Within-study comparisons and pooling ----------
say(""); say("=== (5) Within-study comparisons and pooling ===")
ENDPOINTS <- c(share = "SPP1+ macrophage share of myeloid cells (logit difference)",
               program = "SPP1+ state programme in macrophages (mean log2 fold change, SPP1 excluded)",
               spp1 = "SPP1 in macrophages (log2 fold change)")
CONTRASTS <- list(
  IPF  = list(label = "IPF vs control lung", atlas = "HLCA", paired = FALSE, case = "IPF", ctrl = "Control", hist = NA),
  OILD = list(label = "Other ILD vs control lung", atlas = "HLCA", paired = FALSE, case = "Other ILD", ctrl = "Control", hist = NA),
  COPD = list(label = "COPD vs control lung", atlas = "HLCA", paired = FALSE, case = "COPD", ctrl = "Control", hist = NA),
  LUAD = list(label = "LUAD tumour vs adjacent lung", atlas = "LuCA", paired = TRUE, case = "Tumour", ctrl = "Adjacent lung", hist = "LUAD"),
  LUSC = list(label = "LUSC tumour vs adjacent lung", atlas = "LuCA", paired = TRUE, case = "Tumour", ctrl = "Adjacent lung", hist = "LUSC"))

study_est <- function(d, paired) {             # d: y, study, case, pair
  d <- d[!is.na(y)]
  if (paired) {
    okp <- d[, .(n = .N, k = uniqueN(case)), by = pair][n == 2L & k == 2L, pair]
    d <- d[pair %in% okp]
    keep <- d[, .(n = uniqueN(pair)), by = study][n >= 2L, study]
  } else keep <- d[, .(a = sum(case), b = sum(!case)), by = study][a >= 2L & b >= 2L, study]
  d <- d[study %in% keep]
  if (!nrow(d)) return(NULL)
  st <- sort(unique(d$study))
  Z <- do.call(cbind, lapply(st, function(s) as.numeric(d$study == s & d$case)))
  fs <- factor(if (paired) d$pair else d$study)
  S <- outer(as.integer(fs), seq_len(nlevels(fs)), "==") * 1          # indicator columns of strata (study or patient)
  X <- cbind(S, Z); df <- nrow(X) - ncol(X)
  if (df < 1L || qr(X)$rank < ncol(X)) return(NULL)
  XtXi <- solve(crossprod(X)); b <- as.numeric(XtXi %*% crossprod(X, d$y))
  s2 <- sum((d$y - X %*% b)^2) / df
  j <- ncol(S) + seq_along(st)
  e <- data.table(study = st, est = b[j], se = sqrt(s2 * diag(XtXi)[j]), df = df)
  e[, `:=`(lo = est - qt(0.975, df) * se, hi = est + qt(0.975, df) * se, p = 2 * pt(-abs(est / se), df))]
  ds <- d[, .(n_case = sum(case), n_ctrl = sum(!case), mean_case = mean(y[case]), mean_ctrl = mean(y[!case]),
              frac_case = mean(frac[case]), frac_ctrl = mean(frac[!case])), by = study]
  merge(ds, e, by = "study")
}
pool <- function(e) {
  k <- nrow(e)
  if (k == 1L) return(data.table(k = 1L, model = "single study", est = e$est, se = e$se, lo = e$lo, hi = e$hi, p = e$p,
                                 tau2 = NA_real_, I2 = NA_real_, p_het = NA_real_, pi_lo = NA_real_, pi_hi = NA_real_))
  if (k == 2L) { m <- metafor::rma(yi = e$est, sei = e$se, method = "EE"); pi <- c(NA_real_, NA_real_); model <- "common effect"
  } else { m <- metafor::rma(yi = e$est, sei = e$se, method = "REML", test = "adhoc", control = list(maxiter = 1000, stepadj = 0.5))
           pr <- predict(m); pi <- c(pr$pi.lb, pr$pi.ub); model <- "random effects (REML, Hartung-Knapp ad hoc)" }
  data.table(k = k, model = model, est = as.numeric(m$b), se = m$se, lo = m$ci.lb, hi = m$ci.ub, p = m$pval,
             tau2 = if (k > 2L) m$tau2 else NA_real_, I2 = m$I2, p_het = m$QEp, pi_lo = pi[1], pi_hi = pi[2])
}
EST <- list(); META <- list()
for (cid in names(CONTRASTS)) for (ep in names(ENDPOINTS)) {
  ct <- CONTRASTS[[cid]]
  d <- U[atlas == ct$atlas & grp %in% c(ct$case, ct$ctrl) & (is.na(ct$hist) | hist == ct$hist)]
  d <- d[, .(y = get(ep), study, case = grp == ct$case, pair = paste(study, donor, sep = "|"), frac)]
  e <- study_est(d, ct$paired)
  if (is.null(e)) { say(sprintf("  %s / %s: no study meets the conditions", cid, ep)); next }
  e[, discovery := study %in% names(DISCOVERY)]
  if (ep != "share") e[, `:=`(frac_case = NA_real_, frac_ctrl = NA_real_)]
  EST[[paste(cid, ep)]] <- cbind(contrast = cid, contrast_label = ct$label, endpoint = ep, design = if (ct$paired) "paired" else "two-group", e)
  pa <- cbind(set = "All studies", pool(e))
  if (nrow(e) >= 3L) {
    loo <- rbindlist(lapply(seq_len(nrow(e)), function(i) pool(e[-i])))
    pa[, `:=`(loo_est_min = min(loo$est), loo_est_max = max(loo$est), loo_p_max = max(loo$p))]
  } else pa[, `:=`(loo_est_min = NA_real_, loo_est_max = NA_real_, loo_p_max = NA_real_)]
  pm <- pa
  if (any(e$discovery) && any(!e$discovery))
    pm <- rbind(pm, cbind(set = "Independent studies", pool(e[discovery == FALSE]), loo_est_min = NA_real_, loo_est_max = NA_real_, loo_p_max = NA_real_))
  if (!any(e$discovery)) pm[, set := "All studies (all independent)"]
  META[[paste(cid, ep)]] <- cbind(contrast = cid, contrast_label = ct$label, endpoint = ep, pm)
}
EST <- rbindlist(EST); META <- rbindlist(META)
if (!nrow(EST)) stop("No comparison can be estimated; check 26_units.csv")
# Difference between the pooled LUSC and LUAD effects (descriptive)
dif <- rbindlist(lapply(names(ENDPOINTS), function(ep) {
  a <- META[contrast == "LUSC" & endpoint == ep & grepl("^All", set)]; b <- META[contrast == "LUAD" & endpoint == ep & grepl("^All", set)]
  if (!nrow(a) || !nrow(b)) return(NULL)
  s <- sqrt(a$se^2 + b$se^2); z <- (a$est - b$est) / s
  data.table(contrast = "LUSC-LUAD", contrast_label = "LUSC minus LUAD (difference of pooled effects)", endpoint = ep, set = "All studies",
             k = a$k + b$k, model = "difference of pooled estimates (normal approximation)", est = a$est - b$est, se = s,
             lo = a$est - b$est - qnorm(0.975) * s, hi = a$est - b$est + qnorm(0.975) * s, p = 2 * pnorm(-abs(z)))
}))
META <- rbind(META, dif, fill = TRUE)
fwrite(EST, file.path(DIRS$tables, "26_study_estimates.csv"))
fwrite(META, file.path(DIRS$tables, "26_meta.csv"))
for (ep in names(ENDPOINTS)) {
  say(""); say("  End point: ", ENDPOINTS[[ep]])
  print(EST[endpoint == ep, .(contrast, study, discovery, n_case, n_ctrl, est = round(est, 2), ci = sprintf("%.2f to %.2f", lo, hi), p = signif(p, 2))])
  print(META[endpoint == ep, .(contrast, set, k, est = round(est, 2), ci = sprintf("%.2f to %.2f", lo, hi), p = signif(p, 2), I2 = round(I2),
                               loo = fifelse(is.na(loo_est_min), "", sprintf("%.2f to %.2f", loo_est_min, loo_est_max)))])
}
say("")
for (cid in c("IPF", "LUAD", "LUSC")) {
  a <- META[contrast == cid & endpoint == "share" & grepl("^All", set)]; b <- META[contrast == cid & endpoint == "share" & grepl("ndependent", set)]
  ok <- nrow(a) == 1L && nrow(b) >= 1L && a$est > 0 && a$p < 0.05 && all(b$est > 0 & b$p < 0.05)
  say(sprintf("  Pre-specified criterion (%s, share; pooled difference > 0 and P < 0.05 in both all and independent studies): %s", CONTRASTS[[cid]]$label, if (ok) "met" else "not met"))
}

# Control lung: age, sex, smoking (exploratory)
ctl <- U[atlas == "HLCA" & grp == "Control"]
ctl[, `:=`(ever = fcase(smoking %in% c("active", "former"), TRUE, smoking == "never", FALSE, default = NA), age10 = age / 10,
           male = fcase(sex == "male", TRUE, sex == "female", FALSE, default = NA))]
CTL <- rbindlist(lapply(names(ENDPOINTS), function(ep) {
  d <- ctl[, .(y = get(ep), age10, male, ever, study)]
  d <- d[complete.cases(d)]
  d <- d[study %in% d[, .N, by = study][N >= 5L, study]]
  tm <- c("age10", if (uniqueN(d$male) > 1L) "male", if (uniqueN(d$ever) > 1L) "ever", if (uniqueN(d$study) > 1L) "study")
  if (nrow(d) < 10L || !"age10" %in% tm || uniqueN(d$age10) < 3L) return(NULL)
  f <- lm(reformulate(tm, "y"), data = d); co <- summary(f)$coefficients; ci <- confint(f)
  r <- intersect(c("age10", "maleTRUE", "everTRUE"), rownames(co))
  data.table(endpoint = ep, term = c(age10 = "age, per 10 years", maleTRUE = "male vs female", everTRUE = "ever vs never smoker")[r],
             donors = nrow(d), studies = uniqueN(d$study), estimate = co[r, 1], ci_lo = ci[r, 1], ci_hi = ci[r, 2], p = co[r, 4])
}))
if (nrow(CTL)) {
  fwrite(CTL, file.path(DIRS$tables, "26_controls.csv"))
  say(""); say("  Control lung (HLCA): age, sex, smoking")
  print(CTL[, .(endpoint, term, donors, studies, estimate = round(estimate, 3), ci = sprintf("%.3f to %.3f", ci_lo, ci_hi), p = signif(p, 2))])
} else say("  Control lung: too few donors with complete data; no analysis of age, sex and smoking")

# ---------- (6) Figures ----------
TYPE_COL <- c("Discovery study" = "grey45", "Independent study" = PAL[1], "Pooled" = PAL[2])
FOREST <- c(IPF = "A", OILD = "B", LUAD = "C", LUSC = "D")
fr <- rbindlist(lapply(names(FOREST), function(cid) {
  e <- EST[contrast == cid & endpoint == "share"]; mm <- META[contrast == cid & endpoint == "share"]
  if (!nrow(e)) return(NULL)
  r <- rbind(e[, .(lab = sprintf("%s (%d vs %d)", study, n_case, n_ctrl), est, lo, hi, type = fifelse(discovery, "Discovery study", "Independent study"))],
             mm[, .(lab = sprintf("%s (k = %d)", set, k), est, lo, hi, type = "Pooled")])
  r[, `:=`(panel = paste0(FOREST[[cid]], "  ", CONTRASTS[[cid]]$label), key = paste0(cid, "@", lab))]
  r
}))
if (!nrow(fr)) stop("The share end point has no comparison to plot")
fr[, key := factor(key, rev(unique(key)))]                              # each facet from top to bottom: studies, then pooled results
pTop <- ggplot(fr, aes(est, key, colour = type, shape = type)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.5) + geom_point(size = 2) +
  facet_wrap(~ panel, scales = "free", ncol = 2) + scale_y_discrete(labels = function(x) sub("^[A-Z]+@", "", x)) +
  scale_colour_manual(values = TYPE_COL, name = NULL) +
  scale_shape_manual(values = c("Discovery study" = 1, "Independent study" = 16, "Pooled" = 18), name = NULL) +
  labs(x = "SPP1+ macrophage share of myeloid cells: difference in logit (95% CI)", y = NULL) + theme_paper() +
  theme(legend.position = "bottom", strip.text = element_text(hjust = 0, face = "bold"))
pe <- META[endpoint %in% c("program", "spp1") & contrast %in% names(CONTRASTS)]
pe[, `:=`(lab = factor(contrast_label, rev(vapply(CONTRASTS, `[[`, "", "label"))), set2 = fifelse(set == "Independent studies", "Independent studies", "All studies"),
          ep = fifelse(endpoint == "program", "State programme (SPP1 excluded)", "SPP1"))]
pE <- ggplot(pe, aes(est, lab, colour = set2)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), linewidth = 0.5) +
  geom_point(position = position_dodge(width = 0.5), size = 2) + facet_wrap(~ ep, scales = "free_x") +
  scale_colour_manual(values = c("All studies" = PAL[2], "Independent studies" = PAL[1]), name = NULL) +
  labs(x = "Pooled log2 fold change in macrophage pseudobulk (95% CI)", y = NULL, title = "E  Classifier-free read-outs") + theme_paper() +
  theme(legend.position = "bottom")
save_fig(patchwork::wrap_plots(pTop, pE, ncol = 1, heights = c(2.2, 1)), "fig_atlas_meta", width = 12, height = 11)
log_stop()
