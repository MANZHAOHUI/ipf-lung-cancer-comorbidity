# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 30: tissue layer -- deconvolution of independent bulk cohorts with the single-cell reference of this project to estimate the abundance of SPP1+ macrophages
#
# Question: can the expansion of SPP1+ macrophages (Myeloid_S03) found by 23 in three single-cell data sets be reproduced in independent bulk lung tissue and tumour cohorts
#           that were not dissociated? Is its abundance associated with lung function and with prognosis of lung adenocarcinoma? (the statistical tests are done in 31)
#
# Method: InstaPrism 0.1.6 (Hu & Chikina 2024 Nat Commun; fixed-point iteration implementation of the BayesPrism model).
#   Reference: counts of the 488,328 annotated cells summed in 29. Cell types = the 26 types of 22, with the cells of Myeloid_S03 as a separate
#        "SPP1+ macrophage"; one expression profile per type (sum of raw counts of all cells of the type; normalised inside InstaPrism).
#        Sub-states are not used: the BayesPrism / InstaPrism authors note that proportions at the state level are unreliable, and SPP1+ is itself a macrophage state;
#        if several sub-states were kept for the other macrophages as well, similar macrophage sub-states would absorb the SPP1+ share. Both approaches are reported side by side in the leave-one-data-set-out validation:
#        at the cell type level the SPP1+ share of myeloid cells correlates with the truth with Pearson r 0.90-0.96; at the state level estimates are close to 0 (r 0.39-0.73).
#   Two references: lung adenocarcinoma cohorts (TCGA-LUAD, GSE31210, with their normal lung) use the full reference with malignant cells;
#            non-tumour lung cohorts (IPF/ILD/COPD/control) use the reference without malignant cells, and are re-run with the full reference as a sensitivity comparison.
#   Primary measures (pre-specified by tissue type, based on the reliability of each measure in the deconvolution validation, independent of outcomes):
#     non-tumour lung cohorts: SPP1+ macrophages as a share of myeloid cells (SPP1+ macrophages + other macrophages + monocytes + cDC) -- the same definition as the within-lineage share in 23;
#     tumour cohorts: SPP1+ macrophages as a share of all cells. In tumours the estimate of "other macrophages" is distorted (TCGA median 1.1%, about 11.6% in single-cell data),
#              so a share with it as denominator would be inflated; the absolute proportion is not affected.
#   InstaPrism proportions are mRNA shares (reference profiles normalised to 1), not cell number proportions; validation shows they are highly correlated with true cell proportions and agree in direction,
#   but absolute values and group differences can deviate from the truth (see effect size calibration below), so only within-cohort group comparisons and associations are made, not cross-cohort absolute levels.
#   Iterations: 1,000 (InstaPrism default max(100, 2 x number of cell types) = 100); a re-run with 2,000 checks convergence
#   (largest absolute difference of the SPP1+ measures reported).
#
# Reliability of deconvolution (pseudobulk: counts of >= 500 annotated cells of a single-cell sample summed, true proportions known):
#   (a) leave one data set out: each single-cell data set is held out in turn and the reference built from the other two; when GSE131907 is held out the reference has no malignant cells,
#       testing robustness when the reference lacks one cell class (the situation of the non-tumour lung cohorts).
#   (b) leave one patient out (lung adenocarcinoma): the reference contains all cells (including malignant cells) of the other GSE131907 patients, no cell of the held-out patient enters the reference,
#       corresponding to the reference actually used for the tumour bulk cohorts.
#   Metrics: Pearson, Spearman and Lin concordance correlation and RMSE of estimates against true proportions (all samples, and within cases and controls separately);
#   effect size calibration: ratio of the estimated to the true difference in logit between cases and controls (tumour and normal), 95% CI from 2,000 sample bootstraps.
#
# Auxiliary measure without the deconvolution model: SPP1+ marker gene score. Of the top 30 marker genes of the SPP1+ state of 23, genes whose normalised expression in SPP1+ macrophages
#   in the reference is >= 2 times that of every other cell class are kept (stops if fewer than 5); within each cohort the log2 expression is z-scored per gene and averaged.
#   Note: these genes come from the same single-cell data as the deconvolution reference, so the score is not independent evidence; it only shows that the result does not depend on InstaPrism's model assumptions.
# Shared-gene sensitivity: array platforms cover fewer genes than RNA-seq. Deconvolution is repeated with only the genes shared by all bulk cohorts, and the Spearman correlation with the main analysis is reported.
#
# Bulk cohorts (all public; downloaded by 04 and 06):
#   GSE150910           RNA-seq (counts): IPF 103, chronic hypersensitivity pneumonitis 82, control 103
#   GSE47460 GPL14550   Agilent array (log2): ILD (including IPF 122), COPD 145, control 91; with FVC and DLCO percent predicted
#   GSE47460 GPL6480    Agilent array (log2): ILD (including IPF 38), COPD 75, control 17; as above
#   GSE32537            Affymetrix HuGene 1.0 ST (RMA log2): IPF 119, other ILD 48, control 50; with FVC and DLCO
#                       120 of its LTRC IDs also occur in GSE47460 (same subjects) and are excluded from the main analysis in 31
#   GSE24206            Affymetrix U133 Plus 2 (log2): 17 samples from 11 IPF patients (some with upper and lower lobe), control 6
#   TCGA-LUAD           RNA-seq (STAR counts): primary tumour and adjacent normal lung; OS
#   GSE31210            Affymetrix U133 Plus 2 (MAS5, linear): stage I-II lung adenocarcinoma 226, normal lung 20; OS and relapse-free survival
#   Array data are back-transformed to the linear scale (InstaPrism needs non-log input); probes are merged by gene symbol, taking the probe with the highest mean expression;
#   probes mapping to several genes or with missing values are not used. Arrays are not the design case of InstaPrism; conclusions rest on the RNA-seq cohorts, arrays serve as replication.
#
# Input: DIRS$interim/deconv_sums.rds (29), DIRS$tables/23_state_markers.csv and 23_spp1_state.csv; bulk files under DIRS$raw (04, 06)
# Output:
#   DIRS$interim/bulk_cohorts.rds          linear-scale expression matrices (restricted to reference genes) and phenotypes of each cohort
#   DIRS$interim/instaprism_refs.rds        the two references (refPhi_cs objects)
#   DIRS$tables/30_reference_states.csv     cells of each cell type in the reference (by data set)
#   DIRS$tables/30_spp1_markers.csv         genes used for the marker gene score and their specificity
#   DIRS$tables/30_benchmark_samples.csv    pseudobulk validation: true and estimated proportions of each sample (leave one data set out: cell type and state level; leave one patient out)
#   DIRS$tables/30_benchmark_metrics.csv    pseudobulk validation: correlation and concordance of each cell type (all samples and within groups)
#   DIRS$tables/30_benchmark_effect.csv     pseudobulk validation: estimated and true group differences in logit, their ratio and bootstrap CI
#   DIRS$tables/30_convergence.csv          largest difference of the SPP1+ measures between 1,000 and 2,000 iterations
#   DIRS$tables/30_shared_genes.csv         shared-gene sensitivity
#   DIRS$tables/30_theta_celltype.csv       cell type proportions of each sample of each cohort (long table)
#   DIRS$tables/30_bulk_samples.csv         SPP1+ measures + phenotypes of each sample (input of 31)
#   DIRS$tables/30_cohort_summary.csv       samples, genes and reference type of each cohort
#
# Environment: Windows + RStudio (project RStudio project), about 1-1.5 hours (mainly the leave-one-patient-out validation and the convergence check).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "30_bulk_deconv"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "InstaPrism", "R.utils"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, " (should be in the renv library of the project)")
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(InstaPrism)
})
say_config()
set.seed(SEED)
say("InstaPrism version: ", as.character(packageVersion("InstaPrism")))
if (!identical(sort(methods::slotNames("refPhi_cs")), c("map", "phi.cs")))
  stop("The slots of refPhi_cs differ from 0.1.6 (", paste(methods::slotNames("refPhi_cs"), collapse = ", "), "); the InstaPrism source must be checked again")

# ---------- Parameters ----------
SPP1_LABEL      <- "SPP1+ macrophage"
MYELOID_DEN     <- c(SPP1_LABEL, "Macrophage", "Monocyte", "cDC")     # the myeloid lineage of 23
MIN_STATE_CELLS <- 50L       # only for the state-level comparison in the validation
MIN_PB_CELLS    <- 500L
SPEC_MIN        <- 2
MIN_MARKERS     <- 5L
SC_DATASETS <- c("GSE136831", "GSE135893", "GSE131907")
N_ITER      <- 1000L
N_ITER_CHK  <- 2000L
N_BOOT      <- 2000L
EPS         <- 1e-4          # logit truncation, as in 31
f_raw <- function(...) file.path(DIRS$raw, ...)
need_file <- function(p) if (!file.exists(p)) stop("Missing input file: ", p, " (run 04 / 06 first)") else p
num <- function(x) {                     # known codes for missing values set to NA; any other non-number triggers a warning written to the log
  x <- trimws(x); x[x %in% c("", "NA", "--", "?", "unknown", "N/A", "not reported")] <- NA
  as.numeric(x)
}

# ---------- (0) Checking that input files are in place (check first, then work) ----------
in_files <- c(file.path(DIRS$interim, "deconv_sums.rds"), file.path(DIRS$tables, "23_state_markers.csv"),
              file.path(DIRS$tables, "23_spp1_state.csv"),
              f_raw(BULK_SETS$gse, BULK_SETS$file), BULK_FILES$dest, GPL14550_FILE)
miss <- in_files[!file.exists(in_files)]
if (length(miss)) stop("Missing input files (deconv_sums.rds is generated by 29):\n  ", paste(miss, collapse = "\n  "))
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state            # selected by 23 by the pre-specified rule
if (length(SPP1_STATE) != 1L) stop("23_spp1_state.csv should have exactly one row")
say("SPP1+ state: ", SPP1_STATE)

# ---------- (1) Count sums of 29 ----------
say(""); say("=== (1) Reading the count sums of 29 ===")
S <- readRDS(file.path(DIRS$interim, "deconv_sums.rds"))
GS <- S$GS; grp_tab <- as.data.table(S$grp_tab); PB <- S$PB; pb_tab <- as.data.table(S$pb_tab)
GS131 <- S$GS131; tab131 <- as.data.table(S$tab131)
if (is.null(GS131) || !identical(colnames(GS131), tab131$grp_s)) stop("deconv_sums.rds lacks the GSE131907 type x sample sums (re-run the current version of 29)")
truth <- as.data.table(S$truth); genes <- S$genes
if (!identical(colnames(GS), grp_tab$grp) || !identical(colnames(PB), pb_tab$pb)) stop("Column names inside deconv_sums.rds differ from the group tables")
say(sprintf("  %d genes; %d reference groups (state x data set); %d pseudobulk samples; %s cells",
            length(genes), ncol(GS), ncol(PB), format(sum(grp_tab$n), big.mark = ",")))
pm <- fread(f_raw("TCGA", "gencode.v36.annotation.gtf.gene.probemap"))
if (!all(c("id", "gene") %in% names(pm))) stop("Unexpected column names of the probemap: ", paste(names(pm), collapse = ", "))

build_ref <- function(datasets, drop_types = character(0), level = c("type", "state"), label) {
  level <- match.arg(level)
  g <- grp_tab[dataset %in% datasets & !(ref_type %in% drop_types)]
  if (level == "state") {
    s <- g[, .(n = sum(n)), by = .(ref_type, ref_state)]
    s[, final := fifelse(n >= MIN_STATE_CELLS, ref_state, paste(ref_type, "other", sep = " | "))]
    g[s, final := i.final, on = .(ref_type, ref_state)]
  } else {
    g[, final := ref_type]
  }
  lev <- unique(g$final)
  ind <- sparseMatrix(i = seq_len(nrow(g)), j = match(g$final, lev), x = 1, dims = c(nrow(g), length(lev)),
                      dimnames = list(g$grp, lev))
  phi <- as.matrix(GS[, g$grp, drop = FALSE] %*% ind)
  phi <- phi[rowSums(phi) > 0, , drop = FALSE]
  fs <- unique(g[, .(ref_type, final)])
  map <- lapply(split(fs$final, fs$ref_type), unique)
  tab <- g[, .(cells = sum(n)), by = .(ref_type, state = final, dataset)][, ref := label]
  setcolorder(tab, "ref")
  say(sprintf("  reference %-28s: %d cell types, %d profiles, %d genes, %s cells", label, length(map), ncol(phi), nrow(phi),
              format(sum(g$n), big.mark = ",")))
  list(ref = new("refPhi_cs", phi.cs = phi, map = map), tab = tab)
}
run_ip <- function(bulk, ref, n_iter = N_ITER) {
  storage.mode(bulk) <- "double"
  res <- InstaPrism(bulk_Expr = bulk, refPhi_cs = ref, n.iter = n_iter, n.core = 1, verbose = FALSE)
  ct <- res@Post.ini.ct@theta
  if (!all(colnames(ct) == colnames(bulk))) stop("Sample order of the InstaPrism output differs from the input")
  ct
}
share_of <- function(ct) {                  # ct: cell types x samples
  den <- colSums(ct[intersect(MYELOID_DEN, rownames(ct)), , drop = FALSE])
  ct[SPP1_LABEL, ] / den
}

say(""); say("=== (2) References ===")
R_FULL  <- build_ref(SC_DATASETS, label = "full")
R_NOMAL <- build_ref(SC_DATASETS, drop_types = "Malignant", label = "noMalignant")
if (!(SPP1_LABEL %in% names(R_FULL$ref@map))) stop("Not in the reference: ", SPP1_LABEL)
fwrite(rbind(R_FULL$tab, R_NOMAL$tab), file.path(DIRS$tables, "30_reference_states.csv"))

# ---------- (3) SPP1+ marker genes (robustness measure independent of deconvolution), selected first so that the script stops early if too few ----------
say(""); say("=== (3) Genes for the SPP1+ marker gene score ===")
PT <- R_FULL$ref@phi.cs
PT <- sweep(PT, 2, colSums(PT), "/") * 1e6
mk23 <- fread(file.path(DIRS$tables, "23_state_markers.csv"))[state == SPP1_STATE]
cand <- intersect(mk23$gene, rownames(PT))
oth <- setdiff(colnames(PT), SPP1_LABEL)
spec <- data.table(gene = cand, cpm_spp1 = PT[cand, SPP1_LABEL],
                   max_other = apply(PT[cand, oth, drop = FALSE], 1, max),
                   max_other_type = oth[apply(PT[cand, oth, drop = FALSE], 1, which.max)])
spec[, ratio := cpm_spp1 / max_other][, used := ratio >= SPEC_MIN]
fwrite(spec[order(-ratio)], file.path(DIRS$tables, "30_spp1_markers.csv"))
MARKERS <- spec[used == TRUE, gene]
print(spec[order(-ratio)], digits = 3)
if (length(MARKERS) < MIN_MARKERS) stop("Marker genes with specificity >= ", SPEC_MIN, "-fold: only ", length(MARKERS), ", fewer than ", MIN_MARKERS)
say("  ", length(MARKERS), " selected: ", paste(MARKERS, collapse = ", "))

# ---------- (4) Leave-one-data-set-out validation: cell type level (used) and state level (comparison) ----------
say(""); say("=== (4) Leave-one-data-set-out validation (pseudobulk) ===")
bm <- list()
for (lvl in c("type", "state")) for (D in SC_DATASETS) {
  rD <- build_ref(setdiff(SC_DATASETS, D), drop_types = if (D == "GSE131907") character(0) else "Malignant",
                  level = lvl, label = sprintf("%s_without_%s", lvl, D))
  sel <- pb_tab[dataset == D & n >= MIN_PB_CELLS]
  t0 <- Sys.time()
  ct <- run_ip(PB[, sel$pb, drop = FALSE], rD$ref)
  say(sprintf("    %-6s %s: %d pseudobulk samples, %.1f min", lvl, D, nrow(sel),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  est <- data.table(pb = rep(colnames(ct), each = nrow(ct)), ref_type = rep(rownames(ct), ncol(ct)), est = as.vector(ct))
  tru <- truth[pb %in% sel$pb][, truth := N / sum(N), by = pb]
  x <- merge(CJ(pb = sel$pb, ref_type = union(rownames(ct), unique(tru$ref_type))),
             est, by = c("pb", "ref_type"), all.x = TRUE)
  x <- merge(x, tru[, .(pb, ref_type, truth)], by = c("pb", "ref_type"), all.x = TRUE)
  x[is.na(truth), truth := 0]
  den_t <- x[ref_type %in% MYELOID_DEN, .(den_t = sum(truth), den_e = sum(est, na.rm = TRUE)), by = pb]
  sh <- x[ref_type == SPP1_LABEL][den_t, on = "pb"][, .(pb, ref_type = "SPP1+ share of myeloid",
                                                       est = est / den_e, truth = truth / den_t)]
  x <- rbind(x[, .(pb, ref_type, est, truth)], sh)
  bm[[paste(lvl, D)]] <- merge(x, sel[, .(pb, dataset, sample, disease, diagnosis, cells = n)], by = "pb")[,
    `:=`(level = lvl, scheme = "leave-one-dataset-out")]
}
# Leave one patient out (lung adenocarcinoma): reference = cell type sums of GSE136831 + GSE135893 + cell type sums of the other GSE131907 patients (including malignant cells)
types_all <- union(unique(grp_tab$ref_type), unique(tab131$ref_type))
type_sum <- function(M, groups) {
  lev <- intersect(types_all, unique(groups))
  ind <- sparseMatrix(i = seq_along(groups), j = match(groups, lev), x = 1, dims = c(length(groups), length(lev)),
                      dimnames = list(colnames(M), lev))
  as.matrix(M %*% ind)
}
g_other <- grp_tab[dataset != "GSE131907"]
phi_other <- type_sum(GS[, g_other$grp, drop = FALSE], g_other$ref_type)
sel131 <- pb_tab[dataset == "GSE131907" & n >= MIN_PB_CELLS]
donors <- unique(sel131$donor)
say(sprintf("  Leave one patient out (GSE131907): %d patients, %d pseudobulk samples", length(donors), nrow(sel131)))
t0 <- Sys.time()
for (d in donors) {
  keep <- tab131$donor != d
  phi <- phi_other
  p131 <- type_sum(GS131[, keep, drop = FALSE], tab131$ref_type[keep])
  for (tp in colnames(p131)) phi <- if (tp %in% colnames(phi)) { phi[, tp] <- phi[, tp] + p131[, tp]; phi } else cbind(phi, p131[, tp, drop = FALSE])
  phi <- phi[rowSums(phi) > 0, , drop = FALSE]
  ref <- new("refPhi_cs", phi.cs = phi, map = setNames(as.list(colnames(phi)), colnames(phi)))
  sel <- sel131[donor == d]
  ct <- run_ip(PB[, sel$pb, drop = FALSE], ref)
  est <- data.table(pb = rep(colnames(ct), each = nrow(ct)), ref_type = rep(rownames(ct), ncol(ct)), est = as.vector(ct))
  tru <- truth[pb %in% sel$pb][, truth := N / sum(N), by = pb]
  x <- merge(CJ(pb = sel$pb, ref_type = union(rownames(ct), unique(tru$ref_type))), est, by = c("pb", "ref_type"), all.x = TRUE)
  x <- merge(x, tru[, .(pb, ref_type, truth)], by = c("pb", "ref_type"), all.x = TRUE)
  x[is.na(truth), truth := 0]
  den_t <- x[ref_type %in% MYELOID_DEN, .(den_t = sum(truth), den_e = sum(est, na.rm = TRUE)), by = pb]
  sh <- x[ref_type == SPP1_LABEL][den_t, on = "pb"][, .(pb, ref_type = "SPP1+ share of myeloid", est = est / den_e, truth = truth / den_t)]
  x <- rbind(x[, .(pb, ref_type, est, truth)], sh)
  bm[[paste("lopo", d)]] <- merge(x, sel[, .(pb, dataset, sample, disease, diagnosis, cells = n)], by = "pb")[,
    `:=`(level = "type", scheme = "leave-one-patient-out")]
}
say(sprintf("  Leave-one-patient-out validation: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
bm <- rbindlist(bm)
fwrite(bm, file.path(DIRS$tables, "30_benchmark_samples.csv"))
ccc <- function(x, y) {                     # Lin 1989, moment estimates with 1/n
  mx <- mean(x); my <- mean(y); vx <- mean((x - mx)^2); vy <- mean((y - my)^2)
  2 * mean((x - mx) * (y - my)) / (vx + vy + (mx - my)^2)
}
metr <- function(truth, est) list(n = length(truth), mean_truth = mean(truth), mean_est = mean(est),
  pearson = if (length(truth) > 2 && sd(truth) > 0 && sd(est) > 0) cor(truth, est) else NA_real_,
  spearman = if (length(truth) > 2 && sd(truth) > 0 && sd(est) > 0) cor(truth, est, method = "spearman") else NA_real_,
  ccc = ccc(truth, est), rmse = sqrt(mean((est - truth)^2)))
bm[, case := fcase(disease %in% c("IPF", "LUAD"), "case", disease == "Control", "control", default = "other")]
bmm <- rbind(bm[!is.na(est), metr(truth, est), by = .(scheme, level, dataset, celltype = ref_type)][, subset := "all samples"],
             bm[!is.na(est) & case != "other", metr(truth, est), by = .(scheme, level, dataset, celltype = ref_type, subset = case)])
fwrite(bmm, file.path(DIRS$tables, "30_benchmark_metrics.csv"))
print(bmm[celltype %in% c(SPP1_LABEL, "SPP1+ share of myeloid", "Macrophage") & level == "type"], digits = 3)

# Effect size calibration: logit difference between cases and controls (IPF vs control; tumour vs normal), estimate / truth; sample bootstrap (resampling within groups)
lg <- function(x) qlogis(pmin(pmax(x, EPS), 1 - EPS))
eff_one <- function(d) {
  a <- d[case == "case"]; b <- d[case == "control"]
  c(est = mean(lg(a$est)) - mean(lg(b$est)), truth = mean(lg(a$truth)) - mean(lg(b$truth)))
}
set.seed(SEED)
ef <- bm[level == "type" & case != "other" & !is.na(est) & ref_type %in% c(SPP1_LABEL, "SPP1+ share of myeloid"), {
  if (sum(case == "case") < 3 || sum(case == "control") < 3) NULL else {
    e0 <- eff_one(.SD)
    bt <- t(replicate(N_BOOT, { i <- c(sample(which(case == "case"), replace = TRUE), sample(which(case == "control"), replace = TRUE))
                                eff_one(.SD[i]) }))
    r <- bt[, "est"] / bt[, "truth"]
    list(n_case = sum(case == "case"), n_control = sum(case == "control"), logit_diff_truth = e0[["truth"]], logit_diff_est = e0[["est"]],
         ratio = e0[["est"]] / e0[["truth"]], ratio_lo = unname(quantile(r, 0.025, na.rm = TRUE)), ratio_hi = unname(quantile(r, 0.975, na.rm = TRUE)),
         diff_est_minus_truth_lo = unname(quantile(bt[, "est"] - bt[, "truth"], 0.025)),
         diff_est_minus_truth_hi = unname(quantile(bt[, "est"] - bt[, "truth"], 0.975)))
  }
}, by = .(scheme, dataset, metric = ref_type)]
fwrite(ef, file.path(DIRS$tables, "30_benchmark_effect.csv"))
say(""); say("  Logit difference between groups: estimate / truth (bootstrap 95% CI)")
print(ef, digits = 3)
say("  Median SPP1+ share of myeloid cells per group in the pseudobulks (true vs estimated, cell type level):")
print(bm[level == "type" & ref_type == "SPP1+ share of myeloid",
         .(truth = median(truth), est = median(est), n = .N), by = .(scheme, dataset, disease)], digits = 3)

# ---------- (5) Bulk cohorts ----------
say(""); say("=== (5) Reading the bulk cohorts ===")
read_series_matrix <- function(path) {
  x <- readLines(gzfile(path), warn = FALSE)
  b <- grep("^!series_matrix_table_begin", x); e <- grep("^!series_matrix_table_end", x)
  if (length(b) != 1L || length(e) != 1L) stop("series matrix lacks the header or footer marker: ", path)
  hdr <- x[seq_len(b - 1L)]
  fld <- function(tag) {
    l <- hdr[startsWith(hdr, paste0(tag, "\t"))]
    lapply(strsplit(l, "\t", fixed = TRUE), function(v) gsub('^"|"$', "", v[-1]))
  }
  gsm <- fld("!Sample_geo_accession")[[1]]; n <- length(gsm)
  ph <- data.table(gsm = gsm, title = fld("!Sample_title")[[1]], source = fld("!Sample_source_name_ch1")[[1]])
  ch <- fld("!Sample_characteristics_ch1")
  long <- rbindlist(lapply(ch, function(v) data.table(j = seq_len(n), v = c(v, rep("", n - length(v))))))
  long <- long[nzchar(v) & grepl(":", v, fixed = TRUE)]
  long[, key := tolower(trimws(sub(":.*$", "", v)))][, val := trimws(sub("^[^:]*:", "", v))]
  long[, k := seq_len(.N), by = .(j, key)][k > 1L, key := paste0(key, ".", k)]
  if (nrow(long)) {
    w <- dcast(long, j ~ key, value.var = "val")
    ph <- cbind(ph, w[match(seq_len(n), w$j)][, !"j"])
  }
  ex <- NULL
  if (e - b > 2L) {
    tab <- fread(text = x[(b + 1L):(e - 1L)], sep = "\t", header = TRUE)
    ex <- as.matrix(tab[, -1]); rownames(ex) <- as.character(tab[[1]])
    if (!identical(colnames(ex), gsm)) stop("Column names of the data table are not in GSM order: ", path)
  }
  list(ex = ex, ph = ph)
}
read_gpl <- function(gpl) {
  if (gpl == "GPL14550") {
    x <- readLines(GPL14550_FILE, warn = FALSE); idcol <- "ID"; symcol <- "GENE_SYMBOL"
  } else {
    x <- readLines(gzfile(need_file(f_raw("GPL", paste0(gpl, ".annot.gz")))), warn = FALSE)
    idcol <- "ID"; symcol <- "Gene symbol"
  }
  b <- grep("^!platform_table_begin", x); e <- grep("^!platform_table_end", x)
  if (length(b) != 1L || length(e) != 1L) stop(gpl, " annotation lacks the header or footer marker")
  a <- fread(text = x[(b + 1L):(e - 1L)], sep = "\t", header = TRUE, quote = "", select = c(idcol, symcol),
             colClasses = "character")
  setnames(a, c("ID", "symbol"))
  a
}
collapse_probes <- function(ex, ann, gpl) {
  sym <- ann$symbol[match(rownames(ex), ann$ID)]
  n0 <- nrow(ex)
  has_na <- rowSums(is.na(ex)) > 0
  ok <- !is.na(sym) & nzchar(sym) & !grepl("///", sym, fixed = TRUE) & !has_na
  ex <- ex[ok, , drop = FALSE]; sym <- sym[ok]
  o <- order(sym, -rowMeans(ex))
  keep <- o[!duplicated(sym[o])]
  out <- ex[keep, , drop = FALSE]; rownames(out) <- sym[keep]
  say(sprintf("    %s: %d probes, %d annotated to a single gene without missing values (%d with missing values), merged into %d genes",
              gpl, n0, sum(ok), sum(has_na), nrow(out)))
  out
}
to_linear <- function(ex, scale, nm) {
  mx <- max(ex)
  if (scale == "log2") { if (mx > 30) stop(nm, " declared log2 but has maximum ", mx); return(2^ex) }
  if (mx < 100) stop(nm, " declared linear but has maximum only ", mx)
  if (min(ex) < 0) stop(nm, " has negative values on the linear scale")
  ex
}
sex_std <- function(x) fcase(grepl("^(1-)?male$", tolower(x)), "M", grepl("^(2-)?female$", tolower(x)), "F",
                             default = NA_character_)

cohorts <- list()
add_cohort <- function(name, expr, ph, platform, tissue) {
  if (!identical(colnames(expr), ph$sample)) stop(name, ": columns of the expression matrix do not match the phenotype rows")
  if (anyDuplicated(rownames(expr))) stop(name, ": duplicated gene names")
  expr <- expr[rownames(expr) %in% genes, , drop = FALSE]
  cohorts[[name]] <<- list(name = name, expr = expr, ph = ph, platform = platform, tissue = tissue)
  say(sprintf("  %-18s %-8s %-6s %4d samples, %5d genes shared with the reference; %s", name, platform, tissue, ncol(expr), nrow(expr),
              paste(sprintf("%s %d", names(table(ph$group)), as.integer(table(ph$group))), collapse = " / ")))
}

# GSE150910
sm <- read_series_matrix(f_raw("GSE150910", "GSE150910_series_matrix.txt.gz"))
cn <- fread(f_raw("GSE150910", "GSE150910_gene-level_count_file.csv.gz"))
m <- as.matrix(cn[, -1]); rownames(m) <- cn[[1]]
if (anyDuplicated(rownames(m))) m <- rowsum(m, rownames(m))
ph <- sm$ph[match(colnames(m), title)]
if (anyNA(ph$gsm)) stop("Column names of the GSE150910 count table do not match the series matrix titles")
colnames(m) <- ph$gsm
ph <- ph[, .(sample = gsm, title, group = c(control = "Control", ipf = "IPF", chp = "CHP")[diagnosis],
             age = num(age), sex = sex_std(sex), smoke = fcase(ever_smoked == "yes", "ever", ever_smoked == "no", "never",
                                                                default = NA_character_),
             sample_type = `sample type`, institution)]
add_cohort("GSE150910", m, ph, "RNA-seq", "lung")

# GSE47460 (the two platforms as two cohorts)
lt47460 <- character(0)
for (gpl in c("GPL14550", "GPL6480")) {
  sm <- read_series_matrix(f_raw("GSE47460", sprintf("GSE47460-%s_series_matrix.txt.gz", gpl)))
  ex <- to_linear(collapse_probes(sm$ex, read_gpl(gpl), gpl), "log2", gpl)
  p <- sm$ph
  lt47460 <- c(lt47460, sub("^(LT[0-9]+).*$", "\\1", p$title))
  p <- p[, .(sample = gsm, title,
             group = fcase(`disease state` == "Control", "Control",
                           `disease state` == "Chronic Obstructive Lung Disease", "COPD",
                           `disease state` == "Interstitial lung disease" & `ild subtype` == "2-UIP/IPF", "IPF",
                           `disease state` == "Interstitial lung disease", "OtherILD", default = NA_character_),
             age = num(age), sex = sex_std(sex),
             smoke = fcase(`smoker?` %in% c("1-Current", "2-Ever (>100)"), "ever", `smoker?` == "3-Never", "never",
                           default = NA_character_),
             fvc = num(`%predicted fvc (pre-bd)`), dlco = num(`%predicted dlco`))]
  if (anyNA(p$group)) stop("GSE47460 ", gpl, " has unclassified disease states")
  add_cohort(paste0("GSE47460_", gpl), ex, p, "array", "lung")
}

# GSE32537 (LTRC subjects overlapping with GSE47460 are flagged)
sm <- read_series_matrix(f_raw("GSE32537", "GSE32537_series_matrix.txt.gz"))
ex <- to_linear(collapse_probes(sm$ex, read_gpl("GPL6244"), "GPL6244"), "log2", "GSE32537")
p <- sm$ph[, .(sample = gsm, title,
               group = fcase(`final diagnosis` == "control", "Control", `final diagnosis` == "IPF/UIP", "IPF",
                             default = "OtherILD"),
               age = num(age), sex = sex_std(gender),
               smoke = fcase(`smoking status` %in% c("current", "former"), "ever", `smoking status` == "nonsmoker", "never",
                             default = NA_character_),
               fvc = num(`fvc pre-bronchodilator % predicted`), dlco = num(`dlco % predicted`),
               overlap_GSE47460 = title %in% lt47460)]
say(sprintf("    Subjects of GSE32537 overlapping with GSE47460: %d (%s)", sum(p$overlap_GSE47460),
            paste(sprintf("%s %d", names(table(p[overlap_GSE47460 == TRUE, group])),
                          as.integer(table(p[overlap_GSE47460 == TRUE, group]))), collapse = " / ")))
add_cohort("GSE32537", ex, p, "array", "lung")

# GSE24206 (patient IDs from the rep number in the title)
sm <- read_series_matrix(f_raw("GSE24206", "GSE24206_series_matrix.txt.gz"))
ex <- to_linear(collapse_probes(sm$ex, read_gpl("GPL570"), "GPL570"), "log2", "GSE24206")
p <- sm$ph[, .(sample = gsm, title, group = fifelse(phenotype == "healthy", "Control", "IPF"),
               patient = fifelse(phenotype == "healthy", title, sub("^.*_(rep[0-9]+)$", "\\1", title)),
               stage = phenotype)]
if (p[group == "IPF", !all(grepl("^rep[0-9]+$", patient))]) stop("Parsing of GSE24206 patient IDs failed")
add_cohort("GSE24206", ex, p, "array", "lung")

# GSE31210 (MAS5 linear scale)
sm <- read_series_matrix(f_raw("GSE31210", "GSE31210_series_matrix.txt.gz"))
ex <- to_linear(collapse_probes(sm$ex, read_gpl("GPL570"), "GPL570"), "linear", "GSE31210")
excl_col <- "exclude for prognosis analysis due to incomplete resection or adjuvant therapy"
p <- sm$ph[, .(sample = gsm, title,
               group = fcase(tissue == "primary lung tumor", "Tumor", tissue == "normal lung", "Normal", default = NA_character_),
               age = num(`age (years)`), sex = sex_std(gender),
               smoke = fcase(`smoking status` == "Ever-smoker", "ever", `smoking status` == "Never-smoker", "never",
                             default = NA_character_),
               stage = `pstage iorii`, prog_exclude = get(excl_col) == "exclude",
               os_time = num(`days before death/censor`), os_event = as.integer(death == "dead"),
               rfs_time = num(`days before relapse/censor`), rfs_event = as.integer(relapse == "relapsed"))]
if (anyNA(p$group)) stop("GSE31210 has unclassified tissue types")
add_cohort("GSE31210", ex, p, "array", "tumor")

# TCGA-LUAD (LUSC not used: all malignant cells of the reference come from lung adenocarcinoma, squamous tumour cells have no reference and deconvolution is not valid)
gmap <- pm[, .(id, gene)]
for (proj in "LUAD") {
  xs <- fread(f_raw("TCGA", sprintf("TCGA-%s.star_counts.tsv.gz", proj)))
  ids <- xs[[1]]
  m <- as.matrix(xs[, -1]); rm(xs)
  m <- round(2^m - 1)
  if (any(m < 0)) stop("TCGA-", proj, " has negative counts after back-transformation")
  sym <- gmap$gene[match(ids, gmap$id)]
  if (mean(is.na(sym)) > 0.01) stop("TCGA-", proj, " has ", sum(is.na(sym)), " Ensembl IDs not in the probemap")
  ok <- !is.na(sym) & sym %in% genes
  m <- rowsum(m[ok, , drop = FALSE], sym[ok])
  bc <- colnames(m)
  code <- substr(bc, 14, 15)
  cl <- fread(f_raw("TCGA", sprintf("TCGA-%s.clinical.tsv.gz", proj)))
  if (anyDuplicated(cl$sample)) { say("    TCGA-", proj, " clinical table has duplicated sample rows; first row taken: ", sum(duplicated(cl$sample))); cl <- cl[!duplicated(sample)] }
  ffpe <- cl[is_ffpe.samples %in% c("True", "TRUE", TRUE), sample]
  keep <- code %in% c("01", "11") & !(bc %in% ffpe)
  sel <- data.table(bc = bc[keep], patient = substr(bc[keep], 1, 12), code = code[keep])[order(patient, code, bc)]
  sel <- sel[!duplicated(sel[, .(patient, code)])]
  sv <- fread(f_raw("TCGA", sprintf("TCGA-%s.survival.tsv.gz", proj)))
  p <- data.table(sample = sel$bc, patient = sel$patient, group = fifelse(sel$code == "01", "Tumor", "Normal"))
  p[cl, `:=`(age = as.numeric(i.age_at_index.demographic), sex = sex_std(i.gender.demographic),
             stage_raw = i.ajcc_pathologic_stage.diagnoses), on = "sample"]
  p[, stage := fcase(grepl("^Stage IV", stage_raw), "IV", grepl("^Stage III", stage_raw), "III",
                     grepl("^Stage II", stage_raw), "II", grepl("^Stage I", stage_raw), "I", default = NA_character_)]
  p[sv, `:=`(os_time = as.numeric(i.OS.time), os_event = as.integer(i.OS)), on = "sample"]
  say(sprintf("    TCGA-%s: %d barcodes, %d FFPE removed, %d primary tumours and %d normal lungs kept (one of each per patient); %d tumours with survival information",
              proj, length(bc), sum(bc %in% ffpe), sum(p$group == "Tumor"), sum(p$group == "Normal"),
              p[group == "Tumor" & !is.na(os_time), .N]))
  add_cohort(paste0("TCGA_", proj), m[, p$sample, drop = FALSE], p, "RNA-seq", "tumor")
}
saveRDS(cohorts, file.path(DIRS$interim, "bulk_cohorts.rds"))
saveRDS(list(full = R_FULL, noMalignant = R_NOMAL), file.path(DIRS$interim, "instaprism_refs.rds"))

# ---------- (6) Deconvolution ----------
say(""); say("=== (6) Deconvolution ===")
theta_long <- list(); samp <- list(); csum <- list(); conv <- list(); shg <- list()
shared_genes <- Reduce(intersect, lapply(cohorts, function(co) rownames(co$expr)))
say(sprintf("  Reference genes shared by all bulk cohorts: %d (for the shared-gene sensitivity analysis)", length(shared_genes)))
marker_score <- function(expr, platform) {
  x <- if (platform == "RNA-seq") sweep(expr, 2, colSums(expr), "/") * 1e6 else expr
  g <- intersect(MARKERS, rownames(x))
  if (length(g) < MIN_MARKERS) return(list(score = rep(NA_real_, ncol(x)), n = length(g)))
  lx <- log2(x[g, , drop = FALSE] + 1)
  z <- (lx - rowMeans(lx)) / apply(lx, 1, sd)
  list(score = colMeans(z), n = length(g))
}
for (nm in names(cohorts)) {
  co <- cohorts[[nm]]
  rk <- if (co$tissue == "tumor") "full" else "noMalignant"
  t0 <- Sys.time()
  ct <- run_ip(co$expr, if (rk == "full") R_FULL$ref else R_NOMAL$ref)
  refk <- if (rk == "full") R_FULL$ref else R_NOMAL$ref
  ct2 <- run_ip(co$expr, refk, N_ITER_CHK)                                   # convergence check
  conv[[nm]] <- data.table(cohort = nm, n_iter = N_ITER, n_iter_check = N_ITER_CHK,
                           max_abs_diff_frac = max(abs(ct2[SPP1_LABEL, ] - ct[SPP1_LABEL, ])),
                           max_abs_diff_share = max(abs(share_of(ct2) - share_of(ct))),
                           max_abs_diff_any_type = max(abs(ct2 - ct[rownames(ct2), ])))
  cts <- run_ip(co$expr[shared_genes, , drop = FALSE], refk)                 # shared-gene sensitivity
  shg[[nm]] <- data.table(cohort = nm, genes = length(shared_genes),
                          rho_frac = cor(ct[SPP1_LABEL, ], cts[SPP1_LABEL, ], method = "spearman"),
                          rho_share = cor(share_of(ct), share_of(cts), method = "spearman"))
  sh_alt <- if (co$tissue == "lung") share_of(run_ip(co$expr, R_FULL$ref)) else rep(NA_real_, ncol(ct))
  ms <- marker_score(co$expr, co$platform)
  say(sprintf("  %-18s reference %-11s %.1f min; %d marker genes", nm, rk,
              as.numeric(difftime(Sys.time(), t0, units = "mins")), ms$n))
  theta_long[[nm]] <- data.table(cohort = nm, sample = rep(colnames(ct), each = nrow(ct)),
                                 celltype = rep(rownames(ct), ncol(ct)), theta = as.vector(ct))
  s <- data.table(cohort = nm, platform = co$platform, tissue = co$tissue, ref = rk, sample = colnames(ct),
                  frac_spp1 = ct[SPP1_LABEL, ], share_spp1 = share_of(ct), share_spp1_altref = sh_alt,
                  marker_score = ms$score)
  samp[[nm]] <- merge(s, co$ph, by = "sample", sort = FALSE)
  csum[[nm]] <- data.table(cohort = nm, platform = co$platform, tissue = co$tissue, ref = rk, samples = ncol(ct),
                           genes_shared = nrow(co$expr), markers = ms$n)
}
theta_long <- rbindlist(theta_long)
samp <- rbindlist(samp, fill = TRUE)
fwrite(theta_long, file.path(DIRS$tables, "30_theta_celltype.csv"))
fwrite(samp, file.path(DIRS$tables, "30_bulk_samples.csv"))
fwrite(rbindlist(csum), file.path(DIRS$tables, "30_cohort_summary.csv"))
conv <- rbindlist(conv); shg <- rbindlist(shg)
fwrite(conv, file.path(DIRS$tables, "30_convergence.csv")); fwrite(shg, file.path(DIRS$tables, "30_shared_genes.csv"))
say(""); say(sprintf("=== Convergence check: %d vs %d iterations ===", N_ITER, N_ITER_CHK)); print(conv, digits = 3)
say(""); say("=== Shared-gene sensitivity (Spearman correlation with the main analysis) ==="); print(shg, digits = 3)

say(""); say("=== SPP1+ share of myeloid cells per cohort (median) ===")
print(dcast(samp[, .(med = round(median(share_spp1), 4), n = .N), by = .(cohort, group)],
            cohort ~ group, value.var = "med"))
say(""); say("=== SPP1+ share of all cells per cohort (median; primary measure of the tumour cohorts) ===")
print(dcast(samp[, .(med = round(median(frac_spp1), 4), n = .N), by = .(cohort, group)],
            cohort ~ group, value.var = "med"))
say(""); say("=== Non-tumour cohorts: agreement of the SPP1+ share between the two references (Spearman) ===")
print(samp[tissue == "lung", .(rho = cor(share_spp1, share_spp1_altref, method = "spearman")), by = cohort], digits = 3)
say(""); say("=== Correlation of the marker gene score with the deconvolved share (Spearman) ===")
print(samp[!is.na(marker_score), .(rho = cor(share_spp1, marker_score, method = "spearman")), by = cohort], digits = 3)
log_stop()
