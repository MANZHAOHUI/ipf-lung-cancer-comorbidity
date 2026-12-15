# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 46: regional transcriptomes of truly comorbid tissue and of fibrotic lung (GeoMx DSP whole transcriptome)
#
# Question: the "shared state" of the previous layers comes from comparing the lungs of IPF patients and the tumours of another set of lung cancer patients, each with controls. Here regional
#   transcriptomes answer two more direct questions:
#   (a) in patients with both UIP/IPF and lung squamous cell carcinoma, is the SPP1+ macrophage programme higher in fibrotic regions than in non-fibrotic lung; is it higher in the stroma
#       of tumours growing within fibrotic regions than of tumours growing outside them?
#   (b) in fibrotic ILD without tumour, how do fibrotic regions, fibroblastic foci and unaffected regions of IPF differ from normal lung, and are CHP and NSIP the same?
#
# Data (GEO, all GeoMx Human Whole Transcriptome Atlas, raw DCC counts):
#   GSE305762 (Matsuoka et al. 2026 iScience): surgical specimens of 6 patients with UIP and lung squamous cell carcinoma, 52 areas of illumination (AOI). In 3 the tumour lies within UIP (Pt35, Pt38,
#     Pt47: fibrotic region, tumour core, tumour-stroma interface), in 3 outside UIP (Pt44, Pt50, Pt51: non-fibrotic lung, tumour core, interface);
#     interface regions are further split by PanCK into epithelial (PanCK+) and stromal (PanCK-) segments.
#   GSE255174 (PMID 39488596): 3 patients each with IPF, CHP, NSIP, unclassifiable ILD and normal controls, 179 AOI, 3 of each of 4 region types per patient.
#   Both data sets use the same probe set (Hs_R_NGS_WTA_v1.0; GSE255174 has no PKC file, so the one of GSE305762 is used, after checking that all probe IDs in its DCC files match).
#
# Processing (definitions as in the standard GeomxTools workflow, computed directly from the definitions for step-by-step checking):
#   AOI QC: raw reads >= 1000; trimmed and stitched reads >= 80% of raw reads, aligned reads >= 75%; geometric mean of negative probe counts >= 1;
#     nuclei >= 20 and area >= 1000 μm² (where recorded); fraction of genes detected >= 5%. The DCC files contain no deduplicated reads, so sequencing saturation cannot be computed and is not required.
#   Limit of quantification LOQ = geometric mean of negative probes x geometric SD² (minimum 2); detected = count > LOQ.
#   Normalisation: each AOI is divided by the upper quartile (Q3) of all its gene counts and multiplied by the geometric mean of the Q3 of all AOIs.
# Measures:
#   (1) Primary: SpatialDecon (Danaher et al. 2022 Nat Commun; log-normal regression with a background term) with the single-cell reference of this project (cell-type-level reference of 30,
#       26 types, SPP1+ macrophages separate; non-tumour regions with the reference without malignant cells, tumour-related regions with the reference with malignant cells) estimates the abundance of each cell type;
#       the share of SPP1+ macrophages among myeloid cells (SPP1+ macrophages + macrophages + monocytes + cDC), the same definition as the bulk measure of 31, compared on the logit scale.
#   (2) Check: SPP1+ marker gene score (mean z score across the AOIs of the data set of the marker genes selected in 30, the same definition as in 30).
#   (3) Tumour stroma: log2(CXCL9 / SPP1) (macrophage polarity measure of Bill et al. 2023 Science).
#   The malignant cells of the reference come from lung adenocarcinoma, so deconvolution of squamous regions has no matching malignant profile; tumour cores and PanCK+ segments therefore report only the marker gene score,
#   and deconvolved proportions are used only for non-tumour regions and PanCK- stromal segments.
# Statistics: AOIs are nested within patients and the groups compared come from different patients, so AOIs are first averaged per patient and then compared between groups at the patient level (linear model, i.e. two-sample t test);
#   within-patient comparisons (IPF fibrotic vs unaffected region) use a paired design. Each data set has only 3 patients per group: only differences and 95% intervals are reported,
#   and P < 0.05 is not used for conclusions. The differences "fibrotic region vs non-fibrotic lung" of the two data sets are also pooled by inverse variance.
#
# Input: DIRS$raw/GSE305762, DIRS$raw/GSE255174 (downloaded by 07); DIRS$interim/instaprism_refs.rds, DIRS$tables/30_spp1_markers.csv (30)
# Output:
#   DIRS$tables/46_geomx_qc.csv        QC metrics and pass/fail of each AOI
#   DIRS$tables/46_geomx_regions.csv   each AOI passing QC: deconvolved proportions, marker gene score, CXCL9/SPP1 and expression of several control genes
#   DIRS$tables/46_geomx_patients.csv  means per patient x region type (input of the statistical tests)
#   DIRS$tables/46_geomx_tests.csv     all comparisons
#   DIRS$interim/geomx46.rds           normalised expression matrices and deconvolution results
#   DIRS$figures/fig9b_geomx_fibrosis_tumor.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), about 5 minutes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "46_geomx_fibrosis_tumor"
log_start(SCRIPT_NAME)
for (p in c("data.table", "jsonlite", "SpatialDecon", "InstaPrism", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, " (see 01_setup_environment.R)")
suppressPackageStartupMessages({ library(data.table); library(InstaPrism); library(patchwork) })
say_config()
say("SpatialDecon ", as.character(packageVersion("SpatialDecon")))

SPP1_LABEL  <- "SPP1+ macrophage"
MYELOID_DEN <- c(SPP1_LABEL, "Macrophage", "Monocyte", "cDC")
QC46 <- list(min_raw = 1000, pct_trim = 80, pct_stitch = 80, pct_align = 75, min_neg = 1, min_nuclei = 20, min_area = 1000, min_detect = 0.05)
EPS <- 1e-4
lg  <- function(p) { p <- pmin(pmax(p, EPS), 1 - EPS); log(p / (1 - p)) }
SHOW_GENES <- c("SPP1", "CXCL9", "CD68", "MMP7", "COL1A1", "SFTPC", "KRT5", "KRT17", "TP63")   # control genes shown in the table

f_need <- function(...) { p <- file.path(...); if (!file.exists(p)) stop("Missing file: ", p, " (downloaded by 07_download_extra.R; reference generated by 30_bulk_deconv.R)"); p }
PKC_F <- f_need(DIRS$raw, "GSE305762", "GSE305762_Hs_R_NGS_WTA_v1.0.pkc.gz")
DS <- list(
  GSE305762 = list(tar = f_need(DIRS$raw, "GSE305762", "GSE305762_RAW.tar"), sm = f_need(DIRS$raw, "GSE305762", "GSE305762_series_matrix.txt.gz")),
  GSE255174 = list(tar = f_need(DIRS$raw, "GSE255174", "GSE255174_RAW.tar"), sm = f_need(DIRS$raw, "GSE255174", "GSE255174_series_matrix.txt.gz"),
                   info = f_need(DIRS$raw, "GSE255174", "GSE255174_additional_information.txt.gz")))
REFS <- readRDS(f_need(DIRS$interim, "instaprism_refs.rds"))
MK   <- fread(f_need(DIRS$tables, "30_spp1_markers.csv"))
MARKERS <- MK[used == TRUE]$gene
if (length(MARKERS) < 5L) stop("Fewer than 5 marker genes selected in 30_spp1_markers.csv")
say("SPP1+ marker genes (selected in 30): ", paste(MARKERS, collapse = ", "))

# ---------- Reading ----------
say(""); say("=== (1) Reading DCC files and annotations ===")
pkc <- jsonlite::fromJSON(gzfile(PKC_F), simplifyVector = FALSE)
PROBES <- rbindlist(lapply(pkc$Targets, function(t) data.table(rts = vapply(t$Probes, function(p) p$RTS_ID, ""), target = t$DisplayName, code = t$CodeClass)))
if (anyDuplicated(PROBES$rts)) stop("Duplicated probe IDs in the PKC")
say(sprintf("  PKC %s v%s: %d probes, %d genes, %d negative probes", pkc$Name, as.character(pkc$Version), nrow(PROBES),
            uniqueN(PROBES[grepl("^Endogenous", code)]$target), sum(grepl("^Negative", PROBES$code))))
read_dcc <- function(f) {
  x <- readLines(gzfile(f), warn = FALSE)
  sec <- function(tag) { a <- which(x == paste0("<", tag, ">")); b <- which(x == paste0("</", tag, ">")); if (length(a) != 1L || length(b) != 1L) stop("DCC lacks the ", tag, " section: ", f); x[(a + 1L):(b - 1L)] }
  kv <- function(v) { v <- v[nzchar(v)]; s <- strsplit(v, ",", fixed = TRUE); setNames(vapply(s, function(z) z[2], ""), vapply(s, function(z) z[1], "")) }
  ng <- kv(sec("NGS_Processing_Attributes")); cs <- kv(sec("Code_Summary"))
  list(id = kv(sec("Scan_Attributes"))[["ID"]], raw = as.numeric(ng[["Raw"]]), trimmed = as.numeric(ng[["Trimmed"]]),
       stitched = as.numeric(ng[["Stitched"]]), aligned = as.numeric(ng[["Aligned"]]), counts = setNames(as.numeric(cs), names(cs)))
}
read_sm <- function(f) {
  x <- readLines(gzfile(f), warn = FALSE)
  cells <- function(l) gsub('^"|"$', "", strsplit(l, "\t", fixed = TRUE)[[1]][-1])
  one <- function(key) { l <- x[startsWith(x, paste0(key, "\t"))]; if (length(l) != 1L) stop("The series matrix should have exactly one row ", key, ": ", f); cells(l) }
  a <- data.table(gsm = one("!Sample_geo_accession"), title = one("!Sample_title"))
  for (l in x[startsWith(x, "!Sample_characteristics_ch1\t")]) {
    v <- cells(l); k <- unique(sub(": .*$", "", v[grepl(": ", v, fixed = TRUE)]))
    if (length(k) != 1L) stop("A characteristics row of the series matrix contains several field names: ", paste(k, collapse = ", "))
    a[, (k) := fifelse(grepl(": ", v, fixed = TRUE), sub("^[^:]*: ", "", v), NA_character_)]
  }
  a
}
load_ds <- function(gse) {
  d <- DS[[gse]]
  ex <- file.path(DIRS$interim, "geomx", gse)
  if (!dir.exists(ex)) dir.create(ex, recursive = TRUE)
  if (!dir.exists(ex)) stop("Failed to create directory: ", ex)
  utils::untar(d$tar, exdir = ex)
  fs <- list.files(ex, pattern = "\\.dcc\\.gz$", full.names = TRUE)
  ann <- read_sm(d$sm)
  if (length(fs) != nrow(ann)) stop(gse, ": ", length(fs), " DCC files but ", nrow(ann), " samples in the series matrix")
  names(fs) <- sub("_.*$", "", basename(fs))
  if (!setequal(names(fs), ann$gsm)) stop(gse, ": GSM accessions in the DCC file names differ from the series matrix")
  dcc <- lapply(fs[ann$gsm], read_dcc)
  unk <- setdiff(unique(unlist(lapply(dcc, function(z) names(z$counts)))), PROBES$rts)
  if (length(unk)) stop(gse, ": ", length(unk), " probe IDs in the DCC files are not in the PKC (different probe set?), e.g. ", paste(head(unk, 3), collapse = ", "))
  M <- vapply(dcc, function(z) { v <- z$counts[PROBES$rts]; v[is.na(v)] <- 0; v }, numeric(nrow(PROBES)))
  dimnames(M) <- list(PROBES$rts, ann$gsm)
  ann[, `:=`(dataset = gse, dsp_id = vapply(dcc, function(z) z$id, ""), raw = vapply(dcc, function(z) z$raw, 0),
             trimmed = vapply(dcc, function(z) z$trimmed, 0), stitched = vapply(dcc, function(z) z$stitched, 0),
             aligned = vapply(dcc, function(z) z$aligned, 0))]
  list(ann = ann, M = M)
}
D1 <- load_ds("GSE305762"); D2 <- load_ds("GSE255174")
a1 <- D1$ann; a2 <- D2$ann
need1 <- c("patientid", "uip in/out", "component2", "segment", "area", "nuclei")
need2 <- c("patient id", "annotation", "condition")
if (!all(need1 %in% names(a1))) stop("GSE305762 series matrix lacks fields: ", paste(setdiff(need1, names(a1)), collapse = ", "))
if (!all(need2 %in% names(a2))) stop("GSE255174 series matrix lacks fields: ", paste(setdiff(need2, names(a2)), collapse = ", "))
a1 <- a1[, .(dataset, gsm, title, dsp_id, patient = patientid, uip = get("uip in/out"), region = component2, segment,
             area = as.numeric(area), nuclei = as.numeric(nuclei), raw, trimmed, stitched, aligned)]
a1[, `:=`(condition = "UIP+LUSC", group = fcase(
  region == "fibrosis", "Fibrosis (tumour inside UIP)", region == "normal", "Non-fibrotic lung (tumour outside UIP)",
  region == "core_tumor", paste0("Tumour core, ", uip, "side UIP"),
  region == "tumor_stroma_interface_fullroi", paste0("Tumour-stroma interface, ", uip, "side UIP"),
  region == "tumor_interface", paste0("Interface PanCK+, ", uip, "side UIP"),
  region == "stroma_interface", paste0("Interface PanCK-, ", uip, "side UIP")))]
if (anyNA(a1$group)) stop("Unexpected region types in GSE305762: ", paste(unique(a1[is.na(group)]$region), collapse = ", "))
info <- fread(DS$GSE255174$info, skip = 1, header = TRUE, sep = "\t", fill = TRUE, quote = "")
setnames(info, 1, "title")
if (!all(c("AOISurfaceArea", "AOINucleiCount") %in% names(info))) stop("Unexpected column names in the additional information table of GSE255174")
info <- info[title %in% a2$title, .(title, area = as.numeric(AOISurfaceArea), nuclei = as.numeric(AOINucleiCount))]
if (anyDuplicated(a2$title) || anyDuplicated(info$title)) stop("AOI names of GSE255174 are not unique and cannot be matched to the additional information table")
a2 <- merge(a2, info, by = "title", all.x = TRUE, sort = FALSE)[match(D2$ann$gsm, gsm)]
a2 <- a2[, .(dataset, gsm, title, dsp_id, patient = get("patient id"), uip = NA_character_, region = annotation, segment = "Full ROI",
             area, nuclei, raw, trimmed, stitched, aligned, condition)]
REG2 <- c(fibrosis = "fibrosis", fibroblast = "fibroblastic foci", neutral = "uninvolved", lymphoid = "lymphoid aggregate",
          inflammatory = "inflammation", granuloma = "granuloma", airway = "airway", peripheral = "peripheral parenchyma",
          central = "central parenchyma", pleura = "pleura")
if (!all(a2$region %in% names(REG2))) stop("Unexpected region types in GSE255174: ", paste(setdiff(a2$region, names(REG2)), collapse = ", "))
# peripheral / central of NSIP are peripheral and central fibrotic regions (original design); peripheral / central of normal controls are lung parenchyma
a2[, group := paste0(fifelse(condition == "NOR", "Normal", condition), ": ",
                     fifelse(condition == "NSIP" & region %in% c("peripheral", "central"), paste(region, "fibrosis"), REG2[region]))]
ANN <- rbind(a1, a2, use.names = TRUE)
M <- cbind(D1$M, D2$M)[, ANN$gsm]
say(sprintf("  GSE305762: %d AOIs, %d patients; GSE255174: %d AOIs, %d patients", nrow(a1), uniqueN(a1$patient), nrow(a2), uniqueN(a2$patient)))

# ---------- QC and normalisation ----------
say(""); say("=== (2) QC and normalisation ===")
is_neg <- grepl("^Negative", PROBES$code); is_end <- grepl("^Endogenous", PROBES$code)
NEG <- M[is_neg, , drop = FALSE]
G <- rowsum(M[is_end, , drop = FALSE], PROBES$target[is_end])                 # gene level (one probe per gene in WTA)
gm <- function(v) exp(mean(log(pmax(v, 1))))
gsd <- function(v) exp(sd(log(pmax(v, 1))))
ANN[, `:=`(neg_gm = apply(NEG, 2, gm), neg_gsd = apply(NEG, 2, gsd))]
ANN[, loq := pmax(2, neg_gm * neg_gsd^2)]
ANN[, `:=`(q3 = apply(G, 2, quantile, probs = 0.75, names = FALSE), detect = colMeans(sweep(G, 2, loq, ">")))]
ANN[, `:=`(pct_trim = 100 * trimmed / raw, pct_stitch = 100 * stitched / raw, pct_align = 100 * aligned / raw)]
ANN[, fail := {
  r <- cbind(`raw reads` = raw < QC46$min_raw, trimmed = pct_trim < QC46$pct_trim, stitched = pct_stitch < QC46$pct_stitch,
             aligned = pct_align < QC46$pct_align, `negative probes` = neg_gm < QC46$min_neg,
             nuclei = !is.na(nuclei) & nuclei < QC46$min_nuclei, area = !is.na(area) & area < QC46$min_area,
             `genes detected` = detect < QC46$min_detect, `Q3 = 0` = q3 <= 0)
  r[is.na(r)] <- TRUE
  apply(r, 1, function(z) paste(colnames(r)[z], collapse = "; "))
}]
ANN[, pass := fail == ""]
fwrite(ANN[, .(dataset, gsm, title, patient, condition, region, segment, group, area, nuclei, raw, pct_trim, pct_stitch, pct_align,
               neg_gm, loq, q3, q3_over_neg = q3 / neg_gm, detect, pass, fail)], file.path(DIRS$tables, "46_geomx_qc.csv"))
print(ANN[, .(regions = .N, pass = sum(pass), median_aligned = median(aligned), median_q3_over_neg = round(median(q3 / neg_gm), 2),
              median_detect = round(median(detect), 3)), by = dataset])
if (any(!ANN$pass)) { say("  AOIs failing QC:"); print(ANN[pass == FALSE, .(dataset, gsm, patient, group, raw, detect = round(detect, 3), fail)]) }
A <- ANN[pass == TRUE]
left <- A[, .(patients = uniqueN(patient), regions = .N), by = .(dataset, group)]
norm_ds <- function(gse) {                                              # Q3 normalisation within each data set
  ids <- A[dataset == gse]$gsm; q <- A[dataset == gse]$q3; sc <- exp(mean(log(q)))
  list(norm = sweep(G[, ids, drop = FALSE], 2, q, "/") * sc, bg = A[dataset == gse]$neg_gm / q * sc)
}

# ---------- Deconvolution and scores ----------
say(""); say("=== (3) SpatialDecon and marker gene score ===")
profile_of <- function(key) { p <- REFS[[key]]$ref@phi.cs; sweep(p, 2, colSums(p), "/") * 1e6 }
X_NOMAL <- profile_of("noMalignant"); X_FULL <- profile_of("full")
if (!all(MYELOID_DEN %in% colnames(X_NOMAL))) stop("Myeloid types missing from the reference: ", paste(setdiff(MYELOID_DEN, colnames(X_NOMAL)), collapse = ", "))
decon <- function(norm, bg, X) {
  bgm <- matrix(bg, nrow = nrow(norm), ncol = ncol(norm), byrow = TRUE, dimnames = dimnames(norm))
  r <- SpatialDecon::spatialdecon(norm = norm, bg = bgm, X = X, align_genes = TRUE)
  b <- r$beta
  if (!identical(colnames(b), colnames(norm))) stop("AOI order of the SpatialDecon output differs from the input")
  list(beta = b, genes = length(intersect(rownames(norm), rownames(X))))
}
OUT <- list(); KEEP <- list()
for (gse in names(DS)) {
  nd <- norm_ds(gse); a <- A[dataset == gse]
  tum <- grepl("^(Tumour|Interface)", a$group)                           # tumour-related regions use the reference with malignant cells
  beta <- matrix(NA_real_, nrow = ncol(X_FULL), ncol = nrow(a), dimnames = list(colnames(X_FULL), a$gsm))
  if (any(!tum)) { r <- decon(nd$norm[, !tum, drop = FALSE], nd$bg[!tum], X_NOMAL); beta[rownames(r$beta), colnames(r$beta)] <- r$beta; ng <- r$genes }
  if (any(tum))  { r <- decon(nd$norm[, tum, drop = FALSE], nd$bg[tum], X_FULL);    beta[rownames(r$beta), colnames(r$beta)] <- r$beta; ng <- r$genes }
  say(sprintf("  %s: %d AOIs; %d genes shared with the reference", gse, nrow(a), ng))
  den <- colSums(beta[MYELOID_DEN, , drop = FALSE], na.rm = TRUE)
  lx <- log2(nd$norm + 1)
  g <- intersect(MARKERS, rownames(lx))
  if (length(g) < 5L) stop(gse, ": fewer than 5 usable marker genes")
  z <- (lx[g, , drop = FALSE] - rowMeans(lx[g, , drop = FALSE])) / apply(lx[g, , drop = FALSE], 1, sd)
  o <- data.table(gsm = a$gsm, beta_spp1 = beta[SPP1_LABEL, ], beta_myeloid = den,
                  share_spp1 = fifelse(den > 0, beta[SPP1_LABEL, ] / den, NA_real_), marker_score = colMeans(z), n_markers = length(g),
                  cxcl9_spp1 = lx["CXCL9", ] - lx["SPP1", ])
  o <- cbind(o, as.data.table(t(lx[SHOW_GENES, , drop = FALSE])))
  OUT[[gse]] <- o; KEEP[[gse]] <- list(norm = nd$norm, bg = nd$bg, beta = beta)
}
R <- merge(A[, .(dataset, gsm, title, patient, condition, uip, region, segment, group, nuclei, detect)], rbindlist(OUT), by = "gsm", sort = FALSE)
R[, y := lg(share_spp1)]
# Tumour cores and PanCK+ segments: the reference has no squamous malignant cells, so deconvolved proportions are not used for comparisons
R[grepl("^(Tumour core|Interface PanCK\\+)", group), `:=`(share_spp1 = NA_real_, y = NA_real_)]
fwrite(R, file.path(DIRS$tables, "46_geomx_regions.csv"))
saveRDS(KEEP, file.path(DIRS$interim, "geomx46.rds"))
say(sprintf("  Spearman correlation of deconvolved share and marker gene score (AOI level): %s", paste(R[!is.na(share_spp1), sprintf("%s %.2f", dataset[1], cor(share_spp1, marker_score, method = "spearman")), by = dataset]$V1, collapse = "; ")))

# ---------- Patient-level comparisons ----------
say(""); say("=== (4) Patient-level comparisons ===")
P <- R[, .(regions = .N, y = mean(y, na.rm = TRUE), share_spp1 = mean(share_spp1, na.rm = TRUE), marker_score = mean(marker_score),
           cxcl9_spp1 = mean(cxcl9_spp1), SPP1 = mean(SPP1), MMP7 = mean(MMP7), KRT17 = mean(KRT17)), by = .(dataset, patient, condition, group)]
P[is.nan(y), `:=`(y = NA_real_, share_spp1 = NA_real_)]
fwrite(P, file.path(DIRS$tables, "46_geomx_patients.csv"))
two_group <- function(dat, case, ctrl, metric, label, family) {
  d <- dat[group %in% c(case, ctrl) & !is.na(get(metric)), .(v = mean(get(metric))), by = .(patient, is_case = group %in% case)]
  n1 <- sum(d$is_case); n0 <- sum(!d$is_case)
  row <- data.table(family = family, dataset = dat$dataset[1], comparison = label, metric = metric, design = "between patients", n_case = n1, n_ctrl = n0)
  if (n1 >= 2L && n0 >= 2L) {
    f <- lm(v ~ is_case, d); ci <- confint(f)["is_caseTRUE", ]
    row <- cbind(row, data.table(mean_case = mean(d[is_case == TRUE]$v), mean_ctrl = mean(d[is_case == FALSE]$v),
                                 estimate = coef(f)[["is_caseTRUE"]], se = summary(f)$coefficients["is_caseTRUE", 2], ci_lo = ci[1], ci_hi = ci[2],
                                 p = summary(f)$coefficients["is_caseTRUE", 4]))
  }
  row
}
paired <- function(dat, case, ctrl, metric, label, family) {
  d <- dcast(dat[group %in% c(case, ctrl) & !is.na(get(metric)), .(v = mean(get(metric))), by = .(patient, k = fifelse(group %in% case, "case", "ctrl"))],
             patient ~ k, value.var = "v")
  row <- data.table(family = family, dataset = dat$dataset[1], comparison = label, metric = metric, design = "paired within patient")
  if (all(c("case", "ctrl") %in% names(d))) {
    d <- d[!is.na(case) & !is.na(ctrl)]
    row[, `:=`(n_case = nrow(d), n_ctrl = nrow(d))]
    if (nrow(d) >= 2L) {
      t <- t.test(d$case, d$ctrl, paired = TRUE)
      row <- cbind(row, data.table(mean_case = mean(d$case), mean_ctrl = mean(d$ctrl), estimate = unname(t$estimate), se = unname(t$stderr),
                                   ci_lo = t$conf.int[1], ci_hi = t$conf.int[2], p = t$p.value))
    }
  }
  row
}
P1 <- P[dataset == "GSE305762"]; P2 <- P[dataset == "GSE255174"]
NORM2 <- c("Normal: peripheral parenchyma", "Normal: central parenchyma")           # lung parenchyma regions of normal controls (without airways and pleura)
TESTS <- list()
for (m in c("y", "marker_score")) {
  TESTS[[length(TESTS) + 1L]] <- two_group(P1, "Fibrosis (tumour inside UIP)", "Non-fibrotic lung (tumour outside UIP)", m,
                                           "UIP+LUSC: fibrosis vs non-fibrotic lung", "primary")
  TESTS[[length(TESTS) + 1L]] <- two_group(P2, c("IPF: fibrosis", "IPF: fibroblastic foci"), NORM2, m,
                                           "IPF: fibrosis and fibroblastic foci vs normal parenchyma", "primary")
  TESTS[[length(TESTS) + 1L]] <- two_group(P2, "IPF: uninvolved", NORM2, m, "IPF: uninvolved vs normal parenchyma", "secondary")
  TESTS[[length(TESTS) + 1L]] <- paired(P2, c("IPF: fibrosis", "IPF: fibroblastic foci"), "IPF: uninvolved", m,
                                        "IPF: fibrosis and fibroblastic foci vs uninvolved", "secondary")
  TESTS[[length(TESTS) + 1L]] <- two_group(P2, "CHP: fibrosis", NORM2, m, "CHP: fibrosis vs normal parenchyma", "specificity")
  TESTS[[length(TESTS) + 1L]] <- two_group(P2, c("NSIP: peripheral fibrosis", "NSIP: central fibrosis"), NORM2, m,
                                           "NSIP: fibrosis vs normal parenchyma", "specificity")
}
for (m in c("y", "marker_score", "cxcl9_spp1"))
  TESTS[[length(TESTS) + 1L]] <- two_group(P1, "Interface PanCK-, inside UIP", "Interface PanCK-, outside UIP", m,
                                           "UIP+LUSC: tumour stroma (PanCK-), inside vs outside UIP", "tumour")
for (m in c("marker_score", "cxcl9_spp1")) {
  TESTS[[length(TESTS) + 1L]] <- two_group(P1, "Tumour-stroma interface, inside UIP", "Tumour-stroma interface, outside UIP", m,
                                           "UIP+LUSC: tumour-stroma interface, inside vs outside UIP", "tumour")
  TESTS[[length(TESTS) + 1L]] <- two_group(P1, "Tumour core, inside UIP", "Tumour core, outside UIP", m,
                                           "UIP+LUSC: tumour core, inside vs outside UIP", "tumour")
}
# Check that the processing works: MMP7 (IPF marker) should be higher in fibrotic regions than in non-fibrotic lung
TESTS[[length(TESTS) + 1L]] <- two_group(P1, "Fibrosis (tumour inside UIP)", "Non-fibrotic lung (tumour outside UIP)", "MMP7",
                                         "UIP+LUSC: fibrosis vs non-fibrotic lung", "positive control")
TESTS[[length(TESTS) + 1L]] <- two_group(P2, c("IPF: fibrosis", "IPF: fibroblastic foci"), NORM2, "MMP7",
                                         "IPF: fibrosis and fibroblastic foci vs normal parenchyma", "positive control")
TESTS <- rbindlist(TESTS, fill = TRUE)
# Inverse-variance pooling of "fibrotic region vs non-fibrotic lung" of the two data sets
pool <- TESTS[family == "primary" & !is.na(se), {
  w <- 1 / se^2; est <- sum(w * estimate) / sum(w); s <- sqrt(1 / sum(w))
  .(family = "primary", dataset = "pooled", comparison = "Fibrotic region vs non-fibrotic lung (inverse-variance pooled, 2 datasets)",
    design = "between patients", n_case = sum(n_case), n_ctrl = sum(n_ctrl), estimate = est, se = s,
    ci_lo = est - qnorm(0.975) * s, ci_hi = est + qnorm(0.975) * s, p = 2 * pnorm(-abs(est / s)), n_datasets = .N)
}, by = metric][n_datasets == 2L][, n_datasets := NULL]
TESTS <- rbind(TESTS, pool, fill = TRUE)
MLAB <- c(y = "SPP1+ share of myeloid (logit)", marker_score = "SPP1+ marker score (z)", cxcl9_spp1 = "log2(CXCL9 / SPP1)")
TESTS[, metric := fifelse(metric %in% names(MLAB), MLAB[metric], paste0(metric, " (log2)"))]
fwrite(TESTS, file.path(DIRS$tables, "46_geomx_tests.csv"))
print(TESTS[, .(family, dataset, comparison, metric, n = paste(n_case, n_ctrl, sep = " vs "), estimate = round(estimate, 2),
                lo = round(ci_lo, 2), hi = round(ci_hi, 2), p = signif(p, 2))])
say("Only 3 patients per group in each data set: read only directions, differences and intervals above.")

# ---------- Figures ----------
say(""); say("=== Figures ===")
ord1 <- c("Non-fibrotic lung (tumour outside UIP)", "Fibrosis (tumour inside UIP)", "Interface PanCK-, outside UIP", "Interface PanCK-, inside UIP",
          "Tumour-stroma interface, outside UIP", "Tumour-stroma interface, inside UIP", "Tumour core, outside UIP", "Tumour core, inside UIP")
ord2 <- c(NORM2, "IPF: uninvolved", "IPF: fibrosis", "IPF: fibroblastic foci", "CHP: uninvolved", "CHP: fibrosis", "NSIP: peripheral fibrosis",
          "NSIP: central fibrosis")
panel <- function(dat, ord, metric, ylab, title) {
  d <- dat[group %in% ord & !is.na(get(metric))]
  d[, `:=`(g = factor(group, ord), v = get(metric))]
  pm <- d[, .(v = mean(v)), by = .(patient, g)]
  ggplot(d, aes(g, v)) +
    geom_point(aes(colour = patient), size = 0.9, alpha = 0.55, position = position_jitter(width = 0.12, height = 0, seed = SEED)) +
    geom_point(data = pm, aes(colour = patient), size = 2.6, shape = 18) +
    stat_summary(data = pm, fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.25, colour = "grey25") +
    scale_colour_manual(values = rep(PAL, length.out = uniqueN(d$patient)), guide = "none") +
    scale_x_discrete(labels = function(x) gsub(", | \\(|: ", "\n", sub("\\)$", "", x)), drop = FALSE) +
    labs(x = NULL, y = ylab, title = title) + theme_paper(base_size = 8) +
    theme(axis.text.x = element_text(size = 6, angle = 35, hjust = 1, vjust = 1))
}
fig <- wrap_plots(
  panel(R[dataset == "GSE305762"], ord1[1:4], "share_spp1", "SPP1+ share of myeloid (SpatialDecon)", "A  UIP with squamous carcinoma (GSE305762)"),
  panel(R[dataset == "GSE305762"], ord1, "marker_score", "SPP1+ marker score (z)", "B  Marker score, all region types"),
  panel(R[dataset == "GSE255174"], ord2, "share_spp1", "SPP1+ share of myeloid (SpatialDecon)", "C  Fibrosing ILDs without tumour (GSE255174)"),
  panel(R[dataset == "GSE255174"], ord2, "marker_score", "SPP1+ marker score (z)", "D  Marker score"),
  panel(R[dataset == "GSE305762"], ord1[3:8], "cxcl9_spp1", "log2(CXCL9 / SPP1)", "E  Macrophage polarity in tumour regions"),
  ncol = 2) +
  plot_annotation(caption = paste0(
    "GeoMx whole-transcriptome regions passing QC. Small points: regions; diamonds: patient means (one colour per patient); bars: mean of patient means.\n",
    "SPP1+ share: SPP1+ macrophage / (SPP1+ macrophage + macrophage + monocyte + cDC), SpatialDecon with the study's single-cell reference; ",
    "not shown for tumour core and PanCK+ segments (no squamous malignant profile in the reference).\n",
    "Marker score: mean z-score of ", paste(MARKERS, collapse = ", "), " across the regions of each dataset."),
    theme = theme(plot.caption = element_text(size = 6.5, colour = "grey45", hjust = 0)))
save_fig(fig, "fig9b_geomx_fibrosis_tumor", width = 12, height = 12.5)
say(""); say("Patients and AOIs passing QC per group:"); print(left[order(dataset, group)])
log_stop()
