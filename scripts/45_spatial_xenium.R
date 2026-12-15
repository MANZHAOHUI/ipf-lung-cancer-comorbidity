# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 45: spatial validation -- abundance of SPP1+ macrophages in situ, relation to pathological grade, spatial neighbours (Xenium, GSE250346)
#
# Data: lung Xenium data of Vannan 2025 Nat Genet (343-gene panel; Seurat object version 082024 after the authors corrected the gene decoding error),
#   45 samples (tissue microarray cores), controls and several ILDs; the authors' cell types final_CT include "SPP1+ Macrophages".
#   Pathology annotations (GSE250346_HE_annotations): regions outlined by a pathologist on H&E; the csv gives the region(s) each cell falls in
#   (a cell can fall in several overlapping regions and is counted in each). Note: the sample names of the annotation csv are the authors' corrected names and can differ from
#   the sample names in the Seurat object, so the two are analysed separately and not joined by cell.
#   The authors' cell type annotation is used directly: with only 343 genes, a re-annotation would not be more reliable than the authors'; whether the SPP1+ macrophages correspond
#   to the SPP1+ state of the single-cell layer of this study is checked by the fraction with SPP1 detected (see log).
#
# Analyses (pre-specified):
#   Primary (pathological grade): only the remodelling axis of the alveolar parenchyma, grade 0 = Normal Alveoli, 1 = Minimally Remodeled Alveoli, 2 = Fibrosis,
#     3 = Severe Fibrosis / Advanced Remodeling / Microscopic Honeycombing. Cell counts are combined per "sample x grade" unit;
#     linear regression of the empirical logit (0.5 added to counts) of SPP1+ macrophages among all cells on grade, with sample fixed effects (only regions within the same sample are compared);
#     >= 50 cells per unit. The logit difference per grade, 95% CI and P are reported. Other annotation classes (airways, vessels, granulomas, TLS, fibroblastic foci and others)
#     are described only.
#   Secondary: (1) donor level: ILD vs control (donor IDs starting with VUHD / THD are controls, consistent with the sample information of GSE227136), and IPF vs control
#     (disease_status of the Seurat object is only Control / Disease; the clinical diagnosis of each donor is taken from "clinical diagnosis" in the GEO series matrix:
#     12 IPF, 14 other ILD, 9 controls); denominators all cells and myeloid cells (macrophages, monocytes/MDM, cDC, corresponding to the myeloid lineage of the single-cell layer).
#     (2) Spearman correlation of the SPP1+ proportion with the percent_pathology given by the authors in ILD samples.
#     (3) Spatial neighbours: within each sample, the 10 nearest neighbours by cell centroid (RANN); for each neighbour cell type,
#         log2(proportion among neighbours of SPP1+ macrophages / proportion of that type among all cells of the sample); ILD samples with >= 20 SPP1+ cells take part;
#         one-sample t test of the mean across samples, and paired t test against interstitial macrophages (Interstitial Macrophages) of the same sample,
#         to separate neighbours "specific to SPP1+" from those "shared by macrophages"; BH correction across neighbour types.
#     (4) The primary analysis and (1) are repeated after removing the donor overlapping with the single-cell discovery cohorts (VUILD48, also in GSE135893).
#
# Input: Seurat object, HE_annotations/ (unpacked by 07) and series matrix (downloaded by 07) under DIRS$raw/GSE250346/
# Output: DIRS$tables/45_samples.csv, 45_pathology_units.csv, 45_tests.csv, 45_neighborhood.csv
#       DIRS$figures/fig9_spatial_xenium.(png|pdf)
# Environment: Windows + RStudio (project RStudio project). Reading the Seurat object needs about 10-15 GB of memory and a few minutes; the rest 10-20 minutes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "45_spatial_xenium"
log_start(SCRIPT_NAME)
for (p in c("data.table", "SeuratObject", "RANN", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages(library(data.table))
say_config()

SPP1_X    <- "SPP1+ Macrophages"
IM_X      <- "Interstitial Macrophages"
MYELOID_X <- c("SPP1+ Macrophages", "Interstitial Macrophages", "Alveolar Macrophages", "Macrophages - IFN-activated",
               "Monocytes/MDMs", "Proliferating Myeloid", "cDCs", "Migratory DCs", "Langerhans cells")
GRADE <- c("Normal Alveoli" = 0, "Minimally Remodeled Alveoli" = 1, "Fibrosis" = 2,
           "Severe Fibrosis" = 3, "Advanced Remodeling" = 3, "Microscopic Honeycombing" = 3)
MIN_UNIT  <- 50L
K_NB      <- 10L
MIN_FOCAL <- 20L
OVERLAP_DONORS <- "VUILD48"
elogit <- function(x, n) log((x + 0.5) / (n - x + 0.5))
patient_of <- function(s) sub("^([A-Za-z]+[0-9]+).*$", "\\1", s)

f_rds <- file.path(DIRS$raw, "GSE250346", "GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds")
f_he  <- file.path(DIRS$raw, "GSE250346", "HE_annotations", "GSE250346_HE_annotations", "cells_partitioned_by_annotation.csv")
f_sm  <- file.path(DIRS$raw, "GSE250346", "GSE250346_series_matrix.txt.gz")
for (f in c(f_rds, f_he, f_sm)) if (!file.exists(f)) stop("Missing ", f, "; run 07_download_extra.R first")

# Clinical diagnosis of each donor: one "clinical diagnosis: ..." field per sample in the series matrix; sample titles start with the donor ID
read_dx <- function(f) {
  x <- readLines(gzfile(f), warn = FALSE)
  sp <- function(l) gsub('"', "", strsplit(l, "\t", fixed = TRUE)[[1]][-1])
  ti <- sp(grep("^!Sample_title", x, value = TRUE))
  ch <- lapply(grep("^!Sample_characteristics_ch1", x, value = TRUE), sp)
  dx <- vapply(seq_along(ti), function(i) {
    v <- vapply(ch, function(r) r[i], ""); v <- v[startsWith(v, "clinical diagnosis:")]
    if (length(v) != 1L) NA_character_ else trimws(sub("^clinical diagnosis:", "", v))
  }, "")
  d <- unique(data.table(patient = patient_of(sub("_.*$", "", ti)), dx = dx))
  if (anyNA(d$dx)) stop("Samples without clinical diagnosis in the series matrix: ", paste(d$patient[is.na(d$dx)], collapse = ", "))
  if (anyDuplicated(d$patient)) stop("Donors with different diagnoses in the series matrix: ", paste(d$patient[duplicated(d$patient)], collapse = ", "))
  d
}

# ---------- (1) Seurat object: metadata and SPP1 check ----------
say("=== (1) Reading the Seurat object ===")
t0 <- Sys.time()
obj <- readRDS(f_rds)
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
need <- c("sample", "patient", "sample_type", "sample_affect", "disease_status", "percent_pathology", "final_CT", "x_centroid", "y_centroid")
if (length(setdiff(need, names(md)))) stop("Metadata lacks columns: ", paste(setdiff(need, names(md)), collapse = ", "))
cnt <- SeuratObject::LayerData(obj, assay = SeuratObject::DefaultAssay(obj), layer = "counts")
say(sprintf("  %s cells, %d genes, %d samples; %.1f min", format(nrow(md), big.mark = ","), nrow(cnt), uniqueN(md$sample),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (!"SPP1" %in% rownames(cnt)) stop("SPP1 is not on the panel")
md[, spp1_pos := as.numeric(cnt["SPP1", md$cell]) > 0]
rm(obj, cnt); invisible(gc())
md[, `:=`(sample = as.character(sample), patient = as.character(patient), final_CT = as.character(final_CT),
          percent_pathology = suppressWarnings(as.numeric(as.character(percent_pathology))))]
if (!SPP1_X %in% md$final_CT) stop("Not in final_CT: ", SPP1_X)
say("  Fraction with SPP1 detected (check of the SPP1+ macrophage annotation):")
print(md[final_CT %in% MYELOID_X, .(cells = .N, spp1_detected = round(mean(spp1_pos), 3)), by = final_CT][order(-spp1_detected)])
md[, control := grepl("^(VUHD|THD)", patient)]
dxt <- read_dx(f_sm)
say(sprintf("  series matrix: clinical diagnosis of %d donors", nrow(dxt))); print(dxt[, .N, by = dx][order(-N)])
md[dxt, dx := i.dx, on = "patient"]
if (anyNA(md$dx)) stop("No diagnosis in the series matrix for the following donors: ", paste(unique(md$patient[is.na(md$dx)]), collapse = ", "))
if (md[, any(control != (dx == "Control"))]) stop("Donor IDs (VUHD / THD = control) disagree with the diagnoses of the series matrix")
md[, ipf := dx == "IPF"]
smp <- md[, .(cells = .N, n_myeloid = sum(final_CT %in% MYELOID_X), n_spp1 = sum(final_CT == SPP1_X)),
          by = .(sample, patient, sample_type, sample_affect, disease_status, dx, percent_pathology, control, ipf)][order(sample)]
if (anyDuplicated(smp$sample)) stop("A sample corresponds to several sample attributes: ", paste(smp$sample[duplicated(smp$sample)], collapse = ", "))
say("  Sample information (for checking):")
print(smp)
if (!any(smp$ipf)) stop("No sample diagnosed as IPF")
if (!any(smp$control)) stop("No control donor starting with VUHD / THD")
fwrite(smp, file.path(DIRS$tables, "45_samples.csv"))

tests <- list()
lm_row <- function(f, d, term, label, n_units) {
  m <- lm(f, data = d); co <- summary(m)$coefficients; ci <- confint(m)
  if (!term %in% rownames(co)) return(NULL)
  data.table(analysis = label, n_units = n_units, estimate = co[term, 1], ci_lo = ci[term, 1], ci_hi = ci[term, 2], p = co[term, 4])
}

# ---------- (2) Pathological grade (primary analysis) ----------
say(""); say("=== (2) Pathological grade ===")
he <- fread(f_he)
need <- c("sample", "annotation_type_instance", "Annotation_Type", "final_CT")
if (length(setdiff(need, names(he)))) stop("Pathology annotation table lacks columns: ", paste(setdiff(need, names(he)), collapse = ", "))
he[, patient := patient_of(sample)]
desc <- he[, .(cells = .N, n_spp1 = sum(final_CT == SPP1_X), n_myeloid = sum(final_CT %in% MYELOID_X), samples = uniqueN(sample)),
           by = Annotation_Type][, pct_spp1 := 100 * n_spp1 / cells][order(-pct_spp1)]
say("  Proportion of SPP1+ macrophages in each annotation class (descriptive):"); print(desc, digits = 3)
miss_g <- setdiff(names(GRADE), unique(he$Annotation_Type))
if (length(miss_g)) stop("Classes needed for grading are missing from the pathology annotations: ", paste(miss_g, collapse = ", "))
he[, grade := GRADE[Annotation_Type]]
pg <- he[!is.na(grade), .(n = .N, n_spp1 = sum(final_CT == SPP1_X)), by = .(sample, patient, grade)][n >= MIN_UNIT]
pg[, `:=`(y = elogit(n_spp1, n), pct = 100 * n_spp1 / n)]
pg <- pg[sample %in% pg[, uniqueN(grade), by = sample][V1 >= 2, sample]]          # only samples with at least two grades are kept
fwrite(pg, file.path(DIRS$tables, "45_pathology_units.csv"))
say(sprintf("  In the grade test: %d samples, %d sample x grade units", uniqueN(pg$sample), nrow(pg)))
tests$grade <- lm_row(y ~ grade + factor(sample), pg, "grade", "Primary: SPP1+ / all cells per pathology grade (within sample)", uniqueN(pg$sample))
pg_ild <- pg[!grepl("^(VUHD|THD)", patient)]
tests$grade_ild <- lm_row(y ~ grade + factor(sample), pg_ild, "grade", "Pathology grade, ILD samples only", uniqueN(pg_ild$sample))
pg_s <- pg[!patient %in% OVERLAP_DONORS]
tests$grade_s <- lm_row(y ~ grade + factor(sample), pg_s, "grade", paste("Pathology grade, excluding", paste(OVERLAP_DONORS, collapse = ", ")), uniqueN(pg_s$sample))

# ---------- (3) Donor level and percent_pathology ----------
say(""); say("=== (3) Donor-level comparisons ===")
don <- smp[, .(cells = sum(cells), n_myeloid = sum(n_myeloid), n_spp1 = sum(n_spp1), control = control[1], ipf = any(ipf)), by = patient]
grp_test <- function(d, case_rule, label) {
  d <- d[control | eval(case_rule)]
  d[, case := !control]
  out <- list()
  for (den in c("cells", "n_myeloid")) {
    dd <- d[get(den) >= MIN_UNIT][, y := elogit(n_spp1, get(den))]
    if (sum(dd$case) < 3 || sum(!dd$case) < 3) next
    r <- lm_row(y ~ case, dd, "caseTRUE", sprintf("%s, SPP1+ / %s", label, if (den == "cells") "all cells" else "myeloid"), nrow(dd))
    r[, `:=`(mean_case = dd[case == TRUE, mean(n_spp1 / get(den))], mean_ctrl = dd[case == FALSE, mean(n_spp1 / get(den))])]
    out[[den]] <- r
  }
  rbindlist(out)
}
tests$ild <- grp_test(don, quote(!control), "ILD vs control (donor)")
tests$ipf <- grp_test(don, quote(ipf), "IPF vs control (donor)")
tests$ild_s <- grp_test(don[!patient %in% OVERLAP_DONORS], quote(!control), paste("ILD vs control (donor), excluding", paste(OVERLAP_DONORS, collapse = ", ")))
sp <- smp[control == FALSE & !is.na(percent_pathology) & cells >= MIN_UNIT]
ct <- suppressWarnings(cor.test(sp$n_spp1 / sp$cells, sp$percent_pathology, method = "spearman"))
tests$pathology <- data.table(analysis = "ILD samples: SPP1+ / all cells vs percent_pathology (Spearman rho)", n_units = nrow(sp),
                              estimate = unname(ct$estimate), ci_lo = NA_real_, ci_hi = NA_real_, p = ct$p.value)

# ---------- (4) Spatial neighbours ----------
say(""); say("=== (4) Spatial neighbours (k = ", K_NB, ") ===")
nb <- list()
for (s in unique(md[control == FALSE, sample])) {
  d <- md[sample == s & is.finite(x_centroid) & is.finite(y_centroid)]
  if (d[final_CT == SPP1_X, .N] < MIN_FOCAL) next
  nn <- RANN::nn2(as.matrix(d[, .(x_centroid, y_centroid)]), k = K_NB + 1L)$nn.idx[, -1, drop = FALSE]
  bg <- d[, .(bg = .N / nrow(d)), by = final_CT]
  for (fc in c(SPP1_X, IM_X)) {
    w <- which(d$final_CT == fc)
    if (length(w) < MIN_FOCAL) next
    nbt <- d$final_CT[as.vector(nn[w, ])]
    ob <- data.table(final_CT = nbt)[, .(obs = .N / length(nbt)), by = final_CT]
    x <- merge(bg, ob, by = "final_CT", all.x = TRUE)
    x[is.na(obs), obs := 0]
    x[, `:=`(sample = s, focal = fc, n_focal = length(w), log2_enr = log2((obs + 1e-3) / (bg + 1e-3)))]
    nb[[paste(s, fc)]] <- x
  }
}
nb <- rbindlist(nb)
nb[, patient := patient_of(sample)]
say(sprintf("  ILD samples taking part: %d (>= %d SPP1+ cells)", uniqueN(nb[focal == SPP1_X, sample]), MIN_FOCAL))
nbw <- dcast(nb, sample + final_CT ~ focal, value.var = "log2_enr")
setnames(nbw, c(SPP1_X, IM_X), c("spp1", "im"), skip_absent = TRUE)
nbt <- nbw[!is.na(spp1), {
  t1 <- if (.N >= 3) t.test(spp1) else NULL
  pr <- !is.na(im); t2 <- if (sum(pr) >= 3) t.test(spp1[pr], im[pr], paired = TRUE) else NULL
  .(n_samples = .N, mean_log2_enr = mean(spp1), p_vs_random = if (is.null(t1)) NA_real_ else t1$p.value,
    n_paired = sum(pr), mean_diff_vs_IM = if (is.null(t2)) NA_real_ else unname(t2$estimate),
    p_vs_IM = if (is.null(t2)) NA_real_ else t2$p.value)
}, by = final_CT]
nbt[, `:=`(fdr_vs_random = p.adjust(p_vs_random, "BH"), fdr_vs_IM = p.adjust(p_vs_IM, "BH"))]
setorder(nbt, -mean_log2_enr)
fwrite(merge(nb, nbt, by = "final_CT", all.x = TRUE), file.path(DIRS$tables, "45_neighborhood.csv"))
say("  Neighbour enrichment of SPP1+ macrophages (mean log2 across samples):")
print(nbt[, .(final_CT, n_samples, mean_log2_enr = round(mean_log2_enr, 2), fdr_vs_random = signif(fdr_vs_random, 2),
              mean_diff_vs_IM = round(mean_diff_vs_IM, 2), fdr_vs_IM = signif(fdr_vs_IM, 2))])

tests <- rbindlist(tests, fill = TRUE)
fwrite(tests, file.path(DIRS$tables, "45_tests.csv"))
say(""); say("=== Summary of tests ===")
print(tests[, .(analysis, n_units, estimate = round(estimate, 3), ci = fifelse(is.na(ci_lo), "", sprintf("%.3f to %.3f", ci_lo, ci_hi)),
                p = signif(p, 3))])

# ---------- (5) Figures ----------
pA <- ggplot(pg, aes(grade, pct, group = sample)) + geom_line(colour = "grey75", linewidth = 0.3) +
  geom_point(aes(colour = grepl("^(VUHD|THD)", patient)), size = 1) +
  stat_summary(aes(group = 1), fun = median, geom = "line", colour = PAL[2], linewidth = 1) +
  scale_colour_manual(values = c(`TRUE` = "grey50", `FALSE` = PAL[1]), labels = c(`TRUE` = "Control", `FALSE` = "ILD"), name = NULL) +
  scale_x_continuous(breaks = 0:3, labels = c("Normal", "Minimally\nremodeled", "Fibrosis", "Severe /\nadvanced"), expand = expansion(add = 0.3)) +
  labs(x = "Pathology grade (H&E)", y = "SPP1+ macrophages (% of cells)", title = "A  Pathology grade",
       subtitle = sprintf("per grade: logit +%.2f (%.2f to %.2f); P = %.2g", tests[1]$estimate, tests[1]$ci_lo, tests[1]$ci_hi, tests[1]$p)) +
  theme_paper() + theme(legend.position = "bottom")
pdn <- don[cells >= MIN_UNIT][, grp := factor(fifelse(control, "Control", fifelse(ipf, "IPF", "Other ILD")), c("Control", "IPF", "Other ILD"))]
pB <- ggplot(pdn, aes(grp, 100 * n_spp1 / cells)) + geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey40") +
  geom_jitter(width = 0.15, size = 1.2, colour = PAL[1]) +
  labs(x = NULL, y = "SPP1+ macrophages (% of cells)", title = "B  Donor level") + theme_paper()
pc <- nbt[!is.na(p_vs_IM) & !final_CT %in% c(SPP1_X, IM_X)][order(mean_diff_vs_IM)]   # the two focal cell types themselves are not shown as neighbour types
pc[, final_CT := factor(final_CT, final_CT)]
pC <- ggplot(pc, aes(mean_diff_vs_IM, final_CT, fill = fdr_vs_IM < 0.05)) + geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = c(`TRUE` = PAL[2], `FALSE` = "grey75"), labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "n.s."), name = NULL) +
  labs(x = "log2 enrichment, SPP1+ vs interstitial macrophages", y = NULL, title = "C  Spatial neighbours (k = 10)") +
  theme_paper() + theme(legend.position = "bottom")
save_fig(pA | pB | pC, "fig9_spatial_xenium", width = 15, height = 5.5)
log_stop()
