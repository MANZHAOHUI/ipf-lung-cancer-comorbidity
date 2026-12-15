# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 31: tissue layer -- group comparisons, lung function and survival associations of SPP1+ macrophage abundance in bulk cohorts
#
# Input: 30_bulk_samples.csv, 30_benchmark_samples.csv, 30_benchmark_metrics.csv from 30
#       (the leave-one-data-set-out validation includes references at the cell type and the state level; the text uses the cell type level, the state level is only compared in a supplementary figure;
#        lung adenocarcinoma also has a leave-one-patient-out validation)
#
# Measures (pre-specified by tissue type in 30): SPP1+ macrophages as a share of myeloid cells for non-tumour lung cohorts; SPP1+ macrophages as a share of all cells for tumour cohorts
#       (in tumours the estimate of other macrophages is distorted, so a share with them as denominator would be inflated). Both are logit-transformed (truncated at [1e-4, 1 - 1e-4]) before analysis;
#       the other measure is reported as a supplementary column. The auxiliary measure is the marker gene score of 30 (mean of within-cohort z scores, without the deconvolution model; its genes come from the same single-cell data,
#       so it is not independent evidence).
# Limits of interpretation: the pseudobulk validation of 30 gives the "estimate / truth" ratio of group differences in logit, so effect sizes in bulk are read as direction and relative size,
#       not as estimates of true differences in cell proportions.
#
# Pre-specified analyses (BH correction within families):
#   Family 1 (primary, between groups): IPF vs control -- GSE150910, the two platforms of GSE47460, GSE32537 (subjects overlapping with GSE47460 removed),
#        GSE24206 (patient as unit, mean of upper and lower lobe); tumour vs normal lung -- TCGA-LUAD (paired within patients), GSE31210 (unpaired).
#   Family 2 (secondary, between groups): negative/control diseases -- COPD (the two platforms of GSE47460; SPP1+ decreases in COPD in single-cell data),
#        chronic hypersensitivity pneumonitis (GSE150910), other ILD (GSE47460, GSE32537);
#        IPF vs control in GSE32537 without removing overlapping subjects; all tumours vs all normals in TCGA-LUAD (unpaired).
#   Family 3 (lung function, within IPF patients only): FVC and DLCO percent predicted ~ SPP1+ share (per SD), adjusted for age, sex and smoking;
#        the two platforms of GSE47460, GSE32537 (overlap removed).
#   Family 4 (survival, tumours only): TCGA-LUAD OS; GSE31210 OS and relapse-free survival (cases marked by the authors as incompletely resected or with adjuvant therapy removed).
#        Cox models, SPP1+ proportion per SD, unadjusted and adjusted (age, sex, stage; plus smoking for GSE31210);
#        the proportional hazards assumption is tested with Schoenfeld residuals; the P of the SPP1+ term and the global P are reported.
#   TCGA-LUSC is not analysed: all malignant cells of the reference come from lung adenocarcinoma, so deconvolution of squamous cell carcinoma has no basis (see 30).
#
# Effect sizes between groups: mean difference in logit share (case - control; Welch t for unpaired, paired t for paired), 95% confidence interval and P;
#   Wilcoxon rank-sum / signed-rank P as a non-parametric check, and the coefficient of a covariate-adjusted linear model.
# No pooling across cohorts: the 149 LTRC samples of GSE150910 may overlap with the LTRC subjects of GSE47460 / GSE32537, which cannot be checked,
#   and pooling would overstate precision; the forest plot only shows the cohort estimates side by side.
#
# Output:
#   DIRS$tables/31_group_tests.csv        group comparisons (families 1, 2)
#   DIRS$tables/31_lung_function.csv      lung function associations (family 3)
#   DIRS$tables/31_survival.csv           Cox results (family 4)
#   DIRS$figures/fig2_bulk_validation.(png|pdf), figS_bulk_benchmark.(png|pdf), figS_bulk_tumor.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project), about 1 minute.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "31_bulk_outcomes"
log_start(SCRIPT_NAME)
for (p in c("data.table", "survival", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p)
suppressPackageStartupMessages({ library(data.table); library(survival); library(patchwork) })
say_config()

EPS <- 1e-4
lg  <- function(p) qlogis(pmin(pmax(p, EPS), 1 - EPS))
zs  <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
f_in <- function(f) { p <- file.path(DIRS$tables, f); if (!file.exists(p)) stop("Missing output of 30: ", p); p }
# fwrite writes missing values as empty strings; empty strings in character columns must be restored to NA on reading, otherwise missing sex, smoking and stage would enter the adjusted models as a category
s  <- fread(f_in("30_bulk_samples.csv"), na.strings = c("", "NA"))
bm <- fread(f_in("30_benchmark_samples.csv"))
bmm <- fread(f_in("30_benchmark_metrics.csv"))
# lx: logit of the primary measure (non-tumour lung = share of myeloid cells, tumour = share of all cells); lalt: logit of the other measure (supplementary)
s[, `:=`(lx = lg(fifelse(tissue == "tumor", frac_spp1, share_spp1)), lalt = lg(fifelse(tissue == "tumor", share_spp1, frac_spp1)))]
s[, x_primary := fifelse(tissue == "tumor", frac_spp1, share_spp1)]

# Unit of analysis: patient for GSE24206 (mean of upper and lower lobe); sample for the others
unit <- rbind(
  s[cohort != "GSE24206"],
  s[cohort == "GSE24206", .(sample = patient[1], lx = mean(lx), lalt = mean(lalt), share_spp1 = mean(share_spp1),
                            x_primary = mean(x_primary), marker_score = mean(marker_score), frac_spp1 = mean(frac_spp1), group = group[1],
                            platform = platform[1], tissue = tissue[1]),
    by = .(cohort, patient)], fill = TRUE)

COV <- list(GSE150910 = c("age", "sex", "smoke", "sample_type"), GSE47460_GPL14550 = c("age", "sex", "smoke"),
            GSE47460_GPL6480 = c("age", "sex", "smoke"), GSE32537 = c("age", "sex", "smoke"))
CONTRASTS <- rbindlist(list(
  data.table(family = "primary", cohort = c("GSE150910", "GSE47460_GPL14550", "GSE47460_GPL6480", "GSE32537", "GSE24206"),
             case = "IPF", ctrl = "Control", subset = c("all", "all", "all", "no_overlap", "all"), paired = FALSE),
  data.table(family = "primary", cohort = c("TCGA_LUAD", "GSE31210"), case = "Tumor", ctrl = "Normal",
             subset = "all", paired = c(TRUE, FALSE)),
  data.table(family = "secondary",
             cohort = c("GSE47460_GPL14550", "GSE47460_GPL6480", "GSE150910", "GSE47460_GPL14550", "GSE47460_GPL6480",
                        "GSE32537", "GSE32537", "TCGA_LUAD"),
             case = c("COPD", "COPD", "CHP", "OtherILD", "OtherILD", "OtherILD", "IPF", "Tumor"),
             ctrl = c(rep("Control", 7), "Normal"),
             subset = c(rep("all", 5), "no_overlap", "with_overlap", "all"),
             paired = FALSE)))

two_group <- function(d, var, paired) {
  if (paired) {
    w <- dcast(d, patient ~ group, value.var = var)
    w <- w[complete.cases(w)]
    tt <- t.test(w[["Tumor"]], w[["Normal"]], paired = TRUE)
    wp <- wilcox.test(w[["Tumor"]], w[["Normal"]], paired = TRUE, exact = FALSE)$p.value
    list(n_case = nrow(w), n_ctrl = nrow(w), est = unname(tt$estimate), lo = tt$conf.int[1], hi = tt$conf.int[2],
         p = tt$p.value, p_wilcox = wp)
  } else {
    a <- d[is_case == TRUE][[var]]; b <- d[is_case == FALSE][[var]]
    tt <- t.test(a, b)
    list(n_case = length(a), n_ctrl = length(b), est = mean(a) - mean(b), lo = tt$conf.int[1], hi = tt$conf.int[2],
         p = tt$p.value, p_wilcox = wilcox.test(a, b, exact = FALSE)$p.value)
  }
}
adj_model <- function(d, var, covs) {
  covs <- covs[vapply(covs, function(v) v %in% names(d), logical(1))]
  dd <- d[complete.cases(d[, c(var, "is_case", covs), with = FALSE])]
  covs <- covs[vapply(covs, function(v) uniqueN(dd[[v]]) > 1, logical(1))]
  if (!length(covs) || nrow(dd) < 10) return(list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, n = NA_integer_, covs = ""))
  f <- lm(reformulate(c("is_case", covs), var), data = dd)
  co <- summary(f)$coefficients["is_caseTRUE", ]; ci <- confint(f)["is_caseTRUE", ]
  list(est = co[[1]], lo = ci[[1]], hi = ci[[2]], p = co[[4]], n = nrow(dd), covs = paste(covs, collapse = "+"))
}

say(""); say("=== (1) Group comparisons ===")
gt <- rbindlist(lapply(seq_len(nrow(CONTRASTS)), function(i) {
  k <- CONTRASTS[i]
  d <- unit[cohort == k$cohort & group %in% c(k$case, k$ctrl)]
  if (k$subset == "no_overlap") d <- d[overlap_GSE47460 == FALSE]
  if (!nrow(d)) stop(k$cohort, " ", k$case, " vs ", k$ctrl, ": no samples")
  d[, is_case := group == k$case]
  r1 <- two_group(d, "lx", k$paired); r2 <- two_group(d, "marker_score", k$paired); r3 <- two_group(d, "lalt", k$paired)
  ra <- if (k$paired) list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, n = NA_integer_, covs = "")
        else adj_model(d, "lx", COV[[k$cohort]] %||% character(0))
  data.table(family = k$family, cohort = k$cohort, contrast = paste(k$case, "vs", k$ctrl), subset = k$subset,
             paired = k$paired, metric = fifelse(d$tissue[1] == "tumor", "SPP1+ fraction of all cells", "SPP1+ share of myeloid"),
             n_case = r1$n_case, n_ctrl = r1$n_ctrl,
             median_case = median(d[is_case == TRUE, x_primary]), median_ctrl = median(d[is_case == FALSE, x_primary]),
             diff_logit = r1$est, lo = r1$lo, hi = r1$hi, p = r1$p, p_wilcox = r1$p_wilcox,
             adj_diff_logit = ra$est, adj_lo = ra$lo, adj_hi = ra$hi, adj_p = ra$p, adj_n = ra$n, adj_covariates = ra$covs,
             score_diff = r2$est, score_lo = r2$lo, score_hi = r2$hi, score_p = r2$p,
             alt_metric_diff_logit = r3$est, alt_metric_p = r3$p)
}))
gt[, fdr := p.adjust(p, "BH"), by = family][, score_fdr := p.adjust(score_p, "BH"), by = family]
fwrite(gt, file.path(DIRS$tables, "31_group_tests.csv"))
print(gt[, .(family, cohort, contrast, subset, n_case, n_ctrl, med_case = round(median_case, 3),
             med_ctrl = round(median_ctrl, 3), diff_logit = round(diff_logit, 2), fdr = signif(fdr, 2),
             p_wilcox = signif(p_wilcox, 2), adj = round(adj_diff_logit, 2), adj_p = signif(adj_p, 2),
             score = round(score_diff, 2), score_fdr = signif(score_fdr, 2))])

say(""); say("=== (2) Lung function (within IPF patients) ===")
LF <- CJ(cohort = c("GSE47460_GPL14550", "GSE47460_GPL6480", "GSE32537"), outcome = c("fvc", "dlco"), sorted = FALSE)
lf <- rbindlist(lapply(seq_len(nrow(LF)), function(i) {
  k <- LF[i]
  d <- unit[cohort == k$cohort & group == "IPF"]
  if (k$cohort == "GSE32537") d <- d[overlap_GSE47460 == FALSE]
  d <- d[!is.na(get(k$outcome))]
  d[, `:=`(zx = zs(lx), zm = zs(marker_score))]
  covs <- c("age", "sex", "smoke")
  dd <- d[complete.cases(d[, c("zx", k$outcome, covs), with = FALSE])]
  covs <- covs[vapply(covs, function(v) uniqueN(dd[[v]]) > 1, logical(1))]
  f <- lm(reformulate(c("zx", covs), k$outcome), data = dd)
  fm <- lm(reformulate(c("zm", covs), k$outcome), data = dd)
  ct <- cor.test(d$lx, d[[k$outcome]], method = "spearman", exact = FALSE)
  data.table(cohort = k$cohort, outcome = k$outcome, n = nrow(d), rho = unname(ct$estimate), p_spearman = ct$p.value,
             beta_per_sd = coef(f)[["zx"]], lo = confint(f)["zx", 1], hi = confint(f)["zx", 2],
             p = summary(f)$coefficients["zx", 4], n_adj = nrow(dd), covariates = paste(covs, collapse = "+"),
             score_beta = coef(fm)[["zm"]], score_p = summary(fm)$coefficients["zm", 4])
}))
lf[, fdr := p.adjust(p, "BH")]
fwrite(lf, file.path(DIRS$tables, "31_lung_function.csv"))
print(lf, digits = 3)

say(""); say("=== (3) Survival (tumours) ===")
SV <- data.table(family = "primary", cohort = c("TCGA_LUAD", "GSE31210", "GSE31210"), endpoint = c("OS", "OS", "RFS"))
sv_data <- function(k) {
  d <- s[cohort == k$cohort & group == "Tumor"]
  if (k$cohort == "GSE31210") d <- d[prog_exclude == FALSE]
  tcol <- if (k$endpoint == "OS") "os_time" else "rfs_time"; ecol <- if (k$endpoint == "OS") "os_event" else "rfs_event"
  d[, `:=`(time = get(tcol) / 365.25, event = get(ecol))]
  d <- d[!is.na(time) & !is.na(event) & time > 0]
  d[, `:=`(zx = zs(lx), zm = zs(marker_score), hi_share = lx > median(lx))]
  if ("stage" %in% names(d)) d[, stage := factor(stage, levels = intersect(c("I", "II", "III", "IV"), unique(na.omit(stage))))]
  d
}
cox_row <- function(f, term) {
  sm <- summary(f)$coefficients; ci <- summary(f)$conf.int
  list(hr = ci[term, "exp(coef)"], lo = ci[term, "lower .95"], hi = ci[term, "upper .95"], p = sm[term, "Pr(>|z|)"],
       n = f$n, events = f$nevent, ph_p = cox.zph(f)$table["GLOBAL", "p"], ph_term_p = cox.zph(f)$table[term, "p"])
}
svr <- rbindlist(lapply(seq_len(nrow(SV)), function(i) {
  k <- SV[i]; d <- sv_data(k)
  covs <- c("age", "sex", "stage", if (k$cohort == "GSE31210") "smoke")
  dd <- d[complete.cases(d[, c("time", "event", "zx", covs), with = FALSE])]
  covs <- covs[vapply(covs, function(v) uniqueN(dd[[v]]) > 1, logical(1))]
  u <- cox_row(coxph(Surv(time, event) ~ zx, data = d), "zx")
  a <- cox_row(coxph(reformulate(c("zx", covs), "Surv(time, event)"), data = dd), "zx")
  m <- cox_row(coxph(reformulate(c("zm", covs), "Surv(time, event)"), data = dd), "zm")
  lr <- survdiff(Surv(time, event) ~ hi_share, data = d)
  data.table(family = k$family, cohort = k$cohort, endpoint = k$endpoint,
             n = u$n, events = u$events, hr = u$hr, lo = u$lo, hi = u$hi, p = u$p,
             adj_n = a$n, adj_events = a$events, adj_hr = a$hr, adj_lo = a$lo, adj_hi = a$hi, adj_p = a$p, adj_ph_p = a$ph_p,
             adj_ph_term_p = a$ph_term_p,
             adj_covariates = paste(covs, collapse = "+"),
             score_adj_hr = m$hr, score_adj_lo = m$lo, score_adj_hi = m$hi, score_adj_p = m$p,
             logrank_median_p = pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE))
}))
svr[, adj_fdr := p.adjust(adj_p, "BH"), by = family]
fwrite(svr, file.path(DIRS$tables, "31_survival.csv"))
print(svr[, .(family, cohort, endpoint, n, events, hr = round(hr, 2), p = signif(p, 2), adj_hr = round(adj_hr, 2),
              adj_ci = sprintf("%.2f to %.2f", adj_lo, adj_hi), adj_p = signif(adj_p, 2), adj_fdr = signif(adj_fdr, 2),
              ph_global = signif(adj_ph_p, 2), ph_spp1 = signif(adj_ph_term_p, 2), score_hr = round(score_adj_hr, 2),
              score_p = signif(score_adj_p, 2))])

# ---------- Figures ----------
say(""); say("=== Figures ===")
DS_COL <- c(GSE136831 = PAL[1], GSE135893 = PAL[2], GSE131907 = PAL[3])
COH_LAB <- c(GSE150910 = "GSE150910 (RNA-seq)", GSE47460_GPL14550 = "GSE47460 GPL14550", GSE47460_GPL6480 = "GSE47460 GPL6480",
             GSE32537 = "GSE32537", GSE24206 = "GSE24206", TCGA_LUAD = "TCGA-LUAD (RNA-seq)", GSE31210 = "GSE31210")
GRP_ORD <- c("Control", "IPF", "CHP", "OtherILD", "COPD", "Normal", "Tumor")
GRP_COL <- c(Control = "grey55", IPF = PAL[2], CHP = PAL[4], OtherILD = PAL[5], COPD = PAL[1], Normal = "grey55", Tumor = PAL[3])

# A: pseudobulk validation, each matching the primary measure used in bulk: non-tumour lung (leave one data set out, share of myeloid cells); lung adenocarcinoma (leave one patient out, share of all cells)
b1 <- rbind(bm[scheme == "leave-one-dataset-out" & level == "type" & dataset != "GSE131907" & ref_type == "SPP1+ share of myeloid"],
            bm[scheme == "leave-one-patient-out" & ref_type == "SPP1+ macrophage"], fill = TRUE)
b1[, panel := fifelse(scheme == "leave-one-patient-out", "GSE131907, leave-one-patient-out\n(fraction of all cells)",
                      paste0(dataset, ", leave-one-dataset-out\n(share of myeloid)"))]
lab <- rbind(bmm[scheme == "leave-one-dataset-out" & level == "type" & dataset != "GSE131907" & subset == "all samples" &
                   celltype == "SPP1+ share of myeloid"],
             bmm[scheme == "leave-one-patient-out" & subset == "all samples" & celltype == "SPP1+ macrophage"])
lab[, panel := fifelse(scheme == "leave-one-patient-out", "GSE131907, leave-one-patient-out\n(fraction of all cells)",
                       paste0(dataset, ", leave-one-dataset-out\n(share of myeloid)"))]
lab[, txt := sprintf("r = %.2f\nCCC = %.2f\nn = %d", pearson, ccc, n)]
pA <- ggplot(b1, aes(truth, est, colour = dataset)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.3, alpha = 0.8) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.1, vjust = 1.1, size = 2.5, lineheight = 0.9) +
  facet_wrap(~ panel, nrow = 1, scales = "free") + scale_colour_manual(values = DS_COL, guide = "none") +
  labs(x = "True value (scRNA-seq pseudobulk)", y = "Estimated (InstaPrism)",
       title = "A  Pseudobulk benchmark") + theme_paper(9)
# B: non-tumour lung cohorts
lb <- unit[tissue == "lung" & !(cohort == "GSE32537" & overlap_GSE47460 %in% TRUE)]
lb[, `:=`(group = factor(group, intersect(GRP_ORD, unique(group))), cohort = factor(COH_LAB[cohort], COH_LAB))]
pB <- ggplot(lb, aes(group, share_spp1, fill = group)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, alpha = 0.75, width = 0.65) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.5, colour = "grey20") +
  facet_wrap(~ cohort, nrow = 1, scales = "free") + scale_fill_manual(values = GRP_COL, guide = "none") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "SPP1+ share of myeloid cells", title = "B  Independent lung tissue cohorts") +
  theme_paper(9) + theme(axis.text.x = element_text(angle = 35, hjust = 1))
# C: forest plot (logit mean difference; marker gene score alongside)
fo <- gt[family == "primary" | contrast %in% c("COPD vs Control", "CHP vs Control")]
fo <- fo[!(subset %in% c("with_overlap")) & !(cohort == "TCGA_LUAD" & paired == FALSE)]
fo[, lab := sprintf("%s  %s%s", COH_LAB[cohort], contrast, fifelse(paired, " (paired)", ""))]
fo[, lab := factor(lab, rev(unique(lab)))]
fl <- rbind(fo[, .(lab, family, metric = "Deconvolution (logit)", est = diff_logit, lo, hi, fdr)],
            fo[, .(lab, family, metric = "Marker score (z)", est = score_diff, lo = score_lo, hi = score_hi, fdr = score_fdr)])
pC <- ggplot(fl, aes(est, lab, colour = family)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.4) + geom_point(size = 1.6) +
  facet_wrap(~ metric, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c(primary = "black", secondary = "grey55"), name = NULL) +
  labs(x = "Case minus control (95% CI)", y = NULL, title = "C  Effect sizes by cohort") + theme_paper(9) +
  theme(legend.position = "bottom")
# D: DLCO within IPF patients
ld <- unit[group == "IPF" & cohort %in% LF$cohort & !(cohort == "GSE32537" & overlap_GSE47460 %in% TRUE) & !is.na(dlco)]
llab <- lf[outcome == "dlco", .(cohort = factor(COH_LAB[cohort], COH_LAB), txt = sprintf("rho = %.2f\nP = %.2g", rho, p_spearman))]
ld[, cohort := factor(COH_LAB[cohort], COH_LAB)]
pD <- ggplot(ld, aes(share_spp1, dlco)) + geom_point(size = 0.9, alpha = 0.6, colour = PAL[2]) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", linewidth = 0.4) +
  geom_text(data = llab, aes(x = Inf, y = Inf, label = txt), hjust = 1.1, vjust = 1.1, size = 2.5, inherit.aes = FALSE) +
  facet_wrap(~ cohort, nrow = 1, scales = "free_x") + scale_x_continuous(labels = scales::percent) +
  labs(x = "SPP1+ share of myeloid cells", y = "DLCO (% predicted)", title = "D  Gas transfer within IPF") + theme_paper(9)
# E: tumour survival (median split, illustration only; inference from Cox)
km_df <- function(k) {
  d <- sv_data(k); f <- survfit(Surv(time, event) ~ hi_share, data = d)
  st <- rep(names(f$strata), f$strata)
  out <- data.table(time = f$time, surv = f$surv, strata = st)
  out <- rbind(data.table(time = 0, surv = 1, strata = names(f$strata)), out)
  out[, `:=`(grp = fifelse(grepl("TRUE", strata), "High", "Low"), panel = sprintf("%s %s", COH_LAB[k$cohort], k$endpoint))]
}
km <- rbindlist(lapply(c(1, 3), function(i) km_df(SV[i])))
klab <- svr[c(1, 3), .(panel = sprintf("%s %s", COH_LAB[cohort], endpoint),
                       txt = sprintf("adj. HR per SD %.2f (%.2f–%.2f)\nP = %.2g", adj_hr, adj_lo, adj_hi, adj_p))]
pE <- ggplot(km, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.5) +
  geom_text(data = klab, aes(x = 0, y = 0.05, label = txt), hjust = 0, vjust = 0, size = 2.5, inherit.aes = FALSE) +
  facet_wrap(~ panel, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c(High = PAL[2], Low = PAL[1]), name = "SPP1+ fraction") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = "Years", y = "Survival", title = "E  Lung adenocarcinoma outcome (median split shown)") +
  theme_paper(9) + theme(legend.position = "bottom")
# each row is wrapped with wrap_elements so that patchwork does not align the axes of the whole figure to the long labels of the forest plot
fig2 <- wrap_elements(full = pA) / wrap_elements(full = pB) /
  (wrap_elements(full = pC) | (wrap_elements(full = pD) / wrap_elements(full = pE))) +
  plot_layout(heights = c(1, 1.1, 2.2))
save_fig(fig2, "fig2_bulk_validation", width = 11, height = 13)

# Supplementary: leave-one-out validation -- (A) SPP1+ share with references at the two levels; (B) correlation of each cell type at the cell type level
b2 <- bm[scheme == "leave-one-dataset-out" & ref_type == "SPP1+ share of myeloid"]
b2[, level := factor(level, c("type", "state"), c("Cell-type reference (used)", "Cell-state reference"))]
lab2 <- bmm[scheme == "leave-one-dataset-out" & subset == "all samples" & celltype == "SPP1+ share of myeloid",
            .(dataset, level = factor(level, c("type", "state"), c("Cell-type reference (used)", "Cell-state reference")),
              txt = sprintf("r = %.2f\nCCC = %.2f", pearson, ccc))]
pS0 <- ggplot(b2, aes(truth, est, colour = dataset)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1, alpha = 0.8) +
  geom_text(data = lab2, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.1, vjust = 1.1, size = 2.4,
            lineheight = 0.9) +
  facet_grid(level ~ dataset) + scale_colour_manual(values = DS_COL, guide = "none") +
  labs(x = "True SPP1+ share of myeloid cells", y = "Estimated", title = "A  SPP1+ share: cell-type vs cell-state reference") +
  theme_paper(9)
pS1 <- ggplot(bmm[scheme == "leave-one-dataset-out" & level == "type" & subset == "all samples" & !is.na(pearson)],
              aes(dataset, reorder(celltype, pearson, median), fill = pearson)) +
  geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", pearson)), size = 2.2) +
  scale_fill_gradient2(low = PAL[1], mid = "white", high = PAL[2], midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
  labs(x = "Held-out dataset", y = NULL, title = "B  Cell-type reference, all cell types") + theme_paper(9)
save_fig(wrap_elements(full = pS0) | wrap_elements(full = pS1), "figS_bulk_benchmark", width = 12, height = 7)
# Supplementary: lung adenocarcinoma cohorts
tb <- unit[tissue == "tumor"]
tb[, `:=`(group = factor(group, c("Normal", "Tumor")), cohort = factor(COH_LAB[cohort], COH_LAB))]
pr <- tb[cohort == COH_LAB[["TCGA_LUAD"]], if (uniqueN(group) == 2) .SD, by = .(cohort, patient)]
pS2 <- ggplot(tb, aes(group, frac_spp1)) +
  geom_line(data = pr, aes(group = patient), colour = "grey75", linewidth = 0.2) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.7, width = 0.55, linewidth = 0.3) +
  geom_jitter(width = 0.12, size = 0.4, alpha = 0.4) + facet_wrap(~ cohort, nrow = 1) +
  scale_fill_manual(values = GRP_COL, guide = "none") + scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "SPP1+ macrophage fraction of all cells", title = "Tumour cohorts (grey lines: paired TCGA samples)") +
  theme_paper(9)
save_fig(pS2, "figS_bulk_tumor", width = 5.5, height = 3.6)
log_stop()
