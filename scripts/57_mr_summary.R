# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 57: summary of the genetic layer -- test families, multiple-testing correction and main figure of all MR tests
#
# Purpose: 52-55 each output their results; this step puts every estimate "used as a hypothesis test" into common test families, with BH correction within families,
#   flags whether each family was designed in advance or added later, and draws the main figure of the genetic layer.
#
# Test families (BH within families; main estimates only -- univariable IVW / Wald ratio, IVW estimate of the disease exposure in MVMR):
#   MR1  Allen IPF <-> five lung cancer outcomes (European, 10 designed forward and reverse analyses)            designed in advance
#   MR2  GBMI IPF <-> five lung cancer outcomes (European, 10 designed forward and reverse analyses; directional reference only)  designed in advance
#   (numbers in parentheses are designed analyses; pairs without genome-wide significant instruments produce no estimate and do not enter the family; actual numbers in the log)
#   MR3  East Asian IPF <-> lung cancer (P < 5e-8, 2 analyses; the forward direction has a single TERT-region instrument)  designed in advance
#   MR4  smoking initiation / cigarettes per day -> lung cancer types and IPF (univariable positive controls, 12 analyses)  designed in advance
#   MR5  MVMR estimates of the disease exposures adjusted for smoking (28 analyses)                              designed in advance
#   MR6  telomere length -> lung cancer types and IPF (univariable, 7 analyses)                                 added later (after the results of 52)
#   MR7  MVMR estimates of the disease exposures adjusted for telomere length (16 analyses)                       added later (after the results of 52)
# East Asian P < 5e-6 is a sensitivity analysis and does not enter the families. In MVMR, exposures with conditional F < 10 are flagged as weak instruments (weak_iv = TRUE), reported as usual and not interpreted.
# Methodological sensitivity analyses (MR-Egger, weighted median, weighted mode, MR-PRESSO, locus subsets, no Steiger filter) are not independent hypotheses and are not corrected for multiple testing;
#   they only judge whether the main estimates are robust. MR-Horse (55) is a Bayesian estimate without P values and also stays outside the families; it is presented by whether the 95% credible interval
#   includes 1, and estimates with R-hat > 1.05 (not converged) are not plotted.
#
# Main figure fig6_mr_main:
#   A  IPF (Allen) -> lung cancer types: IVW, weighted median, MR-Egger, MR-Horse, LTL-related SNPs excluded, LTL-related SNPs only,
#      MVMR and MVMR-Horse adjusted for LTL, MVMR adjusted for smoking initiation (weighted mode and MR-PRESSO in the supplementary figure and tables of 52)
#   B  telomere length (per SD) -> IPF and lung cancer types: IVW, weighted median, MR-Egger, MR-Horse
#   C  reverse: lung cancer types -> IPF (Allen): IVW (Steiger filtered) and MVMR adjusted for LTL
#
# Input: in DIRS$tables 52_mr_results, 52_mr_locus_subsets, 53_smoking_univariable, 53_mvmr,
#       54_ltl_univariable, 54_mvmr_ltl, 55_mr_horse
# Output: DIRS$tables/57_mr_all_tests.csv; DIRS$figures/fig6_mr_main.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), about 1 minute.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "57_mr_summary"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages(library(data.table))
say_config()

f_in <- function(f) { p <- file.path(DIRS$tables, f); if (!file.exists(p)) stop("Missing ", p); fread(p, na.strings = c("", "NA")) }
r52 <- f_in("52_mr_results.csv"); s52 <- f_in("52_mr_locus_subsets.csv")
u53 <- f_in("53_smoking_univariable.csv"); m53 <- f_in("53_mvmr.csv")
u54 <- f_in("54_ltl_univariable.csv"); m54 <- f_in("54_mvmr_ltl.csv")
h55 <- f_in("55_mr_horse.csv")
if (any(!h55$converged)) { say("MR-Horse not converged (R-hat > 1.05), not plotted:"); print(h55[converged == FALSE, .(id, exposure, outcome, adjusted_for, rhat)]) }
h55 <- h55[converged == TRUE]
WEAK_F <- 10
LAB <- c(IPF_EUR = "IPF (Allen 2022)", IPF_GBMI_EUR = "IPF (GBMI EUR)", LC_EUR = "Lung cancer", LUAD_EUR = "LUAD",
         LUSC_EUR = "LUSC", SCLC_EUR = "SCLC", LCnever_EUR = "Lung cancer, never smokers", IPF_EAS = "IPF (GBMI EAS)",
         LC_EAS = "Lung cancer (BBJ)", SmkInit = "Smoking initiation", CigDay = "Cigarettes per day",
         LTL = "Leukocyte telomere length")
is_main <- function(m) grepl("^IVW|^Wald", m)

# ---------- Test families ----------
fam <- list(
  r52[is_main(method) & !is.na(family), .(family, prespecified = TRUE, source = "52", id, exposure, outcome,
                                          adjusted_for = NA_character_, method, n_iv, beta, se, p, cond_F = NA_real_)],
  u53[is_main(method), .(family = "MR4 Smoking -> lung cancer / IPF (univariable)", prespecified = TRUE, source = "53", id,
                         exposure, outcome, adjusted_for = NA_character_, method, n_iv, beta, se, p, cond_F = NA_real_)],
  m53[exposure == exp1, .(family = "MR5 Disease exposure | smoking (MVMR)", prespecified = TRUE, source = "53", id,
                          exposure, outcome, adjusted_for = exp2, method = "MVMR IVW", n_iv, beta = beta_ivw, se = se_ivw,
                          p = p_ivw, cond_F)],
  u54[is_main(method), .(family = "MR6 LTL -> lung cancer / IPF (univariable)", prespecified = FALSE, source = "54", id,
                         exposure, outcome, adjusted_for = NA_character_, method, n_iv, beta, se, p, cond_F = NA_real_)],
  m54[exposure == exp1, .(family = "MR7 Disease exposure | LTL (MVMR)", prespecified = FALSE, source = "54", id,
                          exposure, outcome, adjusted_for = exp2, method = "MVMR IVW", n_iv, beta = beta_ivw, se = se_ivw,
                          p = p_ivw, cond_F)])
tests <- rbindlist(fam)
# Designed numbers: pairs without genome-wide significant instruments (e.g. the never-smoker lung cancer GWAS as exposure) produce no estimate and do not enter the families
DESIGN_N <- c(MR1 = 10, MR2 = 10, MR3 = 2, MR4 = 12, MR5 = 28, MR6 = 7, MR7 = 16)
got <- tests[, .N, by = .(fam = substr(family, 1, 3))]
chk <- data.table(fam = names(DESIGN_N), design = DESIGN_N)[got, on = "fam"]
if (anyNA(chk$design)) stop("Test families outside the design: ", paste(chk[is.na(design), fam], collapse = ", "))
if (nrow(chk) < length(DESIGN_N)) stop("Missing test families: ", paste(setdiff(names(DESIGN_N), chk$fam), collapse = ", "))
if (any(chk$N > chk$design)) stop("More tests than designed; possibly duplicated rows")
say("Designed and actual numbers of estimates in each test family:")
print(chk)
tests[, fdr_family := p.adjust(p, "BH"), by = family]
tests[, weak_iv := !is.na(cond_F) & cond_F < WEAK_F]
tests[, `:=`(or = exp(beta), or_lo = exp(beta - qnorm(0.975) * se), or_hi = exp(beta + qnorm(0.975) * se))]
tests[, label := paste0(LAB[exposure], " -> ", LAB[outcome], fifelse(is.na(adjusted_for), "", paste0(" | ", LAB[adjusted_for])))]
fwrite(tests, file.path(DIRS$tables, "57_mr_all_tests.csv"))
say("=== Test families and BH correction within families ===")
print(tests[, .(n = .N, n_p05 = sum(p < 0.05), n_fdr05 = sum(fdr_family < 0.05), n_weak = sum(weak_iv)),
            by = .(family, prespecified)])
say(""); say("=== Tests with family FDR < 0.05 ===")
print(tests[fdr_family < 0.05, .(family = substr(family, 1, 3), label, n_iv, OR = round(or, 3), lo = round(or_lo, 3),
                                 hi = round(or_hi, 3), p = signif(p, 3), fdr = signif(fdr_family, 3), weak_iv)])

# ---------- Main figure ----------
say(""); say("=== Figures ===")
LC5 <- c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR")
EST <- c("IVW", "Weighted median", "MR-Egger", "MR-Horse", "IVW, excl. LTL-associated SNPs", "IVW, LTL-associated SNPs only",
         "MVMR | LTL", "MVMR-Horse | LTL", "MVMR | smoking initiation")
a_uni <- r52[exposure == "IPF_EUR" & outcome %in% LC5 & method %in% c("IVW (random)", "Wald ratio", "Weighted median", "MR-Egger"),
             .(outcome, est = sub("Wald ratio", "IVW", sub(" \\(random\\)", "", method)), or, or_lo, or_hi, p)]
# MR-Horse: p recorded as NA; filled/open symbols in the figure by whether the 95% credible interval includes 1
hz <- h55[, .(outcome, exposure, adjusted_for, analysis, source, or, or_lo, or_hi, p = NA_real_, excl = crI_excludes_0)]
a_hz <- rbind(hz[source == "52" & analysis == "univariable" & exposure == "IPF_EUR" & outcome %in% LC5, .(outcome, est = "MR-Horse", or, or_lo, or_hi, p, excl)],
              hz[analysis == "multivariable" & exposure == "IPF_EUR" & adjusted_for == "LTL" & outcome %in% LC5,
                 .(outcome, est = "MVMR-Horse | LTL", or, or_lo, or_hi, p, excl)])
a_sub <- unique(r52[, .(id, exposure, outcome)])[
  s52[subset %in% c("excl. LTL-associated SNPs", "LTL-associated SNPs only")], on = "id"][
  exposure == "IPF_EUR" & outcome %in% LC5, .(outcome, est = paste0("IVW, ", subset), or, or_lo, or_hi, p)]
a_mv <- rbind(m54[exposure == "IPF_EUR" & exp1 == "IPF_EUR" & outcome %in% LC5,
                  .(outcome, est = "MVMR | LTL", or = or_ivw, or_lo, or_hi, p = p_ivw)],
              m53[exposure == "IPF_EUR" & exp1 == "IPF_EUR" & exp2 == "SmkInit" & outcome %in% LC5,
                  .(outcome, est = "MVMR | smoking initiation", or = or_ivw, or_lo, or_hi, p = p_ivw)])
pa <- rbind(a_uni, a_sub, a_mv, fill = TRUE)
pa <- rbind(pa, a_hz, fill = TRUE)
pa[, `:=`(est = factor(est, rev(EST)), outcome = factor(LAB[outcome], LAB[LC5]))]
pb <- rbind(u54[method %in% c("IVW (random)", "Weighted median", "MR-Egger"),
                .(outcome = LAB[outcome], est = sub(" \\(random\\)", "", method), or, or_lo, or_hi, p)],
            hz[source == "54" & analysis == "univariable", .(outcome = LAB[outcome], est = "MR-Horse", or, or_lo, or_hi, p, excl)],
            fill = TRUE)
pb[, `:=`(outcome = factor(outcome, rev(LAB[c("IPF_EUR", "IPF_GBMI_EUR", LC5)])),
          est = factor(est, c("IVW", "Weighted median", "MR-Egger", "MR-Horse")))]
pc <- rbind(r52[exposure %in% LC5[1:4] & outcome == "IPF_EUR" & is_main(method),
                .(exposure = LAB[exposure], est = "IVW (Steiger-filtered)", or, or_lo, or_hi, p)],
            m54[exp1 %in% LC5[1:4] & exposure == exp1 & outcome == "IPF_EUR",
                .(exposure = LAB[exposure], est = "MVMR | LTL", or = or_ivw, or_lo, or_hi, p = p_ivw)])
pc[, `:=`(exposure = factor(exposure, rev(LAB[LC5[1:4]])), est = factor(est, c("IVW (Steiger-filtered)", "MVMR | LTL")))]
# filled: P < 0.05 (frequentist estimates) or 95% credible interval excluding 1 (MR-Horse)
sig_shape <- function(d) {
  if (!"excl" %in% names(d)) d[, excl := NA]
  d[, sig := factor(fifelse(is.na(p), fifelse(excl, "Significant", "Not significant"),
                            fifelse(p < 0.05, "Significant", "Not significant")), c("Significant", "Not significant"))]
}
for (d in list(pa, pb, pc)) sig_shape(d)
forest <- function(d, y, colour_by, title, xlab, pal, breaks = ggplot2::waiver()) {
  ggplot(d, aes(or, .data[[y]], colour = .data[[colour_by]])) +
    geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
    geom_errorbar(aes(xmin = or_lo, xmax = or_hi), width = 0, linewidth = 0.4, orientation = "y") +
    geom_point(aes(shape = sig), size = 1.6) +
    scale_x_log10(breaks = breaks) + scale_shape_manual(values = c(16, 1), name = NULL, drop = FALSE) +
    scale_colour_manual(values = pal, name = NULL, guide = "none") +
    labs(x = xlab, y = NULL, title = title) + theme_paper(base_size = 8) + theme(legend.position = "bottom")
}
pal8 <- setNames(c(PAL[1], "grey40", "grey70", PAL[6], PAL[3], PAL[2], PAL[4], PAL[8], PAL[5]), EST)
pA <- forest(pa, "est", "est", "A  IPF (Allen 2022) \u2192 lung cancer",
             "OR per unit log-odds of genetic liability to IPF (95% CI)", pal8) +
  facet_grid(outcome ~ ., switch = "y") + theme(strip.text.y.left = element_text(angle = 0), strip.placement = "outside")
pB <- forest(pb, "outcome", "est", "B  Telomere length \u2192 IPF and lung cancer", "OR per SD longer LTL (95% CI)",
             setNames(c(PAL[1], "grey40", "grey70", PAL[6]), c("IVW", "Weighted median", "MR-Egger", "MR-Horse")),
             breaks = c(0.8, 1, 1.25, 1.5)) +
  facet_grid(. ~ est)
pC <- forest(pc, "exposure", "est", "C  Lung cancer \u2192 IPF (Allen 2022)",
             "OR per unit log-odds of genetic liability to lung cancer (95% CI)",
             setNames(c(PAL[1], PAL[4]), c("IVW (Steiger-filtered)", "MVMR | LTL"))) + facet_grid(. ~ est)
fig <- (pA | (pB / pC + patchwork::plot_layout(heights = c(1.4, 1)))) +
  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig <- fig + patchwork::plot_annotation(caption = paste0(
  "Instruments P < 5e-8, clumped r2 < 0.001 within 10 Mb (1000 Genomes EUR), Steiger-filtered for bidirectional analyses.\n",
  "LTL-associated: SNP or r2 >= 0.8 proxy with P < 5e-8 for LTL (Codd 2021). IVW with multiplicative random effects; ",
  "MVMR: MendelianRandomization::mr_mvivw.\nMR-Horse: Grant & Burgess 2024, posterior mean and 95% credible interval. ",
  "Filled: P < 0.05, or 95% credible interval excluding 1 for MR-Horse."), theme = theme(plot.caption = element_text(size = 6.5, colour = "grey45", hjust = 0)))
save_fig(fig, "fig6_mr_main", width = 13, height = 9)
log_stop()
