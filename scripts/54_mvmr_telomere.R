# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 54: genetic layer -- telomere length: a shared genetic component acting in opposite directions in the two diseases
#
# Questions:
#   (1) Are the effects of genetically predicted leukocyte telomere length (LTL) on IPF and on lung cancer types opposite in direction (expected: long telomeres lower IPF risk
#       and raise lung adenocarcinoma risk)? This is the direct test of the "LTL-related SNPs" sensitivity analysis of 52.
#   (2) In MVMR, after removing the genetic effect of telomere length, what is the effect of genetic liability to IPF on lung cancer (and vice versa)?
#       To be compared with the "telomere loci excluded" estimates of 52.
#
# Exposure: Codd 2021 Nat Genet leukocyte telomere length GWAS (UK Biobank 472,174 individuals, beta per SD of standardised LTL).
# Nature of the analysis: this step was added after the results of 52 were seen and is reported as a post hoc analysis. List of analyses:
#   univariable  LTL -> lung cancer overall, LUAD, LUSC, SCLC, lung cancer in never smokers, IPF (Allen), IPF (GBMI European)
#   forward MVMR  {IPF (Allen or GBMI European), LTL} -> lung cancer overall, LUAD, LUSC, SCLC, lung cancer in never smokers
#   reverse MVMR  {lung cancer overall / LUAD / LUSC, LTL} -> IPF (Allen or GBMI European)
# Methods as in 52 and 53 (00_mr.R): univariable IVW, MR-Egger, weighted median, weighted mode (LTL has hundreds of instruments, no MR-PRESSO);
#   MVMR by mr_mvivw and MV-Egger; conditional F as defined by Sanderson 2021 (cond_F_sw of 00_mr.R), < 10 treated as weak and not interpreted;
#   univariable IVW on the same instrument set (uv_same_set_*) also reported. Univariable LTL results must report the MR-Egger intercept (directional pleiotropy).
# Sample overlap: LTL comes from UK Biobank; the Allen 2022 controls and GBMI European both include UK Biobank, so "LTL -> IPF" and the reverse MVMR
#   have partial exposure-outcome overlap, with bias towards the observational association that decreases with instrument strength (F); flagged in the results;
#   McKay 2017 lung cancer does not include UK Biobank, so LTL -> lung cancer has no overlap.
#
# Input: DIRS$interim/l5_gwas.duckdb (50, with table gwas_LTL), LD reference and PLINK (05),
#       DIRS$tables/52_mr_results.csv and 52_mr_locus_subsets.csv (52, for comparison in the figure)
# Output:
#   DIRS$tables/54_ltl_univariable.csv, 54_ltl_univariable_sensitivity.csv, 54_ltl_univariable_instruments.csv
#   DIRS$tables/54_mvmr_ltl.csv, 54_mvmr_ltl_instruments.csv
#   DIRS$figures/figS_mvmr_telomere.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project), about 5-10 minutes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "54_mvmr_telomere"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages({ library(data.table); library(DBI); library(duckdb); library(GenomicRanges)
  library(rtracklayer); library(MendelianRandomization); library(patchwork) })
say_config()
say("MendelianRandomization ", as.character(packageVersion("MendelianRandomization")))

P_GW <- 5e-8

con <- dbConnect(duckdb::duckdb())
gw_db <- normalizePath(file.path(DIRS$interim, "l5_gwas.duckdb"), winslash = "/", mustWork = FALSE)
if (!file.exists(gw_db)) stop("Missing ", gw_db, "; run 50_gwas_prep.R first")
dbExecute(con, sprintf("ATTACH '%s' AS g (READ_ONLY)", gw_db))
source(file.path(PROJ_ROOT, "scripts", "00_mr.R"))
have <- dbGetQuery(con, "SELECT table_name FROM information_schema.tables WHERE table_catalog = 'g'")$table_name
need <- paste0("gwas_", c("LTL", "IPF_EUR", "IPF_GBMI_EUR", "LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR"))
if (length(setdiff(need, have))) stop("Tables missing from the database: ", paste(setdiff(need, have), collapse = ", "),
                                      "; run 03 (download of the telomere length GWAS) and 50_gwas_prep.R first")
f52 <- file.path(DIRS$tables, "52_mr_results.csv"); f52s <- file.path(DIRS$tables, "52_mr_locus_subsets.csv")
for (f in c(f52, f52s)) if (!file.exists(f)) stop("Missing ", f, "; run 52_mr_bidirectional.R first")

ref <- list(EUR = load_ref("EUR"))
LC5 <- c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR")
IPF2 <- c("IPF_EUR", "IPF_GBMI_EUR")

# ---------- (1) Univariable: LTL -> lung cancer / IPF ----------
say(""); say("=== Univariable: telomere length -> lung cancer / IPF ===")
UA <- data.table(exposure = "LTL", outcome = c(LC5, IPF2), pop = "EUR", p_thr = P_GW)
UA[, id := sprintf("T%02d", .I)]
UA[, label := paste0(mr_label(exposure), " \u2192 ", mr_label(outcome))]
U_IV <- list(); U_RES <- list(); U_SENS <- list()
for (k in seq_len(nrow(UA))) {
  a <- UA[k]
  iv <- build_iv(a, ref)
  U_IV[[a$id]] <- iv
  if (!nrow(iv)) next
  m <- run_mr(iv, a, presso = FALSE)
  U_RES[[a$id]] <- m$res; U_SENS[[a$id]] <- m$sens
}
U_RES <- UA[, .(id, exposure, outcome, label)][rbindlist(U_RES), on = "id"]
U_RES[, `:=`(or = exp(beta), or_lo = exp(beta - qnorm(0.975) * se), or_hi = exp(beta + qnorm(0.975) * se))]
U_SENS <- UA[, .(id, label)][rbindlist(U_SENS), on = "id"]
fwrite(U_RES, file.path(DIRS$tables, "54_ltl_univariable.csv"))
fwrite(U_SENS, file.path(DIRS$tables, "54_ltl_univariable_sensitivity.csv"))
fwrite(rbindlist(U_IV, fill = TRUE), file.path(DIRS$tables, "54_ltl_univariable_instruments.csv"))
print(U_RES[, .(id, label, method, n_iv, OR = round(or, 3), lo = round(or_lo, 3), hi = round(or_hi, 3), p = signif(p, 3))])
print(U_SENS[, .(id, label, n_iv, F_median = round(F_median), Q_p = signif(Q_p, 3), egger_int = signif(egger_intercept, 3),
                 egger_int_p = signif(egger_intercept_p, 3), I2_GX = round(I2_GX, 2))])

# ---------- (2) MVMR: removing telomere length ----------
MV <- rbind(
  CJ(set = "Forward", exp1 = IPF2, exp2 = "LTL", outcome = LC5, sorted = FALSE),
  CJ(set = "Reverse", exp1 = c("LC_EUR", "LUAD_EUR", "LUSC_EUR"), exp2 = "LTL", outcome = IPF2, sorted = FALSE))
MV[, id := sprintf("L%02d", .I)]
MV[, label := paste0("{", mr_label(exp1), ", ", mr_label(exp2), "} \u2192 ", mr_label(outcome))]
say(""); say("=== MVMR (removing telomere length) ===")
MV_IV <- list(); MV_RES <- list()
for (k in seq_len(nrow(MV))) {
  a <- MV[k]
  w <- build_mv(a, ref, P_GW)
  MV_IV[[a$id]] <- w
  MV_RES[[a$id]] <- run_mv(w, a)
}
MV_RES <- MV[, .(id, set, label, exp1, exp2, outcome)][rbindlist(MV_RES), on = "id"]
MV_RES[, `:=`(or_ivw = exp(beta_ivw), or_lo = exp(beta_ivw - qnorm(0.975) * se_ivw), or_hi = exp(beta_ivw + qnorm(0.975) * se_ivw))]
fwrite(MV_RES, file.path(DIRS$tables, "54_mvmr_ltl.csv"))
fwrite(rbindlist(MV_IV, fill = TRUE), file.path(DIRS$tables, "54_mvmr_ltl_instruments.csv"))
print(MV_RES[, .(id, label, exposure, n_iv, OR = round(or_ivw, 3), lo = round(or_lo, 3), hi = round(or_hi, 3),
                 p = signif(p_ivw, 3), cond_F = round(cond_F, 1), Q_p = signif(Q_p, 3), egger_int_p = signif(egger_intercept_p, 3),
                 uv_same_set_OR = round(exp(uv_same_set_beta), 3), uv_n = uv_same_set_n)])

# ---------- Figures ----------
# A: univariable effects of telomere length on each outcome; B: three estimates for the disease exposures -- univariable (52), telomere gene loci excluded (52), MVMR removing telomere length (this step)
say(""); say("=== Figures ===")
pa <- U_RES[grepl("^IVW|^Wald", method)]
pa[, row := factor(mr_label(outcome), rev(mr_label(c(LC5, IPF2))))]
pa[, sig := factor(fifelse(p < 0.05, "P < 0.05", "P \u2265 0.05"), c("P < 0.05", "P \u2265 0.05"))]
p1 <- ggplot(pa, aes(or, row)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(xmin = or_lo, xmax = or_hi), width = 0, linewidth = 0.4, orientation = "y", colour = PAL[1]) +
  geom_point(aes(shape = sig), size = 1.8, colour = PAL[1]) +
  scale_x_log10() + scale_shape_manual(values = c(16, 1), name = NULL, drop = FALSE) +
  labs(x = "OR per SD longer LTL (95% CI)", y = NULL, title = "A  Telomere length") +
  theme_paper(base_size = 8) + theme(legend.position = "bottom")

r52 <- fread(f52)[grepl("^IVW|^Wald", method)]
s52 <- fread(f52s)[subset == "excl. LTL-associated SNPs"]
keep_pairs <- function(d) d[(exposure %in% IPF2 & outcome %in% LC5) |
                              (exposure %in% c("LC_EUR", "LUAD_EUR", "LUSC_EUR") & outcome %in% IPF2)]
s52 <- r52[, .(id, exposure, outcome)][s52, on = "id"]
pb <- rbind(keep_pairs(r52)[, .(exposure, outcome, model = "Univariable, all instruments (step 52)", or, or_lo, or_hi, p)],
            keep_pairs(s52)[, .(exposure, outcome, model = "Univariable, excl. LTL-associated SNPs (step 52)", or, or_lo, or_hi, p)],
            MV_RES[exposure == exp1, .(exposure, outcome, model = "Multivariable, adjusted for LTL", or = or_ivw, or_lo, or_hi, p = p_ivw)])
pb[, panel := fifelse(exposure %in% IPF2, "IPF \u2192 lung cancer", "Lung cancer \u2192 IPF")]
pb[, pair := paste0(mr_label(exposure), " \u2192 ", mr_label(outcome))]
pb[, model := factor(model, c("Univariable, all instruments (step 52)", "Univariable, excl. LTL-associated SNPs (step 52)",
                              "Multivariable, adjusted for LTL"))]
pb[, row := factor(paste(pair, model, sep = " | "), rev(unique(paste(pair, model, sep = " | ")[order(pair, model)])))]
pb[, sig := factor(fifelse(p < 0.05, "P < 0.05", "P \u2265 0.05"), c("P < 0.05", "P \u2265 0.05"))]
p2 <- ggplot(pb, aes(or, row, colour = model)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(xmin = or_lo, xmax = or_hi), width = 0, linewidth = 0.4, orientation = "y") +
  geom_point(aes(shape = sig), size = 1.6) +
  scale_x_log10() +
  scale_colour_manual(values = PAL[c(1, 3, 2)], name = NULL) +
  scale_shape_manual(values = c(16, 1), name = NULL, drop = FALSE) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  labs(x = "OR per unit increase in log-odds of genetic liability to the disease exposure (95% CI)", y = NULL,
       title = "B  IPF and lung cancer estimates with and without the telomere component") +
  theme_paper(base_size = 8) + theme(legend.position = "bottom", legend.direction = "vertical",
                                     strip.text.y = element_text(angle = 0))
p <- p1 + p2 + plot_layout(widths = c(1, 2.2)) +
  plot_annotation(caption = paste0("LTL instruments from Codd 2021 (UK Biobank). Multivariable IVW (MendelianRandomization::mr_mvivw). ",
                                   "LTL-associated SNPs in step 52: SNP or r2 >= 0.8 proxy with P < 5e-8 for LTL."),
                  theme = theme(plot.caption = element_text(size = 6.5, colour = "grey45", hjust = 0)))
save_fig(p, "figS_mvmr_telomere", width = 13, height = max(5, 0.15 * nrow(pb) + 2.5))

dbDisconnect(con, shutdown = TRUE)
log_stop()
