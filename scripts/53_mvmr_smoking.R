# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 53: genetic layer -- the role of smoking: positive control and multivariable Mendelian randomisation (MVMR)
#
# Questions:
#   (1) Positive control: does the same pipeline detect a known causal effect (smoking -> lung cancer)? What is the effect of smoking on IPF?
#   (2) Do the IPF <-> lung cancer estimates of 52 change after adjustment for the genetic effects of smoking?
#       Forward (IPF -> lung cancer): IPF instruments have no known association with smoking, so estimates are expected to agree before and after adjustment;
#       reverse (lung cancer -> IPF): lung cancer instruments include smoking-related loci such as the 15q25 nicotinic receptor gene cluster; this is the direction that needs adjustment.
#
# Exposures: GSCAN 2019 smoking initiation (SmkInit) and cigarettes per day (CigDay), public version without 23andMe (European ancestry).
# Pre-specified analyses:
#   univariable positive controls  SmkInit, CigDay -> lung cancer overall, LUAD, LUSC, SCLC, IPF (Allen), IPF (GBMI European)
#                   (methods as in 52, but without MR-PRESSO: smoking has hundreds of instruments, MR-PRESSO would take hours, and the positive control is judged only by direction and significance)
#   forward MVMR       {IPF (Allen or GBMI European), SmkInit or CigDay} -> lung cancer overall, LUAD, LUSC, SCLC
#   reverse MVMR       {lung cancer overall / LUAD / LUSC, SmkInit or CigDay} -> IPF (Allen or GBMI European)
#   GBMI European IPF cases are defined by diagnosis codes in biobanks and are more strongly associated with genetic factors of smoking than the clinically diagnosed Allen cases;
#   MVMR is done with both IPF sets to judge whether positive results in the GBMI direction act through smoking.
# MVMR instruments: autosomal SNPs with P < 5e-8 for either exposure that are present in both exposures and the outcome; effects aligned to the effect allele of the first exposure;
#   palindromic SNPs with effect allele frequency 0.42-0.58 in any data set (or missing frequency for the first exposure) removed;
#   clumped with PLINK on the smaller P of the two exposures (r² < 0.001, 10,000 kb, 1000G EUR).
# MVMR estimation: MendelianRandomization::mr_mvivw (multiplicative random effects with >= 4 instruments); MV-Egger as sensitivity analysis.
#   Conditional F as defined by Sanderson, Spiller & Bowden 2021 (Stat Med) (cond_F_sw of 00_mr.R, equivalent to strength_mvmr of the MVMR package),
#   with the covariance between exposures set to 0, i.e. assuming the two exposure GWAS do not overlap -- the Allen 2022 controls come from UK Biobank and GSCAN includes UK Biobank,
#   so there is partial overlap, flagged in the results. Exposure estimates with conditional F < 10 are treated as weak instruments and not interpreted.
#   Univariable IVW on the same instrument set using the SNPs significant for each exposure (uv_same_set_*) is also reported, so that estimates before and after adjustment are compared on the same instruments.
# Nature of the analyses: the smoking positive controls and the MVMR of Allen IPF were designed in advance; the GBMI IPF analyses were added when 52 was designed.
# ORs of smoking exposures are converted from the original effect units of the GSCAN summary statistics (beta of binary traits); their magnitude is not interpreted, only direction and significance.
#
# Input: DIRS$interim/l5_gwas.duckdb (50), LD reference and PLINK (05), DIRS$tables/52_mr_results.csv (52, for comparison in the figure)
# Output:
#   DIRS$tables/53_smoking_univariable.csv, 53_smoking_univariable_sensitivity.csv, 53_smoking_univariable_instruments.csv
#   DIRS$tables/53_mvmr.csv, 53_mvmr_instruments.csv
#   DIRS$figures/figS_mvmr_smoking.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project), about 10-20 minutes (mainly clumping of the many significant GSCAN loci).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "53_mvmr_smoking"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages({ library(data.table); library(DBI); library(duckdb); library(GenomicRanges)
  library(rtracklayer); library(MendelianRandomization); library(MRPRESSO) })
say_config()
say("MendelianRandomization ", as.character(packageVersion("MendelianRandomization")),
    "; MRPRESSO ", as.character(packageVersion("MRPRESSO")))

P_GW <- 5e-8

con <- dbConnect(duckdb::duckdb())
gw_db <- normalizePath(file.path(DIRS$interim, "l5_gwas.duckdb"), winslash = "/", mustWork = FALSE)
if (!file.exists(gw_db)) stop("Missing ", gw_db, "; run 50_gwas_prep.R first")
dbExecute(con, sprintf("ATTACH '%s' AS g (READ_ONLY)", gw_db))
source(file.path(PROJ_ROOT, "scripts", "00_mr.R"))
have <- dbGetQuery(con, "SELECT table_name FROM information_schema.tables WHERE table_catalog = 'g'")$table_name
need <- paste0("gwas_", c("SmkInit", "CigDay", "IPF_EUR", "IPF_GBMI_EUR", "LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR"))
if (length(setdiff(need, have))) stop("Tables missing from the database: ", paste(setdiff(need, have), collapse = ", "), "; run 50_gwas_prep.R first")
f52 <- file.path(DIRS$tables, "52_mr_results.csv")
if (!file.exists(f52)) stop("Missing ", f52, "; run 52_mr_bidirectional.R first")

ref <- list(EUR = load_ref("EUR"))

# ---------- (1) Univariable positive controls ----------
say(""); say("=== Univariable: smoking -> lung cancer / IPF ===")
UO <- c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "IPF_EUR", "IPF_GBMI_EUR")
UA <- CJ(exposure = c("SmkInit", "CigDay"), outcome = UO, sorted = FALSE)
UA[, `:=`(pop = "EUR", p_thr = P_GW, id = sprintf("S%02d", .I))]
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
fwrite(U_RES, file.path(DIRS$tables, "53_smoking_univariable.csv"))
fwrite(U_SENS, file.path(DIRS$tables, "53_smoking_univariable_sensitivity.csv"))
fwrite(rbindlist(U_IV, fill = TRUE), file.path(DIRS$tables, "53_smoking_univariable_instruments.csv"))
print(U_RES[, .(id, label, method, n_iv, OR = round(or, 3), lo = round(or_lo, 3), hi = round(or_hi, 3), p = signif(p, 3))])
say("  (ORs of smoking exposures are converted from the original effect units of the GSCAN summary statistics; magnitudes are not interpreted, only direction and significance)")

# ---------- (2) MVMR ----------
MV <- rbind(
  CJ(set = "Forward", exp1 = c("IPF_EUR", "IPF_GBMI_EUR"), exp2 = c("SmkInit", "CigDay"),
     outcome = c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR"), sorted = FALSE),
  CJ(set = "Reverse", exp1 = c("LC_EUR", "LUAD_EUR", "LUSC_EUR"), exp2 = c("SmkInit", "CigDay"),
     outcome = c("IPF_EUR", "IPF_GBMI_EUR"), sorted = FALSE))
MV[, id := sprintf("M%02d", .I)]
MV[, label := paste0("{", mr_label(exp1), ", ", mr_label(exp2), "} \u2192 ", mr_label(outcome))]

say(""); say("=== MVMR ===")
MV_IV <- list(); MV_RES <- list()
for (k in seq_len(nrow(MV))) {
  a <- MV[k]
  w <- build_mv(a, ref, P_GW)
  MV_IV[[a$id]] <- w
  MV_RES[[a$id]] <- run_mv(w, a)
}
MV_RES <- MV[, .(id, set, label, exp1, exp2, outcome)][rbindlist(MV_RES), on = "id"]
MV_RES[, `:=`(or_ivw = exp(beta_ivw), or_lo = exp(beta_ivw - qnorm(0.975) * se_ivw), or_hi = exp(beta_ivw + qnorm(0.975) * se_ivw))]
fwrite(MV_RES, file.path(DIRS$tables, "53_mvmr.csv"))
fwrite(rbindlist(MV_IV, fill = TRUE), file.path(DIRS$tables, "53_mvmr_instruments.csv"))
print(MV_RES[, .(id, label, exposure, n_iv, OR = round(or_ivw, 3), lo = round(or_lo, 3), hi = round(or_hi, 3),
                 p = signif(p_ivw, 3), cond_F = round(cond_F, 1), Q_p = signif(Q_p, 3), egger_int_p = signif(egger_intercept_p, 3),
                 uv_same_set_OR = round(exp(uv_same_set_beta), 3), uv_n = uv_same_set_n)])

# ---------- Figure: univariable estimates of the disease exposures (52) and estimates adjusted for smoking ----------
say(""); say("=== Figures ===")
r52 <- fread(f52)[grepl("^IVW|^Wald", method)]
uni <- r52[(exposure %in% c("IPF_EUR", "IPF_GBMI_EUR") & outcome %in% c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR")) |
             (exposure %in% c("LC_EUR", "LUAD_EUR", "LUSC_EUR") & outcome %in% c("IPF_EUR", "IPF_GBMI_EUR")),
           .(exposure, outcome, model = "Univariable (step 52)", or, or_lo, or_hi, p)]
adj <- MV_RES[exposure == exp1, .(exposure, outcome, model = paste0("Adjusted for ", mr_label(exp2)),
                                  or = or_ivw, or_lo, or_hi, p = p_ivw)]
pd <- rbind(uni, adj)
pd[, panel := fifelse(exposure %in% c("IPF_EUR", "IPF_GBMI_EUR"), "IPF \u2192 lung cancer", "Lung cancer \u2192 IPF")]
pd[, pair := paste0(mr_label(exposure), " \u2192 ", mr_label(outcome))]
pd[, model := factor(model, c("Univariable (step 52)", "Adjusted for Smoking initiation", "Adjusted for Cigarettes per day"))]
pd[, row := factor(paste(pair, model, sep = " | "), rev(unique(paste(pair, model, sep = " | ")[order(pair, model)])))]
pd[, sig := factor(fifelse(p < 0.05, "P < 0.05", "P \u2265 0.05"), c("P < 0.05", "P \u2265 0.05"))]
p1 <- ggplot(pd, aes(or, row, colour = model)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(xmin = or_lo, xmax = or_hi), width = 0, linewidth = 0.4, orientation = "y") +
  geom_point(aes(shape = sig), size = 1.8) +
  scale_x_log10() +
  scale_colour_manual(values = PAL[c(1, 2, 3)], name = NULL) +
  scale_shape_manual(values = c(16, 1), name = NULL, drop = FALSE) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  labs(x = "OR per unit increase in log-odds of genetic liability to the disease exposure (95% CI)", y = NULL,
       title = "IPF and lung cancer estimates before and after adjustment for genetically predicted smoking",
       caption = "Multivariable IVW (MendelianRandomization::mr_mvivw); smoking instruments from GSCAN 2019 (public, excl. 23andMe).") +
  theme_paper(base_size = 8) + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))
save_fig(p1, "figS_mvmr_smoking", width = 9.5, height = max(4, 0.17 * nrow(pd) + 2))

dbDisconnect(con, shutdown = TRUE)
log_stop()
