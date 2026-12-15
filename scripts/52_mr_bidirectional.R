# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 52: genetic layer -- bidirectional two-sample Mendelian randomisation of IPF and lung cancer (European primary, East Asian in parallel)
#
# Question: does genetic liability to IPF confer genetic liability to lung cancer (overall, histological subtypes, never smokers), and vice versa?
#
# Pre-specified analyses (this set only; all results reported):
#   European forward   IPF (Allen 2022) -> lung cancer overall (primary), LUAD, LUSC, SCLC, lung cancer in never smokers
#   European forward (GBMI) IPF (GBMI European) -> the same five outcomes. GBMI cases differ from Allen's, but the controls of both include UK Biobank,
#              and GBMI IPF is defined by biobank codes and more strongly associated with genetic factors of smoking, so it serves only as a directional reference, not as independent replication
#   European reverse   lung cancer overall (primary), LUAD, LUSC, SCLC, lung cancer in never smokers -> IPF (Allen 2022)
#   European reverse (GBMI) the same five exposures -> IPF (GBMI European)
#   East Asian         IPF (GBMI East Asian) <-> lung cancer (BBJ)
#   East Asian sensitivity the same, with the instrument threshold relaxed to P < 5e-6 (East Asian IPF has very few genome-wide significant loci)
#
# Instruments: autosomal SNPs with exposure P < 5e-8 (5e-6 for the East Asian sensitivity); first aligned to the outcome (same site, same allele pair,
#   palindromic SNPs with effect allele frequency 0.42-0.58 removed), then matched to the population-matched 1000G reference panel (EUR / EAS) for rsIDs,
#   and clumped with PLINK (r² < 0.001, 10,000 kb). Because alignment precedes clumping, a lead SNP missing in the outcome is replaced by the next strongest SNP of the same signal,
#   so the instrument sets of one exposure can differ slightly between outcomes; no LD proxies. SNPs whose allele frequencies differ by > 0.2 between exposure and outcome are removed.
# Steiger directionality filter (used in all analyses): the variance of exposure and outcome explained by each SNP is computed on the latent logistic scale,
#   and SNPs explaining more variance in the outcome than in the exposure are removed (the same TERT haplotype becomes an instrument in both directions, so filtering by direction is necessary);
#   unfiltered IVW is reported as a sensitivity result.
# Estimators (MendelianRandomization package):
#   main estimate IVW (multiplicative random effects with >= 2 instruments; Wald ratio with second-order SE with 1 instrument);
#   MR-Egger (intercept test of horizontal pleiotropy), weighted median, weighted mode (each needs >= 3); MR-PRESSO (needs >= 4).
#   Heterogeneity Cochran Q; instrument strength F = (β/SE)²; I²_GX of Egger; leave-one-out IVW.
# Locus sensitivity: excluding the MUC5B region (11p15.5, MUC5B gene ±500 kb, including several signals of the region), excluding telomere-related SNPs, telomere-related SNPs only,
#   excluding MHC, excluding the 15q25 nicotinic receptor gene cluster (computed only where instruments exist). Telomere-related SNPs are defined by association with LTL: the SNP or a
#   proxy with r² >= 0.8 has P < 5e-8 in the LTL GWAS (Codd 2021); gene windows are not used. Telomere loci act in opposite directions in IPF and lung adenocarcinoma
#   (short telomeres raise IPF risk, long telomeres raise lung adenocarcinoma risk), a known source of antagonistic pleiotropy between the two diseases, so they are examined separately.
# Effect scale: for a binary disease exposure, the estimate is the outcome OR "per unit increase in genetic liability (log odds) to the exposure";
#   the OR "per doubling of the odds of the exposure" (= OR^ln2, Burgess & Labrecque 2018) is also given.
# Power: the minimum detectable OR with 80% power at two-sided alpha = 0.05 is exp(2.80 x SE_IVW).
# Multiple comparisons (BH within test families): family 1 the 10 forward and reverse analyses of Allen IPF with the five lung cancer outcomes; family 2 the 10 of GBMI IPF;
#   family 3 the 2 East Asian analyses (P < 5e-8). All are numbers of designed analyses; pairs without instruments are not counted. East Asian 5e-6 is a sensitivity analysis without testing.
#   The test families of the whole study are summarised in 57.
#   East Asian IPF has only 1 instrument at P < 5e-8 (TERT region); that estimate reflects telomere pleiotropy and is not interpreted causally.
#
# Sample overlap (checked in the original papers and GWAS Catalog entries): the controls of Allen 2022 come from UK Biobank; McKay 2017 does not include UK Biobank
#   (OncoArray + IARC, MDACC, SLRI, ICR, Harvard, NCI, Germany, deCODE), so no known overlap in either European direction.
#   East Asian GBMI IPF includes BBJ, so its controls overlap with BBJ lung cancer; this must be considered in interpretation.
#
# Input: DIRS$interim/l5_gwas.duckdb (50), DATA_ROOT/tools/ldref and plink (05)
# Output:
#   DIRS$tables/52_mr_instruments.csv     instruments of each analysis (with F and locus labels)
#   DIRS$tables/52_mr_results.csv         estimates of each method
#   DIRS$tables/52_mr_sensitivity.csv     heterogeneity, pleiotropy, MR-PRESSO, power
#   DIRS$tables/52_mr_locus_subsets.csv   pre-specified locus sensitivity
#   DIRS$tables/52_mr_leave_one_out.csv
#   DIRS$figures/figS_mr_forest_all.(png|pdf), figS_mr_scatter.(png|pdf) (the main figure is generated in 57)
#
# Environment: Windows + RStudio (project RStudio project), about 10-20 minutes (the first run builds the variant table of the reference panel).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "52_mr_bidirectional"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages({ library(data.table); library(DBI); library(duckdb); library(GenomicRanges)
  library(rtracklayer); library(MendelianRandomization); library(MRPRESSO); library(patchwork) })
say_config()
say("MendelianRandomization ", as.character(packageVersion("MendelianRandomization")),
    "; MRPRESSO ", as.character(packageVersion("MRPRESSO")), "; duckdb ", as.character(packageVersion("duckdb")))

P_GW       <- 5e-8
P_SUGG     <- 5e-6
Z80        <- qnorm(0.975) + qnorm(0.80)        # 2.80

con <- dbConnect(duckdb::duckdb())
gw_db <- normalizePath(file.path(DIRS$interim, "l5_gwas.duckdb"), winslash = "/", mustWork = FALSE)
if (!file.exists(gw_db)) stop("Missing ", gw_db, "; run 50_gwas_prep.R first")
dbExecute(con, sprintf("ATTACH '%s' AS g (READ_ONLY)", gw_db))
source(file.path(PROJ_ROOT, "scripts", "00_mr.R"))
have <- dbGetQuery(con, "SELECT table_name FROM information_schema.tables WHERE table_catalog = 'g'")$table_name
need <- paste0("gwas_", c(mr_gwas_meta[binary == TRUE]$name, "LTL"))
if (length(setdiff(need, have))) stop("Tables missing from the database: ", paste(setdiff(need, have), collapse = ", "),
                                      "; run 03 (download) and 50_gwas_prep.R first")

# ---------- Pre-specified analyses ----------
LC5 <- c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR")
AN <- rbind(
  data.table(set = "EUR forward",             exposure = "IPF_EUR",      outcome = LC5, pop = "EUR", p_thr = P_GW,
             role = c("primary", rep("secondary", 4))),
  data.table(set = "EUR forward, GBMI", exposure = "IPF_GBMI_EUR", outcome = LC5, pop = "EUR", p_thr = P_GW,
             role = "GBMI"),
  data.table(set = "EUR reverse",             exposure = LC5, outcome = "IPF_EUR",      pop = "EUR", p_thr = P_GW,
             role = c("primary", rep("secondary", 4))),
  data.table(set = "EUR reverse, GBMI", exposure = LC5, outcome = "IPF_GBMI_EUR", pop = "EUR", p_thr = P_GW,
             role = "GBMI"),
  data.table(set = "EAS", exposure = c("IPF_EAS", "LC_EAS"), outcome = c("LC_EAS", "IPF_EAS"), pop = "EAS", p_thr = P_GW,
             role = "ancestry"),
  data.table(set = "EAS, P < 5e-6", exposure = c("IPF_EAS", "LC_EAS"), outcome = c("LC_EAS", "IPF_EAS"), pop = "EAS",
             p_thr = P_SUGG, role = "sensitivity"))
AN[, id := sprintf("A%02d", .I)]
AN[, family := fcase(role %in% c("primary", "secondary"), "MR1 Allen IPF <-> lung cancer (EUR)",
                     role == "GBMI", "MR2 GBMI IPF <-> lung cancer (EUR)",
                     role == "ancestry", "MR3 EAS", default = NA_character_)]
AN[, label := paste0(mr_label(exposure), " \u2192 ", mr_label(outcome))]
say("Pre-specified analyses: ", nrow(AN), "")
print(AN[, .(id, set, role, label, p_thr)])

ref <- list(EUR = load_ref("EUR"), EAS = load_ref("EAS"))

# ---------- Analysis by analysis ----------
say(""); say("=== Instruments and estimates ===")
IV <- list(); RES <- list(); SENS <- list(); SUB <- list(); LOO <- list()
for (k in seq_len(nrow(AN))) {
  a <- AN[k]
  iv <- build_iv(a, ref)
  if (nrow(iv)) {
    iv[, locus_window_class := locus_class]
    iv <- cbind(iv, tag_ltl(iv, a$pop, ref), steiger_flag(iv, a))
    iv[, telomere_ltl := !is.na(ltl_p) & ltl_p < LTL_P]
    iv[, locus_class := fifelse(telomere_ltl, "telomere", fifelse(locus_class == "telomere", "other", locus_class))]
    iv[telomere_ltl & (is.na(locus) | locus_window_class != "telomere"), locus := "LTL-associated"]
    iv[locus_window_class == "telomere" & !telomere_ltl, locus := NA_character_]
    say(sprintf("    telomere-related (LTL P < %g): %d (SNP itself %d, proxy %d; LTL not found for %d); %d removed for wrong Steiger direction, %d undecidable",
                LTL_P, sum(iv$telomere_ltl), sum(iv$telomere_ltl & iv$ltl_source == "self"),
                sum(iv$telomere_ltl & iv$ltl_source == "proxy"), sum(iv$ltl_source == "none"),
                sum(iv$steiger_ok %in% FALSE), sum(is.na(iv$steiger_ok))))
  }
  IV[[a$id]] <- iv
  if (!nrow(iv)) next
  iv_all <- iv
  iv <- iv_all[!(steiger_ok %in% FALSE)]
  if (!nrow(iv)) { say("    No instruments after the Steiger filter"); next }
  m <- run_mr(iv, a)
  RES[[a$id]] <- m$res; SENS[[a$id]] <- m$sens
  # Locus sensitivity
  subsets <- list(`excl. MUC5B region` = iv$locus_class != "MUC5B", `excl. LTL-associated SNPs` = iv$locus_class != "telomere",
                  `LTL-associated SNPs only` = iv$locus_class == "telomere", `excl. MHC` = iv$locus_class != "MHC",
                  `excl. 15q25` = iv$locus_class != "15q25")
  for (s in names(subsets)) {
    keep <- subsets[[s]]
    if (all(keep) || !any(keep)) next                     # no instrument at the locus (or all of them): not computed
    r <- ivw_row(iv[keep], a); r[, `:=`(id = a$id, subset = s)]
    SUB[[paste(a$id, s)]] <- r
  }
  if (nrow(iv_all) > nrow(iv)) {                          # IVW without the Steiger filter (sensitivity)
    r <- ivw_row(iv_all, a); r[, `:=`(id = a$id, subset = "no Steiger filter")]
    SUB[[paste(a$id, "noSteiger")]] <- r
  }
  if (nrow(iv) >= 3L) {
    LOO[[a$id]] <- rbindlist(lapply(seq_len(nrow(iv)), function(i) {
      r <- ivw_row(iv[-i], a); r[, `:=`(id = a$id, left_out = iv$rsid[i], left_out_locus = iv$locus[i])]
    }))
  }
}
# fill = TRUE: analyses without instruments (e.g. no locus with P < 5e-8 in the never-smoker lung cancer GWAS, A15, A20) have only the columns of build_iv, without telomere and Steiger columns
IV <- rbindlist(IV, fill = TRUE); RES <- rbindlist(RES); SENS <- rbindlist(SENS)
SUB <- rbindlist(SUB, fill = TRUE); LOO <- rbindlist(LOO, fill = TRUE)

# ---------- Summary ----------
add_or <- function(d) {
  d[, `:=`(or = exp(beta), or_lo = exp(beta - qnorm(0.975) * se), or_hi = exp(beta + qnorm(0.975) * se))]
  d[, or_per_doubling := exp(beta * log(2))]
  d
}
RES <- add_or(AN[, .(id, set, role, family, exposure, outcome, label)][RES, on = "id"])
main <- RES[grepl("^IVW|^Wald", method)]
main[!is.na(family), fdr := p.adjust(p, "BH"), by = family]
RES[main, fdr := i.fdr, on = .(id, method)]
SENS <- AN[, .(id, set, role, label)][SENS, on = "id"]
SENS[main, `:=`(se_ivw = i.se, or_mde_80 = exp(Z80 * i.se)), on = "id"]
SUB <- if (nrow(SUB)) add_or(AN[, .(id, set, role, label)][SUB, on = "id"]) else SUB
LOO <- if (nrow(LOO)) add_or(AN[, .(id, label)][LOO, on = "id"]) else LOO

fwrite(IV, file.path(DIRS$tables, "52_mr_instruments.csv"))
fwrite(RES, file.path(DIRS$tables, "52_mr_results.csv"))
fwrite(SENS, file.path(DIRS$tables, "52_mr_sensitivity.csv"))
fwrite(SUB, file.path(DIRS$tables, "52_mr_locus_subsets.csv"))
fwrite(LOO, file.path(DIRS$tables, "52_mr_leave_one_out.csv"))

say(""); say("=== Main estimates (IVW; BH correction within test families; East Asian 5e-6 is a sensitivity analysis without correction) ===")
print(main[, .(id, family = substr(family, 1, 3), label, method, n_iv, OR = round(exp(beta), 3), lo = round(exp(beta - 1.96 * se), 3),
               hi = round(exp(beta + 1.96 * se), 3), p = signif(p, 3), fdr = signif(fdr, 3))])
say(""); say("=== Other methods ===")
print(RES[!grepl("^IVW|^Wald", method), .(id, method, n_iv, OR = round(or, 3), lo = round(or_lo, 3),
                                           hi = round(or_hi, 3), p = signif(p, 3))])
say(""); say("=== Heterogeneity, pleiotropy and power ===")
print(SENS[, .(id, n_iv, F_median = round(F_median), Q_p = signif(Q_p, 3), egger_int_p = signif(egger_intercept_p, 3),
               I2_GX = round(I2_GX, 2), presso_p = presso_global_p, outliers = presso_n_outliers,
               OR_detectable_80 = round(or_mde_80, 3))])
if (nrow(SUB)) {
  say(""); say("=== Locus sensitivity (IVW) ===")
  print(SUB[, .(id, subset, method, n_iv, OR = round(or, 3), lo = round(or_lo, 3), hi = round(or_hi, 3), p = signif(p, 3))])
}
say(""); say("=== Pre-specified loci among the instruments ===")
print(IV[locus_class != "other", .(id, rsid, locus, ltl_p = signif(ltl_p, 2), steiger_ok, bx = round(bx, 3), by = round(by, 3),
                                   py = signif(py, 3), wald_or = round(exp(by / bx), 3))])

# ---------- Figures ----------
say(""); say("=== Figures ===")
fp <- rbind(main[, .(id, set, role, label, what = "All instruments", n_iv, or, or_lo, or_hi, p)],
            if (nrow(SUB)) SUB[subset %in% c("excl. MUC5B region", "excl. LTL-associated SNPs", "LTL-associated SNPs only"),
                               .(id, set, role, label, what = paste0("IVW, ", subset), n_iv, or, or_lo, or_hi, p)])
fp[what == "All instruments", what := "IVW, all instruments"]
fp[, what := factor(what, c("IVW, all instruments", "IVW, excl. MUC5B region", "IVW, excl. LTL-associated SNPs",
                            "IVW, LTL-associated SNPs only"))]
fp[, set := factor(set, unique(AN$set))]
fp[, row := factor(label, rev(unique(AN$label)))]
fp[, sig := factor(fifelse(p < 0.05, "P < 0.05", "P \u2265 0.05"), c("P < 0.05", "P \u2265 0.05"))]
fp[, n_txt := paste0("n=", n_iv)]
# The four instrument sets are shown in separate columns (side by side in one row) rather than dodged within one panel, avoiding differences in dodge direction between ggplot2 versions
p1 <- ggplot(fp, aes(or, row)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(xmin = or_lo, xmax = or_hi), width = 0, linewidth = 0.4, orientation = "y", colour = PAL[1]) +
  geom_point(aes(shape = sig), size = 1.8, colour = PAL[1]) +
  geom_text(aes(x = or_hi, label = n_txt), hjust = -0.2, size = 2.2, colour = "grey40") +
  scale_x_log10(expand = expansion(mult = c(0.05, 0.25))) +
  scale_shape_manual(values = c(16, 1), name = NULL, drop = FALSE) +
  facet_grid(set ~ what, scales = "free", space = "free_y") +
  labs(x = "OR per unit increase in log-odds of genetic liability to the exposure (95% CI)", y = NULL,
       title = "Bidirectional Mendelian randomization between IPF and lung cancer",
       caption = paste0("Instruments: P < 5e-8 (EAS sensitivity: P < 5e-6), clumped at r2 < 0.001 within 10 Mb in 1000 Genomes EUR/EAS; Steiger-filtered.\n",
                        "IVW with multiplicative random effects (Wald ratio with 1 instrument). LTL-associated: SNP or r2 >= 0.8 proxy with P < 5e-8 for leukocyte telomere length.")) +
  theme_paper(base_size = 8) + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))
save_fig(p1, "figS_mr_forest_all", width = 13.5, height = max(5, 0.25 * nrow(unique(fp[, .(set, label)])) + 2))

sc_ids <- AN[(exposure == "IPF_EUR" & outcome %in% c("LC_EUR", "LUAD_EUR")) | (exposure == "LC_EUR" & outcome == "IPF_EUR")]$id
sc_ids <- intersect(sc_ids, unique(IV$id))
if (length(sc_ids)) {
  sp <- copy(IV[id %in% sc_ids & !(steiger_ok %in% FALSE)])
  sp[bx < 0, `:=`(bx = -bx, by = -by)]                   # exposure effects made positive, so slopes are easier to read
  sp <- AN[, .(id, label)][sp, on = "id"]
  ln <- RES[id %in% sc_ids & (grepl("^IVW", method) | method == "MR-Egger")]
  eg <- SENS[id %in% sc_ids, .(id, egger_intercept)]
  ln <- eg[ln, on = "id"][, intercept := fifelse(method == "MR-Egger", egger_intercept, 0)]
  ln <- AN[, .(id, label)][ln, on = "id"]
  ln[, method := sub(" \\(.*\\)$", "", method)]
  sp[, locus_class := factor(locus_class, c("MUC5B", "telomere", "MHC", "15q25", "other"))]
  p2 <- ggplot(sp, aes(bx, by)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_errorbar(aes(ymin = by - 1.96 * sey, ymax = by + 1.96 * sey), width = 0, linewidth = 0.3, colour = "grey60") +
    geom_errorbar(aes(xmin = bx - 1.96 * sex, xmax = bx + 1.96 * sex), width = 0, linewidth = 0.3, colour = "grey60",
                  orientation = "y") +
    geom_point(aes(colour = locus_class), size = 1.6) +
    geom_abline(data = ln, aes(slope = beta, intercept = intercept, linetype = method), linewidth = 0.4) +
    ggrepel::geom_text_repel(data = sp[locus_class != "other"], aes(label = locus), size = 2.3, min.segment.length = 0) +
    scale_colour_manual(values = c(MUC5B = PAL[2], telomere = PAL[3], MHC = PAL[4], `15q25` = PAL[5], other = "grey30"),
                        labels = c(MUC5B = "MUC5B region", telomere = "LTL-associated", MHC = "MHC", `15q25` = "15q25", other = "Other"),
                        name = "Locus", drop = TRUE) +
    facet_wrap(~ label, scales = "free") +
    labs(x = "SNP effect on exposure (log OR)", y = "SNP effect on outcome (log OR)", linetype = NULL) +
    theme_paper(base_size = 8) + theme(legend.position = "bottom")
  save_fig(p2, "figS_mr_scatter", width = 10, height = 4)
}

dbDisconnect(con, shutdown = TRUE)
log_stop()
