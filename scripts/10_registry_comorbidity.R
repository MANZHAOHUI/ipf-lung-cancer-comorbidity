# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 10: population layer -- individual-level bidirectional temporal association of IPF and lung cancer in the Finnish nationwide registries
#
# Questions: at the individual level, are IPF and lung cancer risk factors for each other's later occurrence? Is the association concentrated around diagnosis (detection bias),
#           consistent across histological types, prominent relative to other cancers and other respiratory diseases, and explicable by smoking alone?
#
# Data: FinnGen Risteys R10 "survival analyses between endpoints" (public web API, no registration, downloaded by 04).
#   FinnGen DF10 has more than 412,000 participants, with registry follow-up from 1998-01-01 to 2021-12-31.
#   Risteys methods (r10.risteys.finngen.fi/documentation, checked 2026-11-03): case-cohort design (random subcohort of 10,000 per analysis +
#   all outcome cases outside the subcohort), Cox regression with the exposure endpoint as a time-varying covariate (0 before, 1 after diagnosis), weighted by inverse sampling probability,
#   robust standard errors; adjusted only for birth year and sex; people with the outcome before 1998 excluded (incident cases only); reported only if every cell of the 2x2 table has >= 10
#   and the outcome >= 25 individuals; endpoint pairs that overlap hierarchically or share ICD codes are not reported.
#   hr_lag column: 0 = whole follow-up; 1 = within 1 year after exposure; 5 = 1-5 years; 15 = 5-15 years (window-specific HR).
#   Endpoints: IPF (ICD-10 J84.1); C3_BRONCHUS_LUNG (malignant neoplasm of bronchus and lung, reference group the whole population);
#         *_EXALLC (reference group excludes everyone with any cancer; the only version of FinnGen's histological endpoints).
#
# Analyses:
#   (1) bidirectional association: IPF -> lung cancer, lung cancer -> IPF (whole follow-up); the version whose reference group excludes all cancers as sensitivity analysis
#   (2) histology: non-small cell, adenocarcinoma, squamous cell, small cell (_EXALLC versions), both directions (not reported by Risteys = not estimated)
#   (3) time windows: HR of IPF -> lung cancer at <1 year, 1-5 years and 5-15 years, to judge whether the association is confined to the work-up after IPF diagnosis
#   (4) site specificity: IPF -> cancers by site (_EXALLC versions) -- whether lung cancer is higher than other sites
#   (5) context: rank of IPF among all non-cancer exposure endpoints -> lung cancer (whole follow-up), with COPD, recorded smoking, all ILD and sarcoidosis
#   (6) unmeasured confounding: E-value (VanderWeele & Ding 2017 Ann Intern Med); with the association of recorded smoking (SMOKING endpoint) with IPF and lung cancer
#       as benchmark, the bias bound of Ding & VanderWeele 2016 Epidemiology B = RR_EU·RR_UD / (RR_EU + RR_UD − 1)
#       gives the lower bound HR / B of the HR "if smoking acted as a worst-case confounder with its observed strength". Both outcomes are rare, so HR approximates RR.
#
# Output:
#   DIRS$tables/10_registry_assoc.csv          all HRs used in this layer (with E-values)
#   DIRS$tables/10_registry_context.csv        all HRs of non-cancer exposures -> lung cancer and their ranks
#   DIRS$tables/10_registry_summary.csv        summary numbers cited in the text
#   DIRS$figures/fig1_registry_comorbidity.(png|pdf)
#
# Acknowledgement and citation (FinnGen requirement): "We want to acknowledge the participants and investigators of the FinnGen study."
#   Kurki MI et al. Nature 2023;613:508-518. The Risteys pages state no data use terms (checked 2026-11-03).
# Environment: Windows + RStudio (project RStudio project), under 1 minute.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "10_registry_comorbidity"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages(library(data.table))
say_config()

# ---------- Reading and checks ----------
say("=== Reading Risteys ", RISTEYS_RELEASE, " survival analyses between endpoints ===")
COLS <- c("prior_name", "outcome_name", "hr_lag", "prior_longname", "outcome_longname", "hr", "ci_min", "ci_max", "p", "N")
read_risteys <- function(ep) {
  f <- risteys_file(ep)
  if (!file.exists(f)) stop("Missing ", f, "; run 04_download_misc first")
  d <- fread(f, encoding = "UTF-8")
  if (!identical(names(d), COLS)) stop(basename(f), " has unexpected column names: ", paste(names(d), collapse = ", "))
  if (!all(d$hr_lag %in% c(0L, 1L, 5L, 15L))) stop(basename(f), " has hr_lag values other than 0/1/5/15")
  if (!all(d$prior_name == ep | d$outcome_name == ep)) stop(basename(f), " contains rows unrelated to ", ep, "")
  say(sprintf("  %s: %s rows (%s as exposure, %s as outcome)", basename(f), format(nrow(d), big.mark = ","),
              format(sum(d$prior_name == ep), big.mark = ","), format(sum(d$outcome_name == ep), big.mark = ",")))
  d
}
ipf <- read_risteys("IPF")
lc  <- read_risteys("C3_BRONCHUS_LUNG")
all_rows <- unique(rbind(ipf, lc))

WIN <- c("0" = "Whole follow-up", "1" = "<1 year", "5" = "1-5 years", "15" = "5-15 years")
LAB <- c(IPF = "IPF", C3_BRONCHUS_LUNG = "Lung cancer", C3_BRONCHUS_LUNG_EXALLC = "Lung cancer",
         C3_LUNG_NONSMALL_EXALLC = "NSCLC", C3_NSCLC_ADENO_EXALLC = "Adenocarcinoma",
         C3_NSCLC_SQUAM_EXALLC = "Squamous cell carcinoma", C3_SCLC_EXALLC = "Small cell carcinoma")

evalue <- function(rr) ifelse(rr <= 1, 1, rr + sqrt(rr * pmax(rr - 1, 0)))   # E-value of RR <= 1 set to 1 (used here only for rows with HR > 1)
pick <- function(prior, outcome, lag = 0L, required = TRUE) {
  r <- all_rows[prior_name == prior & outcome_name == outcome & hr_lag == lag]
  if (nrow(r) > 1L) stop("Duplicated row: ", prior, " → ", outcome, " lag ", lag)
  if (!nrow(r) && required) stop("Not reported by Risteys: ", prior, " → ", outcome, " lag ", lag)
  r
}
fmt <- function(r) sprintf("HR %.2f (%.2f-%.2f), P = %.1e, %d outcome cases among the exposed", r$hr, r$ci_min, r$ci_max, r$p, r$N)

# ---------- (1)(2) Bidirectional association and histology ----------
say(""); say("=== (1)(2) Bidirectional association and histology (whole follow-up) ===")
pairs <- rbind(
  data.table(analysis = "primary",     prior = "IPF", outcome = "C3_BRONCHUS_LUNG"),
  data.table(analysis = "primary",     prior = "C3_BRONCHUS_LUNG", outcome = "IPF"),
  data.table(analysis = "controls_exclude_all_cancer", prior = "IPF", outcome = "C3_BRONCHUS_LUNG_EXALLC"),
  data.table(analysis = "controls_exclude_all_cancer", prior = "C3_BRONCHUS_LUNG_EXALLC", outcome = "IPF"),
  data.table(analysis = "histology", prior = "IPF",
             outcome = c("C3_LUNG_NONSMALL_EXALLC", "C3_NSCLC_ADENO_EXALLC", "C3_NSCLC_SQUAM_EXALLC", "C3_SCLC_EXALLC")),
  data.table(analysis = "histology",
             prior = c("C3_LUNG_NONSMALL_EXALLC", "C3_NSCLC_ADENO_EXALLC", "C3_NSCLC_SQUAM_EXALLC", "C3_SCLC_EXALLC"),
             outcome = "IPF"))
bid <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  r <- pick(pairs$prior[i], pairs$outcome[i], 0L, required = pairs$analysis[i] != "histology")
  if (!nrow(r)) {
    say(sprintf("  %-28s -> %-26s not estimated (Risteys minimum count rule not met)", pairs$prior[i], pairs$outcome[i]))
    return(NULL)
  }
  say(sprintf("  %-28s → %-26s %s", pairs$prior[i], pairs$outcome[i], fmt(r)))
  cbind(analysis = pairs$analysis[i], r)
}))

# ---------- (3) Time windows ----------
say(""); say("=== (3) IPF -> lung cancer: by time window after IPF diagnosis ===")
win <- rbindlist(lapply(c("C3_BRONCHUS_LUNG", "C3_BRONCHUS_LUNG_EXALLC"), function(o)
  rbindlist(lapply(c(1L, 5L, 15L), function(l) {
    r <- pick("IPF", o, l)
    say(sprintf("  %-24s %-11s %s", o, WIN[as.character(l)], fmt(r)))
    cbind(analysis = "time_window", r)
  }))))

# ---------- (4) Site specificity ----------
say(""); say("=== (4) IPF -> cancers by site (reference group excludes all cancers, whole follow-up) ===")
site <- ipf[prior_name == "IPF" & hr_lag == 0L & grepl("^C3_.*_EXALLC$", outcome_name)][order(-hr)]
site[, is_lung := outcome_name %in% names(LAB)]
for (i in seq_len(nrow(site)))
  say(sprintf("  %-42s %s%s", site$outcome_name[i], fmt(site[i]), if (site$is_lung[i]) "  [lung]" else ""))
site_tab <- cbind(analysis = "site_specificity", site[, ..COLS])

# ---------- (5) Context: non-cancer exposures -> lung cancer ----------
say(""); say("=== (5) Position of IPF among non-cancer exposure endpoints -> lung cancer (whole follow-up) ===")
ctx <- lc[outcome_name == "C3_BRONCHUS_LUNG" & hr_lag == 0L & !grepl("^C3_", prior_name)][order(-hr)]
ctx[, rank := seq_len(.N)]
COMP <- c(IPF = "IPF", J10_COPD = "COPD", SMOKING = "Registry-recorded smoking",
          ILD_ENDPOINTS = "All ILD", D3_SARCOIDOSIS = "Sarcoidosis")
miss <- setdiff(names(COMP), ctx$prior_name)
if (length(miss)) stop("Missing for the context comparison: ", paste(miss, collapse = ", "))
ipf_rank <- ctx[prior_name == "IPF", rank]
say(sprintf("  %d non-cancer exposure endpoints have a reported HR for lung cancer; IPF ranks %d (top %.1f%%)",
            nrow(ctx), ipf_rank, 100 * ipf_rank / nrow(ctx)))
# The loop variable must not be called p: ctx has a column named p (P value), and data.table would take the column first
for (ep in names(COMP)) { r <- ctx[prior_name == ep]; say(sprintf("  rank %4d  %-26s %s", r$rank, COMP[ep], fmt(r))) }

# ---------- (6) Unmeasured confounding ----------
say(""); say("=== (6) E-values and bias bound benchmarked on recorded smoking ===")
smk_ipf <- pick("SMOKING", "IPF", 0L)
smk_lc  <- pick("SMOKING", "C3_BRONCHUS_LUNG", 0L)
B <- smk_ipf$hr * smk_lc$hr / (smk_ipf$hr + smk_lc$hr - 1)
say(sprintf("  recorded smoking -> IPF %s", fmt(smk_ipf)))
say(sprintf("  recorded smoking -> lung cancer %s", fmt(smk_lc)))
say(sprintf("  bias bound B = %.2f (largest factor by which smoking with its observed strength could change the HR in the worst case)", B))
assoc <- rbind(bid, win, site_tab, use.names = TRUE)
assoc[, `:=`(window = WIN[as.character(hr_lag)], E_value = evalue(hr), E_value_ci = evalue(ci_min),
             hr_lower_bound_smoking = hr / B)]
for (a in c("IPF", "C3_BRONCHUS_LUNG")) {
  r <- assoc[analysis == "primary" & prior_name == a]
  say(sprintf("  %s -> %s: E-value %.2f (CI limit %.2f); lower bound of the HR with smoking as worst-case confounder %.2f",
              LAB[r$prior_name], LAB[r$outcome_name], r$E_value, r$E_value_ci, r$hr_lower_bound_smoking))
}
say("  Interpretation: the E-value is the RR that an unmeasured confounder would need with both exposure and outcome to explain the observed HR away;")
say("        a lower bound < 1 means that recorded smoking acting with its observed strength could, in the worst case, explain the whole association.")

# ---------- Output tables ----------
tab_dir <- DIRS$tables
if (!dir.exists(tab_dir)) dir.create(tab_dir, recursive = TRUE)
if (!dir.exists(tab_dir)) stop("Failed to create table directory: ", tab_dir)
fwrite(assoc, file.path(tab_dir, "10_registry_assoc.csv"))
fwrite(ctx, file.path(tab_dir, "10_registry_context.csv"))
pr <- assoc[analysis == "primary"]
summ <- data.table(
  item = c("IPF_to_LC_HR", "IPF_to_LC_lo", "IPF_to_LC_hi", "LC_to_IPF_HR", "LC_to_IPF_lo", "LC_to_IPF_hi",
           "IPF_to_LC_lt1y_HR", "IPF_to_LC_1to5y_HR", "IPF_to_LC_5to15y_HR", "IPF_to_LC_5to15y_lo", "IPF_to_LC_5to15y_hi",
           "IPF_rank_among_noncancer_priors", "n_noncancer_priors", "COPD_to_LC_HR",
           "smoking_bias_bound_B", "IPF_to_LC_E_value", "IPF_to_LC_lower_bound_smoking"),
  value = c(pr[prior_name == "IPF", c(hr, ci_min, ci_max)], pr[prior_name == "C3_BRONCHUS_LUNG", c(hr, ci_min, ci_max)],
            win[outcome_name == "C3_BRONCHUS_LUNG"][order(hr_lag), hr],
            win[outcome_name == "C3_BRONCHUS_LUNG" & hr_lag == 15L, c(ci_min, ci_max)],
            ipf_rank, nrow(ctx), ctx[prior_name == "J10_COPD", hr],
            B, pr[prior_name == "IPF", E_value], pr[prior_name == "IPF", hr_lower_bound_smoking]))
fwrite(summ, file.path(tab_dir, "10_registry_summary.csv"))
say(""); say("Tables written: 10_registry_assoc.csv, 10_registry_context.csv, 10_registry_summary.csv")

# ---------- Figure ----------
lab_of <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
fa <- copy(assoc[analysis %in% c("primary", "histology")])
fa[, direction := ifelse(prior_name == "IPF", "IPF -> cancer", "Cancer -> IPF")]
fa[, cancer := lab_of(ifelse(prior_name == "IPF", outcome_name, prior_name))]
fa[analysis == "primary", cancer := "Lung cancer (all)"]
fa[, cancer := factor(cancer, rev(c("Lung cancer (all)", "NSCLC", "Adenocarcinoma", "Squamous cell carcinoma", "Small cell carcinoma")))]
fa[, direction := factor(direction, c("IPF -> cancer", "Cancer -> IPF"))]
xl <- scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 20, 50))
pa <- ggplot(fa, aes(hr, cancer, colour = direction)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_min, xmax = ci_max), width = 0.25, orientation = "y", position = position_dodge(width = 0.6)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = PAL[1:2], name = NULL) + xl +
  labs(x = "Hazard ratio (log scale)", y = NULL, title = "A  Bidirectional association",
       subtitle = "Whole follow-up; histology vs cancer-free controls") +
  theme_paper() + theme(legend.position = "bottom")

fb <- copy(win)
fb[, window := factor(WIN[as.character(hr_lag)], WIN[c("1", "5", "15")])]
fb[, controls := ifelse(grepl("EXALLC", outcome_name), "Controls without any cancer", "All controls")]
pb <- ggplot(fb, aes(window, hr, colour = controls)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(ymin = ci_min, ymax = ci_max), width = 0.2, position = position_dodge(width = 0.5)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.5)) +
  scale_y_log10(breaks = c(1, 2, 5, 10, 20, 50)) + scale_colour_manual(values = PAL[c(1, 6)], name = NULL) +
  labs(x = "Time since IPF diagnosis", y = "Hazard ratio for lung cancer (log scale)",
       title = "B  IPF -> lung cancer by time window") +
  theme_paper() + theme(legend.position = "bottom")

pc_dat <- copy(ctx)
pc_dat[, hl := ifelse(prior_name %in% names(COMP), COMP[prior_name], NA_character_)]
pc <- ggplot(pc_dat, aes(rank, hr)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.5, colour = "grey70") +
  geom_point(data = pc_dat[!is.na(hl)], aes(colour = hl == "IPF"), size = 2) +
  ggrepel::geom_text_repel(data = pc_dat[!is.na(hl)], aes(label = hl), size = 2.8, min.segment.length = 0, seed = SEED) +
  scale_colour_manual(values = c(`TRUE` = PAL[2], `FALSE` = PAL[1]), guide = "none") +
  scale_y_log10(breaks = c(0.5, 1, 2, 5, 10, 20)) +
  labs(x = sprintf("Rank among %d non-cancer exposure endpoints", nrow(ctx)), y = "Hazard ratio for lung cancer (log scale)",
       title = "C  Lung cancer risk after other conditions", subtitle = "Adjusted for birth year and sex only") +
  theme_paper()

fd <- copy(site)
fd[, site_lab := sub(" \\(controls excluding all cancers\\)$", "", outcome_longname)]
if (anyDuplicated(fd$site_lab)) stop("Site names are duplicated after removing the suffix")
fd[, site_lab := factor(site_lab, rev(site_lab))]            # already sorted by HR in decreasing order, highest at the top
pd <- ggplot(fd, aes(hr, site_lab, colour = is_lung)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_min, xmax = ci_max), width = 0.3, orientation = "y") + geom_point(size = 1.6) +
  scale_colour_manual(values = c(`TRUE` = PAL[2], `FALSE` = "grey40"), guide = "none") + xl +
  labs(x = "Hazard ratio after IPF (log scale)", y = NULL, title = "D  IPF -> cancer by site",
       subtitle = "Cancer-free controls") +
  theme_paper() + theme(axis.text.y = element_text(size = 6.5))

# wrap_elements: panels laid out independently, so the long y-axis labels of D do not shift B
fig1 <- patchwork::wrap_plots(lapply(list(pa, pb, pc, pd), patchwork::wrap_elements), ncol = 2) +
  patchwork::plot_annotation(caption = paste0(
    "Source: FinnGen ", RISTEYS_RELEASE, " (Risteys), Finnish nationwide health registries 1998-2021; case-cohort Cox models with ",
    "time-varying exposure, adjusted for birth year and sex. Registry-recorded smoking bias bound B = ", sprintf("%.2f", B), "."),
    theme = theme(plot.caption = element_text(colour = "grey45", size = 8, hjust = 0)))
save_fig(fig1, "fig1_registry_comorbidity", width = 12, height = 10)

log_stop()
