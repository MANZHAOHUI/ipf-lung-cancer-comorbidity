# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 90: six main figures and the supplementary figure (at the final print size of the submission)
#
# Reads only the result tables written by the previous steps and recomputes no statistic; every number of each panel can be found row by row in the corresponding table.
# Layout requirements in the "Main figures for submission" section of 00_plotting.R: width 183 mm, Arial, 7 pt, PDF + TIFF (600 dpi) + PNG.
# All text inside the figures is in English; titles and legends are in the Figure legends of the manuscript, not in the figures.
#
#   Figure 1  Registry comorbidity: follow-up windows, reverse association, tumour sites and lung cancer histology spectrum, position of IPF among all non-cancer antecedent diseases (10)
#   Figure 2  Genetics: genetic correlation (56), MR-Clust clusters and within-cluster effects (58), association and colocalisation at the TERT region (58), multivariable MR of telomere length (54)
#   Figure 3  SPP1⁺ macrophages: discovery cohorts (23), independent cohort (25), cross-study pooling of two integrated atlases (26)
#   Figure 4  Are the transcriptional changes of macrophages the same: correlation of differential profiles and commonly up-regulated genes (27)
#   Figure 5  Spatial: neighbourhood and composition comparisons of SPP1⁺ macrophages in Xenium (45)
#   Figure 6  Bulk cohorts and clinical outcomes: group comparisons, lung function, survival (31)
#   Supplementary Figure 1  TERT locus: effects of the lead variants in each GWAS, colocalisation with another IPF GWAS and in East Asians, eQTL colocalisation (59)
#
# Input: tables of steps 10, 23, 25, 26, 27, 31, 45, 54, 56, 58, 59 under DIRS$tables; DIRS$interim/l5_coloc58_regions.csv.gz (58)
# Output: DIRS$figures/main/Figure1 ... Figure6, SupplementaryFigure1 .(pdf|tiff|png)
# Environment: Windows + RStudio (project RStudio project), about 1 minute.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "90_main_figures"
log_start(SCRIPT_NAME)
for (p in c("data.table", "ggrepel", "patchwork", "systemfonts", "R.utils"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(patchwork) })
say_config()

tb <- function(f) {
  p <- file.path(DIRS$tables, f)
  if (!file.exists(p)) stop("Missing result table: ", p)
  fread(p)
}
f_reg <- file.path(DIRS$interim, "l5_coloc58_regions.csv.gz")
if (!file.exists(f_reg)) stop("Missing ", f_reg, " (58)")
COL <- c(blue = PAL[1], orange = PAL[2], green = PAL[3], grey = "grey45")
TXT <- SCI$axis_pt * PT                       # text in figures 6 pt
tag <- function(p, x) p + labs(tag = x)
# Forest plot: d needs lab (factor, top-to-bottom order), est, lo, hi; optional grp (colour)
forest <- function(d, xlab, null = 0, logx = FALSE, cols = NULL, legend = "none") {
  d <- copy(d); d[, lab := factor(lab, rev(unique(lab)))]
  g <- if ("grp" %in% names(d)) ggplot(d, aes(est, lab, colour = grp)) else ggplot(d, aes(est, lab))
  g <- g + geom_vline(xintercept = null, linetype = 2, linewidth = 0.3, colour = "grey50") +
    geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4) + geom_point(size = 1.1) +
    labs(x = xlab, y = NULL) + theme_sci() + theme(legend.position = legend, legend.title = element_blank())
  if (logx) g <- g + scale_x_log10()
  if (!is.null(cols)) g <- g + scale_colour_manual(values = cols)
  g
}

# ---------- Figure 1: registry ----------
say("=== Figure 1 ===")
ra <- tb("10_registry_assoc.csv"); rc <- tb("10_registry_context.csv")
d1 <- rbind(
  ra[analysis == "primary" & prior_name == "IPF", .(lab = "IPF \u2192 lung cancer, whole follow-up", hr, ci_min, ci_max, N, grp = "IPF first")],
  ra[analysis == "time_window" & outcome_name == "C3_BRONCHUS_LUNG", .(lab = paste0("  ", window, " after IPF"), hr, ci_min, ci_max, N, grp = "IPF first")],
  ra[analysis == "time_window" & outcome_name == "C3_BRONCHUS_LUNG_EXALLC" & window == "5-15 years",
     .(lab = "  5-15 years, no prior cancer", hr, ci_min, ci_max, N, grp = "IPF first")],
  ra[analysis == "primary" & outcome_name == "IPF", .(lab = "Lung cancer \u2192 IPF, whole follow-up", hr, ci_min, ci_max, N, grp = "Lung cancer first")])
d1[, lab := sprintf("%s (n = %d)", lab, N)]
p1a <- forest(d1[, .(lab, est = hr, lo = ci_min, hi = ci_max, grp)], "Hazard ratio (95% CI)", null = 1, logx = TRUE,
              cols = c("IPF first" = COL[["blue"]], "Lung cancer first" = COL[["orange"]]))
site <- ra[analysis == "site_specificity"][order(-hr)]
nm <- c(C3_SQUOMOUS_CELL_CARCINOMA_SKIN_EXALLC = "Skin, squamous cell", C3_SCLC_EXALLC = "Lung, small cell", C3_BRONCHUS_LUNG_EXALLC = "Lung, all",
        C3_NSCLC_SQUAM_EXALLC = "Lung, squamous cell", C3_NSCLC_ADENO_EXALLC = "Lung, adenocarcinoma", C3_LUNG_NONSMALL_EXALLC = "Lung, non-small cell",
        C3_COLON_EXALLC = "Colon", C3_NONHODGKIN_EXALLC = "Non-Hodgkin lymphoma", C3_COLON_ADENO_EXALLC = "Colon, adenocarcinoma",
        C3_COLORECTAL_ADENO_EXALLC = "Colorectal, adenocarcinoma", C3_MELANOMA_EXALLC = "Melanoma", C3_SKIN_EXALLC = "Skin, all",
        C3_CANCER_EXALLC = "Any cancer", C3_OTHER_SKIN_EXALLC = "Skin, non-melanoma", C3_BASAL_CELL_CARCINOMA_INCLAVO_EXALLC = "Skin, basal cell (incl. register)",
        C3_COLORECTAL_EXALLC = "Colorectal", C3_BASAL_CELL_CARCINOMA_EXALLC = "Skin, basal cell", C3_BREAST_ERPLUS_EXALLC = "Breast, ER-positive",
        C3_PROSTATE_EXALLC = "Prostate", C3_BREAST_EXALLC = "Breast")
if (anyNA(nm[site$outcome_name])) stop("10_registry_assoc.csv has tumour endpoints without a listed name: ", paste(site$outcome_name[is.na(nm[site$outcome_name])], collapse = ", "))
site[, `:=`(lab = sprintf("%s (n = %d)", nm[outcome_name], N), grp = fifelse(grepl("LUNG|SCLC|NSCLC", outcome_name), "Lung", "Other site"))]
p1b <- forest(site[, .(lab, est = hr, lo = ci_min, hi = ci_max, grp)], "Hazard ratio after IPF (95% CI)", null = 1, logx = TRUE,
              cols = c(Lung = COL[["blue"]], "Other site" = COL[["grey"]]), legend = "bottom")
rc[, key := fcase(prior_name == "IPF", "IPF", grepl("COPD", prior_name), "COPD", prior_name == "Z21_TOBAC_USE", "Tobacco use", default = NA_character_)]
hl <- rc[!is.na(key)][, .SD[which.max(hr)], by = key]
p1c <- ggplot(rc, aes(rank, hr)) + geom_hline(yintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.25, colour = "grey60") + geom_point(data = hl, colour = COL[["orange"]], size = 1.2) +
  ggrepel::geom_text_repel(data = hl, aes(label = sprintf("%s (rank %d)", key, rank)), size = TXT, family = sci_family(), colour = COL[["orange"]],
                           nudge_x = 250, segment.size = 0.2, min.segment.length = 0) +
  scale_y_log10() + labs(x = sprintf("Rank among precursor conditions (n = %s)", format(nrow(rc), big.mark = ",")), y = "Hazard ratio for lung cancer") + theme_sci()
save_fig_sci((tag(p1a, "a") / tag(p1c, "c")) | tag(p1b, "b"), "Figure1", height_mm = 120)

# ---------- Figure 2: genetics ----------
say("=== Figure 2 ===")
TR <- c(LC_EUR = "Lung cancer", LUAD_EUR = "LUAD", LUSC_EUR = "LUSC", SCLC_EUR = "SCLC", LCnever_EUR = "Never-smoker lung cancer", LTL = "Telomere length")
rg <- tb("56_ldsc_rg.csv")[trait1 == "IPF_EUR" & trait2 %in% names(TR)]
rg[, lab := factor(TR[trait2], TR)]; setorder(rg, lab)
p2a <- forest(rg[, .(lab = as.character(lab), est = rg, lo = rg - 1.96 * se, hi = rg + 1.96 * se)], "Genetic correlation with IPF (95% CI)")
as <- tb("58_mrclust_assignments.csv")[outcome %in% c("LC_EUR", "LUAD_EUR", "LUSC_EUR")]
as[bx < 0, `:=`(bx = -bx, by = -by)]                                    # oriented to the allele raising IPF risk
KC <- c("Negative cluster" = COL[["blue"]], "Positive cluster" = COL[["orange"]], Null = "grey55", Junk = "grey20")
cl <- tb("58_mrclust_clusters.csv")
ln <- cl[outcome %in% as$outcome & !cluster_class %in% c("Null", "Junk")]
as[, out := factor(TR[outcome], TR)]; ln[, out := factor(TR[outcome], TR)]
p2b <- ggplot(as, aes(bx, by)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_abline(data = ln, aes(slope = cluster_mean, intercept = 0, colour = kind), linewidth = 0.35, show.legend = FALSE) +
  geom_linerange(aes(ymin = by - 1.96 * sey, ymax = by + 1.96 * sey, colour = kind), linewidth = 0.25) + geom_point(aes(colour = kind), size = 0.8) +
  ggrepel::geom_text_repel(data = as[locus_class == "telomere"], aes(label = locus_label), size = SCI$min_pt * PT, family = sci_family(),
                           segment.size = 0.15, max.overlaps = 20, min.segment.length = 0) +
  facet_wrap(~ out, nrow = 1) + scale_colour_manual(values = KC, name = NULL) +
  labs(x = "Effect on IPF (log odds ratio per risk allele)", y = "Effect on outcome (log odds ratio)") + theme_sci() + theme(legend.position = "bottom")
ci <- cl[robust == TRUE]
ci[, lab := sprintf("%s: %s (%d variants)", TR[outcome], tolower(kind), n_variants)]
p2c <- forest(ci[, .(lab, est = or, lo = or_lo, hi = or_hi, grp = kind)], "Within-cluster odds ratio (95% CI)", null = 1, logx = TRUE, cols = KC)
su <- tb("58_locus_susie.csv")
tert <- su[locus_label == "TERT", locus_id[1]]
rg2 <- fread(f_reg)[locus_id == tert & trait == "LUAD_EUR"]
if (!nrow(rg2)) stop("No TERT x LUAD in the region file")
lead <- unique(rbind(su[locus_label == "TERT" & trait == "LUAD_EUR", .(rsid = hit_ipf, pos = hit_ipf_pos, p = hit_ipf_p)],
                     su[locus_label == "TERT" & trait == "LUAD_EUR", .(rsid = hit_trait, pos = hit_trait_pos, p = hit_trait_p)]))
lead <- lead[rsid %in% c(su[locus_label == "TERT" & trait == "LUAD_EUR" & PP.H4 >= 0.8, c(hit_ipf, hit_trait)],
                         su[locus_label == "TERT" & trait == "LUAD_EUR", hit_ipf[which.min(hit_ipf_p)]],
                         su[locus_label == "TERT" & trait == "LUAD_EUR", hit_trait[which.min(hit_trait_p)]])]
rr <- rbind(rg2[, .(pos, p = p_ipf, trait = "IPF")], rg2[, .(pos, p = p_trait, trait = "LUAD")])
lp <- merge(unique(lead[, .(rsid, pos)]), rr, by = "pos")
p2d <- ggplot(rr, aes(pos / 1e6, -log10(p))) + geom_point_big(size = 0.25, colour = "grey55") +
  geom_point(data = lp, colour = COL[["orange"]], size = 0.9) +
  ggrepel::geom_text_repel(data = lp, aes(label = rsid), size = SCI$min_pt * PT, family = sci_family(), colour = COL[["orange"]], segment.size = 0.15, min.segment.length = 0) +
  facet_wrap(~ trait, ncol = 1, scales = "free_y") + labs(x = sprintf("Chr %d position (Mb)", rg2$chr[1]), y = expression(-log[10](italic(P)))) + theme_sci()
sm <- su[locus_label %in% c("TERT", "STN1", "RTEL1") & trait %in% c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "LCnever_EUR"),
         .(pp = if (all(is.na(PP.H4))) NA_real_ else max(PP.H4, na.rm = TRUE)), by = .(locus_label, trait)]
sm <- merge(CJ(locus_label = c("TERT", "STN1", "RTEL1"), trait = c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "LCnever_EUR")), sm, by = c("locus_label", "trait"), all.x = TRUE)
sm[, `:=`(tr = factor(TR[trait], rev(TR)), lc = factor(locus_label, c("TERT", "STN1", "RTEL1")), txt = fifelse(is.na(pp), "n.t.", sprintf("%.2f", pp)))]
p2e <- ggplot(sm, aes(lc, tr, fill = pp)) + geom_tile(colour = "white", linewidth = 0.4) + geom_text(aes(label = txt), size = TXT, family = sci_family()) +
  scale_fill_gradient(low = "white", high = COL[["orange"]], limits = c(0, 1), breaks = c(0, 0.5, 1), na.value = "grey92", name = "Max PP.H4") +
  labs(x = "IPF risk locus", y = NULL) + theme_sci() + theme(panel.grid = element_blank(), legend.position = "bottom")
mv <- tb("54_mvmr_ltl.csv")[set == "Forward" & exp1 == "IPF_EUR" & outcome %in% names(TR)]
mv[, `:=`(lab = TR[outcome], grp = fifelse(exposure == "LTL", "Telomere length | IPF", "IPF | telomere length"))]
mv[, lab := factor(lab, TR)]; setorder(mv, lab, grp)
p2f <- ggplot(mv, aes(or_ivw, factor(lab, rev(levels(lab))), colour = grp)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_linerange(aes(xmin = or_lo, xmax = or_hi), linewidth = 0.4, position = position_dodge(width = 0.55)) + geom_point(size = 1.1, position = position_dodge(width = 0.55)) +
  scale_x_log10() + scale_colour_manual(values = c("Telomere length | IPF" = COL[["green"]], "IPF | telomere length" = COL[["blue"]]), name = NULL) +
  guides(colour = guide_legend(ncol = 1)) + labs(x = "MVMR odds ratio (95% CI)", y = NULL) + theme_sci() + theme(legend.position = "bottom")
save_fig_sci((tag(p2a, "a") | tag(p2c, "c")) / tag(p2b, "b") / (tag(p2d, "d") | tag(p2e, "e") | tag(p2f, "f")) + plot_layout(heights = c(0.8, 1.15, 1.15)),
             "Figure2", height_mm = 215)

# ---------- Figure 3: SPP1⁺ macrophages ----------
say("=== Figure 3 ===")
dn <- tb("23_spp1_denominators.csv")[denominator == "myeloid lineage"]
dl <- c(IPF_GSE136831 = "IPF vs control (GSE136831)", IPF_GSE135893 = "IPF vs control (GSE135893)", LUAD_GSE131907 = "LUAD tumour vs normal lung (GSE131907)",
        OtherILD_GSE135893 = "Other ILD vs control (GSE135893)", COPD_GSE136831 = "COPD vs control (GSE136831)")
if (anyNA(dl[dn$contrast])) stop("23_spp1_denominators.csv has comparisons without a listed name")
dn[, lab := sprintf("%s, %d vs %d", dl[contrast], n_case, n_ctrl)]; dn <- dn[match(names(dl), contrast)]
p3a <- forest(dn[, .(lab, est = diff_logit, lo = ci_lo, hi = ci_hi)], "Difference in logit share") + labs(title = "Discovery")
rp <- tb("25_replication.csv")
rl <- c("Primary: IPF vs control, donor, SPP1+ / myeloid" = "IPF vs control", "IPF (More_fibrotic samples only) vs control" = "More fibrotic IPF tissue vs control",
        "IPF (Less_fibrotic samples only) vs control" = "Less fibrotic IPF tissue vs control", "Paired: More vs Less fibrotic, IPF donors" = "More vs less fibrotic, same IPF donor")
rp <- rp[match(names(rl), comparison)]
if (anyNA(rp$estimate)) stop("25_replication.csv lacks an expected comparison")
rp[, lab := sprintf("%s (n = %d)", rl[comparison], n_units)]
p3b <- forest(rp[, .(lab, est = estimate, lo = ci_lo, hi = ci_hi)], "Difference in logit share") + labs(title = "Replication")
es <- tb("26_study_estimates.csv")[endpoint == "share"]; me <- tb("26_meta.csv")[endpoint == "share" & contrast %in% es$contrast]
CL <- c(IPF = "IPF vs control lung", OILD = "Other ILD vs control lung", COPD = "COPD vs control lung", LUAD = "LUAD tumour vs adjacent lung", LUSC = "LUSC tumour vs adjacent lung")
CL2 <- sub(" vs ", " vs\n", CL)
fr <- rbind(es[, .(contrast, lab = sprintf("%s (%d vs %d)", sub("_20[0-9]{2}$", "", study), n_case, n_ctrl), est, lo, hi, grp = fifelse(discovery, "Discovery study", "Independent study"))],
            me[, .(contrast, lab = sprintf("%s (k = %d)", sub(" \\(all independent\\)", "", set), k), est, lo, hi, grp = "Pooled")])
fr[, `:=`(panel = factor(CL2[contrast], CL2), key = paste(contrast, lab, sep = "@"))]
fr[, key := factor(key, rev(unique(key)))]
p3c <- ggplot(fr, aes(est, key, colour = grp, shape = grp)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4) + geom_point(size = 1.2) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") + scale_y_discrete(labels = function(x) sub("^[A-Z]+@", "", x)) +
  scale_colour_manual(values = c("Discovery study" = "grey45", "Independent study" = COL[["blue"]], Pooled = COL[["orange"]]), name = NULL) +
  scale_shape_manual(values = c("Discovery study" = 1, "Independent study" = 16, Pooled = 18), name = NULL) +
  labs(x = "Difference in logit share (95% CI)", y = NULL, title = "Integrated atlases (HLCA, LuCA)") +
  theme_sci() + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0, hjust = 0))
save_fig_sci(((tag(p3a, "a") / tag(p3b, "b")) | tag(p3c, "c")) + plot_layout(widths = c(0.8, 1.2)), "Figure3", height_mm = 150)

# ---------- Figure 4: differential profiles ----------
say("=== Figure 4 ===")
sc <- tb("27_signature_correlation.csv"); po <- tb("27_pooled_signatures.csv.gz")[set == "All studies"]
MARK <- tb("23_state_markers.csv")[state == tb("23_spp1_state.csv")$state, gene]
st <- sc[level == "study"]
ids <- unique(rbind(st[, .(contrast = contrast_a, study = study_a)], st[, .(contrast = contrast_b, study = study_b)]))
ids <- ids[order(match(contrast, names(CL)), study)]; ids[, lab := paste0(contrast, ": ", sub("_20[0-9]{2}$", "", study))]
key <- function(c, s) ids$lab[match(paste(c, s), paste(ids$contrast, ids$study))]
hm <- rbind(st[, .(a = key(contrast_a, study_a), b = key(contrast_b, study_b), rho)], st[, .(a = key(contrast_b, study_b), b = key(contrast_a, study_a), rho)],
            data.table(a = ids$lab, b = ids$lab, rho = 1))
hm[, `:=`(a = factor(a, ids$lab), b = factor(b, rev(ids$lab)))]
p4a <- ggplot(hm, aes(a, b, fill = rho)) + geom_tile() +
  scale_fill_gradient2(low = COL[["blue"]], mid = "white", high = COL[["orange"]], midpoint = 0, limits = c(-1, 1), name = "Spearman\ncorrelation") +
  labs(x = NULL, y = NULL) + theme_sci() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank())
common <- Reduce(intersect, split(po$gene, po$contrast))
pair <- function(cx, cy) {
  d <- merge(po[contrast == cx & gene %in% common, .(gene, x = logFC)], po[contrast == cy & gene %in% common, .(gene, y = logFC)], by = "gene")
  d[, mk := gene %in% MARK]
  ggplot(d, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.25) +
    geom_point_big(data = d[mk == FALSE], colour = "grey65", size = 0.15, alpha = 0.5) + geom_point(data = d[mk == TRUE], colour = COL[["orange"]], size = 0.7) +
    ggrepel::geom_text_repel(data = d[mk == TRUE & (abs(x) >= 1 | abs(y) >= 1)], aes(label = gene), size = SCI$min_pt * PT, family = sci_family(), fontface = "italic",
                             colour = COL[["orange"]], max.overlaps = 30, segment.size = 0.15, min.segment.length = 0) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, size = TXT, family = sci_family(),
             label = sprintf("Spearman rho = %.2f", cor(d$x, d$y, method = "spearman"))) +
    labs(x = paste0(CL[[cx]], " (log2 fold change)"), y = paste0(CL[[cy]], "\n(log2 fold change)")) + theme_sci()
}
sh <- tb("27_shared_up_genes.csv")
stc <- melt(sh, id.vars = "gene", measure.vars = grep("^status_", names(sh), value = TRUE), variable.name = "ctx", value.name = "status")
stc <- stc[, .N, by = .(ctx = sub("status_", "", ctx), status)]
stc[, `:=`(ctx = factor(CL[ctx], rev(CL[c("LUSC", "OILD", "COPD")])), status = factor(status, c("up", "not significant", "down", "not tested")))]
p4e <- ggplot(stc, aes(N, ctx, fill = status)) + geom_col(width = 0.7) +
  scale_fill_manual(values = c(up = COL[["orange"]], "not significant" = "grey75", down = COL[["blue"]], "not tested" = "grey92"), name = NULL) +
  labs(x = sprintf("Shared up-regulated genes (n = %d)", nrow(sh)), y = NULL) + theme_sci() + theme(legend.position = "bottom")
save_fig_sci((tag(p4a, "a") | (tag(pair("IPF", "LUAD"), "b") / tag(pair("IPF", "LUSC"), "c"))) / (tag(pair("IPF", "COPD"), "d") | tag(p4e, "e")) +
               plot_layout(heights = c(1.9, 1)), "Figure4", height_mm = 200)

# ---------- Figure 5: spatial ----------
say("=== Figure 5 ===")
nb <- tb("45_neighborhood.csv")[focal == "SPP1+ Macrophages"]
ns <- unique(nb[, .(final_CT, mean_log2_enr, fdr_vs_random)])[order(-mean_log2_enr)]
ns[, sig := fifelse(fdr_vs_random < 0.05, fifelse(mean_log2_enr > 0, "Enriched (FDR < 0.05)", "Depleted (FDR < 0.05)"), "Not significant")]
nb[, final_CT := factor(final_CT, rev(ns$final_CT))]; ns[, final_CT := factor(final_CT, rev(final_CT))]
p5a <- ggplot(nb, aes(log2_enr, final_CT)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.2, colour = "grey75", position = position_jitter(height = 0.2, width = 0, seed = 1)) +
  geom_point(data = ns, aes(mean_log2_enr, final_CT, colour = sig), size = 1.2) +
  scale_colour_manual(values = c("Enriched (FDR < 0.05)" = COL[["orange"]], "Depleted (FDR < 0.05)" = COL[["blue"]], "Not significant" = "grey40"), name = NULL) +
  labs(x = "log2 enrichment near SPP1+ macrophages", y = NULL) + theme_sci() + theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 1))
xt <- tb("45_tests.csv")
xl <- c("Primary: SPP1+ / all cells per pathology grade (within sample)" = "Per pathology grade, within sample",
        "ILD vs control (donor), SPP1+ / all cells" = "ILD vs control, share of all cells", "ILD vs control (donor), SPP1+ / myeloid" = "ILD vs control, share of myeloid cells",
        "IPF vs control (donor), SPP1+ / all cells" = "IPF vs control, share of all cells", "IPF vs control (donor), SPP1+ / myeloid" = "IPF vs control, share of myeloid cells")
xt <- xt[match(names(xl), analysis)]
if (anyNA(xt$estimate)) stop("45_tests.csv lacks an expected comparison")
xt[, lab := sprintf("%s (n = %d)", xl[analysis], n_units)]
p5b <- forest(xt[, .(lab, est = estimate, lo = ci_lo, hi = ci_hi)], "Difference in logit share (95% CI)")
save_fig_sci((tag(p5a, "a") | (tag(p5b, "b") / plot_spacer() + plot_layout(heights = c(1, 1.2)))) + plot_layout(widths = c(1, 0.8)), "Figure5", height_mm = 150)

# ---------- Figure 6: bulk cohorts and clinical outcomes ----------
say("=== Figure 6 ===")
gt <- tb("31_group_tests.csv")[!(contrast == "IPF vs Control" & subset == "with_overlap") & !(cohort == "TCGA_LUAD" & paired == FALSE)]
gt[, cs := sub("OtherILD", "Other ILD", sub("Tumor", "Tumour", contrast))]
ordc <- c("IPF vs Control", "CHP vs Control", "Other ILD vs Control", "COPD vs Control", "Tumour vs Normal")
gt <- gt[order(match(cs, ordc), cohort)]
gt[, `:=`(lab = sprintf("%s, %s (%d vs %d)", cs, sub("_", " ", cohort), n_case, n_ctrl), grp = factor(cs, ordc))]
p6a <- forest(gt[, .(lab, est = diff_logit, lo = lo, hi = hi, grp)], "Difference in logit share (95% CI)",
              cols = setNames(c(COL[["blue"]], PAL[6], PAL[4], COL[["grey"]], COL[["orange"]]), ordc))
lf <- tb("31_lung_function.csv")
lf[, `:=`(lab = sprintf("%s (n = %d)", sub("_", " ", cohort), n), out = fifelse(outcome == "fvc", "FVC, % predicted", "DLCO, % predicted"))]
p6b <- ggplot(lf, aes(beta_per_sd, factor(lab, rev(unique(lab))))) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4, colour = COL[["blue"]]) + geom_point(size = 1.1, colour = COL[["blue"]]) +
  facet_wrap(~ factor(out, c("FVC, % predicted", "DLCO, % predicted")), ncol = 1, scales = "free_y") +
  labs(x = "Change per SD (95% CI)", y = NULL) + theme_sci()
sv <- tb("31_survival.csv")
sv[, lab := sprintf("%s, %s (%d events / %d)", sub("_", " ", cohort), endpoint, adj_events, adj_n)]
p6c <- forest(sv[, .(lab, est = adj_hr, lo = adj_lo, hi = adj_hi)], "Adjusted hazard ratio per SD (95% CI)", null = 1, logx = TRUE)
save_fig_sci((tag(p6a, "a") | (tag(p6b, "b") / tag(p6c, "c") + plot_layout(heights = c(2, 1)))) + plot_layout(widths = c(1.15, 1)), "Figure6", height_mm = 125)

# ---------- Supplementary Figure 1: replication and expression source at the TERT locus (59) ----------
say("=== Supplementary Figure 1 ===")
al <- tb("59_tert_alleles.csv")
keys <- su[locus_label == "TERT" & trait == "LUAD_EUR" & hit_ipf_p < 5e-8, unique(hit_ipf)]       # genome-wide significant IPF signals in the IPF x LUAD fine-mapping
if (!length(keys) || !all(keys %in% al$snp)) stop("59_tert_alleles.csv lacks the lead variants of IPF x LUAD in 58")
TS <- c(IPF_EUR = "IPF (Allen 2022)", IPF_GBMI_EUR = "IPF (GBMI, European)", IPF_EAS = "IPF (GBMI, East Asian)", LC_EUR = "Lung cancer",
        LUAD_EUR = "LUAD", LUSC_EUR = "LUSC", SCLC_EUR = "SCLC", LCnever_EUR = "Never-smoker lung cancer", LC_EAS = "Lung cancer (BBJ, East Asian)",
        LTL = "Telomere length")
pa <- al[snp %in% keys & !is.na(z)]
pa[, `:=`(lab = factor(TS[trait], rev(TS)), snp = factor(snp, keys), anc = fifelse(ancestry == "EAS", "East Asian", "European"))]
ps1a <- ggplot(pa, aes(z, lab, colour = anc)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 1.2) + facet_wrap(~ snp, nrow = 1) + scale_colour_manual(values = c(European = COL[["blue"]], `East Asian` = COL[["orange"]]), name = NULL) +
  labs(x = "z score of the IPF risk allele", y = NULL) + theme_sci() + theme(legend.position = "bottom")
SH <- c(IPF_EUR = "IPF", IPF_GBMI_EUR = "IPF (GBMI EUR)", IPF_EAS = "IPF (GBMI EAS)", LC_EUR = "lung cancer", LUAD_EUR = "LUAD", LUSC_EUR = "LUSC",
        LCnever_EUR = "never-smoker lung cancer", LC_EAS = "lung cancer (BBJ)")
co <- tb("59_tert_coloc.csv")[!grepl("removed", analysis)]          # the LD sensitivity analysis removed no SNP and equals the main analysis; not drawn twice
cs <- co[, .(abf = abf_PP.H4[1], susie = if (all(is.na(PP.H4))) NA_real_ else max(PP.H4, na.rm = TRUE)), by = .(analysis, t1, t2)]
cs[, row := factor(paste(SH[t1], "\u00d7", SH[t2]), rev(unique(paste(SH[t1], "\u00d7", SH[t2]))))]
cl2 <- melt(cs, id.vars = c("row"), measure.vars = c("abf", "susie"), variable.name = "m", value.name = "pp")
cl2[, `:=`(m = factor(fifelse(m == "abf", "Single variant", "Multiple signals"), c("Single variant", "Multiple signals")),
           txt = fifelse(is.na(pp), "n.e.", sprintf("%.2f", pp)))]
ps1b <- ggplot(cl2, aes(m, row, fill = pp)) + geom_tile(colour = "white", linewidth = 0.4) + geom_text(aes(label = txt), size = TXT, family = sci_family()) +
  scale_fill_gradient(low = "white", high = COL[["orange"]], limits = c(0, 1), breaks = c(0, 0.5, 1), na.value = "grey92", guide = "none") +
  scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + theme_sci() + theme(panel.grid = element_blank(), panel.border = element_blank())
eq <- tb("59_tert_eqtl_coloc.csv")[!is.na(abf_PP.H4)]
eq[, `:=`(src = sub("^Natri ", "", source), tr = fifelse(trait == "IPF_EUR", "IPF", "LUAD"))]
eq[, row := paste0(gene, " | ", src)]
eq <- eq[order(gene, source != "GTEx lung", src)]
eq[, `:=`(row = factor(row, rev(unique(row))), txt = sprintf("%.2f", abf_PP.H4))]
ps1c <- ggplot(eq, aes(tr, row, fill = abf_PP.H4)) + geom_tile(colour = "white", linewidth = 0.3) + geom_text(aes(label = txt), size = SCI$min_pt * PT, family = sci_family()) +
  scale_fill_gradient(low = "white", high = COL[["orange"]], limits = c(0, 1), breaks = c(0, 0.5, 1), name = "PP.H4") +
  scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + theme_sci() +
  theme(panel.grid = element_blank(), panel.border = element_blank(), axis.text.y = element_text(size = SCI$min_pt), legend.position = "right")
save_fig_sci(tag(ps1a, "a") / (tag(ps1b, "b") | tag(ps1c, "c") + plot_layout(widths = c(1, 0.9))) + plot_layout(heights = c(0.85, 1.4)),
             "SupplementaryFigure1", height_mm = 200)
log_stop()
