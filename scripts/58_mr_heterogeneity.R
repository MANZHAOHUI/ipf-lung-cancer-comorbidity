# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 58: genetic layer -- heterogeneity of the effects of IPF risk loci on lung cancer (MR-Clust clustering + locus-by-locus colocalisation)
#
# Question: the overall effect of genetic liability to IPF on lung cancer is close to zero (52: IVW 1.014), but the ratio estimates of the instruments disagree clearly
#   (significant Cochran Q; weighted median differs from IVW). Is this disagreement random scatter, or do the instruments fall into classes with different directions of effect?
#   If so, which loci belong to each class, and on which histological subtype do they act?
#
# (1) MR-Clust (Foley et al. 2021 Bioinformatics; mrclust 0.1.0): a mixture model is fitted to the ratio estimates θ = βY/βX of the instruments (standard error seY/|βX|),
#     with components for several clusters of "equal effect", a null cluster (Null) and an outlier component (Junk); the number of clusters is chosen by BIC.
#     Exposure: IPF (Allen 2022); outcomes: lung cancer overall, LUAD, LUSC, SCLC, lung cancer in never smokers. Instruments are taken directly from the output of 52
#     (with the same Steiger filter as 52) without further selection.
#     Reporting rule (as recommended in the mrclust documentation): clusters with at least 4 variants with assignment probability >= 0.8 are "robust clusters"; the others are listed but not interpreted.
#     The EM algorithm starts from random values: a fixed seed gives the main result, and 20 further seeds are run, reporting how often the same clustering is obtained.
#     Within each cluster an IVW estimate is also given (ivw_row of 00_mr.R; Wald ratio for a single variant), with the number of LTL-related variants in the cluster.
#     Clusters are defined by the ratio estimates themselves, so within-cluster IVW P values are too small; they only describe the size and direction of each cluster's effect and are not used as hypothesis tests.
# (2) Locus-by-locus colocalisation (coloc.abf, coloc 5; priors p1 = p2 = 1e-4, p12 = 1e-5): IPF instruments are merged into loci within 500 kb,
#     with the region extended by 250 kb on each side; at each locus it is tested whether IPF and each of the five lung cancer outcomes, and IPF and LTL, share one causal variant.
#     Calls: PP.H4 >= 0.8 "shared signal"; PP.H3 >= 0.8 "both have signals, different causal variants"; PP.H1 >= 0.8 "only IPF has a signal";
#     otherwise "inconclusive". Direction: the most significant IPF SNP in the region, oriented to the allele raising IPF risk, and its z value in the other trait.
#     coloc.abf assumes at most one causal variant per trait in the region; loci with several independent IPF signals (such as the MUC5B region) are flagged in the table,
#     and their high PP.H3 cannot be read as "different causal variants".
#     Case-control traits use type = "cc" (N = cases + controls, s = proportion of cases); LTL is a standardised continuous trait (type = "quant", sdY = 1).
# (3) Colocalisation allowing several causal variants (SuSiE fine-mapping + coloc.susie; Wallace 2021 PLoS Genet): done only for "locus x trait" with minimum P < 1e-5
#     of the other trait in the region (traits without signal give no credible set). SNPs present in both traits and with MAF >= 0.01 in the 1000 Genomes European reference panel
#     (palindromic SNPs with frequency 0.42-0.58 removed); LD computed with PLINK on the reference panel (--r square),
#     with signs and effects converted to the alphabetically first allele. SuSiE is run for each trait separately (coloc::runsusie, at most 10 signals by default),
#     then each pair of credible sets is colocalised; calls as in (2) (PP.H4 >= 0.8 shared).
#     The reference panel has only 503 individuals and is not the GWAS sample: for each trait the s of susieR::estimate_s_rss is given (degree of inconsistency between z values and reference LD,
#     0 = fully consistent). Traits with very large z values (LTL) are most sensitive to LD deviations; their numbers of credible sets and colocalisation results must be read together with s.
#
# Input: DIRS$tables/52_mr_instruments.csv, 52_mr_results.csv, 52_mr_sensitivity.csv (52); DIRS$interim/l5_gwas.duckdb (50);
#       LDREF_DIR/EUR.{bed,bim,fam} and PLINK_EXE (05); DIRS$interim/ldref_EUR_b38.rds (load_ref of 00_mr.R, generated on the first run)
# Output:
#   DIRS$tables/58_mrclust_assignments.csv   cluster assignment and probability of each instrument for each outcome
#   DIRS$tables/58_mrclust_clusters.csv      mean, number of variants, within-cluster IVW, LTL-related variants and seed stability of each cluster for each outcome
#   DIRS$tables/58_locus_coloc.csv           colocalisation posteriors and direction of each locus x trait
#   DIRS$interim/l5_coloc58_regions.csv.gz   aligned per-SNP data used for colocalisation (for independent recomputation)
#   DIRS$tables/58_locus_susie.csv           number of SuSiE credible sets and s of each locus x trait, and the colocalisation posteriors and direction of each pair of credible sets
#   DIRS$interim/coloc58_ld/                 SNP lists, reference panel frequencies and LD matrices of each locus (for independent recomputation)
#   DIRS$figures/fig6c_mr_heterogeneity.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), about 5-10 minutes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "58_mr_heterogeneity"
log_start(SCRIPT_NAME)
for (p in c("data.table", "DBI", "duckdb", "MendelianRandomization", "coloc", "susieR", "mrclust", "ggrepel", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, " (mrclust is installed from GitHub, see 01_setup_environment.R)")
suppressPackageStartupMessages({ library(data.table); library(DBI); library(duckdb); library(MendelianRandomization); library(patchwork) })
say_config()
say("mrclust ", as.character(packageVersion("mrclust")), "; coloc ", as.character(packageVersion("coloc")),
    "; MendelianRandomization ", as.character(packageVersion("MendelianRandomization")))

EXPOSURE   <- "IPF_EUR"
LC5        <- c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR")
COLOC_TRAITS <- c(LC5, "LTL")
N_SEEDS    <- 20L          # MR-Clust seed stability
PROB_MIN   <- 0.8          # robust cluster: at least MIN_OBS variants with assignment probability >= 0.8
MIN_OBS    <- 4L
MERGE_KB   <- 500          # distance for merging instruments into loci
FLANK_KB   <- 250          # extension of the colocalisation region on each side
MIN_SNPS   <- 50L          # minimum number of SNPs shared by the two traits in a colocalisation region
PRIORS     <- c(p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
PP_CALL    <- 0.8
SUSIE_P    <- 1e-5         # SuSiE colocalisation only if the minimum P of the other trait in the region is below this
SUSIE_MAF  <- 0.01         # minimum MAF in the reference panel
SUSIE_MAX_SNPS <- 3000L    # maximum SNPs per locus entering SuSiE (if exceeded, those nearest to the lead SNPs of the two traits are kept)
LTL_N      <- 472174       # Codd 2021 (no N in the file, see 50)

con <- dbConnect(duckdb::duckdb())
gw_db <- normalizePath(file.path(DIRS$interim, "l5_gwas.duckdb"), winslash = "/", mustWork = FALSE)
if (!file.exists(gw_db)) stop("Missing ", gw_db, "; run 50_gwas_prep.R first")
dbExecute(con, sprintf("ATTACH '%s' AS g (READ_ONLY)", gw_db))
source(file.path(PROJ_ROOT, "scripts", "00_mr.R"))          # mr_gwas_meta, mr_label, tag_locus, align_to, ivw_row

f_in <- function(f) { p <- file.path(DIRS$tables, f); if (!file.exists(p)) stop("Missing output of 52: ", p, "; run 52_mr_bidirectional.R first"); p }
IV   <- fread(f_in("52_mr_instruments.csv"))
RES  <- fread(f_in("52_mr_results.csv"))
SENS <- fread(f_in("52_mr_sensitivity.csv"))
AN <- unique(RES[exposure == EXPOSURE & outcome %in% LC5, .(id, exposure, outcome, label)])
AN <- AN[match(LC5, outcome)][!is.na(id)]
if (nrow(AN) != length(LC5)) stop("Analyses of ", EXPOSURE, " -> the five lung cancer outcomes are incomplete in 52_mr_results.csv: found only ", paste(AN$outcome, collapse = ", "))
iv <- IV[id %in% AN$id & !(steiger_ok %in% FALSE)]
iv <- AN[, .(id, outcome)][iv, on = "id"]
# Locus names: pre-specified loci (MUC5B, telomere genes and others) by name, the others as "chromosome:position (Mb)"
iv[, locus_label := fifelse(!is.na(locus) & locus != "" & locus != "LTL-associated", locus, sprintf("chr%d:%.1fMb", chr, pos / 1e6))]
iv[, `:=`(theta = by / bx, theta_se = sey / abs(bx))]
say(sprintf("Instruments: %s", paste(sprintf("%s %d", AN$outcome, iv[, .N, by = outcome][match(AN$outcome, outcome)]$N), collapse = "; ")))

# ---------- (1) MR-Clust ----------
say(""); say("=== (1) MR-Clust ===")
fit_clust <- function(d, seed) {
  set.seed(seed)
  r <- mrclust::mr_clust_em(theta = d$theta, theta_se = d$theta_se, bx = d$bx, by = d$by, bxse = d$sex, byse = d$sey,
                            obs_names = d$rsid, plot_results = NULL)
  b <- as.data.table(r$results$best)
  b <- b[match(d$rsid, observation), .(rsid = observation, cluster_class = as.character(cluster_class), probability, cluster_mean)]
  if (anyNA(b$rsid)) stop("Some instruments are missing from the MR-Clust output")
  b
}
# Clustering signature independent of cluster numbering: the sets of variants in the same cluster
partition_sig <- function(b) paste(sort(vapply(split(b$rsid, b$cluster_class), function(v) paste(sort(v), collapse = ","), "")), collapse = " | ")
ASG <- list(); CLU <- list()
for (k in seq_len(nrow(AN))) {
  a <- AN[k]; d <- iv[id == a$id]
  if (nrow(d) < 2L * MIN_OBS) { say("  ", a$outcome, ": fewer than ", 2L * MIN_OBS, " instruments, skipped"); next }
  b <- fit_clust(d, SEED)
  sig0 <- partition_sig(b)
  same <- sum(vapply(seq_len(N_SEEDS), function(s) partition_sig(fit_clust(d, SEED + s)) == sig0, logical(1)))
  d <- cbind(d, b[, .(cluster_class, probability, cluster_mean)])
  d[, kind := fcase(cluster_class == "Null", "Null", cluster_class == "Junk", "Junk",
                    cluster_mean < 0, "Negative cluster", default = "Positive cluster")]
  cl <- d[, {
    r <- ivw_row(.SD, a)
    .(kind = kind[1], n_variants = .N, n_prob80 = sum(probability >= PROB_MIN), cluster_mean = cluster_mean[1],
      ivw_method = r$method, ivw_beta = r$beta, ivw_se = r$se, ivw_p = r$p,
      n_ltl = sum(locus_class == "telomere"), variants = paste(sprintf("%s(%s)", rsid, locus_label), collapse = "; "))
  }, by = cluster_class, .SDcols = c("rsid", "bx", "sex", "by", "sey")]
  cl[, robust := !cluster_class %in% c("Null", "Junk") & n_prob80 >= MIN_OBS]
  cl[, `:=`(id = a$id, outcome = a$outcome, n_iv = nrow(d), n_ltl_total = sum(d$locus_class == "telomere"),
            seeds_same_partition = same, seeds_tested = N_SEEDS, Q_p = SENS[id == a$id]$Q_p[1])]
  d[cl, robust := i.robust, on = "cluster_class"]
  ASG[[a$id]] <- d; CLU[[a$id]] <- cl
  say(sprintf("  %s %s: %d instruments, Q test P = %.2g; %d components; %d/%d seeds gave the same clustering", a$id, a$label, nrow(d),
              SENS[id == a$id]$Q_p[1], nrow(cl), same, N_SEEDS))
  print(cl[order(cluster_mean), .(cluster = cluster_class, kind, n = n_variants, n_prob80, robust, mean_logOR = round(cluster_mean, 3),
                                  OR_ivw = round(exp(ivw_beta), 3), lo = round(exp(ivw_beta - 1.96 * ivw_se), 3),
                                  hi = round(exp(ivw_beta + 1.96 * ivw_se), 3), p = signif(ivw_p, 3), n_ltl)])
}
ASG <- rbindlist(ASG); CLU <- rbindlist(CLU)
if (!nrow(ASG)) stop("MR-Clust completed for no outcome")
fwrite(ASG[, .(id, outcome, rsid, chr, pos, locus_label, locus_class, ea, oa, bx, sex, by, sey, theta, theta_se,
               cluster_class, kind, cluster_mean, probability, robust)], file.path(DIRS$tables, "58_mrclust_assignments.csv"))
fwrite(CLU[, .(id, outcome, n_iv, Q_p, cluster_class, kind, robust, n_variants, n_prob80, cluster_mean, ivw_method, ivw_beta, ivw_se, ivw_p,
               or = exp(ivw_beta), or_lo = exp(ivw_beta - qnorm(0.975) * ivw_se), or_hi = exp(ivw_beta + qnorm(0.975) * ivw_se),
               n_ltl, n_ltl_total, seeds_same_partition, seeds_tested, variants)], file.path(DIRS$tables, "58_mrclust_clusters.csv"))
say(""); say("Robust clusters (assignment probability >= ", PROB_MIN, " in at least ", MIN_OBS, " variants):")
rb <- CLU[robust == TRUE]
if (nrow(rb)) print(rb[, .(outcome, kind, n_prob80, mean_logOR = round(cluster_mean, 3), n_ltl, n_ltl_total)]) else say("  none")

# ---------- (2) Locus-by-locus colocalisation ----------
say(""); say("=== (2) Locus-by-locus colocalisation (coloc.abf) ===")
s <- unique(iv[, .(rsid, chr, pos, locus_label, locus_class)])[order(chr, pos)]
s[, grp := cumsum(c(TRUE, !(chr[-1] == chr[-.N] & diff(pos) <= MERGE_KB * 1e3)))]
LOCI58 <- s[, .(chr = chr[1], start = max(1L, min(pos) - as.integer(FLANK_KB * 1e3)), end = max(pos) + as.integer(FLANK_KB * 1e3),
                n_instruments = .N, instruments = paste(rsid, collapse = ";"),
                locus_label = { nm <- unique(locus_label[!grepl("^chr", locus_label)]); if (length(nm)) paste(nm, collapse = "/") else locus_label[1] },
                ltl_instrument = any(locus_class == "telomere")), by = grp]
LOCI58[, locus_id := sprintf("L%02d", .I)]
say(sprintf("  %d IPF instruments merged into %d loci (%d of them with several instruments)", nrow(s), nrow(LOCI58), sum(LOCI58$n_instruments > 1)))
gwas_region <- function(name, chr, start, end) {
  x <- as.data.table(dbGetQuery(con, sprintf(
    "SELECT chr, pos, ea, oa, beta, se, p, eaf FROM g.gwas_%s
     WHERE chr = %d AND pos BETWEEN %d AND %d AND length(ea) = 1 AND length(oa) = 1 AND se > 0", name, chr, start, end)))
  x[, `:=`(a_lo = pmin(ea, oa), a_hi = pmax(ea, oa))]
  x[!duplicated(x, by = c("chr", "pos", "a_lo", "a_hi")) & !duplicated(x, by = c("chr", "pos", "a_lo", "a_hi"), fromLast = TRUE)]
}
coloc_set <- function(beta, se, snp, trait) {
  m <- mr_gwas_meta[match(trait, name)]
  if (is.na(m$name)) stop("Not in mr_gwas_meta: ", trait)
  if (m$binary) list(beta = beta, varbeta = se^2, snp = snp, type = "cc", N = m$n_case + m$n_ctrl, s = m$n_case / (m$n_case + m$n_ctrl))
  else list(beta = beta, varbeta = se^2, snp = snp, type = "quant", N = LTL_N, sdY = 1)
}
CO <- list(); REG <- list()
for (i in seq_len(nrow(LOCI58))) {
  L <- LOCI58[i]
  x <- gwas_region(EXPOSURE, L$chr, L$start, L$end)
  for (tr in COLOC_TRAITS) {
    y <- gwas_region(tr, L$chr, L$start, L$end)
    h <- merge(x, y, by = c("chr", "pos", "a_lo", "a_hi"), suffixes = c("_x", "_y"))
    row <- data.table(locus_id = L$locus_id, trait = tr, nsnps = nrow(h))
    if (nrow(h) >= MIN_SNPS) {
      al <- align_to(h$ea_y, h$oa_y, h$beta_y, h$eaf_y, h$ea_x, h$oa_x)
      h[, `:=`(by = al$beta, snp = paste(chr, pos, a_lo, a_hi, sep = ":"))]
      # coloc gives an advisory warning ("minimum p value is ...") when the minimum P of a trait in the region is > 1e-6; that is exactly the "only IPF has a signal" situation,
      # and the column min_p_trait records the minimum P, so only this warning is suppressed; all other warnings go to the log as usual
      invisible(capture.output(cc <- withCallingHandlers(
        coloc::coloc.abf(coloc_set(h$beta_x, h$se_x, h$snp, EXPOSURE), coloc_set(h$by, h$se_y, h$snp, tr),
                         p1 = PRIORS[["p1"]], p2 = PRIORS[["p2"]], p12 = PRIORS[["p12"]]),
        warning = function(w) if (grepl("minimum p value is", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))))
      sm <- cc$summary
      lead <- h[which.min(p_x)]
      top <- as.data.table(cc$results)[which.max(SNP.PP.H4)]
      row <- cbind(row, data.table(PP.H0 = sm[["PP.H0.abf"]], PP.H1 = sm[["PP.H1.abf"]], PP.H2 = sm[["PP.H2.abf"]],
                                   PP.H3 = sm[["PP.H3.abf"]], PP.H4 = sm[["PP.H4.abf"]],
                                   ipf_lead = lead$snp, ipf_lead_p = lead$p_x, min_p_trait = min(h$p_y),
                                   z_trait_at_ipf_lead = sign(lead$beta_x) * lead$by / lead$se_y, p_trait_at_ipf_lead = lead$p_y,
                                   top_h4_snp = top$snp, top_h4_snp_pp = top$SNP.PP.H4))
      REG[[paste(L$locus_id, tr)]] <- h[, .(locus_id = L$locus_id, trait = tr, snp, chr, pos, ea = ea_x, oa = oa_x,
                                             beta_ipf = beta_x, se_ipf = se_x, p_ipf = p_x, beta_trait = by, se_trait = se_y, p_trait = p_y)]
    }
    CO[[paste(L$locus_id, tr)]] <- row
  }
}
CO <- rbindlist(CO, fill = TRUE)
if (!"PP.H4" %in% names(CO)) stop("At every locus fewer than ", MIN_SNPS, " SNPs are shared by IPF and each trait; check coordinates and alleles of the GWAS database (l5_gwas.duckdb)")
CO <- LOCI58[, .(locus_id, locus_label, chr, start, end, n_instruments, instruments, ltl_instrument)][CO, on = "locus_id"]
CO[, call := fcase(is.na(PP.H4), "too few SNPs", PP.H4 >= PP_CALL, "shared signal", PP.H3 >= PP_CALL, "distinct signals",
                   PP.H1 >= PP_CALL, "IPF only", default = "inconclusive")]
CO[, direction := fcase(call == "shared signal" & z_trait_at_ipf_lead > 0, "same direction",
                        call == "shared signal" & z_trait_at_ipf_lead < 0, "opposite direction", default = NA_character_)]
fwrite(CO, file.path(DIRS$tables, "58_locus_coloc.csv"))
fwrite(rbindlist(REG), file.path(DIRS$interim, "l5_coloc58_regions.csv.gz"))
say(sprintf("  %d (locus x trait) done; not tested because fewer than %d SNPs were shared: %d", nrow(CO), MIN_SNPS, sum(CO$call == "too few SNPs")))
say(""); say("Counts of calls by trait:")
print(dcast(CO[, .N, by = .(trait, call)], trait ~ call, value.var = "N", fill = 0L))
say(""); say("Shared signals (PP.H4 >= ", PP_CALL, "):")
sh <- CO[call == "shared signal"]
if (nrow(sh)) print(sh[order(trait, chr, start), .(trait, locus_id, locus_label, n_instruments, PP.H4 = round(PP.H4, 3), z = round(z_trait_at_ipf_lead, 2),
                                                   direction, top_h4_snp)]) else say("  none")

# ---------- (3) Colocalisation allowing several causal variants ----------
say(""); say("=== (3) Multi-signal colocalisation (SuSiE + coloc.susie) ===")
bfile <- file.path(LDREF_DIR, "EUR")
for (ext in c(".bed", ".bim", ".fam")) if (!file.exists(paste0(bfile, ext))) stop("Missing reference panel ", bfile, ext, " (05_download_ldref.R)")
ld_dir <- file.path(DIRS$interim, "coloc58_ld")
if (!dir.exists(ld_dir)) dir.create(ld_dir, recursive = TRUE)
if (!dir.exists(ld_dir)) stop("Failed to create directory: ", ld_dir)
qp <- function(x) shQuote(normalizePath(x, winslash = "/", mustWork = FALSE))
ref58 <- load_ref("EUR")
REGS <- rbindlist(REG)
REGS[, `:=`(a_lo = pmin(ea, oa), a_hi = pmax(ea, oa))]
REGS[ref58, rsid := i.rsid, on = .(chr, pos, a_lo, a_hi)]
rm(ref58); invisible(gc())
REGS[, `:=`(b_ipf = fifelse(ea == a_lo, beta_ipf, -beta_ipf), b_trait = fifelse(ea == a_lo, beta_trait, -beta_trait))]   # converted to a_lo
todo <- CO[!is.na(PP.H4) & min_p_trait < SUSIE_P, .(locus_id, locus_label, trait)]
say(sprintf("  Locus x trait with minimum P < %g of the other trait in the region: %d, at %d loci", SUSIE_P, nrow(todo), uniqueN(todo$locus_id)))
susie_one <- function(d, R, trait) {              # d: rsid, b, se; returns the SuSiE result and s
  ds <- c(coloc_set(d$b, d$se, d$rsid, trait), list(LD = R[d$rsid, d$rsid]))
  s <- susieR::estimate_s_rss(d$b / d$se, ds$LD, n = ds$N)
  fit <- tryCatch({ invisible(capture.output(f <- suppressMessages(suppressWarnings(coloc::runsusie(ds))))); f }, error = function(e) e)
  list(fit = fit, s = s)
}
SU <- list()
for (L in unique(todo$locus_id)) {
  trs <- todo[locus_id == L, trait]
  x <- REGS[locus_id == L & trait %in% trs & !is.na(rsid)]
  if (uniqueN(x$rsid) < MIN_SNPS) {
    for (tr in trs) SU[[paste(L, tr)]] <- data.table(locus_id = L, trait = tr, n_snps = x[trait == tr, .N], n_snps_region = REGS[locus_id == L & trait == tr, .N],
                                                     note = "too few SNPs in the reference panel")
    next
  }
  stem <- file.path(ld_dir, L)
  for (f in list.files(ld_dir, pattern = paste0("^", L, "\\."), full.names = TRUE)) if (!file.remove(f)) stop("Cannot delete old file: ", f)
  writeLines(unique(x$rsid), paste0(stem, ".snps"))
  out <- suppressWarnings(system2(PLINK_EXE, c("--bfile", qp(bfile), "--extract", qp(paste0(stem, ".snps")), "--freq", "--r", "square", "bin", "--out", qp(stem)),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status")
  if (!is.null(st) && st != 0) stop("PLINK failed (", L, ", exit code ", st, "):\n", paste(tail(out, 30), collapse = "\n"))
  frq <- fread(paste0(stem, ".frq"), select = c("SNP", "A1", "A2", "MAF"), colClasses = list(character = c("SNP", "A1", "A2")))
  n <- nrow(frq)
  v <- readBin(paste0(stem, ".ld.bin"), "double", n = n * n + 1)
  if (length(v) != n * n) stop("LD matrix has the wrong size (", L, "): ", length(v), " ≠ ", n, "²")
  R <- matrix(v, n, n, dimnames = list(frq$SNP, frq$SNP)); rm(v)
  al <- unique(x[, .(rsid, a_lo, a_hi)])[match(frq$SNP, rsid)]
  if (anyNA(al$rsid) || any(pmin(frq$A1, frq$A2) != al$a_lo | pmax(frq$A1, frq$A2) != al$a_hi)) stop("Alleles of the reference panel differ from the locus table (", L, ")")
  sg <- ifelse(frq$A1 == al$a_lo, 1, -1); R <- R * outer(sg, sg)                       # sign of r converted to counts of a_lo
  f_lo <- ifelse(frq$A1 == al$a_lo, frq$MAF, 1 - frq$MAF)
  pal <- paste0(al$a_lo, al$a_hi) %in% c("AT", "CG") & f_lo > 0.42 & f_lo < 0.58
  ok <- frq$SNP[frq$MAF >= SUSIE_MAF & !pal & is.finite(diag(R))]
  for (tr in trs) {
    d <- x[trait == tr & rsid %in% ok][order(pos)]
    if (nrow(d) > SUSIE_MAX_SNPS) {
      dd <- pmin(abs(d$pos - d$pos[which.min(d$p_ipf)]), abs(d$pos - d$pos[which.min(d$p_trait)]))
      d <- d[sort(order(dd)[seq_len(SUSIE_MAX_SNPS)])]
    }
    base <- data.table(locus_id = L, trait = tr, n_snps = nrow(d), n_snps_region = REGS[locus_id == L & trait == tr, .N])
    if (nrow(d) < MIN_SNPS) { SU[[paste(L, tr)]] <- cbind(base, note = "too few SNPs in the reference panel"); next }
    s1 <- susie_one(d[, .(rsid, b = b_ipf, se = se_ipf)], R, EXPOSURE)
    s2 <- susie_one(d[, .(rsid, b = b_trait, se = se_trait)], R, tr)
    base[, `:=`(s_ipf = s1$s, s_trait = s2$s)]
    if (inherits(s1$fit, "error") || inherits(s2$fit, "error")) {
      SU[[paste(L, tr)]] <- cbind(base, note = paste("SuSiE error:", conditionMessage(if (inherits(s1$fit, "error")) s1$fit else s2$fit))); next }
    base[, `:=`(n_cs_ipf = length(s1$fit$sets$cs), n_cs_trait = length(s2$fit$sets$cs),
                converged = isTRUE(s1$fit$converged) && isTRUE(s2$fit$converged))]
    if (base$n_cs_ipf == 0L || base$n_cs_trait == 0L) { SU[[paste(L, tr)]] <- cbind(base, note = "no credible set in at least one trait"); next }
    invisible(capture.output(cs <- suppressMessages(coloc::coloc.susie(s1$fit, s2$fit, p1 = PRIORS[["p1"]], p2 = PRIORS[["p2"]], p12 = PRIORS[["p12"]]))))
    sm <- as.data.table(cs$summary)
    if (!nrow(sm)) { SU[[paste(L, tr)]] <- cbind(base, note = "coloc.susie returned no pair"); next }
    h1 <- d[match(sm$hit1, rsid)]; h2 <- d[match(sm$hit2, rsid)]
    SU[[paste(L, tr)]] <- cbind(base, sm[, .(cs_ipf = idx1, cs_trait = idx2, hit_ipf = hit1, hit_trait = hit2, PP.H3 = PP.H3.abf, PP.H4 = PP.H4.abf)],
                                hit_ipf_pos = h1$pos, hit_trait_pos = h2$pos, hit_ipf_p = h1$p_ipf, hit_trait_p = h2$p_trait,
                                z_trait_at_hit_ipf = sign(h1$b_ipf) * h1$b_trait / h1$se_trait,      # oriented to the allele raising IPF risk
                                r_between_hits = R[cbind(sm$hit1, sm$hit2)], note = "ok")
  }
  rm(R); invisible(gc())
}
SU <- rbindlist(SU, fill = TRUE)
if (nrow(SU)) {
  for (cn in setdiff(c("PP.H3", "PP.H4", "z_trait_at_hit_ipf", "s_ipf", "s_trait", "n_cs_ipf", "n_cs_trait"), names(SU))) SU[, (cn) := NA_real_]
  SU <- LOCI58[, .(locus_id, locus_label, chr, start, end, n_instruments, ltl_instrument)][SU, on = "locus_id"]
  SU[, call := fcase(is.na(PP.H4), "not evaluated", PP.H4 >= PP_CALL, "shared signal", PP.H3 >= PP_CALL, "distinct signals", default = "inconclusive")]
  SU[, direction := fcase(call == "shared signal" & z_trait_at_hit_ipf > 0, "same direction",
                          call == "shared signal" & z_trait_at_hit_ipf < 0, "opposite direction", default = NA_character_)]
  fwrite(SU, file.path(DIRS$tables, "58_locus_susie.csv"))
  say(""); say("Each locus x trait: SNPs entering SuSiE, s (inconsistency with the reference LD), number of credible sets, largest PP.H4")
  print(SU[, .(n_snps = n_snps[1], s_ipf = round(s_ipf[1], 3), s_trait = round(s_trait[1], 3), cs_ipf = n_cs_ipf[1], cs_trait = n_cs_trait[1],
               max_PP.H4 = if (all(is.na(PP.H4))) NA_real_ else round(max(PP.H4, na.rm = TRUE), 3), note = note[1]), by = .(locus_label, trait)])
  say(""); say("Shared signals (PP.H4 >= ", PP_CALL, " for some pair of credible sets):")
  sh <- SU[call == "shared signal"]
  if (nrow(sh)) print(sh[order(trait, chr, start), .(trait, locus_label, hit_ipf, hit_trait, PP.H4 = round(PP.H4, 3), z = round(z_trait_at_hit_ipf, 2),
                                                     direction, s_trait = round(s_trait, 3))]) else say("  none")
} else say("  No locus x trait meets the conditions")

# ---------- Figures ----------
say(""); say("=== Figures ===")
LAB <- setNames(mr_label(c(LC5, "LTL")), c(LC5, "LTL"))
KIND_COL <- c("Negative cluster" = PAL[1], "Positive cluster" = PAL[2], "Null" = "grey55", "Junk" = "grey20")
pa <- copy(ASG)
pa[bx < 0, `:=`(bx = -bx, by = -by)]                       # oriented to the allele raising IPF risk
pa[, `:=`(out = factor(LAB[outcome], LAB[LC5]), kind = factor(kind, names(KIND_COL)),
          conf = factor(fifelse(probability >= PROB_MIN, "Probability \u2265 0.8", "Probability < 0.8"), c("Probability \u2265 0.8", "Probability < 0.8")))]
ln <- CLU[!cluster_class %in% c("Null", "Junk")]
ln[, `:=`(out = factor(LAB[outcome], LAB[LC5]), kind = factor(kind, names(KIND_COL)))]
pA <- ggplot(pa, aes(bx, by)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
  geom_abline(data = ln, aes(slope = cluster_mean, intercept = 0, colour = kind, linetype = robust), linewidth = 0.45, show.legend = FALSE) +
  geom_errorbar(aes(ymin = by - 1.96 * sey, ymax = by + 1.96 * sey), width = 0, linewidth = 0.25, colour = "grey75") +
  geom_point(aes(colour = kind, shape = conf), size = 1.6) +
  ggrepel::geom_text_repel(data = pa[probability >= PROB_MIN & (kind == "Negative cluster" | (kind == "Positive cluster" & abs(by / sey) >= 2))],
                           aes(label = locus_label, colour = kind),
                           size = 2.1, max.overlaps = 30, segment.size = 0.2, show.legend = FALSE) +
  scale_colour_manual(values = KIND_COL, name = "MR-Clust component", drop = FALSE) +
  scale_shape_manual(values = c(16, 1), name = NULL, drop = FALSE) +
  scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "dashed")) +
  facet_wrap(~ out, nrow = 1, scales = "free_y") +
  labs(x = "SNP effect on IPF (log OR, risk-increasing allele)", y = "SNP effect on outcome (log OR)",
       title = "A  IPF risk variants cluster by their effect on lung cancer (MR-Clust)") +
  theme_paper(base_size = 8) + theme(legend.position = "bottom")
pb <- CO[call != "too few SNPs"]
ord <- pb[trait == "LUAD_EUR"][order(z_trait_at_ipf_lead)]$locus_id
ord <- c(ord, setdiff(unique(pb$locus_id), ord))
ylab <- LOCI58[match(ord, locus_id), sprintf("%s%s", locus_label, fifelse(n_instruments > 1, " *", ""))]
pb[, `:=`(y = factor(locus_id, ord, ylab), x = factor(LAB[trait], LAB[c(LC5, "LTL")]),
          mark = fcase(call == "shared signal", "\u25CF", call == "distinct signals", "\u25CB", default = ""))]
pB <- ggplot(pb, aes(x, y, fill = pmax(-6, pmin(6, z_trait_at_ipf_lead)))) + geom_tile(colour = "white") +
  geom_text(aes(label = mark), size = 2.6) +
  scale_fill_gradient2(low = PAL[1], mid = "white", high = PAL[2], limits = c(-6, 6), name = "z of the IPF risk allele") +
  labs(x = NULL, y = NULL, title = "B  Effect of the lead IPF allele on each trait, and colocalization with IPF") +
  theme_paper(base_size = 8) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right")
fig <- pA / pB + plot_layout(heights = c(1, 1.3)) + plot_annotation(caption = paste0(
  "A: instruments for IPF (Allen 2022) from the bidirectional MR (P < 5e-8, clumped, Steiger-filtered). Lines: cluster means; solid, clusters with at least ",
  MIN_OBS, " variants at probability \u2265 ", PROB_MIN, ". Labelled: negative-cluster variants and positive-cluster variants with |z| \u2265 2 on the outcome.\n",
  "B: instruments merged into loci (within ", MERGE_KB, " kb); window \u00b1 ", FLANK_KB, " kb. z: effect of the IPF risk-increasing allele of the lead IPF SNP on each trait (clipped at \u00b1 6).\n",
  "\u25CF PP.H4 \u2265 ", PP_CALL, " (shared causal variant); \u25CB PP.H3 \u2265 ", PP_CALL, " (distinct variants). * locus with more than one independent IPF instrument (coloc assumes one)."),
  theme = theme(plot.caption = element_text(size = 6.5, colour = "grey45", hjust = 0)))
save_fig(fig, "fig6c_mr_heterogeneity", width = 12.5, height = 10)

dbDisconnect(con, shutdown = TRUE)
log_stop()
