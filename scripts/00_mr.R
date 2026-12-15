# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Shared Mendelian randomisation component (used by 52 and 53)
#
# Usage (after 00_config.R and 00_logging.R; a DuckDB connection con must exist, with l5_gwas.duckdb attached read-only as g):
#   source(file.path(PROJ_ROOT, "scripts", "00_mr.R"))
#
# Contents:
#   mr_gwas_meta     label, population and case/control numbers of each GWAS (single source for 52/53)
#   load_ref(pop)    variant table of the 1000G reference panel bim lifted over to GRCh38 (rsID, chr, pos, alleles), cached as RDS
#   tag_locus()      pre-specified locus labels: MUC5B, telomere maintenance genes, MHC, 15q25 nicotinic receptor gene cluster
#   gwas_hits()      autosomal SNPs of a GWAS with P below a threshold
#   gwas_at()        records of a GWAS at given sites (matched on chromosome, position and allele set)
#   align_to()       align the effects of a set of records to a given effect allele
#   clump_plink()    PLINK 1.9 --clump (r² < 0.001, window 10,000 kb, as the ieugwasr/TwoSampleMR defaults)
#   build_iv()       instruments for univariable MR: exposure-significant SNPs -> aligned to outcome -> palindromes removed -> frequency consistency -> in reference panel -> clumped
#   steiger_flag()   per-SNP Steiger direction test (whether the variance explained in the exposure exceeds that in the outcome)
#   tag_ltl()        labels telomere loci by association with leukocyte telomere length (the SNP or a proxy with r² >= 0.8 has P < 5e-8 in the LTL GWAS)
#   ivw_row(), run_mr()  IVW (with closed-form self-check) / Wald ratio, MR-Egger, weighted median, weighted mode, MR-PRESSO
#   build_mv(), run_mv()  instruments and estimates of two-exposure MVMR (IVW, conditional F, MV-Egger)
#   cond_F_sw()      conditional F statistic (Sanderson, Spiller & Bowden 2021 Stat Med; identical line by line to strength_mvmr of the MVMR package, covariance between exposures set to 0)
#
# Estimation conventions:
#   IVW with >= 2 instruments always uses multiplicative random effects (SE = fixed-effect SE x max(1, residual standard deviation)); with 1 instrument the Wald ratio,
#   with the second-order SE sqrt(sey²/bx² + by²·sex²/bx⁴).
#   Allele frequency consistency: SNPs whose effect allele frequencies are recorded for both exposure and outcome and differ by > 0.2 are removed (mostly strand or allele labelling problems).
#
# Alleles and strand: all GWAS in the database and the 1000G reference panel are on the forward strand (GWAS Catalog harmonised files,
# HRC/1000G imputation of Allen 2022 and GSCAN), so alleles are aligned directly as identical or swapped;
# A/T and C/G palindromic SNPs are removed if the exposure effect allele frequency is 0.42-0.58 (or missing), as the TwoSampleMR default.
# ==============================================================

if (!exists("con") || !DBI::dbIsValid(con)) stop("00_mr.R needs an open DuckDB connection con (with l5_gwas.duckdb attached read-only as g)")
if (!file.exists(PLINK_EXE)) stop("PLINK missing: ", PLINK_EXE, ". Run 05_download_ldref.R first")

CLUMP_R2  <- 0.001
PRESSO_NB <- 10000L
CLUMP_KB  <- 10000
PALIN_EAF <- c(0.42, 0.58)
EAF_DIFF_MAX <- 0.2
LTL_P     <- 5e-8
PROXY_R2  <- 0.8

# Case/control numbers from the GWAS Catalog entries and original papers (matching GWAS_SETS in 00_config.R)
mr_gwas_meta <- data.table::data.table(
  name     = c("IPF_EUR", "IPF_GBMI_EUR", "LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR",
               "IPF_EAS", "LC_EAS", "SmkInit", "CigDay", "LTL"),
  label    = c("IPF (Allen 2022)", "IPF (GBMI EUR)", "Lung cancer", "LUAD", "LUSC", "SCLC",
               "Lung cancer, never smokers", "IPF (GBMI EAS)", "Lung cancer (BBJ)",
               "Smoking initiation", "Cigarettes per day", "Leukocyte telomere length"),
  ancestry = c(rep("EUR", 7), "EAS", "EAS", "EUR", "EUR", "EUR"),
  binary   = c(rep(TRUE, 9), FALSE, FALSE, FALSE),
  n_case   = c(4125, 6257, 29266, 11273, 7426, 2664, 2355, 1210, 4444, NA, NA, NA),
  n_ctrl   = c(20464, 947616, 56450, 55483, 55627, 21444, 7504, 254409, 174282, NA, NA, NA)
)
mr_label <- function(x) mr_gwas_meta$label[match(x, mr_gwas_meta$name)]

# ---------- Pre-specified loci (GRCh38, Ensembl gene coordinates, checked 2026-10-28) ----------
# Telomere maintenance genes: known genes from telomere length GWAS and telomere biology disorders (including familial pulmonary fibrosis).
# Gene intervals are extended by 500 kb on each side; MHC is the GRC-defined interval (not extended).
LOCI <- data.table::data.table(
  locus = c("MUC5B", "TERT", "TERC", "STN1", "RTEL1", "POT1", "PARN", "NAF1", "TINF2", "ACD", "NHP2",
            "WRAP53", "ZCCHC8", "MHC", "CHRNA5-A3-B4"),
  class = c("MUC5B", rep("telomere", 12), "MHC", "15q25"),
  chr   = c(11L, 5L, 3L, 10L, 20L, 7L, 16L, 4L, 14L, 16L, 5L, 17L, 12L, 6L, 15L),
  start = c(1223066, 1253147, 169764610, 103856791, 63657810, 124822386, 14435699, 163103930, 24234009,
            67657512, 178139872, 7686071, 122471600, 28510120, 78565484),
  end   = c(1262172, 1295086, 169765060, 103918762, 63696253, 124929983, 14632728, 163166936, 24242666,
            67660810, 178153968, 7703505, 122501002, 33480577, 78621331),
  flank = c(rep(5e5, 13), 0, 5e5)
)
tag_locus <- function(chr, pos) {
  locus <- rep(NA_character_, length(chr)); cls <- rep("other", length(chr))
  for (i in seq_len(nrow(LOCI))) {
    L <- LOCI[i]
    hit <- chr == L$chr & pos >= L$start - L$flank & pos <= L$end + L$flank
    locus[hit] <- L$locus; cls[hit] <- L$class
  }
  data.table::data.table(locus = locus, locus_class = cls)
}

# ---------- Reference panel (GRCh38 coordinates) ----------
load_ref <- function(pop) {
  rds <- file.path(DIRS$interim, sprintf("ldref_%s_b38.rds", pop))
  if (file.exists(rds)) return(readRDS(rds))
  bim_f <- file.path(LDREF_DIR, paste0(pop, ".bim"))
  if (!file.exists(bim_f)) stop("Reference panel missing: ", bim_f, ". Run 05_download_ldref.R first")
  chain_txt <- file.path(DIRS$tools, "liftover", "hg19ToHg38.over.chain")
  if (!file.exists(chain_txt)) stop("Chain file missing: ", chain_txt, " (generated by 50_gwas_prep.R)")
  say("  Building the GRCh38 variant table of the ", pop, " reference panel (first run, about 2-5 minutes)")
  bim <- data.table::fread(bim_f, header = FALSE, col.names = c("chr", "rsid", "cm", "pos37", "a1", "a2"),
                           colClasses = c("character", "character", "numeric", "integer", "character", "character"))
  n0 <- nrow(bim)
  bim <- bim[chr %in% as.character(1:22)]
  gr <- GenomicRanges::GRanges(paste0("chr", bim$chr), IRanges::IRanges(bim$pos37, width = 1L), idx = seq_len(nrow(bim)))
  lo <- rtracklayer::liftOver(gr, rtracklayer::import.chain(chain_txt))
  one <- which(lengths(lo) == 1L)
  ul <- unlist(lo[one])
  ref <- bim[ul$idx]
  ref[, `:=`(chr38 = sub("^chr", "", as.character(GenomicRanges::seqnames(ul))), pos = GenomicRanges::start(ul))]
  ref <- ref[chr38 == chr]                                     # mappings to another chromosome are dropped
  ref[, chr := as.integer(chr)]
  ref[, `:=`(a_lo = pmin(a1, a2), a_hi = pmax(a1, a2))]
  dup_id <- ref[duplicated(rsid) | duplicated(rsid, fromLast = TRUE), .N]
  dup_pos <- ref[duplicated(ref, by = c("chr", "pos", "a_lo", "a_hi")), .N]
  ref <- unique(ref, by = "rsid")
  ref <- unique(ref, by = c("chr", "pos", "a_lo", "a_hi"))
  ref <- ref[, .(rsid, chr, pos, a_lo, a_hi)]
  say(sprintf("    %s: bim %s SNPs, %s autosomal and mapped one-to-one to the same chromosome in GRCh38 (%d rows with duplicated rsID and %d with duplicated position, one kept each)",
              pop, format(n0, big.mark = ","), format(nrow(ref), big.mark = ","), dup_id, dup_pos))
  saveRDS(ref, rds)
  ref
}

# ---------- Queries to the database ----------
gwas_hits <- function(name, p_thr) {
  x <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf(
    "SELECT chr, pos, ea, oa, beta, se, p, eaf, n FROM g.gwas_%s
     WHERE p < %g AND chr BETWEEN 1 AND 22 AND length(ea) = 1 AND length(oa) = 1", name, p_thr)))
  x[, `:=`(chr = as.integer(chr), pos = as.integer(pos))]
  x
}
# Records by chromosome, position and allele set; sites must have chr, pos, a_lo, a_hi
gwas_at <- function(name, sites) {
  s <- unique(as.data.frame(sites[, .(chr, pos, a_lo, a_hi)]))
  duckdb::duckdb_register(con, "mr_sites", s, overwrite = TRUE)
  on.exit(duckdb::duckdb_unregister(con, "mr_sites"), add = TRUE)
  x <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf(
    "SELECT o.chr, o.pos, o.ea, o.oa, o.beta, o.se, o.p, o.eaf, o.n
     FROM mr_sites s JOIN g.gwas_%s o
       ON o.chr = s.chr AND o.pos = s.pos AND least(o.ea, o.oa) = s.a_lo AND greatest(o.ea, o.oa) = s.a_hi", name)))
  x[, `:=`(chr = as.integer(chr), pos = as.integer(pos))]
  x
}
# Align the effects of x (with ea, oa, beta, eaf) to target_ea; returns beta and eaf in the same order
align_to <- function(ea, oa, beta, eaf, target_ea, target_oa) {
  same <- ea == target_ea & oa == target_oa
  flip <- ea == target_oa & oa == target_ea
  if (any(!(same | flip), na.rm = TRUE)) stop("Alleles cannot be aligned (records with different allele combinations at the same site were not filtered out)")
  list(beta = ifelse(same, beta, -beta), eaf = ifelse(same, eaf, 1 - eaf))
}
is_palin <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")
palin_ambiguous <- function(a, b, eaf) is_palin(a, b) & (is.na(eaf) | (eaf >= PALIN_EAF[1] & eaf <= PALIN_EAF[2]))

# ---------- Clumping ----------
# d must have rsid and p; returns the retained rsids. If no SNP passes the threshold PLINK writes no .clumped and an empty vector is returned; any other failure is an error
clump_plink <- function(d, pop, p1) {
  if (!nrow(d)) return(character(0))
  tmp_dir <- file.path(DIRS$interim, "plink_tmp")
  if (!dir.exists(tmp_dir)) dir.create(tmp_dir, recursive = TRUE)
  if (!dir.exists(tmp_dir)) stop("Failed to create directory: ", tmp_dir)
  stem <- tempfile("clump_", tmpdir = tmp_dir)
  in_f <- paste0(stem, ".txt")
  data.table::fwrite(data.table::data.table(SNP = d$rsid, P = pmax(d$p, 1e-300)), in_f, sep = "\t")
  args <- c("--bfile", shQuote(file.path(LDREF_DIR, pop)), "--clump", shQuote(in_f),
            "--clump-p1", format(p1), "--clump-p2", "1", "--clump-r2", format(CLUMP_R2),
            "--clump-kb", format(CLUMP_KB), "--clump-snp-field", "SNP", "--clump-field", "P",
            "--out", shQuote(stem))
  out <- suppressWarnings(system2(PLINK_EXE, args, stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status")
  cl_f <- paste0(stem, ".clumped")
  log_txt <- if (file.exists(paste0(stem, ".log"))) readLines(paste0(stem, ".log")) else out
  on.exit(unlink(list.files(tmp_dir, pattern = paste0("^", basename(stem)), full.names = TRUE)), add = TRUE)
  if (!is.null(st) && st != 0) stop("PLINK --clump failed (exit code ", st, "):\n", paste(log_txt, collapse = "\n"))
  if (!file.exists(cl_f)) {
    if (any(grepl("No significant --clump results", log_txt))) return(character(0))
    stop("PLINK did not write .clumped:\n", paste(log_txt, collapse = "\n"))
  }
  cl <- data.table::fread(cl_f)
  cl$SNP
}

# ---------- Univariable MR: instruments (alignment -> reference panel -> clumping) and estimation ----------
# a: one row of settings (id, label, exposure, outcome, pop, p_thr); refs: list(EUR = load_ref("EUR"), ...)
build_iv <- function(a, refs) {
  x <- gwas_hits(a$exposure, a$p_thr)
  x[, `:=`(a_lo = pmin(ea, oa), a_hi = pmax(ea, oa))]
  n0 <- nrow(x)
  y <- gwas_at(a$outcome, x)
  h <- merge(x, y, by = c("chr", "pos"), suffixes = c("_x", "_y"))
  h <- h[(ea_y == ea_x & oa_y == oa_x) | (ea_y == oa_x & oa_y == ea_x)]
  n_in_out <- uniqueN(h, by = c("chr", "pos", "a_lo", "a_hi"))
  al <- align_to(h$ea_y, h$oa_y, h$beta_y, h$eaf_y, h$ea_x, h$oa_x)
  h[, `:=`(by = al$beta, eafy = al$eaf)]
  pal <- palin_ambiguous(h$ea_x, h$oa_x, h$eaf_x)
  h <- h[!pal]
  eafbad <- !is.na(h$eaf_x) & !is.na(h$eafy) & abs(h$eaf_x - h$eafy) > EAF_DIFF_MAX
  h <- h[!eafbad]
  h <- merge(h, refs[[a$pop]], by = c("chr", "pos", "a_lo", "a_hi"))
  n_ref <- nrow(h)
  keep <- clump_plink(h[, .(rsid, p = p_x)], a$pop, a$p_thr)
  h <- h[rsid %in% keep]
  setorder(h, chr, pos)
  iv <- h[, .(id = a$id, rsid, chr, pos, ea = ea_x, oa = oa_x, eafx = eaf_x, bx = beta_x, sex = se_x, px = p_x,
              eafy, by, sey = se_y, py = p_y)]
  iv[, Fstat := (bx / sex)^2]
  iv <- cbind(iv, tag_locus(iv$chr, iv$pos))
  say(sprintf("  %s %s: SNPs with P < %g: %s -> %s in the outcome -> %d palindromic removed -> %d with discordant frequency removed -> %s in the reference panel -> %d instruments after clumping (median F %.0f, minimum %.0f)",
              a$id, a$label, a$p_thr, format(n0, big.mark = ","), format(n_in_out, big.mark = ","), sum(pal), sum(eafbad),
              format(n_ref, big.mark = ","), nrow(iv), if (nrow(iv)) median(iv$Fstat) else NA, if (nrow(iv)) min(iv$Fstat) else NA))
  iv
}

# ---------- Estimation ----------
mr_in <- function(d, a) mr_input(bx = d$bx, bxse = d$sex, by = d$by, byse = d$sey, snps = d$rsid,
                                 exposure = a$exposure, outcome = a$outcome)
ivw_row <- function(d, a) {
  if (nrow(d) == 1L) {
    b <- d$by / d$bx
    s <- sqrt(d$sey^2 / d$bx^2 + d$by^2 * d$sex^2 / d$bx^4)          # second-order approximation
    return(data.table(method = "Wald ratio", n_iv = 1L, beta = b, se = s, p = 2 * pnorm(-abs(b / s))))
  }
  r <- mr_ivw(mr_in(d, a), model = "random")
  # Self-check: the IVW point estimate must equal the closed form Σ(bx·by/sey²)/Σ(bx²/sey²); a mismatch means wrong input columns
  chk <- sum(d$bx * d$by / d$sey^2) / sum(d$bx^2 / d$sey^2)
  if (abs(r@Estimate - chk) > 1e-8 * max(1, abs(chk))) stop("IVW point estimate differs from the closed form: ", r@Estimate, " vs ", chk)
  data.table(method = paste0("IVW (", r@Model, ")"), n_iv = r@SNPs, beta = r@Estimate, se = r@StdError, p = r@Pvalue)
}
# presso = FALSE is used for positive controls with many instruments (MR-PRESSO's simulations x leave-one-out fits per instrument take hours with hundreds of SNPs)
run_mr <- function(d, a, presso = TRUE) {
  n <- nrow(d)
  if (n == 0L) return(list(res = NULL, sens = NULL))
  res <- list(ivw_row(d, a))
  sens <- data.table(id = a$id, n_iv = n, F_median = median(d$Fstat), F_min = min(d$Fstat),
                     Q = NA_real_, Q_p = NA_real_, egger_intercept = NA_real_, egger_intercept_se = NA_real_,
                     egger_intercept_p = NA_real_, I2_GX = NA_real_, presso_global_p = NA_character_,
                     presso_n_outliers = NA_integer_, presso_distortion_p = NA_character_)
  if (n >= 2L) {
    r <- mr_ivw(mr_in(d, a), model = "random")
    sens[, `:=`(Q = r@Heter.Stat[1], Q_p = r@Heter.Stat[2])]
  }
  if (n >= 3L) {
    eg <- mr_egger(mr_in(d, a))
    wm <- mr_median(mr_in(d, a), weighting = "weighted", seed = SEED)
    wo <- mr_mbe(mr_in(d, a), weighting = "weighted", seed = SEED)
    res <- c(res, list(
      data.table(method = "MR-Egger", n_iv = n, beta = eg@Estimate, se = eg@StdError.Est, p = eg@Pvalue.Est),
      data.table(method = "Weighted median", n_iv = n, beta = wm@Estimate, se = wm@StdError, p = wm@Pvalue),
      data.table(method = "Weighted mode", n_iv = n, beta = wo@Estimate, se = wo@StdError, p = wo@Pvalue)))
    sens[, `:=`(egger_intercept = eg@Intercept, egger_intercept_se = eg@StdError.Int,
                egger_intercept_p = eg@Pvalue.Int, I2_GX = eg@I.sq)]
  }
  if (presso && n >= 4L) {
    pr <- mr_presso(BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "sey", SdExposure = "sex",
                    data = as.data.frame(d[, .(bx, by, sex, sey)]), OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                    SignifThreshold = 0.05, NbDistribution = max(PRESSO_NB, 20L * n), seed = SEED)
    mm <- pr$`Main MR results`
    oc <- mm[mm$`MR Analysis` == "Outlier-corrected", ]
    dt <- pr$`MR-PRESSO results`$`Distortion Test`
    n_out <- if (is.null(dt) || is.character(dt$`Outliers Indices`)) 0L else length(dt$`Outliers Indices`)
    sens[, `:=`(presso_global_p = as.character(pr$`MR-PRESSO results`$`Global Test`$Pvalue),
                presso_n_outliers = n_out,
                presso_distortion_p = if (is.null(dt)) NA_character_ else as.character(dt$Pvalue))]
    if (n_out > 0L && is.finite(oc$`Causal Estimate`))
      res <- c(res, list(data.table(method = "MR-PRESSO (outlier-corrected)", n_iv = n - n_out,
                                    beta = oc$`Causal Estimate`, se = oc$Sd, p = oc$`P-value`)))
  }
  res <- rbindlist(res)
  res[, id := a$id]
  list(res = res, sens = sens)
}

# ---------- Two-exposure MVMR (shared by 53 and 54) ----------
# a: one row of settings (id, label, exp1, exp2, outcome); instruments = SNPs with P < p_thr for either exposure that are present in both exposures and the outcome,
# effects aligned to the effect allele of the first exposure; palindromic SNPs removed if the frequency is 0.42-0.58 in any data set (or missing for the first exposure);
# clumped with PLINK on the smaller P of the two exposures (1000G EUR)
build_mv <- function(a, refs, p_thr) {
  ex <- c(a$exp1, a$exp2)
  hits <- rbindlist(lapply(ex, function(e) gwas_hits(e, p_thr)[, .(chr, pos, ea, oa)]))
  sites <- unique(hits[, .(chr, pos, a_lo = pmin(ea, oa), a_hi = pmax(ea, oa))])
  n_sites <- nrow(sites)
  tabs <- lapply(c(ex, a$outcome), function(nm) {
    x <- gwas_at(nm, sites); x[, `:=`(a_lo = pmin(ea, oa), a_hi = pmax(ea, oa))]; x })
  w <- tabs[[1]][, .(chr, pos, a_lo, a_hi, ea, oa, bx1 = beta, sx1 = se, px1 = p, eaf1 = eaf, n1 = n)]
  for (j in 2:3) {
    t <- tabs[[j]]
    w <- merge(w, t, by = c("chr", "pos", "a_lo", "a_hi"), suffixes = c("", "_t"))
    al <- align_to(w$ea_t, w$oa_t, w$beta, w$eaf, w$ea, w$oa)
    nm <- if (j == 2) c("bx2", "sx2", "px2", "eaf2", "n2") else c("by", "sy", "py", "eafy", "ny")
    w[, (nm) := list(al$beta, se, p, al$eaf, n)]
    w[, c("ea_t", "oa_t", "beta", "se", "p", "eaf", "n") := NULL]
  }
  n_all <- nrow(w)
  pal <- is_palin(w$ea, w$oa) & (is.na(w$eaf1) |
    rowSums(cbind(w$eaf1, w$eaf2, w$eafy) >= PALIN_EAF[1] & cbind(w$eaf1, w$eaf2, w$eafy) <= PALIN_EAF[2], na.rm = TRUE) > 0)
  w <- w[!pal]
  ef <- cbind(w$eaf1, w$eaf2, w$eafy)
  eafbad <- apply(ef, 1, function(v) { v <- v[!is.na(v)]; length(v) >= 2 && diff(range(v)) > EAF_DIFF_MAX })
  w <- w[!eafbad]
  w <- merge(w, refs$EUR, by = c("chr", "pos", "a_lo", "a_hi"))
  n_ref <- nrow(w)
  w[, p_min := pmin(px1, px2)]
  keep <- clump_plink(w[, .(rsid, p = p_min)], "EUR", p_thr)
  w <- w[rsid %in% keep]
  setorder(w, chr, pos)
  w[, `:=`(id = a$id, sig1 = px1 < p_thr, sig2 = px2 < p_thr)]
  w <- cbind(w, tag_locus(w$chr, w$pos))
  say(sprintf("  %s %s: sites with P < %g for either exposure: %s -> %s in all three data sets -> %d palindromic and %d with discordant frequency removed -> %s in the reference panel -> %d after clumping (exposure 1 only significant %d, exposure 2 only %d, both %d)",
              a$id, a$label, p_thr, format(n_sites, big.mark = ","), format(n_all, big.mark = ","), sum(pal), sum(eafbad),
              format(n_ref, big.mark = ","), nrow(w), sum(w$sig1 & !w$sig2), sum(!w$sig1 & w$sig2), sum(w$sig1 & w$sig2)))
  w
}

nx_of <- function(nm, n_vec) {
  m <- mr_gwas_meta[match(nm, mr_gwas_meta$name)]
  if (is.na(m$binary)) stop("Not in mr_gwas_meta: ", nm)
  if (m$binary) m$n_case + m$n_ctrl else median(n_vec, na.rm = TRUE)
}

# Two-exposure MVMR: IVW (with conditional F statistics) and MV-Egger; no estimate and NULL returned with fewer than 3 instruments
run_mv <- function(w, a) {
  if (nrow(w) < 3L) { say("  Fewer than 3 instruments, skipped"); return(NULL) }
  inp <- mr_mvinput(bx = cbind(w$bx1, w$bx2), bxse = cbind(w$sx1, w$sx2), by = w$by, byse = w$sy,
                    exposure = c(a$exp1, a$exp2), outcome = a$outcome, snps = w$rsid)
  nx <- c(nx_of(a$exp1, w$n1), nx_of(a$exp2, w$n2))
  r <- mr_mvivw(inp, nx = nx)
  e <- mr_mvegger(inp)
  # Univariable IVW on the same SNP set, using the SNPs significant for each exposure: for comparison with MVMR on the same instruments
  uv <- lapply(1:2, function(j) {
    bx <- if (j == 1) w$bx1 else w$bx2; sx <- if (j == 1) w$sx1 else w$sx2
    sg <- if (j == 1) w$sig1 else w$sig2
    if (sum(sg) < 2L) return(c(NA_real_, NA_real_, NA_real_, sum(sg)))
    rr <- mr_ivw(mr_input(bx = bx[sg], bxse = sx[sg], by = w$by[sg], byse = w$sy[sg]), model = "random")
    c(rr@Estimate, rr@StdError, rr@Pvalue, sum(sg))
  })
  data.table::data.table(
    id = a$id, exposure = c(a$exp1, a$exp2), n_iv = r@SNPs, nx = nx,
    beta_ivw = r@Estimate, se_ivw = r@StdError, p_ivw = r@Pvalue, model = r@Model,
    cond_F = cond_F_sw(cbind(w$bx1, w$bx2), cbind(w$sx1, w$sx2)),
    Q = r@Heter.Stat[1], Q_p = r@Heter.Stat[2],
    beta_egger = e@Estimate, se_egger = e@StdError.Est, p_egger = e@Pvalue.Est,
    egger_intercept = e@Intercept, egger_intercept_p = e@Pvalue.Int,
    uv_same_set_beta = sapply(uv, `[`, 1), uv_same_set_se = sapply(uv, `[`, 2), uv_same_set_p = sapply(uv, `[`, 3),
    uv_same_set_n = sapply(uv, `[`, 4))
}

# ---------- Conditional F (Sanderson, Spiller & Bowden 2021) ----------
# Identical line by line to strength_mvmr of the MVMR package (gencov = 0): for exposure j, δ are the coefficients of an unweighted least-squares regression without intercept of bx_j on the bx of the other exposures;
# σ²_jl = sx_jl² + Σ_k δ_k² sx_kl²; Q_j = Σ_l (bx_jl − Σ_k δ_k bx_kl)² / σ²_jl; conditional F_j = Q_j / (L − K + 1)
# (Sanderson, Spiller & Bowden 2021 Stat Med, equation 7). Covariance between exposures set to 0.
cond_F_sw <- function(bx, sx) {
  L <- nrow(bx); K <- ncol(bx)
  vapply(seq_len(K), function(j) {
    o <- setdiff(seq_len(K), j)
    dl <- stats::lm.fit(bx[, o, drop = FALSE], bx[, j])$coefficients
    s2 <- sx[, j]^2 + as.vector((sx[, o, drop = FALSE]^2) %*% (dl^2))
    sum((bx[, j] - as.vector(bx[, o, drop = FALSE] %*% dl))^2 / s2) / (L - K + 1)
  }, numeric(1))
}

# ---------- Steiger direction test ----------
# Variance of exposure and outcome explained by each SNP: for binary traits (log odds) on the latent logistic scale
#   r² = β²·2f(1−f) / (β²·2f(1−f) + π²/3); for continuous traits r² = β²·2f(1−f) / (β²·2f(1−f) + se²·N·2f(1−f)).
# f is the effect allele frequency of the exposure (of the outcome if missing); if both are missing no decision is possible, recorded as NA and kept.
# SNPs with the correct direction (r²_exposure > r²_outcome) are kept. Hemani, Tilling & Davey Smith 2017 PLoS Genet.
r2_snp <- function(beta, se, f, n, binary) {
  v <- 2 * f * (1 - f) * beta^2
  if (binary) v / (v + pi^2 / 3) else v / (v + se^2 * n * 2 * f * (1 - f))
}
steiger_flag <- function(d, a) {
  mx <- mr_gwas_meta[match(a$exposure, mr_gwas_meta$name)]; my <- mr_gwas_meta[match(a$outcome, mr_gwas_meta$name)]
  if (anyNA(c(mx$binary, my$binary))) stop("Missing in mr_gwas_meta: ", a$exposure, " or ", a$outcome)
  f <- ifelse(is.na(d$eafx), d$eafy, d$eafx)
  if (!mx$binary || !my$binary) stop("steiger_flag is currently used only between two binary traits (52)")
  rx <- r2_snp(d$bx, d$sex, f, NA, TRUE); ry <- r2_snp(d$by, d$sey, f, NA, TRUE)
  data.table::data.table(r2_exp = rx, r2_out = ry, steiger_ok = ifelse(is.na(rx) | is.na(ry), NA, rx > ry))
}

# ---------- Labelling telomere loci by association with LTL ----------
# d must have rsid, chr, pos, ea, oa; pop is the reference panel population. The P of the SNP itself in the LTL GWAS is looked up first; for SNPs not found, PLINK finds
# proxies with r² >= 0.8 within 500 kb in the 1000G panel of the same population and the smallest LTL P among them is used. Returns ltl_p and ltl_source (self / proxy / none).
tag_ltl <- function(d, pop, refs) {
  if (!nrow(d)) return(data.table::data.table(ltl_p = numeric(0), ltl_source = character(0)))
  s <- d[, .(chr, pos, a_lo = pmin(ea, oa), a_hi = pmax(ea, oa), rsid)]
  hit <- gwas_at("LTL", s)
  hit[, `:=`(a_lo = pmin(ea, oa), a_hi = pmax(ea, oa))]
  self <- hit[, .(ltl_p = min(p)), by = .(chr, pos, a_lo, a_hi)]
  s <- merge(s, self, by = c("chr", "pos", "a_lo", "a_hi"), all.x = TRUE, sort = FALSE)
  s[, ltl_source := fifelse(is.na(ltl_p), "none", "self")]
  miss <- s[is.na(ltl_p)]$rsid
  if (length(miss)) {
    tmp_dir <- file.path(DIRS$interim, "plink_tmp")
    if (!dir.exists(tmp_dir)) dir.create(tmp_dir, recursive = TRUE)
    if (!dir.exists(tmp_dir)) stop("Failed to create directory: ", tmp_dir)
    stem <- tempfile("proxy_", tmpdir = tmp_dir)
    writeLines(miss, paste0(stem, ".snps"))
    out <- suppressWarnings(system2(PLINK_EXE, c("--bfile", shQuote(file.path(LDREF_DIR, pop)), "--r2",
              "--ld-snp-list", shQuote(paste0(stem, ".snps")), "--ld-window-kb", "500", "--ld-window", "99999",
              "--ld-window-r2", format(PROXY_R2), "--out", shQuote(stem)), stdout = TRUE, stderr = TRUE))
    on.exit(unlink(list.files(tmp_dir, pattern = paste0("^", basename(stem)), full.names = TRUE)), add = TRUE)
    st <- attr(out, "status")
    if (!is.null(st) && st != 0) stop("PLINK --r2 failed (exit code ", st, "):\n", paste(out, collapse = "\n"))
    ld_f <- paste0(stem, ".ld")
    if (file.exists(ld_f)) {
      ld <- data.table::fread(ld_f)[SNP_A != SNP_B]
      px <- merge(ld[, .(rsid_a = SNP_A, rsid = SNP_B)], refs[[pop]], by = "rsid")
      if (nrow(px)) {
        ph <- gwas_at("LTL", px)
        ph[, `:=`(a_lo = pmin(ea, oa), a_hi = pmax(ea, oa))]
        px <- merge(px, ph[, .(chr, pos, a_lo, a_hi, p)], by = c("chr", "pos", "a_lo", "a_hi"))
        best <- px[, .(proxy_p = min(p)), by = rsid_a]
        s[best, `:=`(ltl_p = i.proxy_p, ltl_source = "proxy"), on = .(rsid = rsid_a)]
      }
    }
  }
  s <- s[match(d$rsid, s$rsid)]
  s[, .(ltl_p, ltl_source)]
}
