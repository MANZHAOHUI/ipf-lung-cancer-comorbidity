# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 56: genetic layer -- genome-wide and local genetic correlation (LDSC + LAVA)
#
# Question: is the genetic architecture of IPF correlated overall with that of the lung cancer types? If the overall correlation is near 0, is that because local blocks with opposite directions
#   cancel out (e.g. telomere maintenance blocks opposite to the rest)? This is an independent test of the conclusion of 52-55 that "the telomere axis masks positive non-telomere effects":
#   MR uses only genome-wide significant instruments, whereas local genetic correlation tests the whole genetic signal block by block.
#
# (1) Genome-wide genetic correlation: cross-trait LD score regression (Bulik-Sullivan 2015), implemented with GenomicSEM::ldsc.
#     LD scores: 1000 Genomes European (eur_w_ld_chr, HapMap3 SNPs). Case-control studies use the effective sample size
#     N_eff = 4 / (1/N_case + 1/N_control), observed scale (genetic correlation does not depend on scale, so no population prevalence is set).
#     Traits: IPF (Allen 2022, GBMI European), five lung cancer outcomes, leukocyte telomere length (LTL), smoking initiation (9 in total).
#     If the SNP heritability of a trait is estimated <= 0, GenomicSEM gives no standardised results; the trait is then removed, the analysis rerun and this noted in the log.
# (2) Local genetic correlation: LAVA 0.1.5 (Werme 2022 Nat Genet), with the UK Biobank LD reference provided by the authors (100,000 individuals;
#     the authors explicitly advise against 1000 Genomes for European analyses), blocks = the authors' 2,495 LD blocks (GRCh37).
#     Traits: IPF (Allen 2022), five lung cancer outcomes, LTL (7 in total). Sample overlap is corrected with the cross-trait intercept matrix of (1).
#     Workflow as recommended by the LAVA authors: univariable tests of local heritability first; bivariable tests only for blocks with P < 1e-4 for both traits;
#     bivariable tests only between IPF and the other 6 traits (target = IPF), not among lung cancer types or between lung cancer and LTL.
#     Multiple testing: bivariable tests grouped into families by trait pair, BH within families (FDR < 0.05); Bonferroni (0.05 / all bivariable tests) also given.
#     Trait pairs of main interest: IPF x the five lung cancer outcomes (pre-specified); IPF x LTL as reference. Telomere-related blocks are flagged by local heritability of LTL
#     (P < 1e-4). Genes in a block are GENCODE v36 genes that also appear in the gene table of the single-cell data (20), to remove most pseudogenes.
#
# SNP identifiers: the GWAS database is GRCh38 without rsIDs; rsIDs are obtained by matching "chromosome + position + alleles" to the 1000 Genomes European reference panel
#   (GRCh38 coordinates, see load_ref in 00_mr.R); LD scores and the LAVA reference are both read by rsID.
#
# Input: DIRS$interim/l5_gwas.duckdb (50); under DIRS$tools ldsc/eur_w_ld_chr, lava/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile,
#       lava/ukb/lava-ukb-v1.1_chr* (07); DIRS$tools/liftover/hg19ToHg38.over.chain and the TCGA gene probe map (gene annotation of blocks)
# Output:
#   DIRS$tables/56_ldsc_rg.csv          genome-wide genetic correlation (rg, SE, P)
#   DIRS$tables/56_ldsc_h2.csv          SNP heritability (observed scale) and LDSC intercept of each trait
#   DIRS$tables/56_lava_univ.csv        univariable local heritability tests of all blocks
#   DIRS$tables/56_lava_bivar.csv       bivariable local genetic correlation (with family FDR, Bonferroni, LTL-related block flag, genes in the block)
#   DIRS$figures/fig7_genetic_correlation.(png|pdf)
# Environment: Windows + RStudio (project RStudio project); LDSC about 10 minutes, LAVA about 1-3 hours in parallel over cores.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "56_genetic_correlation"
log_start(SCRIPT_NAME)
for (p in c("data.table", "DBI", "duckdb", "GenomicSEM", "parallel", "GenomicRanges", "rtracklayer"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, " (GenomicSEM is installed from GitHub, see 01)")
# LAVA is installed in a separate library (LAVA_LIB of 00_config.R, avoiding the name clash with the CRAN package lava on Windows)
if (!requireNamespace("LAVA", lib.loc = LAVA_LIB, quietly = TRUE)) stop("Missing LAVA (expected in ", LAVA_LIB, "); run 01 first")
loadNamespace("LAVA", lib.loc = LAVA_LIB)
suppressPackageStartupMessages({ library(data.table); library(DBI); library(duckdb) })
say_config()
say("GenomicSEM version: ", as.character(packageVersion("GenomicSEM")), "; LAVA version: ", as.character(packageVersion("LAVA", lib.loc = LAVA_LIB)))
if (packageVersion("LAVA", lib.loc = LAVA_LIB) < "0.1.5") stop("LAVA >= 0.1.5 needed (the UK Biobank LD reference format is supported from that version)")

LDSC_TRAITS <- c("IPF_EUR", "IPF_GBMI_EUR", "LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR", "LTL", "SmkInit")
LAVA_TRAITS <- c("IPF_EUR", "LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR", "LTL")
LC5 <- c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR")
UNIV_P <- 1e-4
LD_DIR  <- file.path(DIRS$tools, "ldsc", "eur_w_ld_chr")
LOCFILE <- file.path(DIRS$tools, "lava", "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
UKB_PREFIX <- file.path(DIRS$tools, "lava", "ukb", "lava-ukb-v1.1")
WORK <- file.path(DIRS$interim, "l5_rg")
for (f in c(file.path(LD_DIR, "w_hm3.snplist"), LOCFILE, paste0(UKB_PREFIX, "_chr22.info")))
  if (!file.exists(f)) stop("Missing ", f, "; run 07_download_extra.R first")
if (!dir.exists(WORK)) dir.create(WORK, recursive = TRUE)
if (!dir.exists(WORK)) stop("Failed to create directory: ", WORK)

# ---------- Database and rsIDs ----------
con <- dbConnect(duckdb::duckdb())
dbExecute(con, sprintf("SET threads = %d", N_CORES))
gw_db <- normalizePath(file.path(DIRS$interim, "l5_gwas.duckdb"), winslash = "/", mustWork = FALSE)
if (!file.exists(gw_db)) stop("Missing ", gw_db, "; run 50_gwas_prep.R first")
dbExecute(con, sprintf("ATTACH '%s' AS g (READ_ONLY)", gw_db))
source(file.path(PROJ_ROOT, "scripts", "00_mr.R"))         # load_ref, mr_gwas_meta
ref <- load_ref("EUR")
duckdb::duckdb_register(con, "ref_eur", as.data.frame(ref), overwrite = TRUE)
gwas_rsid <- function(name) {
  x <- as.data.table(dbGetQuery(con, sprintf(
    "SELECT r.rsid AS SNP, o.ea, o.oa, o.beta, o.se, o.eaf, o.n
     FROM g.gwas_%s o JOIN ref_eur r
       ON o.chr = r.chr AND o.pos = r.pos AND least(o.ea, o.oa) = r.a_lo AND greatest(o.ea, o.oa) = r.a_hi
     WHERE o.chr BETWEEN 1 AND 22 AND length(o.ea) = 1 AND length(o.oa) = 1 AND o.se > 0", name)))
  x[!duplicated(SNP) & !duplicated(SNP, fromLast = TRUE)]
}
# Sample size: for case-control traits the effective sample size (for LDSC) and the total sample size (for LAVA); for continuous traits the per-SNP n, or the published total if missing
n_of <- function(trait, n_snp) {
  m <- mr_gwas_meta[match(trait, mr_gwas_meta$name)]
  if (is.na(m$name)) stop("Not in mr_gwas_meta: ", trait)
  if (m$binary) return(list(neff = 4 / (1 / m$n_case + 1 / m$n_ctrl), ntot = m$n_case + m$n_ctrl, n_case = m$n_case, n_ctrl = m$n_ctrl))
  if (trait == "LTL") n_snp[is.na(n_snp)] <- 472174                     # the Codd 2021 file has no N (see 50)
  if (anyNA(n_snp)) stop(trait, " has SNPs without sample size and no usable published total")
  list(neff = n_snp, ntot = n_snp, n_case = NA_real_, n_ctrl = NA_real_)
}

# ---------- Writing the inputs of LDSC and LAVA ----------
say(""); say("=== Preparing inputs ===")
hm3 <- fread(file.path(LD_DIR, "w_hm3.snplist"))
if (!all(c("SNP", "A1", "A2") %in% names(hm3))) stop("Unexpected column names in w_hm3.snplist")
INFO <- list()
for (nm in union(LDSC_TRAITS, LAVA_TRAITS)) {
  x <- gwas_rsid(nm)
  nn <- n_of(nm, x$n)
  x[, `:=`(Z = beta / se, N_eff = nn$neff, N_tot = nn$ntot)]
  # LDSC: HapMap3 SNPs; alleles must agree with HapMap3; SNPs with minor allele frequency < 1% removed (where frequency is available)
  h <- hm3[x, on = "SNP", nomatch = NULL]
  ok <- (h$ea == h$A1 & h$oa == h$A2) | (h$ea == h$A2 & h$oa == h$A1)
  h <- h[ok & (is.na(eaf) | pmin(eaf, 1 - eaf) >= 0.01)]
  fwrite(h[, .(SNP, N = N_eff, Z, A1 = ea, A2 = oa)], file.path(WORK, paste0(nm, ".ldsc.tsv.gz")), sep = "\t")
  if (nm %in% LAVA_TRAITS)
    fwrite(x[, .(SNP, A1 = ea, A2 = oa, N = N_tot, Z)], file.path(WORK, paste0(nm, ".lava.tsv.gz")), sep = "\t")
  INFO[[nm]] <- data.table(trait = nm, n_snp_mapped = nrow(x), n_snp_ldsc = nrow(h), n_case = nn$n_case, n_ctrl = nn$n_ctrl,
                           n_median = median(x$N_tot))
  say(sprintf("  %-12s matched to rsIDs %s; LDSC (HapMap3) %s", nm, format(nrow(x), big.mark = ","), format(nrow(h), big.mark = ",")))
}
INFO <- rbindlist(INFO)
dbDisconnect(con, shutdown = TRUE)

# ---------- (1) LDSC ----------
say(""); say("=== Genome-wide genetic correlation (GenomicSEM::ldsc) ===")
run_ldsc <- function(traits) {
  GenomicSEM::ldsc(traits = file.path(WORK, paste0(traits, ".ldsc.tsv.gz")), sample.prev = rep(NA, length(traits)),
                   population.prev = rep(NA, length(traits)), ld = LD_DIR, wld = LD_DIR, trait.names = traits,
                   stand = TRUE, ldsc.log = file.path(DIRS$logs, paste0("56_ldsc_", length(traits))))
}
tr <- LDSC_TRAITS
L_all <- run_ldsc(tr)
L <- L_all
dropped <- character(0)
while (is.null(L$S_Stand)) {
  bad <- tr[diag(L$S) <= 0]
  say("  Traits with SNP heritability <= 0 that cannot be standardised: ", paste(bad, collapse = ", "), "; removed and rerun")
  dropped <- c(dropped, bad); tr <- setdiff(tr, bad)
  if (length(tr) < 2L) stop("Fewer than 2 traits with estimable heritability")
  L <- run_ldsc(tr)
}
k <- length(tr)
SE <- matrix(0, k, k); SE[lower.tri(SE, diag = TRUE)] <- sqrt(diag(L$V_Stand))   # as written inside GenomicSEM
SE <- SE + t(SE) - diag(diag(SE))
idx <- which(lower.tri(L$S_Stand), arr.ind = TRUE)
RG <- data.table(trait1 = tr[idx[, 2]], trait2 = tr[idx[, 1]], rg = L$S_Stand[idx], se = SE[idx])
RG[, p := 2 * pnorm(-abs(rg / se))]
RG[, focus := (trait1 == "IPF_EUR" & trait2 %in% LC5) | (trait2 == "IPF_EUR" & trait1 %in% LC5)]
RG[focus == TRUE, fdr_ipf_lc := p.adjust(p, "BH")]
fwrite(RG, file.path(DIRS$tables, "56_ldsc_rg.csv"))
SEh <- sqrt(diag(L_all$V)[cumsum(c(1, length(LDSC_TRAITS):2))])            # positions of the diagonal elements in vech
H2 <- data.table(trait = LDSC_TRAITS, h2_obs = diag(L_all$S), h2_se = SEh, intercept = diag(L_all$I),
                 rg_estimable = !LDSC_TRAITS %in% dropped)
H2 <- INFO[H2, on = "trait"]
fwrite(H2, file.path(DIRS$tables, "56_ldsc_h2.csv"))
print(H2[, .(trait, n_snp_ldsc, h2_obs = signif(h2_obs, 3), h2_se = signif(h2_se, 3), intercept = round(intercept, 3), rg_estimable)])
say(""); print(RG[focus == TRUE | trait1 == "LTL" | trait2 == "LTL",
                  .(trait1, trait2, rg = round(rg, 3), se = round(se, 3), p = signif(p, 3), fdr_ipf_lc = signif(fdr_ipf_lc, 3))])

# Cross-trait intercepts -> sample overlap matrix of LAVA (LAVA applies cov2cor internally)
OV <- L_all$I; dimnames(OV) <- list(LDSC_TRAITS, LDSC_TRAITS)
OV <- OV[LAVA_TRAITS, LAVA_TRAITS]
OV[lower.tri(OV)] <- t(OV)[lower.tri(OV)]                                # GenomicSEM fills only the lower triangle of I
if (anyNA(OV)) stop("The intercept matrix has missing values")
ov_file <- file.path(WORK, "lava_sample_overlap.txt")
write.table(round(OV, 5), ov_file, quote = FALSE)
info_file <- file.path(WORK, "lava_input_info.txt")
INFO_L <- INFO[match(LAVA_TRAITS, trait)]
fwrite(INFO_L[, .(phenotype = trait, cases = fifelse(is.na(n_case), 1, n_case), controls = fifelse(is.na(n_ctrl), 0, n_ctrl),
                  filename = normalizePath(file.path(WORK, paste0(trait, ".lava.tsv.gz")), winslash = "/"))], info_file, sep = "\t")

# ---------- (2) LAVA ----------
say(""); say("=== Local genetic correlation (LAVA, UK Biobank LD reference) ===")
loci <- LAVA::read.loci(LOCFILE)
say(sprintf("  %d LD blocks", nrow(loci)))
run_chunk <- function(rows, info_file, ov_file, ukb_prefix, traits, univ_p, loci) {
  input <- LAVA::process.input(input.info.file = info_file, sample.overlap.file = ov_file, ref.prefix = ukb_prefix, phenos = traits)
  out_u <- list(); out_b <- list()
  for (i in rows) {
    lc <- tryCatch(LAVA::process.locus(loci[i, ], input), error = function(e) NULL)
    if (is.null(lc)) next
    r <- tryCatch(LAVA::run.univ.bivar(lc, target = "IPF_EUR", univ.thresh = univ_p), error = function(e) NULL)
    if (is.null(r)) next
    meta <- data.frame(locus = lc$id, chr = lc$chr, start = lc$start, stop = lc$stop, n_snps = lc$n.snps, K = lc$K[1])
    out_u[[length(out_u) + 1L]] <- cbind(meta, r$univ)
    if (!is.null(r$bivar)) out_b[[length(out_b) + 1L]] <- cbind(meta, r$bivar)
  }
  list(univ = data.table::rbindlist(out_u, fill = TRUE), bivar = data.table::rbindlist(out_b, fill = TRUE))
}
n_wk <- min(8L, N_CORES)                                               # every process reads all summary statistics, so the number of processes is limited by memory
say(sprintf("  %d parallel processes (each reads the summary statistics of the 7 traits)", n_wk))
chunks <- split(seq_len(nrow(loci)), cut(seq_len(nrow(loci)), n_wk, labels = FALSE))
t0 <- Sys.time()
cl <- make_cluster(n_wk)                                               # see 00_config.R
res <- tryCatch({
  # workers load LAVA from LAVA_LIB (the library path is passed to them by make_cluster)
  parallel::clusterCall(cl, function(ll) { loadNamespace("LAVA", lib.loc = ll); NULL }, LAVA_LIB)
  parallel::parLapply(cl, chunks, run_chunk, info_file = info_file, ov_file = ov_file, ukb_prefix = UKB_PREFIX,
                      traits = LAVA_TRAITS, univ_p = UNIV_P, loci = loci)
}, finally = parallel::stopCluster(cl))
say(sprintf("  Done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
U <- rbindlist(lapply(res, `[[`, "univ"), fill = TRUE)
B <- rbindlist(lapply(res, `[[`, "bivar"), fill = TRUE)
if (!nrow(U)) stop("LAVA produced no block results; check the input files and reference paths")
say(sprintf("  Blocks with completed univariable tests: %d (of %d)", uniqueN(U$locus), nrow(loci)))
fwrite(U, file.path(DIRS$tables, "56_lava_univ.csv"))

# Telomere-related blocks: local heritability of LTL with P < 1e-4
ltl_loci <- U[phen == "LTL" & p < UNIV_P, unique(locus)]
if (nrow(B)) {
  B[, pair := paste(pmin(phen1, phen2), pmax(phen1, phen2), sep = " x ")]
  B[, fdr_pair := p.adjust(p, "BH"), by = pair]
  B[, bonf := p < 0.05 / nrow(B)]
  B[, ipf_lc := (phen1 == "IPF_EUR" & phen2 %in% LC5) | (phen2 == "IPF_EUR" & phen1 %in% LC5)]
  B[, ltl_locus := locus %in% ltl_loci]
  # Genes of the block (block coordinates GRCh37 -> GRCh38, then GENCODE v36 genes)
  chain <- rtracklayer::import.chain(file.path(DIRS$tools, "liftover", "hg19ToHg38.over.chain"))
  pm <- fread(file.path(DIRS$raw, "TCGA", "gencode.v36.annotation.gtf.gene.probemap"))
  sc_genes <- unique(fread(file.path(DIRS$tables, "20_gene_map.csv"))$symbol)
  lk <- unique(B[, .(locus, chr, start, stop)])
  lift1 <- function(ch, pos) {
    gr <- GenomicRanges::GRanges(paste0("chr", ch), IRanges::IRanges(pos, width = 1L))
    l <- rtracklayer::liftOver(gr, chain); vapply(l, function(z) if (length(z) == 1L) GenomicRanges::start(z) else NA_integer_, integer(1))
  }
  lk[, `:=`(start38 = lift1(chr, start), stop38 = lift1(chr, stop))]
  lk[, genes := mapply(function(ch, s, e) {
    if (is.na(s) || is.na(e)) return(NA_character_)
    g <- pm[chrom == paste0("chr", ch) & chromStart <= e & chromEnd >= s & gene %in% sc_genes &
              !grepl("^(ENSG|LINC|MIR|SNOR|RNU|Y_RNA|RN7)|-AS|\\.", gene)][order(chromStart), unique(gene)]
    paste(head(g, 25), collapse = ";")
  }, chr, start38, stop38)]
  B <- lk[, .(locus, genes)][B, on = "locus"]
  fwrite(B, file.path(DIRS$tables, "56_lava_bivar.csv"))
  say(""); say(sprintf("  %d bivariable tests (Bonferroni threshold %.2g)", nrow(B), 0.05 / nrow(B)))
  print(B[, .(n_tests = .N, n_fdr05 = sum(fdr_pair < 0.05), n_bonf = sum(bonf), n_pos = sum(fdr_pair < 0.05 & rho > 0),
              n_neg = sum(fdr_pair < 0.05 & rho < 0)), by = pair][order(pair)])
  say(""); say("=== IPF x lung cancer types: blocks with family FDR < 0.05 ===")
  sig <- B[ipf_lc == TRUE & fdr_pair < 0.05]
  if (nrow(sig)) print(sig[order(p), .(pair, locus, chr, start, stop, rho = round(rho, 3), lo = round(rho.lower, 3),
                                      hi = round(rho.upper, 3), p = signif(p, 3), fdr = signif(fdr_pair, 3), ltl_locus,
                                      genes = substr(genes, 1, 60))]) else say("  none")
} else {
  say("  No block passed the univariable test for both traits; no bivariable tests done")
}

# ---------- Figures ----------
say(""); say("=== Figures ===")
LAB <- setNames(mr_label(LDSC_TRAITS), LDSC_TRAITS)
hm <- rbind(RG, RG[, .(trait1 = trait2, trait2 = trait1, rg, se, p, focus, fdr_ipf_lc)])
hm[, `:=`(t1 = factor(LAB[trait1], LAB[tr]), t2 = factor(LAB[trait2], rev(LAB[tr])))]
hm[, txt := sprintf("%.2f%s", rg, fifelse(p < 0.05, "*", ""))]
pA <- ggplot(hm, aes(t1, t2, fill = pmax(-1, pmin(1, rg)))) + geom_tile(colour = "white") +
  geom_text(aes(label = txt), size = 2.4) +
  scale_fill_gradient2(low = PAL[1], mid = "white", high = PAL[2], limits = c(-1, 1), name = expression(r[g])) +
  labs(x = NULL, y = NULL, title = "A  Genome-wide genetic correlation (LDSC)") +
  theme_paper(base_size = 8) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
if (nrow(B) && any(B$ipf_lc)) {
  pb <- B[ipf_lc == TRUE]
  pb[, other := fifelse(phen1 == "IPF_EUR", phen2, phen1)]
  pb[, other := factor(LAB[other], LAB[LC5])]
  pb[, cls := factor(fcase(fdr_pair < 0.05 & ltl_locus, "FDR < 0.05, LTL-associated block",
                           fdr_pair < 0.05, "FDR < 0.05, other block", default = "Not significant"),
                     c("FDR < 0.05, LTL-associated block", "FDR < 0.05, other block", "Not significant"))]
  pB <- ggplot(pb, aes(rho, -log10(p), colour = cls)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_point(size = 1.2, alpha = 0.8) + facet_wrap(~ other, nrow = 1) +
    ggrepel::geom_text_repel(data = pb[fdr_pair < 0.05][order(p)][, head(.SD, 8), by = other], aes(label = sub(";.*", "", genes)), size = 2.2, show.legend = FALSE,
                             segment.size = 0.2, max.overlaps = 20) +
    scale_colour_manual(values = c(PAL[2], PAL[1], "grey70"), name = NULL, drop = FALSE) +
    labs(x = "Local genetic correlation with IPF (Allen 2022)", y = expression(-log[10]~P),
         title = "B  Local genetic correlation, IPF \u00d7 lung cancer (LAVA)") +
    theme_paper(base_size = 8) + theme(legend.position = "bottom")
  fig <- pA / pB + patchwork::plot_layout(heights = c(1, 0.8))
} else fig <- pA
fig <- fig + patchwork::plot_annotation(caption = paste0(
  "LDSC: GenomicSEM, 1000 Genomes EUR LD scores (HapMap3), effective N for case-control GWAS; * P < 0.05.\n",
  "LAVA 0.1.5: UK Biobank LD reference, 2,495 blocks; bivariate tests where both traits had local heritability P < 1e-4; ",
  "sample overlap from LDSC cross-trait intercepts.\nLTL-associated block: local heritability for leukocyte telomere length P < 1e-4."),
  theme = theme(plot.caption = element_text(size = 6.5, colour = "grey45", hjust = 0)))
save_fig(fig, "fig7_genetic_correlation", width = 12, height = 10)
log_stop()
