# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 50: preparation of the genetic layer -- GWAS summary statistics harmonised, lifted to GRCh38 and written to DuckDB
#
# Column names, effect size form (beta or OR) and genome build differ between GWAS files. They are harmonised to:
#   chr (integer 1-22, X as 23), pos (GRCh38), ea (effect allele), oa (other allele),
#   beta (log OR or linear effect per effect allele), se, p, eaf, n
# Build: European IPF (Allen 2022) and smoking exposures (GSCAN 2019) are GRCh37 and are converted with the UCSC hg19ToHg38 chain file via
#       rtracklayer::liftOver, keeping only one-to-one mappings; the others are GRCh38 files harmonised by the GWAS Catalog.
# The later steps 51 (SMR + coloc) and 52/53 (Mendelian randomisation) all read from this database and match by "chromosome + position + alleles",
# independently of rsIDs (the Allen 2022 file itself has no rsIDs).
#
# Input: the 14 files under DIRS$gwas downloaded by 03
# Output: DIRS$interim/l5_gwas.duckdb (tables gwas_<name>), DIRS$tables/50_gwas_summary.csv
#
# Environment: Windows + RStudio (project RStudio project). The first full load takes about 30-60 minutes; later runs only add new tables.
# Requirements: duckdb (CRAN, installed automatically if missing); rtracklayer, GenomicRanges (Bioconductor, installed by 01).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "50_gwas_prep"
log_start(SCRIPT_NAME)
# After its first installation duckdb must be loaded in a new R session: loading it in the session where it was installed can give
# "lazy-load database ... is corrupt". The script therefore stops after installing; restart the R session (Ctrl+Shift+F10) and run it again.
if (!requireNamespace("duckdb", quietly = TRUE)) {
  say("Installing duckdb (CRAN)")
  install.packages("duckdb", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
  stop("duckdb has been installed. Restart the R session (RStudio: Session > Restart R, or Ctrl+Shift+F10) and run this script again.")
}
suppressPackageStartupMessages({ library(data.table); library(DBI); library(duckdb)
  library(GenomicRanges); library(rtracklayer) })
say_config()
say("duckdb version: ", as.character(packageVersion("duckdb")))
setDTthreads(N_CORES)

# ---------- List of GWAS (case/control numbers from the original papers; only the two European sets are used in the coloc of 51) ----------
gfile <- function(gcst) {
  row <- rbind(GWAS_SETS[, c("gcst", "file")], EXPOSURE_SETS[, c("gcst", "file")])
  f <- file.path(DIRS$gwas, gcst, row$file[row$gcst == gcst])
  if (!file.exists(f)) stop("Missing GWAS file: ", f)
  f
}
SPECS <- list(
  IPF_EUR   = list(gcst = "GCST90133317", build = 37, n_case = 4125, n_ctrl = 20464,
                   cols = c(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele", oa = "other_allele",
                            beta = "beta", se = "standard_error", p = "p_value", eaf = "effect_allele_frequency")),
  IPF_EAS   = list(gcst = "GCST90399719", build = 38, n_case = NA, n_ctrl = NA,
                   cols = c(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele", oa = "other_allele",
                            beta = "beta", se = "standard_error", p = "p_value", eaf = "effect_allele_frequency")),
  IPF_MULTI = list(gcst = "GCST90399721", build = 38, n_case = NA, n_ctrl = NA,
                   cols = c(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele", oa = "other_allele",
                            beta = "beta", se = "standard_error", p = "p_value", eaf = "effect_allele_frequency")),
  LC_EUR    = list(gcst = "GCST004748", build = 38, n_case = 29266, n_ctrl = 56450,
                   cols = c(chr = "hm_chrom", pos = "hm_pos", ea = "hm_effect_allele", oa = "hm_other_allele",
                            beta = "hm_beta", se = "standard_error", p = "p_value", eaf = "hm_effect_allele_frequency")),
  LC_MULTI  = list(gcst = "GCST90134661", build = 38, n_case = NA, n_ctrl = NA,
                   cols = c(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele", oa = "other_allele",
                            or = "odds_ratio", se = "standard_error", p = "p_value", eaf = "effect_allele_frequency")),
  LC_EAS    = list(gcst = "GCST90018655", build = 38, n_case = NA, n_ctrl = NA,
                   cols = c(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele", oa = "other_allele",
                            beta = "beta", se = "standard_error", p = "p_value", eaf = "effect_allele_frequency")),
  # GSCAN: BETA is the effect of the ALT allele (Liu 2019 file description), N is the per-variant sample size
  SmkInit   = list(gcst = "GCST007474", build = 37, n_case = NA, n_ctrl = NA,
                   cols = c(chr = "CHROM", pos = "POS", ea = "ALT", oa = "REF", beta = "BETA", se = "SE",
                            p = "PVALUE", eaf = "AF", n = "N")),
  CigDay    = list(gcst = "GCST007459", build = 37, n_case = NA, n_ctrl = NA,
                   cols = c(chr = "CHROM", pos = "POS", ea = "ALT", oa = "REF", beta = "BETA", se = "SE",
                            p = "PVALUE", eaf = "AF", n = "N")),
  # Added for the Mendelian randomisation layer (2026-10-28): GBMI European IPF and the subtype / never-smoker strata of McKay 2017.
  # The McKay files have the same format as LC_EUR (headers checked); case/control numbers from the GWAS Catalog entries
  IPF_GBMI_EUR = list(gcst = "GCST90399720", build = 38, n_case = 6257, n_ctrl = 947616,
                   cols = c(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele", oa = "other_allele",
                            beta = "beta", se = "standard_error", p = "p_value", eaf = "effect_allele_frequency")),
  LUAD_EUR  = list(gcst = "GCST004744", build = 38, n_case = 11273, n_ctrl = 55483,
                   cols = c(chr = "hm_chrom", pos = "hm_pos", ea = "hm_effect_allele", oa = "hm_other_allele",
                            beta = "hm_beta", se = "standard_error", p = "p_value", eaf = "hm_effect_allele_frequency")),
  LUSC_EUR  = list(gcst = "GCST004750", build = 38, n_case = 7426, n_ctrl = 55627,
                   cols = c(chr = "hm_chrom", pos = "hm_pos", ea = "hm_effect_allele", oa = "hm_other_allele",
                            beta = "hm_beta", se = "standard_error", p = "p_value", eaf = "hm_effect_allele_frequency")),
  SCLC_EUR  = list(gcst = "GCST004746", build = 38, n_case = 2664, n_ctrl = 21444,
                   cols = c(chr = "hm_chrom", pos = "hm_pos", ea = "hm_effect_allele", oa = "hm_other_allele",
                            beta = "hm_beta", se = "standard_error", p = "p_value", eaf = "hm_effect_allele_frequency")),
  LCnever_EUR = list(gcst = "GCST004747", build = 38, n_case = 2355, n_ctrl = 7504,
                   cols = c(chr = "hm_chrom", pos = "hm_pos", ea = "hm_effect_allele", oa = "hm_other_allele",
                            beta = "hm_beta", se = "standard_error", p = "p_value", eaf = "hm_effect_allele_frequency")),
  # Leukocyte telomere length (Codd 2021, figshare; UK Biobank imputed data, GRCh37; beta per SD of standardised LTL; no N in the file, the full sample of 472,174 is used)
  # Note: the effect allele column of this file is named effec_allele (spelled so in the original file; header checked 2026-10-29);
  # coordinates verified as GRCh37 with a known SNP (rs7725218 at chr5:1,282,414; GRCh38 1,282,299)
  LTL       = list(gcst = "Codd2021_LTL", build = 37, n_case = NA, n_ctrl = NA, n_total = 472174,
                   cols = c(chr = "chromosome", pos = "base_pair_location", ea = "effec_allele", oa = "other_allele",
                            beta = "beta", se = "standard_error", p = "p_value", eaf = "effect_allele_frequency"))
)

# ---------- Chain file ----------
chain_dir <- file.path(DIRS$tools, "liftover")
if (!dir.exists(chain_dir)) dir.create(chain_dir, recursive = TRUE)
if (!dir.exists(chain_dir)) stop("Failed to create directory: ", chain_dir)
chain_gz <- file.path(chain_dir, "hg19ToHg38.over.chain.gz")
chain_txt <- sub("\\.gz$", "", chain_gz)
if (!file.exists(chain_txt)) {
  if (!file.exists(chain_gz)) {
    say("Downloading the UCSC hg19ToHg38 chain file")
    st <- tryCatch(utils::download.file("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
                                        chain_gz, mode = "wb", quiet = TRUE), error = function(e) 1L)
    if (st != 0 || !file.exists(chain_gz) || file.size(chain_gz) < 100000)
      stop("Download of the chain file failed. Download https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz manually",
           ", put it in ", chain_dir, " and run again")
  }
  writeLines(readLines(gzfile(chain_gz)), chain_txt)
}
chain <- import.chain(chain_txt)
say("Chain file: ", chain_txt)

lift_37_to_38 <- function(d) {
  gr <- GRanges(paste0("chr", fifelse(d$chr == 23L, "X", as.character(d$chr))),
                IRanges(d$pos, width = 1L), idx = seq_len(nrow(d)))
  lo <- liftOver(gr, chain)
  n_map <- lengths(lo)
  one <- which(n_map == 1L)
  ul <- unlist(lo[one])
  out <- d[ul$idx]
  new_chr <- sub("^chr", "", as.character(seqnames(ul)))
  out[, `:=`(chr = fifelse(new_chr == "X", 23L, suppressWarnings(as.integer(new_chr))), pos = start(ul))]
  out <- out[!is.na(chr)]
  say(sprintf("    liftOver: %s variants, %s mapped one-to-one (%.2f%%), %s unmapped, %s multiply mapped",
              format(nrow(d), big.mark = ","), format(nrow(out), big.mark = ","), 100 * nrow(out) / nrow(d),
              format(sum(n_map == 0L), big.mark = ","), format(sum(n_map > 1L), big.mark = ",")))
  out
}

# ---------- Processing one by one ----------
# If the database exists, only missing tables are added (reading a loaded table takes 5-20 minutes and is not repeated);
# to rebuild everything, delete l5_gwas.duckdb first
db_path <- file.path(DIRS$interim, "l5_gwas.duckdb")
con <- dbConnect(duckdb::duckdb(), dbdir = db_path)
have <- dbListTables(con)
say("Database: ", db_path, "; existing tables: ", if (length(have)) paste(have, collapse = ", ") else "none")
# All files to be loaded are checked before writing: an error midway would leave the write connection in the session and lock the database file,
# and later scripts attaching it read-only would fail (only restarting the R session unlocks it)
todo <- names(SPECS)[!paste0("gwas_", names(SPECS)) %in% have]
miss <- unlist(lapply(todo, function(nm) tryCatch({ gfile(SPECS[[nm]]$gcst); NULL }, error = function(e) conditionMessage(e))))
if (length(miss)) {
  dbDisconnect(con, shutdown = TRUE)
  stop("The following files to be loaded are missing; the database was not changed and the connection was closed:\n", paste(miss, collapse = "\n"))
}
summ <- list()
for (nm in names(SPECS)) {
  s <- SPECS[[nm]]
  t0 <- Sys.time()
  tb <- paste0("gwas_", nm)
  if (tb %in% have) {
    x <- dbGetQuery(con, sprintf("SELECT count(*) AS n, sum(CASE WHEN p < 5e-8 THEN 1 ELSE 0 END) AS gw, median(n) AS mn FROM %s", tb))
    say(sprintf("  %s already in the database (%s rows, %s variants with P < 5e-8), skipped", tb, format(x$n, big.mark = ","), format(x$gw, big.mark = ",")))
    summ[[nm]] <- data.table(name = nm, gcst = s$gcst, build_in = s$build, rows_raw = NA_real_, rows_db = as.numeric(x$n),
                             gw_sig = as.numeric(x$gw), n_case = s$n_case, n_ctrl = s$n_ctrl, median_n = as.numeric(x$mn))
    next
  }
  f <- gfile(s$gcst)
  say(""); say("=== ", nm, " (", s$gcst, ", GRCh", s$build, ") ===")
  d <- fread(f, select = unname(s$cols), na.strings = c("NA", "", "."), showProgress = FALSE)
  setnames(d, unname(s$cols), names(s$cols))
  n_raw <- nrow(d)
  if ("or" %in% names(d)) { d[, beta := log(or)]; d[, or := NULL] }
  d[, chr := as.character(chr)]
  d[chr %in% c("X", "x"), chr := "23"]
  d[, chr := suppressWarnings(as.integer(chr))]
  d[, `:=`(ea = toupper(ea), oa = toupper(oa))]
  if (!"n" %in% names(d)) d[, n := if (!is.na(s$n_case)) s$n_case + s$n_ctrl else if (!is.null(s$n_total)) s$n_total else NA_real_]
  d <- d[!is.na(chr) & chr %in% 1:23 & !is.na(pos) & is.finite(beta) & is.finite(se) & se > 0 &
         !is.na(p) & ea != oa & !is.na(ea) & !is.na(oa)]
  if (s$build == 37) d <- lift_37_to_38(d)
  # where the same pair of alleles occurs more than once at a site, only the row with the smallest P is kept
  setorder(d, chr, pos, p)
  d[, a_lo := pmin(ea, oa)][, a_hi := pmax(ea, oa)]
  n_before <- nrow(d)
  d <- unique(d, by = c("chr", "pos", "a_lo", "a_hi"))
  d[, c("a_lo", "a_hi") := NULL]
  d[, eaf := as.numeric(eaf)]
  dbWriteTable(con, tb, as.data.frame(d[, .(chr, pos, ea, oa, beta, se, p, eaf, n)]), overwrite = TRUE)
  n_gw <- sum(d$p < 5e-8)
  say(sprintf("  %s raw rows -> %s rows loaded (%s duplicates removed); %s variants with P < 5e-8; %.1f min",
              format(n_raw, big.mark = ","), format(nrow(d), big.mark = ","), format(n_before - nrow(d), big.mark = ","),
              format(n_gw, big.mark = ","), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  summ[[nm]] <- data.table(name = nm, gcst = s$gcst, build_in = s$build, rows_raw = as.numeric(n_raw), rows_db = as.numeric(nrow(d)),
                           gw_sig = as.numeric(n_gw), n_case = s$n_case, n_ctrl = s$n_ctrl,
                           median_n = suppressWarnings(median(d$n, na.rm = TRUE)))
  rm(d); invisible(gc())
}
summ <- rbindlist(summ)
fwrite(summ, file.path(DIRS$tables, "50_gwas_summary.csv"))
print(summ)
dbDisconnect(con, shutdown = TRUE)
say("Database: ", db_path)
log_stop()
