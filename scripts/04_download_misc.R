# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 04: download of the other public resources -- eQTL Catalogue, LINCS 2020, bulk validation sets, FinnGen Risteys registry associations
#
# (1) eQTL Catalogue release 7 (EBI FTP, direct https, no registration)
#     full cis summary statistics (.all.tsv.gz) of OneK1K CD14 monocytes, CD16 monocytes, cDC2 and GTEx v8 lung
#     and their SuSiE credible sets (.credible_sets.tsv.gz). For SMR (own BESD) and coloc in the genetic layer.
# (2) LINCS 2020 (CMap, Broad; clue.io retired on 2026-01-31, S3 bucket still public)
#     Level 5 signatures of CRISPR knock-outs level5_beta_trt_xpr (6.5 GB) + siginfo + geneinfo.
#     For checking in-silico perturbation predictions against measured knock-out signatures. md5 from the clue.io data page (copied 2026-10-23).
# (3) bulk transcriptome validation sets (GEO series matrices, all with data tables):
#     GSE47460 (LGRC, two platforms), GSE32537, GSE24206 (IPF); GSE31210 (LUAD). For deconvolution and external validation in the bulk layer.
# (4) FinnGen Risteys R10 survival analyses between endpoints (CSV for the IPF and lung cancer endpoints, public API, no registration), used by 10.
#     Sizes and md5 are in RISTEYS_FILES of 00_config.R.
#
# Location: DATA_ROOT/eqtl/<dataset>/, DATA_ROOT/lincs/, DATA_ROOT/raw/<GSE>/, DATA_ROOT/raw/risteys_r10/
# Manifest: DATA_ROOT/download_manifest_misc.csv
# Environment: Windows + RStudio (project RStudio project). Can run unattended; re-running after an interruption resumes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "04_download_misc"
log_start(SCRIPT_NAME)
source(file.path(PROJ_ROOT, "scripts", "00_download.R"))

DO_DOWNLOAD <- TRUE      # set to FALSE first to see only the list and remote sizes, then back to TRUE
say_config()

# ---------- (1) eQTL Catalogue ----------
eqtl_rows <- do.call(rbind, lapply(seq_len(nrow(EQTL_SETS)), function(i) {
  ds <- EQTL_SETS$dataset[i]; qts <- EQTL_SETS$qts[i]
  lab <- paste(EQTL_SETS$study[i], EQTL_SETS$label[i])
  d <- file.path(DIRS$eqtl, ds)
  data.frame(
    group = ds, kind = lab,
    url  = c(sprintf("%s/sumstats/%s/%s/%s.all.tsv.gz", EQTL_FTP, qts, ds, ds),
             sprintf("%s/susie/%s/%s/%s.credible_sets.tsv.gz", EQTL_FTP, qts, ds, ds)),
    dest = file.path(d, c(paste0(ds, ".all.tsv.gz"), paste0(ds, ".credible_sets.tsv.gz"))),
    md5 = NA_character_, stringsAsFactors = FALSE)
}))

# ---------- (2) LINCS 2020 ----------
lincs_rows <- data.frame(
  group = "LINCS2020", kind = c("meta", "meta", "matrix"),
  url  = paste0(LINCS_S3, "/", c("geneinfo_beta.txt", "siginfo_beta.txt",
                                 "level5/level5_beta_trt_xpr_n142901x12328.gctx")),
  dest = file.path(DIRS$lincs, c("geneinfo_beta.txt", "siginfo_beta.txt",
                                 "level5_beta_trt_xpr_n142901x12328.gctx")),
  # md5 of level5: c852ca26affaa144f1b042463036702b given on the clue.io data page does not match the actual file (outdated page).
  # On 2026-10-26 the multipart ETag of the S3 object (97c0fe339ee236cfda07adb75a8ccb5e-389, 16 MiB parts)
  # was recomputed part by part; the local file is byte-identical to the S3 object, so the md5 of the actual file is recorded here.
  md5  = c("45c725d17ce6c377f1e7de07b821a5f0", "ab609fc04fab21180b07833119d1c7b6",
           "f882dd971624d12f9e437b4017ace23c"),
  stringsAsFactors = FALSE)

# ---------- (3) bulk validation sets ----------
geo_matrix_url <- function(gse, fname) {
  stub <- sub("[0-9]{3}$", "nnn", gse)
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s", stub, gse, fname)
}
bulk_rows <- data.frame(
  group = BULK_SETS$gse, kind = BULK_SETS$disease,
  url  = mapply(geo_matrix_url, BULK_SETS$gse, BULK_SETS$file, USE.NAMES = FALSE),
  dest = file.path(DIRS$raw, BULK_SETS$gse, BULK_SETS$file),
  md5 = NA_character_, stringsAsFactors = FALSE)

files <- rbind(eqtl_rows, lincs_rows, bulk_rows)
man <- plan_downloads(files)
MANIFEST <- file.path(DATA_ROOT, "download_manifest_misc.csv")
if (!DO_DOWNLOAD) {
  write.csv(man, MANIFEST, row.names = FALSE)
  say(""); say("DO_DOWNLOAD = FALSE: list only, no download. Set it to TRUE and re-run once checked.")
} else {
  man <- run_downloads(man, MANIFEST)
}

# ---------- (4) FinnGen Risteys R10 ----------
# Small files (under 1 MB), downloaded directly with curl and checked against the size and md5 recorded in 00_config.R; files in place are skipped.
say(""); say("=== FinnGen Risteys ", RISTEYS_RELEASE, " survival analyses between endpoints ===")
if (!nzchar(CURL)) stop("curl.exe not found (shipped with Windows 10/11 in C:/Windows/System32); Risteys results cannot be downloaded")
for (i in seq_len(nrow(RISTEYS_FILES))) {
  ep <- RISTEYS_FILES$endpoint[i]; f <- risteys_file(ep)
  ok <- function() file.exists(f) && file.size(f) == RISTEYS_FILES$bytes[i] &&
    tolower(unname(tools::md5sum(f))) == RISTEYS_FILES$md5[i]
  if (!ok()) {
    if (!dir.exists(dirname(f))) dir.create(dirname(f), recursive = TRUE)
    if (!dir.exists(dirname(f))) stop("Failed to create directory: ", dirname(f))
    rc <- system2(CURL, c("-sSL", "--retry", "5", "--connect-timeout", "60", "-o", shQuote(f),
                          shQuote(sprintf("%s/%s/assocs.csv", RISTEYS_API, ep))))
    if (rc != 0) say("  [failed] ", ep, ": curl exit code ", rc)
  }
  if (ok()) say(sprintf("  %-18s in place, %s bytes, md5 match", ep, format(RISTEYS_FILES$bytes[i], big.mark = ",")))
  else stop(ep, ": file does not match the record (size ", if (file.exists(f)) file.size(f) else 0, " bytes, expected ",
            RISTEYS_FILES$bytes[i], "); if Risteys R10 has been updated, RISTEYS_FILES in 00_config.R must be checked again")
}
log_stop()
