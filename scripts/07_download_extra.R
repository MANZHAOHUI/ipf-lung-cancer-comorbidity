# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 07: download, checks and unpacking of additional data and reference files
#
# List in EXTRA_FILES of 00_config.R (31 files, about 71.1 GB; remote size of every file checked, the 6 GeoMx files and the two atlas files on 2026-11-13):
#   lung single-cell eQTL (Natri 2024, 51), independent single-cell replication cohort (Natri 2024, 25), Xenium spatial data (Vannan 2025, 45),
#   single-cell CRISPR knock-out calibration data (Papalexi 2021 THP-1 ECCITE-seq, 60), LDSC LD scores, LAVA block file and UK Biobank LD reference (56), NicheNet v2 prior (40),
#   CellTypist Human Lung Cell Atlas model (22), GeoMx regional transcriptomes (GSE305762 and GSE255174, 46),
#   two single-cell atlases (full Human Lung Cell Atlas 21.86 GB, extended lung cancer atlas 17.62 GB; for the atlas-level replication).
# The SMR 1.3.1 Windows archive downloaded manually by the user is also checked (md5) and unpacked to DIRS$tools/smr.
#
# Unpacking after download:
#   eur_w_ld_chr.tar.gz -> DIRS$tools/ldsc/eur_w_ld_chr/ (checks that LD scores of the 22 chromosomes and w_hm3.snplist are present)
#   GSE227136_RAW.tar   -> DIRS$raw/GSE227136/mtx/ (barcodes / features / matrix per library)
#   GSE250346_HE_annotations.tar.gz → DIRS$raw/GSE250346/HE_annotations/
#   lava-ukb-v1.1_chr*.zip -> DIRS$tools/lava/ukb/ (checks that .bcor and .info of the 23 chromosomes are present)
#   The Natri immune-cell LIMIX archive (11 GB) is not unpacked here: 51 extracts only the cell types needed; its file list is written to the log and a table first.
#
# Can run unattended; re-running after an interruption resumes; files with wrong size, unreadable gzip header or wrong md5 are not marked done.
# Output: DATA_ROOT/download_manifest_extra.csv; DIRS$tables/07_natri_limix_contents.csv
# Environment: Windows + RStudio; duration depends on the network (mostly the two large GEO files).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "07_download_extra"
log_start(SCRIPT_NAME)
source(file.path(PROJ_ROOT, "scripts", "00_download.R"))
suppressPackageStartupMessages(library(data.table))
say_config()

# ---------- SMR (downloaded manually by the user) ----------
say("=== SMR 1.3.1 for Windows ===")
if (!file.exists(SMR_ZIP)) stop("Missing ", SMR_ZIP, ". Open https://yanglab.westlake.edu.cn/software/smr/#Download in a browser, ",
                                "download smr-1.3.1-win-x86_64.zip and put it there")
got <- tolower(unname(tools::md5sum(SMR_ZIP)))
if (got != SMR_ZIP_MD5) stop("md5 of the SMR archive does not match: ", got, " (expected ", SMR_ZIP_MD5, "). Download it again")
smr_dir <- file.path(DIRS$tools, "smr")
if (!dir.exists(smr_dir)) dir.create(smr_dir, recursive = TRUE)
if (!dir.exists(smr_dir)) stop("Failed to create directory: ", smr_dir)
utils::unzip(SMR_ZIP, exdir = smr_dir)
exe <- list.files(smr_dir, pattern = "^smr.*\\.exe$", full.names = TRUE, recursive = TRUE)
if (length(exe) != 1L) stop("Found ", length(exe), " smr*.exe after unpacking, expected 1: ", smr_dir)
ver <- tryCatch(system2(exe, "--help", stdout = TRUE, stderr = TRUE), error = function(e) conditionMessage(e))
vline <- grep("version", ver, ignore.case = TRUE, value = TRUE)
say("  md5 match; executable ", exe)
say("  ", if (length(vline)) vline[1] else paste("no version line read; first two lines of --help output:", paste(head(ver, 2), collapse = " | ")))

# ---------- Download ----------
files <- EXTRA_FILES[, c("group", "url", "dest", "md5", "bytes")]
files$kind <- files$group
man <- plan_downloads(files)
chg <- which(!is.na(man$remote_bytes) & man$remote_bytes != EXTRA_FILES$bytes)
if (length(chg)) {
  for (i in chg) say(sprintf("  [note] remote size of %s (%s) differs from the checked record (%s)", basename(man$dest[i]),
                             format(man$remote_bytes[i], big.mark = ","), format(EXTRA_FILES$bytes[i], big.mark = ",")))
  stop("Remote files do not match the records checked in 00_config.R (upstream files have changed); check manually before continuing")
}
man <- run_downloads(man, file.path(DATA_ROOT, "download_manifest_extra.csv"))
if (any(!man$done)) stop("Files still not in place: ", sum(!man$done), "; re-run this script to resume")

# ---------- Unpacking ----------
say(""); say("=== Unpacking and checks ===")
untar_to <- function(tarfile, exdir) {
  if (!dir.exists(exdir)) dir.create(exdir, recursive = TRUE)
  if (!dir.exists(exdir)) stop("Failed to create directory: ", exdir)
  rc <- utils::untar(tarfile, exdir = exdir)
  if (!identical(rc, 0L) && !identical(rc, 0)) stop("Unpacking failed (return code ", rc, "): ", tarfile)
  list.files(exdir, recursive = TRUE)
}
dest_of <- function(pattern) { d <- EXTRA_FILES$dest[grepl(pattern, basename(EXTRA_FILES$dest))]; stopifnot(length(d) == 1L); d }

ld <- untar_to(dest_of("^eur_w_ld_chr"), file.path(DIRS$tools, "ldsc"))
need <- c(paste0("eur_w_ld_chr/", 1:22, ".l2.ldscore.gz"), "eur_w_ld_chr/w_hm3.snplist")
if (length(setdiff(need, ld))) stop("Files missing in the LD score directory: ", paste(setdiff(need, ld), collapse = ", "))
say("  LD scores: all 22 chromosomes and w_hm3.snplist present")

nm <- untar_to(dest_of("^GSE227136_RAW"), file.path(DIRS$raw, "GSE227136", "mtx"))
n_mtx <- sum(grepl("matrix\\.mtx\\.gz$", nm))
say(sprintf("  GSE227136: matrix.mtx.gz of %d libraries", n_mtx))
if (n_mtx < 100L) stop("Unexpected number of GSE227136 libraries: ", n_mtx)

he <- untar_to(dest_of("^GSE250346_HE_annotations"), file.path(DIRS$raw, "GSE250346", "HE_annotations"))
say(sprintf("  GSE250346 pathology annotations: %d files", length(he)))

ukb_dir <- file.path(DIRS$tools, "lava", "ukb")
for (z in EXTRA_FILES$dest[EXTRA_FILES$group == "LAVA_UKB"]) {
  have <- file.exists(file.path(ukb_dir, utils::unzip(z, list = TRUE)$Name))
  if (!all(have)) utils::unzip(z, exdir = ukb_dir)
}
need <- paste0("lava-ukb-v1.1_chr", rep(1:23, each = 2), c(".bcor", ".info"))
miss <- setdiff(need, list.files(ukb_dir))
if (length(miss)) stop("Files missing in the LAVA UK Biobank reference: ", paste(miss, collapse = ", "))
say("  LAVA UK Biobank LD reference: .bcor and .info of all 23 chromosomes present")

# Natri LIMIX archive: file list only (11 GB; extracted as needed in 51)
lim <- dest_of("limix_res_immune")
say("  Listing the files of ", basename(lim), " (needs one full read of the archive, about 5-15 minutes)")
lst <- utils::untar(lim, list = TRUE)
fwrite(data.table(file = lst), file.path(DIRS$tables, "07_natri_limix_contents.csv"))
say(sprintf("  %d entries in total; first 20:", length(lst)))
for (x in head(lst, 20)) say("    ", x)

say(""); say("All additional files in place and checked")
log_stop()
