# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 06: RNA-seq counts, clinical and survival tables and array probe annotation for the bulk validation layer
#
# Content (list and check records in BULK_FILES of 00_config.R):
#   GSE150910   lung tissue RNA-seq gene counts + phenotypes (IPF 103, chronic hypersensitivity pneumonitis 82, control 103)
#   TCGA        STAR counts, survival and clinical tables of LUAD and LUSC (UCSC Xena GDC Hub), GENCODE v36 probe map
#   GPL         annot.gz of GPL570, GPL6244, GPL6480; full platform data table of GPL14550 (acc.cgi text)
# The array series matrices themselves were downloaded by 04.
#
# Checks: local size = size recorded in 00_config.R (also compared with the remote size queried before download), gzip readable;
#       GPL14550 has no remote size; checked that the first line is "^PLATFORM = GPL14550", header and footer markers are present, and there are at least 40,000 data rows.
# Location: DATA_ROOT/raw/<GSE150910|TCGA|GPL>/
# Manifest: DATA_ROOT/download_manifest_bulk.csv
# Environment: Windows + RStudio (project RStudio project). About 300 MB; re-running after an interruption resumes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "06_download_bulk"
log_start(SCRIPT_NAME)
source(file.path(PROJ_ROOT, "scripts", "00_download.R"))
say_config()

# ---------- (1) Files with a remote size: shared download component ----------
files <- BULK_FILES[, c("group", "kind", "url", "dest")]
files$md5 <- NA_character_
man <- plan_downloads(files)
chg <- which(!is.na(man$remote_bytes) & man$remote_bytes != BULK_FILES$bytes)
if (length(chg)) {
  for (i in chg) say(sprintf("  [note] remote size of %s (%s) differs from the checked record (%s): the upstream file has changed, its format must be checked again",
                             basename(man$dest[i]), format(man$remote_bytes[i], big.mark = ","),
                             format(BULK_FILES$bytes[i], big.mark = ",")))
  stop("Remote files do not match the records checked in 00_config.R; check manually before continuing")
}
man <- run_downloads(man, file.path(DATA_ROOT, "download_manifest_bulk.csv"))

# ---------- (2) Full platform data table of GPL14550 ----------
check_gpl14550 <- function(path) {
  if (!file.exists(path)) return("file does not exist")
  x <- readLines(path, warn = FALSE)
  b <- grep("^!platform_table_begin", x); e <- grep("^!platform_table_end", x)
  if (!identical(x[1], "^PLATFORM = GPL14550")) return("first line is not ^PLATFORM = GPL14550 (probably a web or verification page)")
  if (length(b) != 1L || length(e) != 1L) return("header or footer marker missing (incomplete download)")
  if (!grepl("^ID\tSPOT_ID\t", x[b + 1L])) return("header column names do not match")
  if (e - b - 2L < 40000L) return(sprintf("only %d data rows", e - b - 2L))
  "ok"
}
say(""); say("=== GPL14550 platform data table ===")
st <- check_gpl14550(GPL14550_FILE)
if (st != "ok") {
  say("  Local status: ", st, "; starting download")
  d <- dirname(GPL14550_FILE)
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Failed to create directory: ", d)
  rc <- system2(CURL, c("-L", "--retry", "5", "--retry-delay", "10", "--connect-timeout", "60",
                        "--max-time", "1800", "-o", shQuote(GPL14550_FILE), shQuote(GPL14550_URL)))
  if (rc != 0) stop("curl returned ", rc, "; GPL14550 download failed; re-run this script")
  st <- check_gpl14550(GPL14550_FILE)
  if (st != "ok") stop("Check of the GPL14550 data table failed: ", st,
                       ". If NCBI returned a browser verification page, open ", GPL14550_URL,
                       " in a browser and save it as ", GPL14550_FILE)
}
say(sprintf("  %s passed the checks (%s bytes)", basename(GPL14550_FILE), format(file.size(GPL14550_FILE), big.mark = ",")))

bad <- man[!man$done, ]
if (nrow(bad)) stop("Files still not in place: ", nrow(bad), "; re-run this script to resume")
say(""); say("All bulk validation files in place")
log_stop()
