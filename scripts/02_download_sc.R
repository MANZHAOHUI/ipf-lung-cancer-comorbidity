# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 02: download of the three single-cell data sets (GEO supplementary files, processed matrices)
#
# Choice of files (checked one by one on the GEO pages on 2026-10-13):
#   GSE136831 (Adams 2020, IPF cell atlas, 78 samples)
#     RawCounts_Sparse.mtx.gz 2.0 GB + gene table + cell barcodes + sample/cell type metadata
#     GSE136831_RAW.tar is not downloaded (16.4 GB, RDS per sample, duplicates the sparse matrix)
#   GSE135893 (Habermann 2020, PF 20 + control 10, 114,000 cells)
#     matrix.mtx.gz 1.0 GB + barcodes + genes + IPF_metadata.csv.gz
#     ILD_annotated_fullsize.rds.gz is not downloaded (20.9 GB, with normalisation and dimension reduction, which we do ourselves)
#   GSE131907 (Kim 2020, LUAD 58 samples, 208,000 cells)
#     raw_UMI_matrix.rds.gz (native R object, fastest to read) + cell_annotation + Feature_Summary.xlsx
#     normalized_log2TPM is not downloaded (2.9 GB; we normalise from the raw UMI)
#
# Location: DATA_ROOT/raw/<GSE>/, with DATA_ROOT/download_manifest_sc.csv
# Back end: aria2c -c -x16 -s16 -k 20M (tested parameters); falls back to curl if aria2c is absent.
# Can run unattended; re-running after an interruption resumes; each file is checked for gzip header and size.
#
# Environment: Windows + RStudio
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "02_download_sc"
log_start(SCRIPT_NAME)

DO_DOWNLOAD <- TRUE      # set to FALSE first to see only the list and remote sizes, then back to TRUE

ARIA <- Sys.which("aria2c")
CURL <- Sys.which("curl")
if (!nzchar(ARIA) && !nzchar(CURL)) stop("Neither aria2c nor curl.exe was found; install aria2c or check PATH")
BACKEND <- if (nzchar(ARIA)) "aria2c" else "curl"
say("Download back end: ", BACKEND, "  (", if (BACKEND == "aria2c") ARIA else CURL, ")")
say_config()

human <- function(b) {
  if (is.na(b)) return("unknown")
  u <- c("B", "KB", "MB", "GB", "TB"); i <- 1
  while (b >= 1024 && i < length(u)) { b <- b / 1024; i <- i + 1 }
  sprintf("%.1f %s", b, u[i])
}

# ---------- List of files (names copied verbatim from the GEO pages; do not edit by hand) ----------
FILES <- data.frame(rbind(
  c("GSE136831", "IPF",  "meta",   "GSE136831_AllCells.GeneIDs.txt.gz"),
  c("GSE136831", "IPF",  "meta",   "GSE136831_AllCells.cellBarcodes.txt.gz"),
  c("GSE136831", "IPF",  "meta",   "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz"),
  c("GSE136831", "IPF",  "matrix", "GSE136831_RawCounts_Sparse.mtx.gz"),
  c("GSE135893", "IPF",  "meta",   "GSE135893_barcodes.tsv.gz"),
  c("GSE135893", "IPF",  "meta",   "GSE135893_genes.tsv.gz"),
  c("GSE135893", "IPF",  "meta",   "GSE135893_IPF_metadata.csv.gz"),
  c("GSE135893", "IPF",  "meta",   "GSE135893_readme_for_ILD_annotated_fullsize.rds.txt"),
  c("GSE135893", "IPF",  "matrix", "GSE135893_matrix.mtx.gz"),
  c("GSE131907", "LUAD", "meta",   "GSE131907_Lung_Cancer_Feature_Summary.xlsx"),
  c("GSE131907", "LUAD", "meta",   "GSE131907_Lung_Cancer_cell_annotation.txt.gz"),
  c("GSE131907", "LUAD", "matrix", "GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz")
), stringsAsFactors = FALSE)
names(FILES) <- c("gse", "disease", "kind", "file")
MIN_MATRIX_MB <- 100     # an expression matrix cannot be smaller than this; a smaller file is a wrong download

geo_url <- function(gse, fname) {
  stub <- sub("[0-9]{3}$", "nnn", gse)
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/suppl/%s", stub, gse, fname)
}
remote_size <- function(u) {
  if (!nzchar(CURL)) return(NA_real_)
  out <- tryCatch(system2(CURL, c("-sIL", "--retry", "3", shQuote(u)),
                          stdout = TRUE, stderr = FALSE), error = function(e) character(0))
  cl <- grep("^content-length:", tolower(out), value = TRUE)
  if (!length(cl)) return(NA_real_)
  as.numeric(trimws(sub("^content-length:", "", tolower(cl[length(cl)]))))
}

# ---------- Part 1: list and remote sizes ----------
say("")
say("=== Querying remote sizes ===")
rows <- list(); flagged <- character(0)
for (i in seq_len(nrow(FILES))) {
  gse <- FILES$gse[i]; f <- FILES$file[i]
  d <- file.path(DIRS$raw, gse)
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Failed to create directory: ", d)
  u <- geo_url(gse, f)
  sz <- remote_size(u)
  dest <- file.path(d, f)
  local <- if (file.exists(dest)) file.size(dest) else 0
  warn <- ""
  if (is.na(sz)) {
    warn <- "  [note] remote size unavailable (wrong file name or network problem)"
    flagged <- c(flagged, paste0(gse, " / ", f))
  } else if (FILES$kind[i] == "matrix" && sz < MIN_MATRIX_MB * 1024^2) {
    warn <- "  [failed] expression matrix too small, file name may be wrong"
    flagged <- c(flagged, paste0(gse, " / ", f))
  }
  say(sprintf("  %-9s %-6s %-60s %10s%s", gse, FILES$kind[i], f, human(sz), warn))
  rows[[length(rows) + 1]] <- data.frame(
    gse = gse, disease = FILES$disease[i], kind = FILES$kind[i], file = f,
    url = u, dest = dest, remote_bytes = sz, local_bytes = local,
    done = !is.na(sz) && local == sz, stringsAsFactors = FALSE)
  Sys.sleep(0.3)
}
man <- do.call(rbind, rows)
write.csv(man, file.path(DATA_ROOT, "download_manifest_sc.csv"), row.names = FALSE)
todo <- man[!man$done, ]
say("")
say("  Files ", nrow(man), ", to download ", nrow(todo),
    ", total size to download ", human(sum(todo$remote_bytes, na.rm = TRUE)))
if (length(flagged)) {
  say("  [note] check the names of the following files before downloading:")
  for (x in flagged) say("    ", x)
}

# ---------- Part 2: download ----------
gz_ok <- function(path) {
  if (!grepl("\\.gz$", path)) return(TRUE)
  tryCatch({
    con <- gzfile(path, "rb"); on.exit(close(con), add = TRUE)
    length(readBin(con, "raw", n = 1024L)) > 0
  }, error = function(e) FALSE, warning = function(w) FALSE)
}
fetch_one <- function(u, dest) {
  if (BACKEND == "aria2c") {
    system2(ARIA, c("-c", "-x", "16", "-s", "16", "-k", "20M",
                    "--max-connection-per-server=16",
                    "--max-tries=0", "--retry-wait=10",
                    "--connect-timeout=60", "--timeout=120",
                    "--file-allocation=none", "--summary-interval=30",
                    "-d", shQuote(dirname(dest)),
                    "-o", shQuote(basename(dest)), shQuote(u)))
  } else {
    system2(CURL, c("-L", "-C", "-", "--retry", "50", "--retry-delay", "10",
                    "--speed-limit", "1000", "--speed-time", "180",
                    "--connect-timeout", "60",
                    "-o", shQuote(dest), shQuote(u)))
  }
}

if (!DO_DOWNLOAD) {
  say("")
  say("DO_DOWNLOAD = FALSE: list only, no download. Set it to TRUE and re-run once checked.")
} else {
  say("")
  say("=== Downloading (small files first) ===")
  todo <- todo[order(todo$remote_bytes), ]
  for (i in seq_len(nrow(todo))) {
    r <- todo[i, ]
    say(sprintf("[%d/%d] %s  %s", i, nrow(todo), r$file, human(r$remote_bytes)))
    t0 <- Sys.time()
    fetch_one(r$url, r$dest)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    if (!file.exists(r$dest)) {
      say("  [failed] file does not exist: ", r$dest); next
    }
    lb <- file.size(r$dest)
    ok_size <- is.na(r$remote_bytes) || lb == r$remote_bytes
    ok_gz <- gz_ok(r$dest)
    say(sprintf("  local %s  time %.1f min  size %s  gzip %s",
                human(lb), el,
                if (ok_size) "match" else paste0("mismatch (remote ", human(r$remote_bytes), ")"),
                if (ok_gz) "readable" else "corrupt"))
    man$local_bytes[man$dest == r$dest] <- lb
    man$done[man$dest == r$dest] <- ok_size && ok_gz
  }
  write.csv(man, file.path(DATA_ROOT, "download_manifest_sc.csv"), row.names = FALSE)
  say("")
  say("=== Summary ===")
  for (g in unique(man$gse)) {
    m <- man[man$gse == g, ]
    say(sprintf("  %s: %d/%d files in place, %s in total", g, sum(m$done), nrow(m),
                human(sum(m$local_bytes))))
  }
  bad <- man[!man$done, ]
  if (nrow(bad)) {
    say("  [note] the following files are not in place; re-running this script resumes the download:")
    for (j in seq_len(nrow(bad))) say("    ", bad$gse[j], " / ", bad$file[j])
  } else {
    say("  All files in place")
  }
}
log_stop()
