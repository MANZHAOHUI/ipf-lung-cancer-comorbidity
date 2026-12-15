# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Shared download component: remote size query, aria2c/curl download, gzip and md5 checks, manifest output
#
# Usage (after 00_config.R and 00_logging.R):
#   source(file.path(PROJ_ROOT, "scripts", "00_download.R"))
#   man <- plan_downloads(files)       # files: data.frame(group, kind, url, dest, md5 = NA, bytes = NA)
#   man <- run_downloads(man, manifest_path)
#   bytes is the file size checked in advance and recorded in the configuration (optional). If the remote size query fails (DNS or connection failure),
#   files with a recorded size are checked and downloaded against the recorded size, noted in the log; files without one are still reported as "remote size unavailable".
#
# Back end: aria2c -c -x16 -s16 -k 20M (parameters tested on the analysis machine); falls back to curl if aria2c is absent.
# Three checks after each file: local size = expected size (remote size; the recorded size if the query failed); gzip header readable (.gz only);
# md5 compared if given. A file is marked done only if all three pass.
# ==============================================================

ARIA <- Sys.which("aria2c")
CURL <- Sys.which("curl")
if (!nzchar(ARIA) && !nzchar(CURL)) stop("Neither aria2c nor curl.exe was found; install aria2c or check PATH")
DL_BACKEND <- if (nzchar(ARIA)) "aria2c" else "curl"

human <- function(b) {
  if (is.na(b)) return("unknown")
  u <- c("B", "KB", "MB", "GB", "TB"); i <- 1
  while (b >= 1024 && i < length(u)) { b <- b / 1024; i <- i + 1 }
  sprintf("%.1f %s", b, u[i])
}

remote_size <- function(u) {
  if (!nzchar(CURL)) return(NA_real_)
  out <- tryCatch(system2(CURL, c("-sIL", "--retry", "3", "--connect-timeout", "30", shQuote(u)),
                          stdout = TRUE, stderr = FALSE), error = function(e) character(0))
  out <- tolower(out)
  st <- grep("^http/[0-9.]+ +[0-9]{3}", out, value = TRUE)             # last status line after following redirects
  if (!length(st) || !grepl("^http/[0-9.]+ +2[0-9]{2}", st[length(st)])) return(NA_real_)   # sizes from non-2xx responses (proxy or error pages) are not trusted
  cl <- grep("^content-length:", out, value = TRUE)
  if (!length(cl)) return(NA_real_)
  as.numeric(trimws(sub("^content-length:", "", cl[length(cl)])))
}

gz_ok <- function(path) {
  if (!grepl("\\.gz$", path)) return(TRUE)
  tryCatch({
    con <- gzfile(path, "rb"); on.exit(close(con), add = TRUE)
    length(readBin(con, "raw", n = 1024L)) > 0
  }, error = function(e) FALSE, warning = function(w) FALSE)
}

fetch_one <- function(u, dest) {
  d <- dirname(dest)
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Failed to create directory: ", d)
  if (DL_BACKEND == "aria2c") {
    system2(ARIA, c("-c", "-x", "16", "-s", "16", "-k", "20M",
                    "--max-connection-per-server=16",
                    "--max-tries=0", "--retry-wait=10",
                    "--connect-timeout=60", "--timeout=120",
                    "--file-allocation=none", "--summary-interval=60",
                    "-d", shQuote(d), "-o", shQuote(basename(dest)), shQuote(u)))
  } else {
    system2(CURL, c("-L", "-C", "-", "--retry", "50", "--retry-delay", "10",
                    "--speed-limit", "1000", "--speed-time", "180",
                    "--connect-timeout", "60", "-o", shQuote(dest), shQuote(u)))
  }
}

# Step 1: query remote sizes and write the manifest (no download)
plan_downloads <- function(files) {
  stopifnot(all(c("group", "kind", "url", "dest") %in% names(files)))
  if (is.null(files$md5)) files$md5 <- NA_character_
  if (is.null(files$bytes)) files$bytes <- NA_real_
  say(""); say("=== Querying remote sizes ===")
  files$remote_bytes <- NA_real_; files$expect_bytes <- NA_real_; files$local_bytes <- 0; files$done <- FALSE
  for (i in seq_len(nrow(files))) {
    sz <- remote_size(files$url[i])
    lb <- if (file.exists(files$dest[i])) file.size(files$dest[i]) else 0
    ex <- if (!is.na(sz)) sz else files$bytes[i]            # falls back to the size recorded in the configuration if the remote query failed
    files$remote_bytes[i] <- sz; files$expect_bytes[i] <- ex; files$local_bytes[i] <- lb
    files$done[i] <- !is.na(ex) && lb == ex && gz_ok(files$dest[i]) &&
      (is.na(files$md5[i]) || tolower(unname(tools::md5sum(files$dest[i]))) == tolower(files$md5[i]))
    note <- if (is.na(ex)) "  [note] remote size unavailable, check the URL first" else
      paste0(if (is.na(sz)) "  [remote query failed, checked against the recorded size]" else "", if (files$done[i]) "  in place" else "")
    say(sprintf("  %-12s %-8s %-58s %10s%s", files$group[i], files$kind[i],
                substr(basename(files$dest[i]), 1, 58), human(ex), note))
    Sys.sleep(0.3)
  }
  todo <- files[!files$done, ]
  say(""); say("  Files ", nrow(files), ", to download ", nrow(todo),
               ", total size to download ", human(sum(todo$expect_bytes, na.rm = TRUE)))
  files
}

# Step 2: download, check and update the manifest
run_downloads <- function(man, manifest_path) {
  write.csv(man, manifest_path, row.names = FALSE)
  todo <- man[!man$done & !is.na(man$expect_bytes), ]
  todo <- todo[order(todo$expect_bytes), ]
  say(""); say("=== Downloading (small files first), back end ", DL_BACKEND, " ===")
  for (i in seq_len(nrow(todo))) {
    r <- todo[i, ]
    say(sprintf("[%d/%d] %s  %s", i, nrow(todo), basename(r$dest), human(r$expect_bytes)))
    t0 <- Sys.time()
    fetch_one(r$url, r$dest)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    if (!file.exists(r$dest)) { say("  [failed] file does not exist: ", r$dest); next }
    lb <- file.size(r$dest)
    ok_size <- lb == r$expect_bytes
    ok_gz <- gz_ok(r$dest)
    ok_md5 <- TRUE; md5_txt <- "not checked"
    if (!is.na(r$md5)) {
      got <- tolower(unname(tools::md5sum(r$dest)))
      ok_md5 <- got == tolower(r$md5)
      md5_txt <- if (ok_md5) "match" else paste0("mismatch (local ", got, ")")
    }
    say(sprintf("  local %s  time %.1f min  size %s  gzip %s  md5 %s", human(lb), el,
                if (ok_size) "match" else paste0("mismatch (expected ", human(r$expect_bytes), ")"),
                if (ok_gz) "readable" else "corrupt", md5_txt))
    j <- which(man$dest == r$dest)
    man$local_bytes[j] <- lb
    man$done[j] <- ok_size && ok_gz && ok_md5
    write.csv(man, manifest_path, row.names = FALSE)
  }
  say(""); say("=== Summary ===")
  for (g in unique(man$group)) {
    m <- man[man$group == g, ]
    say(sprintf("  %-12s: %d/%d files in place, %s in total", g, sum(m$done), nrow(m), human(sum(m$local_bytes))))
  }
  bad <- man[!man$done, ]
  if (nrow(bad)) {
    say("  [note] the following files are not in place; re-running this script resumes the download:")
    for (j in seq_len(nrow(bad))) say("    ", bad$group[j], " / ", basename(bad$dest[j]))
  } else {
    say("  All files in place")
  }
  man
}
