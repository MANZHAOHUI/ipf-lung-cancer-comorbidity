# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 03: download of GWAS summary statistics (GWAS Catalog FTP, no registration)
#
# Content (lists in GWAS_SETS and EXPOSURE_SETS of 00_config.R; file names checked one by one):
#   IPF: Allen 2022 (EUR), GBMI East Asian subset, GBMI all, GBMI European subset
#   Lung cancer: McKay 2017 (EUR overall and LUAD, LUSC, SCLC, never-smoker stratum), Byun 2022 (multi-ancestry), Sakaue 2021 BBJ (EAS)
#   Exposures: GSCAN 2019 smoking initiation and cigarettes per day; Codd 2021 leukocyte telomere length (figshare, not GWAS Catalog)
# Where a directory has md5sum.txt it is fetched and used to check the data file; -meta.yaml is fetched for provenance.
#
# Location: DATA_ROOT/gwas/<GCST>/; manifest DATA_ROOT/download_manifest_gwas.csv
# Environment: Windows + RStudio (project RStudio project). Can run unattended; re-running after an interruption resumes;
# files already downloaded that pass the size and md5 checks are skipped (the md5 check of large files takes a few minutes).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "03_download_gwas"
log_start(SCRIPT_NAME)
source(file.path(PROJ_ROOT, "scripts", "00_download.R"))

DO_DOWNLOAD <- TRUE      # set to FALSE first to see only the list and remote sizes, then back to TRUE
say_config()

# ---------- Assembling the list ----------
sets <- rbind(
  data.frame(group = GWAS_SETS$gcst, label = paste(GWAS_SETS$trait, GWAS_SETS$ancestry),
             dir = GWAS_SETS$dir, file = GWAS_SETS$file, url = NA_character_, stringsAsFactors = FALSE),
  data.frame(group = EXPOSURE_SETS$gcst, label = EXPOSURE_SETS$trait,
             dir = EXPOSURE_SETS$dir, file = EXPOSURE_SETS$file, url = EXPOSURE_SETS$url, stringsAsFactors = FALSE)
)

# md5sum.txt and meta.yaml are small; fetched directly with curl (not aria2c); NA if unavailable
fetch_small <- function(u, dest) {
  if (file.exists(dest) && file.size(dest) > 0) return(TRUE)
  if (!dir.exists(dirname(dest))) dir.create(dirname(dest), recursive = TRUE)
  if (!dir.exists(dirname(dest))) stop("Failed to create directory: ", dirname(dest))
  st <- tryCatch(system2(CURL, c("-sSfL", "--retry", "3", "--connect-timeout", "30",
                                 "-o", shQuote(dest), shQuote(u)), stdout = FALSE, stderr = FALSE),
                 error = function(e) 1L)
  file.exists(dest) && file.size(dest) > 0
}
read_md5_for <- function(md5_path, fname) {
  if (!file.exists(md5_path)) return(NA_character_)
  ln <- readLines(md5_path, warn = FALSE)
  hit <- ln[grepl(fname, ln, fixed = TRUE)]
  if (!length(hit)) return(NA_character_)
  # some md5sum.txt files list only the file name without hash (GCST90018655 does); NA is returned instead of an error
  m <- regmatches(hit[1], regexpr("[0-9a-fA-F]{32}", hit[1]))
  if (!length(m)) return(NA_character_)
  tolower(m)
}

say(""); say("=== Fetching md5sum.txt and meta.yaml ===")
rows <- list()
for (i in seq_len(nrow(sets))) {
  g <- sets$group[i]
  d <- file.path(DIRS$gwas, g)
  # data not in the GWAS Catalog (full URL in the url column): no md5sum.txt or meta.yaml
  if (!is.na(sets$url[i])) {
    say(sprintf("  %-13s %-22s not a GWAS Catalog file, downloaded directly: %s", g, sets$label[i], sets$url[i]))
    rows[[i]] <- data.frame(group = g, kind = sets$label[i], url = sets$url[i],
                            dest = file.path(d, sets$file[i]), md5 = NA_character_, stringsAsFactors = FALSE)
    next
  }
  base <- paste0(GWAS_FTP, "/", sets$dir[i], "/")
  ok_md5 <- fetch_small(paste0(base, "md5sum.txt"), file.path(d, "md5sum.txt"))
  meta <- paste0(sets$file[i], "-meta.yaml")
  ok_meta <- fetch_small(paste0(base, meta), file.path(d, meta))
  md5 <- if (ok_md5) read_md5_for(file.path(d, "md5sum.txt"), sets$file[i]) else NA_character_
  say(sprintf("  %-13s %-22s md5sum.txt %s   meta.yaml %s   md5 %s", g, sets$label[i],
              if (ok_md5) "yes" else "no", if (ok_meta) "yes" else "no",
              if (is.na(md5)) "not provided" else md5))
  rows[[i]] <- data.frame(group = g, kind = sets$label[i], url = paste0(base, sets$file[i]),
                          dest = file.path(d, sets$file[i]), md5 = md5, stringsAsFactors = FALSE)
}
files <- do.call(rbind, rows)

man <- plan_downloads(files)
MANIFEST <- file.path(DATA_ROOT, "download_manifest_gwas.csv")
if (!DO_DOWNLOAD) {
  write.csv(man, MANIFEST, row.names = FALSE)
  say(""); say("DO_DOWNLOAD = FALSE: list only, no download. Set it to TRUE and re-run once checked.")
} else {
  man <- run_downloads(man, MANIFEST)
  ltl <- man[man$group == "Codd2021_LTL", ]
  if (nrow(ltl) && !ltl$done && !file.exists(ltl$dest)) {
    say(""); say("  [note] the telomere length GWAS (figshare) could not be downloaded automatically. Open ", LTL_PAGE,
                 " in a browser, click Download to get UKB_telomere_gwas_summarystats.tsv.gz (438.5 MB), put it in ",
                 dirname(ltl$dest), ", then run 50_gwas_prep.R (50 reads the whole file and stops there if it is incomplete)")
  } else if (nrow(ltl) && !ltl$done) {
    say(""); say("  [note] the telomere length GWAS is present locally (", human(file.size(ltl$dest)), "), but figshare gives no size to check against; ",
                 "completeness is checked when 50_gwas_prep.R reads the whole file")
  }
  # after download, the header of every file is inspected to confirm the column names are recognised by later scripts
  say(""); say("=== Header check ===")
  first_line <- function(path) {
    con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con), add = TRUE)
    readLines(con, n = 1L, warn = FALSE)
  }
  for (i in seq_len(nrow(man))) {
    if (!man$done[i]) next
    hdr <- tryCatch(first_line(man$dest[i]),
                    error = function(e) paste("read failed:", conditionMessage(e)))
    say("  ", man$group[i], ": ", substr(hdr, 1, 160))
  }
}
log_stop()
