# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 05: LD reference panels and PLINK 1.9 for Mendelian randomisation
#
# Clumping of instruments needs an LD reference matching the GWAS population:
#   PLINK files of the European (EUR, 503 individuals) and East Asian (EAS, 504) samples of 1000 Genomes phase 3,
#   from the MRC-IEU version 1kg.v3.tgz (the local reference named in the ieugwasr / TwoSampleMR documentation;
#   INDELs removed, SNPs with MAF > 0.01 in that population only; GRCh37; rsIDs).
#   The archive contains the five super-populations; only EUR and EAS are extracted here.
# PLINK 1.9 for Windows (official cog-genomics S3 bucket).
# URLs and sizes are in 00_config.R (LDREF_URL, PLINK_URL), all checked.
#
# Output: DATA_ROOT/tools/ldref/{EUR,EAS}.{bed,bim,fam}, DATA_ROOT/tools/plink/plink.exe
#       manifest DATA_ROOT/download_manifest_ldref.csv
# Environment: Windows + RStudio (project RStudio project); download about 1.5 GB, extraction about 5-10 minutes. Re-running after an interruption resumes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "05_download_ldref"
log_start(SCRIPT_NAME)
source(file.path(PROJ_ROOT, "scripts", "00_download.R"))
say_config()

dl_dir <- file.path(DATA_ROOT, "tools", "downloads")
files <- data.frame(group = c("LDREF", "PLINK"), kind = c("1kg.v3", "plink1.9"),
                    url = c(LDREF_URL, PLINK_URL),
                    dest = file.path(dl_dir, basename(c(LDREF_URL, PLINK_URL))),
                    md5 = NA_character_, stringsAsFactors = FALSE)
man <- plan_downloads(files)
# If the remote size differs from the value checked in 00_config, the file has been replaced: stop and check rather than accept it silently
exp_bytes <- c(LDREF_BYTES, PLINK_BYTES)
bad <- !is.na(man$remote_bytes) & man$remote_bytes != exp_bytes
if (any(bad)) stop("Remote file size differs from the value checked in 00_config.R: ", paste(man$url[bad], collapse = "; "),
                   ". Check whether the file has been updated")
if (any(is.na(man$remote_bytes))) stop("Remote size unavailable (network or URL problem): ", paste(man$url[is.na(man$remote_bytes)], collapse = "; "))
man <- run_downloads(man, file.path(DATA_ROOT, "download_manifest_ldref.csv"))
if (!all(man$done)) stop("Download incomplete; re-running this script resumes it")

# ---------- PLINK ----------
say(""); say("=== Extracting PLINK ===")
plink_dir <- dirname(PLINK_EXE)
if (!dir.exists(plink_dir)) dir.create(plink_dir, recursive = TRUE)
if (!dir.exists(plink_dir)) stop("Failed to create directory: ", plink_dir)
if (!file.exists(PLINK_EXE)) {
  zf <- man$dest[man$group == "PLINK"]
  inside <- utils::unzip(zf, list = TRUE)$Name
  hit <- inside[basename(inside) == "plink.exe"]
  if (length(hit) != 1L) stop("No unique plink.exe in the archive: ", paste(inside, collapse = ", "))
  utils::unzip(zf, files = hit, exdir = plink_dir, junkpaths = TRUE)
}
if (!file.exists(PLINK_EXE)) stop("Extraction of plink.exe failed: ", PLINK_EXE)
ver <- system2(PLINK_EXE, "--version", stdout = TRUE, stderr = TRUE)
say("  ", PLINK_EXE, ": ", paste(ver, collapse = " "))
if (!any(grepl("PLINK v1\\.9", ver))) stop("plink.exe cannot run or has the wrong version")

# ---------- LD reference ----------
say(""); say("=== Extracting EUR and EAS ===")
if (!dir.exists(LDREF_DIR)) dir.create(LDREF_DIR, recursive = TRUE)
if (!dir.exists(LDREF_DIR)) stop("Failed to create directory: ", LDREF_DIR)
want <- as.vector(outer(c("EUR", "EAS"), c("bed", "bim", "fam"), paste, sep = "."))
if (!all(file.exists(file.path(LDREF_DIR, want)))) {
  tgz <- man$dest[man$group == "LDREF"]
  say("  Listing the archive contents (needs one full read, about 1-3 minutes)")
  inside <- utils::untar(tgz, list = TRUE)
  hit <- inside[basename(inside) %in% want]
  if (!setequal(basename(hit), want) || anyDuplicated(basename(hit)))
    stop("No unique EUR/EAS bed/bim/fam found in the archive: ", paste(head(inside, 30), collapse = ", "))
  say("  Extracting: ", paste(hit, collapse = ", "))
  tmp <- file.path(LDREF_DIR, "_untar")
  utils::untar(tgz, files = hit, exdir = tmp)
  for (h in hit) {
    ok <- file.rename(file.path(tmp, h), file.path(LDREF_DIR, basename(h)))
    if (!ok) stop("Move failed: ", file.path(tmp, h))
  }
  unlink(tmp, recursive = TRUE)
}
for (pop in c("EUR", "EAS")) {
  n_snp <- length(readLines(file.path(LDREF_DIR, paste0(pop, ".bim"))))
  n_ind <- length(readLines(file.path(LDREF_DIR, paste0(pop, ".fam"))))
  bed_b <- file.size(file.path(LDREF_DIR, paste0(pop, ".bed")))
  # PLINK bed: 3-byte header + ceiling(individuals/4) bytes per SNP; used to check that the three files match and extraction is complete
  exp_b <- 3 + n_snp * ceiling(n_ind / 4)
  say(sprintf("  %s: %s SNPs, %d individuals, bed %s bytes (expected %s)", pop, format(n_snp, big.mark = ","), n_ind,
              format(bed_b, big.mark = ","), format(exp_b, big.mark = ",")))
  if (bed_b != exp_b) stop(pop, ".bed size does not match bim/fam; the files may be incomplete")
}
say(""); say("LD reference directory: ", LDREF_DIR)
log_stop()
