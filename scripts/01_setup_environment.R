# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 01: set up and verify the R analysis environment
#
# Installs only the packages actually called by the scripts (list checked against every library / requireNamespace / pkg:: in all scripts),
# and only if missing; afterwards runs minimal functionality tests of key packages and checks external programs and the Python environment.
# Ends with a list of what succeeded, what failed and which step a failure affects.
#
# Dependencies by step:
#   10    registry associations          data.table, ggrepel
#   20-24 single cell                    Seurat(v5), BPCells, harmony, scDblFinder, uwot, igraph, speckle, miloR, UCell, edgeR
#   25    independent cohort             CellTypist (Python), scDblFinder, UCell
#   26    cross-study meta-analysis of integrated atlases  BPCells, CellTypist (Python, model of 25), metafor
#   27    macrophage signatures in the atlases  BPCells, edgeR, limma (voom)
#   29-31 Bayesian deconvolution and outcomes  InstaPrism, survival
#   45    spatial validation             SeuratObject (with Seurat), RANN
#   40    cell-cell communication        multinichenetr, nichenetr (MultiNicheNet 2.x)
#   50-57 genetic causal inference       duckdb, rtracklayer, MendelianRandomization, MRPRESSO, R2jags (needs JAGS), coda,
#                                        coloc >= 5.2, susieR, GenomicSEM, LAVA; SMR and PLINK are standalone executables (05, 07)
#   60-61 in-silico perturbation         scTenifoldKnk >= 2.0.0, edgeR; Geneformer V2-104M in the Python environment
#   plotting                             ggplot2, ragg, patchwork, ggrastr, ggrepel, scales
#
# External programs: JAGS 4.3.x (needed by R2jags; Windows installer at https://sourceforge.net/projects/mcmc-jags/files/JAGS/4.x/Windows/ ,
#   default installation path); PLINK 1.9 (downloaded by 05); SMR 1.3.1 (downloaded by the user in a browser, checked and unpacked by 07).
# Environment: Windows 11 + RStudio (RStudio project with renv), R 4.4.x
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
log_start("01_setup_environment")

# Bioconductor: 3.20 for R 4.4. BiocManager is not used; the 3.20 repository URLs are written into repos, and install.packages resolves
# CRAN and Bioconductor dependencies together. Reason: before installing, BiocManager reads config.yaml from bioconductor.org to validate the version; when that domain
# cannot be resolved it reports "version map cannot be validated" and no Bioconductor package installs; the Westlake mirror has no config.yaml (404)
# but has the 3.20 package index and Windows binaries (checked 2026-11-03: speckle 1.6.0, miloR 2.2.0, UCell 2.10.1); the Tsinghua mirror has no 3.20.
# R_BIOC_VERSION makes remotes::install_github use 3.20 as well when resolving Bioconductor dependencies of GitHub packages (otherwise it guesses
# 3.18 from its built-in table; in an earlier run no 3.18 index could be fetched and dependencies of multinichenetr such as muscat and scater were missing).
BIOC_VERSION <- "3.20"
bioc_repos <- function(mirror) {
  b <- file.path(mirror, "packages", BIOC_VERSION)
  c(BioCsoft = file.path(b, "bioc"), BioCann = file.path(b, "data", "annotation"), BioCexp = file.path(b, "data", "experiment"))
}
CRAN_REPO <- c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
options(repos = c(CRAN_REPO, bioc_repos("https://mirrors.westlake.edu.cn/bioconductor")),
        BioC_mirror = "https://mirrors.westlake.edu.cn/bioconductor", timeout = 1800)
Sys.setenv(R_BIOC_VERSION = BIOC_VERSION)

have <- function(p) requireNamespace(p, quietly = TRUE)
results <- data.frame(pkg = character(0), source = character(0), ok = logical(0), version = character(0),
                      step = character(0), stringsAsFactors = FALSE)
record <- function(p, src, step) {
  ok <- have(p)
  v <- if (ok) as.character(packageVersion(p)) else NA_character_
  results <<- rbind(results, data.frame(pkg = p, source = src, ok = ok, version = v, step = step, stringsAsFactors = FALSE))
  say(sprintf("  [%s] %-24s %-10s %s", if (ok) "OK" else "FAILED", p, if (ok) v else "", step))
}

if (!have("remotes")) install.packages("remotes")

cran <- list(
  "data.table" = "general", "Matrix" = "general", "igraph" = "general", "dplyr" = "general", "tibble" = "general", "arrow" = "21b/24",
  "Seurat" = "20–24", "harmony" = "21", "uwot" = "21/21b", "survival" = "31",
  "duckdb" = "50–57", "DBI" = "50–57", "MendelianRandomization" = "52–54", "coda" = "55", "R2jags" = "55",
  "coloc" = "51", "susieR" = "51", "RANN" = "45", "jsonlite" = "46", "metafor" = "26", "R.utils" = "25/26",
  "ggplot2" = "plotting", "ragg" = "plotting", "systemfonts" = "plotting", "patchwork" = "plotting", "ggrastr" = "plotting", "ggrepel" = "plotting", "scales" = "plotting"
)
for (p in names(cran)) {
  if (!have(p)) try(install.packages(p), silent = TRUE)
  record(p, "CRAN", cran[[p]])
}

bioc <- list("limma" = "general", "edgeR" = "23/24/40", "SingleCellExperiment" = "24/40", "S4Vectors" = "40",
             "GenomicRanges" = "50/56", "IRanges" = "50/56", "rtracklayer" = "50", "scDblFinder" = "21",
             "speckle" = "23", "miloR" = "24", "UCell" = "24",
             # Bioconductor dependencies of multinichenetr (GitHub), installed here first
             "muscat" = "40", "scater" = "40", "scran" = "40", "sva" = "40", "ComplexHeatmap" = "40",
             "SpatialDecon" = "46")
bioc_install <- function(p) {
  tryCatch(install.packages(p), error = function(e) say("    error: ", conditionMessage(e)))
  if (!have(p)) {
    # if the mirror fails, fall back to the official Bioconductor source (slower across borders)
    say("  Installation of ", p, " from the mirror failed, retrying from the official Bioconductor source")
    tryCatch(install.packages(p, repos = c(CRAN_REPO, bioc_repos("https://bioconductor.org"))),
             error = function(e) say("    error: ", conditionMessage(e)))
  }
}
for (p in names(bioc)) {
  if (!have(p)) bioc_install(p)
  record(p, "Bioconductor", bioc[[p]])
}

# BPCells: binary from r-universe as officially recommended, GitHub source as fallback (needs Rtools)
if (!have("BPCells")) try(install.packages("BPCells", repos = c("https://bnprks.r-universe.dev", getOption("repos"))), silent = TRUE)
if (!have("BPCells")) try(remotes::install_github("bnprks/BPCells/r", upgrade = "never"), silent = TRUE)
record("BPCells", "r-universe/GitHub", "20–24")

gh <- list("InstaPrism"     = c("humengying0907/InstaPrism", "29–30"),
           "nichenetr"      = c("saeyslab/nichenetr", "40"),
           "multinichenetr" = c("saeyslab/multinichenetr", "40"),
           "MRPRESSO"       = c("rondolab/MR-PRESSO", "52–54"),
           "GenomicSEM"     = c("GenomicSEM/GenomicSEM", "56"),
           "mrclust"        = c("cnfoley/mrclust", "58"))
for (p in names(gh)) {
  # GitHub downloads are occasionally interrupted (an earlier api.github.com download of multinichenetr failed); at most 3 attempts
  for (k in 1:3) {
    if (have(p)) break
    if (k > 1) { say("    ", p, ": attempt ", k, " in 30 seconds"); Sys.sleep(30) }
    tryCatch(remotes::install_github(gh[[p]][1], upgrade = "never"),
             error = function(e) say("    ", p, " installation error: ", conditionMessage(e)))
  }
  record(p, "GitHub", gh[[p]][2])
}
# LAVA: separate library (see LAVA_LIB in 00_config.R). Its dependencies are installed into the main library first, then only LAVA itself into LAVA_LIB;
# it contains C++ code (cpp11), so installation from GitHub source needs Rtools 4.4
lava_ok <- function() requireNamespace("LAVA", lib.loc = LAVA_LIB, quietly = TRUE)
if (!lava_ok()) {
  for (d in c("matrixsampling", "cpp11")) if (!have(d)) try(install.packages(d), silent = TRUE)
  if (!dir.exists(LAVA_LIB)) dir.create(LAVA_LIB, recursive = TRUE)
  if (!dir.exists(LAVA_LIB)) stop("Failed to create directory: ", LAVA_LIB)
  tryCatch(remotes::install_github("josefin-werme/LAVA", lib = LAVA_LIB, dependencies = FALSE, upgrade = "never"),
           error = function(e) say("    LAVA installation error: ", conditionMessage(e)))
}
results <- rbind(results, data.frame(pkg = "LAVA", source = "GitHub (LAVA_LIB)", ok = lava_ok(),
                                     version = if (lava_ok()) as.character(packageVersion("LAVA", lib.loc = LAVA_LIB)) else NA_character_,
                                     step = "56", stringsAsFactors = FALSE))
say(sprintf("  [%s] %-24s %-10s %s", if (lava_ok()) "OK" else "FAILED", "LAVA", if (lava_ok()) results$version[nrow(results)] else "", "56"))
if (!lava_ok()) say("    LAVA needs Rtools 4.4 to compile; current make: ", if (nzchar(Sys.which("make"))) Sys.which("make") else "not found (Rtools probably not installed)")
# scTenifoldKnk: version 2.0.0 or later needed (CRAN version of 2026-10: heat-kernel manifold alignment and direction prediction in whole-transcriptome mode)
# The CRAN Windows binaries for R 4.4 stop at scTenifoldKnk 1.0.3 / scTenifoldNet 1.3, so they are installed from source (both are pure R packages, no Rtools needed)
if (!have("scTenifoldKnk") || packageVersion("scTenifoldKnk") < "2.0.0")
  try(install.packages(c("scTenifoldNet", "scTenifoldKnk"), type = "source"), silent = TRUE)
record("scTenifoldKnk", "CRAN", "60–61")
if (have("scTenifoldKnk") && packageVersion("scTenifoldKnk") < "2.0.0") say("  Note: scTenifoldKnk version < 2.0.0, 60/61 will stop; update the CRAN mirror and reinstall")

# ---------- Minimal functionality tests ----------
say("\nMinimal functionality tests:")
chk <- function(label, expr) {
  ok <- tryCatch({ force(expr); TRUE }, error = function(e) { say("    error: ", conditionMessage(e)); FALSE })
  say(sprintf("  [%s] %s", if (ok) "OK" else "FAILED", label))
  ok
}
tests <- c(
  seurat = chk("Seurat object creation", { m <- Matrix::rsparsematrix(200, 50, 0.1); m@x <- abs(m@x)
                                   rownames(m) <- paste0("g", 1:200); colnames(m) <- paste0("c", 1:50)
                                   Seurat::CreateSeuratObject(m) }),
  duckdb = chk("duckdb query", { con <- DBI::dbConnect(duckdb::duckdb()); x <- DBI::dbGetQuery(con, "SELECT 1 + 1 AS x")$x
                                DBI::dbDisconnect(con, shutdown = TRUE); stopifnot(x == 2) }),
  coloc  = chk("coloc.abf and coloc-SuSiE", {
    n <- 60; R <- 0.6^abs(outer(1:n, 1:n, "-")); dimnames(R) <- list(paste0("s", 1:n), paste0("s", 1:n))
    z <- as.numeric(R[, 20] * 8 + t(chol(R)) %*% rnorm(n))
    d1 <- list(beta = z * 0.05, varbeta = rep(0.05^2, n), type = "quant", N = 1000, MAF = rep(0.3, n), snp = rownames(R), LD = R)
    d2 <- list(beta = z * 0.02, varbeta = rep(0.02^2, n), type = "cc", s = 0.3, N = 20000, snp = rownames(R), LD = R)
    invisible(capture.output(a <- coloc::coloc.abf(d1, d2)))
    invisible(capture.output(b <- coloc::coloc.susie(coloc::runsusie(d1), coloc::runsusie(d2))))
    stopifnot(a$summary[["PP.H4.abf"]] > 0.5, max(b$summary$PP.H4.abf) > 0.5) }),
  jags   = chk("R2jags calling JAGS", {
    mf <- tempfile(fileext = ".txt"); writeLines("model { mu ~ dnorm(0, 0.01)  for (i in 1:N) { y[i] ~ dnorm(mu, 1) } }", mf)
    set.seed(1); invisible(capture.output(f <- R2jags::jags(list(y = rnorm(20, 2), N = 20L), NULL, "mu", mf, n.chains = 2,
                                                             n.iter = 600, n.burnin = 100, progress.bar = "none")))
    stopifnot(abs(f$BUGSoutput$mean$mu - 2) < 1) }),
  lava   = chk("LAVA interface", stopifnot(all(c("process.input", "read.loci", "process.locus", "run.univ.bivar") %in%
                                          getNamespaceExports(loadNamespace("LAVA", lib.loc = LAVA_LIB))))),
  gsem   = chk("GenomicSEM interface", stopifnot("ldsc" %in% getNamespaceExports("GenomicSEM"))),
  mnn    = chk("MultiNicheNet interface", stopifnot(all(c("multi_nichenet_analysis", "make_lite_output") %in%
                                                 getNamespaceExports("multinichenetr")))),
  ucell  = chk("UCell scoring", { m <- Matrix::rsparsematrix(100, 30, 0.3); m@x <- abs(m@x)
                               dimnames(m) <- list(paste0("g", 1:100), paste0("c", 1:30))
                               UCell::ScoreSignatures_UCell(m, features = list(a = paste0("g", 1:10)), maxRank = 50) }),
  ragg   = chk("ragg PNG output", { f <- tempfile(fileext = ".png")
                                ragg::agg_png(f, width = 4, height = 3, units = "in", res = 600)
                                plot(1); dev.off(); stopifnot(file.exists(f), file.size(f) > 0) })
)
if (packageVersion("coloc") < "5.2") say("  Note: coloc version < 5.2; coloc-SuSiE in 51 needs 5.2 or later")

# ---------- External programs ----------
say("\nExternal programs:")
say("  PLINK: ", PLINK_EXE, if (file.exists(PLINK_EXE)) " (exists)" else " (missing, run 05)")
say("  SMR  : ", if (is.na(SMR_EXE)) "missing (run 07)" else SMR_EXE)

# ---------- Python environment ----------
say("\nPython environment: ", PYTHON_EXE)
py_ok <- NA
if (file.exists(PYTHON_EXE)) {
  code <- paste("import torch, scvi, celltypist, scanpy",
                "print('torch', torch.__version__, 'cuda', torch.cuda.is_available(), torch.cuda.get_device_name(0) if torch.cuda.is_available() else '')",
                "print('scvi-tools', scvi.__version__, '| celltypist', celltypist.__version__, '| scanpy', scanpy.__version__)",
                "import importlib.util as u; print('geneformer', 'OK' if u.find_spec('geneformer') else 'not installed')", sep = "; ")
  out <- suppressWarnings(system2(PYTHON_EXE, c("-c", shQuote(code)), stdout = TRUE, stderr = TRUE))
  py_ok <- is.null(attr(out, "status"))
  for (x in out) say("  ", x)
} else {
  say("  Not yet created. Create it first in the Anaconda Prompt following ", file.path(PROJ_ROOT, "scripts", "python", "environment.yml"), " (steps in its header)")
}

# ---------- Summary ----------
say("\nInstallation list:")
print(results, row.names = FALSE)
write.csv(results, file.path(DIRS$tables, "01_environment_packages.csv"), row.names = FALSE)
fail <- results$pkg[!results$ok]
if (length(fail)) say("\nFailed packages: ", paste(fail, collapse = ", "), "; see the step column above for the affected steps") else say("\nAll R packages in place")
if (any(!tests)) say("Minimal tests failed: ", paste(names(tests)[!tests], collapse = ", "),
                     if (!tests[["jags"]]) " (an R2jags failure usually means JAGS is not installed; see the script header)" else "")
if (isFALSE(py_ok)) say("Import in the Python environment failed, see the output above")
writeLines(capture.output(sessionInfo()), file.path(DIRS$tables, "01_sessionInfo.txt"))
log_stop()
