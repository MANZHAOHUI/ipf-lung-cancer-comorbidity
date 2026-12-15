# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Master script: runs the analysis scripts one by one in dependency order, each in a separate Rscript session (no objects or loaded packages are inherited,
# equivalent to running them one at a time from scratch). Stops at the first failing step and gives the location of its log.
#
# Usage (after opening the RStudio project in RStudio):
#   source("C:/ipf_lc_project/scripts/run_all.R")
#   To resume from a step: set START_FROM <- "51_smr_coloc", then source this script.
#   To stop after a step: also set STOP_AT <- "58_mr_heterogeneity" (inclusive); otherwise runs to the last step.
# The working directory of each child session is the RStudio project, so that its .Rprofile activates the same renv library.
# Run record: PROJ_ROOT/output/logs/run_all_<timestamp>.csv (start, end, duration and exit code of each step).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
RENV_PROJ <- "C:/ipf_lc_rproject"
if (!file.exists(file.path(RENV_PROJ, "renv", "activate.R"))) stop("renv project not found: ", RENV_PROJ)
RSCRIPT <- file.path(R.home("bin"), "Rscript.exe")
if (!file.exists(RSCRIPT)) stop("Rscript not found: ", RSCRIPT)

STEPS <- c(
  # Environment and downloads (completed downloads are checked and skipped)
  "01_setup_environment", "02_download_sc", "03_download_gwas", "04_download_misc", "05_download_ldref", "06_download_bulk",
  "07_download_extra",
  # Layer 1: population (individual-level bidirectional temporal associations in the FinnGen nationwide registries)
  "10_registry_comorbidity",
  # Layer 3: single cell
  "20_sc_import", "21_sc_qc_integrate", "21b_sc_scvi", "22_sc_annotate", "23_shared_state", "24_state_robustness",
  "25_sc_replication_natri", "26_atlas_meta", "27_atlas_program", "28_ambient_check",
  # Layer 2: bulk deconvolution and outcomes (needs the SPP1⁺ state of 23)
  "29_deconv_sums", "30_bulk_deconv", "31_bulk_outcomes",
  # Layer 4: communication; spatial validation; spatially restricted ligand-receptor analysis (47a data check, 47d test; results in Supplementary Tables S19 and S20)
  # 47b and 47c (preparation and cell typing of the lung cancer CosMx data) did not enter the paper and are not part of the master script
  "40_communication", "45_spatial_xenium", "46_geomx_fibrosis_tumor", "47a_lr_probe", "47d_spatial_lr_xenium",
  # Layer 5: genetic causality
  "50_gwas_prep", "51_smr_coloc", "52_mr_bidirectional", "53_mvmr_smoking", "54_mvmr_telomere", "55_mr_horse",
  "56_genetic_correlation", "57_mr_summary", "58_mr_heterogeneity", "59_tert_followup",
  # Layer 6: computational perturbation (calibration 60 first)
  "60_perturb_calibration", "61_perturb_spp1",
  # Main figures (read the result tables of each step only)
  "90_main_figures"
)
files <- file.path(PROJ_ROOT, "scripts", paste0(STEPS, ".R"))
miss <- files[!file.exists(files)]
if (length(miss)) stop("Missing scripts:\n", paste(miss, collapse = "\n"))

start_from <- get0("START_FROM", ifnotfound = STEPS[1])
if (!start_from %in% STEPS) stop("START_FROM is not in the list of steps: ", start_from)
stop_at <- get0("STOP_AT", ifnotfound = STEPS[length(STEPS)])
if (!stop_at %in% STEPS) stop("STOP_AT is not in the list of steps: ", stop_at)
if (match(stop_at, STEPS) < match(start_from, STEPS)) stop("STOP_AT (", stop_at, ") comes before START_FROM (", start_from, ")")
todo <- STEPS[match(start_from, STEPS):match(stop_at, STEPS)]
rec_f <- file.path(DIRS$logs, sprintf("run_all_%s.csv", format(Sys.time(), "%Y%m%d_%H%M%S")))
rec <- data.frame(step = character(0), start = character(0), end = character(0), minutes = numeric(0), exit = integer(0))
cat(sprintf("%d steps, from %s to %s; run record: %s\n", length(todo), todo[1], todo[length(todo)], rec_f))

owd <- setwd(RENV_PROJ)
on.exit(setwd(owd), add = TRUE)
for (s in todo) {
  t0 <- Sys.time()
  cat(sprintf("\n[%s] ===== %s =====\n", format(t0, "%H:%M:%S"), s))
  rc <- system2(RSCRIPT, c("--no-echo", shQuote(file.path(PROJ_ROOT, "scripts", paste0(s, ".R")))), stdout = "", stderr = "")
  t1 <- Sys.time()
  rec <- rbind(rec, data.frame(step = s, start = format(t0), end = format(t1),
                               minutes = round(as.numeric(difftime(t1, t0, units = "mins")), 1), exit = rc))
  write.csv(rec, rec_f, row.names = FALSE)
  if (rc != 0) {
    lg <- list.files(DIRS$logs, pattern = paste0("^", s, "_.*\\.log$"), full.names = TRUE)
    lg <- if (length(lg)) lg[which.max(file.mtime(lg))] else "(log of this step not found)"
    stop(sprintf("%s failed (exit code %d). Log: %s\nAfter fixing, set START_FROM <- \"%s\" and source this script again to resume.", s, rc, lg, s))
  }
}
cat(sprintf("\nAll %d steps completed. Run record: %s\n", length(todo), rec_f))
