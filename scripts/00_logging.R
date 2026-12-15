# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Shared logging component
#
# Usage: three lines at the top of every script
#   source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
#   log_start("09_probe_filtering")
#   ...script body; all output via say() rather than message()...
#   log_stop()
#
# Recorded: the whole console output, warnings, errors with call stack, run time,
# versions of R and key packages, and the path and arguments of the script itself.
# The log is written to <project root>/output/logs/<name>_<timestamp>.log.
#
# Two design points:
#   (1) standard output uses sink(split = TRUE), so it goes to both console and log,
#       and progress of long jobs remains visible.
#   (2) when a script stops with an error, the options(error=) hook writes the call stack at the time of the error to the log
#       and closes all sinks. Otherwise a dangling sink silences the console,
#       which looks as if R were broken.
# ==============================================================

.LOGENV <- new.env(parent = emptyenv())

log_start <- function(name,
                      proj_root = get0("PROJ_ROOT", ifnotfound =
                        "C:/ipf_lc_project"),
                      capture_messages = TRUE) {
  if (!is.null(.LOGENV$con)) log_stop(quiet = TRUE)

  dir <- file.path(proj_root, "output", "logs")
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  if (!dir.exists(dir)) stop("Failed to create log directory: ", dir)

  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  path <- file.path(dir, paste0(name, "_", stamp, ".log"))
  con <- file(path, open = "wt", encoding = "UTF-8")

  .LOGENV$con <- con
  .LOGENV$path <- path
  .LOGENV$name <- name
  .LOGENV$t0 <- Sys.time()
  .LOGENV$msg_sunk <- isTRUE(capture_messages)
  .LOGENV$old_error <- getOption("error")

  message("Log: ", path)

  # Warnings are written to the log immediately: options(warn = 1) prints each warning to stderr (sunk into the log) when it occurs.
  # warnings() cannot be used in log_stop for a summary: R stores the warnings in last.warning only after the whole top-level call
  # (that is, sourcing the whole script) has finished, so inside the script it would read old warnings left by the previous script.
  .LOGENV$old_warn <- getOption("warn")
  options(warn = 1)

  sink(con, split = TRUE)
  if (isTRUE(capture_messages)) sink(con, type = "message")

  cat("==============================================\n")
  cat("Script: ", name, "\n", sep = "")
  cat("Start: ", format(.LOGENV$t0, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
  cat("R    : ", R.version.string, "  ", R.version$platform, "\n", sep = "")
  cat("Working directory: ", getwd(), "\n", sep = "")
  cat("Library path: ", .libPaths()[1], "\n", sep = "")
  base_fns <- ls(baseenv())
  shadow <- character(0)
  for (env in setdiff(search(), c(".GlobalEnv", "package:base"))) {
    if (!grepl("^package:", env)) next
    hit <- intersect(ls(env), base_fns)
    if (length(hit)) shadow <- c(shadow, paste0(env, " -> ",
                                                paste(hit, collapse = ", ")))
  }
  if (length(shadow)) {
    cat("Attached packages that mask base functions (bare use of these names calls the wrong object):\n")
    for (x in shadow) cat("  ", x, "\n", sep = "")
  } else {
    cat("No package masks base functions\n")
  }
  cat("==============================================\n\n")

  options(error = function() {
    cat("\n---------- Script stopped with an error ----------\n")
    cat("Error message: ", geterrmessage(), sep = "")
    # sys.calls() gives the call stack at the time of the error. traceback() reads the last completed error (.Traceback);
    # called inside the error hook it would print the call stack of an earlier error in the same session, which is misleading.
    cs <- sys.calls()
    cs <- cs[-length(cs)]                      # drop the hook function itself
    cs <- utils::tail(cs, 30L)
    txt <- vapply(cs, function(x) paste(deparse(x, nlines = 1L, width.cutoff = 150L), collapse = ""), "")
    cat("Call stack (outer to inner, at most 30 levels):\n", paste0("  ", seq_along(txt), ": ", txt, collapse = "\n"), "\n", sep = "")
    log_stop(status = "stopped with an error")
  })

  invisible(path)
}

# Output via say(): while the sink is open it goes to both console and log
say <- function(...) {
  cat(paste0(...), "\n", sep = "")
  invisible(NULL)
}

log_stop <- function(status = "completed normally", quiet = FALSE) {
  if (is.null(.LOGENV$con)) return(invisible(NULL))

  el <- difftime(Sys.time(), .LOGENV$t0, units = "mins")
  cat("\n==============================================\n")
  cat("Status: ", status, "\n", sep = "")
  cat("End: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      "   elapsed ", sprintf("%.1f", as.numeric(el)), " min\n", sep = "")

  # Warnings of this script were written to the body when they occurred (lines starting with Warning); here the log is only read back to count them
  flush(.LOGENV$con)
  # RStudio adds control sequences to warnings (ESC G2; ESC H2; ... ESC h ... ESC g); they are removed before counting
  ll <- gsub("\033[GH][0-9]+;|\033[a-zA-Z]", "", readLines(.LOGENV$path, encoding = "UTF-8", warn = FALSE))
  wl <- grep("^Warning", ll, value = TRUE)
  if (length(wl)) {
    cat("Warnings: ", length(wl), " (full text in the lines starting with Warning in the body)\n", sep = "")
    for (x in utils::head(unique(wl), 20L)) cat("  - ", substr(x, 1, 200), "\n", sep = "")
  } else {
    cat("Warnings: none\n")
  }

  pk <- c("Seurat", "BPCells", "harmony", "miloR", "UCell", "InstaPrism", "multinichenetr", "nichenetr",
          "MendelianRandomization", "MRPRESSO", "R2jags", "coloc", "susieR", "GenomicSEM", "LAVA", "duckdb",
          "scTenifoldKnk", "data.table")
  cat("Key package versions:\n")
  for (p in pk) {
    # LAVA is installed in a separate library (LAVA_LIB in 00_config.R); without lib.loc Windows would take the CRAN package lava for it
    v <- tryCatch(as.character(utils::packageVersion(p, lib.loc = if (p == "LAVA") get0("LAVA_LIB") else NULL)),
                  error = function(e) NA_character_)
    cat("  ", p, "  ", if (is.na(v)) "not installed" else v, "\n", sep = "")
  }
  cat("==============================================\n")

  # close the sinks level by level; the order matters
  if (isTRUE(.LOGENV$msg_sunk)) try(sink(type = "message"), silent = TRUE)
  while (sink.number() > 0L) try(sink(), silent = TRUE)
  try(close(.LOGENV$con), silent = TRUE)

  options(error = .LOGENV$old_error, warn = if (is.null(.LOGENV$old_warn)) 0 else .LOGENV$old_warn)
  path <- .LOGENV$path
  .LOGENV$con <- NULL

  if (!quiet) message("Log written: ", path)
  invisible(path)
}
