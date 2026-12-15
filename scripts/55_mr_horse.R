# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 55: genetic layer -- MR-Horse and MVMR-Horse (Bayesian estimates allowing correlated pleiotropy, as supplementary estimates)
#
# Why: the central difficulty of the genetic layer is correlated pleiotropy (the telomere axis: short telomeres raise IPF risk, long telomeres raise lung adenocarcinoma risk) and
#   the weakness of IPF instruments in MVMR. In the simulations of Grant & Burgess 2024 (Am J Hum Genet), MR-Horse kept type I error at or below the nominal level in all scenarios
#   and outperformed MR-cML-DP with weak instruments and strong pleiotropy. It produces no P values; results are reported as 95% credible intervals
#   and do not enter the test families and multiple-testing correction of 57.
#
# Scope (pre-specified):
#   Univariable MR-Horse: (1) all analyses of 52 in test families MR1-MR3 (instruments after the Steiger filter);
#                   (2) the univariable smoking analyses of 53; (3) the univariable telomere length analyses of 54. Analyses with < 3 instruments are not done.
#   MVMR-Horse: IPF (Allen 2022) -> lung cancer types, adjusted for smoking initiation (53) and telomere length (54) separately, with the same instruments as MVMR IVW.
# Priors, chains and iterations are the authors' defaults (see 00_horse.R); the random seed of each model = SEED + index, so results are reproducible.
# Convergence: estimates with R-hat > 1.05 are listed in the log and flagged converged = FALSE; reported as usual but not interpreted.
#
# Input: in DIRS$tables 52_mr_results, 52_mr_instruments, 53_smoking_univariable(_instruments),
#       53_mvmr(_instruments), 54_ltl_univariable(_instruments), 54_mvmr_ltl(_instruments)
# Output: DIRS$tables/55_mr_horse.csv
# Environment: Windows + RStudio (project RStudio project); needs JAGS 4.x. Parallel over cores, about 0.5-1.5 hours
#   (mainly the smoking MVMR, with hundreds of instruments per model).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "55_mr_horse"
log_start(SCRIPT_NAME)
for (p in c("data.table", "R2jags", "coda", "parallel"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, " (R2jags also needs JAGS 4.x installed first)")
suppressPackageStartupMessages(library(data.table))
say_config()

f_in <- function(f) { p <- file.path(DIRS$tables, f); if (!file.exists(p)) stop("Missing ", p); fread(p, na.strings = c("", "NA")) }
LC5 <- c("LC_EUR", "LUAD_EUR", "LUSC_EUR", "SCLC_EUR", "LCnever_EUR")
MIN_IV <- 3L
RHAT_MAX <- 1.05

# ---------- Task list ----------
r52 <- f_in("52_mr_results.csv"); i52 <- f_in("52_mr_instruments.csv")
a52 <- unique(r52[!is.na(family), .(id, family, exposure, outcome)])
i52 <- i52[!(steiger_ok %in% FALSE)]                     # the same instruments as the main analysis of 52
u53 <- unique(f_in("53_smoking_univariable.csv")[, .(id, exposure, outcome)]); i53 <- f_in("53_smoking_univariable_instruments.csv")
u54 <- unique(f_in("54_ltl_univariable.csv")[, .(id, exposure, outcome)]);     i54 <- f_in("54_ltl_univariable_instruments.csv")
m53 <- unique(f_in("53_mvmr.csv")[exp1 == "IPF_EUR" & exp2 == "SmkInit" & outcome %in% LC5, .(id, exp1, exp2, outcome)])
m54 <- unique(f_in("54_mvmr_ltl.csv")[exp1 == "IPF_EUR" & exp2 == "LTL" & outcome %in% LC5, .(id, exp1, exp2, outcome)])
w53 <- f_in("53_mvmr_instruments.csv"); w54 <- f_in("54_mvmr_ltl_instruments.csv")

uv_job <- function(src, a, iv) {
  d <- iv[id == a$id]
  list(kind = "uv", source = src, id = a$id, exposure = a$exposure, outcome = a$outcome, adjusted_for = NA_character_,
       bx = d$bx, sx = d$sex, by = d$by, sy = d$sey)
}
mv_job <- function(src, a, w) {
  d <- w[id == a$id]
  list(kind = "mv", source = src, id = a$id, exposure = a$exp1, outcome = a$outcome, adjusted_for = a$exp2,
       BX = cbind(d$bx1, d$bx2), SX = cbind(d$sx1, d$sx2), by = d$by, sy = d$sy)
}
JOBS <- c(lapply(seq_len(nrow(a52)), function(k) uv_job("52", a52[k], i52)),
          lapply(seq_len(nrow(u53)), function(k) uv_job("53", u53[k], i53)),
          lapply(seq_len(nrow(u54)), function(k) uv_job("54", u54[k], i54)),
          lapply(seq_len(nrow(m53)), function(k) mv_job("53", m53[k], w53)),
          lapply(seq_len(nrow(m54)), function(k) mv_job("54", m54[k], w54)))
n_iv <- vapply(JOBS, function(j) length(j$by), integer(1))
if (any(n_iv == 0L)) stop("Some tasks have no records in the instrument tables: ", paste(vapply(JOBS[n_iv == 0L], `[[`, "", "id"), collapse = ", "))
skip <- n_iv < MIN_IV
say(sprintf("%d tasks: %d univariable, %d MVMR; with < %d instruments not done: %d (%s)", length(JOBS),
            sum(vapply(JOBS, `[[`, "", "kind") == "uv"), sum(vapply(JOBS, `[[`, "", "kind") == "mv"), MIN_IV, sum(skip),
            paste(vapply(JOBS[skip], `[[`, "", "id"), collapse = ", ")))
JOBS <- JOBS[!skip]
for (k in seq_along(JOBS)) JOBS[[k]]$seed <- SEED + k
# Large tasks first, for better load balance
JOBS <- JOBS[order(-vapply(JOBS, function(j) length(j$by) * if (j$kind == "mv") 30 else 1, numeric(1)))]

# ---------- Parallel run ----------
run_job <- function(j) {
  t0 <- Sys.time()
  r <- if (j$kind == "uv") horse_uv(j$bx, j$sx, j$by, j$sy, j$seed) else horse_mv(j$BX, j$SX, j$by, j$sy, j$seed)
  if (j$kind == "mv") r <- r[1]                          # only the estimate of the disease exposure (first exposure)
  data.table::data.table(source = j$source, id = j$id, analysis = if (j$kind == "uv") "univariable" else "multivariable",
                         exposure = j$exposure, outcome = j$outcome, adjusted_for = j$adjusted_for, n_iv = length(j$by),
                         beta = r$beta, sd = r$sd, lo = r$lo, hi = r$hi, rhat = r$rhat, seed = j$seed,
                         minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
n_wk <- min(N_CORES, length(JOBS))
say(sprintf("Parallel: %d processes", n_wk))
t0 <- Sys.time()
cl <- make_cluster(n_wk)                                                    # see 00_config.R
res <- tryCatch({
  parallel::clusterExport(cl, "PROJ_ROOT")
  parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(R2jags)); source(file.path(PROJ_ROOT, "scripts", "00_horse.R")) })
  parallel::parLapplyLB(cl, JOBS, run_job)
}, finally = parallel::stopCluster(cl))
H <- rbindlist(res)
say(sprintf("Done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

H[, converged := rhat <= RHAT_MAX]
H[, `:=`(or = exp(beta), or_lo = exp(lo), or_hi = exp(hi), crI_excludes_0 = lo > 0 | hi < 0)]
fam <- unique(r52[!is.na(family), .(id, family)])
H[fam, family := i.family, on = "id"]
setorder(H, source, analysis, id)
fwrite(H, file.path(DIRS$tables, "55_mr_horse.csv"))

say(""); say("=== MR-Horse results ===")
print(H[, .(source, id, analysis, exposure, outcome, adjusted_for, n_iv, OR = round(or, 3), lo = round(or_lo, 3),
            hi = round(or_hi, 3), rhat = round(rhat, 3), crI_excludes_0)])
if (any(!H$converged)) {
  say(""); say("R-hat > ", RHAT_MAX, ": estimates (not converged, not interpreted):")
  print(H[converged == FALSE, .(id, exposure, outcome, adjusted_for, rhat)])
}
log_stop()
