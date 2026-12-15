# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 61: layer 6 (computational perturbation) -- in-silico knockout of candidate genes in SPP1⁺ macrophages: loss of which genes moves cells out of the SPP1⁺ state?
#
# Cells: in the discovery cohorts (three single-cell data sets), SPP1⁺ state cells identified by 23 (start state) and the other macrophages (target state);
#   Geneformer uses at most 200 SPP1⁺ cells detecting each gene (time constraint with 4 GB of GPU memory);
#   at most 2,000 of each sampled at random stratified by data set (fixed seed).
# Candidate genes (pre-specified):
#   (1) genetic support: genes with SMR FDR < 0.05 and HEIDI P >= 0.05 for IPF or lung cancer (European) in any eQTL source in 51
#       (evidence category "SMR + HEIDI + coloc" or "SMR + HEIDI; coloc not supportive");
#   (2) communication: ligand and receptor genes of the consistently enhanced combinations of 40; (3) SPP1 itself.
#   Only genes detected in >= 10% of SPP1⁺ cells are kept (undetected genes cannot be deleted by either method).
#   Controls: 100 genes sampled at random from genes detected in >= 10% that are neither candidates nor SPP1⁺ markers, matched to candidates by deciles of mean expression.
# Methods and read-outs:
#   scTenifoldKnk 2.0 (whole-transcriptome mode, network from SPP1⁺ cells): for each knocked-out gene, the mean of "direction x knockout distance" over the top 30 SPP1⁺ state
#     markers divided by the mean knockout distance of all genes is the programme response; negative = predicted down-regulation of the programme.
#   Geneformer V2-104M (zero-shot deletion): cosine shift of the CLS embedding of SPP1⁺ cells towards the mean embedding of the other macrophages.
#   Empirical P of each candidate = proportion of control genes with an effect no weaker than it (one-sided, direction "leaving the SPP1⁺ state").
#   The calibration of 60 sets the level of evidence: only results of methods that pass calibration count as evidence; the others are written up as exploratory.
#
# Input: under DIRS$interim: sc_annotated.rds, sc_states_Myeloid.rds, bpcells/lung_counts;
#       under DIRS$tables: 23_spp1_state.csv, 23_state_markers.csv, 40_consistent_axes.csv, 20_gene_map.csv, 51_evidence.csv, 60_calibration.csv
# Output: DIRS$tables/61_candidates_perturb.csv; DIRS$figures/fig10_perturb_spp1.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), needs a CUDA GPU. About 2-4 hours.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "61_perturb_spp1"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "BPCells", "scTenifoldKnk", "ggrepel"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, "; run 01_setup_environment.R first")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells) })
say_config()
set.seed(SEED)

N_CELLS <- 2000L
MIN_PCT <- 0.10
N_NULL  <- 100L
GF_CELLS <- 200L
GF_BATCH <- 4L
GEN_CLASSES <- c("SMR + HEIDI + coloc", "SMR + HEIDI; coloc not supportive")
py_gf <- file.path(PROJ_ROOT, "scripts", "python", "geneformer_perturb.py")
need <- c(py_gf, PYTHON_EXE, file.path(GENEFORMER_DIR, "config.json"),
          file.path(DIRS$interim, c("sc_annotated.rds", "sc_states_Myeloid.rds")),
          file.path(DIRS$tables, c("23_spp1_state.csv", "23_state_markers.csv", "40_consistent_axes.csv", "20_gene_map.csv",
                                   "51_evidence.csv", "60_calibration.csv")))
miss <- need[!file.exists(need)]
if (length(miss)) stop("Missing input:\n", paste(miss, collapse = "\n"))
wd <- file.path(DIRS$interim, "perturb61")
if (!dir.exists(wd)) dir.create(wd, recursive = TRUE)
if (!dir.exists(wd)) stop("Failed to create directory: ", wd)

# ---------- (1) Cells ----------
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state
mk <- as.data.table(readRDS(file.path(DIRS$interim, "sc_annotated.rds")))
st <- as.data.table(readRDS(file.path(DIRS$interim, "sc_states_Myeloid.rds"))$meta)[, .(cell, state)]
mk <- st[mk, on = "cell"][celltype == "Macrophage" | (!is.na(state) & state == SPP1_STATE)]   # a few cells of the SPP1⁺ state are typed as monocytes
mk[, grp := fifelse(!is.na(state) & state == SPP1_STATE, "SPP1", "otherMac")]
pick <- function(d) { d <- copy(d)[, r := runif(.N)]; setorder(d, r); n_ds <- ceiling(N_CELLS / uniqueN(d$dataset))
  d[, head(.SD, n_ds), by = dataset][order(r)][seq_len(min(.N, N_CELLS))] }
cells <- rbind(pick(mk[grp == "SPP1"]), pick(mk[grp == "otherMac"]))
say(sprintf("Cells: SPP1⁺ %d, other macrophages %d", cells[grp == "SPP1", .N], cells[grp == "otherMac", .N]))
print(cells[, .N, by = .(grp, dataset)])
counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
xs <- as(counts[, cells[grp == "SPP1", cell]], "dgCMatrix")
pct <- Matrix::rowMeans(xs > 0)
mean_ln <- Matrix::rowMeans(log1p(t(t(xs) / cells[grp == "SPP1", nCount]) * 1e4))

# ---------- (2) Candidate and control genes ----------
marks <- fread(file.path(DIRS$tables, "23_state_markers.csv"))[state == SPP1_STATE, gene]
ev <- fread(file.path(DIRS$tables, "51_evidence.csv"))
gen <- unique(ev[trait %in% c("IPF_EUR", "LC_EUR") & evidence %in% GEN_CLASSES & !is.na(symbol), symbol])
gmap <- unique(fread(file.path(DIRS$tables, "20_gene_map.csv"))[dataset == "GSE136831", symbol])
axes <- fread(file.path(DIRS$tables, "40_consistent_axes.csv"))
comm <- gmap[make.names(gmap) %in% unique(c(axes$ligand, axes$receptor))]
cand <- data.table(gene = unique(c(gen, comm, "SPP1")))
cand[, `:=`(genetic = gene %in% gen, communication = gene %in% comm, pct_spp1 = pct[match(gene, names(pct))])]
say(sprintf("Candidate genes: genetic %d, communication %d, SPP1; detected in >= %.0f%% of SPP1⁺ cells: %d",
            length(gen), length(comm), 100 * MIN_PCT, cand[!is.na(pct_spp1) & pct_spp1 >= MIN_PCT, .N]))
cand <- cand[!is.na(pct_spp1) & pct_spp1 >= MIN_PCT]
pool <- setdiff(names(pct)[pct >= MIN_PCT & !grepl("^MT-|^RP[SL][0-9]|^RPLP[0-2]$", names(pct))], c(cand$gene, marks))
dec <- cut(mean_ln, quantile(mean_ln[names(pct)[pct >= MIN_PCT]], 0:10 / 10), include.lowest = TRUE, labels = FALSE)
names(dec) <- names(mean_ln)
w <- table(factor(dec[cand$gene], 1:10)); w <- w / sum(w)
null <- unlist(lapply(1:10, function(k) { g <- pool[dec[pool] %in% k]; n <- round(N_NULL * w[[k]]); if (n > 0) sample(g, min(n, length(g))) }))
say(sprintf("Control genes: %d (matched to candidates by deciles of mean expression)", length(null)))
ko <- unique(c(cand$gene, null))

# ---------- (3) scTenifoldKnk ----------
say(""); say("=== (3) scTenifoldKnk (SPP1⁺ cells) ===")
t0 <- Sys.time()
xk <- xs[!grepl("^MT-|^RP[SL][0-9]|^RPLP[0-2]$", rownames(xs)) & pct >= MIN_PCT, ]
# First run scTenifoldKnk's own scQC (the same steps and default parameters as its internal qc = TRUE: library > 1000, outlier cells removed, then genes
# filtered by detection > MIN_PCT in the remaining cells) to obtain the gene set entering the network, and knock out only genes in it; otherwise genes with detection right at the 10%
# edge disappear after its internal QC and raise an error (8 such genes observed on 2026-11-11). Candidate genes not in the network are NA in the results (no scTenifoldKnk evidence).
xq <- suppressMessages(scTenifoldKnk::scQC(xk, minPCT = MIN_PCT))
ko_knk <- intersect(ko, rownames(xq))
say(sprintf("  After scQC: %d cells, %d genes; of %d genes to knock out, %d entered the network (not entered: %s)", ncol(xq), nrow(xq), length(ko),
            length(ko_knk), if (length(setdiff(ko, ko_knk))) paste(setdiff(ko, ko_knk), collapse = ", ") else "none"))
knk <- suppressMessages(scTenifoldKnk::scTenifoldKnk(xq, gKO = ko_knk, transcriptomeWide = TRUE, qc = FALSE,
                                                      nc_nNet = 10, nc_nCells = 500, nCores = N_CORES, seed = SEED))
D <- knk$perturbationDistances; S <- knk$perturbationDirections
mk_in <- intersect(marks, colnames(D))
say(sprintf("  Network of %d genes, including %d SPP1⁺ markers; %d knocked out; %.1f min", ncol(D), length(mk_in), nrow(D),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (length(mk_in) < 10L) stop("Fewer than 10 SPP1⁺ markers in the network")
knk_score <- sapply(rownames(D), function(g) { mm <- setdiff(mk_in, g); mean(S[g, mm] * D[g, mm]) / mean(D[g, setdiff(colnames(D), g)]) })

# ---------- (4) Geneformer ----------
say(""); say("=== (4) Geneformer (SPP1⁺ -> other macrophages) ===")
t0 <- Sys.time()
gf_dir <- file.path(wd, "geneformer"); gf_tok <- file.path(gf_dir, "tok"); f_h5 <- file.path(gf_dir, "counts.h5ad")
if (!dir.exists(gf_dir)) dir.create(gf_dir, recursive = TRUE)
if (file.exists(f_h5) && !file.remove(f_h5)) stop("Cannot delete old file: ", f_h5)
invisible(write_matrix_anndata_hdf5(counts[, cells$cell], f_h5))
fwrite(data.table(symbol = rownames(counts)), file.path(gf_dir, "genes.csv"))
fwrite(cells[, .(cell, state = grp, n_counts = nCount)], file.path(gf_dir, "obs.csv"))
fwrite(data.table(symbol = ko), file.path(gf_dir, "targets.csv"))
# Python output goes to the log (written straight to the console it would not show progress in the log under Rscript); nproc fixed at 1, see the Windows note at the top of geneformer_perturb.py
run_py <- function(args, what) {
  out <- suppressWarnings(system2(PYTHON_EXE, args, stdout = TRUE, stderr = TRUE))
  for (l in out) say("    [py] ", l)
  rc <- attr(out, "status"); if (!is.null(rc) && rc != 0) stop(what, " returned ", rc)
}
run_py(c(shQuote(py_gf), "tokenize", shQuote(f_h5), shQuote(file.path(gf_dir, "genes.csv")), shQuote(file.path(gf_dir, "obs.csv")),
         shQuote(gf_tok), 1), "geneformer tokenize")
f_gf <- file.path(gf_dir, "goal_shifts.csv")
run_py(c(shQuote(py_gf), "goal", shQuote(GENEFORMER_DIR), shQuote(gf_tok), shQuote(file.path(gf_dir, "targets.csv")), shQuote(f_gf),
         GF_CELLS, GF_BATCH, 1, "SPP1", "otherMac"), "geneformer goal")
gf <- fread(f_gf)
say(sprintf("  %d genes with results; %.1f min", nrow(gf), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---------- (5) Summary ----------
cal <- fread(file.path(DIRS$tables, "60_calibration.csv"))
passed <- function(mt) isTRUE(cal[method == mt, passed])
res <- data.table(gene = ko, role = fifelse(ko %in% cand$gene, "candidate", "null"))
res[, knk_score := knk_score[match(gene, names(knk_score))]]
res[gf, gf_shift := i.shift_to_goal, on = .(gene = target)]
res[gf, gf_cells := i.n_cells, on = .(gene = target)]
nk <- res[role == "null" & !is.na(knk_score), knk_score]; ng <- res[role == "null" & !is.na(gf_shift), gf_shift]
res[, `:=`(knk_p = fifelse(is.na(knk_score), NA_real_, (1 + vapply(knk_score, function(v) sum(nk <= v), 1)) / (1 + length(nk))),
           gf_p = fifelse(is.na(gf_shift), NA_real_, (1 + vapply(gf_shift, function(v) sum(ng >= v), 1)) / (1 + length(ng))))]
res <- merge(res, cand, by = "gene", all.x = TRUE)
res[, `:=`(knk_calibrated = passed("scTenifoldKnk"), gf_calibrated = passed("Geneformer"))]
res[role == "candidate", conclusion := fcase(
  (knk_calibrated & !is.na(knk_p) & knk_p < 0.05) & (gf_calibrated & !is.na(gf_p) & gf_p < 0.05), "both calibrated methods support exit from SPP1+ state",
  (knk_calibrated & !is.na(knk_p) & knk_p < 0.05) | (gf_calibrated & !is.na(gf_p) & gf_p < 0.05), "one calibrated method supports",
  (!is.na(knk_p) & knk_p < 0.05) | (!is.na(gf_p) & gf_p < 0.05), "exploratory only (method not calibrated)",
  default = "no evidence")]
setorder(res, role, knk_p, gf_p)
fwrite(res, file.path(DIRS$tables, "61_candidates_perturb.csv"))
say(""); say("=== Candidate genes ===")
say("  Calibration: scTenifoldKnk ", if (passed("scTenifoldKnk")) "passed" else "not passed", "; Geneformer ", if (passed("Geneformer")) "passed" else "not passed")
print(res[role == "candidate", .(gene, genetic, communication, pct_spp1 = round(pct_spp1, 2), knk_score = round(knk_score, 3), knk_p = signif(knk_p, 2),
                                 gf_shift = signif(gf_shift, 3), gf_p = signif(gf_p, 2), conclusion)])

# ---------- (6) Figure ----------
pd <- res[!is.na(knk_score) & !is.na(gf_shift)]
p <- ggplot(pd, aes(knk_score, gf_shift)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(data = pd[role == "null"], colour = "grey75", size = 1) +
  geom_point(data = pd[role == "candidate"], aes(colour = fifelse(genetic %in% TRUE, "Genetic support", "Communication / SPP1")), size = 1.8) +
  ggrepel::geom_text_repel(data = pd[role == "candidate"], aes(label = gene), size = 2.6, max.overlaps = 30, segment.size = 0.2) +
  scale_colour_manual(values = c(`Genetic support` = PAL[2], `Communication / SPP1` = PAL[1]), name = NULL) +
  labs(x = "scTenifoldKnk: SPP1+ program response (negative = down)", y = "Geneformer: shift towards other macrophages",
       title = "In silico knockout in SPP1+ macrophages",
       caption = sprintf("Grey: expression-matched null genes. Calibration (step 60): scTenifoldKnk %s, Geneformer %s.",
                         if (passed("scTenifoldKnk")) "passed" else "not passed", if (passed("Geneformer")) "passed" else "not passed")) +
  theme_paper() + theme(legend.position = "bottom")
save_fig(p, "fig10_perturb_spp1", width = 7.5, height = 6)
log_stop()
