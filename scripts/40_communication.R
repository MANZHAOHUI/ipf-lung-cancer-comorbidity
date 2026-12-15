# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 40: cell-cell communication involving SPP1+ macrophages: donor-level differential communication inference (MultiNicheNet)
#
# Question: is ligand-receptor communication with SPP1+ macrophages (the state identified in 23) as sender or receiver strengthened, relative to the respective controls,
#           in both IPF and lung adenocarcinoma?
#
# Method: MultiNicheNet 2.1 (Browaeys et al., bioRxiv 2023). It performs pseudobulk differential expression (edgeR) at the donor (sample) level
#   and combines group differences of ligand and receptor, expression level, expressed fraction and NicheNet ligand activity (whether downstream target genes change accordingly)
#   into a prioritisation score for each "sender cell - ligand - receptor - receiver cell" combination. Unlike "inferring communication per group and comparing probabilities",
#   it uses the donor as the unit of replication, consistent with the statistical inference in the rest of this work.
#   Prior networks: NicheNet v2 ligand-receptor network (Omnipath integrated version 2023-11-30) and ligand-target matrix (downloaded by 07,
#   the same files as in the official MultiNicheNet tutorial); gene names harmonised to current symbols and passed through make.names as in the tutorial.
#
# Design (three data sets analysed separately, all comparisons within data sets):
#   GSE136831 IPF vs control; GSE135893 IPF vs control; GSE131907 tumour vs normal lung of the same patient (covariate = patient).
#   Sample units as in 23 (donors for GSE136831 and GSE135893, samples for GSE131907). Cell types = the harmonised types of 22,
#   with the cells of the SPP1+ state as a separate "SPP1+ macrophage". At most 300 random cells per "sample x cell type" (fixed seed)
#   to limit memory; pseudobulk sums and expressed fractions are insensitive to this.
#   Parameters are the defaults of the MultiNicheNet tutorial: at least 10 cells per sample and type, expressed fraction threshold 0.05, expressed in at least half of the samples,
#   differential expression threshold |logFC| > 0.5 and P < 0.05 (unadjusted, recommended in the tutorial for data with few samples per group), top 250 target genes.
#
# Criterion for consistent strengthening (pre-specified, the only one): combinations with SPP1+ macrophages as sender or receiver that rank in the top 10% of the case-group
#   prioritisation table of all three data sets (percentile of the prioritisation score among all case-group combinations of that data set).
# Key axis: SPP1 -> CD44 / integrins (ITGAV, ITGB1, ITGB5, ITGA4, ITGA5, ITGA8, ITGA9) -- pseudobulk logFC and P of the ligand in SPP1+ senders and
#   of the receptors in each receiver are reported as direct donor-level evidence.
#
# Input: DIRS$interim/sc_annotated.rds (22), sc_states_Myeloid.rds and DIRS$tables/23_spp1_state.csv (23),
#       lung_counts (20), DIRS$tools/nichenet/ (07)
# How it runs: each data set is computed in a separate R process (the script calls itself with the data set name as argument), and memory is released afterwards; the main process only combines the results.
#   Reason: the full MultiNicheNet result object for GSE136831 is about 9 GB (compressed), and computing the next data set in the same process
#   exhausted the memory of the analysis machine (64 GB) and froze the system (2026-11-04). 8 parallel processes (each holding a copy of the ligand-target matrix).
#   To run one data set alone: Rscript 40_communication.R GSE135893 (working directory = the RStudio project).
# Output: DIRS$interim/multinichenet_<data set>.rds         case-group prioritisation table (with percentiles), cell type differential expression and grouping table of that data set
#       DIRS$tables/40_multinichenet_prioritized.csv   all case-group prioritisations of the three data sets (with percentiles)
#       DIRS$tables/40_consistent_axes.csv              SPP1+-related combinations meeting the consistency criterion (one source of candidate genes for 51)
#       DIRS$tables/40_spp1_axis_de.csv                 pseudobulk differential expression of the key axis
#       DIRS$figures/fig5_communication.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), several hours (about 2 hours for the GSE136831 data set alone).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
COMPARISONS <- data.frame(dataset = c("GSE136831", "GSE135893", "GSE131907"),
                          case = c("IPF", "IPF", "tLung"), ctrl = c("Control", "Control", "nLung"), stringsAsFactors = FALSE)
DS_ARG <- commandArgs(trailingOnly = TRUE)
if (length(DS_ARG) > 1L || (length(DS_ARG) == 1L && !DS_ARG %in% COMPARISONS$dataset))
  stop("The argument should be empty (combine) or one data set name: ", paste(COMPARISONS$dataset, collapse = " / "))
SCRIPT_NAME <- if (length(DS_ARG)) paste0("40_communication_", DS_ARG) else "40_communication"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "BPCells", "multinichenetr", "nichenetr", "SingleCellExperiment", "dplyr", "tibble"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p, " (multinichenetr and nichenetr are installed from GitHub, see 01)")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells); library(dplyr) })
# nichenetr and multinichenetr must be attached with library(): their functions (such as convert_alias_to_symbols, alias_to_symbol_SCE)
# refer directly to lazily loaded package data such as geneinfo_alias_human, and calling them with :: without attaching gives "object 'geneinfo_alias_human' not found"
suppressPackageStartupMessages({ library(nichenetr); library(multinichenetr) })
say_config()
say("multinichenetr ", as.character(packageVersion("multinichenetr")), "; nichenetr ", as.character(packageVersion("nichenetr")))

CAP       <- 300L
TOP_FRAC  <- 0.10
SPP1_LAB  <- "SPP1+ macrophage"
AXIS_REC  <- c("CD44", "ITGAV", "ITGB1", "ITGB5", "ITGA4", "ITGA5", "ITGA8", "ITGA9")
COMPARISONS <- as.data.table(COMPARISONS)
N_WK_MN   <- min(8, N_CORES)                       # number of parallel processes for MultiNicheNet ligand activities (see "How it runs" above)
f_out <- function(ds) file.path(DIRS$interim, sprintf("multinichenet_%s.rds", ds))

if (length(DS_ARG)) {
# ==================== Worker process: one data set only ====================

# ---------- Prior networks (processed as in the official MultiNicheNet tutorial) ----------
nn_dir <- file.path(DIRS$tools, "nichenet")
f_lr <- file.path(nn_dir, "lr_network_human_allInfo_30112033.rds"); f_lt <- file.path(nn_dir, "ligand_target_matrix_nsga2r_final.rds")
for (f in c(f_lr, f_lt)) if (!file.exists(f)) stop("Missing ", f, "; run 07_download_extra.R first")
lr_network <- readRDS(f_lr) %>%
  mutate(ligand = nichenetr::convert_alias_to_symbols(ligand, organism = "human"),
         receptor = nichenetr::convert_alias_to_symbols(receptor, organism = "human")) %>%
  mutate(ligand = make.names(ligand), receptor = make.names(receptor)) %>% distinct(ligand, receptor)
ligand_target_matrix <- readRDS(f_lt)
colnames(ligand_target_matrix) <- make.names(nichenetr::convert_alias_to_symbols(colnames(ligand_target_matrix), organism = "human"))
rownames(ligand_target_matrix) <- make.names(nichenetr::convert_alias_to_symbols(rownames(ligand_target_matrix), organism = "human"))
lr_network <- lr_network %>% filter(ligand %in% colnames(ligand_target_matrix))
ligand_target_matrix <- ligand_target_matrix[, unique(lr_network$ligand)]
say(sprintf("Prior: %d ligand-receptor pairs, %d ligands", nrow(lr_network), ncol(ligand_target_matrix)))

# ---------- Cells ----------
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state
if (length(SPP1_STATE) != 1L) stop("23_spp1_state.csv should have exactly one row")
mk <- readRDS(file.path(DIRS$interim, "sc_annotated.rds"))[celltype != "Unassigned"]
st <- readRDS(file.path(DIRS$interim, "sc_states_Myeloid.rds"))$meta[, .(cell, state)]
mk[st, state := i.state, on = "cell"]
mk[, `:=`(grp = fifelse(dataset == "GSE131907", diagnosis, disease),
          unit = fifelse(dataset == "GSE131907", sample, paste(dataset, donor, sep = ":")))]
mk[, ctype := fifelse(!is.na(state) & state == SPP1_STATE, SPP1_LAB, celltype)]
LAB_OF <- setNames(unique(mk$ctype), make.names(unique(mk$ctype)))             # name after make.names -> original name
if (anyDuplicated(names(LAB_OF))) stop("Cell type names collide after make.names")
counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))

  k <- match(DS_ARG, COMPARISONS$dataset)
  cp <- COMPARISONS[k]
  say(""); say("=== ", cp$dataset, ": ", cp$case, " vs ", cp$ctrl, " ===")
  t0 <- Sys.time()
  d <- mk[dataset == cp$dataset & grp %in% c(cp$case, cp$ctrl)]
  set.seed(SEED + k)
  d <- d[, .SD[sample.int(.N, min(.N, CAP))], by = .(unit, ctype)]
  cnt <- as(counts[, d$cell], "dgCMatrix")
  cd <- S4Vectors::DataFrame(sample_id = make.names(d$unit), group_id = make.names(d$grp), celltype_id = make.names(d$ctype),
                             patient = make.names(d$donor), row.names = d$cell)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = cnt), colData = cd)
  sce <- multinichenetr::alias_to_symbol_SCE(sce, "human") %>% multinichenetr::makenames_SCE()
  say(sprintf("  %d cells (at most %d per sample x cell type), %d samples, %d cell types", ncol(sce), CAP,
              uniqueN(d$unit), uniqueN(d$ctype)))
  case <- make.names(cp$case); ctrl <- make.names(cp$ctrl)
  contrasts_oi <- sprintf("'%s-%s','%s-%s'", case, ctrl, ctrl, case)
  contrast_tbl <- tibble::tibble(contrast = c(paste0(case, "-", ctrl), paste0(ctrl, "-", case)), group = c(case, ctrl))
  out <- with_psock_env(multinichenetr::multi_nichenet_analysis(   # the parallel cluster it builds internally needs with_psock_env (see 00_config.R)
    sce = sce, celltype_id = "celltype_id", sample_id = "sample_id", group_id = "group_id",
    batches = NA, covariates = if (cp$dataset == "GSE131907") "patient" else NA,
    lr_network = lr_network, ligand_target_matrix = ligand_target_matrix,
    contrasts_oi = contrasts_oi, contrast_tbl = contrast_tbl, senders_oi = NULL, receivers_oi = NULL,
    min_cells = 10, fraction_cutoff = 0.05, min_sample_prop = 0.5, scenario = "regular", ligand_activity_down = FALSE,
    logFC_threshold = 0.50, p_val_threshold = 0.05, p_val_adj = FALSE, empirical_pval = FALSE, top_n_target = 250,
    n.cores = as.numeric(N_WK_MN), verbose = FALSE))   # must be double: the multinichenetr source checks is.double()
  pt <- as.data.table(out$prioritization_tables$group_prioritization_tbl)[group == case]
  pt[, pct := frank(-prioritization_score, ties.method = "min") / .N]
  pt[, `:=`(dataset = cp$dataset, sender_lab = LAB_OF[sender], receiver_lab = LAB_OF[receiver])]
  de <- as.data.table(out$celltype_de)[contrast == paste0(case, "-", ctrl)]
  de[, `:=`(dataset = cp$dataset, celltype = LAB_OF[cluster_id])]
  # only the parts used later are stored (the full result object is too large and is not read by later steps)
  saveRDS(list(pt = pt, de = de, grouping_tbl = out$grouping_tbl), f_out(cp$dataset))
  say(sprintf("  case-group prioritisation table: %d combinations, %d involving SPP1+ macrophages; %.1f min", nrow(pt),
              pt[sender_lab == SPP1_LAB | receiver_lab == SPP1_LAB, .N], as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  log_stop()
  quit(save = "no", status = 0)
}

# ==================== Main process: start a worker process for each data set, then combine ====================
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
SELF <- file.path(PROJ_ROOT, "scripts", "40_communication.R")
for (ds in COMPARISONS$dataset) {
  say(""); say("=== ", ds, ": computed in a separate R process (log 40_communication_", ds, "_<time>.log) ===")
  t0 <- Sys.time()
  if (file.exists(f_out(ds))) file.remove(f_out(ds))       # only results written by this worker process are accepted
  rc <- system2(RSCRIPT, c("--no-echo", shQuote(SELF), ds), stdout = "", stderr = "")
  if (rc != 0 || !file.exists(f_out(ds)))
    stop(ds, ": worker process failed (exit code ", rc, "); see in ", DIRS$logs, " the latest 40_communication_", ds, "_*.log")
  say(sprintf("  Done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
o <- lapply(COMPARISONS$dataset, function(ds) readRDS(f_out(ds)))
RES <- rbindlist(lapply(o, `[[`, "pt"), fill = TRUE); DE <- rbindlist(lapply(o, `[[`, "de"), fill = TRUE)
rm(o); invisible(gc())
fwrite(RES, file.path(DIRS$tables, "40_multinichenet_prioritized.csv"))

# ---------- Consistency criterion ----------
say(""); say("=== Consistent strengthening (SPP1+-related combinations in the top ", 100 * TOP_FRAC, "% of the case-group prioritisation in all three data sets) ===")
dsn <- COMPARISONS$dataset
sp <- RES[sender_lab == SPP1_LAB | receiver_lab == SPP1_LAB]
w <- dcast(sp, ligand + receptor + sender_lab + receiver_lab ~ dataset, value.var = "pct")
for (x in setdiff(dsn, names(w))) w[, (x) := NA_real_]
pm <- as.matrix(w[, dsn, with = FALSE])
w[, n_present := rowSums(!is.na(pm))]
w[, consistent := n_present == length(dsn) & rowSums(!is.na(pm) & pm <= TOP_FRAC) == length(dsn)]
w[, pct_sum := rowSums(pm)]
cons <- w[consistent == TRUE][order(pct_sum)]
fwrite(cons, file.path(DIRS$tables, "40_consistent_axes.csv"))
say(sprintf("  SPP1+-related combinations: %d present in all three data sets, %d of them meeting the criterion", sum(w$n_present == length(dsn)), nrow(cons)))
if (nrow(cons)) print(cons[, c("sender_lab", "ligand", "receptor", "receiver_lab", dsn), with = FALSE], digits = 2)

# ---------- Key axis: SPP1 -> CD44 / integrins ----------
say(""); say("=== Key axis: pseudobulk differential expression of SPP1 (SPP1+ macrophages) -> CD44 / integrins (each receiver) ===")
ax <- rbind(DE[gene == "SPP1" & celltype == SPP1_LAB][, role := "ligand in SPP1+ macrophage"],
            DE[gene %in% make.names(AXIS_REC)][, role := "receptor in receiver"], fill = TRUE)
fwrite(ax[, .(dataset, role, gene, celltype, logFC, p_val, p_adj)], file.path(DIRS$tables, "40_spp1_axis_de.csv"))
axp <- RES[ligand == "SPP1" & sender_lab == SPP1_LAB & receptor %in% make.names(AXIS_REC)]
if (nrow(axp)) print(dcast(axp, receptor + receiver_lab ~ dataset, value.var = "pct")[order(receptor)], digits = 2) else
  say("  No SPP1 -> CD44 / integrin combination sent by SPP1+ macrophages in the prioritisation tables of all three data sets (failed the expression filter)")

# ---------- Figures ----------
say(""); say("=== Figures ===")
top_ids <- if (nrow(cons)) head(cons, 40) else head(w[n_present == length(dsn)][order(pct_sum)], 30)
pd <- melt(top_ids[, c("ligand", "receptor", "sender_lab", "receiver_lab", dsn), with = FALSE],
           id.vars = c("ligand", "receptor", "sender_lab", "receiver_lab"), variable.name = "dataset", value.name = "pct")
pd[, lab := sprintf("%s (%s) \u2192 %s (%s)", ligand, sender_lab, receptor, receiver_lab)]
pd[, lab := factor(lab, rev(unique(lab)))]
p1 <- ggplot(pd, aes(dataset, lab, fill = 100 * pct)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f", 100 * pct)), size = 2.3) +
  scale_fill_gradient(low = PAL[2], high = "white", limits = c(0, 100), name = "Percentile\n(lower = higher\npriority)") +
  labs(x = NULL, y = NULL, title = if (nrow(cons)) "A  SPP1+ macrophage interactions in the top 10% in all three datasets" else
         "A  Highest-ranked SPP1+ macrophage interactions (none in the top 10% of all three)") +
  theme_paper(8)
pa <- ax[!is.na(logFC)]
pa[, lab := fifelse(role == "ligand in SPP1+ macrophage", "SPP1 (SPP1+ macrophage)", paste0(gene, " (", celltype, ")"))]
pa <- pa[lab %in% pa[, .N, by = lab][N == length(dsn), lab]]
p2 <- ggplot(pa, aes(logFC, reorder(lab, logFC), colour = dataset, shape = p_val < 0.05)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") + geom_point(size = 1.5) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "P < 0.05", `FALSE` = "n.s."), name = NULL) +
  scale_colour_manual(values = PAL[1:3], name = NULL) +
  labs(x = "Pseudobulk logFC (case vs control)", y = NULL, title = "B  SPP1 \u2192 CD44 / integrin axis, donor level") +
  theme_paper(8) + theme(legend.position = "bottom")
save_fig(p1 | p2, "fig5_communication", width = 14, height = max(5, 0.18 * max(uniqueN(pd$lab), uniqueN(pa$lab)) + 2))
log_stop()
