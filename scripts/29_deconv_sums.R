# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 29: count sums for the deconvolution reference (prerequisite of 30)
#
# The raw counts of 488,328 annotated cells are summed by two groupings and stored in one intermediate file for building the reference and the leave-one-data-set-out validation in 30:
#   (1) reference groups: reference state x data set. Reference cell types = the 26 types of 22, with the SPP1+ state selected in 23 (23_spp1_state.csv)
#       as a separate "SPP1+ macrophage";
#       reference states = the myeloid and stromal states of 23 (within their type), malignant cells by patient, a single state for every other type.
#   (2) pseudobulk groups: each single-cell sample (all annotated cells summed), and the true number of cells of each reference type in each sample.
#   (3) reference type x sample sums of GSE131907: for the "leave-one-patient-out" validation within lung adenocarcinoma in 30 -- the reference contains the malignant cells of the other patients,
#       consistent with the reference actually used for the tumour bulk cohorts; no cell of the held-out patient (malignant or non-malignant) enters the reference.
# Genes: mitochondrial, ribosomal protein, haemoglobin and Y-specific genes (PAR genes kept) and XIST removed,
#       as well as surfactant protein and secretoglobin genes listed as ambient RNA contaminants in 23.
#
# The count sums depend only on cell labels, not on the deconvolution reference chosen; as a separate step they need not be recomputed when 30 changes the reference design.
#
# Input: DIRS$interim/sc_annotated.rds (22), sc_states_<Myeloid|Stromal>.rds and DIRS$tables/23_spp1_state.csv (23), bpcells/lung_counts (20),
#       DIRS$raw/TCGA/gencode.v36.annotation.gtf.gene.probemap (06, to identify Y-specific genes)
# Output: DIRS$interim/deconv_sums.rds   list(GS, grp_tab, PB, pb_tab, truth, genes, GS131, tab131)
# Environment: Windows + RStudio (project RStudio project), about 1 minute.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "29_deconv_sums"
log_start(SCRIPT_NAME)
for (p in c("data.table", "Matrix", "BPCells"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p)
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells) })
say_config()

SPP1_LABEL    <- "SPP1+ macrophage"
LINEAGE_TYPES <- c("Macrophage", "Monocyte", "cDC", "Fibroblast", "Myofibroblast", "Pericyte", "Smooth muscle", "Mesothelial")
AMBIENT <- c("SFTPC", "SFTPB", "SFTPA1", "SFTPA2", "SFTPD", "SCGB1A1", "SCGB3A1", "SCGB3A2", "HBB", "HBA1", "HBA2")

in_files <- c(file.path(DIRS$interim, c("sc_annotated.rds", "sc_states_Myeloid.rds", "sc_states_Stromal.rds")),
              file.path(DIRS$tables, "23_spp1_state.csv"),
              file.path(DIRS$raw, "TCGA", "gencode.v36.annotation.gtf.gene.probemap"))
miss <- in_files[!file.exists(in_files)]
if (length(miss)) stop("Missing input files:\n  ", paste(miss, collapse = "\n  "))
if (!dir.exists(file.path(DIRS$interim, "bpcells", "lung_counts"))) stop("Missing BPCells count directory lung_counts (20)")
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state
if (length(SPP1_STATE) != 1L) stop("23_spp1_state.csv should have exactly one row")
say("SPP1+ state: ", SPP1_STATE)

# ---------- Gene filtering ----------
pm <- fread(file.path(DIRS$raw, "TCGA", "gencode.v36.annotation.gtf.gene.probemap"))
if (!all(c("id", "gene", "chrom") %in% names(pm))) stop("Unexpected column names of the probemap: ", paste(names(pm), collapse = ", "))
chrY_only <- setdiff(pm[chrom == "chrY", unique(gene)], pm[chrom == "chrX", unique(gene)])
drop_gene <- function(g) grepl("^MT-", g) | grepl("^RP[SL][0-9]+[A-Z]?[0-9]*$", g) | grepl("^RPLP[0-2]$", g) |
  grepl("^HB[ABDEGMQZ][0-9]*$", g) | g %in% c(chrY_only, "XIST", AMBIENT)

# ---------- Reference labels ----------
mk <- readRDS(file.path(DIRS$interim, "sc_annotated.rds"))
setDT(mk)
mk <- mk[celltype != "Unassigned"]
st <- rbindlist(lapply(c("Myeloid", "Stromal"), function(ln)
  as.data.table(readRDS(file.path(DIRS$interim, sprintf("sc_states_%s.rds", ln)))$meta)[, .(cell, state)]))
if (anyDuplicated(st$cell)) stop("Duplicated cells in the myeloid and stromal state tables")
mk[st, state := i.state, on = "cell"]
n_nostate <- mk[celltype %in% LINEAGE_TYPES & is.na(state), .N]
if (n_nostate > 0) stop(n_nostate, " myeloid/stromal cells have no state label from 23")
mk[, ref_type := fifelse(!is.na(state) & state == SPP1_STATE, SPP1_LABEL, celltype)]
mk[, ref_state := fifelse(!is.na(state), paste(ref_type, state, sep = " | "),
                          fifelse(ref_type == "Malignant", paste("Malignant", donor, sep = " | "), ref_type))]
say(sprintf("%s annotated cells, %d reference cell types, %d original states", format(nrow(mk), big.mark = ","),
            uniqueN(mk$ref_type), uniqueN(mk$ref_state)))

counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
genes <- rownames(counts)[!drop_gene(rownames(counts))]
say(sprintf("Genes: %d common, %d after filtering", nrow(counts), length(genes)))
pb_sum <- function(cells, groups) {
  r <- pseudobulk_matrix(counts[genes, cells], groups, method = "sum", threads = N_CORES)
  if (is.list(r)) r <- r$sum
  r
}
t0 <- Sys.time()
mk[, grp := paste(ref_state, dataset, sep = " @ ")]
grp_tab <- mk[, .(n = .N), by = .(grp, ref_type, ref_state, dataset)]
GS <- pb_sum(mk$cell, mk$grp)
if (!setequal(colnames(GS), grp_tab$grp)) stop("Column names of the reference sums differ from the group table")
GS <- GS[, grp_tab$grp]
mk[, pb := paste(dataset, sample, sep = " @ ")]
pb_tab <- mk[, .(n = .N), by = .(pb, dataset, sample, donor, disease, diagnosis)]
if (anyDuplicated(pb_tab$pb)) stop("A sample corresponds to several donors or disease labels; leave-one-patient-out validation is impossible")
PB <- pb_sum(mk$cell, mk$pb)
if (!setequal(colnames(PB), pb_tab$pb)) stop("Column names of the pseudobulk sums differ from the sample table")
PB <- PB[, pb_tab$pb]
truth <- mk[, .N, by = .(pb, ref_type)]
m131 <- mk[dataset == "GSE131907"]
m131[, grp_s := paste(ref_type, sample, sep = " @ ")]
tab131 <- m131[, .(n = .N), by = .(grp_s, ref_type, sample, donor)]
GS131 <- pb_sum(m131$cell, m131$grp_s)
if (!setequal(colnames(GS131), tab131$grp_s)) stop("Column names of the GSE131907 type x sample sums differ from the group table")
GS131 <- GS131[, tab131$grp_s]
if (abs(sum(GS131) - sum(GS[, grp_tab$dataset == "GSE131907"])) > 1e-6 * sum(GS131)) stop("Count totals of the two GSE131907 sums differ")
say(sprintf("%d reference groups, %d pseudobulk samples, %.1f min", ncol(GS), ncol(PB),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# Self-check: the count totals of the two groupings must be equal (same cells, same genes)
if (abs(sum(GS) - sum(PB)) > 1e-6 * sum(GS)) stop("Count totals of the two groupings differ")
saveRDS(list(GS = GS, grp_tab = grp_tab, PB = PB, pb_tab = pb_tab, truth = truth, genes = genes,
             GS131 = GS131, tab131 = tab131),
        file.path(DIRS$interim, "deconv_sums.rds"))
say("Written: ", file.path(DIRS$interim, "deconv_sums.rds"))
log_stop()
