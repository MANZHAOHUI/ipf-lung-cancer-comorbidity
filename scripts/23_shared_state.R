# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 23: cellular layer -- cell types and cell states shifted in the same direction in both diseases (route A: Harmony space)
#
# Question: which cell types and cell states change in the same direction in IPF relative to its controls and in LUAD relative to its controls?
#
# Contrasts (each only within one data set; control types are not mixed):
#   IPF_GSE136831       IPF vs healthy donor lung (unit = donor; counts of several libraries of one donor summed)
#   IPF_GSE135893       IPF vs non-fibrotic control lung (unit = donor)
#   LUAD_GSE131907      primary tumour tLung vs distant normal lung nLung of the same patient (unit = sample, paired by patient);
#                       biopsies of advanced tumours tL/B are sampled differently and do not enter this contrast
#   COPD_GSE136831      COPD vs healthy donor lung (negative-control disease)
#   OtherILD_GSE135893  other ILD vs non-fibrotic control lung (negative-control disease)
#
# Compositional test: the propeller method (Phipson 2022 Bioinformatics) -- logit-transformed proportion of each class within each unit
#   (0.5 added to counts), limma linear model + robust empirical Bayes, BH correction within each family. The implementation is the same as speckle::propeller.ttest,
#   written directly with limma so that a pairing factor can be added. Units with < 20 cells are not included in that contrast.
#   Effect size: difference in logit proportion from the limma model (case - control; within-patient difference for paired contrasts) and its 95% confidence interval
#   (coefficient ± t quantile x empirical-Bayes moderated standard error), from the same model as the test statistic t, so the directions always agree;
#   mean proportions of each group are reported descriptively. Paired contrasts also report the "effective pairs" (patients whose tumour and normal samples both pass the cell threshold).
#
# Two levels:
#   (1) cell types: share of each type within its compartment (e.g. macrophages among myeloid cells), avoiding overall shifts
#       caused by different degrees of immune infiltration
#   (2) cell states: for myeloid cells (macrophages, monocytes, cDC) and stromal cells (fibroblasts, myofibroblasts, pericytes, smooth muscle, mesothelium) separately,
#       re-selection of highly variable genes, PCA, Harmony (batch = sample), neighbour graph (HNSW, k = 20, ef = 100), Leiden (resolution 0.5, iterated to convergence)
#       gives the states (isolated small clusters with fewer than 10 cells merge into the neighbour-majority state); the share of each state within its lineage is tested
#
# Criterion for a shared shift (the only one): FDR < 0.05 in all three contrasts IPF_GSE136831, IPF_GSE135893 and LUAD_GSE131907,
#   with the same sign of the difference in logit proportion (equivalent to t). Results of the negative-control diseases are reported but do not enter the criterion.
#
# Identification of the SPP1+ state (pre-specified, independent of the compositional tests): the myeloid state with the highest mean SPP1 expression (log-normalised) in which SPP1 is
#   among the top 30 marker genes; otherwise the script stops. The result is written to 23_spp1_state.csv, read by 24, 29, 30, 40 and 51.
# Denominator sensitivity of the SPP1+ state: besides "share of the myeloid lineage", three other denominators are compared -- share of all cells, of all immune cells,
#   and of non-alveolar macrophages (SPP1+ cells + the other macrophages whose HLCA label in 22 is not alveolar macrophage). Each denominator tests one proportion,
#   with a linear model of the empirical logit (0.5 added to counts; patient fixed effects for paired contrasts), reporting difference, 95% CI and P.
#
# State marker genes: BPCells Wilcoxon (state vs the rest of the same lineage), ranked by difference in mean log expression, top 30;
#   common ambient RNA genes of lung tissue (surfactant proteins, secretoglobins, haemoglobins) and mitochondrial and ribosomal protein genes are not used as markers.
#
# Input: DIRS$interim/sc_annotated.rds (22), DIRS$interim/sc_integrated.rds (21), lung_counts (20)
# Output:
#   DIRS$interim/sc_states_<Myeloid|Stromal>.rds   states, Harmony embedding and UMAP of the cells of each lineage
#   DIRS$tables/23_celltype_da.csv                 compositional tests at the cell type level (5 contrasts)
#   DIRS$tables/23_state_da.csv                    compositional tests at the cell state level (5 contrasts)
#   DIRS$tables/23_state_composition.csv           cells and author cell type composition of each state
#   DIRS$tables/23_state_markers.csv               top 30 marker genes of each state
#   DIRS$tables/23_shared.csv                      cell types and states meeting the shared-shift criterion
#   DIRS$tables/23_spp1_state.csv                  ID of the SPP1+ state and the basis of its identification
#   DIRS$tables/23_spp1_denominators.csv           comparisons of the SPP1+ state under four denominators
#   DIRS$figures/fig4_shared_states.(png|pdf), figS_state_umap.(png|pdf)
#
# Environment: Windows + RStudio (project RStudio project), about 40-60 minutes.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "23_shared_state"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(BPCells); library(limma); library(harmony); library(uwot)
})
say_config()
set.seed(SEED)

MIN_CELLS_UNIT <- 20L
FDR_CUT        <- 0.05
N_HVG_SUB      <- 2000L
N_PC_SUB       <- 30L
RES_SUB        <- 0.5
MIN_STATE      <- 10L     # Leiden clusters with fewer cells (isolated cells in the SNN graph) merge into the neighbour-majority state
LINEAGES <- list(Myeloid = c("Macrophage", "Monocyte", "cDC"),
                 Stromal = c("Fibroblast", "Myofibroblast", "Pericyte", "Smooth muscle", "Mesothelial"))
AMBIENT <- c("SFTPC", "SFTPB", "SFTPA1", "SFTPA2", "SFTPD", "SCGB1A1", "SCGB3A1", "SCGB3A2", "HBB", "HBA1", "HBA2")
CONTRASTS <- data.table(
  name    = c("IPF_GSE136831", "IPF_GSE135893", "LUAD_GSE131907", "COPD_GSE136831", "OtherILD_GSE135893"),
  dataset = c("GSE136831", "GSE135893", "GSE131907", "GSE136831", "GSE135893"),
  case    = c("IPF", "IPF", "tLung", "COPD", "OtherILD"),
  ctrl    = c("Control", "Control", "nLung", "Control", "Control"),
  role    = c("primary", "primary", "primary", "negative_control", "negative_control"))
PRIMARY <- CONTRASTS[role == "primary"]$name

mk <- readRDS(file.path(DIRS$interim, "sc_annotated.rds"))
integ <- readRDS(file.path(DIRS$interim, "sc_integrated.rds"))
counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
mk <- mk[celltype != "Unassigned"]
# Grouping: GSE131907 by diagnosis (tLung / nLung / tL/B), the others by disease;
# unit of comparison: sample for GSE131907 (one tumour and one normal sample per patient, paired by patient), donor for the others
mk[, grp := fifelse(dataset == "GSE131907", diagnosis, disease)]
mk[, unit := fifelse(dataset == "GSE131907", sample, paste(dataset, donor, sep = ":"))]
say(sprintf("Read: %d classified cells", nrow(mk)))

# ---------- Compositional tests (propeller method) ----------
da_test <- function(cells, cluster_col, restrict = NULL) {
  out <- list()
  for (k in seq_len(nrow(CONTRASTS))) {
    cs <- CONTRASTS[k]
    d <- cells[dataset == cs$dataset & grp %in% c(cs$case, cs$ctrl)]
    if (!is.null(restrict)) d <- d[get(cluster_col) %in% restrict[[cs$dataset]]]
    if (nrow(d) == 0L || uniqueN(d[[cluster_col]]) < 2L) next   # e.g. the malignant compartment has a single type, only in GSE131907
    tab <- as.matrix(dcast(d[, .N, by = c("unit", cluster_col)], as.formula(paste("unit ~", cluster_col)),
                           value.var = "N", fill = 0), rownames = "unit")
    tab <- tab[rowSums(tab) >= MIN_CELLS_UNIT, , drop = FALSE]
    info <- unique(d[, .(unit, grp, donor)])[match(rownames(tab), unit)]
    n_case <- sum(info$grp == cs$case); n_ctrl <- sum(info$grp == cs$ctrl)
    if (n_case < 3 || n_ctrl < 3 || ncol(tab) < 2) next
    props <- tab / rowSums(tab)
    pseudo <- (tab + 0.5) / rowSums(tab + 0.5)
    y <- t(log(pseudo / (1 - pseudo)))
    group <- factor(info$grp, levels = c(cs$ctrl, cs$case))
    if (cs$dataset == "GSE131907") {
      patient <- factor(info$donor)
      design <- model.matrix(~ 0 + group + patient)
    } else design <- model.matrix(~ 0 + group)
    cont <- c(-1, 1, rep(0, ncol(design) - 2))
    fit <- eBayes(contrasts.fit(lmFit(y, design), contrasts = cont), robust = ncol(tab) > 2)
    se <- sqrt(fit$s2.post) * fit$stdev.unscaled[, 1]
    qt_ <- qt(0.975, fit$df.total)
    m_case <- colMeans(props[group == cs$case, , drop = FALSE])
    m_ctrl <- colMeans(props[group == cs$ctrl, , drop = FALSE])
    n_pairs <- if (cs$dataset == "GSE131907") sum(table(info$donor[info$grp %in% c(cs$case, cs$ctrl)]) == 2L) else NA_integer_
    out[[cs$name]] <- data.table(contrast = cs$name, role = cs$role, cluster = colnames(tab),
                                 n_case = n_case, n_ctrl = n_ctrl, n_pairs = n_pairs, prop_case = m_case, prop_ctrl = m_ctrl,
                                 diff_logit = fit$coefficients[, 1], ci_lo = fit$coefficients[, 1] - qt_ * se,
                                 ci_hi = fit$coefficients[, 1] + qt_ * se, t = fit$t[, 1], p = fit$p.value[, 1],
                                 fdr = p.adjust(fit$p.value[, 1], "BH"))
  }
  rbindlist(out)
}
shared_rule <- function(da) {
  w <- da[contrast %in% PRIMARY, .(n_sig = sum(fdr < FDR_CUT), n_up = sum(t > 0), n = .N), by = cluster]
  w[n == length(PRIMARY) & n_sig == length(PRIMARY) & (n_up == 0 | n_up == n),
    .(cluster, direction = fifelse(n_up == n, "up in both diseases", "down in both diseases"))]
}

# ---------- (1) Cell type level ----------
say(""); say("=== (1) Share of cell types within their compartment ===")
# Only types annotated by the authors of that data set are tested: e.g. the GSE131907 authors have no basal, goblet or aberrant basaloid cells;
# in that data set these types come only from neighbour assignment in 22 (few cells) and cannot support a tumour vs normal comparison
AUTHOR_TYPES <- lapply(split(mk[celltype_author != "Unassigned"]$celltype_author,
                             mk[celltype_author != "Unassigned"]$dataset), unique)
ct_da <- rbindlist(lapply(setdiff(unique(mk$compartment), "Unassigned"), function(cp) {
  x <- da_test(mk[compartment == cp], "celltype", restrict = AUTHOR_TYPES)
  if (nrow(x)) x[, compartment := cp]
  x
}))
fwrite(ct_da, file.path(DIRS$tables, "23_celltype_da.csv"))
ct_shared <- shared_rule(ct_da)
say(sprintf("  Cell types with FDR < %.2f and the same direction in all three main contrasts: %s", FDR_CUT,
            if (nrow(ct_shared)) paste(sprintf("%s (%s)", ct_shared$cluster, ct_shared$direction), collapse = "; ") else "none"))
print(dcast(ct_da, compartment + cluster ~ contrast, value.var = "diff_logit")[order(compartment)], digits = 2)

# ---------- (2) Cell states ----------
select_hvg <- function(norm, ds, n) {          # same rule as in 21: binned dispersion z scores within data sets, combined by number of selections and median rank
  excl <- grepl("^MT-|^RPL[0-9]|^RPS[0-9]", rownames(norm)) | rownames(norm) %in% AMBIENT
  hr <- rbindlist(lapply(unique(ds), function(d) {
    st <- matrix_stats(norm[, ds == d], row_stats = "variance", threads = N_CORES)$row_stats
    mu <- st["mean", ]; vr <- st["variance", ]
    ok <- mu > 0 & !excl
    disp <- log(vr[ok] / mu[ok])
    z <- ave(disp, cut(mu[ok], breaks = 20), FUN = function(x) if (length(x) > 1 && sd(x) > 0) (x - mean(x)) / sd(x) else 0)
    data.table(gene = names(z), rank = as.numeric(rank(-z, ties.method = "first")))   # converted to double: with an even number of data sets median returns double
  }))
  sel <- hr[, .(n_ds = sum(rank <= n), med_rank = median(rank)), by = gene][order(-n_ds, med_rank)]
  head(sel$gene, n)
}
leiden_edges <- function(knn, r) {              # as in 21: graph built directly from the SNN edge list, avoiding an n x n matrix
  snn <- knn_to_snn_graph(knn, return_type = "list")
  g <- igraph::make_graph(as.vector(rbind(snn$i + 1L, snn$j + 1L)), n = snn$dim, directed = FALSE)
  igraph::E(g)$weight <- snn$weight
  arg <- if ("resolution" %in% names(formals(igraph::cluster_leiden))) "resolution" else "resolution_parameter"
  set.seed(SEED)
  a <- list(g, objective_function = "modularity", n_iterations = -1); a[[arg]] <- r
  as.integer(igraph::membership(do.call(igraph::cluster_leiden, a)))
}

state_da <- list(); state_comp <- list(); state_mark <- list(); state_umap <- list()
for (ln in names(LINEAGES)) {
  say(""); say("=== (2) ", ln, " cell states ===")
  t0 <- Sys.time()
  m <- mk[celltype %in% LINEAGES[[ln]]]
  cnt <- counts[integ$genes_kept, m$cell]
  norm <- log1p(multiply_cols(cnt, 1e4 / m$nCount))
  hvg <- select_hvg(norm, m$dataset, N_HVG_SUB)
  nh <- write_matrix_memory(norm[hvg, ], compress = FALSE)
  st <- matrix_stats(nh, row_stats = "variance", threads = N_CORES)$row_stats
  sv <- svds((nh - st["mean", ]) / sqrt(st["variance", ]), k = N_PC_SUB, threads = N_CORES)
  pca <- multiply_cols(sv$v, sv$d); dimnames(pca) <- list(m$cell, paste0("PC", seq_len(N_PC_SUB)))
  rm(nh); invisible(gc())
  harm <- harmony::RunHarmony(pca, meta_data = data.frame(sample = m$sample), vars_use = "sample",
                              ncores = N_CORES, verbose = FALSE)
  if (!identical(dim(harm), dim(pca))) harm <- t(harm)
  dimnames(harm) <- dimnames(pca)
  knn <- knn_hnsw(harm, k = 20L, ef = 100L, threads = 1L, verbose = FALSE)   # single thread: multithreaded HNSW is non-deterministic, see 21
  cl <- leiden_edges(knn, RES_SUB)
  # After edges below the shared-neighbour threshold are removed from the SNN graph, a few cells have no edges and Leiden puts each into a cluster of 1 cell.
  # These cells are assigned to the most frequent (non-tiny) state among their 19 neighbours.
  sz <- table(cl); tiny <- as.integer(names(sz)[sz < MIN_STATE])
  if (length(tiny)) {
    who <- which(cl %in% tiny)
    nbs <- data.table(i = rep(who, ncol(knn$idx) - 1L), s = cl[as.vector(knn$idx[who, -1L, drop = FALSE])])
    nbs <- nbs[!(s %in% tiny), .N, by = .(i, s)][order(i, -N, s)][, .SD[1], by = i]
    cl[nbs$i] <- nbs$s
    say(sprintf("  %d tiny clusters (< %d cells, %d cells in total) merged into the neighbour-majority state; %d cells whose neighbours are all in tiny clusters keep their cluster",
                length(tiny), MIN_STATE, length(who), length(who) - nrow(nbs)))
  }
  # states numbered by decreasing size: Myeloid_S01 is the largest state
  lv <- names(sort(table(cl), decreasing = TRUE))
  m[, state := sprintf("%s_S%02d", ln, match(as.character(cl), lv))]
  um <- uwot::umap(harm, nn_method = list(idx = knn$idx, dist = knn$dist), n_threads = N_CORES,
                   min_dist = 0.3, seed = SEED, verbose = FALSE)
  m[, `:=`(sUMAP_1 = um[, 1], sUMAP_2 = um[, 2])]
  say(sprintf("  %d cells, %d highly variable genes, %d states; %.1f min", nrow(m), length(hvg), uniqueN(m$state),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(list(meta = m[, .(cell, dataset, sample, donor, disease, diagnosis, celltype, state, sUMAP_1, sUMAP_2)],
               harmony = harm, hvg = hvg, knn = knn), file.path(DIRS$interim, sprintf("sc_states_%s.rds", ln)))
  state_umap[[ln]] <- m[, .(lineage = ln, cell, state, celltype, disease, sUMAP_1, sUMAP_2)]

  # State composition: cells, cells per data set, author cell type composition
  comp <- m[, .(cells = .N, GSE136831 = sum(dataset == "GSE136831"), GSE135893 = sum(dataset == "GSE135893"),
                GSE131907 = sum(dataset == "GSE131907")), by = state]
  ctc <- m[, .N, by = .(state, celltype)][, share := N / sum(N), by = state][order(state, -N)]
  ctc <- ctc[, .(celltype_mix = paste(sprintf("%s %.0f%%", celltype, 100 * share)[share >= 0.05], collapse = "; ")), by = state]
  hl <- m[, .N, by = .(state, hlca_label)][, share := N / sum(N), by = state][order(state, -N)]
  hl <- hl[, .(hlca_mix = paste(sprintf("%s %.0f%%", hlca_label, 100 * share)[share >= 0.05], collapse = "; ")), by = state]
  state_comp[[ln]] <- comp[ctc, on = "state"][hl, on = "state"][, lineage := ln][order(state)]
  # Mean SPP1 expression in each state (for the pre-specified identification of the SPP1+ state)
  if (ln == "Myeloid") {
    if (!"SPP1" %in% rownames(norm)) stop("SPP1 is not in the gene table")
    spp1_mean <- data.table(state = m$state, x = as.numeric(as.matrix(norm["SPP1", ])))[, .(spp1_mean = mean(x), cells = .N), by = state]
  }

  # Compositional tests
  x <- da_test(m, "state"); x[, lineage := ln]
  state_da[[ln]] <- x

  # Marker genes
  t0 <- Sys.time()
  mf <- as.data.table(marker_features(norm, m$state))
  mf[, p_adj := p.adjust(p_val_raw, "BH"), by = foreground]
  mf[, diff_logexp := foreground_mean - background_mean]
  mf <- mf[!(feature %in% AMBIENT) & !grepl("^MT-|^RPL[0-9]|^RPS[0-9]", feature) & p_adj < 0.05 & diff_logexp > 0]
  setorder(mf, foreground, -diff_logexp)
  state_mark[[ln]] <- mf[, head(.SD, 30), by = foreground][, lineage := ln]
  say(sprintf("  Marker genes: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(norm, cnt); invisible(gc())
}
state_da <- rbindlist(state_da); state_comp <- rbindlist(state_comp); state_mark <- rbindlist(state_mark)

# ---------- Identification of the SPP1+ state (pre-specified rule, independent of the compositional tests) ----------
say(""); say("=== Identification of the SPP1+ state ===")
setorder(spp1_mean, -spp1_mean)
print(head(spp1_mean, 5), digits = 3)
top_st <- spp1_mean$state[1]
in_top30 <- "SPP1" %in% state_mark[foreground == top_st, feature]
if (!in_top30) stop(top_st, " has the highest mean SPP1 expression, but SPP1 is not among its top 30 marker genes; the pre-specified criterion is not met")
SPP1_STATE <- top_st
fwrite(data.table(state = SPP1_STATE, spp1_mean = spp1_mean$spp1_mean[1], next_state = spp1_mean$state[2],
                  next_spp1_mean = spp1_mean$spp1_mean[2], cells = spp1_mean$cells[1],
                  rule = "myeloid state with the highest mean log-normalised SPP1 and SPP1 among its top-30 markers"),
       file.path(DIRS$tables, "23_spp1_state.csv"))
say(sprintf("  SPP1+ state: %s (mean SPP1 %.2f; next highest %s %.2f)", SPP1_STATE, spp1_mean$spp1_mean[1], spp1_mean$state[2],
            spp1_mean$spp1_mean[2]))

# ---------- Denominator sensitivity of the SPP1+ state ----------
say(""); say("=== SPP1+ state: four denominators ===")
mst <- rbindlist(lapply(names(LINEAGES), function(ln) readRDS(file.path(DIRS$interim, sprintf("sc_states_%s.rds", ln)))$meta[, .(cell, state)]))
mk[mst, state := i.state, on = "cell"]
mk[, is_spp1 := !is.na(state) & state == SPP1_STATE]
IMMUNE_CP <- unique(mk[celltype %in% c("Macrophage", "Monocyte", "cDC", "T cell", "B cell"), compartment])
# HLCA alveolar macrophage labels look like "Alveolar macrophages", "Alveolar Mφ CCL3+", "Alveolar Mφ proliferating"; the labels actually matched are written to the log
mk[, alveolar := grepl("^alveolar", tolower(hlca_label)) & !grepl("fibroblast|epithel|type", tolower(hlca_label))]
DEN <- list(`myeloid lineage` = quote(celltype %in% LINEAGES$Myeloid),
            `all cells` = quote(!is.na(cell)),
            `all immune cells` = quote(compartment %in% IMMUNE_CP),
            `non-alveolar macrophages` = quote(is_spp1 | (celltype == "Macrophage" & !alveolar)))
say("  Immune compartments: ", paste(IMMUNE_CP, collapse = ", "), "; HLCA alveolar macrophage labels: ",
    paste(unique(mk[alveolar == TRUE, hlca_label]), collapse = ", "))
den_tab <- rbindlist(lapply(names(DEN), function(dn) {
  rbindlist(lapply(seq_len(nrow(CONTRASTS)), function(k) {
    cs <- CONTRASTS[k]
    d <- mk[dataset == cs$dataset & grp %in% c(cs$case, cs$ctrl)]
    d <- d[, .(n_den = sum(eval(DEN[[dn]])), n_spp1 = sum(is_spp1 & eval(DEN[[dn]]))), by = .(unit, grp, donor)]
    d <- d[n_den >= MIN_CELLS_UNIT]
    d[, `:=`(y = log((n_spp1 + 0.5) / (n_den - n_spp1 + 0.5)), is_case = grp == cs$case)]
    if (sum(d$is_case) < 3 || sum(!d$is_case) < 3) return(NULL)
    f <- if (cs$dataset == "GSE131907") lm(y ~ is_case + factor(donor), data = d) else lm(y ~ is_case, data = d)
    co <- summary(f)$coefficients["is_caseTRUE", ]; ci <- confint(f)["is_caseTRUE", ]
    data.table(denominator = dn, contrast = cs$name, role = cs$role, n_case = sum(d$is_case), n_ctrl = sum(!d$is_case),
               prop_case = mean(d[is_case == TRUE, n_spp1 / n_den]), prop_ctrl = mean(d[is_case == FALSE, n_spp1 / n_den]),
               diff_logit = co[[1]], ci_lo = ci[[1]], ci_hi = ci[[2]], p = co[[4]])
  }))
}))
fwrite(den_tab, file.path(DIRS$tables, "23_spp1_denominators.csv"))
print(den_tab[, .(denominator, contrast, n_case, n_ctrl, prop_case = signif(prop_case, 3), prop_ctrl = signif(prop_ctrl, 3),
                  diff_logit = round(diff_logit, 2), ci = sprintf("%.2f to %.2f", ci_lo, ci_hi), p = signif(p, 2))])
top5 <- state_mark[, .(top_markers = paste(head(feature, 5), collapse = ", ")), by = .(state = foreground)]
state_comp <- top5[state_comp, on = "state"]
fwrite(state_da, file.path(DIRS$tables, "23_state_da.csv"))
fwrite(state_comp, file.path(DIRS$tables, "23_state_composition.csv"))
fwrite(state_mark[, .(lineage, state = foreground, gene = feature, foreground_mean, background_mean,
                      diff_logexp, p_adj)], file.path(DIRS$tables, "23_state_markers.csv"))

st_shared <- shared_rule(state_da)
shared <- rbind(ct_shared[, level := "celltype"], st_shared[, level := "state"])
shared <- merge(shared, dcast(rbind(ct_da[, .(cluster, contrast, diff_logit)], state_da[, .(cluster, contrast, diff_logit)]),
                              cluster ~ contrast, value.var = "diff_logit"), by = "cluster", all.x = TRUE)
shared <- merge(shared, state_comp[, .(cluster = state, cells, celltype_mix, hlca_mix, top_markers)], by = "cluster", all.x = TRUE)
fwrite(shared, file.path(DIRS$tables, "23_shared.csv"))
say(""); say("=== Shared-shift criterion (FDR < ", FDR_CUT, " and the same direction in all three main contrasts) ===")
if (nrow(shared)) print(shared[, .(level, cluster, direction, cells, celltype_mix, top_markers)]) else say("  none")
say(""); say("Composition and change in share of each state (difference in logit proportion):")
print(merge(state_comp[, .(state, cells, celltype_mix, hlca_mix, top_markers)],
            dcast(state_da, cluster ~ contrast, value.var = "diff_logit"), by.x = "state", by.y = "cluster"),
      digits = 2)

# ---------- Figures ----------
say(""); say("=== Figures ===")
hm <- rbind(ct_da[, .(level = "Cell type (within compartment)", cluster, contrast, diff_logit, fdr)],
            state_da[, .(level = paste(lineage, "states"), cluster, contrast, diff_logit, fdr)])
hm[, contrast := factor(contrast, CONTRASTS$name)]
hm[, star := fcase(fdr < 0.001, "***", fdr < 0.01, "**", fdr < 0.05, "*", default = "")]
hm[, lr := pmax(pmin(diff_logit, 3), -3)]
hm[, shared_flag := cluster %in% shared$cluster]
hm[, label := fifelse(shared_flag, paste0(cluster, "  \u25C6"), cluster)]
hm[cluster == SPP1_STATE, label := paste0(label, "  (SPP1+)")]
p_hm <- ggplot(hm, aes(contrast, label, fill = lr)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = star), size = 2.4, vjust = 0.75) +
  facet_grid(level ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = PAL[1], mid = "white", high = PAL[2], midpoint = 0, limits = c(-3, 3),
                       name = "logit difference\n(case \u2212 control)") +
  geom_vline(xintercept = 3.5, linewidth = 0.4, colour = "grey30") +
  labs(x = NULL, y = NULL, title = "Compositional shifts in IPF and LUAD versus their own controls",
       caption = paste0("FDR: * < 0.05, ** < 0.01, *** < 0.001 (propeller/limma). \u25C6 shared: FDR < 0.05 and same direction ",
                        "in all three primary contrasts. Right of the line: negative-control diseases.")) +
  theme_paper(base_size = 8) + theme(axis.text.x = element_text(angle = 35, hjust = 1))
n_rows <- uniqueN(hm$label)
save_fig(p_hm, "fig4_shared_states", width = 8, height = max(6, 0.17 * n_rows + 2))

su <- rbindlist(state_umap)
set.seed(SEED); su <- su[sample.int(.N)]
cen <- su[, .(sUMAP_1 = median(sUMAP_1), sUMAP_2 = median(sUMAP_2)), by = .(lineage, state)]
p_su <- ggplot(su, aes(sUMAP_1, sUMAP_2, colour = state)) +
  geom_point_big(size = 0.05, alpha = 0.5) +
  ggrepel::geom_text_repel(data = cen, aes(label = sub("^.*_", "", state)), colour = "black", size = 2.4,
                           max.overlaps = 50, segment.size = 0.2) +
  facet_wrap(~ lineage, scales = "free") + guides(colour = "none") +
  labs(x = "UMAP 1", y = "UMAP 2", title = "Cell states within the myeloid and stromal lineages") + theme_paper()
save_fig(p_su, "figS_state_umap", width = 12, height = 6)

log_stop()
