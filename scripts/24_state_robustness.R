# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 24: cellular sensitivity analyses -- whether the expansion of the SPP1+ macrophage state depends on clustering, integration method and the very division into "states"
#
# The SPP1+ state of 23 comes from Leiden clustering (resolution 0.5) on the Harmony embedding. A reviewer may ask whether the expansion is an artefact of one resolution,
# one integration method or "cutting a continuum into discrete clusters". Six mutually independent routes re-test it with exactly the same contrasts as 23
# (three main contrasts + two negative-control diseases; the same propeller / limma compositional test as 23, effect size the difference in logit proportion):
#
#   (1) Resolution: re-clustering of the same Harmony neighbour graph at resolutions 0.3, 0.5, 0.8, 1.0 and 1.5; all clusters with Jaccard >= 0.1 against the SPP1+ state of 23
#       are listed (not only the best match), and the best-matching cluster is tested.
#   (2) Another integration: myeloid cells in the scVI latent space (21b), neighbour graph (k = 20, ef = 100) + Leiden (resolution 0.5).
#   (3) No integration: PCA (highly variable genes of 23), neighbour graph and Leiden of myeloid cells in each data set separately, tested within the data set,
#       avoiding cross-data-set integration altogether.
#   (4) No clustering -- Milo (Dann 2022 Nat Biotechnol): overlapping neighbourhoods on the Harmony neighbour graph, differential abundance per neighbourhood
#       (edgeR negative binomial GLM, spatial FDR), then the logFC distribution of neighbourhoods dominated by the SPP1+ state (>= 70% of cells) vs the other neighbourhoods.
#   (5) No clustering -- single gene: fraction of macrophages with SPP1 count >= 1 in each unit (independent of any clustering or marker genes).
#   (6) No clustering -- programme score: UCell (Andreatta & Carmona 2021, rank-based, insensitive to sequencing depth) of the top 30 marker genes of the SPP1+ state of 23,
#       mean score of myeloid cells per unit. (5) and (6) use linear models (patient fixed effects for paired contrasts).
#
# Input: DIRS$interim/sc_states_Myeloid.rds, sc_annotated.rds (23, 22), sc_scvi.rds (21b), sc_integrated.rds (21),
#       lung_counts (20); DIRS$tables/23_spp1_state.csv, 23_state_markers.csv
# Output: DIRS$tables/24_resolution_overlap.csv     clusters with Jaccard >= 0.1 against the SPP1+ state at each resolution
#       DIRS$tables/24_spp1_robustness.csv        results of the six routes (long table)
#       DIRS$tables/24_milo_nhoods.csv            Milo neighbourhood results
#       DIRS$figures/figS_spp1_robustness.(png|pdf)
# Environment: Windows + RStudio (project RStudio project), about 1-2 hours (mainly single-threaded neighbour graph construction and Milo).
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
SCRIPT_NAME <- "24_state_robustness"
log_start(SCRIPT_NAME)
for (p in c("data.table", "BPCells", "limma", "miloR", "UCell", "SingleCellExperiment", "edgeR"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package ", p)
suppressPackageStartupMessages({ library(data.table); library(BPCells); library(limma) })
say_config()
say("miloR ", as.character(packageVersion("miloR")), "; UCell ", as.character(packageVersion("UCell")))

RESOLUTIONS    <- c(0.3, 0.5, 0.8, 1.0, 1.5)
RES_MAIN       <- 0.5
MIN_CELLS_UNIT <- 20L
MIN_STATE      <- 10L
FDR_CUT        <- 0.05
JACCARD_LIST   <- 0.1
MILO_K         <- 30L
MILO_PROP      <- 0.1
MILO_MAJ       <- 0.7
CONTRASTS <- data.table(
  name    = c("IPF_GSE136831", "IPF_GSE135893", "LUAD_GSE131907", "COPD_GSE136831", "OtherILD_GSE135893"),
  dataset = c("GSE136831", "GSE135893", "GSE131907", "GSE136831", "GSE135893"),
  case    = c("IPF", "IPF", "tLung", "COPD", "OtherILD"),
  ctrl    = c("Control", "Control", "nLung", "Control", "Control"),
  role    = c("primary", "primary", "primary", "negative_control", "negative_control"))
PRIMARY <- CONTRASTS[role == "primary"]$name

# ---------- Functions identical to 23 ----------
src23 <- readLines(file.path(PROJ_ROOT, "scripts", "23_shared_state.R"))
i <- grep("^da_test <- function", src23); j <- grep("^shared_rule <- function", src23) - 1L
eval(parse(text = src23[i:j]))                                    # da_test: verbatim from 23
leiden_graph <- function(knn) {
  snn <- knn_to_snn_graph(knn, return_type = "list")
  g <- igraph::make_graph(as.vector(rbind(snn$i + 1L, snn$j + 1L)), n = snn$dim, directed = FALSE)
  igraph::E(g)$weight <- snn$weight
  g
}
leiden_at <- function(g, r) {
  arg <- if ("resolution" %in% names(formals(igraph::cluster_leiden))) "resolution" else "resolution_parameter"
  set.seed(SEED)
  a <- list(g, objective_function = "modularity", n_iterations = -1); a[[arg]] <- r
  as.integer(igraph::membership(do.call(igraph::cluster_leiden, a)))
}
merge_tiny <- function(cl, knn) {
  sz <- table(cl); tiny <- as.integer(names(sz)[sz < MIN_STATE])
  if (!length(tiny)) return(cl)
  who <- which(cl %in% tiny)
  nbs <- data.table(i = rep(who, ncol(knn$idx) - 1L), s = cl[as.vector(knn$idx[who, -1L, drop = FALSE])])
  nbs <- nbs[!(s %in% tiny), .N, by = .(i, s)][order(i, -N, s)][, .SD[1], by = i]
  cl[nbs$i] <- nbs$s
  cl
}
overlap <- function(clu, in_ref) {
  ov <- data.table(clu = clu, in_ref = in_ref)[, .(inter = sum(in_ref), size = .N), by = clu]
  ov[, jaccard := inter / (size + sum(in_ref) - inter)][order(-jaccard)]
}
unit_lm <- function(d, var) {                    # comparison with one value per unit (patient fixed effects for paired contrasts)
  out <- list()
  for (k in seq_len(nrow(CONTRASTS))) {
    cs <- CONTRASTS[k]
    x <- d[dataset == cs$dataset & grp %in% c(cs$case, cs$ctrl) & !is.na(get(var))]
    x[, is_case := grp == cs$case]
    if (sum(x$is_case) < 3 || sum(!x$is_case) < 3) next
    f <- if (cs$dataset == "GSE131907") lm(reformulate(c("is_case", "factor(donor)"), var), data = x) else lm(reformulate("is_case", var), data = x)
    co <- summary(f)$coefficients["is_caseTRUE", ]; ci <- confint(f)["is_caseTRUE", ]
    out[[k]] <- data.table(contrast = cs$name, role = cs$role, n_case = sum(x$is_case), n_ctrl = sum(!x$is_case),
                           mean_case = mean(x[is_case == TRUE][[var]]), mean_ctrl = mean(x[is_case == FALSE][[var]]),
                           effect = co[[1]], ci_lo = ci[[1]], ci_hi = ci[[2]], p = co[[4]])
  }
  rbindlist(out)
}

# ---------- Data ----------
SPP1_STATE <- fread(file.path(DIRS$tables, "23_spp1_state.csv"))$state
if (length(SPP1_STATE) != 1L) stop("23_spp1_state.csv should have exactly one row")
say("SPP1+ state: ", SPP1_STATE)
ob <- readRDS(file.path(DIRS$interim, "sc_states_Myeloid.rds"))
m <- copy(ob$meta)
if (!identical(rownames(ob$harmony), m$cell)) stop("Cell order of the Harmony embedding differs from the metadata")
ann <- readRDS(file.path(DIRS$interim, "sc_annotated.rds"))
m[ann, nCount := i.nCount, on = "cell"]
if (anyNA(m$nCount)) stop("Some myeloid cells are not found in sc_annotated.rds")
m[, grp := fifelse(dataset == "GSE131907", diagnosis, disease)]
m[, unit := fifelse(dataset == "GSE131907", sample, paste(dataset, donor, sep = ":"))]
m[, in_ref := state == SPP1_STATE]
say(sprintf("%d myeloid cells, %d of them in the SPP1+ state", nrow(m), sum(m$in_ref)))
ROB <- list()
add_rob <- function(route, definition, da_rows, extra = list()) {
  if (is.null(da_rows) || !nrow(da_rows)) return(invisible())
  x <- da_rows[, .(contrast, role, n_case, n_ctrl, effect = diff_logit, ci_lo, ci_hi, p, fdr)]
  ROB[[length(ROB) + 1L]] <<- cbind(data.table(route = route, definition = definition), x, as.data.table(extra))
}

# ---------- (1) Resolution ----------
say(""); say("=== (1) Resolution (Harmony neighbour graph) ===")
g <- leiden_graph(ob$knn)
res_ov <- list()
for (r in RESOLUTIONS) {
  cl <- merge_tiny(leiden_at(g, r), ob$knn)
  m[, clu := paste0("C", cl)]
  ov <- overlap(m$clu, m$in_ref)
  res_ov[[as.character(r)]] <- ov[jaccard >= JACCARD_LIST][, `:=`(resolution = r, n_clusters = uniqueN(m$clu))]
  best <- ov[1]
  da <- da_test(m, "clu")[cluster == best$clu]
  add_rob("1 resolution", sprintf("Leiden %.1f, best-matching cluster", r), da,
          list(jaccard = best$jaccard, matched_cells = best$size))
  say(sprintf("  resolution %.1f: %d clusters; clusters with Jaccard >= %.1f: %d, best %s (Jaccard %.2f, %d cells)", r, uniqueN(m$clu),
              JACCARD_LIST, nrow(res_ov[[as.character(r)]]), best$clu, best$jaccard, best$size))
}
res_ov <- rbindlist(res_ov)
fwrite(res_ov, file.path(DIRS$tables, "24_resolution_overlap.csv"))

# ---------- (2) scVI ----------
say(""); say("=== (2) scVI latent space ===")
sv <- readRDS(file.path(DIRS$interim, "sc_scvi.rds"))
idx <- match(m$cell, sv$cell)
if (anyNA(idx)) stop("Some myeloid cells are not in the scVI output")
lat <- sv$latent[idx, , drop = FALSE]; rm(sv); invisible(gc())
knn_s <- knn_hnsw(lat, k = 20L, ef = 100L, threads = 1L, verbose = FALSE)
cl <- merge_tiny(leiden_at(leiden_graph(knn_s), RES_MAIN), knn_s)
m[, clu := paste0("S", cl)]
ov <- overlap(m$clu, m$in_ref); best <- ov[1]
add_rob("2 scVI", "scVI latent, Leiden 0.5, best-matching cluster", da_test(m, "clu")[cluster == best$clu],
        list(jaccard = best$jaccard, matched_cells = best$size))
say(sprintf("  %d clusters; best %s (Jaccard %.2f, %d cells)", uniqueN(m$clu), best$clu, best$jaccard, best$size))

# ---------- (3) No integration: clustering of each data set separately ----------
say(""); say("=== (3) Clustering of each data set separately (no integration) ===")
counts <- open_matrix_dir(file.path(DIRS$interim, "bpcells", "lung_counts"))
for (ds in unique(CONTRASTS$dataset)) {
  w <- which(m$dataset == ds)
  nm <- log1p(multiply_cols(counts[ob$hvg, m$cell[w]], 1e4 / m$nCount[w]))
  nh <- write_matrix_memory(nm, compress = FALSE)
  st <- matrix_stats(nh, row_stats = "variance", threads = N_CORES)$row_stats
  ok <- st["variance", ] > 0
  s30 <- svds((nh[ok, ] - st["mean", ok]) / sqrt(st["variance", ok]), k = 30L, threads = N_CORES)
  pc <- multiply_cols(s30$v, s30$d)
  kn <- knn_hnsw(pc, k = 20L, ef = 100L, threads = 1L, verbose = FALSE)
  cl <- merge_tiny(leiden_at(leiden_graph(kn), RES_MAIN), kn)
  sub <- m[w][, clu := paste0("U", cl)]
  ov <- overlap(sub$clu, sub$in_ref); best <- ov[1]
  da <- da_test(sub, "clu")[cluster == best$clu]
  add_rob("3 unintegrated", sprintf("%s alone, PCA, Leiden 0.5, best-matching cluster", ds), da,
          list(jaccard = best$jaccard, matched_cells = best$size))
  say(sprintf("  %s: %d cells, %d clusters; best %s (Jaccard %.2f)", ds, length(w), uniqueN(sub$clu), best$clu, best$jaccard))
  rm(nm, nh); invisible(gc())
}

# ---------- (4) Milo ----------
say(""); say("=== (4) Milo neighbourhood differential abundance (Harmony coordinates) ===")
milo_all <- list()
for (k in seq_len(nrow(CONTRASTS))) {
  cs <- CONTRASTS[k]
  w <- which(m$dataset == cs$dataset & m$grp %in% c(cs$case, cs$ctrl))
  sub <- m[w]
  keep_u <- sub[, .N, by = unit][N >= MIN_CELLS_UNIT, unit]
  w <- w[sub$unit %in% keep_u]; sub <- m[w]
  sce <- SingleCellExperiment::SingleCellExperiment(colData = as.data.frame(sub[, .(unit, grp, donor, state)]),
                                                    reducedDims = list(HARMONY = ob$harmony[w, , drop = FALSE]))
  set.seed(SEED)
  mi <- miloR::Milo(sce)
  mi <- miloR::buildGraph(mi, k = MILO_K, d = ncol(ob$harmony), reduced.dim = "HARMONY")
  mi <- miloR::makeNhoods(mi, prop = MILO_PROP, k = MILO_K, d = ncol(ob$harmony), refined = TRUE, reduced_dims = "HARMONY")
  mi <- miloR::countCells(mi, meta.data = as.data.frame(sub[, .(unit, grp)]), samples = "unit")
  dd <- unique(sub[, .(unit, grp = factor(grp, c(cs$ctrl, cs$case)), donor)])
  dd <- as.data.frame(dd); rownames(dd) <- dd$unit
  dd <- dd[colnames(miloR::nhoodCounts(mi)), , drop = FALSE]
  fml <- if (cs$dataset == "GSE131907") ~ donor + grp else ~ grp
  da <- miloR::testNhoods(mi, design = fml, design.df = dd, reduced.dim = "HARMONY", fdr.weighting = "graph-overlap")
  da <- miloR::annotateNhoods(mi, da, coldata_col = "state")
  da <- as.data.table(da)[, `:=`(contrast = cs$name, role = cs$role)]
  da[, spp1_nhood := state == SPP1_STATE & state_fraction >= MILO_MAJ]
  milo_all[[cs$name]] <- da
  sp <- da[spp1_nhood == TRUE]; ot <- da[spp1_nhood == FALSE]
  wt <- if (nrow(sp) >= 3 && nrow(ot) >= 3) wilcox.test(sp$logFC, ot$logFC, exact = FALSE)$p.value else NA_real_
  ROB[[length(ROB) + 1L]] <- data.table(route = "4 Milo", definition = sprintf("neighbourhoods \u2265 %.0f%% SPP1+ state", 100 * MILO_MAJ),
    contrast = cs$name, role = cs$role, n_case = sum(dd$grp == cs$case), n_ctrl = sum(dd$grp == cs$ctrl),
    effect = median(sp$logFC), ci_lo = NA_real_, ci_hi = NA_real_, p = wt, fdr = NA_real_,
    n_nhoods = nrow(sp), frac_up_sig = mean(sp$logFC > 0 & sp$SpatialFDR < 0.1), median_logFC_other = median(ot$logFC))
  say(sprintf("  %-20s %d neighbourhoods; %d SPP1+ neighbourhoods, %.0f%% of them up with spatial FDR < 0.1; median logFC %.2f (other neighbourhoods %.2f, Wilcoxon P %.2g)",
              cs$name, nrow(da), nrow(sp), 100 * mean(sp$logFC > 0 & sp$SpatialFDR < 0.1), median(sp$logFC), median(ot$logFC), wt))
}
milo_all <- rbindlist(milo_all, fill = TRUE)
fwrite(milo_all, file.path(DIRS$tables, "24_milo_nhoods.csv"))

# ---------- (5)(6) No clustering: single gene and programme score ----------
say(""); say("=== (5)(6) Single gene SPP1 and UCell programme score ===")
mk23 <- fread(file.path(DIRS$tables, "23_state_markers.csv"))[state == SPP1_STATE, gene]
if (length(mk23) < 10L) stop("Fewer than 10 marker genes of the SPP1+ state")
spp1_cnt <- as.numeric(as.matrix(counts["SPP1", m$cell]))
m[, spp1_pos := spp1_cnt >= 1]
uc <- numeric(nrow(m))
for (ds in unique(m$dataset)) {                       # read into memory one data set at a time; UCell needs only the gene ranks within each cell
  w <- which(m$dataset == ds)
  for (ch in split(w, ceiling(seq_along(w) / 20000L))) {
    x <- as(counts[, m$cell[ch]], "dgCMatrix")
    uc[ch] <- UCell::ScoreSignatures_UCell(x, features = list(spp1 = mk23), maxRank = 1500, ncores = 1)[, 1]
  }
}
m[, ucell := uc]
u5 <- m[celltype == "Macrophage", .(spp1_pos_frac = mean(spp1_pos), n = .N), by = .(dataset, unit, grp, donor)][n >= MIN_CELLS_UNIT]
u5[, y := qlogis((spp1_pos_frac * n + 0.5) / (n + 1))]
r5 <- unit_lm(u5, "y")
u6 <- m[, .(ucell = mean(ucell), n = .N), by = .(dataset, unit, grp, donor)][n >= MIN_CELLS_UNIT]
r6 <- unit_lm(u6, "ucell")
if (nrow(r5)) ROB[[length(ROB) + 1L]] <- cbind(data.table(route = "5 single gene", definition = "SPP1 UMI \u2265 1, logit fraction of macrophages"),
                                                r5[, .(contrast, role, n_case, n_ctrl, effect, ci_lo, ci_hi, p)])
if (nrow(r6)) ROB[[length(ROB) + 1L]] <- cbind(data.table(route = "6 program score", definition = "UCell, top-30 SPP1+ markers, mean over myeloid cells"),
                                                r6[, .(contrast, role, n_case, n_ctrl, effect, ci_lo, ci_hi, p)])

# ---------- Summary ----------
ROB <- rbindlist(ROB, fill = TRUE)
fwrite(ROB, file.path(DIRS$tables, "24_spp1_robustness.csv"))
say(""); say("=== Summary: same-direction significance in the three main contrasts (routes 1-3 family FDR, 5-6 P < 0.05; route 4 median logFC of SPP1+ neighbourhoods > 0 and Wilcoxon P < 0.05 against the other neighbourhoods) ===")
sm <- ROB[contrast %in% PRIMARY, .(n = .N, n_up = sum(effect > 0, na.rm = TRUE),
                                   n_sig = sum(fifelse(is.na(fdr), p, fdr) < FDR_CUT, na.rm = TRUE)), by = .(route, definition)]
sm[, consistent := n == length(PRIMARY) & n_up == n & n_sig == n]
print(sm)
print(ROB[, .(route, definition = substr(definition, 1, 40), contrast, effect = round(effect, 2),
              ci = fifelse(is.na(ci_lo), "", sprintf("%.2f to %.2f", ci_lo, ci_hi)), p = signif(p, 2), jaccard = round(jaccard, 2))])

# ---------- Figures ----------
pd <- ROB[route != "4 Milo"]
pd[, lab := paste(route, definition, sep = ": ")]
pd[, contrast := factor(contrast, CONTRASTS$name)]
pd[, sig := fifelse(fifelse(is.na(fdr), p, fdr) < FDR_CUT, "P/FDR < 0.05", "n.s.")]
pA <- ggplot(pd, aes(effect, reorder(lab, -as.integer(factor(route))), colour = contrast, shape = sig)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 0.3, position = position_dodge(width = 0.6)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.6)) +
  scale_shape_manual(values = c(`P/FDR < 0.05` = 16, n.s. = 1), name = NULL) +
  scale_colour_manual(values = PAL[c(2, 5, 1, 8, 4)], name = NULL) +
  labs(x = "Case minus control (logit proportion; UCell score for route 6)", y = NULL,
       title = "A  SPP1+ macrophage expansion across definitions") + theme_paper(8) + theme(legend.position = "bottom")
mp <- milo_all[!is.na(logFC)]
mp[, cls := factor(fifelse(spp1_nhood, "SPP1+ state neighbourhoods", "Other myeloid neighbourhoods"),
                   c("SPP1+ state neighbourhoods", "Other myeloid neighbourhoods"))]
mp[, contrast := factor(contrast, CONTRASTS$name)]
pB <- ggplot(mp, aes(cls, logFC, colour = SpatialFDR < 0.1)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_jitter(width = 0.25, size = 0.4, alpha = 0.5) + facet_wrap(~ contrast, nrow = 1) +
  scale_colour_manual(values = c(`TRUE` = PAL[2], `FALSE` = "grey65"), labels = c(`TRUE` = "Spatial FDR < 0.1", `FALSE` = "n.s."), name = NULL) +
  labs(x = NULL, y = "Neighbourhood log fold change (case / control)", title = "B  Milo: cluster-free differential abundance") +
  theme_paper(8) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
save_fig(pA / pB + patchwork::plot_layout(heights = c(1.3, 1)), "figS_spp1_robustness", width = 11, height = 10)
log_stop()
