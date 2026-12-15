# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Step 20: cellular layer -- import of the three single-cell matrices into BPCells on-disk format, gene name harmonisation, metadata merge
#
# Input (downloaded by 02_download_sc.R, under DIRS$raw):
#   GSE136831  Adams 2020: MatrixMarket (45,947 genes x 312,928 cells) + cell metadata + Ensembl/symbol gene table
#              diseases IPF / COPD / healthy donor control
#   GSE135893  Habermann 2020: MatrixMarket (33,694 x 220,213, including cells that failed the authors' QC) + annotated cell metadata
#              diseases IPF / other ILD (NSIP, cHP, sarcoidosis, unclassifiable ILD) / non-fibrotic control
#   GSE131907  Kim 2020: raw UMI matrix .rds.gz (29,634 x 208,506) + cell annotation
#              lung samples taken: tLung (primary tumour), tL/B (bronchoscopic biopsy of advanced tumour), nLung (distant normal lung);
#              lymph node, brain metastasis and pleural effusion samples not included
#
# Starting point: each data set starts from the cell set released by the authors (GSE135893 only the 114,396 annotated cells in the metadata,
#           consistent with the other two); uniform QC is done in 21.
#
# The .rds.gz of GSE131907 is a "doubly gzipped integer data.frame with cells as columns" (checked byte by byte: the outer gzip contains
# a gzip-compressed RDS in XDR format whose top level is a VECSXP of 208,506 columns, each with 29,634 integers). A plain readRDS needs about 25 GB
# of memory; here the columns are streamed one by one and only non-zero values kept, using about 2 GB.
#
# Gene names: the three data sets use different Ensembl versions, so the same gene can have different names. BPCells::canonical_gene_symbol
#         maps them to current HGNC symbols (GSE136831 via Ensembl IDs, more accurate); unmapped names are kept;
#         where several rows of one data set map to the same symbol, the row with the highest total count is kept. Genes common to all three are used.
#
# Output:
#   DIRS$interim/bpcells/<GSE>_import/     raw import of each data set (intermediate, can be deleted)
#   DIRS$interim/bpcells/lung_counts/      merged count matrix (common genes x all included cells, uint32 compressed)
#   DIRS$interim/sc_meta_raw.rds           merged metadata (one row per cell)
#   DIRS$tables/20_gene_map.csv            original gene names of each data set -> harmonised symbols
#   DIRS$tables/20_sc_import_summary.csv   cells, samples and donors by data set x disease
#
# Environment: Windows + RStudio (project RStudio project), about 40-80 minutes (mainly the streamed reading of GSE131907 and the import of the two mtx.gz).
# Re-runnable: completed import directories are detected and skipped.
# ==============================================================

source("C:/ipf_lc_project/scripts/00_config.R")
source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
SCRIPT_NAME <- "20_sc_import"
log_start(SCRIPT_NAME)
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(BPCells) })
say_config()

BP_DIR <- file.path(DIRS$interim, "bpcells")
if (!dir.exists(BP_DIR)) dir.create(BP_DIR, recursive = TRUE)
if (!dir.exists(BP_DIR)) stop("Failed to create directory: ", BP_DIR)
raw_of <- function(gse, f) {
  p <- file.path(DIRS$raw, gse, f)
  if (!file.exists(p)) stop("Missing file: ", p)
  p
}
done_dir <- function(d) dir.exists(d) && file.exists(file.path(d, "shape"))   # a BPCells matrix directory has shape only after writing is complete
# BPCells reports "Path already exists" if the target directory exists; incomplete directories left by an interrupted run are removed first
clear_partial <- function(d) {
  if (dir.exists(d) && !done_dir(d)) {
    say("  Removing incomplete directory left by an interrupted run: ", d)
    unlink(d, recursive = TRUE)
    if (dir.exists(d)) stop("Cannot delete incomplete directory: ", d)
  }
}
tmp_root <- file.path(DIRS$interim, "tmp_bpcells")
if (!dir.exists(tmp_root)) dir.create(tmp_root, recursive = TRUE)
if (!dir.exists(tmp_root)) stop("Failed to create directory: ", tmp_root)

# ---------- GSE136831 ----------
say("=== GSE136831 ===")
genes_a <- fread(raw_of("GSE136831", "GSE136831_AllCells.GeneIDs.txt.gz"))
bc_a    <- readLines(raw_of("GSE136831", "GSE136831_AllCells.cellBarcodes.txt.gz"))
meta_a  <- fread(raw_of("GSE136831", "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz"))
say(sprintf("  gene table %d rows, %d barcodes, metadata %d rows", nrow(genes_a), length(bc_a), nrow(meta_a)))
out_a <- file.path(BP_DIR, "GSE136831_import")
if (!done_dir(out_a)) {
  clear_partial(out_a); t0 <- Sys.time()
  m_a <- import_matrix_market(raw_of("GSE136831", "GSE136831_RawCounts_Sparse.mtx.gz"), outdir = out_a,
                              row_names = genes_a$Ensembl_GeneID, col_names = bc_a, tmpdir = tmp_root)
  say(sprintf("  Import completed in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
} else say("  Import exists, skipped: ", out_a)
m_a <- open_matrix_dir(out_a)
if (!identical(dim(m_a), c(nrow(genes_a), length(bc_a)))) stop("Dimensions of GSE136831 do not match the gene table/barcodes")
if (!setequal(meta_a$CellBarcode_Identity, bc_a)) stop("Metadata and barcode set of GSE136831 differ")
meta_a <- meta_a[match(colnames(m_a), CellBarcode_Identity)]

# ---------- GSE135893 ----------
say(""); say("=== GSE135893 ===")
genes_b <- fread(raw_of("GSE135893", "GSE135893_genes.tsv.gz"), header = FALSE)[[1]]
bc_b    <- readLines(raw_of("GSE135893", "GSE135893_barcodes.tsv.gz"))
meta_b  <- fread(raw_of("GSE135893", "GSE135893_IPF_metadata.csv.gz"))
setnames(meta_b, 1, "cell")
say(sprintf("  %d genes, %d barcodes, %d annotated cells", length(genes_b), length(bc_b), nrow(meta_b)))
out_b <- file.path(BP_DIR, "GSE135893_import")
if (!done_dir(out_b)) {
  clear_partial(out_b); t0 <- Sys.time()
  import_matrix_market(raw_of("GSE135893", "GSE135893_matrix.mtx.gz"), outdir = out_b,
                       row_names = genes_b, col_names = bc_b, tmpdir = tmp_root)
  say(sprintf("  Import completed in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
} else say("  Import exists, skipped: ", out_b)
m_b <- open_matrix_dir(out_b)
if (!identical(dim(m_b), c(length(genes_b), length(bc_b)))) stop("Dimensions of GSE135893 do not match genes/barcodes")
miss_b <- setdiff(meta_b$cell, colnames(m_b))
if (length(miss_b)) stop("GSE135893 has ", length(miss_b), " annotated cells not in the matrix, e.g. ", miss_b[1])
m_b <- m_b[, meta_b$cell]

# ---------- GSE131907: streamed parsing of the doubly gzipped data.frame RDS ----------
say(""); say("=== GSE131907 ===")
open_rds_stream <- function(path) {
  con <- gzcon(gzfile(path, "rb"))   # gzfile decompresses the outer gzip, gzcon the inner one (default compression of saveRDS)
  hdr <- readBin(con, "raw", 2)
  if (!identical(hdr, charToRaw("X\n"))) { close(con); stop("Not an RDS in XDR format: ", path) }
  ver <- readBin(con, "integer", 3, endian = "big")
  if (ver[1] == 3L) { n <- readBin(con, "integer", 1, endian = "big"); readBin(con, "raw", n) }
  con
}
rd_int <- function(con, n = 1L) readBin(con, "integer", n, endian = "big")
read_charsxp <- function(con) {
  fl <- rd_int(con)
  if (bitwAnd(fl, 0xFF) != 9L) stop("Expected CHARSXP, got type ", bitwAnd(fl, 0xFF))
  n <- rd_int(con)
  if (n == -1L) return(NA_character_)
  rawToChar(readBin(con, "raw", n))
}
# Covers only the types that occur in the attribute list of a data.frame: SYMSXP, REFSXP, STRSXP, INTSXP, LISTSXP, NILVALUE; any other type is an error
read_item <- function(con, refs) {
  fl <- rd_int(con); type <- bitwAnd(fl, 0xFF)
  has_attr <- bitwAnd(fl, 0x200) != 0; has_tag <- bitwAnd(fl, 0x400) != 0
  if (type == 254L) return(list(value = NULL, refs = refs))
  if (type == 1L) { s <- read_charsxp(con); refs$v <- c(refs$v, s); return(list(value = as.name(s), refs = refs)) }
  if (type == 255L) { i <- bitwShiftR(fl, 8); if (i == 0) i <- rd_int(con)
                      return(list(value = as.name(refs$v[i]), refs = refs)) }
  if (type == 16L) { n <- rd_int(con); v <- vapply(seq_len(n), function(k) read_charsxp(con), "")
                     if (has_attr) stop("STRSXP with attributes, beyond the scope of the parser"); return(list(value = v, refs = refs)) }
  if (type == 13L) { n <- rd_int(con); v <- rd_int(con, n)
                     if (has_attr) stop("INTSXP with attributes, beyond the scope of the parser"); return(list(value = v, refs = refs)) }
  if (type == 2L) {
    out <- list()
    repeat {
      if (has_attr) stop("pairlist node with attributes, beyond the scope of the parser")
      tag <- NULL
      if (has_tag) { r <- read_item(con, refs); refs <- r$refs; tag <- as.character(r$value) }
      r <- read_item(con, refs); refs <- r$refs
      out[[length(out) + 1L]] <- r$value; names(out)[length(out)] <- if (is.null(tag)) "" else tag
      fl <- rd_int(con); type <- bitwAnd(fl, 0xFF)
      if (type == 254L) break
      if (type != 2L) stop("Unexpected type in a pairlist chain: ", type)
      has_attr <- bitwAnd(fl, 0x200) != 0; has_tag <- bitwAnd(fl, 0x400) != 0
    }
    return(list(value = out, refs = refs))
  }
  stop("Uncovered SEXP type in the attribute list: ", type)
}

anno_c <- fread(raw_of("GSE131907", "GSE131907_Lung_Cancer_cell_annotation.txt.gz"))
say(sprintf("  cell annotation %d rows; Sample_Origin distribution: %s", nrow(anno_c),
            paste(names(table(anno_c$Sample_Origin)), table(anno_c$Sample_Origin), sep = " ", collapse = ", ")))
out_c <- file.path(BP_DIR, "GSE131907_import")
if (!done_dir(out_c)) {
  clear_partial(out_c); t0 <- Sys.time()
  con <- open_rds_stream(raw_of("GSE131907", "GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz"))
  fl <- rd_int(con)
  if (bitwAnd(fl, 0xFF) != 19L || bitwAnd(fl, 0x200) == 0) stop("Top-level object is not a list with attributes (data.frame)")
  n_col <- rd_int(con)
  say("  Top-level data.frame: ", n_col, " columns (cells)")
  CHUNK <- 10000L
  chunk_dirs <- character(0); n_gene <- NA_integer_
  ii <- vector("list", CHUNK); xx <- vector("list", CHUNK); k <- 0L
  flush_chunk <- function() {
    m <- sparseMatrix(i = unlist(ii[seq_len(k)]), p = c(0L, cumsum(lengths(ii[seq_len(k)]))),
                      x = as.numeric(unlist(xx[seq_len(k)])), dims = c(n_gene, k))
    d <- file.path(tmp_root, sprintf("GSE131907_chunk_%03d", length(chunk_dirs) + 1L))
    if (dir.exists(d)) unlink(d, recursive = TRUE)
    write_matrix_dir(convert_matrix_type(as(m, "IterableMatrix"), "uint32_t"), d)
    chunk_dirs <<- c(chunk_dirs, d)
  }
  for (j in seq_len(n_col)) {
    f <- rd_int(con)
    if (f != 13L) stop("Column ", j, " is not an integer vector without attributes (flag ", f, ")")
    n <- rd_int(con)
    if (is.na(n_gene)) n_gene <- n else if (n != n_gene) stop("Column ", j, " has length ", n, ", different from ", n_gene, " of the first column")
    v <- rd_int(con, n)
    if (length(v) != n) stop("Column ", j, " read incompletely; the file may be corrupt")
    nz <- which(v != 0L)
    if (any(v[nz] < 0L)) stop("Column ", j, " has negative values")
    k <- k + 1L; ii[[k]] <- nz; xx[[k]] <- v[nz]
    if (k == CHUNK) { flush_chunk(); k <- 0L }
    if (j %% 20000L == 0L) say(sprintf("    %d / %d columns read, %.1f min", j, n_col,
                                       as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  if (k > 0L) flush_chunk()
  at <- read_item(con, list(v = character(0)))$value
  close(con)
  if (!all(c("names", "row.names", "class") %in% names(at))) stop("Attribute list lacks names/row.names/class")
  if (!identical(at$class, "data.frame")) stop("class is not data.frame")
  if (length(at$names) != n_col || length(at$row.names) != n_gene) stop("Lengths of row and column names do not match the matrix dimensions")
  m_c <- do.call(cbind, lapply(chunk_dirs, open_matrix_dir))
  rownames(m_c) <- at$row.names; colnames(m_c) <- at$names
  write_matrix_dir(m_c, out_c)
  unlink(chunk_dirs, recursive = TRUE)
  say(sprintf("  Streamed reading completed: %d genes x %d cells in %.1f min", n_gene, n_col,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
} else say("  Import exists, skipped: ", out_c)
m_c <- open_matrix_dir(out_c)
if (!setequal(colnames(m_c), anno_c$Index)) stop("Matrix column names of GSE131907 differ from the annotation Index")
LUNG_ORIGINS <- c("tLung", "tL/B", "nLung")
anno_c <- anno_c[Sample_Origin %in% LUNG_ORIGINS]
m_c <- m_c[, anno_c$Index]
say(sprintf("  %d cells from lung samples (%s)", nrow(anno_c), paste(LUNG_ORIGINS, collapse = ", ")))

# ---------- Gene name harmonisation ----------
say(""); say("=== Gene name harmonisation (BPCells::canonical_gene_symbol) ===")
canon <- function(ids, fallback) {
  s <- suppressWarnings(unname(canonical_gene_symbol(ids)))   # the number of unmapped names is recorded below, not silenced
  n_na <- sum(is.na(s))
  s[is.na(s)] <- fallback[is.na(s)]
  list(sym = s, n_unmapped = n_na)
}
dedup_rows <- function(m, sym, label) {
  tot <- rowSums(m)
  o <- order(sym, -tot)
  keep <- o[!duplicated(sym[o])]
  keep <- sort(keep)
  say(sprintf("  %s: %d rows -> %d symbols after de-duplication (%d rows not included as duplicates with lower counts)",
              label, length(sym), length(keep), length(sym) - length(keep)))
  list(idx = keep, sym = sym[keep])
}
ca <- canon(genes_a$Ensembl_GeneID, genes_a$HGNC_EnsemblAlt_GeneID)
cb <- canon(genes_b, genes_b)
cc <- canon(rownames(m_c), rownames(m_c))
say(sprintf("  Rows not mapped to a current HGNC symbol and kept under the original name: GSE136831 %d, GSE135893 %d, GSE131907 %d",
            ca$n_unmapped, cb$n_unmapped, cc$n_unmapped))
da <- dedup_rows(m_a, ca$sym, "GSE136831")
db <- dedup_rows(m_b, cb$sym, "GSE135893")
dc <- dedup_rows(m_c, cc$sym, "GSE131907")
common <- Reduce(intersect, list(da$sym, db$sym, dc$sym))
naive  <- Reduce(intersect, list(genes_a$HGNC_EnsemblAlt_GeneID, genes_b, rownames(m_c)))
say(sprintf("  Genes common to all three: %d (an intersection of the original symbols would give %d)", length(common), length(naive)))
gene_map <- rbind(
  data.table(dataset = "GSE136831", original = genes_a$Ensembl_GeneID, original_symbol = genes_a$HGNC_EnsemblAlt_GeneID, symbol = ca$sym),
  data.table(dataset = "GSE135893", original = genes_b, original_symbol = genes_b, symbol = cb$sym),
  data.table(dataset = "GSE131907", original = rownames(m_c), original_symbol = rownames(m_c), symbol = cc$sym))
gene_map[, in_common := symbol %in% common]
fwrite(gene_map, file.path(DIRS$tables, "20_gene_map.csv"))

take <- function(m, d) {
  m <- m[d$idx, ]
  rownames(m) <- d$sym
  m[common, ]
}
m_a <- take(m_a, da); m_b <- take(m_b, db); m_c <- take(m_c, dc)

# ---------- Metadata ----------
say(""); say("=== Merging metadata ===")
md_a <- meta_a[, .(cell = paste0("A_", CellBarcode_Identity), dataset = "GSE136831",
                   sample = Library_Identity, donor = Subject_Identity,
                   diagnosis = Disease_Identity,
                   author_lineage = CellType_Category, author_celltype = Manuscript_Identity,
                   author_subtype = Subclass_Cell_Identity)]
md_a[, control_type := fifelse(diagnosis == "Control", "healthy_donor", NA_character_)]
md_b <- meta_b[, .(cell = paste0("B_", cell), dataset = "GSE135893",
                   sample = orig.ident, donor = Sample_Name, diagnosis = Diagnosis,
                   author_lineage = population, author_celltype = celltype, author_subtype = celltype)]
md_b[, control_type := fifelse(diagnosis == "Control", "nonfibrotic_control", NA_character_)]
# Donor IDs follow the Patient id rule of GSE131907_Lung_Cancer_Feature_Summary.xlsx: LUNG_N06 and LUNG_T06 belong to P0006,
# EBUS_06 / BRONCHO_58 to P1006 / P1058 (table checked row by row on 2026-10-26); the paired normal-tumour analysis depends on this column
donor_c <- function(s) fcase(grepl("^LUNG_[NT][0-9]{2}$", s), paste0("P00", substring(s, 7)),
                             grepl("^(EBUS|BRONCHO)_[0-9]{2}$", s), paste0("P10", sub("^.*_", "", s)),
                             default = NA_character_)
md_c <- anno_c[, .(cell = paste0("C_", Index), dataset = "GSE131907",
                   sample = Sample, donor = donor_c(Sample), diagnosis = Sample_Origin,
                   author_lineage = Cell_type, author_celltype = Cell_type.refined,
                   author_subtype = Cell_subtype)]
md_c[, control_type := fifelse(diagnosis == "nLung", "tumor_distal_normal", NA_character_)]
if (anyNA(md_c$donor)) stop("Sample names of GSE131907 that do not follow the donor ID rule: ", paste(unique(md_c[is.na(donor)]$sample), collapse = ", "))
meta <- rbind(md_a, md_b, md_c)
meta[, disease := fcase(diagnosis == "IPF", "IPF",
                        diagnosis == "COPD", "COPD",
                        diagnosis %in% c("NSIP", "cHP", "Sarcoidosis", "ILD"), "OtherILD",
                        diagnosis %in% c("tLung", "tL/B"), "LUAD",
                        diagnosis %in% c("Control", "nLung"), "Control",
                        default = NA_character_)]
if (anyNA(meta$disease)) stop("Unclassified diagnosis: ", paste(unique(meta[is.na(disease)]$diagnosis), collapse = ", "))
if (anyDuplicated(meta$cell)) stop("Duplicated cell names after merging")

colnames(m_a) <- paste0("A_", colnames(m_a))
colnames(m_b) <- paste0("B_", colnames(m_b))
colnames(m_c) <- paste0("C_", colnames(m_c))
m_all <- cbind(m_a, m_b, m_c)
if (!identical(colnames(m_all), meta$cell)) stop("Column names of the merged matrix are not in the order of the metadata")

out_all <- file.path(BP_DIR, "lung_counts")
if (dir.exists(out_all)) unlink(out_all, recursive = TRUE)
t0 <- Sys.time()
write_matrix_dir(convert_matrix_type(m_all, "uint32_t"), out_all)
m_all <- open_matrix_dir(out_all)
say(sprintf("  Merged matrix written: %d genes x %d cells in %.1f min", nrow(m_all), ncol(m_all),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(meta, file.path(DIRS$interim, "sc_meta_raw.rds"))

summ <- meta[, .(cells = .N, samples = uniqueN(sample), donors = uniqueN(donor)),
             by = .(dataset, disease, diagnosis, control_type)][order(dataset, disease, diagnosis)]
fwrite(summ, file.path(DIRS$tables, "20_sc_import_summary.csv"))
say("  By data set x disease:")
print(summ)
say(sprintf("  %d cells and %d samples in total", nrow(meta), uniqueN(meta$sample)))
say("  The intermediate import directories ", BP_DIR, "/<GSE>_import can be deleted once 21 has run")
log_stop()
