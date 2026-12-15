# ==============================================================
# IPF x lung cancer comorbidity: multi-layer causal framework
# Global configuration: paths, data set accessions, constants
#
# Usage: at the top of every script
#   source("C:/ipf_lc_project/scripts/00_config.R")
#   source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
#   source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))
#
# Rules:
#   (1) Configuration is never cached. This file is always sourced unconditionally, without an if (!exists()) guard.
#   (2) A failure to create a directory stops with an error; no silent switches such as showWarnings = FALSE.
#   (3) Paths always use forward slashes; no placeholders.
#
# R environment: all R scripts of this project are run inside one RStudio project (RENV_PROJ in run_all.R),
# with all R packages installed in that project's renv library (renv/library/...);
# another RStudio project or a bare R session will not find the packages.
# ==============================================================

# ---------- Paths ----------
# Project root (scripts, documents, result tables, figures)
PROJ_ROOT <- "C:/ipf_lc_project"

# Root for large data (raw matrices, GWAS summary statistics, LINCS, model weights)
# Kept on a separate drive; that drive must be connected before any script is run
DATA_ROOT <- "D:/ipf_lc_data"
if (!dir.exists(dirname(DATA_ROOT))) stop("Cannot find ", dirname(DATA_ROOT), ": the data drive is not connected or its letter has changed")

# Foundation models and Python environment
CONDA_ENV   <- "ipf_lc_fm"                      # environment name in scripts/python/environment.yml
# python.exe of the conda environment created from scripts/python/environment.yml
PYTHON_EXE  <- "C:/anaconda3/envs/ipf_lc_fm/python.exe"
# SMR executable: download the Windows build from yanglab.westlake.edu.cn/software/smr
# and unpack it under DATA_ROOT/tools/smr/; smr*.exe is located automatically in that directory, otherwise an error is raised.
find_smr <- function() {
  d <- file.path(DATA_ROOT, "tools", "smr")
  hit <- list.files(d, pattern = "^smr.*\\.exe$", full.names = TRUE, recursive = TRUE)
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}
SMR_EXE <- find_smr()
# Geneformer V2-104M model directory (how to obtain code and weights: step 3 in the header of scripts/python/environment.yml; used by 60, 61)
GENEFORMER_DIR <- file.path(DATA_ROOT, "tools", "Geneformer", "Geneformer-V2-104M")
# LAVA (josefin-werme/LAVA, local genetic correlation) is installed in a separate library: Windows file names are case-insensitive,
# and the CRAN package lava (a dependency via nichenetr -> caret -> recipes -> ipred -> prodlim -> lava) would occupy the same folder in one library.
# Usage: loadNamespace("LAVA", lib.loc = LAVA_LIB); installed by 01, used by 56.
LAVA_LIB <- file.path(DATA_ROOT, "tools", "Rlib_LAVA")

DIRS <- list(
  scripts = file.path(PROJ_ROOT, "scripts"),
  docs    = file.path(PROJ_ROOT, "docs"),
  logs    = file.path(PROJ_ROOT, "output", "logs"),
  figures = file.path(PROJ_ROOT, "output", "figures"),
  tables  = file.path(PROJ_ROOT, "output", "tables"),
  raw     = file.path(DATA_ROOT, "raw"),        # raw/<GSE>/
  gwas    = file.path(DATA_ROOT, "gwas"),       # gwas/<GCST>/
  eqtl    = file.path(DATA_ROOT, "eqtl"),       # OneK1K cell-type-specific eQTL
  lincs   = file.path(DATA_ROOT, "lincs"),      # GSE92742
  fm      = file.path(DATA_ROOT, "fm"),         # foundation model weights and tokenised data
  interim = file.path(DATA_ROOT, "interim"),    # intermediate objects (Seurat/BPCells)
  tools   = file.path(DATA_ROOT, "tools")
)
for (d in DIRS) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Failed to create directory, check drive letter and permissions: ", d)
}

# ---------- Single-cell data sets (GEO; processed matrices are public) ----------
SC_DATASETS <- data.frame(
  gse      = c("GSE136831", "GSE135893", "GSE131907"),
  disease  = c("IPF", "IPF", "LUAD"),
  source   = c("Adams 2020 Sci Adv (Kaminski lab)",
               "Habermann 2020 Sci Adv (Banovich/Kropski labs)",
               "Kim 2020 Nat Commun (Lee lab)"),
  control  = c("healthy donor lung", "non-fibrotic control lung", "distant normal lung of lung cancer patients (not healthy individuals)"),
  stringsAsFactors = FALSE
)

# ---------- GWAS summary statistics (GWAS Catalog FTP, no registration) ----------
# European primary analysis + East Asian parallel analysis. File names in the file column were checked one by one in the FTP directories on 2026-10-23;
# the harmonised version is used where available (GRCh38, uniform column names), otherwise the original file.
# Not included: GCST90255469 (Nam 2022, summary statistics not deposited in the Catalog), GCST90246027 (CKB; withdrawn from the Catalog
# under human genetic resources regulations, controlled access only).
# Rows 7-11 are additional data for the Mendelian randomisation layer (file names and md5sum.txt checked on the FTP on 2026-10-28):
#   GBMI European IPF: cases do not overlap with Allen 2022 (biobanks, defined by diagnosis codes); used as an independent replication;
#   McKay 2017 histological subtypes and never-smoker stratum: same data and file format as GCST004748.
GWAS_SETS <- data.frame(
  trait    = c("IPF", "IPF", "IPF", "LC", "LC", "LC",
               "IPF", "LUAD", "LUSC", "SCLC", "LC_never"),
  ancestry = c("EUR", "EAS", "MULTI", "EUR", "MULTI", "EAS",
               "EUR", "EUR", "EUR", "EUR", "EUR"),
  gcst     = c("GCST90133317", "GCST90399719", "GCST90399721",
               "GCST004748", "GCST90134661", "GCST90018655",
               "GCST90399720", "GCST004744", "GCST004750", "GCST004746", "GCST004747"),
  study    = c("Allen 2022 Thorax (4,125 cases)", "Zhou 2022 Cell Genom (GBMI EAS, 1,210 cases)",
               "Zhou 2022 Cell Genom (GBMI all)", "McKay 2017 Nat Genet (ILCCO, 29,266 cases)",
               "Byun 2022 Nat Genet (multi-ancestry)", "Sakaue 2021 Nat Genet (BBJ EAS)",
               "Zhou 2022 Cell Genom (GBMI EUR, 6,257 cases)", "McKay 2017 LUAD (11,273 cases)",
               "McKay 2017 LUSC (7,426 cases)", "McKay 2017 SCLC (2,664 cases)",
               "McKay 2017 never smokers (2,355 cases)"),
  dir      = c("GCST90133001-GCST90134000/GCST90133317",
               "GCST90399001-GCST90400000/GCST90399719/harmonised",
               "GCST90399001-GCST90400000/GCST90399721/harmonised",
               "GCST004001-GCST005000/GCST004748/harmonised",
               "GCST90134001-GCST90135000/GCST90134661/harmonised",
               "GCST90018001-GCST90019000/GCST90018655/harmonised",
               "GCST90399001-GCST90400000/GCST90399720/harmonised",
               "GCST004001-GCST005000/GCST004744/harmonised",
               "GCST004001-GCST005000/GCST004750/harmonised",
               "GCST004001-GCST005000/GCST004746/harmonised",
               "GCST004001-GCST005000/GCST004747/harmonised"),
  file     = c("GCST90133317.tsv",
               "GCST90399719.h.tsv.gz",
               "GCST90399721.h.tsv.gz",
               "28604730-GCST004748-EFO_0001071.h.tsv.gz",
               "GCST90134661.h.tsv.gz",
               "GCST90018655.h.tsv.gz",
               "GCST90399720.h.tsv.gz",
               "28604730-GCST004744-EFO_0000571.h.tsv.gz",
               "28604730-GCST004750-EFO_0000708.h.tsv.gz",
               "28604730-GCST004746-EFO_0000702.h.tsv.gz",
               "28604730-GCST004747-EFO_0001071.h.tsv.gz"),
  stringsAsFactors = FALSE
)

# Exposure GWAS (GSCAN 2019, Liu et al. Nat Genet; original files in the Catalog).
# No GWAS of PM2.5 exposure is in the Catalog, and genetic instruments for environmental exposures are of doubtful validity; no MR of PM2.5 is done;
# leukocyte telomere length (LTL): Codd 2021 Nat Genet (UK Biobank 472,174 individuals, BOLT-LMM, GRCh37; beta per SD of standardised LTL),
# deposited by the authors on figshare (CC BY 4.0, 438.5 MB; file page and column description checked 2026-10-29), not on the GWAS Catalog FTP, hence the full URL (url column);
# the gcst column is used here only as directory name and key. figshare occasionally blocks command-line downloads; if 03 fails, download manually in a browser as 03 instructs.
EXPOSURE_SETS <- data.frame(
  trait = c("SmokingInitiation", "CigarettesPerDay", "LeukocyteTelomereLength"),
  gcst  = c("GCST007474", "GCST007459", "Codd2021_LTL"),
  # The public files exclude 23andMe: median per-variant sample sizes checked after loading in 50 are 632,802 and 263,954 (full samples 1,232,091 and 337,334)
  study = c("Liu 2019 Nat Genet (GSCAN, public file excl. 23andMe, median N 632,802)",
            "Liu 2019 Nat Genet (GSCAN, public file excl. 23andMe, median N 263,954)",
            "Codd 2021 Nat Genet (UK Biobank LTL, 472,174 EUR)"),
  dir   = c("GCST007001-GCST008000/GCST007474", "GCST007001-GCST008000/GCST007459", NA),
  file  = c("SmokingInitiation.txt.gz", "CigarettesPerDay.txt.gz", "UKB_telomere_gwas_summarystats.tsv.gz"),
  url   = c(NA, NA, "https://figshare.com/ndownloader/files/28414941?private_link=caa99dc0f76d62990195"),
  stringsAsFactors = FALSE
)
LTL_PAGE <- "https://figshare.com/s/caa99dc0f76d62990195"
GWAS_FTP <- "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"

# ---------- eQTL (eQTL Catalogue release 7, uniformly processed, GRCh38, public EBI FTP) ----------
# OneK1K full cis summary statistics by cell type + GTEx v8 lung; used for SMR and coloc in the genetic layer
EQTL_SETS <- data.frame(
  dataset = c("QTD000609", "QTD000610", "QTD000626", "QTD000271"),
  study   = c("OneK1K", "OneK1K", "OneK1K", "GTEx"),
  label   = c("CD14_Mono", "CD16_Mono", "cDC2", "lung"),
  qts     = c("QTS000038", "QTS000038", "QTS000038", "QTS000015"),
  stringsAsFactors = FALSE
)
EQTL_FTP <- "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL"

# ---------- LD reference and PLINK for Mendelian randomisation (downloaded by 05, used by 52/53) ----------
# 1000 Genomes phase 3 PLINK files of the five super-populations (prepared by MRC-IEU: INDELs removed, SNPs with MAF > 0.01 in that population only,
# GRCh37, rsID). Checked 2026-10-28: HEAD 200, 1,567,805,147 bytes, no md5 file.
# PLINK 1.9 Windows stable build of 2024-10-22 (checked in the S3 bucket listing, 6,584,796 bytes).
LDREF_URL    <- "http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz"
LDREF_BYTES  <- 1567805147
PLINK_URL    <- "https://s3.amazonaws.com/plink1-assets/plink_win64_20241022.zip"
PLINK_BYTES  <- 6584796
LDREF_DIR    <- file.path(DATA_ROOT, "tools", "ldref")
PLINK_EXE    <- file.path(DATA_ROOT, "tools", "plink", "plink.exe")

# ---------- Other public resources ----------
# LINCS 2020 (CMap, Broad): Level 5 signatures of CRISPR knock-outs; the clue.io site was retired on 2026-01-31,
# the files remain public in its S3 bucket (checked 2026-10-23, HEAD 200, 6.5 GB). md5 from the clue.io data page.
LINCS_S3   <- "https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020"
# Population layer: FinnGen Risteys R10 "survival analyses between endpoints" (public API, no registration). R11 and R12 no longer provide this CSV
# (checked 2026-11-03, returns 404), so R10 is used. Two downloads were byte-identical; md5 from the download of 2026-11-03; downloaded and checked by 04.
RISTEYS_RELEASE <- "R10"
RISTEYS_API <- "https://r10.risteys.finngen.fi/api/endpoints"
RISTEYS_FILES <- data.frame(
  endpoint = c("IPF", "C3_BRONCHUS_LUNG"),
  bytes    = c(553606, 765726),
  md5      = c("0b53deeb49d6a7e51f38100b5a1a4b91", "3509b6af13127c5939a5ecc923a86c34"),
  stringsAsFactors = FALSE
)
risteys_file <- function(ep) file.path(DIRS$raw, "risteys_r10", paste0(ep, "_survival-analyses.csv"))
# bulk validation sets (GEO series matrices with data tables, 6.5 MB to 57 MB, checked)
BULK_SETS <- data.frame(
  gse     = c("GSE47460", "GSE47460", "GSE32537", "GSE24206", "GSE31210"),
  disease = c("IPF/ILD", "IPF/ILD", "IPF", "IPF", "LUAD"),
  file    = c("GSE47460-GPL14550_series_matrix.txt.gz", "GSE47460-GPL6480_series_matrix.txt.gz",
              "GSE32537_series_matrix.txt.gz", "GSE24206_series_matrix.txt.gz", "GSE31210_series_matrix.txt.gz"),
  stringsAsFactors = FALSE
)
# bulk validation sets (2): RNA-seq counts, clinical and survival data, array probe annotation (downloaded by 06, used by 30/31).
# HEAD 200 and size (bytes column) checked one by one on 2026-11-02; neither GEO nor UCSC Xena provides md5.
#   GSE150910: lung tissue RNA-seq of IPF 103 / chronic hypersensitivity pneumonitis 82 / control 103 (Furusawa 2020 AJRCCM),
#              gene-level counts (first column gene symbol); the series matrix contains phenotypes only.
#   TCGA-LUAD / LUSC: UCSC Xena GDC Hub, STAR counts as log2(count + 1), rows are versioned Ensembl IDs;
#              survival table (OS, OS.time in days) and clinical table; gene symbols and chromosomes from the GENCODE v36 probe map of the same hub.
#   GPL570 / GPL6244 / GPL6480: annot.gz from GEO (with a Gene symbol column).
#   GPL14550: GEO has no annot.gz; the full data table of the platform page is used (acc.cgi text format, no remote size; downloaded separately by 06 with header and footer checks).
XENA_HUB <- "https://gdc-hub.s3.us-east-1.amazonaws.com/download"
BULK_FILES <- data.frame(
  group = c("GSE150910", "GSE150910",
            rep("TCGA", 7), rep("GPL", 3)),
  kind  = c("counts", "pheno",
            "LUAD counts", "LUAD survival", "LUAD clinical",
            "LUSC counts", "LUSC survival", "LUSC clinical", "probemap",
            "GPL570", "GPL6244", "GPL6480"),
  url   = c("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE150nnn/GSE150910/suppl/GSE150910_gene-level_count_file.csv.gz",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE150nnn/GSE150910/matrix/GSE150910_series_matrix.txt.gz",
            paste0(XENA_HUB, "/TCGA-LUAD.", c("star_counts", "survival", "clinical"), ".tsv.gz"),
            paste0(XENA_HUB, "/TCGA-LUSC.", c("star_counts", "survival", "clinical"), ".tsv.gz"),
            paste0(XENA_HUB, "/gencode.v36.annotation.gtf.gene.probemap"),
            "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
            "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
            "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz"),
  bytes = c(8117424, 11145, 66495260, 5253, 149532, 64209198, 5151, 140899, 3206945,
            8471521, 7193437, 7380104),
  stringsAsFactors = FALSE
)
BULK_FILES$dest <- file.path(DIRS$raw, BULK_FILES$group, basename(BULK_FILES$url))
GPL14550_URL  <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14550&targ=self&form=text&view=data"
GPL14550_FILE <- file.path(DIRS$raw, "GPL", "GPL14550_full_table.txt")

# Additional data and reference files (downloaded by 07; HEAD 200 and size checked on 2026-11-02; Zenodo files carry md5)
#   NATRI_EQTL : Natri 2024 Nat Genet lung single-cell eQTL (GSE227136) -- full LIMIX summary statistics of immune cells and SNP table (51),
#                full LIMIX summary statistics of epithelial cells (59, cell-type eQTL colocalisation at TERT)
#   NATRI_SC   : raw single-cell counts of the same study (mtx per library) and sample phenotypes (series matrix) -- independent replication cohort (25)
#   XENIUM     : Vannan 2025 Nat Genet lung fibrosis Xenium (GSE250346) -- corrected Seurat object and pathology annotations from the authors (45)
#                the preprint version had decoding swaps of 35 genes (see GSE250346_RDS_README.txt); only the object with CORRECTED in its name is used
#   PERTURB    : Papalexi 2021 Nat Genet THP-1 (human monocytic cell line, IFN-gamma stimulated) ECCITE-seq single-cell CRISPR knock-outs (GSE153056) --
#                25 target genes + non-targeting controls, metadata with per-cell sgRNA assignment (gene, guide_ID columns) -- calibration of the perturbation layer (60).
#                The sgRNA-enriched libraries of Draeger 2022 iPSC microglia CROP-seq (GSE178317) on GEO are aligned to the transcriptome only and contain no sgRNA counts,
#                so the target gene of each cell cannot be determined (checked by reading the h5 on 2026-11-02); not used
#   LDSC       : 1000 Genomes European LD scores (with w_hm3.snplist; Zenodo 8182036) (56)
#   LAVA       : LAVA LD block definition (GRCh37, 2,495 blocks; repository josefin-werme/LAVA) (56)
#   LAVA_UKB   : UK Biobank LD reference provided by the LAVA authors (100,000 Europeans, GRCh37, rsID; 7 archives, about 14 GB). From LAVA 0.1.5
#                the authors recommend it instead of 1000 Genomes for European analyses (the latter is small, inflating type I error and biasing local heritability) (56)
#   NICHENET   : NicheNet v2 human prior -- ligand-receptor network (Omnipath integrated version 2023-11-30, Zenodo 10229222) and ligand-target matrix
#                (Zenodo 7074291); the same files as in the official MultiNicheNet tutorial (40)
#   CELLTYPIST : CellTypist Human Lung Cell Atlas model (HLCA, Sikkema 2023; v2) (22). Human_IPF_Lung and Human_PF_Lung are not used:
#                they were trained on GSE136831 and GSE135893, so checking the annotation of these two data sets with them would be circular
GEO_FTP <- "https://ftp.ncbi.nlm.nih.gov/geo/series"
EXTRA_FILES <- data.frame(
  group = c(rep("NATRI_EQTL", 4), rep("NATRI_SC", 2), rep("XENIUM", 4), rep("PERTURB", 2), "LDSC", "LAVA",
            rep("NICHENET", 2), "CELLTYPIST", rep("LAVA_UKB", 7), rep("GEOMX", 6), rep("ATLAS", 2)),
  url = c(paste0(GEO_FTP, "/GSE227nnn/GSE227136/suppl/GSE227136_", c("README.txt", "ILD_eQTL_SNPinfo.tsv.gz",
                                                                       "limix_res_immune.tar.gz", "limix_res_epithelial.tar.gz")),
          paste0(GEO_FTP, "/GSE227nnn/GSE227136/suppl/GSE227136_RAW.tar"),
          paste0(GEO_FTP, "/GSE227nnn/GSE227136/matrix/GSE227136_series_matrix.txt.gz"),
          paste0(GEO_FTP, "/GSE250nnn/GSE250346/suppl/GSE250346_", c("Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds",
                                                                       "RDS_README.txt", "HE_annotations.tar.gz")),
          paste0(GEO_FTP, "/GSE250nnn/GSE250346/matrix/GSE250346_series_matrix.txt.gz"),   # clinical diagnosis of each donor (45)
          "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4633nnn/GSM4633614/suppl/GSM4633614_ECCITE_cDNA_counts.tsv.gz",
          paste0(GEO_FTP, "/GSE153nnn/GSE153056/suppl/GSE153056_ECCITE_metadata.tsv.gz"),
          "https://zenodo.org/records/8182036/files/eur_w_ld_chr.tar.gz?download=1",
          "https://raw.githubusercontent.com/josefin-werme/LAVA/main/support_data/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile",
          "https://zenodo.org/records/10229222/files/lr_network_human_allInfo_30112033.rds?download=1",
          "https://zenodo.org/records/7074291/files/ligand_target_matrix_nsga2r_final.rds?download=1",
          "https://celltypist.cog.sanger.ac.uk/models/Human_Lung_Sikkema/v2/Human_Lung_Atlas.pkl",
          paste0("https://vu.data.surfsara.nl/index.php/s/", c("7NBVIvtPRdu7Qhz", "fy6ITboMojHrQXr", "mRz31q0lq7KMcuI",
                 "89RXxPN2BlOqxLs", "3dU1L2Hap43xuCs", "DQqJ2Sqr49RP4xe", "U8eg5XfTr8qPzPp"), "/download"),
          # GeoMx whole transcriptome (46): UIP with lung squamous cell carcinoma (GSE305762) and fibrotic ILD (GSE255174)
          paste0(GEO_FTP, "/GSE305nnn/GSE305762/suppl/GSE305762_", c("Hs_R_NGS_WTA_v1.0.pkc.gz", "RAW.tar")),
          paste0(GEO_FTP, "/GSE305nnn/GSE305762/matrix/GSE305762_series_matrix.txt.gz"),
          paste0(GEO_FTP, "/GSE255nnn/GSE255174/suppl/GSE255174_", c("RAW.tar", "additional_information.txt.gz")),
          paste0(GEO_FTP, "/GSE255nnn/GSE255174/matrix/GSE255174_series_matrix.txt.gz"),
          # Single-cell atlases (public CELLxGENE h5ad): full Human Lung Cell Atlas (Sikkema 2023; 2,282,447 cells) and
          # extended lung cancer atlas (Salcher 2022; 1,283,972 cells, with LUAD, LUSC, COPD and non-malignant adjacent tissue)
          "https://datasets.cellxgene.cziscience.com/5f863718-02a6-46cb-83e7-52be988b915b.h5ad",
          "https://datasets.cellxgene.cziscience.com/5b319723-5f04-40b9-b044-1683e8a913e5.h5ad"),
  dir = c(rep(file.path(DIRS$eqtl, "natri2024"), 4), rep(file.path(DIRS$raw, "GSE227136"), 2),
          rep(file.path(DIRS$raw, "GSE250346"), 4), rep(file.path(DIRS$raw, "GSE153056"), 2),
          file.path(DIRS$tools, "ldsc"), file.path(DIRS$tools, "lava"), rep(file.path(DIRS$tools, "nichenet"), 2),
          file.path(DIRS$tools, "celltypist"), rep(file.path(DIRS$tools, "lava", "ukb"), 7),
          rep(file.path(DIRS$raw, "GSE305762"), 3), rep(file.path(DIRS$raw, "GSE255174"), 3), rep(file.path(DIRS$raw, "atlas"), 2)),
  bytes = c(2285, 973592329, 11026774251, 7968580659, 4080148480, 12854, 1014335925, 5184, 28290702, 9824, 64135801, 1061834,
            33357890, 63426, 216189, 262116605, 1389969,
            2125499261, 1922789237, 1913638071, 2367297971, 2026421707, 1841138868, 1913810980,
            1974828, 3348480, 5719, 11530240, 20930, 11044, 21860171922, 17616543376),
  md5 = c(rep(NA, 12), "e2f16343c4cfaa76caa7d0c03d26b489", "9637d0a2f16064d5f2a7c1e99e34d459", "b4f5a64e768e96ee3672bd45ada236ff",
          "b09606b04b2d4490418d9028c0e58b9f", NA, rep(NA, 7),
          "d9576cb528c072e3110e871d95b8008a", "1e3e3230d8a2f9cb21b701c4a107757d", NA,
          "65a18785fbd851b8127332bee7113656", "8046c8d113cfc41f79890d791d9f2957", NA, NA, NA),
  stringsAsFactors = FALSE
)
EXTRA_FILES$dest <- file.path(EXTRA_FILES$dir, sub("\\?download=1$", "", basename(EXTRA_FILES$url)))
is_ukb <- EXTRA_FILES$group == "LAVA_UKB"
EXTRA_FILES$dest[is_ukb] <- file.path(EXTRA_FILES$dir[is_ukb],
  paste0("lava-ukb-v1.1_chr", c("1-2", "3-4", "5-6", "7-9", "10-12", "13-16", "17-23"), ".zip"))
rm(is_ukb)
# The atlas files are named by data set ID on CELLxGENE; readable local file names are used instead
is_atlas <- EXTRA_FILES$group == "ATLAS"
EXTRA_FILES$dest[is_atlas] <- file.path(EXTRA_FILES$dir[is_atlas], c("HLCA_full.h5ad", "LuCA_extended.h5ad"))
rm(is_atlas)
# SMR 1.3.1 Windows build: the website has an anti-bot check, so it is downloaded by the user in a browser to DIRS$tools/downloads; 07 checks the md5 and unpacks it to DIRS$tools/smr
SMR_ZIP     <- file.path(DIRS$tools, "downloads", "smr-1.3.1-win-x86_64.zip")
SMR_ZIP_MD5 <- "239e25b8919ed753e96dc50cb66bf3e5"

# ---------- Analysis constants ----------
SEED <- 20261013
set.seed(SEED)
N_CORES <- max(1L, parallel::detectCores() - 2L)
# Parallel worker processes (PSOCK) are always created inside with_psock_env() (our own clusters via make_cluster()). Tested on the analysis machine (2026-11-04,
# via Rscript): with a plain makeCluster(8) only 1 of 8 workers entered R's work loop, the others hung at start-up until time-out; at start-up each worker
# runs the project's .Rprofile to activate renv, and simultaneous activation by several processes is where it hangs. Remedy: switch off renv autoloading in the workers
# (RENV_CONFIG_AUTOLOADER_ENABLED, see renv/activate.R) and pass the library paths of the main process (renv library) to the workers via R_LIBS;
# the environment variables are restored afterwards. After the change, 2, 8 and 20 workers were all ready within 2 seconds, with the renv library as library path.
with_psock_env <- function(expr) {
  keys <- c("R_LIBS", "RENV_CONFIG_AUTOLOADER_ENABLED")
  old <- Sys.getenv(keys, unset = NA, names = TRUE)
  on.exit(for (k in keys) {
    if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, stats::setNames(list(old[[k]]), k))
  }, add = TRUE)
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep), RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
  force(expr)
}
make_cluster <- function(n, setup_timeout = 300) with_psock_env(parallel::makeCluster(n, setup_timeout = setup_timeout))

# Single-cell QC thresholds (as in Fei 2026, for comparability)
QC <- list(min_genes = 300L, max_genes = 6000L, max_mt_pct = 20, min_cells_per_gene = 3L)

say_config <- function() {
  cat("PROJ_ROOT :", PROJ_ROOT, "\n")
  cat("DATA_ROOT :", DATA_ROOT, "\n")
  cat("PYTHON_EXE:", PYTHON_EXE, if (file.exists(PYTHON_EXE)) "(exists)" else "(not yet created)", "\n")
  cat("SMR_EXE   :", if (is.na(SMR_EXE)) "not yet downloaded (see the comment on find_smr)" else SMR_EXE, "\n")
  cat("Cores     :", N_CORES, "\n")
}
