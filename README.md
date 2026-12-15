# ipf-lung-cancer-comorbidity

Analysis code for the study

**A genetic paradox in the lung cancer excess of idiopathic pulmonary fibrosis: telomere-linked antagonistic pleiotropy and a shared SPP1+ macrophage expansion**

The study combines four layers of public data: a population registry (FinnGen), germline genetics (Mendelian randomisation, variant clustering, multi-signal colocalisation, with European and East Asian replication), single-cell and spatial transcriptomics, and bulk expression cohorts with clinical outcomes.

## Contents

| Path | Content |
|---|---|
| `scripts/` | 46 R scripts (`run_all.R` runs the analysis scripts in dependency order) |
| `scripts/python/` | 7 Python scripts called from R, and the Python environment (`environment.yml`, `requirements.txt`) |

Raw data and intermediate files are not included. All data are public and are downloaded by scripts `02`-`07`. The SMR program, and the telomere-length GWAS or the GPL14550 annotation if their automatic download is blocked, are downloaded in a browser; the scripts print where to put them (`07_download_extra.R`, `03_download_gwas.R`, `06_download_bulk.R`). The numerical results are reported in the Supplementary Tables of the article.

| Layer | Data |
|---|---|
| Registry | FinnGen Risteys release R10 |
| GWAS | GWAS Catalog GCST90133317, GCST004748, GCST004744, GCST004750, GCST004746, GCST004747, GCST007474, GCST007459, GCST90399720, GCST90399719, GCST90018655; telomere length (Codd et al.) |
| eQTL | eQTL Catalogue QTD000271, QTD000609, QTD000610, QTD000626; GSE227136 (Natri et al.) |
| LD reference | 1000 Genomes Project phase 3 (European and East Asian) |
| Single cell | GSE136831, GSE135893, GSE131907, GSE227136; Human Lung Cell Atlas and extended lung cancer atlas (CELLxGENE) |
| Spatial and regional | GSE250346 (Xenium), GSE305762, GSE255174 |
| Bulk | GSE150910, GSE47460, GSE32537, GSE24206, GSE31210, TCGA-LUAD (Genomic Data Commons) |
| Perturbation benchmark | GSE153056 |

## Environment

R 4.4.1 in RStudio on Windows 11, with an renv library; `01_setup_environment.R` installs and tests the R packages. Python 3.10 (conda environment `ipf_lc_fm`, see the header of `scripts/python/environment.yml`) is used for scVI (21b), CellTypist (22, 25), Geneformer (60, 61) and two data readers (26, 59). External programs: PLINK 1.9, SMR 1.3.1 and JAGS 4.3 (see `00_config.R` and `01_setup_environment.R`). Scripts 21b, 60 and 61 need a CUDA GPU.

## How the scripts are organised

1. Files starting with `00_` are shared components (configuration, logging, downloads, Mendelian randomisation helpers, plotting). Every analysis script sources `00_config.R`.
2. `01`-`07`: environment and data downloads.
3. `10`: registry layer.
4. `20`-`28`: single-cell layer (import, quality control and integration, annotation, the SPP1+ macrophage state and its robustness, independent replication, atlas meta-analysis, shared transcriptional programme, ambient RNA).
5. `29`-`31`: bulk deconvolution and clinical outcomes.
6. `40`-`47d`: cell-cell communication (40), spatial analyses in Xenium (45), regional transcriptomes (46) and the spatially restricted ligand-receptor analysis (47a data check, 47d test; Supplementary Tables S19 and S20).
7. `50`-`59`: genetic layer (GWAS preparation, SMR and colocalisation, bidirectional and multivariable Mendelian randomisation, MR-Horse, genetic correlation, multiple testing, MR-Clust and locus colocalisation, the TERT locus).
8. `60`-`61`: in-silico perturbation, preceded by a calibration against measured knockouts (60).
9. `90_main_figures.R` draws all figures from the result tables of the previous steps.

The primary end points and decision criteria of each analysis are stated in the header of its script. Analyses with negative or inconclusive results (46, 47d, 60, 61) are reported in the article.

## Language and paths

The analyses were run with comments, messages and labels in Chinese. For this release:

- Comments and character strings containing Chinese text were translated into English. All other code tokens are identical to the versions that produced the results (compared token by token with the R parser and the Python tokenizer). The translated scripts were not re-run.
- Run logs are not included.
- Local directory names were replaced by neutral ones. Before running, set `PROJ_ROOT` (`"C:/ipf_lc_project"`), `DATA_ROOT` (`"D:/ipf_lc_data"`) and `PYTHON_EXE` in `00_config.R`, the path in the `source()` line at the top of each script, and `RENV_PROJ` in `run_all.R`.

## Citation

Please cite the archived release of this repository (see `CITATION.cff`). The reference to the article will be added on publication.

## License

MIT, see `LICENSE`.
