# IPF x lung cancer comorbidity: multi-layer causal framework -- called by 25: train a CellTypist model on the harmonised cell types of the discovery cohorts (three single-cell data sets)
# Usage:
#   python celltypist_train.py <expr.h5ad> <labels.csv> <out_model.pkl> <seed>
#       expr.h5ad: cells x genes, values log1p(per-cell counts scaled to 10,000 by the total); labels.csv: columns cell, label
#   Training settings (the large-data settings of the official CellTypist tutorial): mini-batch stochastic gradient descent, sampling balanced by cell type, two rounds of feature selection
#   (after the first round on all genes, the 300 genes with the largest absolute weights per class are taken, and the second round retrains on these genes only).
#   Randomness: mini-batch sampling uses the numpy global RNG (seed fixed before the call); SGD itself uses random_state (passed to sklearn via **kwargs).
#   Expression is normalised by each cell's total over "all shared genes" and only the training genes are written, so the expm1 sum of each row is not 10,000;
#   CellTypist's check_expression looks only at the sum of the first row and is switched off here; the normalisation was checked on the R side (same as the HLCA prediction of 22).
import sys
import numpy as np
import pandas as pd
import anndata as ad
import celltypist

h5, lab_csv, out_pkl, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
adata = ad.read_h5ad(h5)
lab = pd.read_csv(lab_csv).set_index("cell")
if not set(adata.obs_names) == set(lab.index) or lab.index.duplicated().any():
    sys.exit("Cells of labels.csv differ from the h5ad")
labels = lab.loc[adata.obs_names, "label"].astype(str).values
np.random.seed(seed)
model = celltypist.train(adata, labels=labels, use_SGD=True, mini_batch=True, balance_cell_type=True,
                         feature_selection=True, top_genes=300, n_jobs=4, check_expression=False,
                         random_state=seed)
model.write(out_pkl)
print(f"Training done: {adata.n_obs} cells, {len(model.cell_types)} types, {len(model.features)} model genes; CellTypist {celltypist.__version__}",
      flush=True)
