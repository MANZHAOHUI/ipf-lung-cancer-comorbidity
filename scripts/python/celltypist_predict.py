# IPF x lung cancer comorbidity: multi-layer causal framework -- called by 22: independent annotation check with the CellTypist Human Lung Cell Atlas (HLCA) model
# Usage:
#   python celltypist_predict.py features <model.pkl> <out_features.csv>
#       writes the genes used by the model (R then only needs to write the expression of these genes instead of the whole transcriptome to h5ad)
#   python celltypist_predict.py predict <model.pkl> <expr.h5ad> <out_labels.csv>
#       expr.h5ad: cells x model genes, values log1p(per-cell counts scaled to 10,000 by the whole-transcriptome total)
#       CellTypist prediction uses only the model genes (each gene standardised by the model mean and SD, clipped at 10, then logistic regression),
#       so writing only the model genes gives exactly the same predictions as the whole transcriptome; CellTypist warns that the per-cell sum is not 10,000, which can be ignored.
#   Output: cell, predicted_label ("best match", no majority voting), max_prob (probability of that label)
import sys
import pandas as pd
import celltypist
from celltypist import models

mode = sys.argv[1]
model = models.Model.load(sys.argv[2])
if mode == "features":
    pd.DataFrame({"gene": model.features}).to_csv(sys.argv[3], index=False)
    print(f"Model {sys.argv[2]}: {len(model.features)} genes, {len(model.cell_types)} cell types; CellTypist {celltypist.__version__}", flush=True)
elif mode == "predict":
    res = celltypist.annotate(sys.argv[3], model=model, majority_voting=False)
    lab = res.predicted_labels["predicted_labels"].astype(str)
    prob = res.probability_matrix.max(axis=1)
    out = pd.DataFrame({"cell": lab.index.values, "predicted_label": lab.values, "max_prob": prob.loc[lab.index].values})
    out.to_csv(sys.argv[4], index=False)
    print(f"Prediction done: {len(out)} cells", flush=True)
else:
    sys.exit("Mode should be features or predict")
