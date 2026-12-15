# IPF x lung cancer comorbidity: multi-layer causal framework -- called by 21b: scVI integration (route B)
# Usage: python scvi_integrate.py <counts.h5ad> <obs.csv> <out.parquet> <seed>
#   counts.h5ad: raw counts of the 2,000 highly variable genes selected by 21 (cells x genes), written by BPCells
#   obs.csv    : two columns cell and sample, row order equal to the cell order of the h5ad (checked by the script; stops if not)
#   out.parquet: column cell + scVI latent space (30 dimensions)
# Model: scvi-tools SCVI, batch = sample (library), 2 layers, 30 latent dimensions, negative binomial likelihood, other settings default (number of epochs set automatically from the number of cells).
import sys, time
import numpy as np
import pandas as pd
import anndata as ad
import scvi
import torch

h5, obs_csv, out, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
scvi.settings.seed = seed
t0 = time.time()
adata = ad.read_h5ad(h5)
obs = pd.read_csv(obs_csv)
print(f"Read {adata.n_obs} cells x {adata.n_vars} genes; GPU available: {torch.cuda.is_available()}", flush=True)
if adata.n_obs != len(obs):
    sys.exit(f"Numbers of cells differ: h5ad {adata.n_obs}, obs.csv {len(obs)}")
if not np.array_equal(adata.obs_names.values, obs["cell"].values):
    sys.exit("Cell order of the h5ad differs from obs.csv")
x = adata.X
xs = x[:1000].toarray() if hasattr(x, "toarray") else np.asarray(x[:1000])
if np.any(xs < 0) or not np.allclose(xs, np.round(xs)):
    sys.exit("Input is not raw counts (negative or non-integer values)")
adata.obs["sample"] = obs["sample"].astype(str).values
scvi.model.SCVI.setup_anndata(adata, batch_key="sample")
model = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb")
model.train(accelerator="gpu" if torch.cuda.is_available() else "cpu", devices=1)
hist = model.history["elbo_train"]
print(f"Training done: {len(hist)} epochs, last-epoch ELBO {float(hist.iloc[-1, 0]):.2f}; {(time.time() - t0) / 60:.1f} min", flush=True)
z = model.get_latent_representation()
df = pd.DataFrame(z, columns=[f"scvi_{i + 1}" for i in range(z.shape[1])])
df.insert(0, "cell", adata.obs_names.values)
df.to_parquet(out, index=False)
print(f"Wrote {out}", flush=True)
