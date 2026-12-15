# IPF x lung cancer comorbidity: multi-layer causal framework -- called by 26: export cell metadata and the gene table from the h5ad of an integrated atlas (the expression matrix is not read)
# Usage:
#   python atlas_obs.py <atlas.h5ad> <out_obs.csv.gz> <out_var.csv> <column1,column2,...>
#       out_obs: cell (cell id) + the requested obs columns; row order = cell order in the h5ad (one-to-one with the rows of raw/X)
#       out_var: gene_id (index of raw/var, Ensembl id), feature_name (gene symbol); row order = column order of raw/X
#   Reads the AnnData on-disk format directly with h5py (categorical column = categories + codes; nullable column = values + mask),
#   without anndata, so it does not depend on the anndata version and never loads the 20 GB matrix into memory.
#   Missing values are written as empty strings; exits with an error if a requested column does not exist.
import sys
import h5py
import numpy as np
import pandas as pd

h5, out_obs, out_var, cols = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(",")


def dec(a):
    return np.array([x.decode("utf-8") if isinstance(x, bytes) else x for x in a], dtype=object)


def read_col(g, name):
    if isinstance(g, h5py.Group):
        if "categories" in g and "codes" in g:
            cats, codes = dec(g["categories"][:]), g["codes"][:]
            out = np.empty(len(codes), dtype=object)
            ok = codes >= 0
            out[ok] = cats[codes[ok]]
            out[~ok] = None
            return out
        if "values" in g and "mask" in g:
            v = g["values"][:].astype(object)
            v[g["mask"][:].astype(bool)] = None
            return v
        sys.exit(f"Unrecognised storage format of column {name}: {list(g.keys())}")
    v = g[:]
    return dec(v) if v.dtype.kind in "OS" else v


with h5py.File(h5, "r") as f:
    obs = f["obs"]
    miss = [c for c in cols if c not in obs]
    if miss:
        sys.exit("Columns not in obs: " + ", ".join(miss))
    idx = obs.attrs.get("_index", "_index")
    df = pd.DataFrame({"cell": read_col(obs[idx], idx)})
    for c in cols:
        df[c] = read_col(obs[c], c)
    n_obs, n_var = (int(x) for x in f["raw/X"].attrs["shape"])
    if len(df) != n_obs:
        sys.exit(f"obs has {len(df)} rows, but raw/X has {n_obs} cells")
    var = f["raw/var"]
    vidx = var.attrs.get("_index", "_index")
    vdf = pd.DataFrame({"gene_id": read_col(var[vidx], vidx), "feature_name": read_col(var["feature_name"], "feature_name")})
    if len(vdf) != n_var:
        sys.exit(f"raw/var has {len(vdf)} rows, but raw/X has {n_var} genes")
df.to_csv(out_obs, index=False, compression="gzip")
vdf.to_csv(out_var, index=False)
print(f"{h5}: {n_obs} cells, {n_var} genes; exported {len(cols)} obs columns", flush=True)
