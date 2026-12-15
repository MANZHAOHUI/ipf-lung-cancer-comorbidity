# IPF x lung cancer comorbidity: multi-layer causal framework -- called by 60 and 61: Geneformer V2 zero-shot in-silico knockout (in silico deletion)
# Code version: Geneformer repository commit 1f7fbae4 (2026-09-12, huggingface.co/ctheodoris/Geneformer), model Geneformer-V2-104M.
# Usage:
#   python geneformer_perturb.py tokenize <counts.h5ad> <genes.csv> <obs.csv> <out_dir> <nproc>
#       counts.h5ad: cells x genes raw counts (written by BPCells; obs/var names are cell names and gene symbols); genes.csv: column symbol;
#       obs.csv: columns cell, state, n_counts (n_counts = whole-transcriptome total count). Gene symbols are mapped to Ensembl ids with Geneformer's own
#       gene_name_id_dict_gc104M.pkl; unmapped genes are not entered (the mapping rate is printed).
#   python geneformer_perturb.py genes <model_dir> <token_dir> <targets.csv> <out_csv> <max_ncells> <batch> <nproc>
#       deletes the genes in targets.csv (column symbol) one by one and records the change in cosine similarity of the embedding of every other gene (1 - cos, mean over cells).
#   python geneformer_perturb.py goal <model_dir> <token_dir> <targets.csv> <out_csv> <max_ncells> <batch> <nproc> <start> <goal>
#       first computes the mean CLS embeddings of the start and goal states, then deletes genes one by one and records how far the CLS embeddings of start-state cells move towards the goal state
#       (cosine similarity to the goal state after deletion - before deletion, mean over cells).
#   Only genes detected in a cell are deleted (undetected genes are absent from Geneformer's rank encoding); the number of cells for each gene is written to the results.
#   Resuming: after each target gene its rows are appended to <out_csv>.partial.csv; on a rerun, if the task recorded in .partial.key
#   (mode, model, target list, number of cells, start and goal states) matches the current one, completed target genes are skipped (about 2 minutes per gene on the analysis machine,
#   258 genes take more than 8 hours, with one restart midway). If the task differs, old partial results are discarded. When all are done, out_csv is written and the partial results deleted.
#   Windows note: the multiprocess map of datasets starts child processes with spawn, and each child re-imports this script; if the script ran at module top level, every child would
#   rerun tokenize from the start (re-reading the h5ad, rebuilding the input directory, starting more children), and processes grow exponentially until memory is exhausted -- observed on the analysis machine on 2026-11-11:
#   tokenize ran for 6 hours, wrote an empty cells.dataset, and the machine then restarted. So all logic is in main(), called under the __main__ guard,
#   and the R side passes nproc = 1 (only a few hundred to two thousand cells, a single process is enough).
import sys, os, glob, pickle, shutil
import numpy as np
import pandas as pd


def main():
    mode = sys.argv[1]

    if mode == "tokenize":
        import anndata as ad
        from geneformer import TranscriptomeTokenizer, ENSEMBL_DICTIONARY_FILE
        h5, genes_csv, obs_csv, out_dir, nproc = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6])
        a = ad.read_h5ad(h5)
        obs = pd.read_csv(obs_csv).set_index("cell").loc[a.obs_names]
        with open(ENSEMBL_DICTIONARY_FILE, "rb") as f:
            name2id = pickle.load(f)
        sym = pd.read_csv(genes_csv)["symbol"].astype(str).values
        if len(sym) != a.n_vars:
            sys.exit("genes.csv and the h5ad differ in the number of genes")
        ens = np.array([name2id.get(s, "") for s in sym])
        keep = ens != ""
        print(f"Gene symbols mapped to Ensembl: {keep.sum()} / {len(sym)}", flush=True)
        a = a[:, keep].copy()
        a.var["ensembl_id"] = ens[keep]
        a.var["symbol"] = sym[keep]
        a.obs["n_counts"] = obs["n_counts"].values
        a.obs["state"] = obs["state"].astype(str).values
        a.obs["cell"] = a.obs_names.values
        os.makedirs(out_dir, exist_ok=True)
        src = os.path.join(out_dir, "input"); shutil.rmtree(src, ignore_errors=True); os.makedirs(src)
        a.write_h5ad(os.path.join(src, "cells.h5ad"))
        pd.DataFrame({"symbol": sym[keep], "ensembl_id": ens[keep]}).to_csv(os.path.join(out_dir, "gene_map.csv"), index=False)
        tk = TranscriptomeTokenizer({"state": "state", "cell": "cell"}, nproc=nproc, model_version="V2")
        tk.tokenize_data(src, out_dir, "cells", file_format="h5ad")
        print("tokenized", flush=True)
        sys.exit(0)

    import torch
    from geneformer import InSilicoPerturber, EmbExtractor, TOKEN_DICTIONARY_FILE
    model_dir, token_dir, targets_csv, out_csv = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
    max_ncells, batch, nproc = int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8])
    data_file = os.path.join(token_dir, "cells.dataset")
    gmap = pd.read_csv(os.path.join(token_dir, "gene_map.csv"))
    sym2ens = dict(zip(gmap.symbol, gmap.ensembl_id)); ens2sym = dict(zip(gmap.ensembl_id, gmap.symbol))
    with open(TOKEN_DICTIONARY_FILE, "rb") as f:
        tok = pickle.load(f)
    tok2ens = {v: k for k, v in tok.items()}
    targets = [s for s in pd.read_csv(targets_csv)["symbol"].astype(str) if s in sym2ens and sym2ens[s] in tok]
    work = out_csv + "_work"; os.makedirs(work, exist_ok=True)
    torch.manual_seed(0)
    cols = ["target", "gene", "shift", "n_cells_gene", "n_cells"] if mode == "genes" else ["target", "shift_to_goal", "shift_to_start", "n_cells"]

    state_embs = None; cs = None
    if mode == "goal":
        start, goal = sys.argv[9], sys.argv[10]
        cs = {"state_key": "state", "start_state": start, "goal_state": goal, "alt_states": []}
        embex = EmbExtractor(model_type="Pretrained", num_classes=0, emb_mode="cls", max_ncells=None, emb_layer=-1,
                             summary_stat="exact_mean", forward_batch_size=batch, nproc=nproc, model_version="V2")
        state_embs = embex.get_state_embs(cs, model_dir, data_file, work, "state")

    # Resume
    import hashlib
    from datasets import load_from_disk
    n_cells_total = len(load_from_disk(data_file))
    key = hashlib.sha1("|".join([mode, os.path.abspath(model_dir), str(n_cells_total), str(max_ncells)] + sys.argv[9:] + sorted(targets)).encode()).hexdigest()
    f_part, f_key = out_csv + ".partial.csv", out_csv + ".partial.key"
    done = set()
    if os.path.exists(f_part) and os.path.exists(f_key) and open(f_key).read().strip() == key:
        part = pd.read_csv(f_part)
        done = set(part["target"].astype(str))
        print(f"Resuming: results already exist for {len(done)} target genes ({f_part})", flush=True)
    else:
        for f in (f_part, f_key):
            if os.path.exists(f):
                os.remove(f)
        with open(f_key, "w") as fh:
            fh.write(key)
        pd.DataFrame(columns=cols).to_csv(f_part, index=False)

    def append_rows(new_rows):
        pd.DataFrame(new_rows, columns=cols).to_csv(f_part, mode="a", header=False, index=False)

    for i, s in enumerate(targets):
        if s in done:
            continue
        ens = sym2ens[s]
        rows = []
        for f in glob.glob(os.path.join(work, "in_silico_delete_*")):
            os.remove(f)
        isp = InSilicoPerturber(perturb_type="delete", genes_to_perturb=[ens], combos=0, model_type="Pretrained", num_classes=0,
                                emb_mode="cls_and_gene" if mode == "genes" else "cls", cell_states_to_model=cs,
                                state_embs_dict=state_embs, max_ncells=max_ncells, emb_layer=-1, forward_batch_size=batch,
                                nproc=nproc, model_version="V2")
        try:
            isp.perturb_data(model_dir, data_file, work, s)
        except Exception as e:                                     # e.g. no cell detecting this gene
            print(f"[{i + 1}/{len(targets)}] {s}: skipped ({type(e).__name__}: {e})", flush=True)
            continue
        if mode == "genes":
            fs = glob.glob(os.path.join(work, "*_gene_embs_dict_*_raw.pickle"))
            d = {}
            for f in fs:
                with open(f, "rb") as fh:
                    for (pt, at), v in pickle.load(fh).items():
                        v = v if isinstance(v, list) else [v]
                        d.setdefault(at, []).extend(v)
            n_cells = max([len(v) for v in d.values()], default=0)
            for at, v in d.items():
                e = tok2ens.get(at)
                if e is None or e == ens or e not in ens2sym:
                    continue
                rows.append((s, ens2sym[e], float(np.mean(1 - np.array(v))), len(v), n_cells))
        else:
            fs = glob.glob(os.path.join(work, "*_cell_embs_dict_*_raw.pickle"))
            shift = {goal: [], start: []}
            for f in fs:
                with open(f, "rb") as fh:
                    d = pickle.load(fh)
                for st in shift:
                    for k, v in d[st].items():
                        shift[st].extend(v if isinstance(v, list) else [v])
            rows.append((s, float(np.mean(shift[goal])), float(np.mean(shift[start])), len(shift[goal])))
        append_rows(rows)
        for f in glob.glob(os.path.join(data_file, "cache-*.arrow")):
            os.remove(f)                                           # intermediate cache of datasets, about 2 MB per target gene; accumulates unless cleared
        print(f"[{i + 1}/{len(targets)}] {s} done", flush=True)

    out = pd.read_csv(f_part)
    out.to_csv(out_csv, index=False)
    for f in (f_part, f_key):
        os.remove(f)
    shutil.rmtree(work, ignore_errors=True)
    print(f"Wrote {out_csv}: {len(out)} rows", flush=True)


if __name__ == "__main__":
    main()
