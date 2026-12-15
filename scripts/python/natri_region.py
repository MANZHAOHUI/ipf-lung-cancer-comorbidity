# IPF x lung cancer comorbidity: multi-layer causal framework -- called by 59: stream all eQTL results of genes in a region out of the Natri 2024 LIMIX archive
# Usage: python natri_region.py <limix_res_*.tar.gz> <out.tsv.gz> <chromosome> <gene start lower bound> <gene start upper bound>
#   Reads the archive once without extracting it to disk; keeps all rows of genes whose feature_chromosome equals the given chromosome and whose feature_start lies in the given range.
#   Output: tab-separated, first column celltype (file name inside the archive minus _qtl_results_all.txt), the other columns as in the LIMIX files.
#   Exits with an error if a file header differs from the expected one (the same check as when 51 reads this format).
import gzip
import os
import sys
import tarfile
import time

tar_path, out_path, chrom = sys.argv[1], sys.argv[2], sys.argv[3]
lo, hi = float(sys.argv[4]), float(sys.argv[5])
EXPECT = ["feature_id", "snp_id", "p_value", "beta", "beta_se", "empirical_feature_p_value", "feature_chromosome",
          "feature_start", "feature_end", "n_samples", "n_e_samples", "alpha_param", "beta_param", "rho",
          "snp_chromosome", "snp_position", "assessed_allele", "call_rate", "maf", "hwe_p"]
SUFFIX = "_qtl_results_all.txt"
i_chr, i_start = EXPECT.index("feature_chromosome"), EXPECT.index("feature_start")


def chrom_of(b):
    s = b.decode().strip()
    return s[:-2] if s.endswith(".0") else s


t0 = time.time()
n_members = 0
with tarfile.open(tar_path, "r|gz") as tf, gzip.open(out_path, "wt") as out:
    out.write("celltype\t" + "\t".join(EXPECT) + "\n")
    for m in tf:
        if not m.isfile() or not m.name.endswith(SUFFIX):
            continue
        ct = os.path.basename(m.name)[: -len(SUFFIX)]
        f = tf.extractfile(m)
        hdr = f.readline().decode().rstrip("\r\n")
        sep = "\t" if "\t" in hdr else " "
        if hdr.split(sep) != EXPECT:
            sys.exit(f"Header of {m.name} differs from the expected one: {hdr}")
        bsep = sep.encode()
        prefix, keep, n_all, n_keep, genes = None, False, 0, 0, set()
        for line in f:
            n_all += 1
            if prefix is None or not line.startswith(prefix):
                parts = line.split(bsep)
                prefix = parts[0] + bsep
                try:
                    keep = chrom_of(parts[i_chr]) == chrom and lo <= float(parts[i_start]) <= hi
                except ValueError:
                    keep = False
                if keep:
                    genes.add(parts[0].decode())
            if keep:
                n_keep += 1
                out.write(ct + "\t" + line.decode().rstrip("\r\n").replace(sep, "\t") + "\n")
        n_members += 1
        print(f"  {ct}: {n_all:,} rows, {n_keep:,} kept ({len(genes)} genes), cumulative {(time.time() - t0) / 60:.1f} min", flush=True)
if n_members == 0:
    sys.exit("No *" + SUFFIX + " file in the archive")
print(f"Done: {n_members} cell types", flush=True)
