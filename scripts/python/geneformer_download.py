# IPF x lung cancer comorbidity: multi-layer causal framework -- download the Geneformer code, gene dictionaries and V2-104M weights (pinned commit 1f7fbae4)
# Usage (Anaconda Prompt, ipf_lc_fm environment):
#   python C:\ipf_lc_project\scripts\python\geneformer_download.py
# Why a script rather than a one-line command: connections to huggingface.co were slow and unstable on the analysis machine; huggingface_hub by default waits only 10 seconds per request
#   and downloads several files concurrently, so the whole download was easily interrupted. Here the timeout is 120 seconds, one file at a time, with automatic resume after interruption (up to 30 times),
#   and the size of each file is checked against the repository record at the end. Connects directly to huggingface.co; hf-mirror.com is not used (that mirror redirects LFS files to huggingface.co,
#   and huggingface_hub raises FileMetadataError). About 430 MB.
#   Xet transfer switched off (HF_HUB_DISABLE_XET=1): on the analysis machine both runs exited without any error when the first large file started downloading, consistent with a crash of the hf_xet native extension
#   on Windows; with it switched off, large files are downloaded through the HTTP channel of Hugging Face (the same path as tested with curl).
import os, sys, time
from fnmatch import fnmatch

os.environ.pop("HF_ENDPOINT", None)                 # must be set before importing huggingface_hub
os.environ["HF_HUB_DOWNLOAD_TIMEOUT"] = "120"
os.environ["HF_HUB_ETAG_TIMEOUT"] = "120"
os.environ["HF_HUB_DISABLE_XET"] = "1"             # large files of this repository are stored on Xet; on Windows the native hf_xet download exits the process without an error, so plain HTTP is used
from huggingface_hub import snapshot_download, HfApi

REPO = "ctheodoris/Geneformer"
REV = "1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5"
DEST = r"D:\ipf_lc_data\tools\Geneformer"
PATS = ["geneformer/*", "setup.py", "MANIFEST.in", "requirements.txt", "Geneformer-V2-104M/*"]


def retry(fn, what, n=30, wait=30):
    for i in range(1, n + 1):
        try:
            return fn()
        except Exception as e:
            print(f"{what}: interruption {i} ({type(e).__name__}), resuming in {wait} s", flush=True)
            time.sleep(wait)
    sys.exit(f"{what}: not finished after {n} attempts; check the network and run this script again (downloaded parts are kept)")


retry(lambda: snapshot_download(REPO, revision=REV, allow_patterns=PATS, local_dir=DEST, max_workers=1), "download")
info = retry(lambda: HfApi().model_info(REPO, revision=REV, files_metadata=True), "reading the file list")
files = [f for f in info.siblings if any(fnmatch(f.rfilename, p) for p in PATS)]
bad = []
for f in files:
    lp = os.path.join(DEST, f.rfilename)
    sz = os.path.getsize(lp) if os.path.exists(lp) else -1
    if sz != f.size:
        bad.append(f"{f.rfilename}: local {sz} bytes, should be {f.size} bytes")
if bad:
    sys.exit("The size of the following files does not match; run this script again:\n" + "\n".join(bad))
print(f"All {len(files)} files match the sizes recorded in the repository, {sum(f.size for f in files):,} bytes in total", flush=True)
