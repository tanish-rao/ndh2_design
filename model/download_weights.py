import os
from huggingface_hub import snapshot_download

# Your working token
token = os.environ["HF_TOKEN"]  # set HF_TOKEN in your environment; never commit tokens
local_dir = "genslm_25M_local"

# CORRECTED REPO ID: Note the hyphen
repo_id = "ramanathanlab/genslm-25M"

print(f"Attempting to download {repo_id}...")

try:
    snapshot_download(
        repo_id=repo_id,
        local_dir=local_dir,
        local_dir_use_symlinks=False,
        token=token
    )
    print(f"\n✅ SUCCESS! Weights downloaded to: {os.path.abspath(local_dir)}")
except Exception as e:
    print(f"\n❌ FAILED: {e}")