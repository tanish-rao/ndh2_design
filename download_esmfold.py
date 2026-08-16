"""
Download ESMFold model from HuggingFace to local path.
Run this on the login node before submitting SLURM jobs.
"""
import os
import httpx

# Disable SSL verification via monkey-patch
original_init = httpx.Client.__init__
def patched_init(self, *args, **kwargs):
    kwargs['verify'] = False
    original_init(self, *args, **kwargs)
httpx.Client.__init__ = patched_init

original_async_init = httpx.AsyncClient.__init__
def patched_async_init(self, *args, **kwargs):
    kwargs['verify'] = False
    original_async_init(self, *args, **kwargs)
httpx.AsyncClient.__init__ = patched_async_init

os.environ['CURL_CA_BUNDLE'] = ''
os.environ['REQUESTS_CA_BUNDLE'] = ''

from huggingface_hub import snapshot_download

save_dir = '/resnick/groups/shapirolab/trao2/ndh2_design/esmfold_model'
os.makedirs(save_dir, exist_ok=True)

print(f"Downloading ESMFold model to {save_dir}...")
print("This will download ~2.7GB, please wait...")

snapshot_download(
    repo_id='facebook/esmfold_v1',
    local_dir=save_dir,
    ignore_patterns=["*.msgpack", "flax_model*", "tf_model*", "rust_model*"]
)

print(f"Done! Model saved to {save_dir}")
