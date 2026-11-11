"""ESM-2 features for APEX: per-residue embeddings plus the predicted contact map.

The APEX repository uses `fair-esm` on CUDA (`src/gat_pipeline/data/esm.py`).  This module gets
the same two tensors out of the HuggingFace port of the same checkpoint -- the contact head
weights ship with `facebook/esm2_*` -- so it runs on Apple MPS or CPU.  One forward pass yields
both the last hidden state and the attention maps the contact head consumes.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import torch

DEFAULT_MODEL = "facebook/esm2_t33_650M_UR50D"
MAX_LEN = 1024  # APEX trims sequences at 1024 residues


def pick_device(prefer: str | None = None) -> torch.device:
    if prefer:
        return torch.device(prefer)
    if torch.cuda.is_available():
        return torch.device("cuda")
    if torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def load_model(model_name: str = DEFAULT_MODEL, device: torch.device | None = None):
    """Return (model, tokenizer, device).  Weights come from the local HF cache."""
    from transformers import AutoTokenizer, EsmModel

    device = device or pick_device()
    tokenizer = AutoTokenizer.from_pretrained(model_name)
    # eager attention: the fused kernels never return the attention maps the contact head needs
    model = EsmModel.from_pretrained(model_name, add_pooling_layer=False, attn_implementation="eager")
    model.eval().to(device)
    return model, tokenizer, device


@torch.no_grad()
def embed_one(
    sequence: str,
    model,
    tokenizer,
    device: torch.device,
    max_len: int = MAX_LEN,
    contact_device: str = "cpu",
) -> tuple[np.ndarray, np.ndarray]:
    """One sequence -> (L x d embeddings, L x L contact probabilities), both float32 numpy.

    `contact_device="cpu"` runs the attention->contact reduction on the CPU; the stacked
    attention tensor is ~2.7 GB at L=1024 and unified memory is easier to keep happy that way.
    """
    seq = sequence[:max_len]
    enc = tokenizer(seq, return_tensors="pt")
    tokens = enc["input_ids"].to(device)
    mask = enc["attention_mask"].to(device)

    out = model(
        input_ids=tokens,
        attention_mask=mask,
        output_attentions=True,
        return_dict=True,
    )
    emb = out.last_hidden_state[0, 1:-1, :].float().cpu().numpy()

    attns = torch.stack([a.to(contact_device) for a in out.attentions], dim=1).float()
    del out
    m = mask.to(contact_device)
    attns = attns * m[:, None, None, None, :]
    attns = attns * m[:, None, None, :, None]
    head = model.contact_head.to(contact_device)
    cmap = head(tokens.to(contact_device), attns)[0].float().numpy()
    model.contact_head.to(device)
    del attns
    return emb, cmap


def cache_path(out_dir: Path, accession: str) -> Path:
    return Path(out_dir) / f"{accession}.npz"


def embed_to_cache(
    records: dict[str, str],
    out_dir: str | Path,
    model_name: str = DEFAULT_MODEL,
    device: str | None = None,
    max_len: int = MAX_LEN,
    log_every: int = 50,
) -> Path:
    """Embed every {accession: sequence} that is not cached yet.  Resumable."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    todo = [k for k in records if not cache_path(out_dir, k).exists()]
    if not todo:
        return out_dir

    model, tokenizer, dev = load_model(model_name, torch.device(device) if device else None)
    import time

    t0 = time.time()
    for i, acc in enumerate(todo, 1):
        emb, cmap = embed_one(records[acc], model, tokenizer, dev, max_len=max_len)
        tmp = cache_path(out_dir, acc).with_suffix(".npz.tmp")
        np.savez(tmp, emb=emb.astype(np.float16), cmap=cmap.astype(np.float16))
        os.replace(tmp, cache_path(out_dir, acc))
        if i % log_every == 0 or i == len(todo):
            rate = (time.time() - t0) / i
            print(
                f"{i}/{len(todo)}  {rate:.2f} s/protein  eta {rate * (len(todo) - i) / 60:.0f} min",
                flush=True,
            )
    return out_dir


def load_cached(out_dir: str | Path, accession: str) -> tuple[np.ndarray, np.ndarray]:
    with np.load(cache_path(out_dir, accession)) as z:
        return z["emb"], z["cmap"]
