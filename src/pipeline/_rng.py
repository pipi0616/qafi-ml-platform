"""Deterministic per-key random numbers, so every stub is reproducible and order-independent.

A stub that called ``np.random`` once per table would give a protein a different fake score depending
on how many proteins came before it. Seeding from the key instead means stage 1 run on 5 proteins and
on 20,000 gives the same 5 numbers -- the property a real stage needs too, for caching.
"""

from __future__ import annotations

import hashlib

import numpy as np


def rng(seed: int, *parts: str) -> np.random.Generator:
    """A generator seeded by ``seed`` and the key ``parts`` (e.g. a uniprot_id and a pocket_id)."""
    digest = hashlib.sha256("|".join([str(seed), *parts]).encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "big"))
