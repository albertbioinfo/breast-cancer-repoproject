#!/usr/bin/env python3
"""Run the same bulk functions on a tiny synthetic dataset (no downloads)."""
from pathlib import Path
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
for variable, folder in {"XDG_CACHE_HOME": "xdg", "MPLCONFIGDIR": "matplotlib", "NUMBA_CACHE_DIR": "numba", "TMPDIR": "tmp"}.items():
    location = ROOT / ".cache" / folder
    location.mkdir(parents=True, exist_ok=True)
    os.environ[variable] = str(location)

import pandas as pd
sys.path.insert(0, str(ROOT/'src'))
from breast_cancer_immune_rna.preprocessing import log_cpm
from breast_cancer_immune_rna.signature_scoring import score_signatures
from breast_cancer_immune_rna.bulk_analysis import compare_signatures
counts = pd.read_csv(ROOT/'data/example/counts.csv',index_col=0)
meta = pd.read_csv(ROOT/'data/example/metadata.csv',index_col='sample_id')
expr, _ = log_cpm(counts, min_cpm=1, min_samples=2)
scores, coverage = score_signatures(expr, {'Synthetic immune': ['G1','G2']}, min_overlap=1)
print('Synthetic example only; not a biological result')
print(compare_signatures(scores,meta).to_string(index=False))
