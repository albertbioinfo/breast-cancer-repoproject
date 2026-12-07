"""Library-size normalization for fractional bulk estimated counts."""

import numpy as np
import pandas as pd


def log_cpm(counts: pd.DataFrame, min_cpm: float = 1.0, min_samples: int = 3):
    """Return log2(CPM + 1) for genes expressed in at least min_samples.

    Counts can be fractional: no integer rounding is performed. CPM uses the
    full library totals before low-expression genes are removed.
    """
    libraries = counts.sum(axis=0)
    if (libraries <= 0).any():
        raise ValueError('Each sample must have a positive library size')
    cpm = counts.div(libraries, axis='columns') * 1_000_000
    keep = (cpm >= min_cpm).sum(axis=1) >= min_samples
    if not keep.any():
        raise ValueError('No genes pass the expression filter')
    return np.log2(cpm.loc[keep] + 1), keep
