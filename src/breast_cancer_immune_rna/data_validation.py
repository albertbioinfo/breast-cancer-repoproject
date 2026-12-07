"""Input checks for the public GSE176078 expression matrix."""

from pathlib import Path
import tarfile
import numpy as np
import pandas as pd


def read_bulk_counts(path: str | Path) -> pd.DataFrame:
    """Read the single TSV inside the GEO archive, whose suffix is misleading."""
    with tarfile.open(path, 'r:gz') as archive:
        files = [item for item in archive.getmembers() if item.isfile()]
        if len(files) != 1:
            raise ValueError(f'Expected one bulk table, found {len(files)}')
        handle = archive.extractfile(files[0])
        if handle is None:
            raise ValueError('Cannot read bulk table from archive')
        counts = pd.read_csv(handle, sep='\t', index_col=0)
    if counts.index.has_duplicates or counts.columns.has_duplicates:
        raise ValueError('Gene and sample identifiers must be unique')
    if not np.isfinite(counts.to_numpy()).all() or (counts < 0).any().any():
        raise ValueError('Counts must be finite and nonnegative')
    return counts


def match_samples(counts: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    """Match every count column explicitly; reject duplicate or missing IDs."""
    if metadata['sample_id'].duplicated().any():
        raise ValueError('Duplicate sample IDs in metadata')
    metadata = metadata.set_index('sample_id')
    missing = counts.columns.difference(metadata.index)
    if len(missing):
        raise ValueError(f'Missing metadata for samples: {missing.tolist()}')
    return metadata.loc[counts.columns].copy()
