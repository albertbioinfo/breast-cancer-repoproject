#!/usr/bin/env python3
"""Download the public GEO processed inputs and verify the local manifest."""
import hashlib
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
for variable, folder in {"XDG_CACHE_HOME": "xdg", "MPLCONFIGDIR": "matplotlib", "NUMBA_CACHE_DIR": "numba", "TMPDIR": "tmp"}.items():
    location = ROOT / ".cache" / folder
    location.mkdir(parents=True, exist_ok=True)
    os.environ[variable] = str(location)

import pandas as pd
from urllib.request import urlopen


def digest(path):
    sha = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            sha.update(block)
    return sha.hexdigest()


def main():
    manifest = pd.read_csv(ROOT / 'data/data_manifest.csv')
    dest = ROOT / 'data/raw'
    dest.mkdir(parents=True, exist_ok=True)
    for row in manifest.itertuples(index=False):
        path = dest / row.filename
        if not path.exists():
            partial = path.with_suffix(path.suffix + '.part')
            with urlopen(row.url, timeout=90) as source, partial.open('wb') as target:
                for block in iter(lambda: source.read(1024 * 1024), b''):
                    target.write(block)
            if partial.stat().st_size != row.size_bytes or digest(partial) != row.checksum:
                raise ValueError(f'Checksum or size mismatch: {row.filename}')
            partial.replace(path)
        if path.stat().st_size != row.size_bytes or digest(path) != row.checksum:
            raise ValueError(f'Checksum or size mismatch: {row.filename}')
        print(f'Verified: {row.filename} ({row.size_bytes:,} bytes)')


if __name__ == '__main__':
    main()
