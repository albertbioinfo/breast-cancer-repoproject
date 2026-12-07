"""Donor-level matched bulk/single-cell associations."""

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests


def matched_associations(bulk_scores, metadata, donor_summary, pairs, excluded=('CID3963',), seed=42, bootstrap=2000):
    """Spearman correlations with patient bootstrap intervals and BH adjustment."""
    joined = bulk_scores.join(metadata[['clinical_subtype']], how='inner').join(donor_summary, how='inner')
    joined = joined.loc[joined['clinical_subtype'].isin(['ER+', 'TNBC']) & ~joined.index.isin(excluded)].copy()
    rng = np.random.default_rng(seed)
    rows = []
    for bulk_name, cell_column in pairs:
        data = joined[[bulk_name, cell_column]].dropna()
        x, y = data[bulk_name].to_numpy(), data[cell_column].to_numpy()
        if len(data) < 5 or np.unique(x).size < 2 or np.unique(y).size < 2:
            rows.append({'bulk_signature': bulk_name, 'single_cell_measure': cell_column, 'n_patients': len(data),
                         'spearman_rho': np.nan, 'ci_lower': np.nan, 'ci_upper': np.nan, 'p_value': np.nan})
            continue
        rho, p = spearmanr(x,y)
        draws = []
        for _ in range(bootstrap):
            idx = rng.integers(0,len(x),len(x))
            if np.unique(x[idx]).size > 1 and np.unique(y[idx]).size > 1:
                draws.append(spearmanr(x[idx], y[idx]).statistic)
        low, high = np.percentile(draws, [2.5,97.5]) if draws else (np.nan,np.nan)
        rows.append({'bulk_signature': bulk_name, 'single_cell_measure': cell_column, 'n_patients': len(data),
                     'spearman_rho': rho, 'ci_lower': low, 'ci_upper': high, 'p_value': p})
    result = pd.DataFrame(rows)
    valid = result.p_value.notna()
    result['q_bh'] = np.nan
    result.loc[valid, 'q_bh'] = multipletests(result.loc[valid, 'p_value'], method='fdr_bh')[1]
    return joined, result
