"""Transparent within-sample rank scores for fixed gene sets."""

import pandas as pd


def score_signatures(expression: pd.DataFrame, gene_sets: dict, min_overlap: float = 0.5):
    """Average percentile gene rank within each sample for each gene set.

    This is an exploratory rank score, not a cell fraction, ssGSEA, or pathway
    activity estimate. Comparisons are valid within a signature, not between
    signatures. A minimum overlap guard prevents silent partial scoring.
    """
    percentile_ranks = expression.rank(axis=0, pct=True, method='average')
    scores, coverage = {}, []
    for name, members in gene_sets.items():
        genes = sorted(set(members))
        present = sorted(set(genes).intersection(expression.index))
        fraction = len(present) / len(genes) if genes else 0.0
        coverage.append({'signature': name, 'source_genes': len(genes),
                         'retained_genes': len(present), 'coverage': fraction,
                         'missing_genes': ';'.join(sorted(set(genes) - set(present)))})
        if fraction < min_overlap:
            raise ValueError(f'{name}: only {fraction:.1%} of genes are available')
        scores[name] = percentile_ranks.loc[present].mean(axis=0)
    return pd.DataFrame(scores), pd.DataFrame(coverage)
