"""Patient-level summaries of the author's annotated single-cell atlas."""

import numpy as np
import pandas as pd
import scanpy as sc


def score_cell_programs(adata, gene_sets, seed=42):
    """Control-subtracted Scanpy scores on the full QC-retained feature set."""
    coverage = []
    for name, genes in gene_sets.items():
        missing = sorted(set(genes) - set(adata.var_names))
        coverage.append({'signature': name, 'input_genes': len(set(genes)),
                         'detected_genes': len(set(genes)) - len(missing),
                         'missing_genes': ';'.join(missing)})
        if missing:
            raise ValueError(f'{name}: signature genes missing: {missing}')
        sc.tl.score_genes(adata, gene_list=list(dict.fromkeys(genes)), score_name=name,
                          random_state=seed, use_raw=False)
    return pd.DataFrame(coverage)


def donor_summaries(obs, signature_names, min_cells=20):
    """Fractions of all recovered cells and means in relevant cell compartments."""
    count = pd.crosstab(obs['orig.ident'], obs['celltype_major'])
    proportions = count.div(count.sum(axis=1), axis=0)
    proportions.columns = ['fraction_' + str(c) for c in proportions.columns]
    programs = {}
    for name in signature_names:
        if name in ('T cells', 'Cytotoxic', 'Dysfunctional T-cell'):
            mask = obs['celltype_major'].eq('T-cells')
        elif name == 'B cells':
            mask = obs['celltype_major'].eq('B-cells')
        elif name == 'TAM':
            mask = obs['celltype_minor'].eq('Macrophage')
        else:
            mask = pd.Series(True, index=obs.index)
        subset = obs.loc[mask]
        grouped = subset.groupby('orig.ident', observed=True)[name]
        mean = grouped.mean().where(grouped.size() >= min_cells)
        programs['score_' + name] = mean
        programs['n_cells_' + name] = grouped.size()
    return proportions.join(pd.DataFrame(programs), how='outer')
