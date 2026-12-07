"""Publication-oriented figures for immune signature comparisons."""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats


def plot_signature_comparison(scores, metadata, comparison, excluded=(), seed=42):
    """Show sample scores, mean and 95% t CI, separately for each signature."""
    groups = ['ER+', 'TNBC']
    colors = {'ER+':'#0072B2', 'TNBC':'#D55E00'}
    labels = {'IFN-gamma response':'IFN-γ response', 'T cells':'T-cell markers', 'B cells':'B-cell markers'}
    fig, axes = plt.subplots(1, len(comparison), figsize=(7.2, 3.0), sharey=True, layout='constrained')
    rng = np.random.default_rng(seed)
    for i, (ax, (_, row)) in enumerate(zip(np.atleast_1d(axes), comparison.iterrows())):
        name = row['signature']
        for x, group in enumerate(groups):
            ids = metadata.index[(metadata['clinical_subtype'] == group) & ~metadata.index.isin(excluded)]
            ids = ids.intersection(scores.index)
            values = scores.loc[ids, name].to_numpy(float)
            jitter = rng.uniform(-0.11, 0.11, len(values))
            ax.scatter(x + jitter, values, s=19, alpha=0.8, color=colors[group], edgecolor='white', linewidth=0.35, zorder=3)
            half_ci = stats.t.ppf(0.975, len(values)-1)*stats.sem(values)
            ax.errorbar(x, np.mean(values), yerr=half_ci, color='black', capsize=3, fmt='_', markersize=10, lw=1.1, zorder=4)
        ax.set_xticks([0,1], [f"ER+\n(n={int(row['n_ER'])})", f"TNBC\n(n={int(row['n_TNBC'])})"], fontsize=8)
        ax.set_title(labels.get(name, name), fontsize=9, weight='bold')
        ax.text(0.5, 0.98, f"BH q = {row['q_bh']:.3f}", transform=ax.transAxes, ha='center', va='top', fontsize=8)
        ax.text(-0.16, 1.04, chr(97+i), transform=ax.transAxes, fontsize=10, weight='bold')
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(axis='y', labelsize=8)
    axes[0].set_ylabel('Mean gene percentile rank', fontsize=9)
    return fig


def plot_atlas_integration(atlas, matched, associations, seed=42):
    """Atlas UMAP and the patient-level interferon correlation."""
    rng = np.random.default_rng(seed)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), layout='constrained')
    obs = atlas.obs
    order = rng.permutation(len(obs))
    palette = plt.get_cmap('tab10')
    for i, label in enumerate(sorted(obs['celltype_major'].unique())):
        idx = order[obs['celltype_major'].to_numpy()[order] == label]
        axes[0].scatter(*atlas.obsm['X_umap'][idx].T, s=0.5, alpha=.65,
                        color=palette(i), label=label, rasterized=True)
    axes[0].set(xlabel='UMAP 1', ylabel='UMAP 2', title='Atlas cell annotations')
    axes[0].legend(title='Cell type', fontsize=8, title_fontsize=8, frameon=False,
                   loc='upper left', bbox_to_anchor=(1.0, 1.0), markerscale=5)
    x, y = matched['IFN-gamma response'], matched['score_IFN-gamma response']
    for group, color in [('ER+', '#0072B2'), ('TNBC', '#D55E00')]:
        sel = matched.clinical_subtype.eq(group)
        axes[1].scatter(x[sel], y[sel], s=25, c=color, label=f'{group} (n={sel.sum()})',
                        edgecolor='white', linewidth=.4)
    row = associations.loc[(associations.bulk_signature == 'IFN-gamma response') &
                           (associations.single_cell_measure == 'score_IFN-gamma response')].iloc[0]
    axes[1].text(.03, .97, f'Spearman ρ = {row.spearman_rho:.2f}\nAdjusted q = {row.q_bh:.3f}',
                 transform=axes[1].transAxes, va='top', fontsize=8)
    axes[1].set(xlabel='Bulk IFN-γ signature\n(mean gene percentile rank)',
                ylabel='Single-cell IFN-γ score\n(control-subtracted)', title='Matched patients')
    axes[1].legend(frameon=False, fontsize=8, loc='lower right')
    for i, ax in enumerate(axes):
        ax.spines[['top', 'right']].set_visible(False)
        ax.text(-.15, 1.05, chr(97+i), transform=ax.transAxes, weight='bold', fontsize=10)
        ax.tick_params(labelsize=8)
    return fig
