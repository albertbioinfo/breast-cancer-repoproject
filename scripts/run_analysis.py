#!/usr/bin/env python3
"""Run bulk and matched-cell analyses; optionally regenerate the atlas checkpoint."""
import argparse
import json
import os
import sys
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
for variable, folder in {"XDG_CACHE_HOME": "xdg", "MPLCONFIGDIR": "matplotlib", "NUMBA_CACHE_DIR": "numba", "TMPDIR": "tmp"}.items():
    location = ROOT / ".cache" / folder
    location.mkdir(parents=True, exist_ok=True)
    os.environ[variable] = str(location)

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import mmread

sys.path.insert(0, str(ROOT / 'src'))
from breast_cancer_immune_rna.data_validation import read_bulk_counts, match_samples
from breast_cancer_immune_rna.preprocessing import log_cpm
from breast_cancer_immune_rna.signature_scoring import score_signatures
from breast_cancer_immune_rna.bulk_analysis import compare_signatures
from breast_cancer_immune_rna.single_cell_analysis import score_cell_programs, donor_summaries
from breast_cancer_immune_rna.integration import matched_associations
from breast_cancer_immune_rna.visualization import plot_signature_comparison, plot_atlas_integration

PAIRS = [('IFN-gamma response', 'score_IFN-gamma response'), ('T cells','fraction_T-cells'),
         ('T cells','score_T cells'), ('B cells','fraction_B-cells'), ('B cells','score_B cells'),
         ('T cells','score_Cytotoxic'), ('T cells','score_Dysfunctional T-cell'),
         ('IFN-gamma response','score_TAM')]


def build_atlas_counts():
    """Read the supplied GEO archive with strict barcode and gene order checks."""
    path = ROOT / 'data/processed/atlas_counts.h5ad'
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return path
    archive_path = ROOT / 'data/raw/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz'
    with tempfile.TemporaryDirectory(prefix='brca-atlas-', dir=path.parent) as temp:
        with tarfile.open(archive_path, 'r:gz') as archive:
            names = ['count_matrix_sparse.mtx', 'count_matrix_genes.tsv', 'count_matrix_barcodes.tsv', 'metadata.csv']
            files = {name: next(m for m in archive.getmembers() if m.name.endswith('/' + name)) for name in names}
            for name, item in files.items():
                with archive.extractfile(item) as source, (Path(temp)/name).open('wb') as target:
                    import shutil
                    shutil.copyfileobj(source, target)
        folder = Path(temp)
        genes = pd.read_csv(folder/'count_matrix_genes.tsv', header=None)[0].astype(str)
        barcode = pd.read_csv(folder/'count_matrix_barcodes.tsv', header=None)[0].astype(str)
        obs = pd.read_csv(folder/'metadata.csv', index_col=0)
        if not genes.is_unique or not barcode.is_unique or not np.array_equal(barcode,obs.index):
            raise ValueError('Invalid gene/barcode uniqueness or metadata ordering')
        X = mmread(folder/'count_matrix_sparse.mtx').T.tocsr().astype(np.float32)
        if X.shape != (len(barcode), len(genes)):
            raise ValueError('Matrix shape does not match features and barcodes')
        ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes.to_numpy(),name='gene'))).write_h5ad(path,compression='gzip')
    return path


def preprocess_atlas():
    """Create a local Scanpy atlas with the same QC thresholds and dimensions."""
    import scanpy as sc

    atlas = sc.read_h5ad(build_atlas_counts())
    sc.pp.filter_cells(atlas, min_genes=200)
    sc.pp.filter_genes(atlas, min_cells=3)
    atlas.layers['counts'] = atlas.X.copy()
    sc.pp.normalize_total(atlas, target_sum=10000)
    sc.pp.log1p(atlas)
    sc.pp.highly_variable_genes(atlas, n_top_genes=2000, flavor='seurat')
    sc.tl.pca(atlas, n_comps=50, mask_var='highly_variable', random_state=0)
    sc.pp.neighbors(atlas, n_neighbors=15, n_pcs=50, random_state=0)
    sc.tl.umap(atlas, random_state=0)
    sc.tl.leiden(atlas, resolution=1.0, random_state=0, flavor='igraph', n_iterations=2)
    output = ROOT / 'data/processed/atlas_preprocessed.h5ad'
    atlas.write_h5ad(output, compression='gzip')
    print(f'Preprocessed atlas: {atlas.n_obs} cells × {atlas.n_vars} genes')
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--atlas', type=Path, help='Existing preprocessed atlas checkpoint')
    parser.add_argument('--preprocess', action='store_true', help='Recompute the atlas locally with Scanpy')
    args = parser.parse_args()
    table, figures = ROOT/'results/tables', ROOT/'results/figures'
    table.mkdir(parents=True,exist_ok=True); figures.mkdir(parents=True,exist_ok=True)
    counts = read_bulk_counts(ROOT/'data/raw/GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz')
    metadata = match_samples(counts, pd.read_csv(ROOT/'data/geo_sample_metadata.csv'))
    expression, keep = log_cpm(counts, min_cpm=1, min_samples=3)
    all_sets = json.loads((ROOT/'references/gene_sets/gene_sets.json').read_text())
    sets = {name: all_sets[name] for name in ['IFN-gamma response', 'T cells', 'B cells']}
    scores, coverage = score_signatures(expression, sets, min_overlap=0.5)
    primary = compare_signatures(scores, metadata, excluded=['CID3963'])
    geo = compare_signatures(scores, metadata)
    alt = metadata.copy(); alt.loc['CID3963','clinical_subtype'] = 'TNBC'
    sensitivity = compare_signatures(scores, alt)
    scores.rename_axis('sample_id').to_csv(table/'bulk_signature_scores.csv')
    coverage.to_csv(table/'bulk_signature_coverage.csv',index=False)
    primary.to_csv(table/'bulk_signature_comparison.csv',index=False)
    geo.assign(assignment='GEO_IHC_ER').to_csv(table/'bulk_sensitivity_geo.csv',index=False)
    sensitivity.assign(assignment='single_cell_TNBC').to_csv(table/'bulk_sensitivity_singlecell.csv',index=False)
    fig = plot_signature_comparison(scores,metadata,primary,excluded=['CID3963'],seed=42)
    for ext in ['png','pdf']: fig.savefig(figures/f'bulk_immune_signatures.{ext}',dpi=300,bbox_inches='tight')
    plt.close(fig)
    plot_data = scores.join(metadata[['clinical_subtype']]).rename_axis('sample_id').reset_index().melt(id_vars=['sample_id','clinical_subtype'],var_name='signature',value_name='mean_gene_percentile_rank')
    plot_data = plot_data[plot_data.clinical_subtype.isin(['ER+','TNBC']) & plot_data.sample_id.ne('CID3963')]
    plot_data.to_csv(table/'bulk_immune_signatures_plot_data.csv',index=False)
    atlas_path = preprocess_atlas() if args.preprocess else args.atlas
    if atlas_path is not None:
        atlas_path = (ROOT / atlas_path).resolve()
        if not atlas_path.is_relative_to(ROOT):
            raise SystemExit('Place the atlas inside the project folder.')
    if atlas_path is None or not atlas_path.exists():
        raise SystemExit('Provide --atlas PATH for the checkpoint, or --preprocess to compute it.')
    atlas = ad.read_h5ad(atlas_path)
    states = json.loads((ROOT/'references/gene_sets/single_cell_gene_sets.json').read_text())
    state_coverage = score_cell_programs(atlas, states, seed=42)
    donors = donor_summaries(atlas.obs,list(states),min_cells=20)
    matched, assoc = matched_associations(scores,metadata,donors,PAIRS,seed=42,bootstrap=2000)
    state_coverage.to_csv(table/'single_cell_signature_coverage.csv',index=False)
    donors.rename_axis('sample_id').to_csv(table/'single_cell_patient_summary.csv')
    matched.rename_axis('sample_id').to_csv(table/'matched_patient_data.csv')
    assoc.to_csv(table/'bulk_single_cell_associations.csv',index=False)
    fig = plot_atlas_integration(atlas,matched,assoc)
    for ext in ['png','pdf']: fig.savefig(figures/f'atlas_integration.{ext}',dpi=300,bbox_inches='tight')
    plt.close(fig)
    umap = atlas.obs[['orig.ident','celltype_major']].copy()
    umap['UMAP1'],umap['UMAP2'] = atlas.obsm['X_umap'][:,0],atlas.obsm['X_umap'][:,1]
    umap.rename_axis('barcode').to_csv(table/'atlas_umap_plot_data.csv')
    print(f'Bulk: {counts.shape}, {keep.sum()} retained genes; atlas: {atlas.shape}; matched patients: {len(matched)}')
    print(primary.to_string(index=False)); print(assoc.to_string(index=False))


if __name__ == '__main__':
    main()
