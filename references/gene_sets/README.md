# Gene set provenance

- IFN-gamma response: HALLMARK_INTERFERON_GAMMA_RESPONSE, MSigDB v2026.2.Hs; obtained 2026-11-30 from https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt. Source collection SHA-256 is in hallmark_ifng_source.sha256. Check MSigDB use and distribution terms before sharing.
- T cells and B cells: PanglaoDB human, canonical_marker=True, exact matching to each cell type; 2020-03-27 snapshot accessed 2026-11-30. These are cell-marker panels, not validated quantitative cell proportions.
- Gene set overlap, absent genes, and filtering are reported by the pipeline.
- Cytotoxic: CellMarker_2024 via Enrichr, `Cytotoxic T Cell Breast Human` (13 genes); TAM: `Tumor Associated Macrophage (TAM) Breast Human` (12 genes); dysfunctional T-cell proxy: `Exhausted CD8+ T Cell Breast Human` (24 genes). Enrichr hosted snapshot `enrichr_2026-11-17`, accessed 2026-11-30. These are marker panels, not direct functional assays or validated state classifiers.
- Four updated IFN Hallmark symbols were mapped to the older atlas annotation using MyGene.info previous symbols: MARCHF1→MARCH1, RIGI→DDX58, TMT1B→METTL7B, WARS1→WARS; all 200 mapped IFN genes were present after QC. Lists used for scoring are in `single_cell_gene_sets.json`.
