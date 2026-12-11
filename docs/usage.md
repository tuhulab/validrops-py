# Usage guide

`validrops.validrops(adata)` runs the complete QC pipeline and annotates the
input `AnnData` object in place. It does **not** remove any barcodes. The final
decision is stored in `adata.obs["qc_pass"]`; subset the object yourself when
you want to discard failing barcodes:

```python
clean = adata[adata.obs["qc_pass"]].copy()
```

See the [tutorial](notebooks/tutorial) for a complete walkthrough using real
10x data, or the [API reference](api) for function parameters.

## Pipeline

| Stage | Function | Purpose |
|---|---|---|
| 1. Barcode ranking | `validrops.pp.rank_barcodes` | Rank barcodes by UMI/gene count and estimate the knee separating cells from ambient droplets. |
| 2a. Quality metrics | `validrops.tl.quality_metrics` | Detect species and gene identifiers; calculate mitochondrial, ribosomal, coding, UMI, and feature metrics. |
| 2b. Quality filtering | `validrops.pp.quality_filter` | Apply adaptive mitochondrial, feature/UMI, and coding-fraction filters. |
| 3a. Expression metrics | `validrops.tl.expression_metrics` | Select variable genes, build an embedding and graph-based clusters, and calculate marker statistics. |
| 3b. Expression filtering | `validrops.pp.expression_filter` | Filter clusters with weak marker expression or outlier mitochondrial/ribosomal content. |
| 4. Dead-cell labelling | `validrops.pp.label_dead` | Optionally calculate a dead-cell score and labels; disabled by default. |

Stages can also be run individually. For example, use
`validrops.validrops(adata, stage_three=False)` to run only Stages 1 and 2, or
set `label_dead=True` to enable Stage 4. Stage 4 is slower and stochastic;
provide `random_state=0` for reproducibility.

## Results in `AnnData`

| Location | Contents |
|---|---|
| `adata.obs` | Per-barcode metrics and masks, including `rank_pass`, `log_umis`, `log_features`, `mitochondrial_fraction`, `ribosomal_fraction`, `coding_fraction`, stage-specific `pass_*` fields, cluster labels, and `qc_pass`. With dead-cell labelling enabled, also includes `dead_score` and `label`. |
| `adata.var` | Gene-set masks: `mitochondrial`, `ribosomal`, and `protein_coding`. |
| `adata.obsm` | `X_validrops_pca`, the Stage 3 embedding for QC-passing barcodes. |
| `adata.uns["validrops"]` | Detected thresholds, species and annotation details, gene sets, cluster statistics, surviving clusters, and run parameters. Dead-cell thresholds are included when Stage 4 is enabled. |

## Diagnostic plots

Plotting functions accept an optional Matplotlib `ax` and return an Axes:

```python
validrops.pl.barcode_rank(adata)
validrops.pl.mito_threshold(adata)
validrops.pl.umi_vs_features(adata)
validrops.pl.coding_fraction(adata)
validrops.pl.dead_score(adata)  # requires label_dead=True
```
