# validrops-py

[![PyPI][badge-pypi]][pypi]
[![Tests][badge-tests]][tests]
[![Documentation][badge-docs]][documentation]
[![License][badge-license]][license]
[![Python 3.11+][badge-python]][pypi]

[badge-pypi]: https://img.shields.io/pypi/v/validrops-py
[badge-tests]: https://img.shields.io/github/actions/workflow/status/tuhulab/validrops-py/test.yaml?branch=main
[badge-docs]: https://img.shields.io/readthedocs/validrops-py
[badge-license]: https://img.shields.io/github/license/tuhulab/validrops-py
[badge-python]: https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white

Automated, adaptive quality control for droplet-based single-cell and
single-nucleus RNA-seq data.

`validrops` is a Python/scverse port of the R package
[valiDrops](https://doi.org/10.1093/nargab/lqad101) (Kavaliauskaite & Madsen,
2023). It ranks barcodes, filters on dataset-adaptive quality metrics, removes
clusters lacking coherent marker expression, and optionally labels dead cells —
annotating an `AnnData` object **in place** without silently removing barcodes.

- **Dataset-adaptive thresholds** — learns per-dataset cutoffs instead of
  applying fixed heuristics across tissues, chemistries, and modalities
  (scRNA-seq, snRNA-seq, spatial Visium).
- **Built-in 6-species annotation** — automatically detects human, mouse, rat,
  zebrafish, worm, or fly across gene Symbols, Ensembl, NCBI/Entrez, HGNC, and
  MGI identifiers.
- **scverse conventions** — modular `pp`, `tl`, and `pl` namespaces operating
  in place on `AnnData` (no `scanpy` runtime dependency required).
- **Self-contained & R-validated** — pure Python/NumPy/SciPy/scikit-learn/igraph
  stack with no R runtime needed, validated stage-by-stage against R `valiDrops`.

The package is distributed on PyPI as **`validrops-py`** (to distinguish it from
the original R package) and imported as **`validrops`**. A runnable walkthrough
on real 10x data is available in the [tutorial][] (also shipped as
`docs/notebooks/tutorial.ipynb`).

## Installation

Python **3.11 or newer** is required.

```bash
pip install validrops-py
```

Or with [uv][]:

```bash
uv add validrops-py
```

> **Note:** `validrops-py` depends on `anndata` directly, not `scanpy`. Install
> `scanpy` alongside it if you use `scanpy.read_10x_h5` / `scanpy.read_10x_mtx`
> to load raw 10x matrices.

For development from source:

```bash
git clone https://github.com/tuhulab/validrops-py.git
cd validrops-py
uv sync --group test --group dev
```

## Quick start

```python
import scanpy as sc
import validrops

# Load raw (unfiltered) counts: cells x genes
adata = sc.read_10x_h5("raw_feature_bc_matrix.h5")
adata.var_names_make_unique()

# Run the full QC pipeline in place
validrops.validrops(adata)

# Subset to passing barcodes
clean = adata[adata.obs["qc_pass"]].copy()
```

Nothing is removed from `adata` during QC. The final verdict lands in
`adata.obs["qc_pass"]`, per-stage masks and metrics in `adata.obs`, gene-set
masks in `adata.var`, the Stage-3 PCA embedding in `adata.obsm["X_validrops_pca"]`,
and detected thresholds, gene sets, and parameters in `adata.uns["validrops"]`.

### Common options and diagnostic plots

```python
# Skip Stage-3 expression clustering (Stage 1 + 2 only)
validrops.validrops(adata, stage_three=False)

# Enable Stage-4 dead-cell labelling (off by default: slower and stochastic)
validrops.validrops(adata, label_dead=True, random_state=0)

# Inspect diagnostic plots (each accepts an optional matplotlib Axes via ax=)
validrops.pl.barcode_rank(adata)
validrops.pl.mito_threshold(adata)
validrops.pl.umi_vs_features(adata)
validrops.pl.coding_fraction(adata)
validrops.pl.dead_score(adata)  # requires label_dead=True
```

You can also invoke each stage individually (`validrops.pp.rank_barcodes`,
`validrops.tl.quality_metrics`, `validrops.pp.quality_filter`,
`validrops.tl.expression_metrics`, `validrops.pp.expression_filter`,
`validrops.pp.label_dead`); see the [API reference][api] for all parameters.

## Pipeline

| Stage | Function | What it does |
|---|---|---|
| 1. Barcode ranking | `validrops.pp.rank_barcodes` | Rank barcodes by UMI/gene count and detect the knee separating cells from ambient droplets |
| 2a. Quality metrics | `validrops.tl.quality_metrics` | Auto-detect species/IDs and compute per-barcode mito, ribo, coding fractions and log UMIs/features |
| 2b. Quality filtering | `validrops.pp.quality_filter` | Adaptive mito-fraction cap, feature↔UMI residual band, coding-fraction (and optional contrast) band |
| 3a. Expression metrics | `validrops.tl.expression_metrics` | Binomial deviance HVG selection, SVD embedding, SNN + Louvain clustering, per-cluster marker stats |
| 3b. Expression filtering | `validrops.pp.expression_filter` | Drop clusters lacking coherent marker expression or with outlier mito/ribo content |
| 4. Dead-cell labelling | `validrops.pp.label_dead` | Heuristic dead-cell score + consensus ridge-training loop (off by default) |

### Annotations written to `AnnData`

| Slot | Keys |
|---|---|
| `adata.obs` | `rank_pass`, `log_umis`, `log_features`, `mitochondrial_fraction`, `ribosomal_fraction`, `coding_fraction`, `pass_mito`, `pass_distance`, `pass_coding`, `pass_contrast`, `cluster`, `cluster_shallow`, `qc_pass` (plus `dead_score`, `label` when `label_dead=True`) |
| `adata.var` | `mitochondrial`, `ribosomal`, `protein_coding` |
| `adata.obsm` | `X_validrops_pca` (Stage-3 SVD embedding for QC-passing barcodes) |
| `adata.uns["validrops"]` | `rank_threshold`, `barcode_ranks`, `species`, `annotation_column`, `gene_sets`, `mitochondrial_threshold`, `mito_threshold_method`, `cluster_stats`, `min_significance_level`, `surviving_clusters`, `params` (plus `label_threshold`, `label_flag` when `label_dead=True`) |

## Validation and benchmarks

### Validation against R `valiDrops`

Measured against R-generated reference fixtures on 10x PBMC 4K
(`tests/reference_outputs/`, regenerated by `tests/R/generate_reference.R`):

| Stage | Metric | Value |
|---|---|---|
| Stage 1 `rank_barcodes` | barcode concordance | 1.0000 |
| Stage 2a `quality_metrics` | Pearson *r* | > 0.99 |
| Stage 2b `quality_filter` | barcode concordance | 1.0000 |
| Stage 3a embedding | per-PC \|*r*\| vs `irlba` | ~1.0 |
| Stage 3a variable features | set overlap vs R | 100% |
| Stage 3a deep clustering | ARI vs Seurat | ~0.74–0.86 (structural ceiling, see below) |
| Stage 3b `expression_filter` | barcode concordance (R inputs) | exact; end-to-end 0.9261 |
| Stage 4a dead score | `rtol` | 1e-10 |
| Stage 4a soft labels | exact match | yes (107-dead split) |
| Stage 4b dead count | band vs R (71) | stable ~34–45 |
| **End-to-end pipeline** | **barcode concordance** | **0.9193** (bounded > 0.90) |

#### Known structural ceilings (not port errors)

The end-to-end gap is localised to Stage 3b's deep clustering and comes from
**Louvain implementation divergence**, not anything upstream:

- Feeding R's own SNN graph (built by Seurat 5.4's annoy backend) into igraph's
  `community_multilevel` still caps at ARI ~0.83–0.86 across every resolution
  and seed. igraph's Louvain differs from Seurat's C++ `RunModularityClustering`
  local-search tie-breaking at high resolution (84 tiny clusters targeting
  `min_size == 5`).
- `pct.1`/`pct.2` correlate at ~0.97/0.99 because the R reference regenerates
  the shallow clustering after the RNG is consumed, so the stored `rest` sets
  are not bit-reproducible.
- Stage-4b dead count lands in a stable ~34–45 band vs R's 71 due to `glmnet`'s
  `lambda.1se` path vs scikit-learn's ridge grid and `pROC` vs scikit-learn ROC
  semantics.

### Cross-dataset benchmarks

A reproducible, spawn-isolated benchmark harness (`benchmarks/`) evaluates
`validrops` against a Seurat-default QC baseline (`nFeature >= 200`,
`nCount >= 500`, `mito <= 20%`, exact-match cross-checked against Seurat 5.5.1)
across five public 10x datasets spanning three technologies (3' scRNA-seq
filtered and unfiltered, single-nucleus RNA-seq, and Visium v1 spatial) and two
species (human and mouse). Across those datasets, `validrops`' adaptive
mitochondrial cap spans **8.8%–28.1%** (stricter than 20% on human parotid and
mouse brain nuclei, more permissive on mouse olfactory bulb Visium), with
kept-set Jaccard indices between **0.50 and 0.89** and deterministic Stage-3
transfer on every dataset. See [benchmarks/README.md][benchmarks] for commands
and artifact schemas.

## Package layout (scverse conventions)

```
src/validrops/
  validrops()        end-to-end orchestrator (validrops/__init__.py -> _pipeline.py)
  pp/                preprocessing — filters and labels barcodes (rank_barcodes,
                     quality_filter, expression_filter, label_dead)
  tl/                tools — metrics and numerical primitives (quality_metrics,
                     expression_metrics, _stats/_uik/_segmented/_deviance/
                     _wilcox/_snn/_ridge/_annotation)
  pl/                plotting — the five QC diagnostic plots
  data/              annotation.parquet (6-species gene table, from valiDrops sysdata.rda)
```

All public functions in `pp` and `tl` (and `validrops()`) take an `AnnData` as
their first argument, modify it **in place**, and return `None`. Plotting
functions in `pl` return a `matplotlib.axes.Axes`.

## Development

Use `uv run` so commands execute inside the project virtual environment:

```bash
uv run pytest tests/ -v                                      # full suite
uv run pytest tests/ -v -m slow                              # slow tests only
uvx ruff check src/validrops/ tests/                         # lint
uvx ruff format --check src/validrops/ tests/                # format check
uv build && uvx twine check --strict dist/*                  # build & validate distributions
uvx hatch run docs:build                                     # build Sphinx docs (-W)
```

- `uv sync --group test --group dev` installs testing and packaging tools
  (`scanpy` lives in the `test` group, not in runtime dependencies). `uv add` /
  `uv remove` prunes non-default groups — re-sync with `--group test --group dev`
  after changing dependencies.
- `tests/data/pbmc4k/raw.h5` is gitignored (17 MB, 10x Chromium v2 / Cell Ranger
  2.1.0). Fetch it together with the other benchmark fixtures:

  ```bash
  python3 benchmarks/_fetch_fixtures.py --all
  ```

  Tests that require `pbmc4k/raw.h5` are skipped automatically when it is absent.
- R is used **only** to regenerate reference fixtures, never at runtime or test
  time:

  ```bash
  Rscript tests/R/extract_annotation.R   # sysdata.rda -> src/validrops/data/annotation.parquet
  Rscript tests/R/generate_reference.R   # tests/reference_outputs/*.csv
  ```

### R → Python porting reference

Key translation rules maintained across the codebase:

- `AnnData` is **cells × genes** (R's matrix is genes × cells — transpose all
  indexing).
- All R 1-based indexing → Python 0-based (audit every slice / `which()` call).
- R `var()` uses the `n - 1` denominator → use `ddof=1` with NumPy.
- R `dgCMatrix` is CSC → be explicit with `scipy.sparse` formats.
- R recycles shorter vectors → verify NumPy broadcasting explicitly.
- Random seeds differ between R and Python → validate statistical equivalence,
  not bit-for-bit identity.
- Accumulate every count summation in float64
  (`X.sum(axis=..., dtype=np.float64)`) — `read_10x_h5` returns float32 and
  bare sums drift ~1e-7 against R's doubles.

All R algorithms are ported in-repo; nothing delegates to `scanpy`:

| R | Python |
|---|---|
| `segmented` | `tl/_segmented.py` (Muggeo damped-step + line-search) |
| `mixtools::normalmixEM` | `sklearn.mixture.GaussianMixture` (`init_params="random"`) |
| `inflection` | `tl/_uik.py` (unit-invariant knee) |
| `robustbase::Sn` | `tl/_stats.py` |
| `scry` (deviance HVGs) | `tl/_deviance.py` |
| `irlba` | `scipy.sparse.linalg.svds` |
| Seurat SNN + Louvain | `tl/_snn.py` (exact kNN + igraph `community_multilevel`) |
| `presto::wilcoxauc` | `tl/_wilcox.py` (vectorised implementation) |
| `glmnet` (binomial `lambda.1se`) | L2 `LogisticRegression` path + manual 1se rule in `tl/_ridge.py` |
| `pROC::coords(roc, "best")` | `tl/_ridge.py::roc_best_threshold` |
| `BiocParallel` | `joblib.Parallel` |
| `Matrix` | `scipy.sparse` |
| `DropletUtils` I/O | `scanpy.read_10x_mtx` / `scanpy.read_10x_h5` |

#### R quirks preserved verbatim (do not "fix")

1. `expression_filter.R:77` — `-log10(0) = Inf`, so clusters with `min_fdr == 0`
   survive any finite significance bar; NumPy's divide warning is silenced to
   match R.
2. `expression_metrics.R:172` — `1:min(n_de, top_n)` collapses to the single
   most significant gene when `n_de == 0` (R's `1:0` is `c(1, 0)`).
3. `label_dead.R:163-179` — Stage 4 scales **per cell** where Stage 3 scales per
   gene; both genuinely differ and both are reproduced. The `var.feats`
   computed at `R:166-167` is unused; SVD runs on all non-zero genes.
4. `label_dead.R:225-236, 276-277` — the initial score/QC weight vector is dead
   code; only the per-replicate weights that reach the model are computed.

Key constants are transcribed from the R source into `src/validrops/_constants.py`
— do not change them without a matching R change.

## Release notes

See the [changelog][].

## Contact and contributing

For questions and help requests, reach out on the [scverse discourse][].
If you found a bug or have a feature request, please open an issue on the
[issue tracker][].

Contributions are welcome — please read [Contributing][] and the
[Code of Conduct][] before opening a pull request.

## Citation

If you use `validrops-py` in your work, please cite the original `valiDrops`
paper:

> Kavaliauskaite, G. & Madsen, J. G. S. (2023). Automatic quality control of
> single-cell and single-nucleus RNA-seq using valiDrops. *NAR Genomics and
> Bioinformatics*, 5(4), lqad101. https://doi.org/10.1093/nargab/lqad101

Software citation metadata for this Python port is maintained in
[CITATION.cff][citation].

[uv]: https://github.com/astral-sh/uv
[scverse discourse]: https://discourse.scverse.org/
[issue tracker]: https://github.com/tuhulab/validrops-py/issues
[tests]: https://github.com/tuhulab/validrops-py/actions/workflows/test.yaml
[documentation]: https://validrops-py.readthedocs.io
[tutorial]: https://validrops-py.readthedocs.io/en/latest/notebooks/tutorial.html
[api]: https://validrops-py.readthedocs.io/en/latest/api.html
[changelog]: https://validrops-py.readthedocs.io/en/latest/changelog.html
[benchmarks]: https://github.com/tuhulab/validrops-py/blob/main/benchmarks/README.md
[contributing]: https://github.com/tuhulab/validrops-py/blob/main/docs/contributing.md
[code of conduct]: https://github.com/tuhulab/validrops-py/blob/main/CODE_OF_CONDUCT.md
[citation]: https://github.com/tuhulab/validrops-py/blob/main/CITATION.cff
[license]: https://github.com/tuhulab/validrops-py/blob/main/LICENSE
[pypi]: https://pypi.org/project/validrops-py
