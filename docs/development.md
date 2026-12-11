# Development and validation

This page collects project-specific development commands and implementation
notes. General contribution guidance is in the
[contributing guide](contributing).

## Development setup and checks

Use `uv` to install the test and development groups:

```bash
uv sync --group test --group dev
```

Run commands in the project environment with `uv run`:

```bash
uv run pytest tests/ -v
uv run pytest tests/ -v -m slow
uvx ruff check src/validrops/ tests/
uvx ruff format --check src/validrops/ tests/
uv build && uvx twine check --strict dist/*
uvx hatch run docs:build
```

`scanpy` is in the test group, not the runtime dependencies. The optional
`tests/data/pbmc4k/raw.h5` fixture is gitignored; fetch it with the other
benchmark fixtures using:

```bash
python3 benchmarks/_fetch_fixtures.py --all
```

Tests that need this file are skipped when it is absent.

R is used only to regenerate reference fixtures, not at runtime or test time:

```bash
Rscript tests/R/extract_annotation.R
Rscript tests/R/generate_reference.R
```

## Validation against R `valiDrops`

Results below compare the Python port with R-generated reference fixtures on
10x PBMC 4K (`tests/reference_outputs/`).

| Stage | Metric | Result |
|---|---|---|
| Stage 1 `rank_barcodes` | Barcode concordance | 1.0000 |
| Stage 2a `quality_metrics` | Pearson *r* | > 0.99 |
| Stage 2b `quality_filter` | Barcode concordance | 1.0000 |
| Stage 3a embedding | Per-PC \|*r*\| vs `irlba` | ~1.0 |
| Stage 3a variable features | Set overlap vs R | 100% |
| Stage 3a deep clustering | ARI vs Seurat | ~0.74–0.86 |
| Stage 3b `expression_filter` | Barcode concordance | Exact with R inputs; 0.9261 end-to-end |
| Stage 4a dead score | `rtol` | 1e-10 |
| Stage 4a soft labels | Exact match | Yes (107-dead split) |
| Stage 4b dead count | Compared with R's 71 | Stable at ~34–45 |
| **End-to-end pipeline** | **Barcode concordance** | **0.9193** |

The end-to-end difference is concentrated in Stage 3b and reflects
implementation differences rather than upstream porting errors. igraph's
Louvain clustering differs from Seurat's C++ implementation at high
resolution; Stage 4b also differs due to `glmnet` versus scikit-learn model
selection and `pROC` versus scikit-learn ROC semantics. The benchmark results
and methodology are documented in the
[benchmark guide](https://github.com/tuhulab/validrops-py/blob/main/benchmarks/README.md).

## Package structure

```text
src/validrops/
  _pipeline.py   end-to-end orchestrator
  pp/            filters and barcode labels
  tl/            metrics and numerical methods
  pl/            diagnostic plots
  data/          six-species gene annotation table
```

Public functions in `pp` and `tl`, as well as `validrops()`, take an `AnnData`
object first, modify it in place, and return `None`. Plotting functions return
a `matplotlib.axes.Axes`.

## R-to-Python porting notes

- `AnnData` is cells × genes; transpose R's genes × cells matrix indexing.
- Convert R's 1-based indices to Python's 0-based indices.
- R `var()` uses an `n - 1` denominator; use `ddof=1` with NumPy.
- R `dgCMatrix` is CSC; choose SciPy sparse formats explicitly.
- Verify NumPy broadcasting rather than assuming R's vector recycling.
- Random seeds differ across R and Python; validate statistical equivalence,
  not bit-for-bit identity.
- Accumulate count sums in float64 (`X.sum(axis=..., dtype=np.float64)`) to
  avoid float32 drift relative to R doubles.

Ported algorithms are implemented in-repo rather than delegated to Scanpy:

| R implementation | Python implementation |
|---|---|
| `segmented` | `tl/_segmented.py` (Muggeo damped-step and line-search) |
| `mixtools::normalmixEM` | `sklearn.mixture.GaussianMixture` |
| `inflection` | `tl/_uik.py` |
| `robustbase::Sn` | `tl/_stats.py` |
| `scry` deviance HVGs | `tl/_deviance.py` |
| `irlba` | `scipy.sparse.linalg.svds` |
| Seurat SNN + Louvain | `tl/_snn.py` |
| `presto::wilcoxauc` | `tl/_wilcox.py` |
| `glmnet` binomial model | `tl/_ridge.py` |
| `pROC::coords` | `tl/_ridge.py::roc_best_threshold` |
| `BiocParallel` | `joblib.Parallel` |
| `Matrix` | `scipy.sparse` |
| `DropletUtils` I/O | Scanpy's 10x readers (optional, outside runtime) |

### R behavior preserved intentionally

1. `expression_filter.R:77`: `-log10(0) = Inf`, so clusters with
   `min_fdr == 0` survive any finite significance bar.
2. `expression_metrics.R:172`: R's `1:0` yields `c(1, 0)`, so when `n_de == 0`
   the top-gene selection reduces to the single most significant gene.
3. `label_dead.R:163-179`: Stage 4 scales per cell (Stage 3 scales per gene);
   the difference is intentional. The SVD uses all non-zero genes.
4. `label_dead.R:225-236, 276-277`: the initial score/QC weight vector is
   unused; only per-replicate weights reach the model.

Key constants are transcribed from the R source into
`src/validrops/_constants.py`; do not change them without a matching R change.
