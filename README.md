# validrops-py

[![PyPI](https://img.shields.io/pypi/v/validrops-py)](https://pypi.org/project/validrops-py)
[![Tests](https://img.shields.io/github/actions/workflow/status/tuhulab/validrops-py/test.yaml?branch=main)](https://github.com/tuhulab/validrops-py/actions/workflows/test.yaml)
[![Documentation](https://img.shields.io/readthedocs/validrops-py)](https://validrops-py.readthedocs.io)
[![License](https://img.shields.io/github/license/tuhulab/validrops-py)](https://github.com/tuhulab/validrops-py/blob/main/LICENSE)

Adaptive quality control for droplet-based single-cell and single-nucleus
RNA-seq data. `validrops-py` is a Python port of
[valiDrops](https://doi.org/10.1093/nargab/lqad101) that analyzes an
[`AnnData`](https://anndata.readthedocs.io/) object and records QC results in
it **in place**. It does not remove barcodes; use the `qc_pass` result to
select the barcodes you want to keep.

## Install

Python 3.11 or newer:

```bash
pip install validrops-py
```

## Quick start

```python
import scanpy as sc
import validrops

# Load raw counts (cells × genes); Scanpy is only needed here for 10x I/O.
adata = sc.read_10x_h5("raw_feature_bc_matrix.h5")
adata.var_names_make_unique()

# Run QC, then select passing barcodes if desired.
validrops.validrops(adata)
clean = adata[adata.obs["qc_pass"]].copy()
```

Scanpy is optional and is not a runtime dependency of `validrops-py`; install
it separately if you want to use its 10x readers. For pipeline stages,
parameters, plots, and the results stored in `AnnData`, see the
[usage guide](https://validrops-py.readthedocs.io/en/latest/usage.html).

## Documentation

- [Tutorial](https://validrops-py.readthedocs.io/en/latest/notebooks/tutorial.html) — a walkthrough with real 10x data
- [Usage guide](https://validrops-py.readthedocs.io/en/latest/usage.html) — pipeline stages, options, plots, and output fields
- [API reference](https://validrops-py.readthedocs.io/en/latest/api.html) — function parameters and details
- [Release notes](https://validrops-py.readthedocs.io/en/latest/changelog.html)
- [Contributing](https://validrops-py.readthedocs.io/en/latest/contributing.html)

For questions or feature requests, use the [issue tracker](https://github.com/tuhulab/validrops-py/issues).
If you use the package in your work, cite the original
[valiDrops paper](https://doi.org/10.1093/nargab/lqad101); software citation
metadata is in [CITATION.cff](https://github.com/tuhulab/validrops-py/blob/main/CITATION.cff).
