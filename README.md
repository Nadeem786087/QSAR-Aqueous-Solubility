# QSAR · aqueous solubility on Delaney ESOL

![Python](https://img.shields.io/badge/Python-3.12-176585) ![Framework](https://img.shields.io/badge/RDKit-2025.09.3-176585) ![License](https://img.shields.io/badge/license-unspecified-526575) [![Checks](https://github.com/Nadeem786087/QSAR-Aqueous-Solubility/actions/workflows/checks.yml/badge.svg)](https://github.com/Nadeem786087/QSAR-Aqueous-Solubility/actions/workflows/checks.yml) [![Explorer](https://img.shields.io/badge/Streamlit-live_demo-087A73)](https://qsar-solubility-nadeem.streamlit.app/)

**How well does a model transfer to unseen molecular scaffolds?** This benchmark computes descriptors directly from SMILES, holds out entire scaffold groups and compares fixed regression models. The explorer uses a transparent ridge refit so each displayed estimate can be decomposed into signed contributions.

```mermaid
flowchart TD
 A[Verified ESOL records] --> B[Canonical structures]
 B --> C[RDKit descriptors and Murcko groups]
 C --> D[Five scaffold folds]
 D --> E[Training-only selection and scaling]
 E --> F[Held-out error and permutation tests]
```

## Dataset and validation

[Delaney ESOL](https://doi.org/10.1021/ci034243x) via [DeepChem](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv). The [configuration](configs/run.json) pins the CSV SHA-256. The target is measured log₁₀ solubility in mol/L. Only SMILES are used to construct predictors. The CSV's existing ESOL predictions and precomputed descriptors are excluded.

Average repeated measurements within canonical isomeric SMILES. The 1,128 rows yield **1,117 structures in 269 groups**. Nonchiral Murcko scaffolds stay intact under GroupKFold. All 316 acyclic structures share one group. The five test sets contain 316, 253, 183, 183 and 182 structures. Scaffolds differ in size, so pooled metrics weight structures equally.

## Verified benchmark

| Model | RMSE | 95% interval | MAE | R² |
| --- | ---: | ---: | ---: | ---: |
| Training mean | 2.220 | 1.820–2.633 | 1.768 | −0.123 |
| Ridge · all 12 | 1.076 | 0.948–1.191 | 0.852 | 0.736 |
| Ridge · selected 8 | 1.029 | 0.940–1.165 | 0.794 | 0.759 |
| RBF SVR · selected 8 | 0.939 | 0.867–1.004 | 0.722 | 0.799 |
| Random forest · selected 8 | 0.880 | 0.814–1.004 | 0.670 | 0.823 |

The ridge comparison isolates feature selection. Univariate F tests select eight descriptors inside each training fold. Standardisation is fitted on that fold only. The seed is 42. RMSE intervals resample 269 scaffold groups with replacement 2,000 times, holding out-of-fold predictions fixed. Timing includes descriptor computation and evaluation, excluding the final interactive refit.

## Explainability

Permuting one descriptor at a time in held-out folds had the largest mean impact for calculated log P (RMSE increase 1.528). Importance averages five repeats per fold, then averages folds equally. Correlated descriptors can share importance. The interactive model uses all twelve descriptors and a full-data ridge refit saved in [ridge.json](ridge.json). Its contributions are standardised descriptor values multiplied by coefficients. The app can show training molecules, so example predictions are unsuitable for validation.
## Run locally

Use CPython 3.12 on Linux x86-64. Start in a new environment. The explorer reads committed artefacts and can run before the benchmark. Run the last two commands separately.

```bash
git clone https://github.com/Nadeem786087/QSAR-Aqueous-Solubility.git
cd QSAR-Aqueous-Solubility
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt pytest
python -m pytest tests -q
python run.py
python -m streamlit run app.py
```

On a minimal Linux host, install the graphics libraries listed in [packages.txt](packages.txt) for RDKit molecule rendering. Community Cloud reads this file during the build. The CLI downloads the checksum-pinned CSV. For offline use pass --csv followed by a local copy of delaney-processed.csv. The app runs offline using the committed full-data ridge parameters.

The recorded CPU run took 11.4 seconds on the development machine. Timing excludes environment setup and varies by host. [Machine-readable results](metrics.json) include unrounded metrics. The initial local suite passed 4 tests. The badge above tracks the independent GitHub workflow.

## Repository guide

| Path | Purpose |
| --- | --- |
| [configs](configs/) | Versioned inputs and integrity checks |
| [src/data.py](src/data.py) | Input validation and loading |
| [src/models.py](src/models.py) | Model definitions |
| [src/evaluation.py](src/evaluation.py) | Splits and uncertainty estimates |
| [src/explainability.py](src/explainability.py) | Attribution diagnostics |
| [tests](tests/) | Offline checks and Streamlit AppTest |
| [notebooks/inspect.ipynb](notebooks/inspect.ipynb) | Read-only benchmark walkthrough |
| [ui](ui/) · [app.py](app.py) | Explorer components and entry point |

## Limits and next checks

Grouping all acyclic compounds together creates a large distribution shift. Scaffold grouping does not ensure dissimilar chemistry. The model does not control temperature, pH, polymorphism or salts. Separate evaluation on an independent measurement series is needed. No software licence has been granted for this new repository.

## Credit and citation

This is a software project. Cite the original data source separately. The refactor and reruns used AI assistance. Third-party datasets and pretrained weights retain their own terms.

```bibtex
@misc{nadeem2026s,
  author = {Nadeem, Muhammad},
  title = {QSAR · aqueous solubility on Delaney ESOL},
  year = {2026},
  howpublished = {GitHub software repository},
  url = {https://github.com/Nadeem786087/QSAR-Aqueous-Solubility}
}
```
