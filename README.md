# Single-Patient Deployment Audit of Colorectal Cancer Transcriptomic Classifiers (`n1_audit`)

[![License: MIT](https://img.shields.io/badge/License-MIT-1B365D.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-24568A.svg)](environment/requirements.txt)
[![R 4.4.2](https://img.shields.io/badge/R-4.4.2-24568A.svg)](environment/r_session_versions.txt)

Code repository accompanying the manuscript:

> **Peer-cohort dependence, reference transportability, and multiregional context in single-patient deployment of colorectal cancer transcriptomic classifiers**
>
> Bo Chen, Chuanyong Zhou, Jiangbo Chen, Xinyu Qi, Fei Tan, Zhendan Yao, Ming Cui, Maoxing Liu\*, and Xiangqian Su\*
> *Department of Gastrointestinal Surgery IV, Peking University Cancer Hospital & Institute, Beijing, China*

---

## Scope of This Repository

This repository provides two clearly separated components:

1. **`n1_audit/` (standalone reusable verification package)**: A lightweight, MIT-licensed Python package (with a language-agnostic CSV CLI bridge for R and Python predictors) that tests whether a frozen classifier changes its call for an unchanged patient when co-submitted peers change. It runs out of the box with only `numpy` and `pandas`, including a self-contained synthetic demonstration and automated unit test suite.
2. **`manuscript_scripts/` (manuscript bundling, plotting, and supplement scripts)**: Scripts for assembling derived summary tables, rendering publication vector figures (`Fig. 1`–`Fig. 5` and `Fig. S1`–`Fig. S4`), and building `Additional_file_1.pdf` (Figs. S1–S4), `Additional_file_2.xlsx` (Supplementary Tables S1–S6), and `Additional_file_3.pdf` (Supplementary Notes 1–2) from locally derived audit outputs.

**Compliance note**: No public patient expression matrices, clinical follow-up tables, or third-party classifier binaries/weights are redistributed here. Public cohort accessions and pinned commit hashes for all 12 classifier families (14 implementations; 10 executed) are documented in [docs/DATA_AND_CLASSIFIER_SOURCES.md](docs/DATA_AND_CLASSIFIER_SOURCES.md).

---

## Repository Structure

```text
.
├── LICENSE                             # MIT License (Copyright 2026 Bo Chen)
├── README.md                           # Overview, quickstart, and provenance summary
├── .gitignore                          # Excludes raw data, model binaries, and caches
├── environment/
│   ├── requirements.txt                # Core Python 3.11+ dependencies
│   └── r_session_versions.txt          # Locked R 4.4.2 core package versions
├── n1_audit/                           # Reusable N = 1 deployment verification package
│   ├── pyproject.toml
│   ├── README.md
│   ├── n1_audit/                       # Core audit engine, CSV bridge, and CLI
│   ├── tests/
│   │   └── test_n1_audit.py            # Automated unit test suite
│   └── examples/
│       ├── quickstart_demo.py          # Minimal API example
│       └── run_synthetic_demo.py       # Zero-dependency synthetic demo (< 1 s)
├── manuscript_scripts/
│   ├── README.md
│   ├── 01_data_freeze_bundle/          # Derived evidence bundling & consistency checks
│   ├── 02_figures_v5/                  # Vector figure rendering & layout QA
│   └── 03_tables_and_supp/             # Additional files 1–3 build scripts
└── docs/
    └── DATA_AND_CLASSIFIER_SOURCES.md  # Public cohorts & pinned 12-family / 14-implementation inventory
```

---

## Execution environments

The historical GPU audit used Python 3.11.18, PyTorch 2.10.0+cu126 and R 4.4.2. The standalone `n1_audit` package requires Python ≥3.11, numpy and pandas. It runs without PyTorch.

## Installation

```bash
git clone https://github.com/Fleetingwater/crc-n1-deployment-audit
cd crc-n1-deployment-audit

# Install core Python dependencies (Python >= 3.11 recommended)
python -m pip install -r environment/requirements.txt

# Install the reusable n1_audit package and CLI entry point
python -m pip install ./n1_audit
```

---

## Quick Verification (Zero External Data Required)

Run the self-contained synthetic benchmark directly from the repository root:

```bash
python n1_audit/examples/run_synthetic_demo.py
```

Using a deterministic 12-gene × 60-sample synthetic matrix spanning two simulated case-mix strata (with 12 balanced anchors), the script audits three toy classifiers side by side:

1. **True *N* = 1 fixed within-sample gene-pair classifier** → `PASS_TRUE_N1` (`0.0%` flips across all five tests);
2. **Batch-standardized (z-score) peer-dependent classifier** → `FAIL_BATCH_DEPENDENT` (reproducible hard flips under `singleton_vs_batch`, `peer_shift`, `peer_scale`, and `composition_drift`, while remaining invariant to `column_permutation`);
3. **Single-feature zero-variance fragile classifier** (`feature_probe="GENE_01"`) → `FAIL_SINGLE_FEATURE_FRAGILITY`.

Run the unit test suite:

```bash
python -m unittest discover -s n1_audit/tests -v
```

---

## Auditing External Python or R Classifiers with `n1_audit`

### Python API

```python
from n1_audit import audit

result = audit(
    expression_df,          # finite numeric gene-by-sample DataFrame
    predict_fn,             # returns pd.Series indexed by sample ID (pd.NA for no-call)
    peer_count=30,
    groups=case_mix_series, # optional two-level Series for composition-drift testing
    patients=patient_ids,   # optional sample-to-patient mapping for clustered bootstrap CIs
    feature_probe="NOXO1",  # optional single-feature constant-value probe
    seed=261204,
)
print(result.verdict)       # PASS_TRUE_N1 | FAIL_BATCH_DEPENDENT | FAIL_SINGLE_FEATURE_FRAGILITY
print(result.summary)
```

### CLI Bridge (Python or R Predictors)

```bash
n1-audit --expression expression.csv --out audit_py --peer-count 30 \
  --predictor python my_predictor.py "{input}" "{output}"

n1-audit --expression expression.csv --out audit_r --peer-count 30 \
  --predictor Rscript my_predictor.R "{input}" "{output}"
```

See [n1_audit/README.md](n1_audit/README.md) for CLI options, CSV format details, and verdict rules.

---

## Public Cohorts and Pinned Classifier Sources

- **U-CAN** (surgical stage II/III bulk RNA-seq, *n* = 639): ArrayExpress [`E-MTAB-12862`](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12862)
- **TCGA-COAD / TCGA-READ** (primary stage II/III STAR RNA-seq, *n* = 406 PFI-evaluable): [NCI GDC](https://portal.gdc.cancer.gov/) + TCGA-CDR clinical resource
- **GSE241101** (multiregional microarray, *n* = 96 patients, 98 primaries, 286 regions): NCBI GEO [`GSE241101`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241101)

Full cohort eligibility definitions and pinned commit SHAs for all 12 classifier families (14 implementations; 10 executed) are listed in [docs/DATA_AND_CLASSIFIER_SOURCES.md](docs/DATA_AND_CLASSIFIER_SOURCES.md).

---

## Citation

```bibtex
@article{Chen2026_CRC_N1_Audit,
  author  = {Chen, Bo and Zhou, Chuanyong and Chen, Jiangbo and Qi, Xinyu and Tan, Fei and Yao, Zhendan and Cui, Ming and Liu, Maoxing and Su, Xiangqian},
  title   = {Peer-cohort dependence, reference transportability, and multiregional context in single-patient deployment of colorectal cancer transcriptomic classifiers},
  journal = {Genome Medicine},
  year    = {2026},
  note    = {Submitted manuscript}
}
```

**Software citation**

Software release v1.0.0, doi:10.5281/zenodo.24991566. The all-versions concept DOI is 10.5281/zenodo.24991565. [Versioned archive](https://doi.org/10.5281/zenodo.24991566)

```bibtex
@software{crc_n1_deployment_audit_v1,
  title   = {CRC N=1 Deployment Audit},
  version = {v1.0.0},
  doi     = {10.5281/zenodo.24991566},
  url     = {https://github.com/Fleetingwater/crc-n1-deployment-audit}
}
```

## License

Released under the [MIT License](LICENSE). Third-party classifiers retain their original licenses.
