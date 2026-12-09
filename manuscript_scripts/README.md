# Manuscript Scripts

This directory contains the scripts used to assemble derived manuscript tables, render vector figures, and package supplementary files for *Peer-cohort dependence, reference transportability, and multiregional context in single-patient deployment of colorectal cancer transcriptomic classifiers*.

> **Scope note**: Upstream download of the public cohorts (U-CAN, TCGA-COAD/READ, GSE241101) and execution of third-party classifiers require obtaining the external datasets and pinned classifier releases listed in [../docs/DATA_AND_CLASSIFIER_SOURCES.md](../docs/DATA_AND_CLASSIFIER_SOURCES.md). The scripts here operate on those locally derived intermediate tables and summary outputs.

## Subdirectories

| Directory | Role | Configurable Environment Variables |
|---|---|---|
| `01_data_freeze_bundle/` | Bundles and cross-checks derived evidence tables (`assemble_frozen_bundle.py`, `bundle_plan.py`, `frozen_sources.py`, `verify_frozen_bundle.py`). | `CRC_AUDIT_STAGE1_DIR`, `CRC_AUDIT_PATCH_DIR`, `CRC_AUDIT_PREP_DIR`, `CRC_AUDIT_QC_DIR` |
| `02_figures_v5/` | Renders vector main figures (`Fig. 1`–`Fig. 5`), supplementary figures (`Fig. S1`–`Fig. S4`), and figure typography/overlap checks (`plot_fig1_v5.py`–`plot_fig5_v5.py`, `plot_supp_figs_v5.py`, `qa_figures_v5.py`). | `CRC_AUDIT_DATA_DIR`, `CRC_AUDIT_REF_TCGA`, `CRC_AUDIT_REF_CV` |
| `03_tables_and_supp/` | Builds pure-vector `Additional_file_1.pdf` (Figs. S1–S4), `Additional_file_3.pdf` (Supplementary Notes 1–2), and wide-table `Additional_file_2.xlsx` (Tables S1–S6). | `CRC_AUDIT_ROOT`, `CRC_AUDIT_SUPP_FIGS_DIR`, `CRC_AUDIT_SOURCE_XLSX`, `CRC_AUDIT_OUT_DIR`, `ARIAL_FONT_DIR` |

## Example Usage

```bash
export CRC_AUDIT_ROOT=/path/to/local/workspace
export CRC_AUDIT_DATA_DIR=$CRC_AUDIT_ROOT/data/derived_tables

python manuscript_scripts/03_tables_and_supp/build_additional_files_1_and_3.py
python manuscript_scripts/03_tables_and_supp/build_additional_file_2.py
```
