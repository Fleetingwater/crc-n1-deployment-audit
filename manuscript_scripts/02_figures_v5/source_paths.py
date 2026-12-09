"""Inventory frozen sources without printing patient identifiers."""
from pathlib import Path
import importlib.metadata as md
import os
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
P1 = Path(os.environ.get("CRC_AUDIT_STAGE1_DIR", PROJECT / "data/stage1_audit"))
WORK = P1 / "work"
PATCH = Path(os.environ.get("CRC_AUDIT_PATCH_DIR", PROJECT / "data/patch_audit"))
FINAL = Path(os.environ.get("CRC_AUDIT_QC_DIR", PROJECT / "data/qc_summary/results"))
FROZEN = Path(os.environ.get("CRC_AUDIT_DATA_DIR", PROJECT / "data/derived_tables"))
MODELS = ("PIANOS", "ColoGuideEx", "ColoGuidePro")
SCENARIOS = ("random", "purity_low", "purity_high", "msi_pure_mss", "msi_enriched_40")


def candidates():
    return {
        "1. Cohort flow": [PROJECT/"results/phase1a/ucan_eligibility_and_3yr_audit.csv",
                           FINAL/"FINAL_PATIENT_DENOMINATOR_AUDIT.tsv"],
        "2. Fixed anchors": [P1/"results/step1_invariance_case_details.csv",
                             *sorted((P1/"results").glob("step1*detail*verified.csv")),
                             P1/"scripts/step1_panel_and_invariance_unit_test.py"],
        "3. Patient perturbation": [P1/"results/step2_batch_flip_patient_detail.csv.gz",
            *(WORK/f"UCAN_{m}_patient.csv" for m in MODELS),
            *(PATCH/f"logs/task3_UCAN_B30_{s}_100.npz" for s in SCENARIOS),
            *(PATCH/f"logs/task4b_native_UCAN_{s}_200.npz" for s in SCENARIOS),
            WORK/"UCAN_CMScaller_native_baseline.csv", PATCH/"logs/task4b_cris_ucan_full_native.csv"],
        "4. Paired predictions": [FINAL/"FINAL_REFERENCE_PAIR_IDS.tsv", FINAL/"CMScaller_NATIVE_GATE_PATIENT_CALLS.tsv"],
        "5. Published follow-up and score": [WORK/"UCAN_design.csv", PROJECT/"data_manifest/raw/ucan_clinical_table_01.xlsx",
            *(WORK/f"UCAN_{m}_original_calls.csv" for m in MODELS), FINAL/"FINAL_INSTABILITY_CIF.tsv"],
        "6. Regional pairs": [P1/"results/step4_multiregion_patient_details.csv",
            WORK/"GSE241101_first_region_pairs.csv", WORK/"CRIS_author_GEO_full/GSE241101_prediction_result.xls",
            FINAL/"FINAL_MULTIREGION_AUDIT.tsv"],
        "7. Fixed-input seeds": [FINAL/"CMScaller_NATIVE_SEED_COMPARISON.tsv", FINAL/"CMScaller_SEED_PROBE_ANCHORS.tsv"],
        "Supplement": [PATCH/"results/task2_cologuidepro_reference_scope_sensitivity.csv"],
        "Frozen core tables": [*sorted((FROZEN/"main_tables").glob("*.tsv")),
            *sorted((FROZEN/"figure_data").glob("*.csv")), *sorted((FROZEN/"supp_figure_data").glob("*.csv"))],
    }


def inventory():
    lines = [sys.executable, sys.version, ", ".join(f"{p} {md.version(p)}" for p in ("matplotlib", "numpy", "pandas", "scipy"))]
    for section, paths in candidates().items():
        lines.append(f"\n[{section}]")
        for path in paths:
            rel = path.relative_to(PROJECT).as_posix()
            if not path.is_file():
                lines.append(f"MISSING {rel}")
                continue
            if path.suffix == ".py":
                info = ["read only to verify the frozen implementation's indexing or threshold definition"]
            elif path.suffix == ".npz":
                with np.load(path, allow_pickle=False) as archive:
                    info = []
                    for key in archive.files:
                        try:
                            arr = archive[key]
                            info.append(f"{key}{arr.shape}:{arr.dtype}")
                        except ValueError:
                            info.append(f"{key}:object metadata omitted")
            elif path.suffix == ".xlsx":
                info = list(pd.read_excel(path, header=2, nrows=0).columns)
            else:
                sep = "\t" if path.suffix in (".tsv", ".xls") else ","
                info = list(pd.read_csv(path, sep=sep, nrows=0, encoding="utf-8-sig").columns)
            lines.append(f"{rel} | {path.stat().st_size:,} bytes | {', '.join(info)}")
    lines.extend((
        "\n[Scope and field limits]",
        "Fig 1d: peer_n excludes the anchor. ColoGuideEx A09 has an archived no-call and missing score under the singleton condition.",
        "Fig 2c/d: scored patient summaries are tabular for Phase 1 models. Native CMS and CRIS sensitivity rates are tallied from archived calls in design order.",
        "Fig 4a: published records provide event status and elapsed RFS/OS days. They lack an independent last recurrence-assessment date.",
        "Fig 5a: native CRIS uses the archived 286 region predictions and the frozen within-primary patient/pair keys.",
        "Fig S3b: the comparison file contains seed-level counts. The anchor file contains 200 seed-by-anchor FDR values.",
        "Fig S4a: native-FDR frozen-reference HR was not estimated in the frozen clinical table.",
    ))
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    (ROOT/"logs/v2_data_availability.log").write_text(inventory(), encoding="utf-8")
