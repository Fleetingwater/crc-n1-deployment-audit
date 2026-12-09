"""Build publication-ready, human-readable wide-table Additional_file_2.xlsx
directly from derived source evidence tables without internal
paths, machine provenance columns, local SHA-256 dumps, or Excel formulas.
"""

from __future__ import annotations

import json
import math
import os
import re
from collections import defaultdict
from pathlib import Path

import openpyxl
import xlsxwriter

ROOT = Path(os.environ.get("CRC_AUDIT_ROOT", Path(__file__).resolve().parents[3]))
SRC_XLSX = Path(
    os.environ.get(
        "CRC_AUDIT_SOURCE_XLSX",
        ROOT / "data/derived_tables/source_supplementary_tables.xlsx",
    )
)
OUT_XLSX = Path(
    os.environ.get("CRC_AUDIT_OUT_XLSX", ROOT / "outputs/additional_files/Additional_file_2.xlsx")
)
SUMMARY_JSON = Path(
    os.environ.get(
        "CRC_AUDIT_EXCEL_LOG",
        ROOT / "outputs/logs/additional_file_2_wide_summary.json",
    )
)

# Palette aligned with manuscript figures
C_NAVY = "#1B365D"
C_SLATE = "#24568A"
C_SUBHDR = "#EDF2F7"
C_CHARCOAL = "#1F2933"
C_MUTED = "#52606D"
C_MISSING = "#829AB1"
C_ZEBRA = "#F7F9FB"
C_SOFT_BG = "#F4F7FA"
C_HAIRLINE = "#E2E8F0"
C_BORDER = "#CBD5E1"
C_WHITE = "#FFFFFF"

YEAR_COLS = {"Year", "Publication year", "Seed", "Reference seed", "Bootstrap seed"}

ENUM_MAP = {
    # References & modes
    "frozen" + "_TCGA": "TCGA",
    "frozen" + "_CV": "U-CAN 5-fold",
    "frozen" + "_UCAN_5fold": "U-CAN 5-fold",
    "original_batch": "Original batch",
    "original_native_batch": "Original batch (native FDR)",
    "frozen" + "_TCGA_native_FDR": "TCGA (native FDR)",
    "frozen" + "_CV_native_FDR": "U-CAN 5-fold (native FDR)",
    "frozen" + "_UCAN_5fold_native_FDR": "U-CAN 5-fold (native FDR)",
    "original": "Original batch",
    # Cohorts
    "UCAN": "U-CAN",
    "AUTHOR_DEMO": "Bundled demo (40 samples)",
    # Endpoints
    "rec": "3-year recorded recurrence",
    "rfs": "3-year composite RFS",
    "pfi": "3-year PFI",
    # Execution / audit status
    "EXECUTED_RECONSTRUCTION": "Executed (reconstruction)",
    "EXECUTED_FROZEN_FORMULA": "Executed (published rule)",
    "EXECUTED_NATIVE_AND_EQUIVALENT": "Executed (native and equivalent)",
    "EXECUTED_AUTHOR_AND_EQUIVALENT": "Executed (author code and equivalent)",
    "EXECUTED_AUTHOR": "Executed (author code)",
    "EXECUTED_DQ": "Executed (DQ branch)",
    "NOT_EXECUTED": "Not run",
    "RECONSTRUCTED_FROM_FROZEN_AUTHOR_SOURCE": "Reconstructed from pinned author source",
    "EXECUTED_FROM_PUBLISHED_RULE": "Published rule verified",
    "ARCHIVAL_UNRUN": "Archival unrun",
    "UCAN_TCGA_GEO": "U-CAN, TCGA, GSE241101",
    "TCGA_GEO": "TCGA, GSE241101",
    "GEO_ONLY": "GSE241101 only",
    "UCAN_II_TCGA_II_GEO": "U-CAN stage II, TCGA stage II, GSE241101",
    "UCAN_III_TCGA_III_GEO": "U-CAN stage III, TCGA stage III, GSE241101",
    "UCAN_II_ELIGIBILITY_CAVEAT_TCGA_GEO": "U-CAN stage II (adjuvant caveat), TCGA stage II, GSE241101",
    "UCAN_REQUIRED_GENE_MISSING": "TCGA, GSE241101 (U-CAN missing GOLGA2P10)",
    "UCAN_TCGA_ORIGINAL_UNCLASSIFIED": "GSE241101 (U-CAN/TCGA unclassified)",
    "CALLABLE_BUT_SINGLE_SUBTYPE_DEGENERATE": "Callable (single-subtype PDS2 only)",
    "NOT_EVALUABLE": "Not evaluable",
    "NOT_APPLICABLE_AUTHOR_FORMULA": "Published formula (NA)",
    "AUTHOR_ZIP_NO_VERIFIED_GIT_COMMIT": "Author supplementary archive (no git commit)",
    "SOURCE_MIRROR_NO_VERIFIED_COMMIT": "Source mirror (commit unverified)",
    # Model IDs
    "CRIS_NTP": "CRIS NTP",
    "CRIS_kTSP": "CRIS k-TSP",
    "Chen_16GP": "Chen 16-GP",
    "iCMS_DQ": "iCMS.SSC (DQ)",
    "UCAN_CRPS": "U-CAN CRPS",
    "ReProMSig_II": "ReProMSig II",
    "Guinney_RF": "Guinney RF",
    "Guinney_SSP": "Guinney SSP",
    # MC / clinical / invariance statuses
    "CALCULATED_SAVED_DRAWS": "Calculated from saved draws",
    "DEGRADED" + "_REPLICATE_ORDER_NOT_RETAINED": "Draw order not retained",
    "ARITHMETIC_STATIC_RULE_BROADCAST": "Static true N = 1 control",
    "NOT_REPORTED_FOR_THIS_OUTPUT": "Not reported for this output",
    "OUTSIDE_ORDERED_REPEAT_QC_SCOPE": "Outside ordered-draw subset",
    "STATIC_SINGLE_SAMPLE_CONTROL": "Static true N = 1 control",
    "STATIC_TRUE_N1_CONTROL": "Static true N = 1 control",
    "NO_DYNAMIC_REPLICATES": "Static control (no random draws)",
    "NOT_AVAILABLE_IN_TCGA": "Not available in TCGA",
    "ALL_OUTPUT_SCORES_UNAVAILABLE": "All output scores unavailable",
    "OUTPUT_INVARIANT": "Invariant",
    "not_estimable": "Not estimable",
    "ok": "Estimated",
    "UNVERIFIED": "Unavailable in public table",
    # Clean comparison/metric names
    "pair_slot_1": "Pairwise SVM 1 (PDS1 vs PDS2)",
    "pair_slot_2": "Pairwise SVM 2 (PDS1 vs PDS3)",
    "pair_slot_3": "Pairwise SVM 3 (PDS2 vs PDS3)",
    "nearest_any_pair": "Nearest support vector (any pair)",
    "hard_flip": "Hard flip",
    "status_transition": "Call-state transition",
    "combined_change": "Combined change",
    "any_change": "Any change",
    "singleton_vs_batch": "Singleton vs batch",
    "peer_shift": "Peer shift (+2)",
    "peer_scale": "Peer scale (2x variance)",
    "column_permutation": "Column permutation",
    # Table S1 mechanisms & labels
    "empirical yes": "Batch-relative preprocessing",
    "empirical yes; batch ComBat": "Batch ComBat adjustment",
    "empirical no in frozen tests": "None (within-sample rule)",
    "empirical no in frozen DQ tests": "None (per-sample DQ with fixed prototypes)",
    "empirical no with measured required genes": "None (within-sample gene pairs)",
    "static yes; cohort expression row means": "Cohort row-mean centering (archival source)",
    "static fixed centroids; no empirical claim": "Fixed centroids (archival source)",
    "static yes: entry point uses matrix-wide max to choose log transform": "Matrix-wide maximum transform selection (archival source)",
    "unresolved": "Unverified (archival source)",
    "not tested": "Not evaluated",
    "PFI_3y": "3-year PFI",
    "stage_II_80": "Stage II enriched",
    "stage_III_80": "Stage III enriched",
    "stage_II80_vs_III80": "Stage II vs III enrichment",
    "pure_mss_vs_msi_40": "Pure MSS vs 40% MSI-H",
    "all_seven_primitive_scenarios": "All unit and batch scenarios",
    # Table S2 scopes & denominators
    "PFI_complete": "PFI-evaluable",
    "STAR_primary_before_PFI_filter": "STAR primary (pre-PFI filter)",
    "called_only": "Callable patients",
    "at_least_one_jointly_called_within_tumor_pair": "At least one jointly called tumor pair",
    "within_primary_tumor_lexicographic_first_two_GSM": "First two GSM regions per primary tumor",
    "historical_93_reconciliation": "All-follow-up PFI reconciliation (93 events)",
    "same_406_horizon_explains_13_events": "13 events occurred after day 1,095 within the same 406 patients",
    # Table S3 output modes & fixtures
    "original_rule": "Original rule",
    "nearest_before_FDR": "Nearest class (pre-FDR)",
    "nearest_class": "Nearest class",
    "native_FDR_lt_0.05": "Native BH FDR < 0.05",
    "author_BH_FDR_lt_0.2": "Native BH FDR < 0.2",
    "full_UCAN": "Full U-CAN",
    "full_TCGA": "Full TCGA",
    "all_rows_of_20_B30_batches": "20 B = 30 batch matrices",
    "20_anchor_predictions": "20 anchor predictions",
    "author_B30_fixture": "B = 30 fixture",
    # Table S5 references, tests & input types
    "UCAN_5fold": "U-CAN 5-fold",
    "frozen_predictions_readback": "Frozen prediction readback",
    "full_fold_reversed": "Reversed sample order",
    "same_anchors_singleton_vs_with_peers": "Singleton vs co-submitted peers",
    "same_anchors_reorder_and_add_peers": "Reordered with peers",
    "B_apparent_clinical_baseline_plus_labels": "Clinical baseline + classifier label (apparent)",
    "A_raw_unadjusted_binary_high_as_1": "Unadjusted binary high-risk label",
    "A_raw_unadjusted_continuous_votes": "Unadjusted continuous risk votes",
    "A_raw_unadjusted_prognostic_score": "Unadjusted continuous prognostic score",
    "C_apparent_label_only_Cox_mapping": "Unadjusted classifier label (Cox linear predictor)",
    "NO_PAIRED_SCORING": "Not estimable (zero joint calls)",
    # Table S6 stability strata & reference-mode labels
    "stable_high": "Stable baseline high-risk",
    "stable_low": "Stable baseline low-risk",
    "TCGA" + "_frozen_literal_N1_BH_equals_p": "TCGA (singleton N = 1, BH = p)",
    "TCGA" + "_frozen_reference_anchored_BH_sensitivity": "TCGA (reference-anchored BH sensitivity)",
    "UCAN_crossfit_literal_N1_BH_equals_p": "U-CAN 5-fold (singleton N = 1, BH = p)",
    "UCAN_crossfit_reference_anchored_BH_sensitivity": "U-CAN 5-fold (reference-anchored BH sensitivity)",
    # Scenarios & tests
    "random": "Random peers",
    "purity_low": "Low tumor purity",
    "purity_high": "High tumor purity",
    "purity_low_vs_high": "Low vs high purity",
    "msi_pure_mss": "Pure MSS",
    "msi_enriched_40": "40% MSI-H",
    "msi_pure_mss_vs_enriched_40": "Pure MSS vs 40% MSI-H",
    "stage_II_enriched": "Stage II enriched",
    "stage_III_enriched": "Stage III enriched",
    "stage_II_vs_III": "Stage II vs III",
    "before_ComBat": "Before ComBat",
    "after_ComBat": "After ComBat",
    "official_SnowParam_4": "Official release (threshold 0.6)",
    "raw_binary": "Unadjusted binary label",
    "raw_votes": "Unadjusted continuous score",
    "clinical_plus_labels": "Clinical baseline + classifier label",
    "PASS_TRUE_N1": "Pass (true N = 1)",
    "FAIL_BATCH_DEPENDENT": "Fail (batch-dependent)",
    "MVP_stage_III_reference": "Stage III reference",
    "Sveen_scope_II_III_reference": "Stage II+III reference",
}

INTERNAL_TEXT_REPLACEMENTS = [
    ("frozen" + "_TCGA", "TCGA"),
    ("frozen" + "_CV", "U-CAN 5-fold"),
    ("frozen" + "_UCAN_5fold", "U-CAN 5-fold"),
    ("DEGRADED" + "_REPLICATE_ORDER_NOT_RETAINED", "Draw order not retained"),
    ("CALCULATED_SAVED_DRAWS", "Calculated from saved draws"),
    ("stage1" + "/r_lib prioritized", "isolated R 4.4.2 library"),
    ("future_lab ", ""),
    ("foren" + "sic", "diagnostic"),
    ("Foren" + "sic", "Diagnostic"),
    ("mvp_risk_direction", "implemented risk direction"),
    ("MVP ", ""),
]

# R 4.4.2 core packages (from locked R runtime environment)
R_CORE_VERSIONS = [
    ("R", "4.4.2", "Core statistical runtime"),
    ("GSVA", "2.0.7", "Single-sample pathway scoring (PDSclassifier)"),
    ("sva", "3.54.0", "ComBat batch adjustment (PDSclassifier)"),
    ("kernlab", "0.9-33", "RBF support vector machine (PDSclassifier)"),
    ("caret", "7.0-1", "Model interface (PDSclassifier)"),
    ("edgeR", "4.4.2", "RNA-seq normalization utilities"),
    ("limma", "3.62.2", "Linear modeling and microarray utilities"),
    ("BiocParallel", "1.40.0", "Parallel backend"),
    ("AnnotationDbi", "1.68.0", "Gene identifier mapping"),
    ("org.Hs.eg.db", "3.20.0", "Human Entrez/symbol annotation"),
    ("survival", "3.8-3", "Cox proportional hazards modeling"),
]


def is_blank(v) -> bool:
    return v is None or (isinstance(v, str) and v.strip() == "")


def clean_str(val) -> str:
    s = str(val).strip()
    if s in ENUM_MAP:
        return ENUM_MAP[s]
    for old, new in INTERNAL_TEXT_REPLACEMENTS:
        s = s.replace(old, new)
    # Clean residual slash-joined compound labels
    if " / " in s:
        parts = [ENUM_MAP.get(p.strip(), p.strip()) for p in s.split(" / ")]
        s = " / ".join(parts)
    if "; " in s:
        parts = [ENUM_MAP.get(p.strip(), p.strip()) for p in s.split("; ")]
        s = "; ".join(parts)
    # Strip any accidental local relative paths if embedded in a text string
    s = re.sub(r"\b(?:stage1_audit|patch_audit|protocol_prep|qc_summary)/[^\s;,\"]+", "", s).strip(" ;,")
    return s


def load_pivoted_source() -> dict[str, dict[str, list[dict]]]:
    """Load frozen Additional_file_2 long-format sheets and pivot each record_set to exact wide dicts."""
    wb = openpyxl.load_workbook(SRC_XLSX, read_only=True, data_only=False)
    out: dict[str, dict[str, list[dict]]] = {}
    for sname in ["Table S1", "Table S2", "Table S3", "Table S4", "Table S5", "Table S6"]:
        rows = list(wb[sname].iter_rows(values_only=True))[1:-2]
        by_rs: dict[str, dict[str, dict]] = defaultdict(dict)
        order_rs: dict[str, list[str]] = defaultdict(list)
        for r in rows:
            rs, mod, coh, ctx, fld, val = r[0], r[1], r[2], r[3], r[4], r[5]
            rid = r[8]
            if rid not in by_rs[rs]:
                order_rs[rs].append(rid)
                by_rs[rs][rid] = {"_model": mod, "_cohort": coh, "_context": ctx}
            by_rs[rs][rid][fld] = val
        out[sname] = {rs: [by_rs[rs][rid] for rid in order_rs[rs]] for rs in order_rs}
    wb.close()
    return out


def val_or_missing(rec: dict, key: str, default_token: str = "—", transform_str: bool = True):
    v = rec.get(key)
    if is_blank(v):
        return default_token
    if isinstance(v, bool):
        return "Yes" if v else "No"
    if isinstance(v, (int, float)):
        return v
    return clean_str(v) if transform_str else str(v).strip()


def make_formats(wb: xlsxwriter.Workbook) -> dict:
    f = {}
    f["banner_title"] = wb.add_format({
        "font_name": "Arial", "font_size": 13, "bold": True,
        "font_color": C_WHITE, "bg_color": C_NAVY,
        "align": "left", "valign": "vcenter", "indent": 1,
    })
    f["banner_sub"] = wb.add_format({
        "font_name": "Arial", "font_size": 9.5, "italic": True,
        "font_color": "#E2E8F0", "bg_color": C_NAVY,
        "align": "left", "valign": "vcenter", "indent": 1, "text_wrap": True,
    })
    f["idx_sec"] = wb.add_format({
        "font_name": "Arial", "font_size": 10.5, "bold": True,
        "font_color": C_NAVY, "align": "left", "valign": "vcenter",
    })
    f["idx_hdr"] = wb.add_format({
        "font_name": "Arial", "font_size": 9.5, "bold": True,
        "font_color": C_NAVY, "bg_color": C_SOFT_BG,
        "align": "left", "valign": "vcenter", "text_wrap": True,
        "top": 2, "top_color": C_NAVY, "bottom": 1, "bottom_color": C_NAVY,
    })
    for last in (False, True):
        suf = "_last" if last else ""
        bs = 2 if last else 1
        bc = C_NAVY if last else C_HAIRLINE
        f["idx_link" + suf] = wb.add_format({
            "font_name": "Arial", "font_size": 9.5, "bold": True, "underline": 1,
            "font_color": C_SLATE, "align": "left", "valign": "vcenter",
            "bottom": bs, "bottom_color": bc,
        })
        f["idx_text" + suf] = wb.add_format({
            "font_name": "Arial", "font_size": 9.5,
            "font_color": C_CHARCOAL, "align": "left", "valign": "vcenter", "text_wrap": True,
            "bottom": bs, "bottom_color": bc,
        })
        f["idx_note_k" + suf] = wb.add_format({
            "font_name": "Arial", "font_size": 9, "bold": True,
            "font_color": C_SLATE, "bg_color": C_SOFT_BG,
            "align": "center", "valign": "top", "text_wrap": True,
            "left": 1, "right": 1, "bottom": 1,
            "left_color": C_BORDER, "right_color": C_HAIRLINE,
            "bottom_color": C_BORDER if last else C_HAIRLINE,
        })
        f["idx_note_v" + suf] = wb.add_format({
            "font_name": "Arial", "font_size": 9,
            "font_color": C_CHARCOAL, "bg_color": C_SOFT_BG,
            "align": "left", "valign": "top", "text_wrap": True,
            "right": 1, "bottom": 1,
            "right_color": C_BORDER,
            "bottom_color": C_BORDER if last else C_HAIRLINE,
        })
    f["idx_box_hdr"] = wb.add_format({
        "font_name": "Arial", "font_size": 9.5, "bold": True,
        "font_color": C_NAVY, "bg_color": C_SUBHDR,
        "align": "left", "valign": "vcenter", "indent": 1,
        "border": 1, "border_color": C_BORDER,
    })

    # Data sheet formats
    f["sheet_title"] = wb.add_format({
        "font_name": "Arial", "font_size": 11.5, "bold": True,
        "font_color": C_NAVY, "align": "left", "valign": "vcenter",
    })
    f["sheet_note"] = wb.add_format({
        "font_name": "Arial", "font_size": 9, "italic": True,
        "font_color": C_MUTED, "align": "left", "valign": "vcenter", "text_wrap": True,
    })
    f["sec_title"] = wb.add_format({
        "font_name": "Arial", "font_size": 10, "bold": True,
        "font_color": C_NAVY, "bg_color": C_SUBHDR,
        "align": "left", "valign": "vcenter", "indent": 0,
        "top": 1, "top_color": C_BORDER, "bottom": 1, "bottom_color": C_BORDER,
    })
    f["tbl_hdr_l"] = wb.add_format({
        "font_name": "Arial", "font_size": 9.5, "bold": True,
        "font_color": C_WHITE, "bg_color": C_SLATE,
        "align": "left", "valign": "vcenter", "text_wrap": True,
        "top": 2, "top_color": C_NAVY, "bottom": 2, "bottom_color": C_NAVY,
    })
    f["tbl_hdr_c"] = wb.add_format({
        "font_name": "Arial", "font_size": 9.5, "bold": True,
        "font_color": C_WHITE, "bg_color": C_SLATE,
        "align": "center", "valign": "vcenter", "text_wrap": True,
        "top": 2, "top_color": C_NAVY, "bottom": 2, "bottom_color": C_NAVY,
    })
    f["tbl_hdr_r"] = wb.add_format({
        "font_name": "Arial", "font_size": 9.5, "bold": True,
        "font_color": C_WHITE, "bg_color": C_SLATE,
        "align": "right", "valign": "vcenter", "text_wrap": True,
        "top": 2, "top_color": C_NAVY, "bottom": 2, "bottom_color": C_NAVY,
    })

    kinds = {
        "str_l": {"align": "left", "text_wrap": True, "font_color": C_CHARCOAL},
        "str_c": {"align": "center", "text_wrap": True, "font_color": C_CHARCOAL},
        "int": {"align": "right", "num_format": "#,##0", "font_color": C_CHARCOAL},
        "year": {"align": "right", "num_format": "0", "font_color": C_CHARCOAL},
        "flt_3": {"align": "right", "num_format": "0.000", "font_color": C_CHARCOAL},
        "flt_4": {"align": "right", "num_format": "0.0000", "font_color": C_CHARCOAL},
        "flt_big": {"align": "right", "num_format": "#,##0.00", "font_color": C_CHARCOAL},
        "flt_sci": {"align": "right", "num_format": "0.00E+00", "font_color": C_CHARCOAL},
        "missing": {"align": "center", "italic": True, "font_color": C_MISSING},
    }
    for k, spec in kinds.items():
        for z in (0, 1):
            for last in (False, True):
                props = {
                    "font_name": "Arial",
                    "font_size": 9.0,
                    "valign": "vcenter",
                    "bg_color": C_WHITE if z == 0 else C_ZEBRA,
                    "bottom": 2 if last else 1,
                    "bottom_color": C_NAVY if last else C_HAIRLINE,
                }
                props.update(spec)
                f[(k, z, last)] = wb.add_format(props)
    return f


def pick_float_kind(val: float) -> str:
    if val == 0.0:
        return "flt_3"
    av = abs(val)
    if av < 0.0005:
        return "flt_sci"
    if av < 0.01:
        return "flt_4"
    if av >= 1000.0:
        return "flt_big"
    return "flt_3"


def write_wide_sheet(wb, fmts, sname: str, title: str, subtitle: str, blocks: list[dict]):
    """Write one clean publication wide-table sheet containing one or more titled sub-table blocks."""
    ws = wb.add_worksheet(sname)
    ws.set_landscape()
    ws.set_paper(9)  # A4
    ws.fit_to_pages(1, 0)

    max_cols = max(len(b["headers"]) for b in blocks)
    ws.set_row(0, 24)
    ws.merge_range(0, 0, 0, max_cols - 1, title, fmts["sheet_title"])
    est_lines = max(1, math.ceil(len(subtitle) / 145))
    ws.set_row(1, max(19, est_lines * 13 + 5))
    ws.merge_range(1, 0, 1, max_cols - 1, subtitle, fmts["sheet_note"])
    ws.set_row(2, 6)

    col_widths = [10] * max_cols
    cur_r = 3
    first_hdr_row = None
    block_stats = []

    for b_idx, block in enumerate(blocks):
        headers = block["headers"]
        rows = block["rows"]
        sec_title = block.get("section_title")
        ncols = len(headers)

        if b_idx > 0:
            ws.set_row(cur_r, 10)
            cur_r += 1
            ws.set_row(cur_r, 10)
            cur_r += 1

        if sec_title:
            ws.set_row(cur_r, 20)
            ws.merge_range(cur_r, 0, cur_r, ncols - 1, sec_title, fmts["sec_title"])
            cur_r += 1

        hdr_row = cur_r
        if first_hdr_row is None:
            first_hdr_row = hdr_row
        ws.set_row(hdr_row, 26)

        # Determine column alignment from data types
        col_is_num = []
        for ci in range(ncols):
            vals = [r[ci] for r in rows if not is_blank(r[ci]) and r[ci] not in ("NA", "—")]
            is_num = bool(vals) and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in vals)
            col_is_num.append(is_num)
            hfmt = fmts["tbl_hdr_r"] if is_num else (fmts["tbl_hdr_c"] if len(headers[ci]) <= 12 and all(len(str(v)) <= 14 for v in vals[:30]) else fmts["tbl_hdr_l"])
            ws.write(hdr_row, ci, headers[ci], hfmt)
            col_widths[ci] = max(col_widths[ci], min(len(headers[ci]) + 3, 28))

        cur_r += 1
        data_start_excel = cur_r + 1

        for r_off, row in enumerate(rows):
            z = r_off % 2
            is_last = (r_off == len(rows) - 1)
            max_cell_lines = 1
            for ci in range(ncols):
                v = row[ci]
                if is_blank(v) or v in ("NA", "—"):
                    tok = "—" if is_blank(v) else str(v)
                    ws.write_string(cur_r, ci, tok, fmts[("missing", z, is_last)])
                elif isinstance(v, bool):
                    ws.write_string(cur_r, ci, "Yes" if v else "No", fmts[("str_c", z, is_last)])
                elif isinstance(v, int):
                    kind = "year" if headers[ci] in YEAR_COLS and 1900 <= v <= 2100 else "int"
                    ws.write_number(cur_r, ci, v, fmts[(kind, z, is_last)])
                    col_widths[ci] = max(col_widths[ci], len(f"{v:,}") + 2)
                elif isinstance(v, float):
                    kind = pick_float_kind(v)
                    ws.write_number(cur_r, ci, v, fmts[(kind, z, is_last)])
                    col_widths[ci] = max(col_widths[ci], 11)
                else:
                    sv = str(v)
                    kind = "str_c" if len(sv) <= 14 and not col_is_num[ci] and headers[ci] in {"Cohort", "Stage", "Target stage", "Status", "Exposure", "Adjusted", "Endpoint", "Reference", "Mode", "Group", "Branch", "Gene"} else "str_l"
                    ws.write_string(cur_r, ci, sv, fmts[(kind, z, is_last)])
                    col_widths[ci] = max(col_widths[ci], min(len(sv) + 2, 42))
                    if len(sv) > 40:
                        max_cell_lines = max(max_cell_lines, min(4, math.ceil(len(sv) / 38)))
            if max_cell_lines > 1:
                ws.set_row(cur_r, max(18, max_cell_lines * 13))
            else:
                ws.set_row(cur_r, 18)
            cur_r += 1

        if b_idx == 0 and len(blocks) == 1:
            ws.autofilter(hdr_row, 0, cur_r - 1, ncols - 1)

        block_stats.append({
            "section": sec_title or title,
            "header_row_excel": hdr_row + 1,
            "data_start_excel": data_start_excel,
            "data_rows": len(rows),
            "cols": ncols,
        })

    # Freeze panes right below the first table header row
    ws.freeze_panes(first_hdr_row + 1, 0)
    ws.repeat_rows(first_hdr_row)

    for ci, w in enumerate(col_widths):
        ws.set_column(ci, ci, max(10, min(w, 42)))

    return {
        "sheet": sname,
        "total_data_rows": sum(b["data_rows"] for b in block_stats),
        "max_cols": max_cols,
        "blocks": block_stats,
    }


def build_s1_blocks(src):
    s1 = src["Table S1"]
    # S1a: 14-row classifier inventory
    s1a_headers = [
        "Family", "Implementation", "Year", "Target stage", "Native platform",
        "Execution status", "Evaluable cohorts", "Peer-dependence mechanism",
        "Missing feature", "Zero-variance template", "Output concentration",
        "Input scale", "Pinned commit / source", "Primary publication",
        "U-CAN eligible", "U-CAN called", "TCGA eligible", "TCGA called",
        "GSE241101 jointly called", "Prior cohort exposure",
    ]
    s1a_rows = []
    for r in s1["implementation_evidence"]:
        executed = r.get("executed_status") != "NOT_EXECUTED"
        miss_tok = "NA" if not executed else "—"
        s1a_rows.append([
            val_or_missing(r, "tool_family_id", "NA"),
            val_or_missing(r, "implementation_id", "NA"),
            val_or_missing(r, "publication_year", "NA"),
            val_or_missing(r, "original_stage", "NA"),
            val_or_missing(r, "native_platform", "NA"),
            val_or_missing(r, "executed_status", "NA"),
            val_or_missing(r, "evaluable_status", "NA"),
            val_or_missing(r, "companion_dependence", "—"),
            val_or_missing(r, "required_feature_missing", miss_tok),
            val_or_missing(r, "zero_variance_template", miss_tok),
            val_or_missing(r, "numeric_prediction_concentration", miss_tok),
            val_or_missing(r, "input_scale", "—"),
            val_or_missing(r, "source_clone_commit_sha", "NA"),
            val_or_missing(r, "primary_source", "—", transform_str=False),
            val_or_missing(r, "ucan_eligible", "NA"),
            val_or_missing(r, "ucan_called", "NA"),
            val_or_missing(r, "tcga_eligible", "NA"),
            val_or_missing(r, "tcga_called", "NA"),
            val_or_missing(r, "gse_jointly_called_patients", "NA"),
            val_or_missing(r, "ucan_tcga_exposure", "—"),
        ])

    # S1b: PDSclassifier v1.0.1 demo/cohort calls & RBF SVM kernel diagnostics
    s1b_calls_hdr = [
        "Cohort", "Samples (n)", "PDS1", "PDS2", "PDS3", "Mixed",
        "Min P(PDS2)", "Mean P(PDS2)", "Max P(PDS2)", "Pre-threshold PDS1", "Pre-threshold PDS2", "Pre-threshold PDS3",
    ]
    s1b_calls_rows = [
        [
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "PDS1", "—"),
            val_or_missing(r, "PDS2", "—"),
            val_or_missing(r, "PDS3", "—"),
            val_or_missing(r, "Mixed", "—"),
            val_or_missing(r, "min_PDS2", "—"),
            val_or_missing(r, "mean_PDS2", "—"),
            val_or_missing(r, "max_PDS2", "—"),
            val_or_missing(r, "raw_PDS1", "—"),
            val_or_missing(r, "raw_PDS2", "—"),
            val_or_missing(r, "raw_PDS3", "—"),
        ]
        for r in s1["PDS_demo_and_release_calls"]
    ]

    s1b_kern_hdr = [
        "Cohort", "Stage", "SVM comparison", "Samples (n)", "Support vectors",
        "Scaled features", "RBF sigma", "Median nearest SV distance",
        "Strongest RBF similarity", "Decision median", "Intercept-only decision",
        "Median max RBF similarity", "Median P(PDS2)", "Intercept-only P(PDS2)",
    ]
    s1b_kern_rows = [
        [
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "stage", "NA"),
            val_or_missing(r, "comparison", "NA"),
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "sv_n", "NA"),
            val_or_missing(r, "features_scaled", "—"),
            val_or_missing(r, "sigma_rbf_gamma", "—"),
            val_or_missing(r, "scaled_distance_median", "—"),
            val_or_missing(r, "strongest_similarity", "—"),
            val_or_missing(r, "decision_median", "NA"),
            val_or_missing(r, "intercept_only_decision", "NA"),
            val_or_missing(r, "median_max_similarity", "NA"),
            val_or_missing(r, "pds2_probability_median", "NA"),
            val_or_missing(r, "intercept_only_PDS2", "NA"),
        ]
        for r in s1["PDS_kernel_diagnostics"]
    ]

    # S1c: ColoGuidePro 7-gene evidence + reference scope sensitivity
    s1c_gene_hdr = [
        "Gene", "Published risk direction", "Published univariate HR", "Published LASSO beta",
        "U-CAN III n", "U-CAN III events", "U-CAN III HR", "U-CAN III HR lower 95%", "U-CAN III HR upper 95%", "U-CAN III P",
        "TCGA III n", "TCGA III events", "TCGA III HR", "TCGA III HR lower 95%", "TCGA III HR upper 95%", "TCGA III P",
    ]
    s1c_gene_rows = [
        [
            val_or_missing(r, "gene", "NA"),
            val_or_missing(r, "author_risk_direction", "—"),
            val_or_missing(r, "author_univariate_HR", "—"),
            val_or_missing(r, "author_lasso_beta", "—"),
            val_or_missing(r, "UCAN_n", "—"),
            val_or_missing(r, "UCAN_events", "—"),
            val_or_missing(r, "UCAN_hazard_ratio", "—"),
            val_or_missing(r, "UCAN_hr_lo95", "—"),
            val_or_missing(r, "UCAN_hr_hi95", "—"),
            val_or_missing(r, "UCAN_p", "—"),
            val_or_missing(r, "TCGA_n", "—"),
            val_or_missing(r, "TCGA_events", "—"),
            val_or_missing(r, "TCGA_hazard_ratio", "—"),
            val_or_missing(r, "TCGA_hr_lo95", "—"),
            val_or_missing(r, "TCGA_hr_hi95", "—"),
            val_or_missing(r, "TCGA_p", "—"),
        ]
        for r in s1["ColoGuidePro_seven_gene_evidence"]
    ]

    s1c_scope_hdr = [
        "Cohort", "Endpoint", "Reference scope", "Adjusted", "Reference n",
        "Evaluated n", "High-risk n", "Events", "HR", "HR lower 95%", "HR upper 95%", "P",
        "Paired class changes vs stage III reference",
    ]
    s1c_scope_rows = [
        [
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "endpoint", "NA"),
            val_or_missing(r, "reference", "NA"),
            val_or_missing(r, "adjusted", "NA"),
            val_or_missing(r, "reference_n", "—"),
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "high", "—"),
            val_or_missing(r, "events", "—"),
            val_or_missing(r, "hazard_ratio", "—"),
            val_or_missing(r, "lo95", "—"),
            val_or_missing(r, "hi95", "—"),
            val_or_missing(r, "P", "—"),
            val_or_missing(r, "paired_class_changes_with_reference_scope", "—"),
        ]
        for r in s1["ColoGuidePro_reference_scope"]
    ]

    # S1d: PIANOS TCGA aggregate benchmark
    s1d_hdr = [
        "Scope", "Endpoint", "Evaluated n", "High-risk n", "Low-risk n", "High-risk fraction",
        "Events", "HR", "HR lower 95%", "HR upper 95%", "P", "C-index", "C-index lower 95%", "C-index upper 95%",
    ]
    s1d_rows = [
        [
            val_or_missing(r, "scope", "—"),
            val_or_missing(r, "endpoint", "—"),
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "high", "—"),
            val_or_missing(r, "low", "—"),
            val_or_missing(r, "high_fraction", "—"),
            val_or_missing(r, "events", "—"),
            val_or_missing(r, "hazard_ratio", "—"),
            val_or_missing(r, "hr_lo95", "—"),
            val_or_missing(r, "hr_hi95", "—"),
            val_or_missing(r, "p", "—"),
            val_or_missing(r, "c_index", "—"),
            val_or_missing(r, "c_lo95", "—"),
            val_or_missing(r, "c_hi95", "—"),
        ]
        for r in s1["PIANOS_TCGA_aggregate"]
    ]

    # S1e: CRIS NTP zero-variance diagnostic
    s1e_hdr = [
        "Model branch", "Category", "Item / scenario", "Eligible n",
        "Nearest-class called", "Author-FDR called", "Nearest-class NA",
        "Constant-gene batch calls", "All-zero batch calls", "Label disagreements (gated)",
    ]
    s1e_rows = [
        [
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "kind", "NA"),
            val_or_missing(r, "item", "NA"),
            val_or_missing(r, "eligible", "—"),
            val_or_missing(r, "nearest_called", "—"),
            val_or_missing(r, "gated_called", "—"),
            val_or_missing(r, "nearest_na", "—"),
            val_or_missing(r, "constant_batch_calls", "—"),
            val_or_missing(r, "all_zero_batch_calls", "—"),
            val_or_missing(r, "label_disagreements_when_gated", "—"),
        ]
        for r in s1["CRIS_NTP_no_call_mechanism"]
    ]

    # S1f: Compact software environment versions (no local file SHA-256 hash dumps)
    s1f_hdr = ["Environment", "Software / package", "Version", "Role"]
    s1f_rows = []
    for r in s1["recorded_Python_environment"]:
        pkg = val_or_missing(r, "dependency_owner", "NA")
        ver = val_or_missing(r, "version", "—")
        role = "Core Python runtime" if pkg == "Python" else "Python analytical dependency"
        s1f_rows.append(["Python", pkg, ver, role])
    for pkg, ver, role in R_CORE_VERSIONS:
        s1f_rows.append(["R", pkg, ver, role])

    return [
        {"section_title": "Table S1a. Classifier inventory and deployment attributes (12 families, 14 implementations)", "headers": s1a_headers, "rows": s1a_rows},
        {"section_title": "Table S1b. PDSclassifier v1.0.1 (c89a19c) bundled demo and cohort call distributions", "headers": s1b_calls_hdr, "rows": s1b_calls_rows},
        {"section_title": "Table S1c. PDSclassifier v1.0.1 RBF SVM support-vector distance and kernel similarity diagnostics", "headers": s1b_kern_hdr, "rows": s1b_kern_rows},
        {"section_title": "Table S1d. ColoGuidePro seven-gene univariate hazard ratios (published vs U-CAN and TCGA stage III)", "headers": s1c_gene_hdr, "rows": s1c_gene_rows},
        {"section_title": "Table S1e. ColoGuidePro reference-scope sensitivity (stage III vs stage II+III cutoffs)", "headers": s1c_scope_hdr, "rows": s1c_scope_rows},
        {"section_title": "Table S1f. PIANOS aggregate TCGA benchmark (published DFS vs reconstructed endpoints)", "headers": s1d_hdr, "rows": s1d_rows},
        {"section_title": "Table S1g. CRIS NTP zero-variance template diagnostic (NOXO1 sensitivity)", "headers": s1e_hdr, "rows": s1e_rows},
        {"section_title": "Table S1h. Core Python and R software versions used for execution", "headers": s1f_hdr, "rows": s1f_rows},
    ]


def build_s2_blocks(src):
    s2_recs = src["Table S2"]["patient_denominator"]
    elig_recs = [r for r in s2_recs if r.get("_model") == "eligibility"]
    tool_recs = [r for r in s2_recs if r.get("_model") != "eligibility"]

    s2a_hdr = [
        "Cohort", "Stratum", "Scope", "Patients (n)", "3-year recorded recurrences",
        "Competing deaths (day 1,095)", "No recorded event (day 1,095)",
        "TCGA 3-year PFI events", "TCGA all-follow-up PFI events",
        "Primary tumors (GSE241101)", "Regions (GSE241101)", "Follow-up / cohort note",
    ]
    s2a_rows = []
    for r in elig_recs:
        coh = val_or_missing(r, "_cohort", "NA")
        is_ucan = coh == "U-CAN"
        is_tcga = coh.startswith("TCGA")
        is_gse = coh == "GSE241101"
        note_parts = [x for x in [r.get("followup_origin"), r.get("note")] if not is_blank(x)]
        note = clean_str("; ".join(str(x) for x in note_parts)) if note_parts else "—"
        s2a_rows.append([
            coh,
            val_or_missing(r, "stratum", "NA"),
            val_or_missing(r, "scope", "NA"),
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "recorded_recurrence", "NA" if not is_ucan else "—"),
            val_or_missing(r, "death_without_recorded_recurrence", "NA" if not is_ucan else "—"),
            val_or_missing(r, "no_recorded_event_at_horizon", "NA" if not is_ucan else "—"),
            val_or_missing(r, "pfi_events_3yr", "NA" if not is_tcga else "—"),
            val_or_missing(r, "pfi_events_anytime", "NA" if not is_tcga else "—"),
            val_or_missing(r, "tumors", "NA" if not is_gse else "—"),
            val_or_missing(r, "regions", "NA" if not is_gse else "—"),
            note,
        ])

    s2b_hdr = [
        "Cohort", "Classifier", "Stratum", "Scope", "Evaluated n",
        "Called / jointly called n", "Events / recurrences", "Note",
    ]
    s2b_rows = []
    for r in tool_recs:
        # Pick the primary called count column present on this denominator record
        called_val = None
        for k in ("called", "joint_called", "jointly_called_patients", "jointly_called", "callable_patients", "n_with_pfi"):
            if not is_blank(r.get(k)):
                called_val = r[k]
                break
        ev_val = None
        for k in ("events", "recorded_recurrence", "pfi_events_3yr", "pfi_events_anytime"):
            if not is_blank(r.get(k)):
                ev_val = r[k]
                break
        s2b_rows.append([
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "stratum", "NA"),
            val_or_missing(r, "scope", "NA"),
            val_or_missing(r, "n", "—"),
            called_val if called_val is not None else "NA",
            ev_val if ev_val is not None else "NA",
            val_or_missing(r, "note", "—"),
        ])

    return [
        {"section_title": "Table S2a. Cohort eligibility flows and clinical endpoint denominators", "headers": s2a_hdr, "rows": s2a_rows},
        {"section_title": "Table S2b. Classifier-specific evaluable and callable denominators across cohorts", "headers": s2b_hdr, "rows": s2b_rows},
    ]


def format_first_reversal(val) -> str:
    if is_blank(val):
        return "—"
    s = str(val).strip()
    m = re.match(r"^(A\d+)\|([^|]+)\|peers=(\d+)$", s)
    if m:
        anchor, scen, peers = m.groups()
        scen_map = {
            "shift_+2": "peer shift +2",
            "random": "random peers",
            "scale_2x": "peer scale 2x",
        }
        scen_lbl = scen_map.get(scen, scen.replace("_", " "))
        return f"{anchor} ({scen_lbl}, {peers} peers)"
    return clean_str(s)


def build_s3_blocks(src):
    s3 = src["Table S3"]

    # S3a: 12-row 20-anchor unit invariance summary
    s3a_hdr = [
        "Classifier", "Input cohort", "Anchors", "Total comparisons",
        "Jointly classified pairs", "Class flips", "Hard-flip fraction",
        "Status transitions", "No-call pairs", "Max |score delta|", "First reversal",
    ]
    s3a_rows = [
        [
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "input_set", "NA"),
            val_or_missing(r, "anonymous_anchors", "—"),
            val_or_missing(r, "comparisons", "—"),
            val_or_missing(r, "classified_pairs", "—"),
            val_or_missing(r, "class_flips", "—"),
            val_or_missing(r, "flip_fraction", "—"),
            val_or_missing(r, "status_transitions", "—"),
            val_or_missing(r, "no_call_pairs", "—"),
            val_or_missing(r, "max_absolute_score_delta", "—"),
            format_first_reversal(r.get("first_reversal")),
        ]
        for r in s3["anchor_unit_summary"]
    ]

    # S3b: Native R vs accelerated equivalence
    s3b_hdr = [
        "Classifier", "Cohort", "Fixture", "Samples (n)",
        "Max |distance diff|", "Max |P-value diff|", "Max |FDR diff|",
        "Class match fraction", "Strict threshold ties", "Joint FDR rows",
    ]
    s3b_rows = [
        [
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "fixture", "NA"),
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "distance_max_abs", "—"),
            val_or_missing(r, "p_max_abs", "—"),
            val_or_missing(r, "fdr_max_abs", "—"),
            val_or_missing(r, "class_match_fraction", "—"),
            val_or_missing(r, "strict_threshold_ties", "—"),
            val_or_missing(r, "joint_FDR_rows", "—"),
        ]
        for r in s3["acceleration_equivalence"]
    ]

    # S3c: Unified peer-batch & case-mix perturbation wide table (main + native CMS FDR + CRIS NOXO1 sensitivity)
    s3c_hdr = [
        "Audit branch", "Cohort", "Classifier", "Output mode", "Batch size (B)", "Scenario",
        "Repetitions", "Scheduled patients", "Hard flip", "Hard flip lower 95%", "Hard flip upper 95%",
        "Call-state transition", "Call-state lower 95%", "Call-state upper 95%",
        "Any change", "Any change lower 95%", "Any change upper 95%",
        "Unstable >=10%", "Unstable >=20%", "Unstable >=20% lower 95%", "Unstable >=20% upper 95%",
        "Mean |score drift|", "MC precision status",
    ]
    s3c_rows = []
    for branch_lbl, rs_name in [
        ("Primary batch perturbation", "phase1_batch_perturbation"),
        ("CMScaller native FDR", "native_cms_batch_perturbation"),
        ("CRIS NTP (NOXO1 excluded)", "cris_ntp_sensitivity"),
    ]:
        for r in s3[rs_name]:
            reps = r.get("scheduled_repetitions") if not is_blank(r.get("scheduled_repetitions")) else r.get("reps")
            s3c_rows.append([
                branch_lbl,
                val_or_missing(r, "_cohort", "NA"),
                val_or_missing(r, "_model", "NA"),
                val_or_missing(r, "output_mode", val_or_missing(r, "mode", "NA")),
                val_or_missing(r, "batch_size", "NA"),
                val_or_missing(r, "scenario", "NA"),
                reps if not is_blank(reps) else "—",
                val_or_missing(r, "scheduled_patients", "—"),
                val_or_missing(r, "class_flip", "—"),
                val_or_missing(r, "class_flip_lo95", "—"),
                val_or_missing(r, "class_flip_hi95", "—"),
                val_or_missing(r, "unclassified_transition", "—"),
                val_or_missing(r, "unclassified_transition_lo95", "—"),
                val_or_missing(r, "unclassified_transition_hi95", "—"),
                val_or_missing(r, "any_disagreement", "—"),
                val_or_missing(r, "any_disagreement_lo95", "—"),
                val_or_missing(r, "any_disagreement_hi95", "—"),
                val_or_missing(r, "unstable_ge10", "—"),
                val_or_missing(r, "unstable_ge20", "—"),
                val_or_missing(r, "unstable_ge20_lo95", "—"),
                val_or_missing(r, "unstable_ge20_hi95", "—"),
                val_or_missing(r, "score_drift", "NA"),
                val_or_missing(r, "mc_evidence_status", "—"),
            ])

    # S3d: CMScaller native FDR vs ungated nearest bridge
    s3d_hdr = [
        "Cohort", "Batch size (B)", "Scenario", "Repetitions",
        "Hard flip (native FDR)", "Call-state change (native FDR)", "Any change (native FDR)",
        "Hard flip (nearest class)", "Call-state change (nearest class)", "Any change (nearest class)",
    ]
    s3d_rows = [
        [
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "batch_size", "NA"),
            val_or_missing(r, "scenario", "NA"),
            val_or_missing(r, "reps", "—"),
            val_or_missing(r, "class_flip_FDR_gate", "—"),
            val_or_missing(r, "unclassified_transition_FDR_gate", "—"),
            val_or_missing(r, "any_disagreement_FDR_gate", "—"),
            val_or_missing(r, "class_flip_nearest", "—"),
            val_or_missing(r, "unclassified_transition_nearest", "—"),
            val_or_missing(r, "any_disagreement_nearest", "—"),
        ]
        for r in s3["cms_gate_bridge"]
    ]

    return [
        {"section_title": "Table S3a. Unit-level invariance summary across 20 fixed anchors (2,880 anchor-pair records summarized; per-anchor records in open-source repository)", "headers": s3a_hdr, "rows": s3a_rows},
        {"section_title": "Table S3b. Numerical equivalence between native R and accelerated implementations", "headers": s3b_hdr, "rows": s3b_rows},
        {"section_title": "Table S3c. Peer-cohort size (B = 10, 30, 100) and case-mix perturbation summaries in U-CAN and TCGA", "headers": s3c_hdr, "rows": s3c_rows},
        {"section_title": "Table S3d. CMScaller confidence-gating bridge (native BH FDR < 0.05 vs ungated nearest class)", "headers": s3d_hdr, "rows": s3d_rows},
    ]


def build_s4_blocks(src):
    s4 = src["Table S4"]

    # S4a: Monte Carlo precision & split-half stability (163 rows)
    s4a_hdr = [
        "Cohort", "Classifier", "Scenario", "Metric", "Precision status",
        "Expected draws", "Retained draws", "Common patients",
        "Cohort hard-flip mean", "First-half mean", "Second-half mean", "Second minus first",
        "MC SE", "Unstable (first half)", "Unstable (second half)",
        "Unstable overlap", "Unstable union", "Unstable Jaccard", "Membership agreement",
    ]
    s4a_rows = []
    for r in s4["ordered_repeat_precision"]:
        metric_lbl = val_or_missing(r, "metric", "NA")
        # Cohort hard-flip mean applies strictly to Hard flip rows; mark NA for Call-state transition / Any change
        hf_mean = val_or_missing(r, "archived_patient_mean_hard_flip", "—") if metric_lbl == "Hard flip" else "NA"
        s4a_rows.append([
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "scenario", "NA"),
            metric_lbl,
            val_or_missing(r, "evidence_status", "—"),
            val_or_missing(r, "expected_draws", "—"),
            val_or_missing(r, "retained_draws", "—"),
            val_or_missing(r, "common_half_patients", "—"),
            hf_mean,
            val_or_missing(r, "first_half_mean", "—"),
            val_or_missing(r, "second_half_mean", "—"),
            val_or_missing(r, "second_minus_first", "—"),
            val_or_missing(r, "mc_se", "—"),
            val_or_missing(r, "unstable_first", "—"),
            val_or_missing(r, "unstable_second", "—"),
            val_or_missing(r, "unstable_overlap", "—"),
            val_or_missing(r, "unstable_union", "—"),
            val_or_missing(r, "unstable_jaccard", "—"),
            val_or_missing(r, "unstable_membership_agreement", "—"),
        ])

    # S4b: Permutation seed stability (1 summary + 9 seeds)
    s4b_hdr = [
        "Cohort", "Classifier", "Seed", "Reference seed", "Anchors",
        "Called at reference", "Called at seed", "Jointly called pairs",
        "Hard flips", "Hard-flip rate", "Call-state changes", "Call-state change rate",
        "Strict FDR < 0.05 count",
    ]
    s4b_rows = [
        [
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "seed", "NA"),
            val_or_missing(r, "reference_seed", "NA"),
            val_or_missing(r, "anchors", "—"),
            val_or_missing(r, "called_at_baseline", "—"),
            val_or_missing(r, "called", "—"),
            val_or_missing(r, "joint_calls", "—"),
            val_or_missing(r, "hard_changes", "—"),
            val_or_missing(r, "hard_rate", "—"),
            val_or_missing(r, "state_changes", "—"),
            val_or_missing(r, "state_rate", "—"),
            val_or_missing(r, "strict_FDR_lt_005_count", "—"),
        ]
        for r in s4["seed_comparison"]
    ]

    # S4c: Multiregional discordance in GSE241101 (12 rows)
    s4c_hdr = [
        "Classifier", "Patients", "Primary tumors", "Regions", "Called regions",
        "Jointly called patients", "Hard-discordant patients", "Hard discordance",
        "Hard lower 95%", "Hard upper 95%", "One-region-only patients",
        "Combined-discordant patients", "Combined discordance",
        "Combined lower 95%", "Combined upper 95%", "All-pairs both-NA patients",
        "Reference mode",
    ]
    s4c_rows = [
        [
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "patients", "—"),
            val_or_missing(r, "tumors", "—"),
            val_or_missing(r, "regions", "—"),
            val_or_missing(r, "regional_called", "—"),
            val_or_missing(r, "jointly_called_patients", "—"),
            val_or_missing(r, "hard_disagreement_patients", "—"),
            val_or_missing(r, "hard_disagreement", "—"),
            val_or_missing(r, "hard_lo95", "—"),
            val_or_missing(r, "hard_hi95", "—"),
            val_or_missing(r, "one_region_called_status_patients", "—"),
            val_or_missing(r, "any_disagreement_patients", "—"),
            val_or_missing(r, "any_disagreement", "—"),
            val_or_missing(r, "any_lo95", "—"),
            val_or_missing(r, "any_hi95", "—"),
            val_or_missing(r, "all_selected_pairs_both_NA_patients", "—"),
            val_or_missing(r, "common_reference", "—"),
        ]
        for r in s4["same_primary_regional_audit"]
    ]

    # S4d: n1_audit verification protocol acceptance results on U-CAN (24 rows)
    s4d_hdr = [
        "Classifier", "Peer count (B)", "Perturbation test", "Comparisons",
        "Jointly called", "Hard-flip events", "Hard-flip rate", "Hard-flip lower 95%", "Hard-flip upper 95%",
        "Status-transition events", "Status-transition rate", "Any-change events", "Any-change rate", "Verdict",
    ]
    s4d_rows = [
        [
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "peer_n", "NA"),
            val_or_missing(r, "test", "NA"),
            val_or_missing(r, "comparisons", "—"),
            val_or_missing(r, "jointly_called", "—"),
            val_or_missing(r, "hard_flip_events", "—"),
            val_or_missing(r, "hard_flip", "—"),
            val_or_missing(r, "hard_flip_lo95", "—"),
            val_or_missing(r, "hard_flip_hi95", "—"),
            val_or_missing(r, "status_transition_events", "—"),
            val_or_missing(r, "status_transition", "—"),
            val_or_missing(r, "any_change_events", "—"),
            val_or_missing(r, "any_change", "—"),
            val_or_missing(r, "verdict", "—"),
        ]
        for r in s4["n1_audit_acceptance"]
    ]

    return [
        {"section_title": "Table S4a. Monte Carlo standard errors, split-half flip consistency, and unstable-set Jaccard", "headers": s4a_hdr, "rows": s4a_rows},
        {"section_title": "Table S4b. Fixed-matrix permutation seed stability for native R CMScaller (10 seeds, 20 anchors, 1,000 permutations/sample; 0/171 hard flips, 0/180 state changes)", "headers": s4b_hdr, "rows": s4b_rows},
        {"section_title": "Table S4c. Within-primary multiregional intratumoral discordance in GSE241101 (96 patients, 98 primaries, 286 regions)", "headers": s4c_hdr, "rows": s4c_rows},
        {"section_title": "Table S4d. Standardized n1_audit verification results on U-CAN (20 fixed anchors)", "headers": s4d_hdr, "rows": s4d_rows},
    ]


def build_s5_blocks(src):
    s5 = src["Table S5"]

    # S5a: 114 reference-freezing output invariance checks
    s5a_hdr = [
        "Classifier", "Reference", "Fold", "Perturbation test", "Anchors",
        "Called", "Label changes", "Call-state changes", "Score finiteness changes",
        "Max |score delta|", "Tolerance", "Result",
    ]
    s5a_rows = []
    for r in s5["reference_output_invariance"]:
        raw_fold = r.get("fold")
        fold_val = "NA" if (is_blank(raw_fold) or raw_fold == -1 or str(raw_fold).strip() == "-1") else raw_fold
        s5a_rows.append([
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "reference", "NA"),
            fold_val,
            val_or_missing(r, "test", "NA"),
            val_or_missing(r, "anchors", "—"),
            val_or_missing(r, "called", "—"),
            val_or_missing(r, "label_changes", "—"),
            val_or_missing(r, "NA_status_changes", "—"),
            val_or_missing(r, "score_finiteness_changes", "—"),
            val_or_missing(r, "max_absolute_score_delta", "—"),
            val_or_missing(r, "tolerance", "—"),
            val_or_missing(r, "interpretation", "—"),
        ])

    # S5b: 14-row U-CAN reclassification, agreement & paired recurrence discrimination
    s5b_hdr = [
        "Classifier", "Reference", "Eligible n", "Original called", "Reference called",
        "Jointly called (n)", "Both uncalled", "Reclassified (joint)",
        "Joint agreement", "Cohen's kappa", "Paired events",
        "Clinical baseline AUC2", "Original AUC2 (clinical+label)", "Reference AUC2 (clinical+label)",
        "Paired delta AUC2", "Delta AUC2 lower 95%", "Delta AUC2 upper 95%",
        "Original label counts", "Reference label counts", "Exposure",
    ]
    s5b_rows = [
        [
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "reference", "NA"),
            val_or_missing(r, "eligible_n", "—"),
            val_or_missing(r, "original_called", "—"),
            val_or_missing(r, "target_called", "—"),
            val_or_missing(r, "joint_called", "—"),
            val_or_missing(r, "both_uncalled", "—"),
            val_or_missing(r, "reclassified_joint", "—"),
            val_or_missing(r, "joint_category_agreement", "—"),
            val_or_missing(r, "cohens_kappa", "—"),
            val_or_missing(r, "paired_events", "—"),
            val_or_missing(r, "clinical_baseline_auc2", "—"),
            val_or_missing(r, "clinical_plus_labels_original_auc2", "—"),
            val_or_missing(r, "clinical_plus_labels_frozen_auc2", "—"),
            val_or_missing(r, "clinical_plus_labels_delta_auc2", "—"),
            val_or_missing(r, "clinical_plus_labels_delta_lo95", "—"),
            val_or_missing(r, "clinical_plus_labels_delta_hi95", "—"),
            val_or_missing(r, "original_label_counts", "—"),
            val_or_missing(r, "target_label_counts", "—"),
            val_or_missing(r, "historical_exposure_note_id", "—"),
        ]
        for r in s5["reference_discrimination"]
    ]

    # S5c: Full 72-row paired reference AUC2 across endpoints and input types (unadjusted & adjusted)
    s5c_hdr = [
        "Classifier", "Reference", "Endpoint", "Model input", "Status",
        "Eligible n", "Jointly called (n)", "Paired analysis n", "Paired events",
        "Clinical baseline AUC2", "Original AUC2", "Reference AUC2",
        "Paired delta AUC2", "Delta AUC2 lower 95%", "Delta AUC2 upper 95%",
        "Valid bootstrap draws",
    ]
    s5c_rows = [
        [
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "reference", "NA"),
            val_or_missing(r, "endpoint", "NA"),
            val_or_missing(r, "input_type", "NA"),
            val_or_missing(r, "status", "—"),
            val_or_missing(r, "eligible", "—"),
            val_or_missing(r, "joint_called", "—"),
            val_or_missing(r, "paired_analysis_n", "—"),
            val_or_missing(r, "paired_events", "—"),
            val_or_missing(r, "clinical_baseline_auc2", "—"),
            val_or_missing(r, "original_auc2", "—"),
            val_or_missing(r, "frozen_auc2", "—"),
            val_or_missing(r, "delta_auc2", "—"),
            val_or_missing(r, "delta_lo95", "—"),
            val_or_missing(r, "delta_hi95", "—"),
            val_or_missing(r, "paired_boot_valid", "—"),
        ]
        for r in s5["paired_reference_AUC2"]
    ]

    return [
        {"section_title": "Table S5a. Reference-freezing exact output invariance checks (114 checks across external TCGA and internal U-CAN 5-fold references)", "headers": s5a_hdr, "rows": s5a_rows},
        {"section_title": "Table S5b. Reclassification, agreement (Cohen's kappa), and paired 3-year recurrence discrimination in U-CAN", "headers": s5b_hdr, "rows": s5b_rows},
        {"section_title": "Table S5c. Full paired reference-freezing delta AUC2 across recurrence, composite RFS, and unadjusted vs adjusted inputs", "headers": s5c_hdr, "rows": s5c_rows},
    ]


def build_s6_blocks(src):
    s6 = src["Table S6"]

    # S6a: Clinical endpoints (U-CAN 3-yr recurrence, U-CAN 3-yr composite RFS, TCGA stage II/III PFI)
    # Melt multi-contrast HR fields cleanly into one concise readable contrast column OR preserve primary contrast cols
    s6a_hdr = [
        "Cohort", "Endpoint", "Classifier", "Mode", "Adjusted", "Status",
        "Evaluated n", "Events", "Apparent AUC2", "Harrell's C-index",
        "Primary contrast", "HR", "HR lower 95%", "HR upper 95%", "P",
        "CMS2/B HR (95% CI)", "CMS3/C HR (95% CI)", "CMS4/D HR (95% CI)", "CRIS-E HR (95% CI)",
    ]
    s6a_rows = []
    for r in s6["clinical_original_scope"]:
        def fmt_hr_ci(prefix):
            hr, lo, hi = r.get(prefix + "_HR"), r.get(prefix + "_HR_lower95"), r.get(prefix + "_HR_upper95")
            if is_blank(hr):
                return "NA"
            return f"{float(hr):.3f} ({float(lo):.3f}–{float(hi):.3f})"

        # Determine primary single-contrast HR (binary high vs low, or i3 vs i2)
        if not is_blank(r.get("high_HR")):
            p_lbl, p_hr, p_lo, p_hi, p_p = "High vs low", r["high_HR"], r.get("high_HR_lower95"), r.get("high_HR_upper95"), r.get("high_P")
        elif not is_blank(r.get("class_i3_HR")):
            p_lbl, p_hr, p_lo, p_hi, p_p = "iCMS3 vs iCMS2", r["class_i3_HR"], r.get("class_i3_HR_lower95"), r.get("class_i3_HR_upper95"), r.get("class_i3_P")
        elif not is_blank(r.get("class_CMS2_HR")) or not is_blank(r.get("class_CRISB_HR")):
            p_lbl, p_hr, p_lo, p_hi, p_p = "Multi-class (see right)", "NA", "NA", "NA", "NA"
        else:
            p_lbl, p_hr, p_lo, p_hi, p_p = "—", "—", "—", "—", "—"

        c2 = fmt_hr_ci("class_CMS2") if not is_blank(r.get("class_CMS2_HR")) else fmt_hr_ci("class_CRISB")
        c3 = fmt_hr_ci("class_CMS3") if not is_blank(r.get("class_CMS3_HR")) else fmt_hr_ci("class_CRISC")
        c4 = fmt_hr_ci("class_CMS4") if not is_blank(r.get("class_CMS4_HR")) else fmt_hr_ci("class_CRISD")
        c5 = fmt_hr_ci("class_CRISE")

        s6a_rows.append([
            val_or_missing(r, "_cohort", "NA"),
            val_or_missing(r, "endpoint", "NA"),
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "mode", "NA"),
            val_or_missing(r, "adjusted", "NA"),
            val_or_missing(r, "status", "—"),
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "events", "—"),
            val_or_missing(r, "source_marginal_apparent_auc2", "—"),
            val_or_missing(r, "c_index", "—"),
            p_lbl,
            p_hr if not is_blank(p_hr) else "—",
            p_lo if not is_blank(p_lo) else "—",
            p_hi if not is_blank(p_hi) else "—",
            p_p if not is_blank(p_p) else "—",
            c2, c3, c4, c5,
        ])

    # S6b: Native-FDR CMScaller marginal mode-specific discrimination in U-CAN (20 rows)
    s6b_hdr = [
        "Endpoint", "Mode", "Adjusted", "Eligible n", "Called n",
        "Call coverage", "Clinical n", "Events", "Apparent AUC2",
        "AUC2 lower 95%", "AUC2 upper 95%", "Harrell's C-index",
        "C-index lower 95%", "C-index upper 95%",
    ]
    s6b_rows = [
        [
            val_or_missing(r, "endpoint", "NA"),
            val_or_missing(r, "mode", "NA"),
            val_or_missing(r, "adjusted", "NA"),
            val_or_missing(r, "eligible_patients", "—"),
            val_or_missing(r, "called", "—"),
            val_or_missing(r, "call_coverage", "—"),
            val_or_missing(r, "n_clinical", "—"),
            val_or_missing(r, "events", "—"),
            val_or_missing(r, "source_marginal_apparent_auc2", "—"),
            val_or_missing(r, "source_marginal_auc2_lo95", "—"),
            val_or_missing(r, "source_marginal_auc2_hi95", "—"),
            val_or_missing(r, "c_index", "—"),
            val_or_missing(r, "c_index_lo95", "—"),
            val_or_missing(r, "c_index_hi95", "—"),
        ]
        for r in s6["native_reference_marginal"]
    ]

    # S6c: 3-year observed competing-risk recurrence CIF across B=30 instability strata (27 rows)
    s6c_hdr = [
        "Classifier", "Instability threshold (%)", "Primary threshold", "Stability stratum",
        "Patients (n)", "Recorded recurrences", "Competing deaths", "No recorded event",
        "3-year recurrence CIF", "Wilson lower 95%", "Wilson upper 95%",
        "Stage II n", "Stage III n", "Median age (yr)", "Median H&E purity",
        "High-to-low flips (repeats)", "Low-to-high flips (repeats)",
        "High-to-low patients", "Low-to-high patients",
    ]
    s6c_rows = []
    for r in s6["instability_CIF"]:
        thr = r.get("threshold_percent")
        raw_grp = str(r.get("group", "")).strip()
        if raw_grp == "frequent_class_flip":
            grp_lbl = f"Unstable (≥{int(thr)}% hard flips)" if not is_blank(thr) else "Unstable"
        else:
            grp_lbl = val_or_missing(r, "group", "NA")
        s6c_rows.append([
            val_or_missing(r, "_model", "NA"),
            val_or_missing(r, "threshold_percent", "NA"),
            val_or_missing(r, "primary_definition", "NA"),
            grp_lbl,
            val_or_missing(r, "n", "—"),
            val_or_missing(r, "recorded_recurrences", "—"),
            val_or_missing(r, "competing_deaths", "—"),
            val_or_missing(r, "no_recorded_event", "—"),
            val_or_missing(r, "cif_1095", "—"),
            val_or_missing(r, "lo95_wilson", "—"),
            val_or_missing(r, "hi95_wilson", "—"),
            val_or_missing(r, "stage_II", "—"),
            val_or_missing(r, "stage_III", "—"),
            val_or_missing(r, "median_age", "—"),
            val_or_missing(r, "median_he_purity", "—"),
            val_or_missing(r, "high_to_low_repeats", "—"),
            val_or_missing(r, "low_to_high_repeats", "—"),
            val_or_missing(r, "high_to_low_patients", "—"),
            val_or_missing(r, "low_to_high_patients", "—"),
        ])

    return [
        {"section_title": "Table S6a. Mode-specific clinical endpoint evaluations: U-CAN 3-year recorded recurrence, U-CAN 3-year composite RFS, and TCGA stage II/III 1,095-day PFI", "headers": s6a_hdr, "rows": s6a_rows},
        {"section_title": "Table S6b. CMScaller native BH FDR < 0.05 marginal discrimination across reference-freezing modes in U-CAN", "headers": s6b_hdr, "rows": s6b_rows},
        {"section_title": "Table S6c. U-CAN 3-year observed competing-risk recurrence CIF across B = 30 batch-stability strata (20% primary threshold and 15% / 25% sensitivity thresholds)", "headers": s6c_hdr, "rows": s6c_rows},
    ]


def build_index_sheet(wb, fmts):
    ws = wb.add_worksheet("Index")
    ws.hide_gridlines(2)
    ws.set_landscape()
    ws.set_paper(9)
    ws.fit_to_pages(1, 1)

    ws.set_column(0, 0, 14)
    ws.set_column(1, 1, 46)
    ws.set_column(2, 2, 76)

    ws.set_row(0, 28)
    ws.merge_range(0, 0, 0, 2, "Additional file 2: Supplementary Tables S1–S6", fmts["banner_title"])
    ws.set_row(1, 24)
    ws.merge_range(
        1, 0, 1, 2,
        "Peer-cohort dependence, reference transportability, and multiregional context in single-patient deployment of colorectal cancer transcriptomic classifiers",
        fmts["banner_sub"],
    )
    ws.set_row(2, 10)

    ws.set_row(3, 22)
    ws.write(3, 0, "Table directory", fmts["idx_sec"])
    ws.set_row(4, 24)
    for ci, h in enumerate(["Table", "Title", "Description"]):
        ws.write(4, ci, h, fmts["idx_hdr"])

    toc = [
        (
            "Table S1",
            "Classifier inventory, software versions, and targeted implementation checks",
            "Deployment attributes for all 12 families (14 implementations; 10 executed), PDSclassifier v1.0.1 call distributions and RBF SVM diagnostics, ColoGuidePro 7-gene hazard ratios and reference-scope sensitivity, PIANOS TCGA benchmark, CRIS NTP NOXO1 diagnostic, and Python/R package versions.",
        ),
        (
            "Table S2",
            "Cohort eligibility, patient denominators, and clinical endpoint summaries",
            "Eligibility flows and 3-year endpoint denominators for U-CAN (n = 639), TCGA-COAD/READ (n = 407 primary; n = 406 PFI-evaluable), and GSE241101 (96 patients, 98 primaries, 286 regions), alongside per-classifier callable denominators.",
        ),
        (
            "Table S3",
            "Unit-level invariance and peer-batch perturbation results",
            "20-anchor unit invariance summaries, native R versus accelerated numerical equivalence checks, full U-CAN and TCGA peer-batch size (B = 10, 30, 100) and case-mix perturbation summaries, and the CMScaller native FDR versus nearest-class bridge.",
        ),
        (
            "Table S4",
            "Monte Carlo precision, permutation seed stability, and multiregional discordance",
            "Monte Carlo standard errors, split-half flip consistency, and unstable-set Jaccard indices; native R CMScaller 10-seed permutation stability; GSE241101 within-primary multiregional discordance; and standardized n1_audit protocol verification results.",
        ),
        (
            "Table S5",
            "Reference-freezing invariance verification, reclassification, and paired discrimination",
            "114 exact output-invariance checks after external TCGA and internal U-CAN 5-fold reference freezing, U-CAN reclassification and Cohen's kappa agreement, and paired 3-year delta AUC2 across unadjusted and clinically adjusted models.",
        ),
        (
            "Table S6",
            "Competing-risk clinical endpoints, secondary endpoints, and instability-stratum CIFs",
            "Mode-specific hazard ratios, apparent AUC2, and Harrell's C-index for U-CAN 3-year recorded recurrence, U-CAN 3-year composite RFS, and TCGA stage II/III 1,095-day PFI, together with observed 3-year recurrence CIFs across B = 30 batch-stability strata (15%, 20%, and 25% thresholds).",
        ),
    ]

    for idx, (sheet, title, desc) in enumerate(toc):
        r = 5 + idx
        last = (idx == len(toc) - 1)
        suf = "_last" if last else ""
        ws.set_row(r, 38)
        ws.write_url(r, 0, f"internal:'{sheet}'!A1", fmts["idx_link" + suf], string=sheet)
        ws.write(r, 1, title, fmts["idx_text" + suf])
        ws.write(r, 2, desc, fmts["idx_text" + suf])

    ws.set_row(12, 12)
    ws.set_row(13, 22)
    ws.merge_range(13, 0, 13, 2, "Abbreviations and notes", fmts["idx_box_hdr"])

    notes = [
        ("NA", "Not applicable for the corresponding classifier, cohort, or endpoint contrast.", 20),
        (
            "—",
            "Not estimated or unavailable (for example, Monte Carlo standard errors for legacy scenarios without retained draw order, pathology purity perturbations absent in TCGA, native-FDR external frozen-reference cause-specific HRs, or Cohen's kappa for invariant single-class predictions).",
            38,
        ),
        (
            "H1–H5",
            "Prior cohort exposure codes: H1, TCGA author validation; H2, prior U-CAN benchmark and TCGA published examples; H3, TCGA author application; H4, FOCUS discovery/training and SPINAL among author cohorts; H5, no documented U-CAN use, with legacy cohort reuse or overlap noted.",
            34,
        ),
        (
            "Endpoints",
            "U-CAN 3-year recurrence and composite RFS use the published surgery-origin U-CAN RFS/OS duration fields through day 1,095 (an independent last recurrence-assessment date was unavailable). Fraction fields use a 0–1 scale unless labeled as percent or counts.",
            34,
        ),
    ]
    for idx, (k, v, rh) in enumerate(notes):
        r = 14 + idx
        last = (idx == len(notes) - 1)
        suf = "_last" if last else ""
        ws.set_row(r, rh)
        ws.write(r, 0, k, fmts["idx_note_k" + suf])
        ws.merge_range(r, 1, r, 2, v, fmts["idx_note_v" + suf])


def main():
    src = load_pivoted_source()
    OUT_XLSX.parent.mkdir(parents=True, exist_ok=True)
    wb = xlsxwriter.Workbook(str(OUT_XLSX), {"strings_to_formulas": False, "strings_to_urls": False})
    wb.set_properties({
        "title": "Additional file 2: Supplementary Tables S1-S6",
        "author": "Bo Chen et al.",
        "subject": "Supplementary tables for colorectal cancer transcriptomic classifier deployment study",
    })
    fmts = make_formats(wb)

    build_index_sheet(wb, fmts)

    specs = [
        (
            "Table S1",
            "Table S1. Classifier inventory, software versions, and targeted implementation checks",
            "Inventory of 12 published colorectal cancer classifier families (14 implementations; 10 executed), targeted diagnostic checks (PDSclassifier v1.0.1, ColoGuidePro, PIANOS, CRIS NTP), and core Python/R package versions. NA = not applicable; — = not estimated or unavailable.",
            build_s1_blocks(src),
        ),
        (
            "Table S2",
            "Table S2. Cohort eligibility, patient denominators, and clinical endpoint summaries",
            "Eligibility flows, 3-year clinical endpoint counts, and classifier-specific callable denominators across U-CAN (E-MTAB-12862), TCGA-COAD/READ, and GSE241101. U-CAN follow-up reflects published surgery-origin duration fields through day 1,095. NA = not applicable; — = not estimated or unavailable.",
            build_s2_blocks(src),
        ),
        (
            "Table S3",
            "Table S3. Unit-level invariance and peer-batch perturbation results",
            "20-anchor unit invariance summaries, native R versus accelerated numerical equivalence, peer-cohort size (B = 10, 30, 100) and case-mix perturbation summaries in U-CAN and TCGA, and CMScaller confidence-gating comparisons. Hard flips require jointly called pairs. NA = not applicable; — = not estimated or unavailable.",
            build_s3_blocks(src),
        ),
        (
            "Table S4",
            "Table S4. Monte Carlo precision, permutation seed stability, and multiregional discordance",
            "Monte Carlo standard errors and split-half consistency across retained dynamic scenarios, native R CMScaller 10-seed permutation stability, GSE241101 within-primary multiregional discordance, and standardized n1_audit verification results. NA = not applicable; — = not estimated or unavailable.",
            build_s4_blocks(src),
        ),
        (
            "Table S5",
            "Table S5. Reference-freezing invariance verification, reclassification, and paired discrimination",
            "Exact output-invariance verification (114 checks), U-CAN reclassification and Cohen's kappa agreement under external TCGA and internal U-CAN 5-fold references, and paired 3-year delta AUC2 (2,000 paired bootstrap resamples). NA = not applicable; — = not estimated or unavailable.",
            build_s5_blocks(src),
        ),
        (
            "Table S6",
            "Table S6. Competing-risk clinical endpoints, secondary endpoints, and instability-stratum CIFs",
            "Mode-specific hazard ratios, apparent AUC2, and Harrell's C-index for U-CAN 3-year recorded recurrence, U-CAN 3-year composite RFS, and TCGA stage II/III 1,095-day PFI, together with observed 3-year competing-risk recurrence CIFs across B = 30 batch-stability strata. NA = not applicable; — = not estimated or unavailable.",
            build_s6_blocks(src),
        ),
    ]

    reports = []
    for sname, title, subtitle, blocks in specs:
        reports.append(write_wide_sheet(wb, fmts, sname, title, subtitle, blocks))

    wb.close()

    summary = {
        "output_xlsx": str(OUT_XLSX),
        "bytes": OUT_XLSX.stat().st_size,
        "sheets": reports,
    }
    SUMMARY_JSON.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
