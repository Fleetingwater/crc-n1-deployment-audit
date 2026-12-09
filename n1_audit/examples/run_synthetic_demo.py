"""Zero-dependency synthetic reviewer demonstration for n1_audit.

Compares a true single-sample (N = 1) within-sample gene-pair classifier
against a cohort-centered peer-dependent classifier (and an optional
single-feature zero-variance probe) on a deterministic synthetic expression
matrix with two simulated case-mix strata.

Run from the repository root:
    python n1_audit/examples/run_synthetic_demo.py

Or from inside n1_audit/:
    python examples/run_synthetic_demo.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

_PKG_ROOT = Path(__file__).resolve().parents[1]
if str(_PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(_PKG_ROOT))

from n1_audit import audit


def make_synthetic_cohort(seed: int = 20261205) -> tuple[pd.DataFrame, pd.Series]:
    """Generate a deterministic 12-gene x 60-sample matrix with two case-mix groups."""
    rng = np.random.default_rng(seed)
    n_genes = 12
    n_per_group = 30
    n_samples = 2 * n_per_group

    genes = [f"GENE_{i:02d}" for i in range(1, n_genes + 1)]
    samples = [f"SYN_{i:03d}" for i in range(1, n_samples + 1)]
    groups = pd.Series(
        ["case_mix_A"] * n_per_group + ["case_mix_B"] * n_per_group,
        index=samples,
        name="group",
    )

    # Simulate realistic log2 expression profiles with a case-mix shift in group B
    base = rng.normal(loc=6.0, scale=1.2, size=(n_genes, n_samples))
    shift = np.zeros((n_genes, n_samples))
    shift[:6, n_per_group:] = 1.6  # elevated pathway block in case_mix_B
    shift[6:, n_per_group:] = -0.8
    expr = pd.DataFrame(base + shift, index=genes, columns=samples)
    return expr, groups


def true_n1_gene_pair_rule(frame: pd.DataFrame) -> pd.Series:
    """True N = 1 rule: fixed within-sample pairwise gene comparisons (no peer statistics)."""
    votes = (
        (frame.loc["GENE_01"] > frame.loc["GENE_07"]).astype(int)
        + (frame.loc["GENE_02"] > frame.loc["GENE_08"]).astype(int)
        + (frame.loc["GENE_03"] > frame.loc["GENE_09"]).astype(int)
    )
    return votes.ge(2).map({True: "High", False: "Low"})


def batch_standardized_rule(frame: pd.DataFrame) -> pd.Series:
    """Peer-dependent rule: standardizes each gene (z-score) across the submitted batch."""
    if frame.shape[1] == 1:
        # Singleton input has zero within-batch variance; fallback returns baseline Low
        return pd.Series("Low", index=frame.columns)
    mean = frame.mean(axis=1)
    std = frame.std(axis=1, ddof=0).replace(0.0, np.nan)
    z = frame.sub(mean, axis=0).div(std, axis=0).fillna(0.0)
    score = z.loc[["GENE_01", "GENE_02", "GENE_03", "GENE_04"]].mean(axis=0)
    return score.ge(0.55).map({True: "High", False: "Low"})


def zero_variance_fragile_rule(frame: pd.DataFrame) -> pd.Series:
    """Single-feature fragile rule: otherwise N = 1, but returns NA if GENE_01 has zero batch variance."""
    if frame.shape[1] > 1 and frame.loc["GENE_01"].nunique() <= 1:
        return pd.Series(pd.NA, index=frame.columns)
    return true_n1_gene_pair_rule(frame)


def format_audit_card(title: str, result) -> str:
    lines = []
    sep = "=" * 78
    lines.append(sep)
    lines.append(f"N1-AUDIT CARD | {title}")
    lines.append(sep)
    lines.append(f"Verdict          : {result.verdict}")
    lines.append(f"Coverage status  : {result.coverage_status}")
    lines.append(
        f"Audit parameters : anchors={result.parameters['anchors']}, "
        f"peer_count={result.parameters['peer_count']}, "
        f"composition_repeats={result.parameters['composition_repeats']}, "
        f"bootstrap={result.parameters['bootstrap']}, "
        f"seed={result.parameters['seed']}"
    )
    lines.append("-" * 78)
    cols = [
        "test",
        "comparisons",
        "jointly_called",
        "hard_flip_events",
        "hard_flip",
        "status_transition_events",
        "any_change",
    ]
    tbl = result.summary[cols].copy()
    tbl["hard_flip"] = tbl["hard_flip"].map(lambda v: "NA" if pd.isna(v) else f"{100.0 * v:5.1f}%")
    tbl["any_change"] = tbl["any_change"].map(lambda v: "NA" if pd.isna(v) else f"{100.0 * v:5.1f}%")
    lines.append(tbl.to_string(index=False))
    lines.append(sep)
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run zero-dependency synthetic n1_audit demo.")
    parser.add_argument("--out", type=Path, help="Optional directory to write JSON/CSV audit cards.")
    parser.add_argument("--bootstrap", type=int, default=400, help="Bootstrap resamples (default: 400).")
    args = parser.parse_args(argv)

    t0 = time.perf_counter()
    expr, groups = make_synthetic_cohort()
    # Select balanced anchors spanning both simulated case-mix strata (6 from A, 6 from B)
    anchors = list(expr.columns[:6]) + list(expr.columns[30:36])

    res_true_n1 = audit(
        expr,
        true_n1_gene_pair_rule,
        anchors=anchors,
        peer_count=10,
        groups=groups,
        composition_repeats=10,
        bootstrap=args.bootstrap,
        seed=261204,
    )
    res_batch_dep = audit(
        expr,
        batch_standardized_rule,
        anchors=anchors,
        peer_count=10,
        groups=groups,
        composition_repeats=10,
        bootstrap=args.bootstrap,
        seed=261204,
    )
    res_fragile = audit(
        expr,
        zero_variance_fragile_rule,
        anchors=anchors,
        peer_count=10,
        bootstrap=args.bootstrap,
        seed=261204,
        feature_probe="GENE_01",
    )

    assert res_true_n1.verdict == "PASS_TRUE_N1", f"Unexpected verdict: {res_true_n1.verdict}"
    assert res_batch_dep.verdict == "FAIL_BATCH_DEPENDENT", f"Unexpected verdict: {res_batch_dep.verdict}"
    assert res_fragile.verdict == "FAIL_SINGLE_FEATURE_FRAGILITY", f"Unexpected verdict: {res_fragile.verdict}"
    batch_tbl = res_batch_dep.summary.set_index("test")
    assert batch_tbl.loc["peer_shift", "hard_flip_events"] > 0, "Expected non-zero peer_shift flips"
    assert batch_tbl.loc["peer_scale", "hard_flip_events"] > 0, "Expected non-zero peer_scale flips"

    print(format_audit_card("1. True N = 1 Fixed Gene-Pair Classifier", res_true_n1))
    print()
    print(format_audit_card("2. Batch-Standardized Peer-Dependent Classifier", res_batch_dep))
    print()
    print(format_audit_card("3. Single-Feature Zero-Variance Fragile Classifier (Probe: GENE_01)", res_fragile))

    elapsed = time.perf_counter() - t0
    print(f"\nSynthetic demonstration completed in {elapsed:.2f} s — all verdict assertions PASSED.")

    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        payload = {
            "elapsed_seconds": round(elapsed, 3),
            "models": {
                "true_n1_gene_pair": {
                    "verdict": res_true_n1.verdict,
                    "coverage_status": res_true_n1.coverage_status,
                    "summary": json.loads(res_true_n1.summary.to_json(orient="records")),
                },
                "batch_centered_peer_dep": {
                    "verdict": res_batch_dep.verdict,
                    "coverage_status": res_batch_dep.coverage_status,
                    "summary": json.loads(res_batch_dep.summary.to_json(orient="records")),
                },
                "zero_variance_fragile": {
                    "verdict": res_fragile.verdict,
                    "coverage_status": res_fragile.coverage_status,
                    "summary": json.loads(res_fragile.summary.to_json(orient="records")),
                },
            },
        }
        (args.out / "synthetic_demo_audit_cards.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
        print(f"Saved JSON audit summary to {args.out / 'synthetic_demo_audit_cards.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
