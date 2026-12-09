"""Anchor-preserving tests and patient-level summaries."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

Predictor = Callable[[pd.DataFrame], pd.Series]


@dataclass(frozen=True)
class AuditResult:
    verdict: str | None
    coverage_status: str
    summary: pd.DataFrame
    comparisons: pd.DataFrame
    parameters: dict


def _calls(predict_fn: Predictor, frame: pd.DataFrame) -> pd.Series:
    calls = predict_fn(frame.copy())
    if not isinstance(calls, pd.Series) or not calls.index.is_unique:
        raise ValueError("Predictor must return a Series with one label per unique sample ID.")
    if len(calls) != frame.shape[1] or not frame.columns.isin(calls.index).all():
        raise ValueError("Predictor output IDs must match the input columns exactly.")
    return calls.reindex(frame.columns)


def _comparison(test, anchor, patient, reference, observed):
    if not pd.api.types.is_scalar(reference) or not pd.api.types.is_scalar(observed):
        raise ValueError("Predictor labels must be scalar values or explicit missing values.")
    called_ref, called_test = not pd.isna(reference), not pd.isna(observed)
    both = called_ref and called_test
    flip = bool(reference != observed) if both else None
    state = called_ref != called_test
    return dict(test=test, anchor=anchor, patient=patient, reference_called=called_ref,
                test_called=called_test, hard_flip=flip, status_transition=state,
                any_change=state or bool(flip))


def _summary(comparisons, bootstrap, seed):
    rows = []
    rng = np.random.default_rng(seed)
    for test, block in comparisons.groupby("test", sort=False):
        row = dict(test=test, comparisons=len(block), patients=block.patient.nunique(),
                   jointly_called=int((block.reference_called & block.test_called).sum()),
                   both_uncalled=int((~block.reference_called & ~block.test_called).sum()))
        for field in ["hard_flip", "status_transition", "any_change"]:
            numeric = block[field].astype("Float64")
            values = block.assign(rate=numeric).groupby("patient").rate.mean().dropna()
            row[field + "_events"] = int(numeric.sum())
            row[field + "_patients"] = len(values)
            row[field] = row[field + "_lo95"] = row[field + "_hi95"] = np.nan
            if len(values):
                values = values.to_numpy()
                boot = np.empty(bootstrap)
                for start in range(0,bootstrap,128):
                    stop = min(bootstrap,start+128)
                    index = rng.integers(0,len(values),size=(stop-start,len(values)))
                    boot[start:stop] = values[index].mean(axis=1)
                row[field] = values.mean()
                row[field + "_lo95"], row[field + "_hi95"] = np.quantile(boot,[.025,.975])
        rows.append(row)
    return pd.DataFrame(rows)


def audit(
    expr_df: pd.DataFrame,
    predict_fn: Predictor,
    *,
    anchors: Sequence | None = None,
    peer_count: int | None = None,
    peer_sets: Mapping | None = None,
    groups: pd.Series | None = None,
    patients: pd.Series | None = None,
    composition_repeats: int = 20,
    bootstrap: int = 2000,
    seed: int = 261204,
    feature_probe: str | None = None,
) -> AuditResult:
    """Test an unchanged anchor against cohort, peer values, and column order.

    Expression is a finite numeric gene-by-sample matrix. A sample Series
    uses missing values for explicit no-calls. Group labels and patient IDs
    are indexed by sample ID. Peer-set keys are optional explicit anchor plans.
    """
    if not isinstance(expr_df,pd.DataFrame) or not expr_df.index.is_unique or not expr_df.columns.is_unique:
        raise ValueError("Expression must be a DataFrame with unique gene and sample IDs.")
    if len(expr_df.index) < 1 or len(expr_df.columns) < 3:
        raise ValueError("At least one gene and three samples are required.")
    if expr_df.index.hasnans or expr_df.columns.hasnans:
        raise ValueError("Gene and sample IDs cannot be missing.")
    x = expr_df.astype(float)
    if not np.isfinite(x.to_numpy()).all():
        raise ValueError("Expression must contain finite numeric values.")
    if bootstrap < 1 or composition_repeats < 1:
        raise ValueError("Use at least one bootstrap draw and one composition repeat.")
    rng = np.random.default_rng(seed)
    if anchors is None:
        anchors = list(peer_sets) if peer_sets is not None else list(x.columns[rng.choice(
            x.shape[1],min(20,x.shape[1]),replace=False)])
    else:
        anchors = list(anchors)
    if not anchors or len(set(anchors)) != len(anchors) or not pd.Index(anchors).isin(x.columns).all():
        raise ValueError("Anchors must be unique sample IDs from the input matrix.")
    if feature_probe is not None and feature_probe not in x.index:
        raise ValueError("feature_probe must name a measured gene.")
    patient_ids = _sample_metadata(patients,x.columns,"patients")
    if patient_ids is None:
        patient_ids = pd.Series(x.columns,index=x.columns)
    composition = _sample_metadata(groups,x.columns,"groups")
    if peer_count is None:
        peer_count = min(30,x.shape[1]-1)
    if composition is not None:
        buckets = [bucket.index for _,bucket in composition.groupby(composition,sort=False)]
        if len(buckets)!=2 or min(map(len,buckets))<=peer_count:
            raise ValueError("Composition needs two groups, each with at least peer_count + 1 samples.")
    if peer_count < 2 or (peer_sets is None and peer_count >= x.shape[1]):
        raise ValueError("peer_count must be at least two and smaller than the number of samples.")

    rows = []
    for anchor in anchors:
        if peer_sets is None:
            peers = _draw_peers(x.columns,anchor,peer_count,rng)
        else:
            if anchor not in peer_sets:
                raise ValueError(f"Missing peer set for anchor {anchor!r}.")
            peers = list(peer_sets[anchor])
            if len(peers)<2 or anchor in peers or len(set(peers))!=len(peers) or not pd.Index(peers).isin(x.columns).all():
                raise ValueError(f"Invalid peer set for anchor {anchor!r}.")
        batch = x.loc[:,[anchor,*peers]]
        normal = _calls(predict_fn,batch).at[anchor]
        one = _calls(predict_fn,x.loc[:,[anchor]]).at[anchor]
        patient = patient_ids.at[anchor]
        rows.append(_comparison("singleton_vs_batch",anchor,patient,one,normal))
        shifted = batch.copy()
        shifted.loc[:,peers] = shifted.loc[:,peers] + 2
        scaled = batch.copy()
        center = scaled.loc[:,peers].mean(axis=1)
        scaled.loc[:,peers] = scaled.loc[:,peers].sub(center,axis=0).mul(np.sqrt(2)).add(center,axis=0)
        for test, evaluated in [("peer_shift",shifted),("peer_scale",scaled),
                                 ("column_permutation",batch.iloc[:,::-1])]:
            called = _calls(predict_fn,evaluated).at[anchor]
            rows.append(_comparison(test,anchor,patient,normal,called))
        if feature_probe is not None:
            constant = batch.copy()
            constant.loc[feature_probe,peers] = constant.at[feature_probe,anchor]
            called = _calls(predict_fn,constant).at[anchor]
            rows.append(_comparison("single_feature_constant",anchor,patient,normal,called))
        if composition is not None:
            for _ in range(composition_repeats):
                calls = []
                for pool in buckets:
                    local = _draw_peers(pool,anchor,peer_count,rng)
                    calls.append(_calls(predict_fn,x.loc[:,[anchor,*local]]).at[anchor])
                rows.append(_comparison("composition_drift",anchor,patient,*calls))

    comparisons = pd.DataFrame(rows)
    summary = _summary(comparisons,bootstrap,seed)
    standard = comparisons.test.ne("single_feature_constant")
    incomplete = not (comparisons.loc[standard,"reference_called"] & comparisons.loc[standard,"test_called"]).all()
    if comparisons.loc[standard,"any_change"].any():
        verdict = "FAIL_BATCH_DEPENDENT"
    elif (comparisons.loc[~standard,"reference_called"] & ~comparisons.loc[~standard,"test_called"]).any():
        verdict = "FAIL_SINGLE_FEATURE_FRAGILITY"
    else:
        verdict = None if incomplete else "PASS_TRUE_N1"
    return AuditResult(verdict,"INCOMPLETE_CALL_COVERAGE" if incomplete else "COMPLETE_CALL_COVERAGE",
                       summary,comparisons,dict(anchors=len(anchors),peer_count=peer_count,
                       explicit_peer_sets=peer_sets is not None,composition_repeats=composition_repeats if groups is not None else 0,
                       bootstrap=bootstrap,seed=seed,feature_probe=feature_probe))


def _sample_metadata(series, ids, name):
    if series is None:
        return None
    if not isinstance(series,pd.Series) or not series.index.is_unique:
        raise ValueError(f"{name} must be a Series indexed by unique sample IDs.")
    series = series.reindex(ids)
    if series.isna().any():
        raise ValueError(f"{name} must cover every input sample.")
    return series


def _draw_peers(pool, anchor, n, rng):
    candidates = pool[pool!=anchor]
    return list(candidates[rng.choice(len(candidates),n,replace=False)])
