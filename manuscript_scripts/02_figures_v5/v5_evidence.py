import os
"""Descriptive expansions checked against the manuscript freeze before plotting."""
from functools import lru_cache
import json
import re

import numpy as np
import pandas as pd

from source_paths import ROOT, PROJECT, P1, WORK, PATCH, FINAL
from pub_style_v5 import data, sub, one

PROG = ("PIANOS", "ColoGuideEx", "ColoGuidePro")
PATIENT_MODELS = (*PROG, "CMScaller native FDR", "CRIS NTP exclude NOXO1", "3-GPS")
CASES = {
    "random": ("random", None),
    "purity_low_vs_high": ("purity_low", "purity_high"),
    "pure_mss_vs_msi_40": ("msi_pure_mss", "msi_enriched_40"),
}
GROUPS = ("frequent_class_flip", "stable_high", "stable_low")
VOTE_LIMIT = {"PIANOS": 18, "ColoGuideEx": 5, "ColoGuidePro": 3, "3-GPS": 2}
ANCHOR_NAMES = {"PIANOS": "A01", "ColoGuideEx": "A09", "3-GPS": "A01"}
HORIZON = 1095
REF_TCGA=os.environ.get("CRC_AUDIT_REF_TCGA","TCGA")
REF_UCAN_CV=os.environ.get("CRC_AUDIT_REF_CV","UCAN_5fold")
RFS_MODES=("original",REF_UCAN_CV,REF_TCGA)
RFS_MODELS=(*PROG,"CMScaller","CMScaller native FDR")


def table(path, **kwargs):
    return pd.read_csv(path, encoding="utf-8-sig", sep="\t" if path.suffix in (".tsv",".xls") else ",", **kwargs)


def same(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-13, equal_nan=True)


@lru_cache(maxsize=None)
def marginal_rfs_auc():
    """Use per-mode callable cohorts and independently verify the frozen source rows."""
    f=data("S4")
    base=sub(f,record_set="clinical_original_scope",cohort="UCAN",endpoint="rfs",adjusted=True,
             mode=RFS_MODES)
    native=sub(f,record_set="native_reference_marginal",endpoint="rfs",adjusted=True)
    archived_modes=dict(zip(RFS_MODES,("original_native_batch","UCAN_crossfit_literal_N1_BH_equals_p",
                                      "TCGA_ref_literal_N1_BH_equals_p")))
    assert len(native)==5
    pds=sub(base,model="PDSclassifier")
    assert len(pds)==3 and pds.source_marginal_apparent_auc2.isna().all()
    sources={}
    results=[]
    for model in RFS_MODELS:
        key="CMScaller nearest" if model=="CMScaller" else model
        ref=sub(data("T2"),model=key).set_index("reference",verify_integrity=True)
        for mode in RFS_MODES:
            if model=="CMScaller native FDR":
                row=one(native,mode=archived_modes[mode])
                n=int(row.n_clinical)
            else:
                row=one(base,model=model,mode=mode)
                n=int(row.n)
            source=row.source_file
            if source not in sources:
                sources[source]=table(PROJECT/source)
            raw=sources[source].iloc[int(row.source_row_or_key.split(":")[1])-1]
            assert raw.adjusted and raw.endpoint=="rfs" and raw["mode"]==row["mode"]
            expected_n=ref.original_called.iloc[0] if mode=="original" else ref.at[mode,"target_called"]
            same(n,expected_n)
            same(n,raw.n_clinical if model=="CMScaller native FDR" else raw.n)
            same(row.source_marginal_apparent_auc2,raw.auc_3y)
            assert np.isfinite(row.source_marginal_apparent_auc2)
            results.append((model,mode,n,float(row.source_marginal_apparent_auc2),row.record_id,source,row.source_row_or_key))
    rows=pd.DataFrame(results,columns=["model","mode","n","auc2","frozen_row","source_file","source_row"])
    assert len(rows)==15 and not rows.duplicated(["model","mode"]).any()
    np.testing.assert_array_equal(sub(rows,model="CMScaller native FDR").n,[602,601,578])
    return rows


@lru_cache(maxsize=None)
def design():
    return table(WORK/"UCAN_design.csv").set_index("patient", verify_integrity=True)


@lru_cache(maxsize=None)
def clinical():
    meta = design()
    raw = pd.read_excel(PROJECT/"data_manifest/raw/ucan_clinical_table_01.xlsx", header=2)
    raw = raw.set_index("Sample ID", verify_integrity=True)
    hist = table(PROJECT/"results/phase1a/ucan_eligibility_and_3yr_audit.csv")
    full = one(hist,layer="full_cohort",metric="TPM_key_intersection").value
    stage = one(hist,layer="all_II_III",metric="TPM_key_intersection").value
    biopsy = one(hist,layer="all_II_III",metric="enumeration",field="Tumour Specimen Type",note="Biopsy").value
    surgery = one(hist,layer="all_II_III",metric="enumeration",field="Tumour Specimen Type",note="Surgery").value
    stage_mask = raw["Tumour Stage"].isin(["Stage II", "Stage III"])
    stage_rows = raw.loc[stage_mask]
    strict = stage_mask & raw["Tumour Specimen Type"].eq("Surgery") & raw["Tumour resection surgery"].eq("Yes")
    strict &= raw["Pre-Treated"].eq("Untreated") & raw["Pre-Treated Type"].eq("Not_Applicable")
    assert (len(raw),len(stage_rows),int(stage_rows["Tumour Specimen Type"].eq("Biopsy").sum()),
            int(stage_rows["Tumour Specimen Type"].eq("Surgery").sum())) == tuple(map(int,(full,stage,biopsy,surgery)))
    assert set(raw.index[strict]) == set(meta.index)
    raw = raw.loc[meta.index]
    time = raw["Recurrence free survival days"].astype(float)
    assert time.notna().all() and raw["Overall survival days"].notna().all()
    assert raw.Recurrence.isin(["Yes","No"]).all() and raw["Vital Status"].isin(["Alive","Dead"]).all()
    rec = raw.Recurrence.eq("Yes") & time.le(HORIZON)
    death = raw.Recurrence.eq("No") & raw["Vital Status"].eq("Dead") & time.le(HORIZON)
    event = np.select([rec,death],[1,2],default=0)
    assert not ((event==0) & time.lt(HORIZON)).any()
    result=meta.assign(day=time.clip(upper=HORIZON),event=event)
    den=sub(data("S1"),record_set="patient_denominator")
    for name in ("II+III","II","III"):
        z=result if name=="II+III" else sub(result,stage=name)
        q=one(den,cohort="UCAN",stratum=name)
        same([len(z),*(z.event.eq(i).sum() for i in (1,2,0))],
             [q.n,q.recorded_recurrence,q.death_without_recorded_recurrence,q.no_recorded_event_at_horizon])
    return result,tuple(map(int,(full,stage,biopsy,surgery)))


@lru_cache(maxsize=None)
def anchors():
    exact=table(P1/"results/step1_invariance_case_details.csv")
    frozen=sub(data("1"),record_set="anchor_unit_invariance")
    key=["model","anchor","peer_n","scenario","input_set"]
    fields=["score_ref","score_test","class_flip","status_changed","jointly_classified"]
    pd.testing.assert_frame_equal(exact.set_index(key)[fields].sort_index(),
        frozen.assign(peer_n=frozen.peer_n.astype(int)).set_index(key)[fields].sort_index(),check_dtype=False)
    chosen={}
    for model,anchor in ANCHOR_NAMES.items():
        z=sub(exact,model=model,anchor=anchor,input_set="UCAN")
        random=sub(z,scenario="random").sort_values("peer_n")
        assert random.peer_n.tolist()==[10,30,100] and random.reference.eq("singleton").all()
        same(random.score_ref.values,[random.score_ref.iloc[0]]*3)
        extra=pd.DataFrame([one(z,peer_n=10,scenario=c) for c in ("shift_+2","spread_x2")])
        same(extra.score_ref.values,[random.score_test.iloc[0]]*2)
        rows=pd.concat([random,extra])
        complete=rows.score_test.notna()
        same(rows.loc[complete,"score_test"].ge(VOTE_LIMIT[model]).astype(int),rows.loc[complete,"label_test"].astype(int))
        chosen[model]=np.r_[random.score_ref.iloc[0],rows.score_test]
    assert np.ptp(chosen["3-GPS"])==0 and np.isnan(chosen["ColoGuideEx"][0])
    return exact,chosen


def ratio(num, den):
    return np.divide(num,den,out=np.full(len(den),np.nan),where=den>0)


def compare_draws(a,b):
    used=(a>=-1)&(b>=-1)
    joint=(a>=0)&(b>=0)
    flip=joint&(a!=b)
    state=used&((a>=0)!=(b>=0))
    return pd.DataFrame(dict(reps=used.sum(0),evaluable_class_pairs=joint.sum(0),
                             class_flips=flip.sum(0),status_changes=state.sum(0),
                             any_disagreement=(flip|state).sum(0)),index=design().index)


@lru_cache(maxsize=None)
def patient_rates():
    dt=table(P1/"results/step2_batch_flip_patient_detail.csv.gz")
    dt=sub(dt,cohort="UCAN",model=PATIENT_MODELS,batch_size=30,scenario=tuple(CASES))
    old={"CMScaller native FDR": (PATCH/"logs/task3_UCAN_B30_{}_100.npz",
                                  WORK/"UCAN_CMScaller_native_baseline.csv"),
         "CRIS NTP exclude NOXO1": (PATCH/"logs/task4b_native_UCAN_{}_200.npz",
                                   PATCH/"logs/task4b_cris_ucan_full_native.csv")}
    frozen=data("2")
    result={}
    for model in PATIENT_MODELS:
        if model in old:
            pattern,path=old[model]
            calls=table(path,index_col=0).loc[design().index]
            if model.startswith("CMS"):
                baseline=calls.prediction.map({f"CMS{i}": i-1 for i in range(1,5)})
            else:
                baseline=calls["predict.label2"].where(calls["BH.FDR"].lt(.2)).str.extract(r"([A-E])$")[0]
                baseline=baseline.map(dict(zip("ABCDE",range(5))))
            baseline=baseline.fillna(-1).to_numpy(int)
        for name,(left,right) in CASES.items():
            if model in old:
                with np.load(str(pattern).format(left),allow_pickle=False) as archive:
                    a=archive["calls"]
                if right is None:
                    b=baseline
                else:
                    with np.load(str(pattern).format(right),allow_pickle=False) as archive:
                        b=archive["calls"]
                    assert a.shape==b.shape
                assert a.shape==(100 if model.startswith("CMS") else 200,len(design()))
                q=compare_draws(a,b)
            else:
                q=sub(dt,model=model,scenario=name).set_index("patient",verify_integrity=True)
            assert not q.empty and q.index.isin(design().index).all()
            f=sub(frozen,cohort="UCAN",model=model,batch_size=30,scenario=name)
            if model.startswith("CRIS"):
                f=sub(f,output_mode="author_BH_FDR_lt_0.2")
            assert len(f)==1
            f=f.iloc[0]
            joint=ratio(q.class_flips,q.evaluable_class_pairs)
            hard=ratio(q.class_flips,q.reps)
            states=ratio(q.status_changes,q.reps)
            combined=ratio(q.any_disagreement,q.reps)
            same([len(q),np.nanmean(joint),np.nanmean(states),np.nanmean(combined)],
                 [f.scheduled_patients,f.class_flip,f.unclassified_transition,f.any_disagreement])
            valid=q.reps.gt(0)
            same((hard[valid]>=.2).mean(),f.unstable_ge20)
            if model.startswith("CMS"):
                same((combined[valid]>=.2).mean(),f.ge20_combined)
            result[(model,name)]=q.assign(fraction=hard)
    return result


def margins(counts):
    return {str(int(i)):int(n) for i,n in counts.items() if n}


@lru_cache(maxsize=None)
def flows():
    frozen=data("T2")
    paired=table(FINAL/"FINAL_REFERENCE_PAIR_IDS.tsv")
    result={}
    for model in ("CMScaller native FDR","PIANOS","ColoGuideEx"):
        z=sub(paired,model=model,reference=REF_TCGA).set_index("patient",verify_integrity=True)
        assert z.index.isin(design().index).all()
        q=one(frozen,model=model,reference=REF_TCGA)
        labels=[0,1,2,3,-1] if model.startswith("CMS") else [0,1]
        a=z.original_label.fillna(-1).astype(int)
        b=z.frozen_label.fillna(-1).astype(int)
        joint=a.ge(0)&b.ge(0)
        assert joint.eq(z.both_called).all() and a.isin(labels).all() and b.isin(labels).all()
        counts=pd.crosstab(a,b).reindex(index=labels,columns=labels,fill_value=0)
        assert margins(counts.sum(axis=1))==json.loads(q.original_label_counts)
        assert margins(counts.sum(axis=0))==json.loads(q.target_label_counts)
        same([len(z),joint.sum(),(a.ge(0)&b.lt(0)).sum(),(a.lt(0)&b.ge(0)).sum(),(a.lt(0)&b.lt(0)).sum(),
              (joint&a.ne(b)).sum()],
             [q.eligible_n,q.joint_called,q.original_only,q.target_only,q.both_uncalled,q.reclassified_joint])
        expected=q.reclassification_counts
        if isinstance(expected,str):
            grid={f"{i}->{j}":int(counts.loc[i,j]) for i in labels for j in labels if counts.loc[i,j]}
            cleaned={k:v for k,v in json.loads(expected).items() if v}
            assert grid==cleaned, (model,grid,cleaned)
        result[model]=(counts,q)
    return result


def wilson(y,n):
    z=1.959963984540054
    p=y/n
    midpoint=(p+z*z/(2*n))/(1+z*z/n)
    radius=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return np.clip(midpoint-radius,0,1),np.clip(midpoint+radius,0,1)


def aj(rows):
    at_time=rows.groupby("day").event.value_counts().unstack(fill_value=0).reindex(columns=[0,1,2],fill_value=0)
    t=at_time.index.to_numpy()
    counts=at_time.to_numpy()
    at_risk=len(rows)-np.r_[0,counts.sum(axis=1).cumsum()[:-1]]
    survival=np.cumprod(1-(counts[:,1]+counts[:,2])/at_risk)
    previous=np.r_[1,survival[:-1]]
    rec=np.cumsum(previous*counts[:,1]/at_risk)
    death=np.cumsum(previous*counts[:,2]/at_risk)
    # Every patient is observed through an event or the horizon in these published fields.
    assert counts[t<HORIZON,0].sum()==0
    cum=counts[:,1].cumsum()
    same(rec,cum/len(rows))
    low,high=wilson(np.r_[0,cum],len(rows))
    return np.r_[0,t],np.r_[0,rec],np.r_[0,death],low,high


@lru_cache(maxsize=None)
def follow_up():
    c,_=clinical()
    frozen=data("4")
    result={}
    for model in PROG:
        a=patient_rates()[model,"random"]
        original=table(WORK/f"UCAN_{model}_original_calls.csv").set_index("patient",verify_integrity=True)
        assert set(a.index)==set(original.index)
        rows=c.loc[a.index].join(a[["class_flips","reps","original_label","fraction"]]).join(original[["score","label"]])
        assert rows.reps.eq(200).all() and rows.score.notna().all()
        assert rows.label.eq(rows.original_label).all() and rows.label.eq(rows.score.ge(VOTE_LIMIT[model])).all()
        rows["group"]=np.select([rows.fraction.ge(.2),rows.label.eq(1)],GROUPS[:2],default=GROUPS[2])
        curves={}
        for group in GROUPS:
            z=sub(rows,group=group)
            q=one(frozen,model=model,group=group)
            curve=aj(z)
            same([len(z),*(z.event.eq(i).sum() for i in (1,2,0)),curve[1][-1],curve[3][-1],curve[4][-1]],
                 [q.n,q.recorded_recurrences,q.competing_deaths,q.no_recorded_event,q.cif_1095,q.lo95_wilson,q.hi95_wilson])
            directions=z.groupby("label").class_flips.sum()
            same([directions.get(1,0),directions.get(0,0)],[q.high_to_low_repeats,q.low_to_high_repeats])
            curves[group]=curve
        result[model]=(rows,curves,aj(rows))
    return result


@lru_cache(maxsize=None)
def regions():
    q=sub(data("5"),record_set="same_primary_regional_audit")
    old=table(P1/"results/step4_multiregion_patient_details.csv")
    pairs=table(WORK/"GSE241101_first_region_pairs.csv")
    native=table(WORK/"CRIS_author_GEO_full/GSE241101_prediction_result.xls").set_index("sample.names")
    series=native["predict.label2"].where(native["BH.FDR"].lt(.2))
    a,b=(pairs[column].map(series) for column in ("first","second"))
    native_flags=pairs[["patient"]].assign(jointly_evaluable=a.notna()&b.notna(),
        category_disagreement=a.notna()&b.notna()&a.ne(b),unclassified_transition=a.notna()!=b.notna())
    native_flags=native_flags.groupby("patient",as_index=False).max()
    native_flags["model"]="CRIS NTP native BH FDR <0.2"
    matrix={}
    for r in q.itertuples(index=False):
        x=sub(pd.concat([old,native_flags],ignore_index=True),model=r.model).set_index("patient",verify_integrity=True)
        assert len(x)==r.patients and set(x.index)==set(pairs.patient)
        joint, hard, state=(x[c] for c in ("jointly_evaluable","category_disagreement","unclassified_transition"))
        none=~(joint|state)
        assert (hard&state).sum()==r.hard_and_status_same_different_pairs==0
        same([joint.sum(),hard.sum(),state.sum(),none.sum(),(hard|state).sum()],
             [r.jointly_called_patients,r.hard_disagreement_patients,r.one_region_called_status_patients,
              r.all_selected_pairs_both_NA_patients,r.any_disagreement_patients])
        matrix[r.model]=pd.Series(np.select([hard,state,none],[1,2,3],default=0),index=x.index)
    return pd.DataFrame(matrix).T


@lru_cache(maxsize=None)
def seeds():
    anchors=table(FINAL/"CMScaller_SEED_PROBE_ANCHORS.tsv")
    archived=table(FINAL/"CMScaller_NATIVE_SEED_COMPARISON.tsv")
    frozen=sub(data("S3"),record_set="seed_comparison")
    q=one(data("S3"),record_set="seed_probe_summary")
    fdr=anchors.pivot(index="seed",columns="anchor",values="FDR")
    label=anchors.pivot(index="seed",columns="anchor",values="prediction")
    assert fdr.shape==(q.seed_runs,q.anchors) and fdr.notna().all().all()
    base=label.iloc[0]
    for z in archived.itertuples(index=False):
        assert z.reference_seed==label.index[0]
        y=label.loc[z.seed]
        valid=y.notna()&base.notna()
        obs=[int(valid.sum()),int((valid&base.ne(y)).sum()),int(y.notna().ne(base.notna()).sum())]
        same(obs,[z.joint_calls,z.hard_changes,z.state_changes])
        r=one(frozen,seed=z.seed)
        same(obs,[r.joint_calls,r.hard_changes,r.state_changes])
    same([archived.hard_changes.sum(),archived.joint_calls.sum(),archived.state_changes.sum(),archived.anchors.sum()],
         [q.hard_changes,q.joint_calls,q.state_changes,q.state_pairs])
    change=fdr.sub(fdr.iloc[0]).abs()
    note=(FINAL/"FINAL_FREEZE_QC_REPORT.md").read_text(encoding="utf-8")
    expected=re.search(r"(?:max[^0-9]+|difference[^0-9]+)([0-9.]+)",note,re.I)[1]
    assert f"{change.max().max():.4f}"==expected
    return change,q


def verify():
    c,up=clinical()
    a,_=anchors()
    p=patient_rates()
    f=flows()
    cv=follow_up()
    z=regions()
    s,q=seeds()
    r=f["CMScaller native FDR"][1]
    return (
        f"PASS Fig 1a: U-CAN {up[0]} to {up[1]} stage II/III to {up[3]} surgical specimens to {len(c)} eligible; "
        f"{up[2]} biopsies; all stage × event counts match freeze.\n"
        f"PASS Fig 1c/d: all {len(a)} frozen anchor records match scores and state/call flags; three trajectories validated.\n"
        f"PASS Fig 2c/d/e: {len(p)} verified patient profiles (U-CAN B=30); means/denominators/threshold fractions match freeze.\n"
        f"PASS Fig 3a: {len(f)} transition matrices; CMS n={r.eligible_n}, joint={r.joint_called}, reclassified="
        f"{r.reclassified_joint}, original-only/frozen-only/both-NA={r.original_only}/{r.target_only}/{r.both_uncalled}.\n"
        f"PASS Fig 4a/b/d: {sum(len(v[1]) for v in cv.values())} CIF strata match endpoint counts, day-1095 "
        "AJ values, Wilson limits and flip directions. Baseline scores yield the frozen labels.\n"
        f"PASS Fig 5a: {z.shape[0]} branches × {z.shape[1]} patients, all five denominator/state counts agree in each branch.\n"
        f"PASS Fig S3b: {s.size} seed × anchor observations; {int(q.hard_changes)}/{int(q.joint_calls)} hard, "
        f"{int(q.state_changes)}/{int(q.state_pairs)} state; reference-relative maximum {s.max().max():.4f}.\n"
    )


if __name__ == "__main__":
    result=verify()
    (ROOT/"logs/v5_consistency_assertions.log").write_text(result,encoding="utf-8")
    print(result,end="")
