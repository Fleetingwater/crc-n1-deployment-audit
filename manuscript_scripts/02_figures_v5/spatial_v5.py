"""Audit GSE241101 pair keys and expand frozen regional predictions."""
from functools import lru_cache

import numpy as np
import pandas as pd

from v5_evidence import ROOT, P1, WORK, data, one, regions, same, table

CMS="CMScaller native FDR"
CMS_LABELS=("CMS1","CMS2","CMS3","CMS4","NA")
PROGNOSTIC=("PIANOS","ColoGuideEx","ColoGuidePro","3-GPS","Chen 16-GP")
PIANOS_PAIRS=(P1/"results/GSE241101_PIANOS_original_calls.csv",WORK/"GSE241101_PIANOS_original_calls.csv")


def pair_table():
    keys=table(WORK/"GSE241101_first_region_pairs.csv")
    design=table(WORK/"GSE241101_design.csv",index_col=0)
    assert design.index.is_unique and len(design)==286 and len(keys)==98
    assert keys.patient.nunique()==96 and not keys.duplicated(["patient","tumor"]).any()
    assert keys.patient.value_counts().value_counts().to_dict()=={1:94,2:2}
    assert keys["first"].ne(keys["second"]).all()
    for field in ("first","second"):
        q=design.loc[keys[field]]
        np.testing.assert_array_equal(q.patient.to_numpy(),keys.patient.to_numpy())
        np.testing.assert_array_equal(q.tumor_within_patient.to_numpy(),keys.tumor.to_numpy())
    return keys,design


def tally(keys,calls,categories):
    left=keys["first"].map(calls).fillna("NA")
    right=keys["second"].map(calls).fillna("NA")
    matrix=pd.crosstab(left,right).reindex(index=categories,columns=categories,fill_value=0)
    assert matrix.to_numpy().sum()==len(keys)
    same(matrix.sum(1),left.value_counts().reindex(categories,fill_value=0))
    same(matrix.sum(0),right.value_counts().reindex(categories,fill_value=0))
    return matrix,left,right


def verified_status(keys,left,right,expected):
    both=left.ne("NA")&right.ne("NA")
    hard=both&left.ne(right)
    state=left.eq("NA")!=right.eq("NA")
    none=left.eq("NA")&right.eq("NA")
    flags=pd.DataFrame({"patient":keys.patient,"hard":hard,"state":state,"both":both,"none":none})
    by=flags.groupby("patient").agg({"hard":"any","state":"any","both":"any","none":"all"})
    actual=pd.Series(np.select([by.hard,by.state,by.none],[1,2,3],default=0),index=by.index)
    assert actual.eq(expected.loc[actual.index]).all()
    return by


@lru_cache(maxsize=None)
def spatial():
    reg=regions()
    key,design=pair_table()
    any_=reg.isin([1,2]).astype(int)
    as_array=any_.to_numpy()
    numer=as_array@as_array.T
    marginal=as_array.sum(1)
    denom=marginal[:,None]+marginal[None,:]-numer
    assert np.all(denom>0)
    jaccard=numer/denom
    assert np.array_equal(jaccard,jaccard.T) and np.all(np.diag(jaccard)==1)
    for i,model in enumerate(reg.index):
        frozen=one(data("5"),model=model,record_set="same_primary_regional_audit")
        assert numer[i,i]==frozen.any_disagreement_patients
        for j,other in enumerate(reg.index[:i]):
            a=set(any_.columns[any_.loc[model].eq(1)])
            b=set(any_.columns[any_.loc[other].eq(1)])
            assert (len(a&b),len(a|b))==(numer[i,j],denom[i,j])
    cms_path=WORK/"GSE241101_CMScaller_native_baseline.csv"
    cms=table(cms_path,index_col=0)
    assert cms.index.is_unique and set(cms.index)==set(design.index)
    assert cms.prediction.dropna().isin(CMS_LABELS).all()
    calls=cms.prediction.where(cms.prediction.isin(CMS_LABELS[:4]))
    matrix,left,right=tally(key,calls,CMS_LABELS)
    by=verified_status(key,left,right,reg.loc[CMS])
    cms_row=one(data("5"),model=CMS,record_set="same_primary_regional_audit")
    same([by.hard.sum(),by.state.sum(),by.none.sum(),by.both.sum(),calls.notna().sum()],
         [cms_row.hard_disagreement_patients,cms_row.one_region_called_status_patients,
          cms_row.all_selected_pairs_both_NA_patients,cms_row.jointly_called_patients,cms_row.regional_called])
    pii=reg.loc["PIANOS"].value_counts().reindex(range(4),fill_value=0)
    pianos_matrix=None
    for path in PIANOS_PAIRS:
        if path.exists():
            source=table(path)
            key_name=next((k for k in ("region","sample","patient") if k in source),None)
            if key_name is None or "label" not in source or len(source)!=len(design):
                continue
            if not set(source[key_name])==set(design.index):
                continue
            y=source.set_index(key_name,verify_integrity=True).label
            assert y.isin([0,1]).all()
            pianos_matrix,left,right=tally(key,y.map({0:"Low",1:"High"}),("Low","High"))
            verified_status(key,left,right,reg.loc["PIANOS"])
            break
    pianos_row=one(data("5"),model="PIANOS",record_set="same_primary_regional_audit")
    same(pii.to_numpy(),[pianos_row.patients-pianos_row.any_disagreement_patients-pianos_row.all_selected_pairs_both_NA_patients,
                         pianos_row.hard_disagreement_patients,pianos_row.one_region_called_status_patients,
                         pianos_row.all_selected_pairs_both_NA_patients])
    return reg, pd.DataFrame(jaccard,index=reg.index,columns=reg.index), matrix, pianos_matrix, pii


def source_log():
    reg,jaccard,cms,pianos,status=spatial()
    details=P1/"results/step4_multiregion_patient_details.csv"
    names=", ".join(table(details,nrows=0).columns.tolist())
    lines=[
        f"{details.relative_to(ROOT.parent).as_posix()}: {names}",
        f"Fig 5c: {reg.shape[0]} frozen branches × {reg.shape[1]} distinct patients; Any change = hard discordance OR one-region NA.",
        "Each intersection and union was checked both by matrix multiplication and independent patient-set operations.",
        "98 keys in GSE241101_first_region_pairs.csv cover 96 patients. Two patients have two primaries each.",
        "Both region IDs in every key match the same patient and primary tumor in GSE241101_design.csv.",
        "Fig 5d CMS: GSE241101_CMScaller_native_baseline.csv, 286 region IDs and prediction column; kept Region 1 → Region 2 ordering.",
        "All five CMS patient state/marginal totals matched frozen Fig 5 and all 98 tumor pairs entered the matrix.",
        cms.to_string(),
    ]
    if pianos is None:
        lines += [
            "Fig 5d PIANOS: region-level Low/High calls absent from archived prediction files. Archived Phase 1/QC code saved patient flags only.",
            "Fig 5E shows frozen patient-level concordance for five prognostic classifiers. No PIANOS prediction or simulation was rerun.",
            f"PIANOS concordant / hard / one-region NA / both NA: {status.tolist()} across {int(status.sum())} patients.",
        ]
    else:
        lines += ["Fig 5d PIANOS: both region labels and patient-level flags verified.",pianos.to_string()]
    lines += ["Fig 5E: five prognostic tools; no one-region or both-region NA.",
              prognostic_counts().to_string()]
    return "\n".join(lines)+"\n"


@lru_cache(maxsize=None)
def prognostic_counts():
    reg=spatial()[0].loc[list(PROGNOSTIC)]
    assert reg.shape==(5,96) and reg.isin([0,1]).all().all()
    rows=[]
    for model,row in reg.iterrows():
        q=one(data("5"),model=model,record_set="same_primary_regional_audit")
        n=len(row)
        changed=int(row.eq(1).sum())
        assert q.patients==q.jointly_called_patients==n
        assert q.one_region_called_status_patients==q.all_selected_pairs_both_NA_patients==0
        assert q.hard_disagreement_patients==q.any_disagreement_patients==changed
        same(changed/n,q.hard_disagreement)
        rows.append((model,n-changed,changed,n,changed/n))
    return pd.DataFrame(rows,columns=["model","concordant","hard","n","discordance"]).set_index("model")


if __name__=="__main__":
    log=source_log()
    (ROOT/"logs/v5_source_check.log").write_text(log,encoding="utf-8")
    print(log,end="")
