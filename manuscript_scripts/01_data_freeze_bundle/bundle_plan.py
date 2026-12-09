import os
"""Define the publication bundle as views of the four approved frozen phases."""
from decimal import Decimal
from pathlib import Path
import json
import re

from frozen_sources import *

TABLE1="Table1_classifier_inventory_and_deployment_attributes"
TABLE2="Table2_reference_freezing_and_discrimination_ucan"
MAIN=(
    "fig1_deployment_taxonomy_and_unit_invariance",
    "fig2_peer_batch_and_composition_perturbation",
    "fig3_reference_transportability_and_delta_auc",
    "fig4_ucan_3yr_cif_stability_strata",
    "fig5_multiregion_and_compute_benchmark",
)
SUPP=(
    "figS1_cohort_funnel_and_diagnostic_checks",
    "figS2_tcga_score_drift_and_cms_gating_bridge",
    "figS3_mc_precision_seed_and_threshold_sensitivity",
    "figS4_secondary_endpoints_rfs_and_tcga_pfi",
)
REPORT=f"{QC}/results/FINAL_FREEZE_QC_REPORT.md"
CORE_CASES={"random","purity_low","purity_high","msi_pure_mss","msi_enriched_40","stage_II_80",
            "stage_III_80","purity_low_vs_high","pure_mss_vs_msi_40","stage_II80_vs_III80"}
COMPARISONS={"random","purity_low_vs_high","pure_mss_vs_msi_40","stage_II80_vs_III80"}
MODELAB={
    "Chen_16GP":"Chen 16-GP","CRIS_NTP":"CRIS NTP","CRIS_kTSP":"CRIS k-TSP","iCMS_DQ":"iCMS.SSC",
}
REF_TCGA=os.environ.get("CRC_AUDIT_REF_TCGA","TCGA")
REF_UCAN_CV=os.environ.get("CRC_AUDIT_REF_CV","UCAN_5fold")
REFERENCE={REF_TCGA:"TCGA_reference",REF_UCAN_CV:"UCAN_5fold_reference"}


def metric_value(x,y):
    if x=="" or y=="":
        return x==y
    if NUMBER.fullmatch(x) and NUMBER.fullmatch(y):
        return Decimal(x)==Decimal(y)
    return x==y


def integer_text(x):
    if x and NUMBER.fullmatch(x) and Decimal(x)==Decimal(x).to_integral_value():
        return str(int(Decimal(x)))
    return x


def final_coverage(s):
    return s.table(f"{QC}/results/FINAL_PATIENT_DENOMINATOR_AUDIT.tsv","patient_denominator")


def denominator_index(den):
    return key([z for z in den if z["scope"] in {"eligible","called_only","at_least_one_jointly_called_within_tumor_pair"}
                and z["model"]!="eligibility"],"cohort","model","prediction_mode","scope")


def table1_rows(s,den,mult):
    src=s.table(f"{QC}/results/FINAL_IMPLEMENTATION_EVIDENCE.tsv","implementation_evidence")
    legacy=key(s.table(f"{P1}/results/step1_deployment_taxonomy.csv","published_taxonomy"),"model")
    di=denominator_index(den)
    geo=key(mult,"model")
    rows=[]
    for j,r in enumerate(src,1):
        x=legacy[(r["source_taxonomy_name"],)]
        code=r["implementation_id"]
        name=MODELAB.get(code,code)
        a=di.get(("UCAN",name,"original","eligible"))
        b=di.get(("TCGA",name,"original","eligible"))
        c=geo.get((name,))
        # The CMS implementation is counted once; the main displayed call
        # coverage uses the primary author gate and retains nearest in Fig 1.
        native=[]
        if code=="CMScaller":
            a=di.get(("UCAN","CMScaller native FDR","original","eligible"))
            b=di.get(("TCGA","CMScaller native FDR","original","eligible"))
            c=geo.get(("CMScaller native FDR",))
        if code=="CRIS_NTP":
            cr=geo[("CRIS NTP native BH FDR <0.2",)]
            native=[cr]
        evaluated={
            "PIANOS":"RECONSTRUCTED_FROM_FROZEN_AUTHOR_SOURCE",
            "PDSclassifier":"OBSERVED_CONCENTRATION_IN_TESTED_RELEASE",
            "CRIS_NTP":"AUTHOR_NTP_AND_FDR_WITH_ZERO_VARIANCE_REJECTION",
            "Chen_16GP":"REQUIRED_UCAN_FEATURE_UNAVAILABLE",
            "Guinney_RF":"SOURCE_MIRROR_ONLY",
            "Guinney_SSP":"SOURCE_MIRROR_ONLY",
            "UCAN_CRPS":"RUNTIME_DEPENDENCY_UNAVAILABLE",
            "ReProMSig_II":"PORTABLE_FROZEN_PREDICTION_UNVERIFIED",
        }.get(code,"EVALUATED_ON_FROZEN_INPUT")
        z=cite(r,x,a,b,c,*native)
        z.update(model=name,publication_year=x["development_publication_year"],publication=x["publication"],
                 native_platform=x["native_platform_units"],audit_status=evaluated,
                 ucan_eligible=integer_text(a["eligible_n"]) if a else "",ucan_called=integer_text(a["called_n"]) if a else "",
                 tcga_eligible=integer_text(b["eligible_n"]) if b else "",tcga_called=integer_text(b["called_n"]) if b else "",
                 gse_evaluated_regions=c["regions"] if c else "",gse_called_regions=c["regional_called"] if c else "",
                 gse_jointly_called_patients=c["jointly_called_patients"] if c else "",
                 gse_call_definition=("Original author FDR" if code=="CMScaller" else "Original nearest class" if code=="CRIS_NTP"
                                      else "Frozen audited entry" if c else "Not run"),
                 sensitivity_branch="SENSITIVITY_EXCLUDE_1_CONST_GENE (NOXO1)" if code=="CRIS_NTP" else "",
                 gse_cris_fdr_regions=cr["regional_called"] if code=="CRIS_NTP" else "",
                 gse_cris_fdr_joint_patients=cr["jointly_called_patients"] if code=="CRIS_NTP" else "")
        display=("tool_family_id","publication_year","implementation_id","model","audit_status","executed_status","evaluable_status")
        rows.append({**{k:z[k] for k in IDENTITY},**{k:z[k] for k in display},
                     **{k:v for k,v in z.items() if k not in (*IDENTITY,*display)}})
    return rows


def clinical_base(s):
    out=[]
    for r in s.table(f"{P1}/results/step4_clinical_endpoint_comparison.csv","clinical_original_scope"):
        # Frozen marginal estimates are a different estimand from the final
        # common-patient, raw-score estimand.
        a=transform(r,source_marginal_apparent_auc2=r["auc_3y"],
                    auc_scope="per-mode published evaluated cases; Cox risk mapping")
        del a["auc_3y"]
        out.append(a)
    return out


def fractions(raw,den):
    if not raw or not den:
        return ""
    return json.dumps({label:f"{n}/{den}" for label,n in json.loads(raw).items()},separators=(",",":"))


def table2_rows(s,src,clinical,den,implementations):
    agreement=key(s.table(f"{P1}/results/step3_remediation_comparison.csv","phase1_reference_agreement"),"model","reference")
    native_all=s.table(f"{P1B}/results/task3_cmscaller_native_fdr_remediation_clinical.csv","native_reference_marginal")
    native=key([z for z in native_all if z["endpoint"]=="rec" and z["adjusted"]=="True"],"mode")
    primary=key([z for z in clinical if z["cohort"]=="UCAN" and z["endpoint"]=="rec" and z["adjusted"]=="True"],
                "model","mode")
    di=denominator_index(den)
    exposure=key(implementations,"implementation_id")
    by={}
    for r in src:
        if r["endpoint"]=="rec":
            by.setdefault((r["model"],r["reference"]),{})[r["input_type"]]=r
    table=[]
    for (model,ref),records in by.items():
        base=records.get("B_apparent_clinical_baseline_plus_labels",next(iter(records.values())))
        binary=records.get("A_raw_unadjusted_binary_high_as_1")
        votes=records.get("A_raw_unadjusted_continuous_votes")
        sample=records.get("A_raw_unadjusted_prognostic_score")
        orig_model="CMScaller" if model=="CMScaller nearest" else model
        h0=primary.get((orig_model,"original"))
        h1=primary.get((orig_model,ref))
        d0=di.get(("UCAN",orig_model,"original","eligible"))
        d1=di.get(("UCAN",orig_model,ref,"eligible"))
        if model=="CMScaller native FDR":
            name="TCGA_ref_literal_N1_BH_equals_p" if ref==REF_TCGA else "UCAN_crossfit_literal_N1_BH_equals_p"
            ag=native[(name,)]
            baseline_ag=native[("original_native_batch",)]
        else:
            ag=agreement.get((orig_model,REFERENCE[ref]))
            baseline_ag=None
        family_id={"CMScaller native FDR":"CMScaller","CRIS NTP":"CRIS_NTP"}.get(orig_model,orig_model)
        x=exposure[(family_id,)]
        foot={"PIANOS":"H1","CMScaller":"H2","CRIS_NTP":"H3","PDSclassifier":"H4"}.get(family_id,"H5")
        hr_scope=("per-mode original cohort with documented outcome; see n by mode"
                  if h0 or h1 else "No paired cause-specific HR frozen for this output")
        fields=dict(record_set="reference_discrimination",record_id=f"reference_discrimination:{model}:{ref}",
                    cohort="UCAN",model=model,reference=ref,original_mode="original_batch",target_mode=ref,
                    endpoint="rec",eligible_n=base["eligible"],original_called=base["original_called"],
                    target_called=base["frozen_called"],joint_called=base["joint_called"],both_uncalled=base["both_NA"],
                    original_only=base["original_only"],target_only=base["frozen_only"],
                    original_call_fraction_exact=f"{base['original_called']}/{base['eligible']}",
                    target_call_fraction_exact=f"{base['frozen_called']}/{base['eligible']}",
                    paired_call_coverage=base["joint_fraction"],
                    joint_category_agreement=ag["agreement_among_classified"] if ag else "",
                    cohens_kappa=ag["kappa_among_classified"] if ag else "",
                    original_label_counts=base["original_margin"],target_label_counts=base["frozen_margin"],
                    original_label_proportions_exact=fractions(base["original_margin"],base["eligible"]),
                    target_label_proportions_exact=fractions(base["frozen_margin"],base["eligible"]),
                    original_joint_label_counts=base["joint_original_margin"],
                    target_joint_label_counts=base["joint_frozen_margin"],
                    reclassification_counts=base["transitions_all"],reclassified_joint=base["reclassified_joint"],
                    paired_analysis_n=base["paired_analysis_n"],paired_events=base["paired_events"],
                    clinical_baseline_auc2=base["clinical_baseline_auc2"],
                    clinical_baseline_auc2_lo95=base["clinical_baseline_auc2_lo95"],
                    clinical_baseline_auc2_hi95=base["clinical_baseline_auc2_hi95"],
                    paired_analysis_status=base["status"],raw_auc_status=(sample["status"] if sample else base["status"] if not binary else "Available"),
                    clinical_endpoint_scope=base["interpretation"],
                    source_hr_scope=hr_scope,
                    original_hr_n=h0["n"] if h0 else "",target_hr_n=h1["n"] if h1 else "",
                    history=h0["history"] if h0 else ag.get("history","") if ag else "",
                    historical_exposure_note_id=foot,ucan_tcga_historical_exposure=x["ucan_tcga_exposure"],
                    tcga_historical_exposure=x["tcga_history_status"])
        auc_fields=("original_auc2","frozen_auc2","delta_auc2","delta_lo95","delta_hi95","paired_boot_valid")
        for prefix,obj in [("raw_binary",binary),("raw_votes",votes),("clinical_plus_labels",records.get("B_apparent_clinical_baseline_plus_labels"))]:
            fields.update({f"{prefix}_{k}":obj[k] if obj else "" for k in auc_fields})
        for prefix,h in [("original",h0),("target",h1)]:
            for term in ("high","class_CMS2","class_CMS3","class_CMS4"):
                for measure in ("HR","HR_lower95","HR_upper95"):
                    k=f"{term}_{measure}"
                    fields[f"{prefix}_{k}"]=h[k] if h else ""
        z=cite(transform(base,**fields),binary,votes,sample,ag,baseline_ag,h0,h1,d0,d1,x)
        table.append({**fields,**{k:z[k] for k in PROV}})
    assert len(table)==14
    return table


def batch_views(s,mc):
    mc_index=key(mc,"cohort","model","scenario","metric")
    legacy=s.table(f"{P1}/results/step2_batch_flip_summary.csv","phase1_batch_perturbation")
    gate=s.table(f"{P1B}/results/task3_cmscaller_native_fdr_b30.csv","native_cms_batch_perturbation")
    cris=s.table(f"{P1B}/results/task4b_cris_ntp_sensitivity.csv","cris_ntp_sensitivity")
    ci_fields=("class_flip","unclassified_transition","any_disagreement")
    bridge=s.table(f"{P1B}/results/phase1_vs_phase1b_change_ledger.csv","cms_gate_bridge")
    near_index=key(select(legacy,model="CMScaller"),"cohort","batch_size","scenario")
    gate_index=key(gate,"cohort","batch_size","scenario")
    checked=[]
    for r in bridge:
        loc=tuple(r[k] for k in ("cohort","batch_size","scenario"))
        orig,target=near_index[loc],gate_index[loc]
        source_precision={}
        for m in ci_fields:
            for suffix,authority in [("_nearest",orig),("_FDR_gate",target)]:
                k=m+suffix
                if not metric_value(r[k],authority[m]):
                    # The archived join was through a float text roundtrip.
                    # Read the authoritative cells at their original precision.
                    assert r[k] and authority[m]
                    assert abs(Decimal(r[k])-Decimal(authority[m]))<=Decimal("1e-16"),(r["record_id"],m)
                source_precision[k]=authority[m]
        checked.append(cite(transform(r,**source_precision,value_scope="Native precision from the two authority tables."),orig,target))

    def decorate(r,analysis,ref_model,repeat_count,mode,unstable_definition):
        z=transform(r,model=ref_model,output_mode=mode,analysis=analysis,
                    scheduled_repetitions=integer_text(repeat_count),
                    platform="RNA-seq",
                    unstable_threshold_fraction="0.20",unstable_group_definition=unstable_definition)
        if z["batch_size"]=="30" and z["scenario"] in COMPARISONS:
            variants=[mc_index.get((z["cohort"],ref_model,z["scenario"],m))
                      for m in ("hard_flip","status_transition","any_change","all")]
            if ref_model=="CRIS NTP exclude NOXO1" and mode!="author_BH_FDR_lt_0.2":
                variants=[]
            z=cite(z,*variants)
            for k,m in zip(("hard_flip","status_transition","combined_change"),variants[:3]):
                z[f"mc_se_{k}"]=m["mc_se"] if m else ""
                z[f"mc_first_half_{k}"]=m["first_half_mean"] if m else ""
                z[f"mc_second_half_{k}"]=m["second_half_mean"] if m else ""
                z[f"mc_half_membership_jaccard_{k}"]=m["unstable_jaccard"] if m else ""
            z["mc_evidence_status"]=next((m["evidence_status"] for m in variants if m),"NOT_REPORTED_FOR_THIS_OUTPUT")
        else:
            z["mc_evidence_status"]="OUTSIDE_ORDERED_REPEAT_QC_SCOPE"
        return z

    legacy_out=[decorate(r,"phase1_prespecified","CMScaller" if r["model"]=="CMScaller" else r["model"],"200",
                         "nearest_before_FDR" if r["model"] in {"CMScaller","CRIS NTP"} else "original_rule",
                         "Hard flips per usable replicate; original >=20% field kept separate from combined instability.")
                for r in legacy]
    gate_out=[decorate(r,"native_FDR_lt_0.05","CMScaller native FDR",r["reps"],"native_FDR_lt_0.05",
                       "Combined changes per usable replicate in ge20_combined. Hard flips and state changes also have separate fields.")
              for r in gate]
    cris_out=[]
    for r in cris:
        if r["scenario"]=="TCGA_ref_singletons":
            continue
        z=transform(r,batch_size="30")
        name="CRIS NTP exclude NOXO1" if r["excluded_gene"]=="NOXO1" else f"CRIS NTP exclude {r['excluded_gene']}"
        cris_out.append(decorate(z,r["analysis"],name,r["reps"],r["mode"],
                        "Hard flips per usable replicate; sensitivity branch excluded one constant template gene."))
    all_batches=legacy_out+gate_out+cris_out
    fig2=[r for r in all_batches if r["scenario"]=="random" or
          (r["batch_size"]=="30" and r["scenario"] in CORE_CASES)]
    compute=[r for r in fig2 if r["cohort"]=="UCAN" and r["batch_size"]=="30" and r["scenario"]=="random"]
    tcga_drift=[r for r in legacy_out if r["cohort"]=="TCGA"]
    return all_batches,fig2,compute,tcga_drift,checked


def report_seed(s):
    n,line=s.line(REPORT,"Fixed 20-anchor matrix and column order")
    m=re.search(r"hard flips\s+\*\*(\d+)/(\d+)\*\*.*state changes\s+\*\*(\d+)/(\d+)\*\*",line,re.I)
    assert m and m.groups()==("0","171","0","180")
    return s.keyed(REPORT,"seed_probe_summary",f"line:{n}",model="CMScaller native FDR",
                   cohort="UCAN",seed_runs="10",anchors="20",permutations_per_seed="1000",
                   hard_changes=m[1],joint_calls=m[2],state_changes=m[3],state_pairs=m[4],
                   description="Identical matrix and column order. Nine contrasts against one reference seed.")


def n1_summary(s):
    report=f"{P2}/results/PROTOCOL_PREP_REPORT.md"
    values=[]
    for model in ("3-GPS","ColoGuideEx"):
        n,line=s.line(report,f"| {model} | 20")
        c=[v.strip() for v in line.strip("|").split("|")]
        assert len(c)==7
        values.append(s.keyed(report,"n1_audit_aggregate",f"line:{n}",model=model,tool_version="0.1.0",
                              anonymous_anchors=c[1],comparisons=c[2],jointly_called=c[3],
                              hard_flip_events=c[4].split("(")[0].strip(),status_transition_events=c[5],
                              verdict=c[6].strip("`"),cohort="UCAN"))
    return values


def acceleration(s):
    rows=[]
    stem=f"{P1B}/logs/task3_cmscaller_fdr_equivalence.log"
    for fixture,cohort,needle in [
        ("full_UCAN","UCAN","UCAN full R source 639 distance_max_abs"),
        ("full_TCGA","TCGA","TCGA full R source 406 distance_max_abs"),
        ("all_rows_of_20_B30_batches","UCAN","20 anchors B30, all peer rows 600 distance_max_abs"),
        ("20_anchor_predictions","UCAN","20 anchor labels 20 distance_max_abs"),
    ]:
        lineno,line=s.line(stem,needle)
        m=re.search(r"(\d+) distance_max_abs ([^ ]+) p_max_abs ([^ ]+) fdr_max_abs ([^ ]+) class_match ([^ ]+) FDR_boundary_exact_0.05 (\d+)",line)
        assert m,(fixture,line)
        rows.append(s.keyed(stem,"acceleration_equivalence",f"line:{lineno}",model="CMScaller native FDR",
                            cohort=cohort,fixture=fixture,n=m[1],distance_max_abs=m[2],p_max_abs=m[3],
                            fdr_max_abs=m[4],class_match_fraction=m[5],strict_threshold_ties=m[6]))
    cris=f"{P1B}/logs/task4b_cris_acceleration_equivalence.log"
    lineno,line=s.line(cris,"Author fixture 600 observed distance delta")
    m=re.search(r"fixture (\d+) observed distance delta ([^ ]+) nominal p delta ([^ ]+) FDR delta ([^ ]+) joint FDR rows (\d+)",line)
    assert m
    rows.append(s.keyed(cris,"acceleration_equivalence",f"line:{lineno}",model="CRIS NTP exclude NOXO1",
                        cohort="UCAN",fixture="author_B30_fixture",n=m[1],distance_max_abs=m[2],
                        p_max_abs=m[3],fdr_max_abs=m[4],joint_FDR_rows=m[5]))
    return rows


def hash_evidence(s):
    out=[]
    # Use recorded dependency file digests from the earlier authorized
    # local-library readback, without opening paths outside these freezes.
    local=f"{P2}/logs/r_system_library_before.json"
    lib=s.json(local)
    for pkg in lib["targets"]:
        for f in pkg["files"]:
            out.append(s.keyed(local,"recorded_R_dependency_digest",f["file"],
                               dependency_owner=pkg["package"],component=f["file"],
                               sha256=f["sha256"].lower()))
    classic=f"{P1}/data_manifest/input_hash_inventory.csv"
    for r in s.table(classic,"recorded_frozen_input_digest"):
        path=r["path"].replace("\\","/")
        i=path.lower().find("/11_crc_n1_deployment_audit/")
        label=path[i+len("/11_crc_n1_deployment_audit/"):] if i>=0 else Path(path).name
        a=dict(r,component=label)
        del a["path"]
        out.append(a)
    env_path=f"{P1}/logs/python_environment.json"
    env=s.json(env_path)
    digest=s.fingerprints[env_path][1]
    for lib,version in {"Python":env["version"],**env["packages"]}.items():
        out.append(s.keyed(env_path,"recorded_Python_environment",lib,dependency_owner=lib,version=version,
                           environment_inventory_sha256=digest,
                           hash_scope="Recorded environment inventory. Per-package distribution digests unavailable."))
    code_paths=[]
    for root in (P1,P1B,QC):
        folder=PROJECT/root/"scripts"
        code_paths.extend(f.relative_to(PROJECT).as_posix() for f in folder.iterdir()
                          if f.is_file() and f.suffix.lower() in {".r",".py",".ps1",".cpp"})
    pkg=PROJECT/P2/"n1_audit_pkg"
    code_paths.extend(f.relative_to(PROJECT).as_posix() for f in pkg.rglob("*") if f.is_file() and
                      (f.suffix in {".py",".toml"} or f.name=="LICENSE"))
    vendor=PROJECT/P1/"data_manifest/vendor"
    code_paths.extend(f.relative_to(PROJECT).as_posix() for f in vendor.rglob("*") if f.is_file() and
                      (f.suffix.lower() in {".r",".rda",".rds",".cpp",".c",".h"} or f.name in {"DESCRIPTION","NAMESPACE","LICENSE"}))
    for name in sorted(code_paths):
        s.raw(name)
        length,digest=s.fingerprints[name]
        component=Path(name).parent.name+"/"+Path(name).name
        out.append(s.keyed(name,"frozen_source_file_digest","whole_file/"+name,component=component,
                           bytes=str(length),sha256=digest))
    return out


def pds_and_diagnostics(s):
    demo=s.table(f"{P1B}/results/task1_pds_native_call_distribution.csv","PDS_demo_and_release_calls")
    kernel=s.table(f"{QC}/results/PDS_KERNEL_AUDIT.tsv","PDS_kernel_diagnostics")
    cgp=s.table(f"{P1B}/results/task2_cologuidepro_13gene_audit.csv","ColoGuidePro_seven_gene_evidence")
    pianos=s.table(f"{P1B}/results/task4a_pianos_tcga_benchmark.csv","PIANOS_TCGA_aggregate")
    upstream=f"{QC}/logs/pds_upstream_head.json"
    head=s.json(upstream)
    pds_upstream=s.keyed(upstream,"PDS_upstream_version","head",model="PDSclassifier",
                         observed_date=head["retrieved_at"][:10],source_commit=head["sha"],
                         audit_status="OBSERVED_CONCENTRATION_IN_TESTED_RELEASE")
    for z in demo+kernel:
        z["model"]="PDSclassifier"
    for z in cgp:
        z["model"]="ColoGuidePro"
    for z in pianos:
        z["model"]="PIANOS"
    cris=s.table(f"{P2}/results/task1_cris_ntp_na_mechanism.csv","CRIS_NTP_no_call_mechanism")
    for z in cris:
        z["model"]="CRIS NTP exclude NOXO1"
        z["analysis"]="SENSITIVITY_EXCLUDE_1_CONST_GENE"
    return demo+kernel+[pds_upstream]+cgp+pianos+cris


def report_checks(s,den,models,auc,cif,geo,inv,summary,diagnostics,seeds,gate_summary):
    """Tie core public claims to the highest-priority written change ledger."""
    values=[]
    def unique(rows,**where):
        [r]=select(rows,**where)
        return r
    def check(check_id,r,fields,wanted,line):
        for f,w in zip(fields,wanted,strict=True):
            assert metric_value(r[f],w),(check_id,f,r[f],w)
        line_no,_=s.line(REPORT,line)
        record=s.keyed(REPORT,"report_ledger_checks",f"line:{line_no}/{check_id}",
                       check_id=check_id,result="EXACT_MATCH",frozen_fields=" | ".join(fields),
                       expected=" | ".join(wanted))
        values.append(cite(record,r))

    u_fields=("n","recorded_recurrence","death_without_recorded_recurrence","no_recorded_event_at_horizon",
              "early_censor_in_published_time")
    for stage,expected,needle in [
        ("II+III",("639","94","53","492","0"),"| U-CAN II/III | 639 |"),
        ("II",("343","27","29","287","0"),"| U-CAN II | 343 |"),
        ("III",("296","67","24","205","0"),"| U-CAN III | 296 |"),
    ]:
        r=unique(den,cohort="UCAN",model="eligibility",stratum=stage,scope="eligible")
        check("UCAN_"+stage,r,u_fields,expected,needle)
    u=unique(den,cohort="UCAN",model="eligibility",stratum="II+III",scope="eligible")
    check("UCAN_followup_scope",u,("no_recurrence_record","rfs_equals_os_no_rec","rfs_equals_os_death_without_recurrence",
                                 "independent_recurrence_coverage"),("522","522","53","UNVERIFIED"),
          "independent last recurrence-assessment date unavailable")
    r=unique(den,model="historical_93_reconciliation")
    check("TCGA_PFI_horizon",r,("n","pfi_events_anytime","pfi_events_3yr","pfi_events_after_3yr",
                              "pfi_event_free_at_3yr","early_censor_in_published_time"),("406","93","80","13","93","233"),
          "13 events occurred after day 1095")
    r=unique(auc,model="CMScaller native FDR",reference=REF_TCGA,endpoint="rec",
             input_type="B_apparent_clinical_baseline_plus_labels")
    check("CMS_native_external_pairing",r,("eligible","original_called","frozen_called","joint_called",
                                         "original_only","frozen_only","both_NA","reclassified_joint"),
          ("639","602","578","557","45","21","16","218"),"557 jointly called (87.2%)")
    native=unique(auc,model="CMScaller native FDR",reference=REF_UCAN_CV,endpoint="rec",
                  input_type="B_apparent_clinical_baseline_plus_labels")
    check("CMS_native_internal_pairing",native,("frozen_called","joint_called","both_NA"),("601","600","36"),
          "U-CAN 5-fold reference called 601")
    for model,nn,rr,cc,ev in [("PIANOS","108","12","14","82"),("ColoGuideEx","42","7","6","29"),
                              ("ColoGuidePro","45","5","1","39")]:
        r=unique(cif,model=model,threshold_percent="20",group="frequent_class_flip")
        check("CIF_"+model,r,("n","recorded_recurrences","competing_deaths","no_recorded_event"),
              (nn,rr,cc,ev),f"| {model} | {nn} | {rr}/{cc}/{ev}")
    for model,joint,hard,any_diff,silent,label in [
        ("3-GPS","96","16","16","0","3-GPS"),("PIANOS","96","24","24","0","PIANOS"),
        ("PDSclassifier","91","0","4","1","PDSclassifier"),
        ("CMScaller native FDR","78","22","35","5","CMScaller native FDR"),
        ("CRIS NTP native BH FDR <0.2","87","28","34","3","CRIS NTP native FDR"),
    ]:
        r=unique(geo,model=model)
        check("regional_"+model,r,("patients","tumors","regions","jointly_called_patients",
                                   "hard_disagreement_patients","any_disagreement_patients","all_selected_pairs_both_NA_patients"),
              ("96","98","286",joint,hard,any_diff,silent),f"| {label} | {hard}/{joint} | {any_diff}/96 |")
    r=unique(diagnostics,record_set="PDS_demo_and_release_calls",cohort="AUTHOR_DEMO")
    check("PDS_demo",r,("n","PDS1","PDS2","PDS3","Mixed"),("40","0","35","0","5"),"Bundled demo counts (PDS1/PDS2/PDS3/Mixed)")
    r=unique(diagnostics,record_set="CRIS_NTP_no_call_mechanism",kind="total")
    check("CRIS_NTP_no_call",r,("nearest_na","nearest_called","gated_called","gate_pass"),
          ("70352","824248","824248","1"),"70,352 unclassified calls")
    r=gate_summary
    check("CMS_seed_only",r,("seed_runs","hard_changes","joint_calls","state_changes","state_pairs"),
          ("10","0","171","0","180"),"10 seeds x 1,000 permutations")
    n,_=s.line(REPORT,"12 families, 14 implementations, 10 executed")
    assert (len({r["tool_family_id"] for r in models}),len(models),
            sum(r["executed_status"]!="NOT_EXECUTED" for r in models))==(12,14,10)
    values.append(s.keyed(REPORT,"report_ledger_checks",f"line:{n}/implementation_count",check_id="implementation_count",
                          result="EXACT_MATCH",frozen_fields="families | implementations | executed",
                          expected="12 | 14 | 10"))
    n,_=s.line(REPORT,"114 output invariance checks")
    assert len(inv)==114 and all(r["label_changes"]==r["NA_status_changes"]==r["score_finiteness_changes"]=="0" for r in inv)
    assert max(Decimal(r["max_absolute_score_delta"]) for r in inv if r["max_absolute_score_delta"]) < Decimal("1e-11")
    values.append(s.keyed(REPORT,"report_ledger_checks",f"line:{n}/invariance",check_id="invariance",
                          result="EXACT_MATCH",frozen_fields="rows | label changes | NA changes",expected="114 | 0 | 0"))
    checks={"3-GPS":("240","0","0"),"ColoGuideEx":("180","10","60")}
    for r in summary:
        assert tuple(r[k] for k in ("jointly_called","hard_flip_events","status_transition_events"))==checks[r["model"]]
    return values


def available_curve(s):
    names=[]
    for root in ALLOWED:
        for folder in ("results","figure_data","data_manifest/work"):
            files=(PROJECT/root/folder).glob("*")
            names.extend(p for p in files if p.is_file() and
                         re.search(r"(^|[_-])(aj|aalen|johansen|curve|points)([_\.-]|$)",p.name,re.I))
    candidates=[str(p.relative_to(PROJECT)).replace("\\","/") for p in names if p.suffix.lower() in {".tsv",".csv"}]
    if not candidates:
        return None
    for name in sorted(candidates):
        rows=s.table(name,"archived_AJ_curve_points")
        if all({"model","group","day","cif"}.issubset(r) for r in rows):
            return rows
    return None


def build_plan():
    s=Sources()
    den=final_coverage(s)
    geo=[transform(z,cohort="GSE241101",platform="microarray RMA")
         for z in s.table(f"{QC}/results/FINAL_MULTIREGION_AUDIT.tsv","same_primary_regional_audit")]
    table1=table1_rows(s,den,geo)
    clin=clinical_base(s)
    auc=s.table(f"{QC}/results/FINAL_REFERENCE_DELTA_AUC.tsv","paired_reference_AUC2")
    table2=table2_rows(s,auc,clin,den,table1)
    cif=s.table(f"{QC}/results/FINAL_INSTABILITY_CIF.tsv","instability_CIF")
    inv=s.table(f"{QC}/results/FINAL_FROZEN_OUTPUT_INVARIANCE.tsv","reference_output_invariance")
    mc=s.table(f"{QC}/results/FINAL_MC_STABILITY.tsv","ordered_repeat_precision")
    base,fig2,compute,tcga_drift,bridge=batch_views(s,mc)
    n1=s.table(f"{P2}/results/task3_n1_audit_ucan_summary.csv","n1_audit_acceptance")
    n1_agg=n1_summary(s)
    diagnostic=pds_and_diagnostics(s)
    native_clin=s.table(f"{P1B}/results/task3_cmscaller_native_fdr_remediation_clinical.csv","native_reference_marginal")
    # The native Phase 1B table is separately scoped to per-mode marginal call
    # coverage; its apparent AUC is not a paired final-reference result.
    for r in native_clin:
        r["source_marginal_apparent_auc2"]=r.pop("auc_3y")
        r["source_marginal_auc2_lo95"]=r.pop("auc_3y_lo95")
        r["source_marginal_auc2_hi95"]=r.pop("auc_3y_hi95")
        r["auc_scope"]="per-mode apparent Cox risk mapping; paired values are reported separately"
    unit=s.table(f"{P1}/results/step1_invariance_case_details.csv","anchor_unit_invariance")
    unit_summary=s.table(f"{P1}/results/step1_invariance_unit_test.csv","anchor_unit_summary")
    eq=acceleration(s)
    ledger=report_seed(s)
    seed_rows=[ledger]+s.table(f"{QC}/results/CMScaller_NATIVE_SEED_COMPARISON.tsv","seed_comparison")
    seed_anchor=s.table(f"{QC}/results/CMScaller_SEED_PROBE_ANCHORS.tsv","seed_anchor_calls")
    for row in seed_rows[1:]+seed_anchor:
        row["model"]="CMScaller native FDR"
        row["cohort"]="UCAN"
    obs=[r for r in den if r["model"] in {"eligibility","historical_93_reconciliation"}]
    cif_primary=select(cif,threshold_percent="20")
    auc_ref=select(auc,endpoint="rec")
    auc_rfs=select(auc,endpoint="rfs")
    tcga=select(clin,cohort="TCGA",endpoint="pfi")
    native_rfs=select(native_clin,endpoint="rfs")
    mc_calc=select(mc,evidence_status="CALCULATED_SAVED_DRAWS")
    cgp_ref=s.table(f"{P1B}/results/task2_cologuidepro_reference_scope_sensitivity.csv","ColoGuidePro_reference_scope")
    fig_files={
        f"main_tables/{TABLE1}.tsv":table1,f"main_tables/{TABLE2}.tsv":table2,
        f"figure_data/{MAIN[0]}.csv":table1+unit,
        f"figure_data/{MAIN[1]}.csv":fig2,
        f"figure_data/{MAIN[2]}.csv":table2+auc_ref,
        f"figure_data/{MAIN[3]}.csv":cif_primary,
        f"figure_data/{MAIN[4]}.csv":geo+compute+n1_agg+n1,
        f"supp_figure_data/{SUPP[0]}.csv":obs+diagnostic,
        f"supp_figure_data/{SUPP[1]}.csv":tcga_drift+bridge,
        f"supp_figure_data/{SUPP[2]}.csv":mc_calc+seed_rows+cif,
        f"supp_figure_data/{SUPP[3]}.csv":auc_rfs+select(clin,cohort="UCAN",endpoint="rfs")+native_rfs+tcga,
    }
    aj=available_curve(s)
    if aj is not None:
        fig_files["figure_data/fig4_aj_curve_points.csv"]=aj
    supplement={
        "Table S1":table1+hash_evidence(s)+diagnostic+cgp_ref,
        "Table S2":den,
        "Table S3":unit_summary+unit+eq+base+bridge,
        "Table S4":mc+seed_rows+seed_anchor+geo+n1_agg+n1,
        "Table S5":table2+inv+auc,
        "Table S6":clin+native_clin+auc+cif,
    }
    checks=report_checks(s,den,table1,auc,cif,geo,inv,n1_agg,diagnostic,seed_rows,ledger)
    for rows in [*fig_files.values(),*supplement.values(),checks]:
        validate_terms(rows)
    return s,fig_files,supplement,checks,aj
