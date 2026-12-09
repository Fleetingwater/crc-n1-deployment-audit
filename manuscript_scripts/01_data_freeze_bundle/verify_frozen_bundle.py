import os
"""Verify source rows, all cross-view overlaps, workbook types and package digests."""
import csv
import hashlib
import io
import json
import re
from zipfile import ZipFile

from openpyxl import load_workbook

from assemble_frozen_bundle import HEADINGS,NUM_XML,WORKBOOK,WORK_SPECS,Numeric,normalized,previews
from bundle_plan import MAIN,QC,SUPP,TABLE1,TABLE2,build_plan,metric_value
from frozen_sources import ALLOWED,PROV,RETIRED,ROOT,columns,validate_terms,write_csv_text,write_new

MANIFEST=ROOT/"FREEZE_MANIFEST.sha256"
SUMMARY=ROOT/"FREEZE_VERIFICATION_SUMMARY.md"
LEDGER="logs/ledger_consistency.tsv"
CHECKS="logs/cross_artifact_checks.tsv"


class CrossViews:
    def __init__(self):
        self.cells={}
        self.overlaps=0

    def add(self,identifier,field,value,path):
        if value is None or value=="":
            return
        k=(identifier,field)
        if k in self.cells:
            views,prior=self.cells[k]
            assert value==prior,(identifier,field,path,views,value,prior)
            if path not in views:
                views.add(path)
                self.overlaps+=1
        else:
            self.cells[k]=({path},value)

    def add_row(self,row,path):
        for f,v in row.items():
            if f!="record_id":
                self.add(row["record_id"],f,v,path)


def actual_csv(path,planned,cross):
    sep="\t" if path.endswith(".tsv") else ","
    artifact=ROOT/path
    payload=artifact.read_text(encoding="utf-8-sig")
    assert payload==write_csv_text(planned,sep),path
    it=csv.DictReader(io.StringIO(payload,newline=""),delimiter=sep)
    fields=it.fieldnames
    raw=list(it)
    assert fields==columns(planned) and len(raw)==len(planned),path
    seen=set()
    validate_terms(raw)
    for row in raw:
        assert row["record_id"] not in seen,(path,row["record_id"])
        seen.add(row["record_id"])
        assert row["source_file"] and row["source_row_or_key"],(path,row["record_id"])
        paths=row["source_file"].split(" | ")
        locs=row["source_row_or_key"].split(" | ")
        assert len(paths)==len(locs) and all(p.split("/",1)[0] in ALLOWED for p in paths)
        cross.add_row(row,path)
    return len(raw),len(fields)


def workbook_readback(sheets,cross):
    path=ROOT/WORKBOOK
    book=load_workbook(path,read_only=True,data_only=False,keep_links=False)
    try:
        return _workbook_readback(book,sheets,cross,path)
    finally:
        book.close()


def _workbook_readback(book,sheets,cross,path):
    assert book.sheetnames==["Index",*sheets]
    overview=book["Index"]
    idx=list(overview.values)
    assert idx[0]==("Table","Title","Denominator and scope","Abbreviations")
    assert idx[1:7]==[(name,*spec[:3]) for name,spec in WORK_SPECS.items()]
    assert all(w.sheet_state=="visible" for w in book.worksheets)
    stats=[("Index",6,4)]
    with ZipFile(path) as zz:
        for i,tab in enumerate(book.sheetnames,1):
            xml=zz.read(f"xl/worksheets/sheet{i}.xml")
            assert re.search(rb'<pane\b[^>]*\bySplit="1"',xml),(tab,"unfrozen header")
            assert not re.search(rb'<(?:row|col)\b[^>]*\bhidden="(?:1|true)"',xml),(tab,"hidden rows or columns")
            assert not re.search(rb'<f(?:>|\s)',xml),(tab,"formula")
            assert not re.search(rb'<sheet\b[^>]*state="(?:hidden|veryHidden)"',xml)
            if tab=="Index":
                continue
            w=book[tab]
            data=sheets[tab]
            record_lookup={r["record_id"]:r for r in data}
            assert len(record_lookup)==len(data),(tab,"duplicate record ID")
            exact={k.decode("ascii"):v.decode("ascii") for _,k,v,_ in NUM_XML.findall(xml)}
            used_exact=set()
            iterator=iter(w.iter_rows(max_col=len(HEADINGS)))
            assert tuple(z.value for z in next(iterator))==HEADINGS
            total=0
            for row_idx,expected in enumerate(normalized(data),2):
                cells=next(iterator)
                for col,(cell,val) in enumerate(zip(cells,expected,strict=True),1):
                    assert cell.data_type!="f",(tab,row_idx,col)
                    if isinstance(val,Numeric):
                        assert cell.data_type=="n" and cell.value==val.value,(tab,cell.coordinate)
                        assert exact[cell.coordinate]==val.text,(tab,cell.coordinate)
                        used_exact.add(cell.coordinate)
                    else:
                        assert cell.value==(val if val!="" else None),(tab,row_idx,col,cell.value,val)
                        if isinstance(val,str):
                            assert RETIRED.search(val) is None,(tab,row_idx)
                r=record_lookup[expected[-1]]
                f=expected[4]
                # Readback above has validated the value and its exact text
                # for numeric cells. Compare the corresponding canonical field
                # against every other view where it was reproduced.
                cross.add(r["record_id"],f,r[f],f"{WORKBOOK}::{tab}")
                cross.add(r["record_id"],"source_file",cells[6].value,f"{WORKBOOK}::{tab}")
                cross.add(r["record_id"],"source_row_or_key",cells[7].value,f"{WORKBOOK}::{tab}")
                total+=1
            tail=list(iterator)
            assert len(tail)==2 and all(c.value is None for c in tail[0])
            assert tail[1][0].value==WORK_SPECS[tab][3]
            assert used_exact==set(exact),(tab,"Unexpected numeric cells")
            assert w.max_row==total+3 and w.max_column==len(HEADINGS)
            stats.append((tab,total,len(HEADINGS)))
    return stats


def extra_checks(files,sheets):
    # These checks transfer the controlling record into distinct publication
    # views even when their published field names are intentionally different.
    vt=files[f"main_tables/{TABLE1}.tsv"]
    a=files[f"main_tables/{TABLE2}.tsv"]
    assert len({r["tool_family_id"] for r in vt})==12 and len(vt)==14
    assert sum(r["executed_status"]!="NOT_EXECUTED" for r in vt)==10
    assert len(a)==14
    paired={(r["model"],r["reference"],r["input_type"]):r for r in files[f"figure_data/{MAIN[2]}.csv"]
            if r["record_set"]=="paired_reference_AUC2"}
    compared=0
    for r in a:
        m,ref=r["model"],r["reference"]
        for kind,prefix in [
            ("B_apparent_clinical_baseline_plus_labels","clinical_plus_labels"),
            ("A_raw_unadjusted_binary_high_as_1","raw_binary"),
            ("A_raw_unadjusted_continuous_votes","raw_votes"),
        ]:
            q=paired.get((m,ref,kind))
            if q:
                for f in ("original_auc2","frozen_auc2","delta_auc2","delta_lo95","delta_hi95","paired_boot_valid"):
                    assert r[f"{prefix}_{f}"]==q[f],(m,ref,kind,f)
                    compared+=1
                if r[f"{prefix}_delta_auc2"]:
                    assert metric_value(r[f"{prefix}_paired_boot_valid"],"2000")
        flow=json.loads(r["reclassification_counts"])
        assert sum(flow.values())==int(r["eligible_n"])
        both=sum(v for k,v in flow.items() if "-1" not in k.split("->"))
        assert both==int(r["joint_called"])
    fig3=files[f"figure_data/{MAIN[2]}.csv"]
    assert len([r for r in fig3 if r["record_set"]=="reference_discrimination"])==len(a)
    native_check=next(x for x in a if x["model"]=="CMScaller native FDR" and x["reference"]==os.environ.get("CRC_AUDIT_REF_TCGA","TCGA"))
    assert tuple(native_check[k] for k in ("eligible_n","original_called","target_called","joint_called","both_uncalled"))==(
        "639","602","578","557","16")
    has_pds=next(r for r in vt if r["model"]=="PDSclassifier")
    assert has_pds["audit_status"]=="OBSERVED_CONCENTRATION_IN_TESTED_RELEASE"
    figs=files[f"figure_data/{MAIN[4]}.csv"]
    assert len([r for r in figs if r.get("platform")=="microarray RMA"])==12
    assert all(r["cohort"]=="UCAN" for r in figs if r.get("platform")=="RNA-seq")
    s4=sheets["Table S4"]
    seed=next(r for r in s4 if r["record_set"]=="seed_probe_summary")
    assert (seed["seed_runs"],seed["hard_changes"],seed["joint_calls"],seed["state_changes"],seed["state_pairs"])==("10","0","171","0","180")
    return compared


def emit_or_verify(path,content,encoding="utf-8"):
    if path.exists():
        assert path.read_text(encoding=encoding)==content,path
    else:
        write_new(path,content,encoding)


def make_summary(files,sheets,cross_count,direct_count,ledger_count,inputs,aj):
    lines=["# Derived Manuscript Data Bundle Verification","",
           "**Verification passed.** Main tables, main figures, supplementary figures, and workbook tables passed cross-artifact consistency checks.",
           "", "## File Inventory","",
           "| File | Data rows | Columns | Status |","| --- | ---: | ---: | --- |"]
    for p,n,k in files:
        lines.append(f"| [{p.rsplit('/',1)[-1]}]({p}) | {n} | {k} | PASS |")
    lines.extend(["",
        f"Markdown previews: [Table 1](main_tables/{TABLE1}.md) | [Table 2](main_tables/{TABLE2}.md)",
        "",
        f"[Additional_file_2_Supplementary_Tables.xlsx]({WORKBOOK}) contains an index sheet and six supplementary tables.",
        "", "| Worksheet | Data rows | Columns |","| --- | ---: | ---: |"])
    lines.extend(f"| {name} | {n} | {k} |" for name,n,k in sheets)
    lines.extend(["",
                  f"Verified {inputs} input file digests, {cross_count:,} overlapping cross-table fields, {direct_count} paired AUC checks, and {ledger_count} ledger assertions.",
                  "Workbook contains zero formulas and zero hidden rows/columns; U-CAN clinical endpoints use published surgery-origin duration fields through day 1,095.",
                  ""])
    return "\n".join(lines)


def manifest_content():
    entries=[]
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path==MANIFEST:
            continue
        assert path.resolve().is_relative_to(ROOT)
        rel=path.relative_to(ROOT).as_posix()
        assert not RETIRED.search(rel),rel
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        entries.append(f"{digest}  {rel}")
    return "\n".join(entries)+"\n",len(entries)


def main():
    s,fig,supp,ledger,aj=build_plan()
    cross=CrossViews()
    tables=[(path,*actual_csv(path,rows,cross)) for path,rows in fig.items()]
    for path,text in previews(fig[f"main_tables/{TABLE1}.tsv"],fig[f"main_tables/{TABLE2}.tsv"]).items():
        assert (ROOT/path).read_text(encoding="utf8")==text and not RETIRED.search(text)
    sheet=workbook_readback(supp,cross)
    independent=extra_checks(fig,supp)
    fingerprints=s.inventory()
    assert (ROOT/"logs/source_fingerprints.tsv").read_text(encoding="utf-8-sig")==write_csv_text(fingerprints,"\t")
    for row in fingerprints:
        p=ROOT.parent/row["source_file"]
        assert p.stat().st_size==row["bytes"]
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row["sha256"]
    emit_or_verify(ROOT/LEDGER,write_csv_text(ledger,"\t"),"utf-8-sig")
    tests=[
        {"check":"overlapping_frozen_fields","count":cross.overlaps,"result":"EXACT_MATCH"},
        {"check":"paired_AUC2_cross_structure_fields","count":independent,"result":"EXACT_MATCH"},
        {"check":"final_report_ledger_keys","count":len(ledger),"result":"EXACT_MATCH"},
        {"check":"frozen_source_fingerprints","count":len(fingerprints),"result":"EXACT_MATCH"},
        {"check":"workbook_sheets_types_and_structure","count":len(sheet),"result":"PASS"},
        {"check":"formula_or_hidden_row_or_retired_term","count":0,"result":"PASS"},
    ]
    emit_or_verify(ROOT/CHECKS,write_csv_text(tests,"\t"),"utf-8-sig")
    summary=make_summary(tables,sheet,cross.overlaps,independent,len(ledger),len(fingerprints),aj)
    assert not RETIRED.search(summary)
    emit_or_verify(SUMMARY,summary)
    payload,n=manifest_content()
    emit_or_verify(MANIFEST,payload)
    verify_again,n2=manifest_content()
    assert (verify_again,n2)==(MANIFEST.read_text(encoding="utf8"),n)
    print(f"Verified {len(tables)} TSV/CSV tables, {len(sheet)} workbook sheets, {cross.overlaps} exact overlap cells and {n} locked artifacts.")


if __name__=="__main__":
    main()
