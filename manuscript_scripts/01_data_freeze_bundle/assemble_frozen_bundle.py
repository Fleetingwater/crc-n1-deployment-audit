"""Assemble publication tables. No prediction, simulation, or fit is performed."""
from dataclasses import dataclass
from decimal import Decimal
import io
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

from bundle_plan import TABLE1,TABLE2,build_plan
from frozen_sources import IDENTITY,NUMBER,PROV,ROOT,source_fields,write_csv_text,write_new

WORKBOOK="supplementary_files/Additional_file_2_Supplementary_Tables.xlsx"
BLUE="233B50"
BLUE_LIGHT="336B87"
DARK="203040"
GRAY="526775"
HEADER_FONT=Font(name="Calibri",bold=True,color="FFFFFF",size=11)
BODY_FONT=Font(name="Calibri",color=DARK,size=11)
NOTE_FONT=Font(name="Calibri",color=GRAY,size=10,italic=True)
HEAD_FILL=PatternFill("solid",fgColor=BLUE)
STRIPE=PatternFill("solid",fgColor="F1F6F8")
HEAD_BORDER=Border(right=Side(color="D8E6EB",style="thin"))
TEXT_ALIGN=Alignment(horizontal="left",vertical="center",wrap_text=True)
NUM_ALIGN=Alignment(horizontal="right",vertical="center")
HEAD_ALIGN=Alignment(horizontal="center",vertical="center",wrap_text=True)

WORK_SPECS={
    "Table S1":("Implementation inventory and diagnostic evidence",
               "12 literature families, 14 implementations, 10 executed. Evidence attributes can overlap.",
               "FDR, false discovery rate. NA, unclassified. PDS, pathway-derived subtype. DQ, distance to quantile.",
               "The five restored local R dependencies have recorded per-file hashes. Python versions and the recorded environment digest are shown. A package version is distinct from a distribution hash."),
    "Table S2":("Patient eligibility and endpoint evidence",
               "U-CAN 639. TCGA STAR 407, with 406 PFI-complete patients. GSE241101 96 patients, 98 tumors, 286 regions.",
               "PFI, progression-free interval. RFS, recurrence-free survival. STAR, RNA-seq quantification. GSM, GEO sample accession.",
               "U-CAN follow-up refers to the published duration field. Independent end-of-recurrence assessment cannot be verified. TCGA 93 all-follow-up events include the 80 events through day 1095."),
    "Table S3":("Anchor invariance, acceleration equivalence and batch perturbations",
               "20 frozen anchors per input set and model output. CMScaller native FDR used 100 draws. Original eligible scenarios used 200.",
               "B, batch size. MSI-H, high microsatellite instability. MSS, microsatellite stable. FDR, false discovery rate.",
               "Hard flips require two calls. Call-state and combined change fractions use usable trials. Read the instability definition alongside the corresponding measure."),
    "Table S4":("Monte Carlo precision, seed probe and multiregion comparison",
               "18 retained dynamic scenarios, 26 static reconstructions, 31 dynamic scenarios without ordered draws. Seed probe used 20 anchors. Regional audit used 96 patients.",
               "MC SE, Monte Carlo standard error. CI, confidence interval. NA, unclassified.",
               "The fixed-matrix probe changed only the permutation seed. Regional hard disagreement uses jointly called patients. Combined regional disagreement uses all 96 patients."),
    "Table S5":("Reference transportability, output equivalence and paired AUC2",
               "External TCGA reference and five-fold internal U-CAN reference. Paired AUC2 uses 2000 patient resamples and scenario-specific common denominators.",
               "AUC2, area under the ROC curve with all known noncases as controls. HR, hazard ratio. κ, Cohen's kappa.",
               "Joint IDs are counted in the frozen QC record. Fractions expressed as n/N retain exact operands. Paired intervals hold fitted evaluation scores fixed."),
    "Table S6":("Clinical endpoints and instability strata",
               "U-CAN records recurrence and composite RFS through day 1095. TCGA PFI uses the same horizon. CIF uses 20% as the primary instability threshold.",
               "CIF, cumulative incidence function. RFS, recurrence-free survival. PFI, progression-free interval. H&E, hematoxylin and eosin.",
               "Marginal per-mode AUC2 and joint paired AUC2 are separately named. CIF uses published follow-up fields and Wilson intervals. The 15% and 25% thresholds are sensitivity summaries."),
}


def md_row(values):
    return "| "+" | ".join(str(v).replace("|","\\|").replace("\n"," ") if v!="" else "—" for v in values)+" |"


def md_table(headers,rows):
    return "\n".join([md_row(headers),md_row(["---"]*len(headers)),*(md_row(x) for x in rows)])


def previews(table1,table2):
    a=["# Table 1. Classifier inventory and deployment attributes","",
       "The inventory covers 12 literature families and 14 implementation entries. Ten were executed.",""]
    a.append(md_table(["Family","Year","Implementation","Execution","Audit status","U-CAN called","TCGA called",
                       "GSE jointly called patients","Sensitivity"],
                      [[r["tool_family_id"],r["publication_year"],r["implementation_id"],r["executed_status"],
                        r["audit_status"],f"{r['ucan_called']}/{r['ucan_eligible']}" if r["ucan_eligible"] else "",
                        f"{r['tcga_called']}/{r['tcga_eligible']}" if r["tcga_eligible"] else "",
                        r["gse_jointly_called_patients"],r["sensitivity_branch"]] for r in table1]))
    a.extend(["","The TSV retains frozen software versions, affected inputs, original intended stage, platform and reference history.",
              "For CMScaller, the displayed sampling denominators use the author confidence gate. The CRIS NTP sensitivity branch remains part of the NTP implementation."])
    b=["# Table 2. Reference freezing and recurrence discrimination in U-CAN","",
       "Original batch predictions are paired separately with the external TCGA reference and the internal U-CAN five-fold reference. Full numeric values are retained.",""]
    def delta(r):
        x=r["clinical_plus_labels_delta_auc2"]
        return f"{x} ({r['clinical_plus_labels_delta_lo95']}, {r['clinical_plus_labels_delta_hi95']})" if x else ""
    b.append(md_table(["Implementation","Reference","Original called","Frozen called","Joint n","Cohen's κ",
                       "Clinical baseline AUC2","Apparent AUC2 original","Apparent AUC2 frozen","Paired ΔAUC2 (95% CI)","Exposure"],
                      [[r["model"],r["reference"],r["original_call_fraction_exact"],r["target_call_fraction_exact"],
                        r["joint_called"],r["cohens_kappa"],r["clinical_baseline_auc2"],
                        r["clinical_plus_labels_original_auc2"],r["clinical_plus_labels_frozen_auc2"],
                        delta(r),r["historical_exposure_note_id"]] for r in table2]))
    b.extend(["",
        "Raw prognostic labels and votes, exact marginal fractions, reclassification, and cause-specific HR are available in the TSV.",
        "Cause-specific HR columns retain the denominator from the archived mode-specific fit. A joint-patient HR is not carried forward from a marginal fit.",
        "",
        "H1, TCGA author validation. H2, CMScaller benchmarked by the U-CAN authors. H3, earlier application of CRIS to TCGA. H4, PDS development and validation under the author reference. H5, published cohort use as documented in the inventory.",
        "",
        "U-CAN recurrence follows the published duration field. Independent recurrence follow-up to death or day 1095 is unverified."])
    return {f"main_tables/{TABLE1}.md":"\n".join(a)+"\n",
            f"main_tables/{TABLE2}.md":"\n".join(b)+"\n"}


STYLE_WIDTHS=(27,26,19,34,33,51,51,46,42)
HEADINGS=("Record set","Model","Cohort","Context","Field","Value",
          "Source file","Source row or key","Record ID")
TEXT_FIELDS={"source_commit","source_clone_commit_sha","sha256","environment_inventory_sha256",
             "version","tool_version","record_id","author","patent_TaqMan_assay","Affymetrix_transcript_cluster",
             "Affymetrix_U133_Plus2_probe_ids"}


@dataclass(frozen=True)
class Numeric:
    text: str

    @property
    def value(self):
        z=Decimal(self.text)
        return (int(z) if not any(c in self.text for c in ".Ee") else float(z))


def cell_value(name,text):
    if text=="":
        return None
    if name not in TEXT_FIELDS and NUMBER.fullmatch(text):
        if len(text)<100 and math.isfinite(float(text)):
            return Numeric(text)
    if text in {"True","False"}:
        return text=="True"
    return text


def normalized(rows):
    for r in rows:
        model=r.get("model") or r.get("source_taxonomy_name") or ""
        cohort=r.get("cohort","")
        context=" / ".join(v for v in (r.get("reference"),r.get("scenario"),r.get("scope"),
                                       r.get("endpoint"),r.get("anchor")) if v)
        for name in source_fields(r,exclude=("model","cohort")):
            if r[name]=="":
                continue
            yield (r["record_set"],model,cohort,context,name,cell_value(name,r[name]),
                   r["source_file"],r["source_row_or_key"],r["record_id"])


def style_sheet(ws,headers,widths,freeze,rows,footnote):
    ws.sheet_view.showGridLines=False
    ws.sheet_view.zoomScale=95
    ws.sheet_properties.pageSetUpPr.fitToPage=True
    ws.sheet_properties.tabColor=BLUE_LIGHT
    ws.freeze_panes=freeze
    ws.page_setup.orientation="landscape"
    ws.page_setup.paperSize=ws.PAPERSIZE_A4
    ws.page_setup.fitToWidth=1
    ws.page_setup.fitToHeight=0
    ws.print_title_rows="1:1"
    ws.page_margins.left=ws.page_margins.right=.25
    ws.page_margins.top=ws.page_margins.bottom=.25
    ws.row_dimensions[1].height=31
    ws.append(headers)
    for idx,(c,width) in enumerate(zip(ws[1],widths,strict=True),1):
        ws.column_dimensions[get_column_letter(idx)].width=width
        c.font=HEADER_FONT
        c.fill=HEAD_FILL
        c.border=HEAD_BORDER
        c.alignment=HEAD_ALIGN
    exact={}
    floor=1
    for floor,row in enumerate(rows,2):
        view=tuple(x.value if isinstance(x,Numeric) else x for x in row)
        ws.append(view)
        lines=1
        for i,atom in enumerate(row,1):
            if atom is None or atom=="":
                continue
            cell=ws.cell(floor,i)
            cell.font=BODY_FONT
            if (floor%2)==0:
                cell.fill=STRIPE
            if isinstance(atom,Numeric):
                exact[cell.coordinate]=atom.text
                cell.alignment=NUM_ALIGN
                if isinstance(atom.value,int):
                    cell.number_format="0"
                elif 0<abs(atom.value)<.0001:
                    cell.number_format="0.0000E+00"
                else:
                    cell.number_format="0.000000"
            else:
                if isinstance(atom,str):
                    cell.data_type="s"
                    lines=max(lines,min(7,math.ceil(len(atom)/max(10,widths[i-1]-3))))
                cell.alignment=TEXT_ALIGN
        if lines>1:
            ws.row_dimensions[floor].height=14.5*lines+3
    ws.auto_filter.ref=f"A1:{get_column_letter(len(headers))}{floor}"
    foot=floor+2
    ws.merge_cells(start_row=foot,start_column=1,end_row=foot,end_column=len(headers))
    cell=ws.cell(foot,1,footnote)
    cell.font=NOTE_FONT
    cell.alignment=TEXT_ALIGN
    ws.row_dimensions[foot].height=33
    ws.print_area=f"A1:{get_column_letter(len(headers))}{foot}"
    return exact,floor-1


NUM_XML=re.compile(rb'(<c (?=[^>]*\br="([A-Z]+[0-9]+)")(?=[^>]*\bt="n")[^>]*><v>)([^<]+)(</v></c>)')


def write_workbook(path,sheets):
    book=Workbook()
    front=book.active
    front.title="Index"
    index_values=[(name,spec[0],spec[1],spec[2]) for name,spec in WORK_SPECS.items()]
    style_sheet(front,("Table","Title","Denominator and scope","Abbreviations"),
                (15,45,65,72),"A2",index_values,
                "Fraction fields use a 0–1 scale unless named as percent or presented as exact integer operands. Blank values indicate unavailable measures.")
    map_by_sheet={}
    for i,(name,rows) in enumerate(sheets.items(),2):
        ws=book.create_sheet(name)
        exact,n=style_sheet(ws,HEADINGS,STYLE_WIDTHS,"C2",normalized(rows),WORK_SPECS[name][3])
        map_by_sheet[f"xl/worksheets/sheet{i}.xml"]=exact
        assert n>0
    unprocessed=io.BytesIO()
    book.save(unprocessed)
    with ZipFile(unprocessed) as src, path.open("xb") as handle, ZipFile(handle,"w") as dst:
        for info in src.infolist():
            payload=src.read(info.filename)
            edits=map_by_sheet.get(info.filename)
            if edits:
                seen=set()
                def replace_numeric(m):
                    k=m[2].decode("ascii")
                    if k not in edits:
                        return m[0]
                    seen.add(k)
                    return m[1]+edits[k].encode("ascii")+m[4]
                payload=NUM_XML.sub(replace_numeric,payload)
                assert len(seen)==len(edits),(info.filename,len(seen),len(edits))
            dst.writestr(info,payload)


def main():
    s,files,sheets,checks,aj=build_plan()
    chosen=previews(files[f"main_tables/{TABLE1}.tsv"],files[f"main_tables/{TABLE2}.tsv"])
    dests=[ROOT/p for p in [*files,*chosen,WORKBOOK,"logs/source_fingerprints.tsv"]]
    if any(p.exists() for p in dests):
        raise FileExistsError("At least one publication artifact already exists.")
    for p,rows in files.items():
        write_new(ROOT/p,write_csv_text(rows,"\t" if p.endswith(".tsv") else ","),"utf-8-sig")
    for p,text in chosen.items():
        write_new(ROOT/p,text)
    write_workbook(ROOT/WORKBOOK,sheets)
    write_new(ROOT/"logs/source_fingerprints.tsv",write_csv_text(s.inventory(),"\t"),"utf-8-sig")
    print(f"Created {len(files)} TSV/CSV files, {len(chosen)} Markdown previews and one 7-sheet workbook.")


if __name__=="__main__":
    main()
