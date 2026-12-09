"""Validate rendered figure geometry, editable exports, and frozen inputs."""
from hashlib import sha256
from importlib import import_module
from pathlib import Path
import argparse
import json
import re
import xml.etree.ElementTree as ET

from PIL import Image
from matplotlib.colors import to_hex
from matplotlib.collections import PathCollection, PolyCollection
from matplotlib.ft2font import FT2Font

from pub_style_v5 import (INK, NAMES, PANEL_FONT_SIZE, PANEL_LABEL_CASE, ROOT, SOURCE, TERMS,
                         audit, data, font_manager, np, plt, sub, texts)
from plot_supp_figs_v5 import BUILD
from v5_evidence import anchors, marginal_rfs_auc, verify
from spatial_v5 import prognostic_counts, source_log, spatial

ABSENT_TEXT=re.compile(r"\b(?:undefined|nan|none)\b|[\ufffd\u25a1]",re.I)
INTERNAL=re.compile(r"n1_audit|v0\.1\.0|pass_true_n1|fail_batch_dependent|json\s*/\s*csv|adapter",re.I)
RETIRED_REFERENCE=re.compile(r"TCGA[\s\u00a0]+frozen",re.I)
WHITE_MM=4.0
DOT_PADDING_MM=.16
PANEL_LABELS={key:(value.upper() if PANEL_LABEL_CASE=="upper" else value)
              for key,value in {"1":"abcd","2":"abcd","3":"abcde","4":"abcd","5":"abcde",
                                "S1":"abcd","S2":"ab","S3":"abc","S4":"ab"}.items()}
MODEL_TEXT={"PIANOS","ColoGuideEx","ColoGuidePro","3-GPS","Chen 16-GP","CMS (FDR)","CMS (nearest)",
            "CMScaller","CMS near.","CMS FDR","CRIS NTP","CRIS k-TSP","iCMS.SSC","PDSclassifier",
            "CRIS (−NOXO1)","CRIS NTP (FDR)","ColoEx","ColoPro"}


def label_color_errors(figure):
    bad=[]
    for t in texts(figure):
        label=re.sub(r"^\d+\s+","",t.get_text().strip())
        if label in MODEL_TEXT and to_hex(t.get_color()).lower()!=INK.lower():
            bad.append([label,to_hex(t.get_color())])
    return bad


def clipped_data(figure):
    """Check numeric points and interval endpoints against their panel axes."""
    clips = []
    for i, axes in enumerate(figure.axes, start=1):
        if not axes.axison:
            continue
        numeric = [line.get_xydata() for line in axes.lines
                   if line.get_transform() == axes.transData and line.get_clip_on()]
        for collection in axes.collections:
            if isinstance(collection,PathCollection) and collection.get_offset_transform()==axes.transData:
                numeric.append(np.asarray(collection.get_offsets()))
            if isinstance(collection,PolyCollection) and collection.get_transform()==axes.transData:
                numeric.extend(path.vertices for path in collection.get_paths())
        for xy in numeric:
            xy = xy[np.isfinite(xy).all(axis=1)]
            for j, (lo, hi) in enumerate((axes.get_xlim(), axes.get_ylim())):
                lo, hi = sorted((lo, hi))
                if len(xy) and (xy[:, j].min() < lo-1e-8 or xy[:, j].max() > hi+1e-8):
                    clips.append([i, "xy"[j], float(xy[:, j].min()), float(xy[:, j].max()), lo, hi])
    return clips


def dot_clearance(figure):
    """Measure each round marker's outer edge in physical units after axis transforms."""
    mm_per_px=25.4/figure.dpi
    points_to_px=figure.dpi/72
    count=0
    least=None
    issues=[]

    def inspect(i,axes,coords,radius):
        nonlocal count,least
        xy=np.asarray(coords,dtype=float)
        good=np.isfinite(xy).all(axis=1)
        if not good.any():
            return
        xy=xy[good]
        px=axes.transData.transform(xy)
        distance=np.column_stack((px[:,0]-axes.bbox.x0,axes.bbox.x1-px[:,0],
                                  px[:,1]-axes.bbox.y0,axes.bbox.y1-px[:,1])).min(axis=1)
        clearance=(distance-np.broadcast_to(radius,(len(good),))[good])*mm_per_px
        count+=len(xy)
        current=float(clearance.min())
        least=current if least is None else min(least,current)
        if current<DOT_PADDING_MM-1e-8:
            at=int(clearance.argmin())
            issues.append([i,*map(float,xy[at]),round(current,4)])

    for i,axes in enumerate(figure.axes,start=1):
        if not axes.get_visible():
            continue
        for line in axes.lines:
            if line.get_visible() and line.get_marker()=="o" and line.get_transform()==axes.transData:
                radius=(line.get_markersize()+line.get_markeredgewidth())*.5*points_to_px
                inspect(i,axes,line.get_xydata(),radius)
        for col in axes.collections:
            if not isinstance(col,PathCollection) or col.get_offset_transform()!=axes.transData or not col.get_visible():
                continue
            xy=np.ma.filled(col.get_offsets(),np.nan)
            widths=col.get_linewidths()
            size=np.resize(np.sqrt(col.get_sizes()),len(xy))
            line_width=np.resize(np.asarray(widths),len(xy)) if len(widths) else np.zeros(len(xy))
            inspect(i,axes,xy,(size+line_width)*.5*points_to_px)
    return {"count":count,"min_edge_clearance_mm":least,"issues":issues}


def inspect_white_frame(image,dpi):
    rgb=np.asarray(image.convert("RGB"))
    nonwhite=(rgb<250).any(axis=2)
    x=np.flatnonzero(nonwhite.any(axis=0))
    y=np.flatnonzero(nonwhite.any(axis=1))
    assert len(x)>0 and len(y)>0
    width,height=image.size
    borders=dict(zip(("left","right","top","bottom"),map(int,(x[0],width-1-x[-1],y[0],height-1-y[-1]))))
    minimum=min(borders.values())
    required=12 if dpi==220 else 30
    return {"white_threshold_rgb":250,"edge_minimum_px":required,
            "outer_gate_pass":minimum>=required,
            "edge_white_px":borders,"min_white_mm":minimum*25.4/dpi,
            "four_mm_gate_pass":minimum>=int(np.ceil(WHITE_MM*dpi/25.4))}


def validate_files(key, name, width, height, errors):
    folder = ROOT / ("supp_figures" if key.startswith("S") else "main_figures")
    expected = (width*72/25.4, height*72/25.4)
    paths = [folder / f"{name}.{ext}" for ext in ("pdf", "svg", "png")]
    paths.append(ROOT / "review_pngs" / f"{name}.png")
    summary = {}
    for path in paths:
        label = path.relative_to(ROOT).as_posix()
        if not path.is_file() or path.stat().st_size == 0:
            errors.append(f"Missing or empty {label}")
            continue
        summary[label] = {"bytes": path.stat().st_size}
        if path.suffix == ".pdf":
            content = path.read_bytes()
            dims = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]", content)
            if not content.startswith(b"%PDF-") or not content.rstrip().endswith(b"%%EOF"):
                errors.append(f"Invalid PDF container in {label}")
            if not dims or not np.allclose(tuple(map(float, dims.groups())), expected, atol=.01, rtol=0):
                errors.append(f"Unexpected PDF dimensions in {label}")
            if b"/FontFile2" not in content or b"/Subtype /Type3" in content:
                errors.append(f"Unexpected PDF font type in {label}")
        elif path.suffix == ".svg":
            svg = ET.parse(path).getroot()
            dims = tuple(float(svg.attrib[axis].removesuffix("pt")) for axis in ("width", "height"))
            nodes=svg.findall(".//{http://www.w3.org/2000/svg}text")
            visible=["".join(node.itertext()) for node in nodes]
            summary[label]["editable_text_nodes"] = len(visible)
            if not np.allclose(dims, expected, atol=.01, rtol=0) or not visible:
                errors.append(f"Unexpected SVG dimensions or absent editable text in {label}")
            errors.extend(f"Disallowed SVG text in {label}: {value}" for value in visible
                if TERMS.search(value) or ABSENT_TEXT.search(value) or RETIRED_REFERENCE.search(value) or "*" in value or
                   (not key.startswith("S") and INTERNAL.search(value)))
            expected_panels=[]
            for node in nodes:
                style=node.attrib.get("style","")
                size=re.search(r"(?<![\d.])(\d+(?:\.\d+)?)px\b",style)
                if size and float(size.group(1))==PANEL_FONT_SIZE and "Arial" in style and "700" in style:
                    expected_panels.append(str(node.text))
            if "".join(expected_panels)!=PANEL_LABELS[key]:
                errors.append(f"SVG panel lettering or font mismatch in {label}: {expected_panels}")
            if key in ("1","5","S4"):
                for name in ("CRIS k-TSP","iCMS.SSC"):
                    if name not in visible:
                        errors.append(f"Missing intact classifier name {name} in {label}")
                    face=FT2Font(font_manager.findfont(font_manager.FontProperties(family="Arial")))
                    if any(face.get_char_index(ord(char))==0 for char in name):
                        errors.append(f"Font lacks an expected classifier glyph in {label}: {name}")
        else:
            dpi = 220 if path.parent.name == "review_pngs" else 600
            with Image.open(path) as container:
                container.verify()
            with Image.open(path) as raster:
                wanted_px = (width*dpi/25.4, height*dpi/25.4)
                summary[label].update({"pixels": raster.size, "dpi": dpi})
                if raster.format != "PNG" or not np.allclose(raster.size, wanted_px, atol=1, rtol=0):
                    errors.append(f"Unexpected PNG container or dimensions in {label}")
                if not np.allclose(raster.info.get("dpi", (0, 0)), (dpi, dpi), atol=.1, rtol=0):
                    errors.append(f"Unexpected PNG resolution in {label}")
                white=inspect_white_frame(raster,dpi)
                summary[label]["white_frame"]=white
                if not white["outer_gate_pass"] or not white["four_mm_gate_pass"]:
                    errors.append(f"Insufficient white frame in {label}: {white['edge_white_px']}")
    return summary


def check_inputs():
    eligible = {"main_tables": ".tsv", "figure_data": ".csv", "supp_figure_data": ".csv"}
    entries = {}
    for line in (SOURCE / "FREEZE_MANIFEST.sha256").read_text(encoding="utf-8-sig").splitlines():
        expected, name = line.split(maxsplit=1)
        relative = Path(name)
        if relative.suffix == eligible.get(relative.parent.as_posix()):
            path = SOURCE / relative
            entries[name] = sha256(path.read_bytes()).hexdigest() == expected
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layout-only", action="store_true")
    options = parser.parse_args()
    errors = []
    figures = {}
    evidence=verify()
    unit=anchors()[0]
    aliases={"random":"singleton_vs_batch","shift_+2":"peer_shift","spread_x2":"peer_scale",
             "reordered":"column_permutation"}
    accepted=sub(data("5"),record_set="n1_audit_acceptance")
    for model in ("3-GPS","ColoGuideEx"):
        for scenario,test in aliases.items():
            for n in (10,30,100):
                cases=sub(unit,model=model,input_set="UCAN",scenario=scenario,peer_n=n)
                counts=sub(accepted,model=model,test=test,peer_n=n)
                assert len(counts)==1 and len(cases)==20
                np.testing.assert_array_equal(
                    [cases.class_flip.eq(True).sum(),cases.status_changed.eq(True).sum(),cases.jointly_classified.eq(True).sum()],
                    counts[["hard_flip_events","status_transition_events","jointly_called"]].iloc[0].to_numpy())
    evidence+="PASS inherited frozen unit acceptance: 24 cells match the anchor-level source.\n"
    reg,j,cms,pianos,composition=spatial()
    n=len(j)
    evidence+=f"PASS Fig 5c: {n*(n-1)//2} Jaccard pairs independently verified across {reg.shape[1]} patients.\n"
    evidence+=f"PASS Fig 5d: {int(cms.to_numpy().sum())} directed CMS pairs; all patient flags and margins checked.\n"
    if pianos is None:
        evidence+=f"PASS Fig 5d inherited PIANOS patient states: {composition.tolist()} across {int(composition.sum())} patients.\n"
    prognostic=prognostic_counts()
    evidence+=f"PASS Fig 5E: {len(prognostic)} prognostic tool rows, each 96 paired patients. All single-/double-NA counts are zero.\n"
    rfs=marginal_rfs_auc()
    evidence+="PASS Fig S4A: 15 mode-specific AUC2 values checked against the archived rows and full callable denominators.\n"
    evidence+=rfs.to_csv(sep="\t",index=False,float_format="%.17g",lineterminator="\n")
    evidence+="Fig S4A: PDSclassifier omitted because all three marginal AUC2 values are absent in the frozen file.\n"
    (ROOT/"logs/v5_consistency_assertions.log").write_text(evidence,encoding="utf-8")
    (ROOT/"logs/v5_source_check.log").write_text(source_log(),encoding="utf-8")
    main_heights = dict(zip("12345",(175,200,205,203,200)))
    for key, name in NAMES.items():
        builder = BUILD[key] if key.startswith("S") else import_module(f"plot_fig{key}_v5").build
        f = builder()
        info = audit(f)
        info["clipped_data"] = clipped_data(f)
        info["round_markers"]=dot_clearance(f)
        info["model_label_colors"]=label_color_errors(f)
        info["panel_labels"] = [t.get_text() for t in f.texts if t.get_fontsize()==PANEL_FONT_SIZE and
                                t.get_fontweight()=="bold" and t.get_fontfamily()==["Arial"]]
        width, height = info["width_mm"], info["height_mm"]
        wanted_width, min_height, max_height = (175, 155, 215) if key.startswith("S") else (183, main_heights[key], main_heights[key])
        figure_errors = []
        if width != wanted_width or not min_height <= height <= max_height:
            figure_errors.append("Out-of-range figure dimensions")
        if "".join(info["panel_labels"]) != PANEL_LABELS[key]:
            figure_errors.append(f"Unexpected panel labels {info['panel_labels']}")
        for prop in ("overlaps", "edge_clips", "forbidden_text", "clipped_data","model_label_colors"):
            if info[prop]:
                figure_errors.append(f"{prop}={info[prop]}")
        if info["round_markers"]["issues"]:
            figure_errors.append(f"Round marker clearance: {info['round_markers']['issues']}")
        if not options.layout_only:
            info["exports"] = validate_files(key, name, width, height, figure_errors)
        figures[name] = info
        errors.extend(f"{name}: {error}" for error in figure_errors)
        plt.close(f)
    input_matches = check_inputs()
    if len(input_matches) != 11 or not all(input_matches.values()):
        errors.append(f"Unexpected frozen input hashes: {input_matches}")
    sources = [*sorted((ROOT / "scripts").glob("plot_*.py")), ROOT / "scripts/pub_style_v5.py"]
    for source in sources:
        match = TERMS.search(source.read_text(encoding="utf-8"))
        if match:
            errors.append(f"Disallowed plotting source term in {source.name}: {match[0]}")
    report = {"figures": figures, "inputs_matching_manifest": input_matches,
              "plotting_sources_checked": [p.name for p in sources], "errors": errors}
    if not options.layout_only:
        (ROOT / "logs/figure_qa_v5.json").write_text(json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(f"Figures {len(figures)} | frozen input matches {sum(input_matches.values())}/{len(input_matches)}"
          f" | plotting sources {len(sources)} | QA errors {len(errors)}", flush=True)
    for error in errors:
        print(error, flush=True)
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
