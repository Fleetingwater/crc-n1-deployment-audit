"""Shared locked-data reader and manuscript figure formatting."""
import os
from functools import lru_cache
from pathlib import Path
import json
import re

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(os.environ.get("CRC_AUDIT_DATA_DIR", ROOT.parent / "data/derived_tables"))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "logs/mpl_cache"))
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, font_manager
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd

INK, NEUTRAL, PALE, GRID = "#1F2933", "#64748B", "#F7F9FB", "#E8EDF2"
BORDER = "#D5DCE4"
NAVY, NAVY_MID, NAVY_LT = "#24568A", "#5B8DBE", "#C9DDF0"
ROW_SHADE = "#F6F8FA"
HARD_COL, ANY_COL = NAVY, "#89A7C2"
STEEL_BLUE = "#3B6B9A"
PANEL_LABEL_CASE = "upper"
PANEL_FONT_SIZE = 10.0
ORANGE, ORANGE_MID, ORANGE_LT = "#C8552E", "#E08666", "#F5D3C6"
GREEN, GREEN_MID, GREEN_LT = "#1B7F67", "#52AD97", "#C7E8DF"
STATUS = ("#B84233", "#64748B", "#DCE3EC")
CMS_COLORS = ("#E69F00", "#2B5C8F", "#CC79A7", "#1B7F67", "#B8C0C8")
PROG = ("PIANOS", "ColoGuideEx", "ColoGuidePro")
CONTROLS = ("3-GPS", "Chen 16-GP", "CRIS k-TSP", "iCMS.SSC")
NAMES = {
    "1": "Fig1_study_design_taxonomy_and_invariance",
    "2": "Fig2_peer_batch_and_composition_perturbation",
    "3": "Fig3_reference_transportability_and_delta_auc",
    "4": "Fig4_ucan_3yr_cif_stability_strata",
    "5": "Fig5_multiregion_and_audit_protocol",
    "S1": "FigS1_diagnostic_classifier_checks",
    "S2": "FigS2_score_drift_and_cms_gating_bridge",
    "S3": "FigS3_mc_precision_seed_and_threshold_sensitivity",
    "S4": "FigS4_secondary_endpoints_rfs_and_tcga_pfi",
}
TERMS = re.compile("|".join((
    "para" + "dox", "col" + "lapse", "misclassification[ _-]+cost", "real[ _-]+world",
    "silent[ _-]+failure", "calibration[ _-]+drift", "global[ _-]+first",
    "proven[ _-]+(?:improvement|degradation)",
)), re.I)
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "text.usetex": False,
    "font.size": 6.5, "text.color": INK, "axes.labelcolor": INK,
    "axes.titlesize": 7.5, "axes.titleweight": "bold", "axes.labelsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK,
    "axes.linewidth": .6, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .6,
    "ytick.major.width": .6, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.color": INK, "ytick.color": INK, "legend.fontsize": 6.5,
    "legend.frameon": False, "legend.borderaxespad": 0, "savefig.facecolor": "white",
    "figure.facecolor": "white", "axes.unicode_minus": True,
})


@lru_cache(maxsize=None)
def data(key):
    if key.startswith("T"):
        p, = (SOURCE / "main_tables").glob(f"Table{key[1:]}_*.tsv")
    else:
        d = "supp_figure_data" if key.startswith("S") else "figure_data"
        p, = (SOURCE / d).glob(f"fig{key}_*.csv")
    return pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",",
                       encoding="utf-8-sig", low_memory=False)


def sub(frame, **where):
    for field, value in where.items():
        frame = frame[frame[field].isin(value)] if isinstance(value, (tuple, list, set)) else frame[frame[field].eq(value)]
    return frame


def one(frame, **where):
    out = sub(frame, **where)
    if len(out) != 1:
        raise ValueError((where, len(out)))
    return out.iloc[0]


def maybe(frame, **where):
    out = sub(frame, **where)
    if len(out) > 1:
        raise ValueError((where, len(out)))
    return out.iloc[0] if len(out) else None


def model_color(name, light=False):
    if name in PROG:
        return NAVY_LT if light else NAVY
    if name in CONTROLS:
        return GREEN_LT if light else GREEN
    if name.startswith(("CMScaller", "CRIS NTP", "PDSclassifier")):
        return ORANGE_LT if light else ORANGE
    return PALE if light else NEUTRAL


def mix(color, amount, base="white"):
    a = np.clip(amount, 0, 1)
    return colors.to_hex(np.asarray(colors.to_rgb(base)) * (1-a) + np.asarray(colors.to_rgb(color)) * a)


def make(key, height):
    width = 175 if key.startswith("S") else 183
    f = plt.figure(figsize=(width/25.4, height/25.4))
    f._publication = (key, width, height)
    return f


def pos(f, x, y, w=0, h=0):
    _, width, height = f._publication
    return (x/width, y/height, w/width, h/height)


def ax(f, x, y, w, h, mute=False):
    a = f.add_axes(pos(f,x,y,w,h))
    if mute:
        a.set_axis_off()
    return a


def note(f, x, y, text, size=6.5, color=INK, weight="normal", ha="left", va="center", **kwargs):
    u,v,_,_ = pos(f,x,y)
    if any(symbol in text for symbol in "◇◆△"):
        kwargs.setdefault("fontfamily","DejaVu Sans")
    return f.text(u,v,text,fontsize=size,color=color,fontweight=weight,ha=ha,va=va,**kwargs)


def panel(f,x,y,letter):
    label=letter.upper() if PANEL_LABEL_CASE=="upper" else letter.lower()
    note(f,x,min(y,f._publication[2]-5.1),label,size=PANEL_FONT_SIZE,weight="bold",va="top",fontfamily="Arial")


def frame(a, xlim, ylim, ticks, xlabel=None, grid=True, left=True):
    a.set(xlim=xlim,ylim=ylim,xticks=ticks,yticks=[])
    a.spines["left"].set_visible(left)
    a.tick_params(axis="x",pad=2)
    if xlabel:
        a.set_xlabel(xlabel,labelpad=3)
    if grid:
        a.set_axisbelow(True)
        a.xaxis.grid(True,color=GRID,lw=.4)
    return a


def marker(a, x, y, lo, hi, color, shape="o", hollow=False, size=3.8, linestyle="-", zorder=3, ci_width=.8):
    if not np.isfinite(x):
        return
    if np.isfinite(lo) and np.isfinite(hi):
        a.plot([lo,hi],[y,y],color=color,lw=ci_width,linestyle=linestyle,zorder=zorder)
    a.plot(x,y,marker=shape,markersize=size,linestyle="none",markerfacecolor="white" if hollow else color,
           markeredgecolor=color,markeredgewidth=.65,zorder=zorder+1)


def pct(x, digits=1):
    return f"{100*x:.{digits}f}%" if pd.notna(x) else "—"


def fmt(x, digits=2):
    return f"{x:.{digits}f}" if pd.notna(x) else "—"


def signed(x,digits=3):
    if not pd.notna(x):
        return "—"
    return f"{x:+.{digits}f}".replace("-","−")


def box(a,x,y,w,h,fill,edge=GRID):
    patch=FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.012,rounding_size=0.08",
                        facecolor=fill,edgecolor=edge,linewidth=.65)
    a.add_patch(patch)


def display(name):
    return {"CMScaller native FDR":"CMS (FDR)", "CMScaller nearest":"CMS (nearest)",
            "CRIS NTP exclude NOXO1":"CRIS (−NOXO1)", "PDSclassifier":"PDSclassifier",
            "CRIS NTP native BH FDR <0.2":"CRIS NTP (FDR)"}.get(name,name)


def swatches(a,y,items, *, w=2.3, h=2.25, dy=0):
    from matplotlib.patches import Rectangle
    for x,label,color in items:
        a.add_patch(Rectangle((x,y+dy-h/2),w,h,fc=color,ec=BORDER,lw=.35))
        a.text(x+w+1,y,label,va="center",size=6.5)


def row_bands(a,rows,half_height=.5):
    for i,y in enumerate(rows):
        if i%2==0:
            a.axhspan(y-half_height,y+half_height,color=ROW_SHADE,lw=0,zorder=0)


def point_key(f,y,items):
    for x,label,color in items:
        note(f,x,y,"●",color=color)
        note(f,x+2.35,y,label)


def ramp_key(f,x,y,width,cmap,left,right,height=1.1):
    key=ax(f,x,y,width,height,mute=True)
    key.imshow(np.linspace(0,1,128)[None,:],cmap=cmap,vmin=0,vmax=1,aspect="auto",interpolation="nearest")
    note(f,x-1.0,y+height/2,left,ha="right",size=6.5)
    note(f,x+width+1.0,y+height/2,right,size=6.5)


def texts(f):
    found,seen=[],set()

    def add(t):
        if t.get_visible() and t.get_text().strip() and id(t) not in seen:
            seen.add(id(t))
            found.append(t)

    for t in f.texts:
        add(t)
    for a in f.axes:
        if not a.get_visible():
            continue
        for t in [*a.texts,a.title,a._left_title,a._right_title]:
            add(t)
        if a.axison:
            for axis in (a.xaxis,a.yaxis):
                if not axis.get_visible():
                    continue
                add(axis.label)
                add(axis.offsetText)
                view=sorted(axis.get_view_interval())
                for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                    if view[0]-1e-9 <= tick.get_loc() <= view[1]+1e-9:
                        add(tick.label1)
                        add(tick.label2)
        leg=a.get_legend()
        if leg:
            for t in [*leg.get_texts(),leg.get_title()]:
                add(t)
    for legend in f.legends:
        for t in [*legend.get_texts(),legend.get_title()]:
            add(t)
    return found


def audit(f):
    f.canvas.draw()
    r=f.canvas.get_renderer()
    bounds=[]
    bad_words=[]
    edges=[]
    for t in texts(f):
        statement=t.get_text()
        if TERMS.search(statement) or "*" in statement:
            bad_words.append(statement)
        p=t.get_window_extent(renderer=r)
        if p.width>0 and p.height>0:
            if min(p.x0,p.y0) < -.3 or p.x1>f.bbox.width+.3 or p.y1>f.bbox.height+.3:
                edges.append(statement)
            bounds.append((statement,p))
    overlaps=[]
    for i,(la,a) in enumerate(bounds):
        for lb,b in bounds[:i]:
            dx=min(a.x1,b.x1)-max(a.x0,b.x0)
            dy=min(a.y1,b.y1)-max(a.y0,b.y0)
            if dx>0 and dy>0:
                frac=dx*dy/min(a.width*a.height,b.width*b.height)
                if frac>.05:
                    overlaps.append([lb,la,round(frac,3)])
    return {"key":f._publication[0],"width_mm":f._publication[1],"height_mm":f._publication[2],
            "visible_text_items":len(bounds),"overlaps":overlaps,"edge_clips":edges,"forbidden_text":bad_words,
            "font":Path(font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]))).name}


def export(f):
    key=f._publication[0]
    name=NAMES[key]
    folder=ROOT/("supp_figures" if key.startswith("S") else "main_figures")
    result=audit(f)
    (ROOT/"logs"/f"{name}_bounds.json").write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    for ext in ("pdf","svg","png"):
        f.savefig(folder/f"{name}.{ext}",dpi=600)
    f.savefig(ROOT/"review_pngs"/f"{name}.png",dpi=220)
    plt.close(f)
    print(f"{name}: {len(result['overlaps'])} overlapping label pairs, {len(result['edge_clips'])} edge clips")
