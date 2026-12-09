"""Build pure-vector Additional_file_1.pdf (4 pages: Figs. S1-S4) and
Additional_file_3.pdf (2 pages: Supplementary Notes 1-2).
"""

import io
import json
import os
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfmetrics import registerFontFamily
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageBreak,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)

ROOT = Path(os.environ.get("CRC_AUDIT_ROOT", Path(__file__).resolve().parents[3]))
SUPP_FIGS_DIR = Path(os.environ.get("CRC_AUDIT_SUPP_FIGS_DIR", ROOT / "outputs/supp_figures"))
OUT_DIR = Path(os.environ.get("CRC_AUDIT_OUT_DIR", ROOT / "outputs/additional_files"))
OUT_PDF_1 = OUT_DIR / "Additional_file_1.pdf"
OUT_PDF_3 = OUT_DIR / "Additional_file_3.pdf"
META_JSON = Path(
    os.environ.get(
        "CRC_AUDIT_LAYOUT_LOG",
        ROOT / "outputs/logs/additional_files_1_and_3_layout.json",
    )
)

PAGE_W, PAGE_H = A4  # 210 x 297 mm
MARGIN_LR = 16 * mm
CONTENT_W = PAGE_W - 2 * MARGIN_LR  # 178 mm

NAVY = colors.HexColor("#1B365D")
SLATE = colors.HexColor("#24568A")
CHARCOAL = colors.HexColor("#1F2933")
MUTED = colors.HexColor("#52606D")
LIGHT_GRAY = colors.HexColor("#829AB1")
RULE_GRAY = colors.HexColor("#CBD5E1")
SOFT_BG = colors.HexColor("#F4F7FA")

FIGURES = [
    {
        "label": "Fig. S1",
        "pdf": SUPP_FIGS_DIR / "FigS1_diagnostic_classifier_checks.pdf",
        "caption": (
            "<b>Additional file 1: Fig. S1 Cohort eligibility flows and targeted classifier fidelity checks.</b> "
            "<b>A</b> Patient and specimen eligibility flow diagrams for U-CAN (1,063 total → 811 stage II/III → "
            "737 surgical specimens after excluding 74 biopsies → 639 strictly eligible after excluding 98 outside "
            "strict criteria), TCGA-COAD/READ (407 STAR primary stage II/III → 406 PFI-evaluable; 93 PFI events "
            "across full follow-up → 80 within day 1,095), and GSE241101 (96 patients, 98 primary tumors, 286 regions). "
            "<b>B</b> Diagnostic checks for PDSclassifier v1.0.1 (c89a19c): median nearest support-vector distances "
            "in scaled 626-feature space and median maximum RBF kernel similarities before (light orange) and after "
            "(dark orange) ComBat across U-CAN, TCGA, and GSE241101 (top), alongside default call counts (0 PDS1, "
            "35 PDS2, 0 PDS3, 5 Mixed) on the bundled 40-sample <i>testData</i> example (bottom). "
            "<b>C</b> Gene-level univariate hazard ratios (per 1-log<sub>2</sub> expression increase) for all 7 "
            "ColoGuidePro genes comparing Sveen et al. (2012) point estimates with U-CAN stage III (<i>n</i> = 296, "
            "3-year recurrence) and TCGA stage III (<i>n</i> = 179, PFI). "
            "<b>D</b> Aggregate TCGA benchmark for the reconstructed PIANOS workflow (4b29dbb8) comparing predicted "
            "high-risk prevalence across all matched primary tumors (43.3%, 269/621) with the published TCGA cohort "
            "(42.7%, 264/618; left) and endpoint-specific HRs for published DFS versus reconstructed OS, DFI, and PFI (right)."
        ),
    },
    {
        "label": "Fig. S2",
        "pdf": SUPP_FIGS_DIR / "FigS2_score_drift_and_cms_gating_bridge.pdf",
        "caption": (
            "<b>Additional file 1: Fig. S2 Continuous score drift and CMScaller native confidence gating bridge.</b> "
            "<b>A</b> Distribution of scenario-level absolute continuous drift across <i>B</i> = 30 perturbations in "
            "TCGA for vote-based prognostic models (left) and native continuous scores of CMScaller and "
            "PDSclassifier (right). "
            "<b>B</b> Comparison of CMScaller <i>B</i> = 30 hard flips, call-state transitions, and combined changes "
            "under ungated nearest-class assignment (dark gray) versus the native BH FDR &lt; 0.05 confidence gate "
            "(coral) across all feasible U-CAN and TCGA scenarios."
        ),
    },
    {
        "label": "Fig. S3",
        "pdf": SUPP_FIGS_DIR / "FigS3_mc_precision_seed_and_threshold_sensitivity.pdf",
        "caption": (
            "<b>Additional file 1: Fig. S3 Monte Carlo simulation precision, permutation seed stability, and instability "
            "threshold sensitivity.</b> "
            "<b>A</b> Split-half consistency comparing first-half versus second-half hard-flip rates (%) across all 18 "
            "dynamic scenarios with preserved draw sequences (dashed diagonal indicates identity; complete Monte Carlo "
            "standard errors and unstable-set Jaccard values are listed in Additional file 2: Table S4). "
            "<b>B</b> Fixed-matrix permutation seed probe for native R CMScaller across 10 independent random seeds "
            "(20 anchors, 1,000 permutations per sample), displaying per-anchor absolute FDR differences (|ΔFDR|) "
            "relative to the reference seed (horizontal lines span 0 to per-seed maximum; dashed vertical line marks "
            "global maximum 0.0350; 0/171 hard flips and 0/180 state changes). "
            "<b>C</b> Sensitivity of U-CAN 3-year observed recurrence CIF (with 95% Wilson CIs) and stratum sample sizes "
            "to alternative instability thresholds (15%, 20% primary, and 25% hard flips across 200 random <i>B</i> = 30 "
            "draws) for PIANOS, ColoGuideEx, and ColoGuidePro."
        ),
    },
    {
        "label": "Fig. S4",
        "pdf": SUPP_FIGS_DIR / "FigS4_secondary_endpoints_rfs_and_tcga_pfi.pdf",
        "caption": (
            "<b>Additional file 1: Fig. S4 Secondary clinical endpoints: U-CAN 3-year composite RFS and TCGA stage "
            "II/III PFI.</b> "
            "<b>A</b> Mode-specific clinical-covariate-adjusted hazard ratios (left; CMS contrasts reflect nearest-class "
            "calls because native-FDR frozen reference HRs were not estimable) and mode-specific apparent RFS AUC2 "
            "evaluated on each mode's full callable U-CAN denominator (right; original batch, U-CAN 5-fold, and external "
            "TCGA reference; PDSclassifier omitted due to invariant PDS2 predictions). "
            "<b>B</b> Independent evaluation of 1,095-day PFI in TCGA stage II/III (<i>n</i> = 406, 80 events) showing "
            "age- and stage-adjusted hazard ratios (95% CIs), apparent AUC2, and Harrell's C-index across evaluable "
            "classifiers (CRIS NTP [0 calls] and PDSclassifier [invariant PDS2] omitted)."
        ),
    },
]


def register_fonts():
    candidates = [
        Path(os.environ.get("ARIAL_FONT_DIR", "")),
        Path("/System/Library/Fonts/Supplemental"),
        Path("/Library/Fonts"),
        Path("/usr/share/fonts/truetype/msttcorefonts"),
    ]
    font_dir = next((d for d in candidates if d and (d / "Arial.ttf").is_file()), None)
    if font_dir is None:
        raise FileNotFoundError("Arial.ttf not found; set ARIAL_FONT_DIR to a directory containing Arial TrueType fonts.")
    pdfmetrics.registerFont(TTFont("Arial", str(font_dir / "Arial.ttf")))
    pdfmetrics.registerFont(TTFont("Arial-Bold", str(font_dir / "Arial Bold.ttf")))
    pdfmetrics.registerFont(TTFont("Arial-Italic", str(font_dir / "Arial Italic.ttf")))
    pdfmetrics.registerFont(TTFont("Arial-BoldItalic", str(font_dir / "Arial Bold Italic.ttf")))
    registerFontFamily(
        "Arial",
        normal="Arial",
        bold="Arial-Bold",
        italic="Arial-Italic",
        boldItalic="Arial-BoldItalic",
    )


def draw_footer_only(c: canvas.Canvas, page_num: int, total_pages: int):
    c.saveState()
    c.setFont("Arial", 8.0)
    c.setFillColor(LIGHT_GRAY)
    c.drawCentredString(PAGE_W / 2.0, 9.0 * mm, f"Page {page_num} of {total_pages}")
    c.restoreState()


def build_figure_page(fig_info: dict, page_num: int, total_pages: int):
    """Composite native vector figure PDF + vector caption/footer (zero top header)."""
    src_reader = PdfReader(str(fig_info["pdf"]))
    src_page = src_reader.pages[0]
    src_w = float(src_page.mediabox.width)
    src_h = float(src_page.mediabox.height)

    st_cap = ParagraphStyle(
        "FigCap",
        fontName="Arial",
        fontSize=8.5,
        leading=11.8,
        textColor=CHARCOAL,
        alignment=TA_JUSTIFY,
    )
    p_cap = Paragraph(fig_info["caption"], st_cap)
    _, cap_h = p_cap.wrap(CONTENT_W, 120 * mm)

    caption_bottom_y = 15.5 * mm
    caption_top_y = caption_bottom_y + cap_h
    divider_y = caption_top_y + 3.2 * mm
    fig_area_bottom_y = divider_y + 3.2 * mm
    fig_area_top_y = PAGE_H - 12.0 * mm  # clean top margin with no header text
    fig_area_h = fig_area_top_y - fig_area_bottom_y
    fig_area_w = CONTENT_W

    scale = min(fig_area_w / src_w, fig_area_h / src_h)
    placed_w = src_w * scale
    placed_h = src_h * scale

    tx = (PAGE_W - placed_w) / 2.0
    extra_v = fig_area_h - placed_h
    ty = fig_area_bottom_y + extra_v * 0.50

    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=A4)
    draw_footer_only(c, page_num, total_pages)
    c.setStrokeColor(RULE_GRAY)
    c.setLineWidth(0.55)
    c.line(MARGIN_LR, divider_y, PAGE_W - MARGIN_LR, divider_y)
    p_cap.drawOn(c, MARGIN_LR, caption_bottom_y)
    c.showPage()
    c.save()

    base_page = PdfReader(io.BytesIO(buf.getvalue())).pages[0]
    llx = float(src_page.mediabox.left)
    lly = float(src_page.mediabox.bottom)
    op = Transformation().translate(-llx, -lly).scale(scale, scale).translate(tx, ty)
    base_page.merge_transformed_page(src_page, op, over=True)

    return base_page, {
        "label": fig_info["label"],
        "page": page_num,
        "source_pdf": fig_info["pdf"].name,
        "placed_mm": [round(placed_w * 25.4 / 72, 2), round(placed_h * 25.4 / 72, 2)],
        "scale": round(scale, 4),
        "caption_height_mm": round(cap_h * 25.4 / 72, 2),
        "top_margin_mm": round((PAGE_H - (ty + placed_h)) * 25.4 / 72, 2),
        "gap_above_divider_mm": round((ty - divider_y) * 25.4 / 72, 2),
    }


def build_additional_file_1():
    writer = PdfWriter()
    layouts = []
    total_pages = len(FIGURES)
    for idx, fig_info in enumerate(FIGURES, start=1):
        page_obj, layout = build_figure_page(fig_info, page_num=idx, total_pages=total_pages)
        writer.add_page(page_obj)
        layouts.append(layout)
    writer.add_metadata(
        {
            "/Title": "Additional file 1: Supplementary Figures S1-S4",
            "/Author": "Bo Chen et al.",
            "/Subject": "Supplementary figures for colorectal cancer transcriptomic classifier deployment study",
        }
    )
    OUT_PDF_1.parent.mkdir(parents=True, exist_ok=True)
    with OUT_PDF_1.open("wb") as f:
        writer.write(f)
    return {
        "output_pdf": str(OUT_PDF_1),
        "bytes": OUT_PDF_1.stat().st_size,
        "total_pages": total_pages,
        "figure_layouts": layouts,
    }


def build_additional_file_3():
    """Build standalone 2-page Additional_file_3.pdf containing Supplementary Notes 1 and 2."""
    buf = io.BytesIO()
    total_pages = 2

    def on_page(canv, doc):
        draw_footer_only(canv, doc.page, total_pages)

    doc = BaseDocTemplate(
        buf,
        pagesize=A4,
        leftMargin=MARGIN_LR,
        rightMargin=MARGIN_LR,
        topMargin=16.0 * mm,
        bottomMargin=16.5 * mm,
    )
    frame = Frame(
        MARGIN_LR,
        16.5 * mm,
        CONTENT_W,
        PAGE_H - 16.0 * mm - 16.5 * mm,
        leftPadding=0,
        rightPadding=0,
        topPadding=0,
        bottomPadding=0,
    )
    doc.addPageTemplates([PageTemplate(id="notes", frames=[frame], onPage=on_page)])

    st_kicker = ParagraphStyle(
        "Kicker",
        fontName="Arial-Bold",
        fontSize=8.8,
        leading=11.5,
        textColor=SLATE,
        spaceAfter=2,
    )
    st_ms_title = ParagraphStyle(
        "MsTitle",
        fontName="Arial-Italic",
        fontSize=8.5,
        leading=11.2,
        textColor=MUTED,
        spaceAfter=6,
    )
    st_h1 = ParagraphStyle(
        "NoteH1",
        fontName="Arial-Bold",
        fontSize=12.0,
        leading=15.5,
        textColor=NAVY,
        spaceBefore=1,
        spaceAfter=6,
        keepWithNext=True,
    )
    st_body = ParagraphStyle(
        "NoteBody",
        fontName="Arial",
        fontSize=9.2,
        leading=13.6,
        textColor=CHARCOAL,
        alignment=TA_JUSTIFY,
        spaceAfter=6.0,
    )
    st_tbl_hdr = ParagraphStyle(
        "TblHdr",
        fontName="Arial-Bold",
        fontSize=8.3,
        leading=10.8,
        textColor=NAVY,
    )
    st_tbl_cell = ParagraphStyle(
        "TblCell",
        fontName="Arial",
        fontSize=8.1,
        leading=10.8,
        textColor=CHARCOAL,
    )
    st_tbl_note = ParagraphStyle(
        "TblNote",
        fontName="Arial-Italic",
        fontSize=8.0,
        leading=10.8,
        textColor=MUTED,
        spaceBefore=4,
    )

    story = []

    # ---- Page 1: Supplementary Note 1 ----
    story.append(Paragraph("ADDITIONAL FILE 3  |  SUPPLEMENTARY NOTES", st_kicker))
    story.append(
        Paragraph(
            "Peer-cohort dependence, reference transportability, and multiregional context in "
            "single-patient deployment of colorectal cancer transcriptomic classifiers",
            st_ms_title,
        )
    )
    story.append(
        Paragraph("Supplementary Note 1: Diagnostic evaluation of PDSclassifier v1.0.1 (c89a19c)", st_h1)
    )
    story.append(
        Paragraph(
            "<b>Release and runtime environment.</b> PDSclassifier was evaluated at pinned GitHub commit "
            "<font name='Arial-Bold'>c89a19c891185f7806848a990571423d6a32d2a8</font> (package version "
            "<font name='Arial-Bold'>v1.0.1</font>) by sourcing <i>PDSpredict.R</i> and loading the bundled "
            "<i>sysdata.rda</i> model objects in R 4.4.2 (GSVA 2.0.7, sva 3.54.0, kernlab 0.9-33, caret 7.0-1). "
            "Across all three cohorts, every callable specimen in U-CAN (607/639), TCGA-COAD/READ (371/406), and "
            "GSE241101 (91/96 jointly called patients) was assigned to PDS2, with remaining specimens labeled Mixed "
            "(maximum class probability &lt; 0.6).",
            st_body,
        )
    )
    story.append(
        Paragraph(
            "<b>Bundled example and GSVA version check.</b> Running the unmodified bundled 40-sample "
            "<i>testData</i> object at the default threshold (0.6) yielded <b>0 PDS1, 35 PDS2, 0 PDS3, and "
            "5 Mixed</b> calls; before thresholding, PDS2 was the highest-probability class for all 40 samples. "
            "To test whether changes in GSVA 2.0.7 explained this pattern, we reproduced the ssGSEA arithmetic "
            "from archived GSVA v1.42.0 source code and passed the resulting pathway scores into the identical "
            "ComBat and SVM pipeline. Output probabilities matched GSVA 2.0.7 within machine precision "
            "(maximum absolute probability difference 6.66 × 10<sup>−16</sup>), producing identical class calls.",
            st_body,
        )
    )
    story.append(
        Paragraph(
            "<b>RBF SVM geometry and training-scale positive control.</b> Inspecting the serialized radial "
            "basis function (RBF) SVM in its scaled 626-pathway feature space (σ = 0.0009291667) showed that "
            "external pathway profiles sat far from the training support vectors. Before ComBat adjustment, the "
            "median Euclidean distance to the nearest support vector was <b>128.48</b> in U-CAN and <b>398.31</b> "
            "in TCGA, yielding median maximum RBF kernel similarities of <b>2.18 × 10<sup>−7</sup></b> and "
            "<b>9.52 × 10<sup>−65</sup></b>, respectively. As a result, U-CAN pairwise SVM decision medians "
            "(<b>0.627003</b>, <b>0.027267</b>, and <b>−0.256280</b>) matched the model's intercept-only baseline "
            "(0.627003, 0.027267, and −0.256280). ComBat reduced median nearest support-vector distances to "
            "<b>72.63</b> (U-CAN) and <b>72.51</b> (TCGA), raising median maximum kernel similarities to "
            "<b>0.00744</b> and <b>0.00756</b>, which remained within the PDS2/Mixed region. When the authors' "
            "bundled training pathway matrix was supplied directly to the same frozen SVM, all three classes were "
            "recovered (<b>34 PDS1, 47 PDS2, and 44 PDS3</b>), confirming that the saved classifier weights were intact.",
            st_body,
        )
    )

    n1_rows = [
        [
            Paragraph("Check", st_tbl_hdr),
            Paragraph("Input / cohort", st_tbl_hdr),
            Paragraph("Observed output", st_tbl_hdr),
            Paragraph("Summary", st_tbl_hdr),
        ],
        [
            Paragraph("Bundled demo<br/>(threshold = 0.6)", st_tbl_cell),
            Paragraph("40-sample <i>testData</i>", st_tbl_cell),
            Paragraph("0 PDS1 / 35 PDS2 / 0 PDS3 / 5 Mixed<br/>(40/40 max-probability PDS2)", st_tbl_cell),
            Paragraph("Single-class concentration present in bundled package demo", st_tbl_cell),
        ],
        [
            Paragraph("GSVA v1.42.0 arithmetic<br/>vs. GSVA v2.0.7", st_tbl_cell),
            Paragraph("40-sample <i>testData</i>", st_tbl_cell),
            Paragraph("Max |Δprob| = 6.66 × 10<sup>−16</sup>;<br/>identical calls", st_tbl_cell),
            Paragraph("Not attributable to GSVA 2.0.7 ssGSEA implementation", st_tbl_cell),
        ],
        [
            Paragraph("RBF SVM geometry<br/>(626 scaled features;<br/>σ = 0.0009291667)", st_tbl_cell),
            Paragraph("U-CAN (<i>n</i> = 639)<br/>TCGA (<i>n</i> = 406)", st_tbl_cell),
            Paragraph(
                "Pre-ComBat dist: 128.48 / 398.31<br/>"
                "Pre-ComBat max RBF: 2.18×10<sup>−7</sup> / 9.52×10<sup>−65</sup><br/>"
                "Post-ComBat dist: 72.63 / 72.51<br/>"
                "Post-ComBat max RBF: 0.00744 / 0.00756",
                st_tbl_cell,
            ),
            Paragraph("Pre-ComBat U-CAN pairwise decision medians match intercept-only baseline", st_tbl_cell),
        ],
        [
            Paragraph("Direct SVM positive<br/>control", st_tbl_cell),
            Paragraph("Bundled training<br/>pathway matrix", st_tbl_cell),
            Paragraph("34 PDS1 / 47 PDS2 / 44 PDS3", st_tbl_cell),
            Paragraph("Frozen SVM separates all three subtypes on native training scale", st_tbl_cell),
        ],
    ]
    n1_tbl = Table(n1_rows, colWidths=[37 * mm, 31 * mm, 56 * mm, 54 * mm], repeatRows=1)
    n1_tbl.setStyle(
        TableStyle(
            [
                ("LINEABOVE", (0, 0), (-1, 0), 1.1, NAVY),
                ("LINEBELOW", (0, 0), (-1, 0), 0.7, NAVY),
                ("LINEBELOW", (0, -1), (-1, -1), 1.1, NAVY),
                ("LINEBELOW", (0, 1), (-1, -2), 0.35, RULE_GRAY),
                ("BACKGROUND", (0, 0), (-1, 0), SOFT_BG),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("TOPPADDING", (0, 0), (-1, -1), 4.2),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4.2),
                ("LEFTPADDING", (0, 0), (-1, -1), 4.0),
                ("RIGHTPADDING", (0, 0), (-1, -1), 4.0),
            ]
        )
    )
    story.append(Spacer(1, 2.5 * mm))
    story.append(n1_tbl)
    story.append(Spacer(1, 4.0 * mm))
    story.append(
        Paragraph(
            "These observations describe the behavior of the tested PDSclassifier v1.0.1 release (commit "
            "c89a19c) under R 4.4.2 and do not evaluate the underlying PDS1–3 colorectal cancer subtyping framework.",
            st_body,
        )
    )

    story.append(PageBreak())

    # ---- Page 2: Supplementary Note 2 ----
    story.append(Paragraph("ADDITIONAL FILE 3  |  SUPPLEMENTARY NOTES", st_kicker))
    story.append(Paragraph("Supplementary Note 2: Maintainer correspondence record", st_h1))
    story.append(
        Paragraph(
            "On December 5, 2026, we sent technical verification inquiries to the corresponding authors and "
            "package maintainers of PIANOS and PDSclassifier regarding cohort denominators, bundled example "
            "outputs, and recommended single-sample RNA-seq preprocessing. Personal email addresses are omitted "
            "from this summary.",
            st_body,
        )
    )

    n2_rows = [
        [
            Paragraph("Classifier &amp; commit", st_tbl_hdr),
            Paragraph("Date &amp; recipients", st_tbl_hdr),
            Paragraph("Questions sent", st_tbl_hdr),
            Paragraph("Status", st_tbl_hdr),
        ],
        [
            Paragraph(
                "<b>PIANOS</b><br/>Commit:<br/>4b29dbb846859d8c<br/>5de12966e028b647<br/>415bcc60",
                st_tbl_cell,
            ),
            Paragraph("December 5, 2026<br/>Corresponding authors<br/>(redacted)", st_tbl_cell),
            Paragraph(
                "(1) Public TCGA-COAD/READ sample inclusion list, per-sample risk labels or vote scores, and DFS "
                "derivation to compare Supplementary Data 10 (worksheet S10: 264/618 high-risk) with our matched "
                "primary-tumor reconstruction (269/621);<br/>"
                "(2) Recommended entry point, expression scale, and frozen reference preprocessing for scoring "
                "individual RNA-seq samples (<i>N</i> = 1).",
                st_tbl_cell,
            ),
            Paragraph("Inquiry sent on December 5, 2026; response pending at the time of submission.", st_tbl_cell),
        ],
        [
            Paragraph(
                "<b>PDSclassifier v1.0.1</b><br/>Commit:<br/>c89a19c891185f78<br/>06848a990571423d<br/>6a32d2a8",
                st_tbl_cell,
            ),
            Paragraph("December 5, 2026<br/>Package maintainers &amp;<br/>corresponding authors<br/>(redacted)", st_tbl_cell),
            Paragraph(
                "(1) Whether the 0 PDS1 / 35 PDS2 / 0 PDS3 / 5 Mixed call distribution (40/40 pre-threshold PDS2) "
                "is expected for the bundled 40-sample <i>testData</i> example at commit c89a19c;<br/>"
                "(2) Recommended expression scale, gene-identifier mapping, and reference preprocessing for "
                "single-sample external bulk RNA-seq.",
                st_tbl_cell,
            ),
            Paragraph("Inquiry sent on December 5, 2026; response pending at the time of submission.", st_tbl_cell),
        ],
    ]
    n2_tbl = Table(n2_rows, colWidths=[34 * mm, 29 * mm, 76 * mm, 39 * mm], repeatRows=1)
    n2_tbl.setStyle(
        TableStyle(
            [
                ("LINEABOVE", (0, 0), (-1, 0), 1.1, NAVY),
                ("LINEBELOW", (0, 0), (-1, 0), 0.7, NAVY),
                ("LINEBELOW", (0, -1), (-1, -1), 1.1, NAVY),
                ("LINEBELOW", (0, 1), (-1, -2), 0.35, RULE_GRAY),
                ("BACKGROUND", (0, 0), (-1, 0), SOFT_BG),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("TOPPADDING", (0, 0), (-1, -1), 4.8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4.8),
                ("LEFTPADDING", (0, 0), (-1, -1), 4.0),
                ("RIGHTPADDING", (0, 0), (-1, -1), 4.0),
            ]
        )
    )
    story.append(Spacer(1, 2.0 * mm))
    story.append(n2_tbl)
    story.append(
        Paragraph(
            "Complete R session details (R 4.4.2, GSVA 2.0.7, sva 3.54.0, kernlab 0.9-33, caret 7.0-1) "
            "and reproducible code for the 40-sample example accompanied the PDSclassifier inquiry.",
            st_tbl_note,
        )
    )

    doc.build(story)
    pdf_bytes = buf.getvalue()
    pages = len(PdfReader(io.BytesIO(pdf_bytes)).pages)
    assert pages == 2, f"Expected strictly 2 pages for Additional_file_3.pdf, got {pages}"
    OUT_PDF_3.parent.mkdir(parents=True, exist_ok=True)
    OUT_PDF_3.write_bytes(pdf_bytes)
    return {
        "output_pdf": str(OUT_PDF_3),
        "bytes": OUT_PDF_3.stat().st_size,
        "total_pages": pages,
    }


def main():
    register_fonts()
    info1 = build_additional_file_1()
    info3 = build_additional_file_3()
    summary = {"additional_file_1": info1, "additional_file_3": info3}
    META_JSON.parent.mkdir(parents=True, exist_ok=True)
    META_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
