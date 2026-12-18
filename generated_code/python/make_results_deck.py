import csv
from copy import deepcopy
import json
import os
import shutil
import tempfile
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import PP_PLACEHOLDER
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.xmlchemy import OxmlElement
from pptx.util import Inches, Pt


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "potential_test"
TEMPLATE = ROOT / "EWCSPH_Cylinder_Flow_Presentation.pptx"
DECK = RESULTS / "EWCSPH_Results_Dec2026.pptx"
LATEST = RESULTS / "EWCSPH_Results_Dec2026_latest.pptx"
CONTENT_LAYOUT = 2
TITLE_PLACEHOLDER = 102
BODY_FONT_SIZE = 15
HEADER_FONT_SIZE = 14
TABLE_LINE = "B7B7B7"
_NOTES_BODY_XML = None

P_CASES = (
    ("P0", 0.1, 180, 20),
    ("P1", 0.0, 180, 20),
    ("P2", 0.1, 360, 20),
    ("P3", 0.1, 180, 40),
)
C_CASES = (
    ("C0", 0.1, 0.0, 180),
    ("C1", 0.0, 0.0, 180),
    ("C2", 0.1, 0.01, 180),
    ("C3", 0.1, 0.0, 360),
    ("C4", 0.0, 0.0, 360),
)


def read_csv_rows(path):
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8-sig") as source:
        return list(csv.DictReader(source))


def load_json(path, default):
    if not path.is_file():
        return default
    with path.open(encoding="utf-8") as source:
        return json.load(source)


def part_a_data():
    state = load_json(RESULTS / "run_state.json", {})
    summary_rows = {
        row["case"]: row
        for row in read_csv_rows(RESULTS / "comparison" / "P_summary.csv")
    }
    return state, summary_rows


def part_b_data():
    rows = read_csv_rows(ROOT / "control_test" / "comparison" / "C_summary.csv")
    by_case = {
        Path(row.get("folder", "")).name: row
        for row in rows
        if Path(row.get("folder", "")).name in {case[0] for case in C_CASES}
    }
    return by_case


def set_rich_paragraph(paragraph, segments, font_size, bold=False):
    paragraph.clear()
    paragraph.alignment = PP_ALIGN.CENTER
    for segment in segments if isinstance(segments, list) else [segments]:
        if isinstance(segment, tuple):
            text = segment[0]
            subscript = segment[1] if len(segment) > 1 else False
            superscript = segment[2] if len(segment) > 2 else False
        else:
            text, subscript, superscript = str(segment), False, False
        run = paragraph.add_run()
        run.text = text
        run.font.size = Pt(font_size)
        run.font.bold = bold
        run.font.subscript = subscript
        run.font.superscript = superscript


def set_cell(cell, value, header=False):
    cell.text = ""
    cell.fill.solid()
    cell.fill.fore_color.rgb = RGBColor(255, 255, 255)
    cell.margin_left = Inches(0.07)
    cell.margin_right = Inches(0.07)
    cell.margin_top = Inches(0.025)
    cell.margin_bottom = Inches(0.025)
    cell.vertical_anchor = MSO_ANCHOR.MIDDLE
    segments = value if isinstance(value, list) else [str(value)]
    set_rich_paragraph(cell.text_frame.paragraphs[0], segments, HEADER_FONT_SIZE if header else BODY_FONT_SIZE, header)
    cell.text_frame.word_wrap = True
    tc_pr = cell._tc.get_or_add_tcPr()
    for edge in ("lnL", "lnR", "lnT", "lnB"):
        line = OxmlElement(f"a:{edge}")
        line.set("w", "6350")
        fill = OxmlElement("a:solidFill")
        color = OxmlElement("a:srgbClr")
        color.set("val", TABLE_LINE)
        fill.append(color)
        line.append(fill)
        dash = OxmlElement("a:prstDash")
        dash.set("val", "solid")
        line.append(dash)
        tc_pr.append(line)


def add_table(slide, headers, rows, x, y, width, row_height, column_widths=None):
    table_shape = slide.shapes.add_table(
        len(rows) + 1, len(headers), Inches(x), Inches(y), Inches(width),
        Inches(row_height * (len(rows) + 1)),
    )
    table = table_shape.table
    if column_widths:
        total = sum(column_widths)
        for index, col_width in enumerate(column_widths):
            table.columns[index].width = Inches(width * col_width / total)
    table.rows[0].height = Inches(row_height)
    for row_index, row in enumerate([headers] + rows):
        if row_index > 0:
            table.rows[row_index].height = Inches(row_height)
        for col_index, value in enumerate(row):
            set_cell(table.cell(row_index, col_index), value, header=(row_index == 0))
    return table_shape


def add_body_text(slide, paragraphs, x=0.8, y=3.45, width=11.8, height=2.2, font_size=16):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(width), Inches(height))
    frame = box.text_frame
    frame.clear()
    frame.word_wrap = True
    for index, paragraph_text in enumerate(paragraphs):
        paragraph = frame.paragraphs[0] if index == 0 else frame.add_paragraph()
        paragraph.text = paragraph_text
        paragraph.level = 0
        paragraph.space_after = Pt(11)
        for run in paragraph.runs:
            run.font.size = Pt(font_size)
    return box


def add_table_caption(slide, text, x, y, width):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(width), Inches(0.24))
    frame = box.text_frame
    frame.clear()
    frame.word_wrap = False
    paragraph = frame.paragraphs[0]
    paragraph.text = text
    for run in paragraph.runs:
        run.font.size = Pt(13)
        run.font.bold = True
    return box


def add_bullets(slide, bullets):
    box = slide.shapes.add_textbox(Inches(1.0), Inches(1.65), Inches(11.3), Inches(4.8))
    frame = box.text_frame
    frame.clear()
    frame.word_wrap = True
    for index, text in enumerate(bullets):
        paragraph = frame.paragraphs[0] if index == 0 else frame.add_paragraph()
        paragraph.text = f"•  {text}"
        paragraph.space_after = Pt(22)
        for run in paragraph.runs:
            run.font.size = Pt(19)


def add_notes(slide, text):
    global _NOTES_BODY_XML
    notes_slide = slide.notes_slide
    if notes_slide.notes_text_frame is None:
        if _NOTES_BODY_XML is None:
            default = Presentation()
            sample = default.slides.add_slide(default.slide_layouts[6]).notes_slide
            body = next(
                placeholder for placeholder in sample.placeholders
                if placeholder.placeholder_format.type == PP_PLACEHOLDER.BODY
            )
            _NOTES_BODY_XML = deepcopy(body._element)
        notes_slide.shapes._spTree.insert_element_before(deepcopy(_NOTES_BODY_XML), "p:extLst")
    notes_slide.notes_text_frame.text = text


def add_slide(prs, title, notes):
    slide = prs.slides.add_slide(prs.slide_layouts[CONTENT_LAYOUT])
    slide.placeholders[TITLE_PLACEHOLDER].text = title
    add_notes(slide, notes)
    return slide


def preferred_figure_path(figure_path):
    figure_path = Path(figure_path)
    if figure_path.parent.name == "comparison":
        deck_copy = figure_path.parent.parent / "comparison_deck" / figure_path.name
        if deck_copy.is_file():
            return deck_copy
    return figure_path


def add_figure(prs, title, figure_path, notes):
    slide = add_slide(prs, title, notes)
    figure_path = preferred_figure_path(figure_path)
    if not figure_path.is_file():
        add_body_text(slide, ["Awaiting completed-case data."], x=1.0, y=3.1, width=11.2, height=0.7, font_size=17)
        return slide
    max_width = Inches(12.0)
    max_height = Inches(5.35)
    with Image.open(figure_path) as image:
        aspect = image.width / image.height
    width = max_width
    height = int(width / aspect)
    if height > max_height:
        height = max_height
        width = int(height * aspect)
    left = int((prs.slide_width - width) / 2)
    top = Inches(1.25) + int((max_height - height) / 2)
    slide.shapes.add_picture(str(figure_path), left, top, width=width, height=height)
    return slide


def part_a_slides(prs):
    state, summary = part_a_data()
    finished_rows = [
        row for case, row in summary.items()
        if state.get(case, {}).get("status") == "finished"
    ]
    stable_finished_rows = [row for row in finished_rows if row["case"] != "P1"]

    def best_row(key, minimum=True):
        candidates = []
        for row in stable_finished_rows:
            value = row.get(key)
            if value not in (None, ""):
                number = float(value)
                if number == number:
                    candidates.append((number, row))
        if not candidates:
            return None
        return (min if minimum else max)(candidates, key=lambda item: item[0])

    headers = [
        "Case",
        "δ",
        [("N", False, False), ("θ", True, False)],
        [("c", False, False), ("0", True, False), "/U∞"],
        [("t", False, False), ("*", False, True), ("end", True, False)],
        "wall clock [s]",
        "status",
    ]
    rows = []
    for case, delta, ntheta, c0_ratio in P_CASES:
        case_state = state.get(case, {})
        info = summary.get(case, {})
        t_end = case_state.get("tstar_end", info.get("tstar_end", ""))
        wall = case_state.get("wall_clock_s", info.get("wall_clock_s", ""))
        status = case_state.get("status", "running")
        rows.append([
            case, f"{delta:g}", str(ntheta), str(c0_ratio),
            f"{float(t_end):.2f}" if t_end not in ("", None) else "",
            f"{float(wall):.1f}" if wall not in ("", None) else "",
            status,
        ])
    slide = add_slide(
        prs,
        "Free-slip Re=2000 scenarios",
        "I compare four free-slip cases at Re=2000, changing δ, angular resolution, or c₀/U∞ one at a time. "
        "All runs use physical viscosity ν=U∞D/Re, the same Wendland C2 kernel, h/dp=2, and corrected-linear Riemann treatment.",
    )
    add_table_caption(slide, "Run configuration", 0.55, 1.16, 12.2)
    add_table(slide, headers, rows, 0.55, 1.45, 12.2, 0.55, [0.8, 0.8, 1.1, 1.1, 1.2, 1.8, 1.0])
    add_body_text(
        slide,
        ["Common settings: Re = 2000; physical viscosity; Wendland C2; h/dp = 2; free-slip; Riemann corrected + linear."],
        y=5.0, height=0.8, font_size=16,
    )

    cp_best = best_row("L2_Cp_t20")
    speed_best = best_row("L2_speed_t20")
    energy_candidates = [
        (float(row["KE_drift_pct"]), row)
        for row in stable_finished_rows
        if row.get("KE_drift_pct") not in (None, "")
        and float(row["KE_drift_pct"]) == float(row["KE_drift_pct"])
    ]
    energy_extreme = max(energy_candidates, key=lambda item: abs(item[0])) if energy_candidates else None
    cd_extreme = best_row("max_abs_CD", minimum=False)
    cl_extreme = best_row("max_abs_CL", minimum=False)
    if stable_finished_rows:
        cp_detail = (
            f"{cp_best[1]['case']} has the smallest L2 Cp error, {cp_best[0]:.3e}."
            if cp_best else "No wall-pressure error is available yet."
        )
        speed_detail = (
            f"{speed_best[1]['case']} has the smallest final L2 speed error, {speed_best[0]:.3e}."
            if speed_best else "No final speed error is available yet."
        )
        energy_detail = (
            f"The largest absolute KE drift is {abs(energy_extreme[0]):.3f}% in "
            f"{energy_extreme[1]['case']}."
            if energy_extreme else "No KE-drift value is available yet."
        )
        force_detail = (
            f"The largest |C_D| is {cd_extreme[0]:.3e} in {cd_extreme[1]['case']}; "
            f"the largest |C_L| is {cl_extreme[0]:.3e} in {cl_extreme[1]['case']}."
            if cd_extreme and cl_extreme else "Force histories are not available yet."
        )
        density_values = [
            float(value)
            for row in stable_finished_rows
            for value in (row.get("rho_theta0_min_t20"), row.get("rho_theta0_max_t20"))
            if value not in (None, "") and float(value) == float(value)
        ]
        density_detail = (
            f"Across the completed cases, rho/rho0 spans {min(density_values):.4f} to "
            f"{max(density_values):.4f} on the sampled ray at t*=20."
            if density_values else "The density profile is sampled at the last output near t*=20."
        )
    else:
        no_result_detail = "No stable comparison cases have finished yet."
        cp_detail = speed_detail = energy_detail = force_detail = density_detail = no_result_detail
    p_figures = (
        ("Wall pressure coefficient, free-slip", "P_Cp_wall.png",
         "I compare stable cases P0, P2, and P3 against the inviscid reference 1 − 4 sin²θ at t*=5, 10, and 20. "
         "P1 is shown separately because its no-diffusion response is unstable. "
         "At Re=2000, the error also includes physical-viscosity effects. " + cp_detail),
        ("Velocity-magnitude error, free-slip", "P_L2_speed_vs_time.png",
         "I track stable cases P0, P2, and P3 against the inviscid potential-flow reference; P1 is shown separately. "
         "At Re=2000, the error includes "
         "physical-viscosity effects as well as numerical error. " + speed_detail),
        ("Kinetic-energy ratio, free-slip", "P_KE_vs_time.png",
         "I compare Eₖ/Eₖ,₀ for P0, P2, and P3; P1 is shown separately. "
         "Drift indicates loss or gain of kinetic energy. " + energy_detail),
        ("Force coefficients, free-slip", "P_CD_CL_vs_time.png",
         "I compare C_D and C_L for P0, P2, and P3; P1 is shown separately due to large force excursions. "
         "At Re=2000, physical viscosity can produce "
         "nonzero coefficients. " + force_detail),
        ("Velocity error field at t*=20", "P_velocity_error_map.png",
         "I compare the scalar-speed deviation for P0, P2, and P3 at the final output time using one shared colour "
         "range; P1 is shown separately. Physical viscosity contributes to the deviation. " + speed_detail),
        ("Density along θ=0 at t*=20", "P_rho_theta0.png",
         "I inspect rho/rho0 along the downstream ray for P0, P2, and P3; P1 is shown separately because its "
         "no-diffusion response is unstable. "
         + density_detail),
    )
    for title, filename, notes in p_figures:
        add_figure(prs, title, RESULTS / "comparison" / filename, notes)

    p1 = summary.get("P1", {})
    p1_state = state.get("P1", {})
    p1_metrics = (
        f"At t*=20, L2(|u|/U∞)={float(p1['L2_speed_t20']):.3e}, "
        f"max |C_D|={float(p1['max_abs_CD']):.3e}, and max |C_L|={float(p1['max_abs_CL']):.3e}."
        if p1_state.get("status") == "finished"
        and all(p1.get(key) not in (None, "") for key in ("L2_speed_t20", "max_abs_CD", "max_abs_CL"))
        else "P1 diagnostics will populate when the run finishes."
    )
    add_figure(
        prs,
        "P1 instability, no diffusion",
        RESULTS / "comparison_deck" / "P1_instability_diagnostics.png",
        "I isolate P1 from the other free-slip cases because its no-diffusion response produces large force "
        "excursions and masks the stable cases' detail. " + p1_metrics,
    )

    headers = [
        "Case",
        [("L", False, False), ("2", True, False), "(|u|/U∞)"],
        [("L", False, False), ("2", True, False), "(C", ("p", True, False), ")"],
        "KE drift [%]",
        [("max |C", False, False), ("D", True, False), "|"],
        "status",
    ]
    stable_rows = []
    p1_row = []
    for case, _, _, _ in P_CASES:
        info = summary.get(case, {})
        case_state = state.get(case, {})
        finished = case_state.get("status") == "finished"
        def metric(key, fmt):
            value = info.get(key)
            return fmt.format(float(value)) if finished and value not in (None, "") else ""
        row_values = [
            case,
            metric("L2_speed_t20", "{:.3e}"),
            metric("L2_Cp_t20", "{:.3e}"),
            metric("KE_drift_pct", "{:+.3f}"),
            metric("max_abs_CD", "{:.3e}"),
            case_state.get("status", "running"),
        ]
        (p1_row if case == "P1" else stable_rows).append(row_values)
    slide = add_slide(
        prs,
        "Re=2000 comparison summary",
        (
            "I compare P0, P2, and P3 in the stable-case table. P1 is reported in a separate table because its "
            "force and error excursions are much larger. At Re=2000, the errors include physical-viscosity effects."
            if stable_finished_rows else
            "I separate P1 from the stable-case comparison; stable-case metrics populate when those runs finish."
        ),
    )
    add_table_caption(slide, "Stable-case errors and forces (P0, P2, P3)", 0.65, 1.42, 12.0)
    add_table(slide, headers, stable_rows, 0.65, 1.7, 12.0, 0.52, [0.9, 1.8, 1.7, 1.3, 1.7, 1.1])
    add_table_caption(slide, "P1 instability metrics", 0.65, 3.92, 12.0)
    add_table(slide, headers, p1_row, 0.65, 4.2, 12.0, 0.5, [0.9, 1.8, 1.7, 1.3, 1.7, 1.1])
    if stable_finished_rows:
        best = speed_best
        line = (
            f"Lowest stable-case L2 speed error: {best[1]['case']} ({best[0]:.3e}). "
            "P1 is excluded from the comparison plots and shown separately."
            if best else "Final errors populate as each case finishes."
        )
    else:
        line = "Stable-case errors populate as those runs finish; P1 remains separated."
    add_body_text(slide, [line], y=5.45, height=0.65, font_size=15)


def nr_sensitivity_slides(prs):
    results_dir = RESULTS / "Nr_sensitivity" / "comparison"
    rows = read_csv_rows(results_dir / "Nr_sensitivity_summary.csv")
    figure_path = results_dir / "Nr_sensitivity_errors.png"
    required = {"P0_Nr100", "P2_Nr100", "P0_Nr200", "P2_Nr200"}
    by_case = {row["case"]: row for row in rows}
    if not required.issubset(by_case) or not figure_path.is_file():
        return 0
    if any(by_case[case].get("status") not in ("baseline", "finished") for case in required):
        return 0

    p0_100, p0_200 = by_case["P0_Nr100"], by_case["P0_Nr200"]
    p2_100, p2_200 = by_case["P2_Nr100"], by_case["P2_Nr200"]
    p0_cp_change = (
        float(p0_200["L2_Cp_t20"]) / float(p0_100["L2_Cp_t20"]) - 1.0
    ) * 100.0
    p2_cp_change = (
        float(p2_200["L2_Cp_t20"]) / float(p2_100["L2_Cp_t20"]) - 1.0
    ) * 100.0
    p0_speed_change = (
        float(p0_200["L2_speed_t20"]) / float(p0_100["L2_speed_t20"]) - 1.0
    ) * 100.0
    p2_speed_change = (
        float(p2_200["L2_speed_t20"]) / float(p2_100["L2_speed_t20"]) - 1.0
    ) * 100.0
    add_figure(
        prs,
        "Radial sensitivity error metrics",
        figure_path,
        "I compare the existing Nr=100 runs with the new Nr=200 runs at t*=20. "
        f"The wall-pressure error changes by {p0_cp_change:+.1f}% for P0 and "
        f"{p2_cp_change:+.1f}% for P2; the velocity error changes by "
        f"{p0_speed_change:+.1f}% and {p2_speed_change:+.1f}%, respectively. "
        "These runs change radial stretching while keeping the first-ring spacing fixed.",
    )
    sensitivity_slide_count = 1

    headers = [
        "Case",
        "Nr",
        [("N", False, False), ("θ", True, False)],
        "qA",
        [("L", False, False), ("2", True, False), "(|u|/U∞)"],
        [("L", False, False), ("2", True, False), "(C", ("p", True, False), ")"],
        "KE drift [%]",
        [("max |C", False, False), ("D", True, False), "|"],
    ]
    table_rows = []
    for case in ("P0_Nr100", "P0_Nr200", "P2_Nr100", "P2_Nr200"):
        row = by_case[case]
        table_rows.append([
            row["case"].replace("_Nr", ", Nr="),
            str(int(float(row["Nr"]))),
            str(int(float(row["NTheta"]))),
            f"{float(row['qA']):.5f}",
            f"{float(row['L2_speed_t20']):.3e}",
            f"{float(row['L2_Cp_t20']):.3e}",
            f"{float(row['KE_drift_pct']):+.3f}",
            f"{float(row['max_abs_CD']):.3e}",
        ])
    slide = add_slide(
        prs,
        "Radial distribution summary",
        "I compare P0 and P2 at Nr=100 and Nr=200. Increasing Nr improves the wall-pressure error "
        "for both angular resolutions, while the velocity-error response differs between them. "
        "Because dr0 is fixed, this is a radial-stretching sensitivity study, not uniform refinement.",
    )
    add_table_caption(slide, "P0/P2 error and force metrics at t*=20", 0.55, 1.25, 12.2)
    add_table(
        slide,
        headers,
        table_rows,
        0.55,
        1.55,
        12.2,
        0.59,
        [1.55, 0.65, 0.8, 0.9, 1.9, 1.6, 1.35, 1.5],
    )
    add_body_text(
        slide,
        [
            f"From Nr=100 to 200: L2(Cp) changes {p0_cp_change:+.1f}% for P0 and "
            f"{p2_cp_change:+.1f}% for P2; L2(|u|/U∞) changes "
            f"{p0_speed_change:+.1f}% and {p2_speed_change:+.1f}%, respectively."
        ],
        y=5.0,
        height=0.8,
        font_size=15,
    )
    sensitivity_slide_count += 1

    histories_path = results_dir / "Nr_sensitivity_time_histories.png"
    if histories_path.is_file():
        add_figure(
            prs,
            "Radial sensitivity time histories",
            histories_path,
            "I compare the time histories for P0 and P2 at Nr=100 and Nr=200, with P3 at Nr=100 "
            "as a reference. The start-up force transients settle quickly, kinetic energy stays close "
            "to its initial value, and the downstream density ratio approaches one by x/D around 4.",
        )
        sensitivity_slide_count += 1
    return sensitivity_slide_count


def part_b_slides(prs):
    data = part_b_data()

    def drag_pair(key):
        values = []
        for case in ("C1", "C3", "C4"):
            row = data.get(case, {})
            value = row.get(key)
            if value not in (None, ""):
                values.append(f"{case}={float(value):.3f}")
        return ", ".join(values) if values else "values unavailable"

    headers = [
        "Case",
        "δ",
        [("α", False, False), ("AV", True, False)],
        [("N", False, False), ("θ", True, False)],
        "status",
    ]
    rows = []
    for case, delta, alpha, ntheta in C_CASES:
        rows.append([case, f"{delta:g}", f"{alpha:g}", str(ntheta), "finished"])
    slide = add_slide(
        prs,
        "Viscous wake-noise scenarios",
        "I compare the five Re=100 cases at t*=60. The cases vary δ, αAV, or Nθ; all use Wendland C2, "
        "h/dp=2, no-slip, and corrected-linear Riemann treatment.",
    )
    add_table_caption(slide, "Run configuration", 0.8, 1.26, 11.6)
    add_table(slide, headers, rows, 0.8, 1.55, 11.6, 0.62, [1.0, 1.0, 1.3, 1.3, 1.0])
    add_body_text(
        slide,
        ["Common settings: Re = 100; t* = 60; Wendland C2; h/dp = 2; no-slip; Riemann corrected + linear."],
        y=5.55, height=0.8, font_size=16,
    )

    figure_slides = (
        ("Velocity and pressure fields, viscous cases", "C_wake_fields.png",
         "I compare the shared-scale speed and pressure panels for C0-C4 at the last output near t*=60."),
        ("Density along θ=0, viscous cases", "radial density.png",
         "I compare the radial density profiles for C0-C4; C2 with αAV=0.01 removes the zigzag."),
        ("Force coefficients, viscous cases", "C_CD_CL_vs_time.png",
         "I compare the force histories. The impulsive-start C_D peak before t*=5 is off-scale; "
         "the C_D limits follow data at t*≥5. C_L is plotted after scaling by 10⁵; "
         "its amplitude is about 10⁻⁵ at t*=60."),
        ("Wall pressure coefficient, viscous cases", "C_Cp_wall_vs_Re.png",
         "I compare the existing wall-pressure distributions at Re=100. "
         f"The pressure-drag coefficients are {drag_pair('CD_pressure')}."),
        ("Wall friction coefficient, viscous cases", "C_Cf_wall_vs_Re.png",
         "I compare the wall-friction distributions; the legend is kept above the axes. "
         f"The viscous-drag coefficients are {drag_pair('CD_viscous')}."),
        ("Mean drag decomposition, viscous cases", "C_meanCD_vs_Re.png",
         "I compare the mean drag contributions; the legend sits above the axes without covering the bars. "
         f"The mean total drag values are {drag_pair('CD_mean')}."),
    )
    for title, filename, notes in figure_slides:
        figure_path = ROOT / "control_test" / "comparison" / filename
        add_figure(prs, title, figure_path, notes)

    summary_headers = [
        "Case",
        [("mean C", False, False), ("D", True, False)],
        [("C", False, False), ("D,p", True, False)],
        [("C", False, False), ("D,v", True, False)],
    ]
    summary_rows = []
    for case, _, _, _ in C_CASES:
        row = data.get(case, {})
        summary_rows.append([
            case,
            f"{float(row.get('CD_mean', 'nan')):.3f}" if row else "",
            f"{float(row.get('CD_pressure', 'nan')):.3f}" if row else "",
            f"{float(row.get('CD_viscous', 'nan')):.3f}" if row else "",
        ])
    slide = add_slide(
        prs,
        "Mean drag by case",
        "I compare mean total, pressure, and viscous drag over the averaging window reported in the existing summary. "
        f"Mean total drag is {drag_pair('CD_mean')}. C3 and C4 isolate δ at Nθ=360; "
        "C1 and C4 isolate Nθ at δ=0.",
    )
    add_table_caption(slide, "Mean drag coefficients", 1.0, 1.36, 11.0)
    add_table(slide, summary_headers, summary_rows, 1.0, 1.65, 11.0, 0.7, [1.0, 1.5, 1.5, 1.5])

    slide = add_slide(
        prs,
        "Wake-noise observations",
        "I see no clear shedding by t*=60; C_L is about 10⁻⁵ and is still changing. "
        "αAV=0.01 removes the radial density zigzag. Nθ=360 lowers mean C_D from about 1.32 to 1.16, "
        "so Nθ=180 is not converged. At Nθ=360, C4 and C3 give mean C_D values of about 1.158 and 1.156; "
        "at δ=0, C4 is about 1.158 versus 1.352 for C1.",
    )
    add_bullets(slide, [
        "No clear shedding by t* = 60; C_L ≈ 10⁻⁵ and still changing",
        "αAV = 0.01 removes the radial ρ/ρ₀ zigzag",
        "δ = 0: C4 (Nθ = 360), C_D = 1.158; C1 (180), C_D = 1.352",
    ])


def final_slide(prs):
    slide = add_slide(
        prs,
        "Questions for supervisors",
        "I would like guidance on the convergence threshold, how to separate numerical damping from resolution effects, "
        "and the next validation target.",
    )
    add_bullets(slide, [
        "What convergence threshold should I use for Nθ and δ?",
        "How should I separate AV damping from particle-resolution effects?",
        "Which benchmark should I validate next?",
    ])


def remove_content_slides(prs):
    slide_ids = prs.slides._sldIdLst
    for slide_id in list(slide_ids):
        prs.part.drop_rel(slide_id.rId)
        slide_ids.remove(slide_id)


def build_deck():
    if not TEMPLATE.is_file():
        raise FileNotFoundError(f"Presentation template not found: {TEMPLATE}")
    RESULTS.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix="EWCSPH_Results_Dec2026_", suffix=".pptx", dir=RESULTS,
    )
    os.close(descriptor)
    temporary_path = Path(temporary_name)
    try:
        shutil.copy2(TEMPLATE, temporary_path)
        prs = Presentation(temporary_path)
        remove_content_slides(prs)
        part_a_slides(prs)
        sensitivity_slide_count = nr_sensitivity_slides(prs)
        part_b_slides(prs)
        final_slide(prs)
        prs.save(temporary_path)
        try:
            os.replace(temporary_path, DECK)
            saved_path = DECK
        except PermissionError:
            os.replace(temporary_path, LATEST)
            saved_path = LATEST
        check = Presentation(saved_path)
        expected_slides = 19 + sensitivity_slide_count
        if len(check.slides) != expected_slides:
            raise RuntimeError(f"Expected {expected_slides} slides, found {len(check.slides)}.")
        if any(not slide.notes_slide.notes_text_frame.text.strip() for slide in check.slides):
            raise RuntimeError("Every slide must contain presenter notes.")
        print(f"Saved {saved_path} ({len(check.slides)} slides)")
        return saved_path
    finally:
        if temporary_path.exists():
            temporary_path.unlink()


if __name__ == "__main__":
    build_deck()
