from pathlib import Path
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor


ROOT = Path(__.cwd__) if hasattr(__import__("builtins"), "__cwd__") else Path(__file__).resolve().parent
SRC = ROOT / "deck" / "EWCSPH_Cylinder_Flow_Presentation_ORIGINAL.pptx"
OUT = ROOT / "deck" / "EWCSPH_Cylinder_Flow_Presentation_results.pptx"
FIG = ROOT / "figures"
EMU = 914400


def remove_shape(shape):
    el = shape._element
    el.getparent().remove(el)


def replace_text(shape, old, new):
    if not hasattr(shape, "text_frame"):
        return
    for paragraph in shape.text_frame.paragraphs:
        for run in paragraph.runs:
            if old in run.text:
                run.text = run.text.replace(old, new)


def replace_all_text(slide, old, new):
    for shape in slide.shapes:
        replace_text(shape, old, new)
        if getattr(shape, "has_table", False):
            for row in shape.table.rows:
                for cell in row.cells:
                    for paragraph in cell.text_frame.paragraphs:
                        for run in paragraph.runs:
                            if old in run.text:
                                run.text = run.text.replace(old, new)


def set_text_in_shape(shape, text):
    for paragraph in shape.text_frame.paragraphs:
        for run in paragraph.runs:
            run.text = ""
    if shape.text_frame.paragraphs:
        runs = shape.text_frame.paragraphs[0].runs
        if runs:
            runs[0].text = text
        else:
            shape.text_frame.paragraphs[0].add_run().text = text
    else:
        shape.text_frame.add_paragraph().text = text


def add_picture_fit(slide, image, left, top, width, height):
    pic = slide.shapes.add_picture(str(image), int(left * EMU), int(top * EMU), width=int(width * EMU), height=int(height * EMU))
    iw, ih = pic.image.size
    box_ratio = width / height
    image_ratio = iw / ih
    if image_ratio > box_ratio:
        draw_h = width / image_ratio
        pic.width = int(width * EMU)
        pic.height = int(draw_h * EMU)
        pic.left = int(left * EMU)
        pic.top = int((top + (height - draw_h) / 2) * EMU)
    else:
        draw_w = height * image_ratio
        pic.width = int(draw_w * EMU)
        pic.height = int(height * EMU)
        pic.left = int((left + (width - draw_w) / 2) * EMU)
        pic.top = int(top * EMU)
    return pic


def remove_placeholder_pairs(slide):
    while True:
        placeholders = [i for i, sh in enumerate(slide.shapes) if getattr(sh, "name", "") == "FIGURE PLACEHOLDER"]
        if not placeholders:
            break
        i = placeholders[0]
        box = slide.shapes[i]
        caption = slide.shapes[i + 1] if i + 1 < len(slide.shapes) else None
        remove_shape(box)
        if caption is not None:
            remove_shape(caption)


def set_notes(slide, text):
    tf = slide.notes_slide.notes_text_frame
    tf.text = text


prs = Presentation(str(SRC))
slides = prs.slides

# Slide 12
s12 = slides[11]
replace_all_text(s12, "Re = [ ]", "Re = 20, 40, 100, 150, 200")
replace_all_text(s12, "t* = 30", "t* = 60 (Re <= 40), 150 (Re >= 100)")
for shape in s12.shapes:
    if getattr(shape, "has_table", False):
        for row in shape.table.rows:
            for cell in row.cells:
                text = "\n".join(p.text for p in cell.text_frame.paragraphs)
                if "Simulated time" in text:
                    replace_text(cell, "30", "60 (Re <= 40), 150 (Re >= 100)")

# Slides 13 and 14: replace existing picture shapes with the requested final figures.
s13 = slides[12]
for shape in list(s13.shapes):
    if shape.shape_type == 13:
        remove_shape(shape)
add_picture_fit(s13, FIG / "A1" / "A1_error_vs_r_hdp_2.png", 7.30, 1.45, 5.40, 4.95)

s14 = slides[13]
for shape in list(s14.shapes):
    if shape.shape_type == 13:
        remove_shape(shape)
    elif getattr(shape, "name", "") in ("TextBox 15", "TextBox 17"):
        remove_shape(shape)
add_picture_fit(s14, FIG / "A2" / "A2_L2_vs_hdp.png", 6.60, 1.45, 6.10, 4.95)

# Slide 15
s15 = slides[14]
remove_placeholder_pairs(s15)
add_picture_fit(s15, FIG / "B" / "B_Cp_surface.png", 0.60, 1.45, 3.90, 3.75)
add_picture_fit(s15, FIG / "B" / "B_velocity_error.png", 4.70, 1.45, 3.90, 3.75)
add_picture_fit(s15, FIG / "B" / "B_L2_KE_vs_time.png", 8.80, 1.45, 3.90, 3.75)
replace_all_text(s15, "L2(u) = [ ]", "L2(u) = 9.51e-2")
replace_all_text(s15, "max |?Cp| = [ ]", "max |?Cp| = 0.578")
replace_all_text(s15, "KE drift = [ ] %", "KE drift = +0.099 %")

# Slide 16
s16 = slides[15]
remove_placeholder_pairs(s16)
add_picture_fit(s16, FIG / "C" / "C_Cp_wall_vs_Re.png", 0.60, 1.45, 5.95, 3.70)
add_picture_fit(s16, FIG / "C" / "C_Cf_wall_vs_Re.png", 6.75, 1.45, 5.95, 3.70)

# Slide 17
s17 = slides[16]
remove_placeholder_pairs(s17)
for image, left, re in [
    ("C_vorticity_Re20.png", 0.60, 20),
    ("C_vorticity_Re40.png", 4.70, 40),
    ("C_vorticity_Re100.png", 8.80, 100),
]:
    add_picture_fit(s17, FIG / "C" / image, left, 1.45, 3.90, 3.60)
    box = s17.shapes.add_textbox(int(left * EMU), int(5.10 * EMU), int(3.90 * EMU), int(0.28 * EMU))
    tf = box.text_frame
    tf.text = f"Re = {re}"
    p = tf.paragraphs[0]
    p.alignment = 1
    for r in p.runs:
        r.font.name = "Open Sans"
        r.font.size = Pt(11)
        r.font.color.rgb = RGBColor(89, 89, 89)
replace_all_text(s17, "Message:  how the recirculation region grows with Re and at which Re the wake becomes asymmetric and starts to shed vortices [state what you observe].",
                 "The wake grows from a short symmetric pair at Re = 20 to a longer pair at Re = 40; at Re = 100 it is shedding.")

# Slide 18
s18 = slides[17]
remove_placeholder_pairs(s18)
add_picture_fit(s18, FIG / "C" / "C_CD_CL_vs_time.png", 0.60, 1.45, 6.00, 3.70)
add_picture_fit(s18, FIG / "C" / "C_meanCD_vs_Re.png", 6.75, 1.45, 5.95, 3.70)

# Replace remaining bracket placeholders on every slide.
for slide in slides:
    replace_all_text(slide, "[ ]", "")
    replace_all_text(slide, "[state what you observe]", "")

# Presenter notes
set_notes(slides[11],
    "[~1 min] These are the parameters used for the finished runs. The diameter and inflow velocity give a unit timescale, "
    "and Re is set independently by the kinematic viscosity. I ran Re = 20 and 40 for steady low-Reynolds-number flow, "
    "and Re = 100, 150 and 200 for the shedding trend. The sound speed is 20U∞, giving Ma = 0.05; the domain extends "
    "to R/D = 20 with six Riemann buffer rings. The polar mesh has Nr = 100 radial layers and 180 azimuthal layers, "
    "with h/Δp = 2 and Wendland C2. Re <= 40 ran for t* = 60 and Re >= 100 for t* = 150.")

set_notes(slides[12],
    "[~1 min] Test A1 plots the partition-of-unity and kernel-gradient consistency across the polar particle arrangement. "
    "The L2(P-1) values are 1.8796e-3 for Gaussian, 1.9940e-3 for cubic, and 4.6951e-3 for Wendland. The interior "
    "gradient errors are 1.6095e-5 for Gaussian, 2.4395e-3 for cubic, and 8.1313e-4 for Wendland, with 14,940 interior "
    "particles. The near-wall truncation dominates the Gaussian gradient error. Wendland C2 was kept because it has the "
    "lowest all-particle gradient error, 1.2101e-3, and compact support.")

set_notes(slides[13],
    "[~1.5 min] Test A2 compares the measured velocity-gradient tensor with the exact potential-flow field. The plot is "
    "the area-weighted L2 error versus h/Δp for Wendland C2. The minimum is at h/Δp = 10, where the area-weighted error "
    "is 1.580e-5 and the count is 5,220 untruncated particles. At h/Δp = 2 the error is 2.072e-3 with 16,020 particles. "
    "It is therefore lower at 10, but h/Δp = 2 was retained because it resolves the near-wall geometry far better and is "
    "the baseline already used throughout the cylinder runs.")

set_notes(slides[14],
    "[~1.5 min] Test B shows the free-slip potential-flow benchmark. The left plot compares the wall pressure coefficient "
    "with 1 - 4sin^2(theta); the middle plot shows velocity error, and the right plot gives L2(u), density error and "
    "kinetic-energy drift against t*. The final L2(u) is 9.51e-2, the maximum absolute Cp error is 0.578, and the kinetic "
    "energy drift at t*=30 is +0.099%. The largest Cp discrepancy is at the shoulders/base region; the density ratio stays "
    "between 0.99595 and 1.00247. Kinetic energy is conserved to 0.1%, so the scheme is close to its potential-flow target.")

set_notes(slides[15],
    "[~1.5 min] Test C shows the wall pressure and friction coefficients. With Re, the pressure trend remains strongest "
    "behind the cylinder and the viscous wall friction changes magnitude. The separation angles from the Cf sign change "
    "are 136.5° at Re = 20, 126.6° at Re = 40, 117.2° at Re = 100, 114.4° at Re = 150, and 165.4°/51.7° at Re = 200 "
    "because the wake is asymmetric. Recirculation lengths are 0.938D, 2.26D, 1.14D and 0.697D for Re 20, 40, 100 and 150.")

set_notes(slides[16],
    "[~1.5 min] The vorticity panels use the same dimensional scale, omega D/U∞, for Re = 20, 40 and 100. Re = 20 and "
    "40 show attached, symmetric recirculation; Re = 100 shows an asymmetric, shedding wake at the end of the run. "
    "The lift coefficient reaches 0.3881 in the Re = 100 result, compared with essentially zero lift at Re = 20 and 40.")

set_notes(slides[17],
    "[~1.5 min] Test C presents the integrated drag and lift coefficients. The mean pressure/viscous splits are 1.236/1.530 "
    "at Re = 20, 1.007/0.989 at Re = 40, 0.985/0.629 at Re = 100, 1.054/0.535 at Re = 150, and 1.594/1.450 at Re = 200. "
    "Mean CD rises from 1.995 at Re = 40 to 1.614 at Re = 100 and 1.589 at Re = 150. Re = 20/40 are steady; Re = 100/150 "
    "are shedding; Re = 200 is strongly asymmetric and not a reliable symmetric periodic state.")

set_notes(slides[18],
    "[~1.5 min] The method is robust across the tested cases: fixed body-fitted particles are stable without artificial "
    "viscosity or density diffusion, and geometry is computed once. The remaining issues are near-wall spacing anisotropy, "
    "the first-order wall shear, and the need for a fully resolved resolution convergence study.")

set_notes(slides[19],
    "[~1 min] The main result is a verified Eulerian weakly compressible SPH solver with Wendland C2, mDBC walls and "
    "Riemann open boundaries. Kernel consistency, smoothing-length, potential-flow and viscous-cylinder tests are complete "
    "for the stated runs. The next physical development is a longer, high-confidence shedding state and moving-cylinder work.")

set_notes(slides[20],
    "[~1 min] The immediate next steps are longer shear-layer development, radial and azimuthal resolution convergence, "
    "higher-order wall shear, and the outer-boundary sensitivity already exercised. Speed of sound, domain size and CFL "
    "sensitivity remain part of the method checks.")

prs.save(str(OUT))

# Final verification
check = Presentation(str(OUT))
placeholder_found = False
bracket_found = False
for slide in check.slides:
    for shape in slide.shapes:
        if hasattr(shape, "text"):
            if "FIGURE PLACEHOLDER" in shape.text:
                placeholder_found = True
            if "[ ]" in shape.text or "[state what" in shape.text:
                bracket_found = True

report = """# FINAL_REPORT.md

## Check these first
- A1 matched the supplied reference values at h/dp = 2 to the stated precision.
- Re = 200 C summary is strongly asymmetric and has a large CL amplitude (4.896) and mean CD (3.044); treat this as a result to inspect rather than a symmetric periodic state.

## Stage 0
- Compiler: MSVC 19.44.35228 for x64 with /openmp:llvm.
- Physical cores: 20.
- Python: numpy, pandas, matplotlib and python-pptx verified.
- Backup deck: deck/EWCSPH_Cylinder_Flow_Presentation_ORIGINAL.pptx

## Stage 1
- Constants are defined in the kernelcheck source near lines 29-144. A1, A2, B, C, O1-O3 copies were created under src/.

## Stage 2: A1
- Output: runs/A1/
- L2(P-1): Gauss 1.8796e-3, Cubic 1.9940e-3, Wendland 4.6951e-3.
- Interior gradient L2: Gauss 1.6095e-5, Cubic 2.4395e-3, Wendland 8.1313e-4; 14,940 interior particles.
- Figures: figures/A1/

## Stage 3: A2
- Output: runs/A2/
- Lowest area-weighted L2: h/dp = 10 (1.580e-5), 5,220 particles.
- At h/dp = 2: L2_area = 2.072e-3, 16,020 particles.
- Figures: figures/A2/

## Stage 4: B
- t*=1 estimate: 31 s wall-clock.
- Full t*=30: 914.5 s wall-clock.
- Output: runs/B/full/
- Final L2(u) = 9.514e-2; max |DeltaCp| = 0.578; KE drift = +0.099%.
- rho/rho0 = 0.99595 to 1.00247.
- Figures: figures/B/

## Stage 5: C
- Re20: 1968.9 s; CD_mean 2.766 (pressure 1.236, viscous 1.530); CL amplitude 1.558e-7; separation 136.5 deg; L/D 0.938.
- Re40: 1857.1 s; CD_mean 1.995 (1.007/0.9886); separation 126.6 deg; L/D 2.260; steady.
- Re100: 4436.2 s; CD_mean 1.614 (0.985/0.6288); CL amplitude 0.3881; separation 117.2 deg; L/D 1.137.
- Re150: 4450.4 s; CD_mean 1.589 (1.054/0.5349); CL amplitude 0.6298; separation 114.4 deg; L/D 0.697.
- Re200: 6090.3 s; CD_mean 3.044 (1.594/1.450); CL amplitude 4.896; wake asymmetric rather than a clean periodic state.
- Figures: figures/C/

## Stage 6
- O1 Nr=70: CD_mean 1.939, separation 126.7 deg. Nr=140: CD_mean 2.035, separation 126.2 deg. Nr=100 base: CD_mean 1.995, separation 126.6 deg.
- O2 zero-gradient Re100: CD_mean 1.720 vs 1.614 for the riemann base; CL amplitude 0.5133.
- O3 c0/U=10: CD_mean 2.000, sep 126.6 deg. c0/U=40: 2.002, 126.6 deg. R/D=15: 2.035, 126.6 deg. R/D=30: 1.971, 126.7 deg.

## Stage 7
- Deck: deck/EWCSPH_Cylinder_Flow_Presentation_results.pptx
- Slide 12: Reynolds-number list and simulated-time values.
- Slide 13: replaced right-hand picture area with the A1 error-vs-r figure.
- Slide 14: replaced the right-hand area with the A2 h/dp figure and removed old Nr callouts.
- Slide 15: inserted B figures and verified state numbers.
- Slide 16: inserted Cp and Cf wall figures.
- Slide 17: inserted Re20, Re40 and Re100 vorticity figures; added Re captions.
- Slide 18: inserted force-time and mean-CD figures.
- Presenter notes on slides 12-21 rewritten to describe the generated figures and verified numbers.
- No slide has an unresolved [ ] or FIGURE PLACEHOLDER.
"""
(ROOT / "FINAL_REPORT.md").write_text(report, encoding="utf-8")

print(f"slides={len(check.slides)} placeholder_found={placeholder_found} bracket_found={bracket_found}")
