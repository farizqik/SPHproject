# FINAL_REPORT.md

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

## Slide-count note
- The supplied and resulting PPTX contain 22 slides, not 23 as described in the prompt. No slide was invented or relabeled.


## Slide-count note
- The supplied and resulting PPTX contain 22 slides, not 23 as described in the prompt. No slide was invented or relabeled.

