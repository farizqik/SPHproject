"""
Test C: viscous flow past the cylinder at several Reynolds numbers (EWCSPHCylinder.cpp with
boundaryCondition = "no-slip"). Compares all run folders found under the chosen folder.

A run folder is any folder with PotentialFlowGlobalComparison_hdp_*.csv. Re comes from
SimulationConstants.csv (Reynolds) or from "_Re_<value>_" in the folder name. Free-slip runs
are skipped.

Reads, from each run folder
  SimulationConstants.csv                     U, D, r0, rho0, Reynolds, boundaryCondition
  PotentialFlowGlobalComparison_hdp_<h>.csv   CDSPH, CLSPH, CDPressureSPH, CDViscousSPH per time
  PotentialFlowLocalComparison_hdp_<h>.csv    wall values per time (layer 0): CpSPH, tauWall
  EWCSPH_hdp_<h>_t_<t>.csv                    last snapshot: vorticity and centreline u

Writes (in the chosen folder, or --out)
  C_Cp_wall_vs_Re.png        wall Cp against angle from the front stagnation point, per Re
  C_Cf_wall_vs_Re.png        wall friction coefficient Cf = tau_w / (0.5 rho U^2), per Re
  C_vorticity_Re<Re>.png     vorticity omega D / U of the last snapshot, same colour scale
  C_CD_CL_vs_time.png        CD(t) and CL(t), one colour per Re
  C_meanCD_vs_Re.png         mean CD split into pressure and viscous parts
  C_summary.csv              per Re: t end, mean CD (p, v), CL amplitude, separation angles,
                             recirculation length L/D

Wall angle: phi = 0 at the front stagnation point, 0-180 = upper surface, 180-360 = lower.
Cf sign: positive where the wall flow goes from front to rear (attached), negative in the
reversed-flow region, so separation is where Cf crosses zero.
Time averages use the last --avg convective time units (default 20); a run shorter than
2*avg is averaged over its last quarter. No Strouhal number is computed.

Usage
  python generated_code/python/control_test/plot_viscous_control_deck.py path/to/folder_containing_the_runs
  python generated_code/python/control_test/plot_viscous_control_deck.py runA runB runC --out figures
  python generated_code/python/control_test/plot_viscous_control_deck.py
Options
  --avg T       averaging window in t U/D (default 20)
  --wmax W      vorticity colour limit, |omega D/U| (default 5)
  --window      x/D and y/D limits of the vorticity plot (default "-2,10,-3,3")
  --dpi N       figure resolution (default 300)
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

PURPLE, YELLOW, GREY, DARK = "#660099", "#FFCC33", "#999999", "#333333"
RE_COLOURS = ["#660099", "#E69F00", "#0072B2", "#009E73", "#CC79A7", "#D55E00", "#56B4E9", "#333333"]
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Open Sans", "Arial", "DejaVu Sans"],
    "font.size": 10, "axes.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.bbox": "tight",
})


# --------------------------------------------------------------------------
# Input helpers (same as in plot_potential_flow.py)
# --------------------------------------------------------------------------
def ask_path(title="Choose the folder that contains the no-slip run folders"):
    """Folder picker for running without arguments (Spyder Run / %runfile)."""
    import tkinter as tk
    from tkinter import filedialog
    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    root.update()
    try:
        path = filedialog.askdirectory(parent=root, mustexist=True, title=title)
    finally:
        root.destroy()
    if not path:
        raise SystemExit("No folder chosen.")
    return path


def read_constants(folder):
    """Name,Value pairs from SimulationConstants.csv (first occurrence wins)."""
    c = {}
    f = os.path.join(folder, "SimulationConstants.csv")
    if os.path.isfile(f):
        with open(f) as fh:
            for line in fh:
                parts = line.strip().split(",")
                if len(parts) >= 2 and parts[0] and parts[0] not in c:
                    try:
                        c[parts[0]] = float(parts[1])
                    except ValueError:
                        c[parts[0]] = parts[1]
    for k, v in (("inletVelocity", 0.1), ("Dcylinder", 0.1), ("r0", 0.05), ("rho0", 1000.0)):
        c.setdefault(k, v)
    if "Reynolds" not in c:
        m = re.search(r"_Re_([0-9.]+)_", os.path.basename(os.path.normpath(folder)))
        c["Reynolds"] = float(m.group(1)) if m else np.nan
    if "boundaryCondition" not in c:
        name = os.path.basename(os.path.normpath(folder))
        c["boundaryCondition"] = "free-slip" if name.startswith("free-slip") else "no-slip"
    return c


def snapshot_files(folder):
    files = glob.glob(os.path.join(folder, "EWCSPH_hdp_*_t_*.csv"))
    tt = [float(re.search(r"_t_([0-9.eE+-]+)\.csv$", f).group(1)) for f in files]
    order = np.argsort(tt)
    return [files[i] for i in order], np.array(tt)[order]


def read_snapshot(f):
    d = pd.read_csv(f, skiprows=5)
    d.columns = [c.strip() for c in d.columns]
    return d


def find_runs(paths):
    runs = []
    for p in paths:
        hits = glob.glob(os.path.join(p, "**", "PotentialFlowGlobalComparison_hdp_*.csv"), recursive=True)
        runs += sorted({os.path.dirname(h) for h in hits})
    return list(dict.fromkeys(runs))


# --------------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------------
def wall_phi(theta_deg):
    """Angle from the front stagnation point (theta = 180 deg), going over the upper side."""
    return np.mod(180.0 - np.asarray(theta_deg), 360.0)


def zero_crossing(phi, f, start, stop):
    """First phi between start and stop (in that direction) where f changes from > 0 to <= 0."""
    order = np.argsort(phi) if stop > start else np.argsort(phi)[::-1]
    p, v = phi[order], f[order]
    keep = (p >= min(start, stop)) & (p <= max(start, stop))
    p, v = p[keep], v[keep]
    for i in range(len(p) - 1):
        if v[i] > 0 and v[i + 1] <= 0:
            return p[i] + (p[i + 1] - p[i]) * v[i] / (v[i] - v[i + 1])
    return np.nan


def analyse_run(folder, a):
    c = read_constants(folder)
    U, D, r0, rho0, Re = c["inletVelocity"], c["Dcylinder"], c["r0"], c["rho0"], c["Reynolds"]
    q = 0.5 * rho0 * U ** 2
    name = os.path.basename(os.path.normpath(folder))
    case_match = re.match(r"(C\d+)(?:$|[_-])", name)
    case = case_match.group(1) if case_match else None
    res = dict(folder=folder, Re=Re, U=U, D=D, r0=r0, rho0=rho0, case=case)

    g = pd.read_csv(glob.glob(os.path.join(folder, "PotentialFlowGlobalComparison_hdp_*.csv"))[0],
                    usecols=["t", "CDSPH", "CLSPH", "CDPressureSPH", "CDViscousSPH"])
    g["tstar"] = g["t"] * U / D
    tend = g["tstar"].max()
    # average over the last --avg time units; for a run shorter than 2*avg (not developed
    # yet) use its last quarter instead, so the impulsive start is not averaged in
    t0 = tend - a.avg if tend >= 2 * a.avg else 0.75 * tend
    win = g[g["tstar"] >= t0]
    res.update(g=g, tend=tend, t0=t0,
               CD=win["CDSPH"].mean(), CDp=win["CDPressureSPH"].mean(), CDv=win["CDViscousSPH"].mean(),
               CLamp=0.5 * (win["CLSPH"].max() - win["CLSPH"].min()),
               CLrms=np.sqrt(np.mean((win["CLSPH"] - win["CLSPH"].mean()) ** 2)))

    lf = glob.glob(os.path.join(folder, "PotentialFlowLocalComparison_hdp_*.csv"))
    if lf:
        L = pd.read_csv(lf[0], usecols=["t", "layer", "thetaDeg", "CpSPH", "tauWall"])
        L = L[(L["layer"] == 0) & (L["t"] * U / D >= t0)]
        w = L.groupby("thetaDeg")[["CpSPH", "tauWall"]].mean().reset_index()
        phi = wall_phi(w["thetaDeg"].to_numpy())
        tau = w["tauWall"].to_numpy()
        # orient tau so that it is positive where the wall flow goes front -> rear
        up = (phi > 60) & (phi < 120)
        lo = (phi > 240) & (phi < 300)
        s_up = np.sign(np.median(tau[up])) or 1.0
        s_lo = np.sign(np.median(tau[lo])) or -s_up
        cf = np.where(phi <= 180, s_up * tau, s_lo * tau) / q
        order = np.argsort(phi)
        res.update(phi=phi[order], Cp=w["CpSPH"].to_numpy()[order], Cf=cf[order])
        res["sep_upper"] = zero_crossing(phi, cf, 30, 180)
        lower = zero_crossing(phi, cf, 330, 180)
        res["sep_lower"] = 360 - lower if np.isfinite(lower) else np.nan

    files, times = snapshot_files(folder)
    if files:
        d = read_snapshot(files[-1])
        fl = d[d["type"].isin(["fluid", "boundary"])]
        res["snap_t"] = times[-1] * U / D
        res["snap"] = fl[["x", "y", "u", "v", "pressure", "vorticity", "type"]].copy()
        # recirculation length along the wake centreline (y = 0, x > 0)
        cl = fl[(fl["type"] == "fluid") & (fl["x"] > 0) & (abs(fl["y"]) < 1e-9 * D + 1e-12)].sort_values("x")
        if len(cl) == 0:
            th = np.arctan2(fl["y"], fl["x"])
            cl = fl[(fl["type"] == "fluid") & (fl["x"] > 0) & (abs(th) < 1e-6)].sort_values("x")
        x, u = cl["x"].to_numpy(), cl["u"].to_numpy()
        Lr = 0.0
        neg = np.where(u < 0)[0]
        if len(neg):
            last_neg = neg[0]
            while last_neg + 1 < len(u) and u[last_neg + 1] < 0:
                last_neg += 1
            if last_neg + 1 < len(u):
                x1, x2, u1, u2 = x[last_neg], x[last_neg + 1], u[last_neg], u[last_neg + 1]
                xr = x1 + (x2 - x1) * (-u1) / (u2 - u1)
            else:
                xr = x[last_neg]
            Lr = (xr - r0) / D
        res["Lr"] = Lr
    return res


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*")
    ap.add_argument("--avg", type=float, default=20.0)
    ap.add_argument("--wmax", type=float, default=5.0)
    ap.add_argument("--window", default="-2,10,-3,3")
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--out", default=None)
    a, _ = ap.parse_known_args()

    paths = a.paths or [ask_path()]
    runs = find_runs(paths)
    if not runs:
        raise SystemExit(f"No run folders (PotentialFlowGlobalComparison_hdp_*.csv) under {paths}")
    out = a.out or (paths[0] if os.path.isdir(paths[0]) else os.path.dirname(paths[0]))
    os.makedirs(out, exist_ok=True)

    R = []
    for f in runs:
        c = read_constants(f)
        if str(c["boundaryCondition"]) != "no-slip":
            print(f"skip (not no-slip): {f}")
            continue
        print(f"reading Re = {c['Reynolds']:g}: {f}")
        R.append(analyse_run(f, a))
    if not R:
        raise SystemExit("No no-slip runs found.")
    R.sort(key=lambda r: (r["Re"], r["case"] or ""))
    same_re = (len(R) > 0 and
               all(np.isfinite(r["Re"]) for r in R) and
               np.allclose([r["Re"] for r in R], R[0]["Re"], rtol=0.0, atol=1e-12))
    use_case_axis = same_re and all(r["case"] for r in R)
    colour_keys = [r["case"] if use_case_axis else r["Re"] for r in R]
    col = {}
    for r, key in zip(R, colour_keys):
        if key not in col:
            col[key] = RE_COLOURS[len(col) % len(RE_COLOURS)]

    def run_label(r):
        if use_case_axis:
            return rf"$\mathrm{{{r['case']}}}$"
        return rf"$Re = {r['Re']:g}$"

    # ---- Cp and Cf on the wall -----------------------------------------------
    phi = np.linspace(0, 360, 721)
    for key, ylab, fname in (("Cp", r"$C_p$", "C_Cp_wall_vs_Re.png"),
                             ("Cf", r"$C_f = \tau_w / \frac{1}{2}\rho_0 U_\infty^2$", "C_Cf_wall_vs_Re.png")):
        fig, ax = plt.subplots(figsize=(5.95, 3.7))
        if key == "Cp":
            ax.plot(phi, 1 - 4 * np.sin(np.radians(phi)) ** 2, "--", color=GREY, lw=1.2, label=r"$1-4\sin^2\varphi$")
        else:
            ax.axhline(0, color=GREY, lw=0.8)
        for r in R:
            if key in r:
                colour_key = r["case"] if use_case_axis else r["Re"]
                ax.plot(r["phi"], r[key], color=col[colour_key], lw=1.6, label=run_label(r))
        ax.set_xlabel(r"$\varphi$ [$^\circ$]")
        ax.set_ylabel(ylab)
        ax.set_xticks([0, 45, 90, 135, 180, 225, 270, 315, 360])
        ax.set_xlim(0, 360)
        ax.grid(True, color="#e6e6e6", lw=0.6)
        if key == "Cp":
            ax.legend(frameon=False, fontsize=8, ncol=len(R) + 1, loc="upper center",
                      bbox_to_anchor=(0.5, -0.2))
        else:
            ax.legend(frameon=False, fontsize=8, ncol=2)
        f = os.path.join(out, fname)
        fig.savefig(f, dpi=a.dpi)
        plt.close(fig)
        print("saved", f)

    # ---- CD and CL against time ----------------------------------------------
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.0, 3.7), sharex=True)
    for r in R:
        colour_key = r["case"] if use_case_axis else r["Re"]
        a1.plot(r["g"]["tstar"], r["g"]["CDSPH"], color=col[colour_key], lw=1.3, label=run_label(r))
        a2.plot(r["g"]["tstar"], r["g"]["CLSPH"], color=col[colour_key], lw=1.3)
    a1.set_ylabel(r"$C_D$")
    a2.set_ylabel(r"$C_L$")
    a2.set_xlabel(r"$tU_\infty/D$")
    for ax in (a1, a2):
        ax.grid(True, color="#e6e6e6", lw=0.6)
    a1.legend(frameon=False, fontsize=8, ncol=min(4, len(R)))
    late = np.concatenate([r["g"]["CDSPH"][r["g"]["tstar"] >= 0.1 * r["tend"]].to_numpy() for r in R])
    if late.size:                               # hide the impulsive-start spike
        a1.set_ylim(min(0.0, late.min()), late.max() * 1.15)
    fig.tight_layout()
    f = os.path.join(out, "C_CD_CL_vs_time.png")
    fig.savefig(f, dpi=a.dpi)
    plt.close(fig)
    print("saved", f)

    # ---- mean CD split ------------------------------------------------------
    fig, ax = plt.subplots(figsize=(5.95, 3.7))
    xs = np.arange(len(R))
    cdp = np.array([r["CDp"] for r in R])
    cdv = np.array([r["CDv"] for r in R])
    ax.bar(xs, cdp, 0.6, color=PURPLE, label=r"$\overline{C}_{D,p}$")
    ax.bar(xs, cdv, 0.6, bottom=cdp, color=YELLOW, label=r"$\overline{C}_{D,v}$")
    for x, p_, v_ in zip(xs, cdp, cdv):
        ax.text(x, p_ + v_, f"{p_ + v_:.2f}", ha="center", va="bottom", fontsize=9, color=DARK)
    ax.set_xticks(xs)
    ax.set_xticklabels(
        [rf"$\mathrm{{{r['case']}}}$" if use_case_axis else f"{r['Re']:g}" for r in R]
    )
    ax.set_xlabel(r"$\mathrm{case}$" if use_case_axis else r"$Re$")
    ax.set_ylabel(r"$\overline{C}_D$")
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    spans = sorted({(round(r["t0"], 1), round(r["tend"], 1)) for r in R})
    ax.set_title(r"$\overline{(\cdot)}$: $tU_\infty/D \in$ "
                 + ", ".join(f"[{t0:g}, {t1:g}]" for t0, t1 in spans), fontsize=8, color=DARK, loc="left")
    f = os.path.join(out, "C_meanCD_vs_Re.png")
    fig.savefig(f, dpi=a.dpi)
    plt.close(fig)
    print("saved", f)

    # ---- vorticity ------------------------------------------------------------
    x0, x1, y0, y1 = [float(v) for v in a.window.split(",")]
    for r in R:
        if "snap" not in r:
            continue
        s = r["snap"]
        D, r0 = r["D"], r["r0"]
        xd, yd = s["x"].to_numpy() / D, s["y"].to_numpy() / D
        sel = (xd > x0 - 1) & (xd < x1 + 1) & (yd > y0 - 1) & (yd < y1 + 1)
        tri = mtri.Triangulation(xd[sel], yd[sel])
        xc, yc = xd[sel][tri.triangles].mean(1), yd[sel][tri.triangles].mean(1)
        tri.set_mask(np.hypot(xc, yc) < 0.999 * r0 / D)
        w = s["vorticity"].to_numpy()[sel] * D / r["U"]
        fig, ax = plt.subplots(figsize=(5.2, 2.9))
        pc = ax.tripcolor(tri, np.clip(w, -a.wmax, a.wmax), shading="gouraud", cmap="RdBu_r",
                          vmin=-a.wmax, vmax=a.wmax)
        ax.add_patch(plt.Circle((0, 0), r0 / D, color="#bfbfbf", zorder=3))
        ax.set_aspect("equal")
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_xlabel(r"$x/D$")
        ax.set_ylabel(r"$y/D$")
        if use_case_axis:
            title = rf"$\mathrm{{{r['case']}}},\ t^* = {r['snap_t']:.0f}$"
            filename = f"C_vorticity_{r['case']}.png"
        else:
            title = rf"$Re = {r['Re']:g}$,  $tU_\infty/D = {r['snap_t']:.0f}$"
            filename = f"C_vorticity_Re{r['Re']:g}.png"
        ax.set_title(title, fontsize=9, loc="left")
        cb = fig.colorbar(pc, ax=ax, shrink=0.75, pad=0.02, aspect=25)
        cb.set_label(r"$\omega D/U_\infty$")
        f = os.path.join(out, filename)
        fig.savefig(f, dpi=a.dpi)
        plt.close(fig)
        print("saved", f)

    # ---- nondimensional wake fields at the last output time ------------------
    field_runs = [r for r in R if "snap" in r]
    if field_runs:
        speed_max = max(
            float(np.nanmax(np.hypot(r["snap"]["u"], r["snap"]["v"]) / r["U"]))
            for r in field_runs
        )
        pressure_max = max(
            float(np.nanmax(np.abs(
                (r["snap"]["pressure"] - 0.0)
                / (0.5 * r["rho0"] * r["U"] ** 2)
            )))
            for r in field_runs
        )
        speed_max = max(speed_max, np.finfo(float).eps)
        pressure_max = max(pressure_max, np.finfo(float).eps)

        fig, axes = plt.subplots(
            2, len(field_runs), figsize=(3.25 * len(field_runs), 5.0),
            sharex=True, sharey=True, squeeze=False
        )
        speed_plot = pressure_plot = None
        for column, r in enumerate(field_runs):
            s = r["snap"]
            xd = s["x"].to_numpy() / r["D"]
            yd = s["y"].to_numpy() / r["D"]
            speed = np.hypot(s["u"].to_numpy(), s["v"].to_numpy()) / r["U"]
            pressure = s["pressure"].to_numpy() / (0.5 * r["rho0"] * r["U"] ** 2)
            selected = (
                (xd >= -2.0) & (xd <= 15.0) &
                (yd >= -4.0) & (yd <= 4.0)
            )
            tri = mtri.Triangulation(xd[selected], yd[selected])
            xc = xd[selected][tri.triangles].mean(axis=1)
            yc = yd[selected][tri.triangles].mean(axis=1)
            tri.set_mask(np.hypot(xc, yc) < 0.999 * r["r0"] / r["D"])

            speed_plot = axes[0, column].tripcolor(
                tri, np.clip(speed[selected], 0.0, speed_max),
                shading="gouraud", cmap="viridis", vmin=0.0, vmax=speed_max
            )
            pressure_plot = axes[1, column].tripcolor(
                tri, np.clip(pressure[selected], -pressure_max, pressure_max),
                shading="gouraud", cmap="RdBu_r",
                vmin=-pressure_max, vmax=pressure_max
            )
            for row in range(2):
                ax = axes[row, column]
                ax.add_patch(plt.Circle((0, 0), r["r0"] / r["D"], color="#bfbfbf", zorder=3))
                ax.set_aspect("equal")
                ax.set_xlim(-2.0, 15.0)
                ax.set_ylim(-4.0, 4.0)
                ax.set_xlabel(r"$x/D$")
                if column == 0:
                    ax.set_ylabel(r"$y/D$")

            if use_case_axis:
                field_title = rf"$\mathrm{{{r['case']}}},\ t^* = {r['snap_t']:.0f}$"
            else:
                field_title = rf"$Re = {r['Re']:g},\ tU_\infty/D = {r['snap_t']:.0f}$"
            axes[0, column].set_title(field_title, fontsize=9)

        fig.colorbar(
            speed_plot, ax=axes[0, :].tolist(), shrink=0.78, pad=0.02,
            label=r"$|\mathbf{u}|/U_\infty$"
        )
        fig.colorbar(
            pressure_plot, ax=axes[1, :].tolist(), shrink=0.78, pad=0.02,
            label=r"$(p-p_\infty)/(0.5\rho_0 U_\infty^2)$"
        )
        fig.savefig(os.path.join(out, "C_wake_fields.png"), dpi=a.dpi)
        plt.close(fig)
        print("saved", os.path.join(out, "C_wake_fields.png"))

    # ---- summary ----------------------------------------------------------------
    rows = [dict(Re=r["Re"], t_end=r["tend"], avg_from=r["t0"], CD_mean=r["CD"], CD_pressure=r["CDp"],
                 CD_viscous=r["CDv"], CL_amplitude=r["CLamp"], CL_rms=r["CLrms"],
                 sep_angle_upper_deg=r.get("sep_upper", np.nan),
                 sep_angle_lower_deg=r.get("sep_lower", np.nan),
                 recirculation_length_LD=r.get("Lr", np.nan), folder=r["folder"]) for r in R]
    S = pd.DataFrame(rows)
    S.to_csv(os.path.join(out, "C_summary.csv"), index=False)
    pd.set_option("display.width", 160)
    print("\n" + S.drop(columns="folder").to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print("Separation angle: from the front stagnation point, where Cf changes sign (NaN = no "
          "reversed flow on the wall).\nRecirculation length: from the rear of the cylinder to "
          "where u changes sign on y = 0 (0 = no reversed flow).")
    print("Short runs have not reached a steady or periodic state: report these numbers only for "
          "runs that have.")


def make_deck_figures():
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
    control_root = os.path.join(root, "control_test")
    comparison = os.path.join(control_root, "comparison")
    output = os.path.join(control_root, "comparison_deck")
    os.makedirs(output, exist_ok=True)
    cases = ("C0", "C1", "C2", "C3", "C4")
    colours = dict(zip(cases, RE_COLOURS))

    original_argv = sys.argv
    try:
        sys.argv = [__file__, control_root, "--out", output]
        main()
    finally:
        sys.argv = original_argv

    summary = pd.read_csv(os.path.join(comparison, "C_summary.csv"))
    summary["case"] = summary["folder"].map(lambda folder: os.path.basename(os.path.normpath(folder)))
    summary = summary[summary["case"].isin(cases)].set_index("case")

    # Rebuild the force figure from the existing global histories.
    force = {}
    late_drag = []
    for case in cases:
        folder = os.path.join(control_root, case)
        constants = read_constants(folder)
        files = glob.glob(os.path.join(folder, "PotentialFlowGlobalComparison_hdp_*.csv"))
        if not files:
            continue
        data = pd.read_csv(files[0])
        data["tstar"] = data["t"] * constants["inletVelocity"] / constants["Dcylinder"]
        force[case] = data
        late_drag.extend(data.loc[data["tstar"] >= 5.0, "CDSPH"].to_numpy())

    fig, (ax_cd, ax_cl) = plt.subplots(2, 1, figsize=(7.8, 5.2), sharex=True)
    for case, data in force.items():
        ax_cd.plot(data["tstar"], data["CDSPH"], color=colours[case], lw=1.3, label=case)
        ax_cl.plot(data["tstar"], data["CLSPH"] * 1.0e5, color=colours[case], lw=1.3)
    if late_drag:
        low, high = min(late_drag), max(late_drag)
        padding = max(0.02, 0.08 * (high - low))
        ax_cd.set_ylim(low - padding, high + padding)
    ax_cd.set_ylabel(r"$C_D$")
    ax_cl.set_ylabel(r"$C_L \times 10^{5}$")
    ax_cl.set_xlabel(r"$tU_\infty/D$")
    for axis in (ax_cd, ax_cl):
        axis.grid(True, color="#e6e6e6", lw=0.6)
    handles, labels = ax_cd.get_legend_handles_labels()
    fig.legend(
        handles, labels, frameon=False, fontsize=9, ncol=len(handles),
        loc="upper center", bbox_to_anchor=(0.5, 0.99),
    )
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.13, top=0.87, hspace=0.1)
    fig.savefig(os.path.join(output, "C_CD_CL_vs_time.png"), dpi=250)
    plt.close(fig)

    # Rebuild Cf with the legend above the axes, using the existing wall histories.
    fig, ax = plt.subplots(figsize=(7.8, 4.5))
    for case in cases:
        if case not in summary.index:
            continue
        folder = os.path.join(control_root, case)
        constants = read_constants(folder)
        files = glob.glob(os.path.join(folder, "PotentialFlowLocalComparison_hdp_*.csv"))
        if not files:
            continue
        wall = pd.read_csv(
            files[0], usecols=["t", "layer", "thetaDeg", "tauWall"],
        )
        tstar = wall["t"] * constants["inletVelocity"] / constants["Dcylinder"]
        wall = wall[(wall["layer"] == 0) & (tstar >= float(summary.loc[case, "avg_from"]))]
        mean_wall = wall.groupby("thetaDeg")[["tauWall"]].mean().reset_index()
        phi = wall_phi(mean_wall["thetaDeg"].to_numpy())
        tau = mean_wall["tauWall"].to_numpy()
        upper = (phi > 60) & (phi < 120)
        lower = (phi > 240) & (phi < 300)
        sign_upper = np.sign(np.median(tau[upper])) or 1.0
        sign_lower = np.sign(np.median(tau[lower])) or -sign_upper
        cf = np.where(phi <= 180, sign_upper * tau, sign_lower * tau) / (
            0.5 * constants["rho0"] * constants["inletVelocity"] ** 2
        )
        order = np.argsort(phi)
        ax.plot(phi[order], cf[order], color=colours[case], lw=1.5, label=case)
    ax.axhline(0.0, color=GREY, lw=0.8)
    ax.set_xlabel(r"$\varphi$ [$^\circ$]")
    ax.set_ylabel(r"$C_f$")
    ax.set_xlim(0, 360)
    ax.set_xticks([0, 45, 90, 135, 180, 225, 270, 315, 360])
    ax.grid(True, color="#e6e6e6", lw=0.6)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles, labels, frameon=False, fontsize=9, ncol=len(handles),
        loc="upper center", bbox_to_anchor=(0.5, 0.99),
    )
    fig.subplots_adjust(left=0.12, right=0.98, bottom=0.16, top=0.87)
    fig.savefig(os.path.join(output, "C_Cf_wall_vs_Re.png"), dpi=250)
    plt.close(fig)

    # Rebuild the mean-drag bars with the legend outside the plotting area.
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    selected = summary.loc[[case for case in cases if case in summary.index]]
    x = np.arange(len(selected))
    cdp = selected["CD_pressure"].to_numpy()
    cdv = selected["CD_viscous"].to_numpy()
    ax.bar(x, cdp, 0.6, color=PURPLE, label=r"$\overline{C}_{D,p}$")
    ax.bar(x, cdv, 0.6, bottom=cdp, color=YELLOW, label=r"$\overline{C}_{D,v}$")
    for xpos, pressure, viscous in zip(x, cdp, cdv):
        ax.text(xpos, pressure + viscous + 0.02, f"{pressure + viscous:.2f}", ha="center", va="bottom", fontsize=9, color=DARK)
    ax.set_xticks(x)
    ax.set_xticklabels(selected.index)
    ax.set_xlabel("case")
    ax.set_ylabel(r"$\overline{C}_D$")
    ax.set_ylim(0, float(np.max(cdp + cdv)) * 1.22 if len(x) else 1.0)
    ax.legend(frameon=False, fontsize=9, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.01))
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.9))
    fig.savefig(os.path.join(output, "C_meanCD_vs_Re.png"), dpi=250)
    plt.close(fig)

    # Keep one radial-density panel per case, as in the original comparison figure.
    density_profiles = []
    for case in cases:
        folder = os.path.join(control_root, case)
        constants = read_constants(folder)
        files, times = snapshot_files(folder)
        if not files:
            continue
        particles = read_snapshot(files[-1])
        fluid = particles[particles["type"] == "fluid"]
        x = fluid["x"].to_numpy()
        y = fluid["y"].to_numpy()
        theta = np.arctan2(y, x)
        angle_tolerance = 0.2 * (2.0 * np.pi / int(constants["NTheta"]))
        on_ray = (x > constants["r0"]) & (np.abs(theta) <= angle_tolerance)
        xline = (x[on_ray] - constants["r0"]) / constants["Dcylinder"]
        rholine = fluid.loc[on_ray, "rho"].to_numpy() / constants["rho0"]
        order = np.argsort(xline)
        density_profiles.append((case, times[-1] * constants["inletVelocity"] / constants["Dcylinder"],
                                 xline[order], rholine[order]))

    fig, axes = plt.subplots(
        len(density_profiles), 1, figsize=(10.0, 6.5), sharex=True, squeeze=False,
    )
    for ax, (case, tstar, xline, rholine) in zip(axes[:, 0], density_profiles):
        ax.plot(xline, rholine, color=colours[case], lw=1.3)
        ax.set_ylabel(r"$\rho/\rho_0$")
        ax.set_title(rf"$\mathrm{{{case}}},\ t^*={tstar:.0f},\ \theta=0$", loc="left", fontsize=9)
        ax.set_xlim(0.0, 20.0)
        ax.grid(True, color="#e6e6e6", lw=0.6)
    axes[-1, 0].set_xlabel(r"$(r-r_0)/D$")
    fig.tight_layout()
    fig.savefig(os.path.join(output, "radial density.png"), dpi=250)
    plt.close(fig)
    print(f"Saved deck-only figures in {output}")


if __name__ == "__main__":
    make_deck_figures()
