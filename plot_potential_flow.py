"""
Test B: potential flow past the cylinder with a free-slip wall (EWCSPHCylinder.cpp with
boundaryCondition = "free-slip").

Reads, from one run folder
  SimulationConstants.csv                     U, D, r0, rho0 (defaults if missing)
  EWCSPH_hdp_<h>_t_<t>.csv                    snapshots; line 3 = L2 velocity, L2 ux, L2 vy,
                                              L2 rho, KE; particle table after the "ID" line
  PotentialFlowLocalComparison_hdp_<h>.csv    wall values per output time (layer 0 = wall)
  PotentialFlowGlobalComparison_hdp_<h>.csv   force coefficients per output time

Writes (in the run folder, or --out)
  B_Cp_surface.png          Cp(theta) on the wall, SPH vs exact 1 - 4 sin^2(theta)
  B_velocity_error_map.png  |u|/U and |u - u_exact|/U near the cylinder (last snapshot),
                            stacked; also B_velocity_map.png and B_velocity_error.png alone
  B_L2_KE_vs_time.png       L2 errors vs time and kinetic-energy drift in %
  B_timeseries.csv          t, L2 velocity, L2 rho, KE, KE drift, CD, CL
  and prints the numbers for the slide (final L2(u), max |dCp|, KE drift, density range)

Usage
  python plot_potential_flow.py path/to/free-slip_run_folder
  python plot_potential_flow.py            (no path: a folder dialog opens; Spyder: just Run)
Options
  --zoom Z   half-width of the map in units of D (default 3)
  --time T   snapshot time to use for Cp and the map (default: last)
  --dpi N    figure resolution (default 300)
"""
import argparse
import glob
import os
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

PURPLE, YELLOW, GREY, DARK = "#660099", "#FFCC33", "#999999", "#333333"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Open Sans", "Arial", "DejaVu Sans"],
    "font.size": 10, "axes.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.bbox": "tight",
})


# --------------------------------------------------------------------------
# Input helpers (same in plot_viscous.py)
# --------------------------------------------------------------------------
def ask_path(title="Choose the free-slip run folder"):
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
    return c


def snapshot_files(folder):
    files = glob.glob(os.path.join(folder, "EWCSPH_hdp_*_t_*.csv"))
    tt = [float(re.search(r"_t_([0-9.eE+-]+)\.csv$", f).group(1)) for f in files]
    order = np.argsort(tt)
    return [files[i] for i in order], np.array(tt)[order]


def read_snapshot_header(f):
    with open(f) as fh:
        lines = [next(fh) for _ in range(5)]
    vals = [float(v) for v in lines[2].strip().split(",") if v != ""]
    t = float(lines[4].strip().split(",")[1])
    return dict(t=t, L2vel=vals[0], L2u=vals[1], L2v=vals[2], L2rho=vals[3], KE=vals[4])


def read_snapshot(f):
    d = pd.read_csv(f, skiprows=5)
    d.columns = [c.strip() for c in d.columns]
    return d


def masked_triangulation(x, y, rmin):
    tri = mtri.Triangulation(x, y)
    xc = x[tri.triangles].mean(axis=1)
    yc = y[tri.triangles].mean(axis=1)
    tri.set_mask(np.hypot(xc, yc) < rmin)
    return tri


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", nargs="?", default=None)
    ap.add_argument("--zoom", type=float, default=3.0)
    ap.add_argument("--time", type=float, default=None)
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--out", default=None)
    a, _ = ap.parse_known_args()

    folder = a.path or ask_path()
    if os.path.isfile(folder):
        folder = os.path.dirname(folder)
    c = read_constants(folder)
    U, D, r0, rho0 = c["inletVelocity"], c["Dcylinder"], c["r0"], c["rho0"]
    if str(c.get("boundaryCondition", "free-slip")) != "free-slip":
        print(f"Warning: boundaryCondition = {c.get('boundaryCondition')} (test B expects free-slip)")
    out = a.out or folder
    os.makedirs(out, exist_ok=True)

    files, times = snapshot_files(folder)
    if not files:
        raise SystemExit(f"No EWCSPH_hdp_*_t_*.csv in {folder}")
    print(f"Folder: {folder}\n{len(files)} snapshots, t U/D = {times[0] * U / D:g} … {times[-1] * U / D:g}")

    # ---- time series from the snapshot headers ------------------------------
    ts = pd.DataFrame([read_snapshot_header(f) for f in files])
    ts["KEdrift_pct"] = 100.0 * (ts["KE"] - ts["KE"].iloc[0]) / ts["KE"].iloc[0]
    ts["tstar"] = ts["t"] * U / D
    gfile = glob.glob(os.path.join(folder, "PotentialFlowGlobalComparison_hdp_*.csv"))
    if gfile:
        g = pd.read_csv(gfile[0], usecols=["t", "CDSPH", "CLSPH"])
        ts = pd.merge_asof(ts.sort_values("t"), g.sort_values("t"), on="t", direction="nearest")
    ts.to_csv(os.path.join(out, "B_timeseries.csv"), index=False)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.8, 3.6))
    pos = ts[(ts["L2vel"] > 0) & (ts["L2rho"] > 0)]      # t = 0 is exact (zero error)
    ax1.semilogy(pos["tstar"], pos["L2vel"], color=PURPLE, lw=1.8, label=r"$L_2(\mathbf{u})$")
    ax1.semilogy(pos["tstar"], pos["L2rho"], color=GREY, lw=1.8, label=r"$L_2(\rho)$")
    ax1.set_xlabel(r"$tU_\infty/D$")
    ax1.set_ylabel(r"$L_2$")
    ax1.legend(frameon=False)
    ax1.grid(True, color="#e6e6e6", lw=0.6)
    ax2.plot(ts["tstar"], ts["KEdrift_pct"], color=PURPLE, lw=1.8)
    ax2.axhline(0, color=GREY, lw=0.8, ls="--")
    ax2.set_xlabel(r"$tU_\infty/D$")
    ax2.set_ylabel(r"$(E_k - E_{k,0})/E_{k,0}$  [%]")
    ax2.grid(True, color="#e6e6e6", lw=0.6)
    fig.tight_layout()
    f = os.path.join(out, "B_L2_KE_vs_time.png")
    fig.savefig(f, dpi=a.dpi)
    plt.close(fig)
    print("saved", f)

    # ---- choose the snapshot ------------------------------------------------
    k = len(files) - 1 if a.time is None else int(np.argmin(abs(times - a.time)))
    tsel = times[k]

    # ---- surface Cp -----------------------------------------------------------
    lfile = glob.glob(os.path.join(folder, "PotentialFlowLocalComparison_hdp_*.csv"))
    maxdCp = np.nan
    if lfile:
        L = pd.read_csv(lfile[0], usecols=["t", "layer", "thetaDeg", "CpSPH", "CpExact"])
        L = L[L["layer"] == 0]
        tl = L["t"].unique()
        tpick = tl[np.argmin(abs(tl - tsel))]
        w = L[L["t"] == tpick].sort_values("thetaDeg")
        maxdCp = np.nanmax(abs(w["CpSPH"] - w["CpExact"]))
        th = np.linspace(0, 360, 721)
        fig, ax = plt.subplots(figsize=(3.9, 3.75))
        ax.plot(th, 1 - 4 * np.sin(np.radians(th)) ** 2, color=GREY, lw=1.6, label=r"$1-4\sin^2\theta$")
        ax.plot(w["thetaDeg"], w["CpSPH"], "o", color=PURPLE, ms=2.6, label=r"$C_p^{\mathrm{SPH}}$")
        ax.set_xlabel(r"$\theta$ [$^\circ$]")
        ax.set_ylabel(r"$C_p$")
        ax.set_xticks([0, 90, 180, 270, 360])
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=8)
        ax.grid(True, color="#e6e6e6", lw=0.6)
        ax.text(0.02, 0.98, rf"$tU_\infty/D$ = {tpick * U / D:.1f}", transform=ax.transAxes,
                va="top", fontsize=8, color=DARK)
        f = os.path.join(out, "B_Cp_surface.png")
        fig.savefig(f, dpi=a.dpi)
        plt.close(fig)
        print("saved", f)
    else:
        print("No PotentialFlowLocalComparison file: Cp figure skipped.")

    # ---- velocity map and error ----------------------------------------------
    d = read_snapshot(files[k])
    fl = d[d["type"] == "fluid"]
    x, y = fl["x"].to_numpy(), fl["y"].to_numpy()
    r = np.hypot(x, y)
    th = np.arctan2(y, x)
    ur = U * (1 - r0 ** 2 / r ** 2) * np.cos(th)
    ut = -U * (1 + r0 ** 2 / r ** 2) * np.sin(th)
    ue = ur * np.cos(th) - ut * np.sin(th)
    ve = ur * np.sin(th) + ut * np.cos(th)
    vel = np.hypot(fl["u"], fl["v"]).to_numpy() / U
    err = np.hypot(fl["u"] - ue, fl["v"] - ve).to_numpy() / U
    rho = fl["rho"].to_numpy() / rho0

    sel = (abs(x) < (a.zoom + 0.5) * D) & (abs(y) < (a.zoom + 0.5) * D)
    tri = masked_triangulation(x[sel] / D, y[sel] / D, 0.999 * r0 / D)
    fig, axs = plt.subplots(2, 1, figsize=(3.9, 3.75 * 1.6), sharex=True)
    for ax, val, lab, cm in ((axs[0], vel[sel], r"$|\mathbf{u}|/U_\infty$", "magma"),
                             (axs[1], err[sel], r"$|\mathbf{u}-\mathbf{u}_{exact}|/U_\infty$", "magma_r")):
        pc = ax.tripcolor(tri, val, shading="gouraud", cmap=cm)
        ax.add_patch(plt.Circle((0, 0), r0 / D, color="#bfbfbf", zorder=3))
        ax.set_aspect("equal")
        ax.set_xlim(-a.zoom, a.zoom)
        ax.set_ylim(-a.zoom, a.zoom)
        ax.set_ylabel(r"$y/D$")
        cb = fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.02)
        cb.set_label(lab)
    axs[1].set_xlabel(r"$x/D$")
    fig.tight_layout()
    f = os.path.join(out, "B_velocity_error_map.png")
    fig.savefig(f, dpi=a.dpi)
    plt.close(fig)
    print("saved", f)
    # the two panels also as separate square figures
    for name, val, lab, cm in (("B_velocity_map.png", vel[sel], r"$|\mathbf{u}|/U_\infty$", "magma"),
                               ("B_velocity_error.png", err[sel], r"$|\mathbf{u}-\mathbf{u}_{exact}|/U_\infty$", "magma_r")):
        fig, ax = plt.subplots(figsize=(3.9, 3.4))
        pc = ax.tripcolor(tri, val, shading="gouraud", cmap=cm)
        ax.add_patch(plt.Circle((0, 0), r0 / D, color="#bfbfbf", zorder=3))
        ax.set_aspect("equal")
        ax.set_xlim(-a.zoom, a.zoom)
        ax.set_ylim(-a.zoom, a.zoom)
        ax.set_xlabel(r"$x/D$")
        ax.set_ylabel(r"$y/D$")
        fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.02).set_label(lab)
        f = os.path.join(out, name)
        fig.savefig(f, dpi=a.dpi)
        plt.close(fig)
        print("saved", f)

    # ---- numbers for the slide -------------------------------------------------
    last = ts.iloc[-1]
    print("\nNumbers for slide 15 (State line):")
    print(f"  t U/D             = {last['tstar']:.2f}")
    print(f"  L2(u) final       = {last['L2vel']:.3e}")
    print(f"  L2(rho) final     = {last['L2rho']:.3e}")
    print(f"  max |dCp|         = {maxdCp:.3f}  (at t U/D = {tsel * U / D:.2f})")
    print(f"  KE drift          = {last['KEdrift_pct']:+.3f} %  (max |drift| {ts['KEdrift_pct'].abs().max():.3f} %)")
    print(f"  rho/rho0 range    = {rho.min():.5f} … {rho.max():.5f}")
    print(f"  max local |u-u_ex|/U = {err.max():.3e}  at r/D = {r[np.argmax(err)] / D:.2f}")
    if "CDSPH" in ts:
        print(f"  CD, CL (exact 0)  = {last['CDSPH']:.3e}, {last['CLSPH']:.3e}")


if __name__ == "__main__":
    main()
