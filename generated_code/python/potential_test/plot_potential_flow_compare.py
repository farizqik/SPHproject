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
  python generated_code/python/potential_test/plot_potential_flow_compare.py path/to/free-slip_run_folder
  python generated_code/python/potential_test/plot_potential_flow_compare.py --compare-root potential_test
Options
  --zoom Z   half-width of the map in units of D (default 3)
  --time T   snapshot time to use for Cp and the map (default: last)
  --dpi N    figure resolution (default 300)
"""
import argparse
import glob
import json
import os
import re
from pathlib import Path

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


P_CASES = ("P0", "P1", "P2", "P3")
P_COLOURS = {
    "P0": PURPLE,
    "P1": YELLOW,
    "P2": GREY,
    "P3": DARK,
}


def potential_comparison(root, out, dpi, exclude_cases=()):
    root = Path(root)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)

    state_path = root / "run_state.json"
    state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.is_file() else {}
    cache_path = out / "P_timeseries.csv"
    source_cache_path = root / "comparison" / "P_timeseries.csv"
    if not source_cache_path.is_file():
        source_cache_path = cache_path
    cached = {}
    if source_cache_path.is_file() and source_cache_path.read_text(encoding="utf-8").strip():
        old = pd.read_csv(source_cache_path)
        for row in old.to_dict("records"):
            cached[(row["case"], row["snapshot"])] = row

    runs = []
    records = []
    summaries = []
    for case in P_CASES:
        if case in exclude_cases:
            continue
        folder = root / case
        case_state = state.get(case, {})
        if case_state.get("status") != "finished":
            continue
        files, times = snapshot_files(str(folder))
        if not files:
            continue

        c = read_constants(str(folder))
        U, D = c["inletVelocity"], c["Dcylinder"]
        r0, rho0 = c["r0"], c["rho0"]
        snapshots = []
        for file_path, time_value in zip(files, times):
            name = Path(file_path).name
            modified = Path(file_path).stat().st_mtime_ns
            old_row = cached.get((case, name))
            if old_row is not None and int(old_row["mtime_ns"]) == modified:
                row = old_row
            else:
                header = read_snapshot_header(file_path)
                particles = read_snapshot(file_path)
                fluid = particles[particles["type"] == "fluid"]
                x = fluid["x"].to_numpy()
                y = fluid["y"].to_numpy()
                u = fluid["u"].to_numpy()
                v = fluid["v"].to_numpy()
                radius = np.hypot(x, y)
                cosine = x / radius
                sine = y / radius
                ratio = r0 * r0 / (radius * radius)
                ur = U * (1.0 - ratio) * cosine
                ut = -U * (1.0 + ratio) * sine
                u_exact = ur * cosine - ut * sine
                v_exact = ur * sine + ut * cosine
                speed_error = (
                    np.hypot(u, v) - np.hypot(u_exact, v_exact)
                ) / U
                row = {
                    "case": case,
                    "snapshot": name,
                    "mtime_ns": modified,
                    "tstar": header["t"] * U / D,
                    "L2_speed": float(np.sqrt(np.mean(speed_error ** 2))),
                    "KE": header["KE"],
                }
            snapshots.append((file_path, time_value))
            records.append(row)

        ts = pd.DataFrame([r for r in records if r["case"] == case]).sort_values("tstar")
        ts["KE_ratio"] = ts["KE"] / ts["KE"].iloc[0]
        ts["status"] = case_state.get("status", "running")

        global_files = glob.glob(str(folder / "PotentialFlowGlobalComparison_hdp_*.csv"))
        global_data = pd.read_csv(global_files[0]) if global_files else pd.DataFrame()
        if not global_data.empty:
            global_data["tstar"] = global_data["t"] * U / D
            ts["CD"] = np.interp(ts["tstar"], global_data["tstar"], global_data["CDSPH"])
            ts["CL"] = np.interp(ts["tstar"], global_data["tstar"], global_data["CLSPH"])
            max_abs_cd = float(np.nanmax(np.abs(global_data["CDSPH"])))
            max_abs_cl = float(np.nanmax(np.abs(global_data["CLSPH"])))
        else:
            ts["CD"] = np.nan
            ts["CL"] = np.nan
            max_abs_cd = np.nan
            max_abs_cl = np.nan
        records = [
            row for row in records
            if row["case"] != case
        ] + ts.drop(columns="status").to_dict("records")

        local_files = glob.glob(str(folder / "PotentialFlowLocalComparison_hdp_*.csv"))
        cp_l2 = np.nan
        local_data = pd.read_csv(local_files[0]) if local_files else pd.DataFrame()
        if not local_data.empty:
            wall = local_data[local_data["layer"] == 0]
            local_times = wall["t"].drop_duplicates().to_numpy()
            target_time = 20.0 * D / U
            selected_time = local_times[np.argmin(np.abs(local_times - target_time))]
            selected_wall = wall[wall["t"] == selected_time].sort_values("thetaDeg")
            cp_l2 = float(np.sqrt(np.mean(selected_wall["errorCp"].to_numpy() ** 2)))

        final_index = int(np.argmin(np.abs(ts["tstar"].to_numpy() - 20.0)))
        final = ts.iloc[final_index]
        summaries.append({
            "case": case,
            "tstar_end": float(ts["tstar"].max()),
            "L2_speed_t20": float(final["L2_speed"]),
            "L2_Cp_t20": cp_l2,
            "KE_drift_pct": float((final["KE_ratio"] - 1.0) * 100.0),
            "max_abs_CD": max_abs_cd,
            "max_abs_CL": max_abs_cl,
            "wall_clock_s": case_state.get("wall_clock_s", np.nan),
            "status": case_state.get("status", "running"),
        })
        runs.append({
            "case": case,
            "folder": folder,
            "constants": c,
            "snapshots": snapshots,
            "timeseries": ts,
            "local": local_data,
        })

    timeseries = pd.DataFrame(records)
    if not timeseries.empty:
        timeseries = timeseries.drop_duplicates(["case", "snapshot"]).sort_values(["case", "tstar"])
    timeseries.to_csv(cache_path, index=False)
    p1_rows = [row for row in cached.values() if row["case"] == "P1"]
    if not p1_rows and not timeseries.empty:
        p1_rows = timeseries[timeseries["case"] == "P1"].to_dict("records")
    p1_timeseries = pd.DataFrame(p1_rows)
    if not p1_timeseries.empty:
        p1_timeseries = p1_timeseries.sort_values("tstar")
        fig, axes = plt.subplots(2, 2, figsize=(9.0, 5.6))
        axes[0, 0].semilogy(
            p1_timeseries.loc[p1_timeseries["L2_speed"] > 0, "tstar"],
            p1_timeseries.loc[p1_timeseries["L2_speed"] > 0, "L2_speed"],
            color=YELLOW, lw=1.5,
        )
        axes[0, 0].set_ylabel(r"$L_2\left(|\mathbf{u}|/U_\infty\right)$")
        axes[0, 1].plot(p1_timeseries["tstar"], p1_timeseries["KE_ratio"], color=YELLOW, lw=1.5)
        axes[0, 1].set_ylabel(r"$E_k/E_{k,0}$")
        axes[1, 0].plot(p1_timeseries["tstar"], p1_timeseries["CD"], color=YELLOW, lw=1.5)
        axes[1, 0].set_ylabel(r"$C_D$")
        axes[1, 1].plot(p1_timeseries["tstar"], p1_timeseries["CL"], color=YELLOW, lw=1.5)
        axes[1, 1].set_ylabel(r"$C_L$")
        for ax in axes.flat:
            ax.set_xlabel(r"$tU_\infty/D$")
            ax.grid(True, color="#e6e6e6", lw=0.6)
        fig.suptitle("P1: no diffusion")
        fig.tight_layout()
        fig.savefig(out / "P1_instability_diagnostics.png", dpi=dpi)
        plt.close(fig)
    summary = pd.DataFrame(summaries, columns=[
        "case", "tstar_end", "L2_speed_t20", "L2_Cp_t20",
        "KE_drift_pct", "max_abs_CD", "max_abs_CL", "wall_clock_s", "status",
    ])
    summary.to_csv(out / "P_summary.csv", index=False)

    def save_empty(name, title):
        fig, ax = plt.subplots(figsize=(8.5, 4.5))
        ax.text(0.5, 0.5, "Waiting for completed cases", ha="center", va="center")
        ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(out / name, dpi=dpi)
        plt.close(fig)

    if not runs:
        for name, title in (
            ("P_Cp_wall.png", "Wall pressure coefficient"),
            ("P_L2_speed_vs_time.png", "Velocity-magnitude error"),
            ("P_KE_vs_time.png", "Kinetic energy"),
            ("P_CD_CL_vs_time.png", "Force coefficients"),
            ("P_velocity_error_map.png", "Velocity error field"),
            ("P_rho_theta0.png", "Density along theta = 0"),
        ):
            save_empty(name, title)
        print("No completed potential-flow cases yet.")
        return

    # Surface pressure at the three requested times.
    theta = np.linspace(0.0, 360.0, 721)
    exact_cp = 1.0 - 4.0 * np.sin(np.radians(theta)) ** 2
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.5), sharey=True)
    for ax, target_tstar in zip(axes, (5.0, 10.0, 20.0)):
        ax.plot(theta, exact_cp, color=DARK, lw=1.2, ls="--", label=r"$1-4\sin^2\theta$")
        for run in runs:
            local = run["local"]
            if local.empty:
                continue
            c = run["constants"]
            target_time = target_tstar * c["Dcylinder"] / c["inletVelocity"]
            wall = local[local["layer"] == 0]
            available = wall["t"].drop_duplicates().to_numpy()
            if not len(available):
                continue
            selected_time = available[np.argmin(np.abs(available - target_time))]
            values = wall[wall["t"] == selected_time].sort_values("thetaDeg")
            ax.plot(
                values["thetaDeg"], values["CpSPH"], color=P_COLOURS[run["case"]],
                lw=1.2, label=run["case"],
            )
        ax.set_title(rf"$t^*={target_tstar:g}$")
        ax.set_xlabel(r"$\theta$ [$^\circ$]")
        ax.set_xlim(0, 360)
        ax.grid(True, color="#e6e6e6", lw=0.6)
    axes[0].set_ylabel(r"$C_p$")
    axes[-1].legend(frameon=False, fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(out / "P_Cp_wall.png", dpi=dpi)
    plt.close(fig)

    # L2 error of the scalar speed magnitude, normalized by U_inf.
    fig, ax = plt.subplots(figsize=(7.8, 4.2))
    for run in runs:
        ts = run["timeseries"]
        positive = ts[ts["L2_speed"] > 0]
        ax.semilogy(
            positive["tstar"], positive["L2_speed"], color=P_COLOURS[run["case"]],
            lw=1.5, label=run["case"],
        )
    ax.set_xlabel(r"$tU_\infty/D$")
    ax.set_ylabel(r"$L_2\left(|\mathbf{u}|/U_\infty\right)$")
    ax.grid(True, color="#e6e6e6", lw=0.6)
    ax.legend(frameon=False, ncol=4)
    fig.tight_layout()
    fig.savefig(out / "P_L2_speed_vs_time.png", dpi=dpi)
    plt.close(fig)

    # Kinetic energy relative to its initial value.
    fig, ax = plt.subplots(figsize=(7.8, 4.2))
    ax.axhline(1.0, color=GREY, lw=0.8, ls="--")
    for run in runs:
        ts = run["timeseries"]
        ax.plot(
            ts["tstar"], ts["KE_ratio"], color=P_COLOURS[run["case"]],
            lw=1.5, label=run["case"],
        )
    ax.set_xlabel(r"$tU_\infty/D$")
    ax.set_ylabel(r"$E_k/E_{k,0}$")
    ax.grid(True, color="#e6e6e6", lw=0.6)
    ax.legend(frameon=False, ncol=4)
    fig.tight_layout()
    fig.savefig(out / "P_KE_vs_time.png", dpi=dpi)
    plt.close(fig)

    # Drag and lift coefficients.
    fig, (ax_cd, ax_cl) = plt.subplots(2, 1, figsize=(7.8, 5.2), sharex=True)
    for run in runs:
        ts = run["timeseries"]
        ax_cd.plot(ts["tstar"], ts["CD"], color=P_COLOURS[run["case"]], lw=1.3, label=run["case"])
        ax_cl.plot(ts["tstar"], ts["CL"], color=P_COLOURS[run["case"]], lw=1.3, label=run["case"])
    for ax, label in ((ax_cd, r"$C_D$"), (ax_cl, r"$C_L$")):
        ax.axhline(0.0, color=GREY, lw=0.7)
        ax.set_ylabel(label)
        ax.grid(True, color="#e6e6e6", lw=0.6)
    ax_cl.set_xlabel(r"$tU_\infty/D$")
    ax_cd.legend(frameon=False, ncol=4)
    fig.tight_layout()
    fig.savefig(out / "P_CD_CL_vs_time.png", dpi=dpi)
    plt.close(fig)

    # Speed-magnitude error maps; every case uses one common colour range.
    map_data = []
    for run in runs:
        c = run["constants"]
        files, times = snapshot_files(str(run["folder"]))
        k = int(np.argmin(np.abs(times * c["inletVelocity"] / c["Dcylinder"] - 20.0)))
        particles = read_snapshot(files[k])
        fluid = particles[particles["type"] == "fluid"]
        x = fluid["x"].to_numpy()
        y = fluid["y"].to_numpy()
        radius = np.hypot(x, y)
        cosine, sine = x / radius, y / radius
        ratio = c["r0"] ** 2 / radius ** 2
        ur = c["inletVelocity"] * (1.0 - ratio) * cosine
        ut = -c["inletVelocity"] * (1.0 + ratio) * sine
        ue = ur * cosine - ut * sine
        ve = ur * sine + ut * cosine
        speed_error = np.abs(
            np.hypot(fluid["u"].to_numpy(), fluid["v"].to_numpy())
            - np.hypot(ue, ve)
        ) / c["inletVelocity"]
        selected = (np.abs(x) < 3.5 * c["Dcylinder"]) & (np.abs(y) < 3.5 * c["Dcylinder"])
        map_data.append((run["case"], x[selected] / c["Dcylinder"], y[selected] / c["Dcylinder"], speed_error[selected], times[k] * c["inletVelocity"] / c["Dcylinder"], c["r0"] / c["Dcylinder"]))
    vmax = max(float(np.nanmax(row[3])) for row in map_data)
    fig, axes = plt.subplots(1, len(map_data), figsize=(3.35 * len(map_data), 3.3), squeeze=False)
    fig.subplots_adjust(left=0.08, right=0.88, bottom=0.17, top=0.88, wspace=0.24)
    image = None
    for ax, (case, x, y, error, tstar, radius_ratio) in zip(axes[0], map_data):
        tri = masked_triangulation(x, y, 0.999 * radius_ratio)
        image = ax.tripcolor(tri, error, shading="gouraud", cmap="magma_r", vmin=0.0, vmax=vmax)
        ax.add_patch(plt.Circle((0.0, 0.0), radius_ratio, color="#bfbfbf", zorder=3))
        ax.set_aspect("equal")
        ax.set_xlim(-3.0, 3.0)
        ax.set_ylim(-3.0, 3.0)
        ax.set_title(rf"$\mathrm{{{case}}},\ t^*={tstar:.1f}$")
        ax.set_xlabel(r"$x/D$")
        ax.grid(False)
    axes[0][0].set_ylabel(r"$y/D$")
    colorbar_axes = fig.add_axes([0.91, 0.21, 0.018, 0.62])
    fig.colorbar(image, cax=colorbar_axes).set_label(
        r"$\left||\mathbf{u}|-|\mathbf{u}_{exact}|\right|/U_\infty$"
    )
    fig.savefig(out / "P_velocity_error_map.png", dpi=dpi)
    plt.close(fig)

    # Density on the downstream ray theta = 0, with common y limits.
    density_data = []
    for run in runs:
        c = run["constants"]
        files, times = snapshot_files(str(run["folder"]))
        k = int(np.argmin(np.abs(times * c["inletVelocity"] / c["Dcylinder"] - 20.0)))
        particles = read_snapshot(files[k])
        fluid = particles[particles["type"] == "fluid"]
        x = fluid["x"].to_numpy()
        y = fluid["y"].to_numpy()
        theta = np.arctan2(y, x)
        on_ray = (x > c["r0"]) & (np.abs(theta) <= 0.2 * (2.0 * np.pi / int(c["NTheta"])))
        xline = x[on_ray] / c["Dcylinder"]
        rholine = fluid.loc[on_ray, "rho"].to_numpy() / c["rho0"]
        order = np.argsort(xline)
        density_data.append((run["case"], xline[order], rholine[order]))
    density_ranges = {
        case: (float(np.nanmin(rholine)), float(np.nanmax(rholine)))
        for case, _, rholine in density_data
    }
    if not summary.empty:
        summary["rho_theta0_min_t20"] = summary["case"].map(
            {case: values[0] for case, values in density_ranges.items()}
        )
        summary["rho_theta0_max_t20"] = summary["case"].map(
            {case: values[1] for case, values in density_ranges.items()}
        )
        summary.to_csv(out / "P_summary.csv", index=False)
    ymin = min(float(np.nanmin(row[2])) for row in density_data)
    ymax = max(float(np.nanmax(row[2])) for row in density_data)
    pad = max(0.005, 0.05 * (ymax - ymin))
    fig, ax = plt.subplots(figsize=(7.8, 4.2))
    for case, xline, rholine in density_data:
        ax.plot(xline, rholine, color=P_COLOURS[case], lw=1.4, label=case)
    ax.set_xlabel(r"$x/D$")
    ax.set_ylabel(r"$\rho/\rho_0$")
    ax.set_xlim(0.5, 15.0)
    ax.set_ylim(ymin - pad, ymax + pad)
    ax.grid(True, color="#e6e6e6", lw=0.6)
    ax.legend(frameon=False, ncol=4)
    fig.tight_layout()
    fig.savefig(out / "P_rho_theta0.png", dpi=dpi)
    plt.close(fig)
    print(f"Compared {len(runs)} finished cases in {out}")


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", nargs="?", default=None)
    ap.add_argument("--zoom", type=float, default=3.0)
    ap.add_argument("--time", type=float, default=None)
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--out", default=None)
    ap.add_argument("--compare-root", default=None)
    ap.add_argument("--exclude-cases", nargs="*", default=[])
    a, _ = ap.parse_known_args()

    if a.compare_root:
        potential_comparison(
            a.compare_root, a.out or str(Path(a.compare_root) / "comparison"),
            a.dpi, exclude_cases=a.exclude_cases,
        )
        return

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
