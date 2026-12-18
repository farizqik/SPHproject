import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FormatStrFormatter


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[3]
POTENTIAL_ROOT = ROOT / "potential_test"
RUN_ROOT = POTENTIAL_ROOT / "Nr_sensitivity"
OUT = RUN_ROOT / "comparison"
BASELINE_TIMESERIES = POTENTIAL_ROOT / "comparison" / "P_timeseries.csv"
CASE_ORDER = ("P0_Nr100", "P0_Nr200", "P2_Nr100", "P2_Nr200", "P3_Nr100")
CASE_FOLDERS = {
    "P0_Nr100": POTENTIAL_ROOT / "P0",
    "P0_Nr200": RUN_ROOT / "P0_Nr200",
    "P2_Nr100": POTENTIAL_ROOT / "P2",
    "P2_Nr200": RUN_ROOT / "P2_Nr200",
    "P3_Nr100": POTENTIAL_ROOT / "P3",
}
BASELINE_CASES = {
    "P0_Nr100": "P0",
    "P2_Nr100": "P2",
    "P3_Nr100": "P3",
}
COLOURS = {
    "P0_Nr100": "#660099",
    "P0_Nr200": "#660099",
    "P2_Nr100": "#999999",
    "P2_Nr200": "#999999",
    "P3_Nr100": "#333333",
}
LINESTYLES = {
    "P0_Nr100": "-",
    "P0_Nr200": "--",
    "P2_Nr100": "-",
    "P2_Nr200": "--",
    "P3_Nr100": "-",
}
LABELS = {
    "P0_Nr100": "P0, Nr=100",
    "P0_Nr200": "P0, Nr=200",
    "P2_Nr100": "P2, Nr=100",
    "P2_Nr200": "P2, Nr=200",
    "P3_Nr100": "P3, Nr=100",
}


def read_constants(folder):
    constants = {}
    with (folder / "SimulationConstants.csv").open(
        encoding="utf-8", newline=""
    ) as source:
        for line in source:
            parts = line.strip().split(",")
            if len(parts) >= 2:
                try:
                    constants[parts[0]] = float(parts[1])
                except ValueError:
                    constants[parts[0]] = parts[1]
    return constants


def snapshot_files(folder):
    files = []
    for path in folder.glob("EWCSPH_hdp_*_t_*.csv"):
        match = re.search(r"_t_([0-9.eE+-]+)\.csv$", path.name)
        if match:
            files.append((float(match.group(1)), path))
    return sorted(files, key=lambda row: row[0])


def read_snapshot_header(path):
    with path.open(encoding="utf-8") as source:
        lines = [next(source) for _ in range(5)]
    values = [float(value) for value in lines[2].strip().split(",") if value]
    return {
        "time": float(lines[4].strip().split(",")[1]),
        "KE": values[4],
    }


def calculate_speed_error(snapshot, constants):
    particles = pd.read_csv(snapshot, skiprows=5)
    particles.columns = [column.strip() for column in particles.columns]
    fluid = particles[particles["type"] == "fluid"]
    x = fluid["x"].to_numpy()
    y = fluid["y"].to_numpy()
    u = fluid["u"].to_numpy()
    v = fluid["v"].to_numpy()
    radius = np.hypot(x, y)
    cosine, sine = x / radius, y / radius
    ratio = float(constants["r0"]) ** 2 / radius**2
    ur = float(constants["inletVelocity"]) * (1.0 - ratio) * cosine
    ut = -float(constants["inletVelocity"]) * (1.0 + ratio) * sine
    exact_u = ur * cosine - ut * sine
    exact_v = ur * sine + ut * cosine
    error = (np.hypot(u, v) - np.hypot(exact_u, exact_v)) / float(
        constants["inletVelocity"]
    )
    return float(np.sqrt(np.mean(error**2)))


def load_new_case_history(case, cache):
    folder = CASE_FOLDERS[case]
    constants = read_constants(folder)
    scale = float(constants["inletVelocity"]) / float(constants["Dcylinder"])
    global_files = list(folder.glob("PotentialFlowGlobalComparison_hdp_*.csv"))
    if not global_files:
        raise FileNotFoundError(f"No force-history file in {folder}.")
    global_data = pd.read_csv(global_files[0])
    global_tstar = global_data["t"].to_numpy() * scale
    cached = {
        row["snapshot"]: row
        for row in cache
        if row.get("case") == case
    }
    rows = []
    files = snapshot_files(folder)
    if not files:
        raise FileNotFoundError(f"No snapshots in {folder}.")
    for _, path in files:
        modified = path.stat().st_mtime_ns
        previous = cached.get(path.name)
        if previous is not None and int(previous["mtime_ns"]) == modified:
            row = previous.copy()
        else:
            header = read_snapshot_header(path)
            tstar = header["time"] * scale
            row = {
                "case": case,
                "snapshot": path.name,
                "mtime_ns": modified,
                "tstar": tstar,
                "L2_speed": calculate_speed_error(path, constants),
                "KE": header["KE"],
                "CD": float(np.interp(tstar, global_tstar, global_data["CDSPH"])),
                "CL": float(np.interp(tstar, global_tstar, global_data["CLSPH"])),
            }
        rows.append(row)
    initial_ke = float(rows[0]["KE"])
    for row in rows:
        row["KE_ratio"] = float(row["KE"]) / initial_ke
    return rows


def load_density_profile(case):
    folder = CASE_FOLDERS[case]
    constants = read_constants(folder)
    files = snapshot_files(folder)
    scale = float(constants["inletVelocity"]) / float(constants["Dcylinder"])
    _, path = min(files, key=lambda item: abs(item[0] * scale - 20.0))
    particles = pd.read_csv(path, skiprows=5)
    particles.columns = [column.strip() for column in particles.columns]
    fluid = particles[particles["type"] == "fluid"]
    x = fluid["x"].to_numpy()
    y = fluid["y"].to_numpy()
    theta = np.arctan2(y, x)
    on_ray = (
        (x > float(constants["r0"]))
        & (np.abs(theta) <= 0.2 * (2.0 * np.pi / int(constants["NTheta"])))
    )
    xline = x[on_ray] / float(constants["Dcylinder"])
    rholine = fluid.loc[on_ray, "rho"].to_numpy() / float(constants["rho0"])
    order = np.argsort(xline)
    return xline[order], rholine[order]


def main():
    if not BASELINE_TIMESERIES.is_file():
        raise FileNotFoundError(f"Existing baseline histories missing: {BASELINE_TIMESERIES}")
    OUT.mkdir(parents=True, exist_ok=True)
    cache_path = OUT / "Nr_time_histories.csv"
    cache_rows = (
        pd.read_csv(cache_path).to_dict("records")
        if cache_path.is_file() and cache_path.stat().st_size
        else []
    )
    baseline = pd.read_csv(BASELINE_TIMESERIES)

    all_rows = []
    for case in CASE_ORDER:
        if case in BASELINE_CASES:
            source_case = BASELINE_CASES[case]
            selected = baseline[baseline["case"] == source_case]
            for row in selected.to_dict("records"):
                row["case"] = case
                all_rows.append(row)
        else:
            case_rows = load_new_case_history(case, cache_rows)
            all_rows.extend(case_rows)
    timeseries = pd.DataFrame(all_rows)
    timeseries = timeseries.sort_values(["case", "tstar"])
    timeseries.to_csv(cache_path, index=False, float_format="%.10g")

    figure, axes = plt.subplots(3, 2, figsize=(12.2, 7.5))
    axes[2, 1].set_axis_off()
    history_axes = (
        (axes[0, 0], "L2_speed", r"$L_2(|\mathbf{u}|/U_\infty)$", True),
        (axes[0, 1], "KE_ratio", r"$E_k/E_{k,0}$", False),
        (axes[1, 0], "CD", r"$C_D$", False),
        (axes[2, 0], "CL_scaled", r"$C_L\times10^{6}$", False),
    )
    timeseries["CL_scaled"] = timeseries["CL"].astype(float) * 1.0e6
    for ax, column, ylabel, log_scale in history_axes:
        if column == "CL_scaled":
            ax.axhline(0.0, color="#999999", lw=0.7)
        elif column == "KE_ratio":
            ax.axhline(1.0, color="#999999", lw=0.7, ls="--")
        elif column == "CD":
            ax.axhline(0.0, color="#999999", lw=0.7)
        for case in CASE_ORDER:
            rows = timeseries[timeseries["case"] == case]
            values = rows[column].astype(float)
            if log_scale:
                positive = values > 0
                xvalues = rows.loc[positive, "tstar"]
                values = values.loc[positive]
                ax.semilogy(
                    xvalues,
                    values,
                    color=COLOURS[case],
                    ls=LINESTYLES[case],
                    lw=1.35,
                )
            else:
                ax.plot(
                    rows["tstar"],
                    values,
                    color=COLOURS[case],
                    ls=LINESTYLES[case],
                    lw=1.35,
                )
        ax.set_ylabel(ylabel)
        ax.set_xlabel(r"$t^*$")
        ax.grid(True, color="#e6e6e6", lw=0.6)

    ax_density = axes[1, 1]
    density_data = {}
    for case in CASE_ORDER:
        xline, rholine = load_density_profile(case)
        density_data[case] = rholine
        ax_density.plot(
            xline,
            rholine,
            color=COLOURS[case],
            ls=LINESTYLES[case],
            lw=1.35,
        )
    combined_density = np.concatenate(list(density_data.values()))
    ymin, ymax = float(np.nanmin(combined_density)), float(np.nanmax(combined_density))
    padding = max(0.00015, 0.06 * (ymax - ymin))
    ax_density.set_ylim(ymin - padding, ymax + padding)
    ax_density.set_xlim(0.5, 15.0)
    ax_density.set_xlabel(r"$x/D$")
    ax_density.set_ylabel(r"$\rho/\rho_0$")
    ax_density.yaxis.set_major_formatter(FormatStrFormatter("%.5f"))
    ax_density.set_title(r"Downstream ray at $t^*\approx20$")
    ax_density.grid(True, color="#e6e6e6", lw=0.6)

    handles = [
        plt.Line2D(
            [0],
            [0],
            color=COLOURS[case],
            ls=LINESTYLES[case],
            lw=1.5,
            label=LABELS[case],
        )
        for case in CASE_ORDER
    ]
    figure.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=5,
        frameon=False,
        fontsize=9,
    )
    figure.tight_layout(rect=(0.02, 0.02, 0.99, 0.94))
    output = OUT / "Nr_sensitivity_time_histories.png"
    figure.savefig(output, dpi=220)
    plt.close(figure)
    print(f"Saved {cache_path}")
    print(f"Saved {output}")


if __name__ == "__main__":
    main()
