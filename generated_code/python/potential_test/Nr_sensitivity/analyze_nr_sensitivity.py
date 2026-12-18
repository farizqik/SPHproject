import csv
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[3]
POTENTIAL_ROOT = ROOT / "potential_test"
RUN_ROOT = POTENTIAL_ROOT / "Nr_sensitivity"
OUT = RUN_ROOT / "comparison"
BASELINE_SUMMARY = POTENTIAL_ROOT / "comparison" / "P_summary.csv"


def read_constants(path):
    with path.open(newline="", encoding="utf-8") as source:
        return {
            row[0]: row[1]
            for row in csv.reader(source)
            if len(row) >= 2
        }


def read_snapshot_header(path):
    with path.open(encoding="utf-8") as source:
        lines = [next(source) for _ in range(5)]
    values = [float(value) for value in lines[2].strip().split(",") if value]
    return {
        "t": float(lines[4].strip().split(",")[1]),
        "KE": values[4],
    }


def get_q_a(case_dir):
    log_path = case_dir / "simulation.log"
    match = re.search(r"qA\s*=\s*([0-9.eE+-]+)", log_path.read_text(encoding="utf-8"))
    if not match:
        raise RuntimeError(f"Could not read qA from {log_path}.")
    return float(match.group(1))


def nearest_final_snapshot(case_dir, constants):
    scale = float(constants["inletVelocity"]) / float(constants["Dcylinder"])
    candidates = []
    for path in case_dir.glob("EWCSPH_hdp_*_t_*.csv"):
        match = re.search(r"_t_([0-9.eE+-]+)\.csv$", path.name)
        if match:
            time_value = float(match.group(1))
            candidates.append((abs(time_value * scale - 20.0), time_value, path))
    if not candidates:
        raise FileNotFoundError(f"No snapshots found in {case_dir}.")
    _, time_value, path = min(candidates, key=lambda item: item[0])
    return path, time_value


def calculate_metrics(case_dir, constants):
    snapshot, snapshot_time = nearest_final_snapshot(case_dir, constants)
    header = read_snapshot_header(snapshot)
    particles = pd.read_csv(snapshot, skiprows=5)
    particles.columns = [column.strip() for column in particles.columns]
    fluid = particles[particles["type"] == "fluid"]

    x = fluid["x"].to_numpy()
    y = fluid["y"].to_numpy()
    u = fluid["u"].to_numpy()
    v = fluid["v"].to_numpy()
    radius = np.hypot(x, y)
    cosine = x / radius
    sine = y / radius
    ratio = float(constants["r0"]) ** 2 / radius**2
    ur = float(constants["inletVelocity"]) * (1.0 - ratio) * cosine
    ut = -float(constants["inletVelocity"]) * (1.0 + ratio) * sine
    u_exact = ur * cosine - ut * sine
    v_exact = ur * sine + ut * cosine
    velocity_error = (np.hypot(u, v) - np.hypot(u_exact, v_exact)) / float(
        constants["inletVelocity"]
    )
    l2_speed = float(np.sqrt(np.mean(velocity_error**2)))

    local_files = list(case_dir.glob("PotentialFlowLocalComparison_hdp_*.csv"))
    if not local_files:
        raise FileNotFoundError(f"No wall-comparison file in {case_dir}.")
    local = pd.read_csv(local_files[0])
    wall = local[local["layer"] == 0]
    target_time = 20.0 * float(constants["Dcylinder"]) / float(
        constants["inletVelocity"]
    )
    times = wall["t"].drop_duplicates().to_numpy()
    selected_time = times[np.argmin(np.abs(times - target_time))]
    selected_wall = wall[wall["t"] == selected_time]
    l2_cp = float(np.sqrt(np.mean(selected_wall["errorCp"].to_numpy() ** 2)))

    initial_files = []
    for path in case_dir.glob("EWCSPH_hdp_*_t_*.csv"):
        match = re.search(r"_t_([0-9.eE+-]+)\.csv$", path.name)
        if match:
            initial_files.append((float(match.group(1)), path))
    initial = read_snapshot_header(min(initial_files, key=lambda item: item[0])[1])
    ke_drift_pct = (header["KE"] / initial["KE"] - 1.0) * 100.0

    global_files = list(case_dir.glob("PotentialFlowGlobalComparison_hdp_*.csv"))
    if global_files:
        global_data = pd.read_csv(global_files[0])
        max_abs_cd = float(np.nanmax(np.abs(global_data["CDSPH"].to_numpy())))
    else:
        max_abs_cd = float("nan")

    return {
        "tstar_end": header["t"] * float(constants["inletVelocity"]) / float(constants["Dcylinder"]),
        "snapshot_tstar": snapshot_time * float(constants["inletVelocity"]) / float(constants["Dcylinder"]),
        "L2_speed_t20": l2_speed,
        "L2_Cp_t20": l2_cp,
        "KE_drift_pct": ke_drift_pct,
        "max_abs_CD": max_abs_cd,
        "qA": get_q_a(case_dir),
    }


def main():
    if not BASELINE_SUMMARY.is_file():
        raise FileNotFoundError(f"Nr=100 baseline summary missing: {BASELINE_SUMMARY}")
    baseline = pd.read_csv(BASELINE_SUMMARY).set_index("case")
    rows = []
    for baseline_case, ntheta in (("P0", 180), ("P2", 360)):
        case_dir = POTENTIAL_ROOT / baseline_case
        constants = read_constants(case_dir / "SimulationConstants.csv")
        if constants.get("Nr") != "100":
            raise RuntimeError(f"{baseline_case} is not the expected Nr=100 baseline.")
        values = baseline.loc[baseline_case]
        rows.append({
            "case": f"{baseline_case}_Nr100",
            "NTheta": ntheta,
            "Nr": 100,
            "qA": get_q_a(case_dir),
            "tstar_end": float(values["tstar_end"]),
            "L2_speed_t20": float(values["L2_speed_t20"]),
            "L2_Cp_t20": float(values["L2_Cp_t20"]),
            "KE_drift_pct": float(values["KE_drift_pct"]),
            "max_abs_CD": float(values["max_abs_CD"]),
            "status": "baseline",
        })

    for case, ntheta in (("P0_Nr200", 180), ("P2_Nr200", 360)):
        case_dir = RUN_ROOT / case
        constants = read_constants(case_dir / "SimulationConstants.csv")
        if constants.get("Nr") != "200" or constants.get("NTheta") != str(ntheta):
            raise RuntimeError(f"Unexpected mesh settings in {case_dir}.")
        metrics = calculate_metrics(case_dir, constants)
        rows.append({
            "case": case,
            "NTheta": ntheta,
            "Nr": 200,
            **metrics,
            "status": "finished",
        })
    order = {"P0_Nr100": 0, "P0_Nr200": 1, "P2_Nr100": 2, "P2_Nr200": 3}
    rows.sort(key=lambda row: order[row["case"]])

    OUT.mkdir(parents=True, exist_ok=True)
    summary_path = OUT / "Nr_sensitivity_summary.csv"
    pd.DataFrame(rows).to_csv(summary_path, index=False, float_format="%.8g")

    labels = [row["case"].replace("_Nr", "\nNr=") for row in rows]
    indices = np.arange(len(rows))
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.2))
    for ax, metric, ylabel in (
        (axes[0], "L2_speed_t20", r"$L_2(|\mathbf{u}|/U_\infty)$ at $t^*=20$"),
        (axes[1], "L2_Cp_t20", r"$L_2(C_p)$ at $t^*=20$"),
    ):
        ax.bar(indices, [row[metric] for row in rows], color=["#660099", "#999999", "#660099", "#999999"])
        ax.set_xticks(indices, labels)
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", color="#e6e6e6", lw=0.6)
        ax.set_axisbelow(True)
    fig.tight_layout()
    figure_path = OUT / "Nr_sensitivity_errors.png"
    fig.savefig(figure_path, dpi=200)
    plt.close(fig)
    print(f"Saved {summary_path}")
    print(f"Saved {figure_path}")


if __name__ == "__main__":
    main()
