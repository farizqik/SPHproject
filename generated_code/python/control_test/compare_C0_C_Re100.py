import argparse
import csv
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
CASES = (
    ("C0", ROOT / "control_test" / "C0", "#660099"),
    ("C_Re100", ROOT / "C_Re100", "#333333"),
)
BIN_WIDTH = 10.0
CL_STD_THRESHOLD = 0.05
CL_RANGE_THRESHOLD = 0.15
FIELD_TIMES = (140.0, 160.0, 180.0, 200.0)
WINDOW = (-2.0, 15.0, -4.0, 4.0)


def read_constants(folder):
    with (folder / "SimulationConstants.csv").open(
        newline="", encoding="utf-8"
    ) as source:
        return {
            row[0]: row[1]
            for row in csv.reader(source)
            if len(row) >= 2
        }


def load_case(name, folder, colour):
    constants = read_constants(folder)
    history_path = next(folder.glob("PotentialFlowGlobalComparison_hdp_*.csv"))
    history = pd.read_csv(history_path)
    history["tstar"] = (
        history["t"].astype(float)
        * float(constants["inletVelocity"])
        / float(constants["Dcylinder"])
    )
    return {
        "name": name,
        "folder": folder,
        "colour": colour,
        "constants": constants,
        "history": history.sort_values("tstar").reset_index(drop=True),
        "end": float(history["tstar"].max()),
    }


def bin_lift_signal(times, lift, end):
    result = []
    number_of_bins = int(end // BIN_WIDTH)
    for index in range(number_of_bins):
        start = index * BIN_WIDTH
        stop = start + BIN_WIDTH
        selected = (times >= start) & (times < stop)
        values = lift[selected]
        if values.size:
            result.append({
                "start": start,
                "stop": stop,
                "std": float(np.std(values)),
                "range": float(np.ptp(values)),
            })
    return result


def shedding_start(bins):
    for index, row in enumerate(bins):
        if all(
            later["std"] >= CL_STD_THRESHOLD
            and later["range"] >= CL_RANGE_THRESHOLD
            for later in bins[index:]
        ):
            return row["start"]
    raise RuntimeError(
        "No sustained shedding window found with the configured CL thresholds."
    )


def time_weighted_mean(times, values, start, end):
    inside = (times > start) & (times < end)
    sample_times = np.concatenate(([start], times[inside], [end]))
    sample_values = np.interp(sample_times, times, values)
    widths = np.diff(sample_times)
    return float(np.sum(widths * (sample_values[:-1] + sample_values[1:]) / 2.0)
                 / (end - start))


def analyse_case(case):
    history = case["history"]
    times = history["tstar"].to_numpy(dtype=float)
    lift = history["CLSPH"].to_numpy(dtype=float)
    bins = bin_lift_signal(times, lift, case["end"])
    start = shedding_start(bins)
    selected = (times >= start) & (times <= case["end"])
    cl_values = lift[selected]

    averages = {}
    for column, key in (
        ("CDSPH", "mean_CD"),
        ("CDPressureSPH", "mean_CD_pressure"),
        ("CDViscousSPH", "mean_CD_viscous"),
        ("CLSPH", "mean_CL"),
    ):
        averages[key] = time_weighted_mean(
            times,
            history[column].to_numpy(dtype=float),
            start,
            case["end"],
        )

    case.update({
        "bins": bins,
        "shedding_start": start,
        "shedding_duration": case["end"] - start,
        "CL_rms": float(np.sqrt(np.mean((cl_values - np.mean(cl_values)) ** 2))),
        "CL_amplitude": float(0.5 * np.ptp(cl_values)),
        **averages,
    })


def save_metrics(cases, output):
    path = output / "C0_C_Re100_shedding_metrics.csv"
    columns = (
        "case", "Re", "delta", "CFL", "NTheta", "tstar_shedding_start",
        "tstar_end", "shedding_duration", "mean_CD", "mean_CD_pressure",
        "mean_CD_viscous", "mean_CL", "CL_rms", "CL_amplitude",
        "CL_std_threshold", "CL_range_threshold", "detection_bin_width",
    )
    with path.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=columns)
        writer.writeheader()
        for case in cases:
            constants = case["constants"]
            writer.writerow({
                "case": case["name"],
                "Re": constants["Reynolds"],
                "delta": constants["deltadifussion"],
                "CFL": constants["CFL"],
                "NTheta": constants["NTheta"],
                "tstar_shedding_start": f"{case['shedding_start']:.1f}",
                "tstar_end": f"{case['end']:.6f}",
                "shedding_duration": f"{case['shedding_duration']:.6f}",
                "mean_CD": f"{case['mean_CD']:.8f}",
                "mean_CD_pressure": f"{case['mean_CD_pressure']:.8f}",
                "mean_CD_viscous": f"{case['mean_CD_viscous']:.8f}",
                "mean_CL": f"{case['mean_CL']:.8f}",
                "CL_rms": f"{case['CL_rms']:.8f}",
                "CL_amplitude": f"{case['CL_amplitude']:.8f}",
                "CL_std_threshold": CL_STD_THRESHOLD,
                "CL_range_threshold": CL_RANGE_THRESHOLD,
                "detection_bin_width": BIN_WIDTH,
            })
    print(f"Saved {path}")

    detection_path = output / "C0_C_Re100_shedding_detection.csv"
    with detection_path.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(
            destination,
            fieldnames=("case", "tstar_bin_start", "tstar_bin_end", "CL_std", "CL_range"),
        )
        writer.writeheader()
        for case in cases:
            for row in case["bins"]:
                writer.writerow({
                    "case": case["name"],
                    "tstar_bin_start": f"{row['start']:.1f}",
                    "tstar_bin_end": f"{row['stop']:.1f}",
                    "CL_std": f"{row['std']:.8g}",
                    "CL_range": f"{row['range']:.8g}",
                })
    print(f"Saved {detection_path}")


def plot_force_histories(cases, output):
    figure, axes = plt.subplots(4, 1, figsize=(10.2, 8.0), sharex=True)
    for case in cases:
        history = case["history"]
        time = history["tstar"]
        colour = case["colour"]
        name = case["name"]
        axes[0].plot(time, history["CDSPH"], color=colour, lw=1.25)
        axes[1].plot(time, history["CLSPH"], color=colour, lw=1.15)
        axes[2].plot(
            time, history["CDPressureSPH"], color=colour, lw=1.1, ls="-"
        )
        axes[2].plot(
            time, history["CDViscousSPH"], color=colour, lw=1.1, ls="--"
        )
        bin_x = [row["start"] for row in case["bins"]]
        bin_y = [row["std"] for row in case["bins"]]
        axes[3].step(bin_x, bin_y, where="post", color=colour, lw=1.3)
        for ax in axes:
            ax.axvline(case["shedding_start"], color=colour, lw=0.8, ls=":")

    late_drag = np.concatenate([
        case["history"].loc[case["history"]["tstar"] >= 5.0, "CDSPH"].to_numpy()
        for case in cases
    ])
    axes[0].set_ylim(float(np.min(late_drag)) * 0.95, float(np.max(late_drag)) * 1.1)
    late_components = np.concatenate([
        case["history"].loc[
            case["history"]["tstar"] >= 5.0,
            ["CDPressureSPH", "CDViscousSPH"],
        ].to_numpy().ravel()
        for case in cases
    ])
    axes[2].set_ylim(
        float(np.min(late_components)) * 0.95,
        float(np.max(late_components)) * 1.1,
    )
    axes[0].text(
        0.99, 0.96, "impulsive-start peak off-scale",
        transform=axes[0].transAxes, ha="right", va="top", fontsize=8,
    )
    axes[0].set_ylabel(r"$C_D$")
    axes[1].set_ylabel(r"$C_L$")
    axes[2].set_ylabel(r"$C_{D,p},\,C_{D,v}$")
    axes[3].set_ylabel(r"$\sigma_{10}(C_L)$")
    axes[3].set_xlabel(r"$t^*$")
    axes[3].axhline(
        CL_STD_THRESHOLD, color="#777777", lw=0.8, ls="--",
        label=rf"threshold $={CL_STD_THRESHOLD:g}$",
    )
    for ax in axes:
        ax.grid(True, color="#e6e6e6", lw=0.6)
        ax.set_xlim(0, 200)
    case_handles = [
        Line2D([0], [0], color=case["colour"], lw=1.5, label=case["name"])
        for case in cases
    ]
    figure.legend(
        handles=case_handles, loc="upper center", bbox_to_anchor=(0.5, 0.995),
        ncol=len(case_handles), frameon=False,
    )
    axes[2].legend(
        handles=[
            Line2D([0], [0], color="#555555", lw=1.1, ls="-", label=r"$C_{D,p}$"),
            Line2D([0], [0], color="#555555", lw=1.1, ls="--", label=r"$C_{D,v}$"),
        ],
        loc="upper right", frameon=False, ncol=2,
    )
    axes[3].legend(loc="upper left", frameon=False)
    figure.subplots_adjust(top=0.94, hspace=0.14)
    path = output / "C0_C_Re100_force_histories.png"
    figure.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(figure)
    print(f"Saved {path}")


def snapshot_files(folder, constants):
    scale = float(constants["inletVelocity"]) / float(constants["Dcylinder"])
    result = []
    for path in folder.glob("EWCSPH_hdp_*_t_*.csv"):
        match = re.search(r"_t_([0-9.eE+-]+)\.csv$", path.name)
        if match:
            result.append((float(match.group(1)) * scale, path))
    return sorted(result, key=lambda row: row[0])


def read_field_snapshot(case, target_time):
    files = snapshot_files(case["folder"], case["constants"])
    actual_time, path = min(files, key=lambda row: abs(row[0] - target_time))
    data = pd.read_csv(
        path, skiprows=5,
        usecols=["x", "y", "u", "v", "vorticity", "type"],
    )
    data.columns = [column.strip() for column in data.columns]
    data = data[data["type"].astype(str).str.strip() == "fluid"].copy()
    D = float(case["constants"]["Dcylinder"])
    U = float(case["constants"]["inletVelocity"])
    for column in ("x", "y", "u", "v", "vorticity"):
        data[column] = pd.to_numeric(data[column], errors="coerce")
    data["xD"] = data["x"] / D
    data["yD"] = data["y"] / D
    xmin, xmax, ymin, ymax = WINDOW
    data = data[
        data["xD"].between(xmin, xmax)
        & data["yD"].between(ymin, ymax)
    ].dropna(subset=["xD", "yD", "u", "v", "vorticity"])
    data["speed"] = np.hypot(data["u"], data["v"]) / U
    data["omega"] = data["vorticity"] * D / U
    return actual_time, data


def plot_fields(cases, output):
    fields = {
        case["name"]: {
            target: read_field_snapshot(case, target)
            for target in FIELD_TIMES
        }
        for case in cases
    }
    speed_max = max(
        float(np.nanpercentile(snapshot[1]["speed"], 99.9))
        for times in fields.values()
        for snapshot in times.values()
    )
    speed_max = max(1.0, np.ceil(speed_max * 10.0) / 10.0)

    for field, label, cmap, vmin, vmax, filename in (
        ("speed", r"$|\mathbf{u}|/U_\infty$", "viridis", 0.0, speed_max,
         "C0_C_Re100_speed_shedding.png"),
        ("omega", r"$\omega D/U_\infty$", "RdBu_r", -4.0, 4.0,
         "C0_C_Re100_vorticity_shedding.png"),
    ):
        figure, axes = plt.subplots(
            len(cases), len(FIELD_TIMES), figsize=(13.2, 5.4),
            sharex=True, sharey=True, squeeze=False,
        )
        mesh = None
        for row_index, case in enumerate(cases):
            for column_index, target_time in enumerate(FIELD_TIMES):
                actual_time, data = fields[case["name"]][target_time]
                triangulation = mtri.Triangulation(
                    data["xD"].to_numpy(), data["yD"].to_numpy()
                )
                centers_x = data["xD"].to_numpy()[triangulation.triangles].mean(axis=1)
                centers_y = data["yD"].to_numpy()[triangulation.triangles].mean(axis=1)
                triangulation.set_mask(
                    np.hypot(centers_x, centers_y) < 0.51
                )
                values = data[field].to_numpy()
                ax = axes[row_index, column_index]
                mesh = ax.tripcolor(
                    triangulation, values, shading="gouraud", cmap=cmap,
                    vmin=vmin, vmax=vmax,
                )
                ax.add_patch(plt.Circle((0.0, 0.0), 0.5, color="#bfbfbf", zorder=3))
                ax.set_aspect("equal")
                ax.set_xlim(WINDOW[0], WINDOW[1])
                ax.set_ylim(WINDOW[2], WINDOW[3])
                ax.set_title(rf"$t^*={actual_time:.1f}$", fontsize=9)
                if column_index == 0:
                    ax.set_ylabel(case["name"] + "\n" + r"$y/D$")
                if row_index == len(cases) - 1:
                    ax.set_xlabel(r"$x/D$")
                ax.grid(False)
        figure.subplots_adjust(
            top=0.89, bottom=0.12, left=0.08, right=0.9,
            wspace=0.13, hspace=0.2,
        )
        colour_axis = figure.add_axes([0.925, 0.2, 0.016, 0.6])
        figure.colorbar(mesh, cax=colour_axis, label=label)
        figure.suptitle(
            f"{label}: saved fields during the shedding interval",
            y=0.99, fontsize=11,
        )
        path = output / filename
        figure.savefig(path, dpi=220, bbox_inches="tight")
        plt.close(figure)
        print(f"Saved {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "control_test" / "comparison_C0_C_Re100",
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    cases = [load_case(*case) for case in CASES]
    for case in cases:
        analyse_case(case)
    save_metrics(cases, args.out)
    plot_force_histories(cases, args.out)
    plot_fields(cases, args.out)

    print(
        f"Shedding detection: 10 t* bins with std(CL) >= {CL_STD_THRESHOLD:g} "
        f"and range(CL) >= {CL_RANGE_THRESHOLD:g}; all later bins must also pass."
    )
    for case in cases:
        print(
            f"{case['name']}: shedding t*={case['shedding_start']:.0f} to "
            f"{case['end']:.2f}, mean CD={case['mean_CD']:.5f} "
            f"(pressure {case['mean_CD_pressure']:.5f}, "
            f"viscous {case['mean_CD_viscous']:.5f}), "
            f"mean CL={case['mean_CL']:.5f}, "
            f"CL amplitude={case['CL_amplitude']:.3f}"
        )


if __name__ == "__main__":
    main()
