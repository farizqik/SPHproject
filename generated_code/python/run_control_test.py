import argparse
import csv
import datetime
import os
from pathlib import Path
import subprocess
import sys
import time


PYTHON_ROOT = Path(__file__).resolve().parent
ROOT = PYTHON_ROOT.parents[1]
OUTPUT_ROOT = ROOT / "control_test"
BINARY = ROOT / "generated_code" / "control_test" / "EWCSPHCylinder_control.exe"
PLOT_SCRIPT = PYTHON_ROOT / "control_test" / "plot_viscous_control.py"
CASES = (
    ("C0", 0.1, 0.0, 180),
    ("C2", 0.1, 0.01, 180),
    ("C1", 0.0, 0.0, 180),
    ("C3", 0.1, 0.0, 360),
    ("C4", 0.0, 0.0, 360),
)


def physical_core_count():
    command = (
        "(Get-CimInstance Win32_Processor | "
        "Measure-Object -Property NumberOfCores -Sum).Sum"
    )
    result = subprocess.run(
        ["powershell", "-NoProfile", "-Command", command],
        check=True, capture_output=True, text=True,
    )
    cores = int(result.stdout.strip())
    if cores < 1:
        raise RuntimeError("Could not determine the number of physical CPU cores.")
    return cores


def run_logged(command, log_path, env, input_text=None):
    with log_path.open("w", encoding="utf-8") as log:
        log.write("$ " + subprocess.list2cmdline([str(part) for part in command]) + "\n")
        log.flush()
        return subprocess.run(
            [str(part) for part in command],
            cwd=ROOT, env=env, input=input_text, text=True,
            stdout=log, stderr=subprocess.STDOUT, check=False,
        ).returncode


def read_metrics(case_folder):
    constants = {}
    constants_path = case_folder / "SimulationConstants.csv"
    history_files = sorted(case_folder.glob("PotentialFlowGlobalComparison_hdp_*.csv"))
    if not constants_path.is_file() or not history_files:
        return "nan", "nan", False

    with constants_path.open(newline="", encoding="utf-8") as source:
        for row in csv.reader(source):
            if len(row) >= 2 and row[0] not in constants:
                constants[row[0]] = row[1]
    velocity = float(constants["inletVelocity"])
    diameter = float(constants["Dcylinder"])

    history = []
    with history_files[0].open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            history.append((
                float(row["t"]) * velocity / diameter,
                float(row["CDSPH"]),
                float(row["CLSPH"]),
            ))
    if not history:
        return "nan", "nan", False

    end_time = max(row[0] for row in history)
    start_time = end_time - 20.0 if end_time >= 40.0 else 0.75 * end_time
    window = [row for row in history if row[0] >= start_time]
    drag = [row[1] for row in window]
    lift = [row[2] for row in window]
    mean_drag = sum(drag) / len(drag)
    lift_amplitude = 0.5 * (max(lift) - min(lift))
    return f"{mean_drag:.9g}", f"{lift_amplitude:.9g}", True


def append_progress(row):
    path = OUTPUT_ROOT / "progress.log"
    needs_header = not path.exists() or path.stat().st_size == 0
    with path.open("a", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        if needs_header:
            writer.writerow((
                "case", "finish_time_utc", "wall_clock_s",
                "mean_C_D", "C_L_amplitude", "status",
            ))
        writer.writerow(row)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", choices=[case[0] for case in CASES])
    args = parser.parse_args()

    if not BINARY.is_file():
        raise SystemExit(f"Missing control executable: {BINARY}")
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(physical_core_count())
    env["OMP_PROC_BIND"] = "close"
    env["OMP_PLACES"] = "cores"

    cases = CASES if args.case is None else tuple(
        case for case in CASES if case[0] == args.case
    )
    for tag, delta, alpha_av, ntheta in cases:
        case_folder = OUTPUT_ROOT / tag
        case_folder.mkdir(parents=True, exist_ok=True)
        started = time.perf_counter()
        simulation_status = run_logged(
            [
                BINARY,
                "--delta", delta,
                "--alpha-av", alpha_av,
                "--ntheta", ntheta,
                "--total-time", 60.0,
                "--output-interval", 1.0,
                "--output-folder-tag", case_folder,
            ],
            case_folder / "simulation.log", env, input_text="wendland\n",
        )
        finished_at = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        wall_clock = time.perf_counter() - started

        case_plot_status = run_logged(
            [
                sys.executable, PLOT_SCRIPT, case_folder,
                "--out", case_folder / "figures",
            ],
            case_folder / "plot.log", env,
        )
        comparison_plot_status = run_logged(
            [
                sys.executable, PLOT_SCRIPT, OUTPUT_ROOT,
                "--out", OUTPUT_ROOT / "comparison",
            ],
            OUTPUT_ROOT / "comparison_plot.log", env,
        )
        mean_drag, lift_amplitude, metrics_available = read_metrics(case_folder)

        status = []
        if simulation_status != 0:
            status.append(f"simulation_exit_{simulation_status}")
        if case_plot_status != 0:
            status.append(f"case_plot_exit_{case_plot_status}")
        if comparison_plot_status != 0:
            status.append(f"comparison_plot_exit_{comparison_plot_status}")
        if not metrics_available:
            status.append("metrics_unavailable")
        append_progress((
            tag, finished_at, f"{wall_clock:.3f}",
            mean_drag, lift_amplitude, ";".join(status) if status else "ok",
        ))
        print(
            f"{tag}: simulation={simulation_status}, case_plot={case_plot_status}, "
            f"comparison_plot={comparison_plot_status}, wall={wall_clock:.1f}s"
        )


if __name__ == "__main__":
    main()
