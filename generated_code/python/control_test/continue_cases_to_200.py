import csv
import datetime
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import time


ROOT = Path(__file__).resolve().parents[3]
CONTROL_ROOT = ROOT / "control_test"
LEGACY_ROOT = ROOT / "C_Re100"
WORK_ROOT = ROOT / ".continuation_work"
LOG_ROOT = Path(__file__).resolve().parent / "continuation_logs"
CONTROL_BINARY = ROOT / "generated_code" / "control_test" / "EWCSPHCylinder_control_resume.exe"
LEGACY_BINARY = ROOT / "generated_code" / "control_test" / "EWCSPHCylinder_C_Re100_resume.exe"
TARGET_TIME = 200.0
INTEGRATE_UNTIL = TARGET_TIME + 0.001
TIME_TOLERANCE = 0.005
SNAPSHOT_PATTERN_PREFIX = "EWCSPH_hdp_"
HISTORY_FILES = (
    "PotentialFlowGlobalComparison_hdp_2.000000.csv",
    "PotentialFlowLocalComparison_hdp_2.000000.csv",
    "KineticEnergy.csv",
)

CASES = (
    {
        "tag": "C0",
        "folder": CONTROL_ROOT / "C0",
        "binary": CONTROL_BINARY,
        "delta": 0.1,
        "alpha_av": 0.0,
        "ntheta": 180,
        "cfl": 0.15,
        "output_interval": 1.0,
        "history_interval": 0.1,
    },
    {
        "tag": "C_Re100",
        "folder": LEGACY_ROOT,
        "binary": LEGACY_BINARY,
        "delta": 0.0,
        "alpha_av": 0.0,
        "ntheta": 180,
        "cfl": 0.3,
        "output_interval": 0.5,
        "history_interval": 0.5,
    },
)


def physical_core_count():
    command = (
        "(Get-CimInstance Win32_Processor | "
        "Measure-Object -Property NumberOfCores -Sum).Sum"
    )
    result = subprocess.run(
        ["powershell", "-NoProfile", "-Command", command],
        check=True,
        capture_output=True,
        text=True,
    )
    count = int(result.stdout.strip())
    if count < 1:
        raise RuntimeError("Could not determine the physical CPU core count.")
    return count


def read_constants(folder):
    with (folder / "SimulationConstants.csv").open(
        newline="", encoding="utf-8"
    ) as source:
        rows = list(csv.reader(source))
    return {row[0]: row[1] for row in rows[1:] if len(row) >= 2}, rows


def snapshot_time(path):
    return float(path.stem.rsplit("_t_", 1)[1])


def list_snapshots(folder):
    paths = list(folder.glob(SNAPSHOT_PATTERN_PREFIX + "*_t_*.csv"))
    return sorted(paths, key=snapshot_time)


def assert_case_settings(case, constants):
    expected = {
        "Reynolds": 100.0,
        "NTheta": float(case["ntheta"]),
        "CFL": case["cfl"],
        "alphaAV": case["alpha_av"],
        "deltadifussion": case["delta"],
    }
    for key, value in expected.items():
        if key not in constants or abs(float(constants[key]) - value) > 1e-12:
            raise RuntimeError(
                f"{case['tag']} setting mismatch for {key}: "
                f"{constants.get(key)!r}, expected {value}."
            )
    if constants.get("boundaryCondition") != "no-slip":
        raise RuntimeError(f"{case['tag']} is not the expected no-slip run.")
    if constants.get("kernel") != "wendland":
        raise RuntimeError(f"{case['tag']} does not use the Wendland kernel.")


def read_restart_step(history_path, restart_time):
    best_time = None
    best_step = None
    with history_path.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            row_time = float(row["t"])
            if row_time <= restart_time + 1e-6 and (
                best_time is None or row_time > best_time
            ):
                best_time = row_time
                best_step = int(float(row["timestep"]))
    if best_step is None:
        raise RuntimeError(f"No force-history timestep at {restart_time}.")
    return best_step, best_time


def median_snapshot_interval(paths):
    times = [snapshot_time(path) for path in paths]
    return statistics.median(
        times[index + 1] - times[index] for index in range(len(times) - 1)
    )


def verify_starting_data(case):
    folder = case["folder"]
    constants, constant_rows = read_constants(folder)
    assert_case_settings(case, constants)
    snapshots = list_snapshots(folder)
    if len(snapshots) < 2:
        raise RuntimeError(f"{case['tag']} has too few snapshots to resume.")
    interval = median_snapshot_interval(snapshots[-6:])
    if abs(interval - case["output_interval"]) > 0.01:
        raise RuntimeError(
            f"{case['tag']} snapshot interval is {interval}, "
            f"expected {case['output_interval']}."
        )
    restart_snapshot = snapshots[-1]
    restart_time = snapshot_time(restart_snapshot)
    if restart_time >= TARGET_TIME:
        raise RuntimeError(
            f"{case['tag']} already reaches t={restart_time}; refusing to rerun."
        )
    history_path = folder / HISTORY_FILES[0]
    restart_step, history_time = read_restart_step(history_path, restart_time)
    if abs(history_time - restart_time) > 0.01:
        raise RuntimeError(
            f"{case['tag']} force history does not align with its final snapshot."
        )
    return (
        constants,
        constant_rows,
        restart_snapshot,
        restart_time,
        restart_step,
    )


def run_simulation(case, stage_folder, restart_snapshot, restart_step, cores, log_path):
    if case["tag"] == "C0":
        command = [
            str(case["binary"]),
            "--delta", str(case["delta"]),
            "--alpha-av", str(case["alpha_av"]),
            "--ntheta", str(case["ntheta"]),
            "--cfl", str(case["cfl"]),
            "--total-time", str(INTEGRATE_UNTIL),
            "--output-interval", str(case["output_interval"]),
            "--history-interval", str(case["history_interval"]),
            "--output-folder-tag", str(stage_folder),
            "--restart-snapshot", str(restart_snapshot),
            "--restart-step", str(restart_step),
        ]
    else:
        command = [
            str(case["binary"]),
            "--cfl", str(case["cfl"]),
            "--total-time", str(INTEGRATE_UNTIL),
            "--output-interval", str(case["output_interval"]),
            "--output-folder-tag", str(stage_folder),
            "--restart-snapshot", str(restart_snapshot),
            "--restart-step", str(restart_step),
        ]

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(cores)
    env.pop("OMP_PROC_BIND", None)
    env.pop("OMP_PLACES", None)
    with log_path.open("w", encoding="utf-8") as log:
        log.write(f"Physical cores: {cores}\n")
        log.write("Command: " + subprocess.list2cmdline(command) + "\n")
        log.flush()
        return subprocess.run(
            command,
            cwd=ROOT,
            env=env,
            input="wendland\n",
            text=True,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        ).returncode


def stage_snapshots(stage_folder, restart_time):
    paths = list_snapshots(stage_folder)
    valid = [
        path for path in paths
        if restart_time < snapshot_time(path) <= TARGET_TIME + TIME_TOLERANCE
    ]
    if not valid:
        raise RuntimeError("Continuation produced no snapshots through t=200.")
    if snapshot_time(valid[-1]) < TARGET_TIME - TIME_TOLERANCE:
        raise RuntimeError(
            f"Continuation stopped at t={snapshot_time(valid[-1])}, before t=200."
        )
    return valid


def preflight_histories(folder, stage_folder):
    paths = []
    for name in HISTORY_FILES:
        old_path = folder / name
        new_path = stage_folder / name
        if not old_path.is_file():
            continue
        if not new_path.is_file():
            raise RuntimeError(f"Continuation is missing {name}.")
        with old_path.open(newline="", encoding="utf-8") as old_file:
            old_header = next(csv.reader(old_file))
        with new_path.open(newline="", encoding="utf-8") as new_file:
            new_header = next(csv.reader(new_file))
        if old_header != new_header:
            raise RuntimeError(f"History schema changed for {name}.")
        if not old_header or old_header[0] != "t":
            raise RuntimeError(f"Unexpected time column in {name}.")
        final_time = None
        with new_path.open(newline="", encoding="utf-8") as new_file:
            for row in csv.DictReader(new_file):
                final_time = float(row["t"])
        if final_time is None or abs(final_time - TARGET_TIME) > TIME_TOLERANCE:
            raise RuntimeError(
                f"Continuation history {name} ends at {final_time}, not t=200."
            )
        paths.append((old_path, new_path))
    if not paths:
        raise RuntimeError(f"No histories found for {folder}.")
    return paths


def merge_history(old_path, new_path, restart_time):
    temporary_path = old_path.with_name(old_path.name + ".merge.tmp")
    with old_path.open(newline="", encoding="utf-8") as old_file, \
            new_path.open(newline="", encoding="utf-8") as new_file, \
            temporary_path.open("w", newline="", encoding="utf-8") as output:
        old_reader = csv.reader(old_file)
        new_reader = csv.reader(new_file)
        writer = csv.writer(output, lineterminator="\n")
        old_header = next(old_reader)
        new_header = next(new_reader)
        if old_header != new_header:
            raise RuntimeError(f"History schema changed for {old_path.name}.")
        writer.writerow(old_header)
        for row in old_reader:
            if row and float(row[0]) <= restart_time + 1e-6:
                writer.writerow(row)
        for row in new_reader:
            if row and restart_time + 1e-6 < float(row[0]) <= TARGET_TIME + TIME_TOLERANCE:
                writer.writerow(row)
    os.replace(temporary_path, old_path)


def merge_snapshot_files(folder, snapshots):
    for source in snapshots:
        destination = folder / source.name
        if destination.exists():
            raise RuntimeError(f"Refusing to overwrite existing snapshot {destination}.")
    for source in snapshots:
        shutil.copy2(source, folder / source.name)


def update_constants(folder, rows):
    found = False
    for row in rows:
        if len(row) >= 2 and row[0] == "Totaltime":
            row[1] = str(INTEGRATE_UNTIL)
            found = True
            break
    if not found:
        raise RuntimeError(f"SimulationConstants.csv has no Totaltime in {folder}.")
    path = folder / "SimulationConstants.csv"
    temporary_path = path.with_name(path.name + ".merge.tmp")
    with temporary_path.open("w", newline="", encoding="utf-8") as output:
        csv.writer(output, lineterminator="\n").writerows(rows)
    os.replace(temporary_path, path)


def verify_merged_data(case):
    snapshots = list_snapshots(case["folder"])
    final_snapshot_time = snapshot_time(snapshots[-1])
    if abs(final_snapshot_time - TARGET_TIME) > TIME_TOLERANCE:
        raise RuntimeError(
            f"{case['tag']} merged snapshots end at {final_snapshot_time}, not 200."
        )
    history = case["folder"] / HISTORY_FILES[0]
    final_history_time = None
    with history.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            final_history_time = float(row["t"])
    if final_history_time is None or abs(final_history_time - TARGET_TIME) > TIME_TOLERANCE:
        raise RuntimeError(
            f"{case['tag']} merged force history ends at {final_history_time}, not 200."
        )
    return final_snapshot_time, final_history_time


def run_case(case, cores, run_id):
    constants, constant_rows, checkpoint, restart_time, restart_step = (
        verify_starting_data(case)
    )
    stage_folder = WORK_ROOT / f"{case['tag']}_{run_id}"
    stage_folder.mkdir(parents=True, exist_ok=False)
    log_path = LOG_ROOT / f"{case['tag']}_{run_id}.log"
    print(
        f"{case['tag']}: resuming at t={restart_time:.6f} "
        f"(step {restart_step}) to t=200 on {cores} physical cores.",
        flush=True,
    )
    started = time.perf_counter()
    return_code = run_simulation(
        case, stage_folder, checkpoint, restart_step, cores, log_path
    )
    wall_time = time.perf_counter() - started
    if return_code != 0:
        raise RuntimeError(
            f"{case['tag']} solver exited with {return_code}; see {log_path}."
        )

    snapshots = stage_snapshots(stage_folder, restart_time)
    histories = preflight_histories(case["folder"], stage_folder)
    merge_snapshot_files(case["folder"], snapshots)
    for old_path, new_path in histories:
        merge_history(old_path, new_path, restart_time)
    update_constants(case["folder"], constant_rows)
    final_snapshot_time, final_history_time = verify_merged_data(case)
    shutil.rmtree(stage_folder)
    print(
        f"{case['tag']}: merged through snapshot t={final_snapshot_time:.6f}, "
        f"history t={final_history_time:.6f}; wall={wall_time:.1f}s.",
        flush=True,
    )


def main():
    if not CONTROL_BINARY.is_file() or not LEGACY_BINARY.is_file():
        raise SystemExit("Build both restart solver executables before running this script.")
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    WORK_ROOT.mkdir(parents=True, exist_ok=True)
    cores = physical_core_count()
    run_id = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    failures = []
    for case in CASES:
        try:
            run_case(case, cores, run_id)
        except Exception as error:
            failures.append((case["tag"], str(error)))
            print(f"{case['tag']}: FAILED: {error}", flush=True)
    if failures:
        failure_text = "; ".join(f"{case}: {error}" for case, error in failures)
        raise SystemExit(f"Continuation failed: {failure_text}")
    try:
        WORK_ROOT.rmdir()
    except OSError:
        pass


if __name__ == "__main__":
    main()
