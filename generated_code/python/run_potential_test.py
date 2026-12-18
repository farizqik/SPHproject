import argparse
import csv
import datetime
import difflib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time


PYTHON_ROOT = Path(__file__).resolve().parent
ROOT = PYTHON_ROOT.parents[1]
RESULTS = ROOT / "potential_test"
ORIGINAL = ROOT / "EWCSPHCylinder.cpp"
GENERATED_ROOT = ROOT / "generated_code" / "potential_test"
PLOT_SCRIPT = ROOT / "plot_potential_flow.py"
COMPARE_SCRIPT = PYTHON_ROOT / "potential_test" / "plot_potential_flow_compare.py"
DECK_SCRIPT = PYTHON_ROOT / "make_results_deck.py"
DECK_PARTB_PLOT_SCRIPT = PYTHON_ROOT / "control_test" / "plot_viscous_control_deck.py"
COMPILER = shutil.which("g++") or "g++"
BUILD_FLAGS = ("-std=c++17", "-O3", "-march=native", "-fopenmp")
CASES = (
    ("P0", 0.1, 180, 20.0),
    ("P1", 0.0, 180, 20.0),
    ("P2", 0.1, 360, 20.0),
    ("P3", 0.1, 180, 40.0),
)


def replace_once(text, old, new, description):
    count = text.count(old)
    if count != 1:
        raise RuntimeError(f"Expected one {description} setup line, found {count}.")
    return text.replace(old, new, 1)


def make_case_source(tag, delta, ntheta, c0_ratio, newline):
    original = ORIGINAL.read_bytes().decode("utf-8")
    normalized = original.replace("\r\n", "\n")
    if normalized.count("const double Re = 2000.0;") != 1:
        raise RuntimeError("The original source must define Re = 2000 for the viscous rerun.")
    source = normalized
    edits = []
    constants = (
        (
            "const double Totaltime = 100.0 + OutputTimeInterval;",
            "const double Totaltime = 20.0;",
            "Totaltime",
        ),
        (
            "const double c0 = 20.0*inletVelocity;",
            f"const double c0 = {c0_ratio:g}*inletVelocity;",
            "c0",
        ),
        (
            "const double deltadifussion = 0.0;",
            f"const double deltadifussion = {delta:g};",
            "deltadifussion",
        ),
        (
            "int NTheta =  180;",
            f"int NTheta =  {ntheta};",
            "NTheta",
        ),
        (
            'const string boundaryCondition = "no-slip";',
            'const string boundaryCondition = "free-slip";',
            "boundary condition",
        ),
    )
    for old, new, description in constants:
        source = replace_once(source, old, new, description)
        edits.append((old, new, description))

    start = source.find("        string foldername = \n")
    end_marker = '            + "_" + to_string(R/Dcylinder) + "D";'
    end_start = source.find(end_marker, start)
    if start < 0 or end_start < 0:
        raise RuntimeError("Could not locate the output-folder setup block.")
    end = end_start + len(end_marker)
    old_folder_block = source[start:end]
    new_folder_block = (
        f'        string foldername = "potential_test/{tag}";'
    )
    if source.count(old_folder_block) != 1:
        raise RuntimeError("Expected one output-folder setup block.")
    source = source.replace(old_folder_block, new_folder_block, 1)
    edits.append((old_folder_block, new_folder_block, "output folder"))

    restored = source
    for old, new, description in reversed(edits):
        restored = replace_once(restored, new, old, description)
    if restored != normalized:
        raise RuntimeError(f"{tag}: unexpected source differences beyond setup constants.")

    code_dir = GENERATED_ROOT / tag
    code_dir.mkdir(parents=True, exist_ok=True)
    cpp_path = code_dir / f"EWCSPHCylinder_{tag}.cpp"
    cpp_path.write_bytes(source.replace("\n", newline.decode("ascii")).encode("utf-8"))
    diff = difflib.unified_diff(
        normalized.splitlines(keepends=True),
        source.splitlines(keepends=True),
        fromfile="EWCSPHCylinder.cpp",
        tofile=f"generated_code/potential_test/{tag}/EWCSPHCylinder_{tag}.cpp",
        n=3,
    )
    (code_dir / f"{tag}_vs_original.diff").write_text("".join(diff), encoding="utf-8")
    return cpp_path


def run_logged(command, log_path, env, input_text=None):
    with log_path.open("w", encoding="utf-8") as log:
        log.write("$ " + subprocess.list2cmdline([str(part) for part in command]) + "\n")
        log.flush()
        return subprocess.run(
            [str(part) for part in command],
            cwd=ROOT,
            env=env,
            input=input_text,
            text=True,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        ).returncode


def write_state(state):
    target = RESULTS / "run_state.json"
    temporary = target.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, target)


def last_tstar(case_dir):
    constants_path = case_dir / "SimulationConstants.csv"
    if not constants_path.is_file():
        return None
    constants = {}
    with constants_path.open(newline="", encoding="utf-8") as source:
        for row in csv.reader(source):
            if len(row) >= 2:
                constants.setdefault(row[0], row[1])
    scale = float(constants["inletVelocity"]) / float(constants["Dcylinder"])
    times = []
    for path in case_dir.glob("EWCSPH_hdp_*_t_*.csv"):
        match = re.search(r"_t_([0-9.eE+-]+)\.csv$", path.name)
        if match:
            times.append(float(match.group(1)) * scale)
    return max(times) if times else None


def append_progress(row):
    path = RESULTS / "progress_Re2000.log"
    needs_header = not path.exists() or path.stat().st_size == 0
    with path.open("a", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        if needs_header:
            writer.writerow(("case", "finish_time_utc", "wall_clock_s", "exit_code", "status"))
        writer.writerow(row)


def run_deck(log_path, env):
    code = run_logged([sys.executable, DECK_SCRIPT], log_path, env)
    if code != 0:
        raise RuntimeError(f"Deck refresh failed; see {log_path}.")


def main():
    parser = argparse.ArgumentParser(description="Run the Re=2000 free-slip comparison.")
    parser.add_argument(
        "--replace-existing", action="store_true",
        help="replace the previous potential_test case outputs",
    )
    args = parser.parse_args()
    if RESULTS.exists() and any(RESULTS.iterdir()) and not args.replace_existing:
        raise SystemExit(
            f"Refusing to overwrite existing results in {RESULTS}. "
            "Pass --replace-existing to replace the previous run."
        )
    if not ORIGINAL.is_file():
        raise FileNotFoundError(f"Original source not found: {ORIGINAL}")
    RESULTS.mkdir(parents=True, exist_ok=True)

    raw_source = ORIGINAL.read_bytes()
    newline = b"\r\n" if b"\r\n" in raw_source else b"\n"
    state = {
        tag: {"status": "running", "wall_clock_s": None, "tstar_end": None}
        for tag, _, _, _ in CASES
    }

    compiled = []
    for tag, delta, ntheta, c0_ratio in CASES:
        cpp_path = make_case_source(tag, delta, ntheta, c0_ratio, newline)
        code_dir = GENERATED_ROOT / tag
        executable = code_dir / f"EWCSPHCylinder_{tag}.exe"
        command = [COMPILER, *BUILD_FLAGS, str(cpp_path), "-o", str(executable)]
        code = run_logged(command, code_dir / "compiler.log", os.environ.copy())
        if code != 0:
            raise RuntimeError(f"Compilation failed for {tag}; see {code_dir / 'compiler.log'}.")
        compiled.append((tag, executable))

    write_state(state)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(os.cpu_count() or 1)
    env["OMP_PROC_BIND"] = "close"
    env["OMP_PLACES"] = "cores"
    part_b_plot_code = run_logged(
        [sys.executable, DECK_PARTB_PLOT_SCRIPT],
        RESULTS / "deck_part_b_figures.log",
        env,
    )
    if part_b_plot_code != 0:
        raise RuntimeError("Deck-only Part B figure generation failed.")
    run_deck(RESULTS / "deck_initial.log", env)
    print(f"Initial deck created; using {env['OMP_NUM_THREADS']} OpenMP threads.")

    for tag, executable in compiled:
        case_dir = RESULTS / tag
        started = time.perf_counter()
        code = run_logged(
            [executable],
            case_dir / "simulation.log",
            env,
            input_text="wendland\n",
        )
        wall_clock = time.perf_counter() - started
        finished_at = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        tstar_end = last_tstar(case_dir)
        status = "finished" if code == 0 and tstar_end is not None and tstar_end >= 19.8 else "failed"
        state[tag] = {
            "status": status,
            "wall_clock_s": round(wall_clock, 3),
            "tstar_end": tstar_end,
            "exit_code": code,
            "finish_time_utc": finished_at,
        }
        write_state(state)

        plot_code = run_logged(
            [
                sys.executable, PLOT_SCRIPT, case_dir,
                "--out", case_dir / "figures",
            ],
            case_dir / "plot.log",
            env,
        )
        compare_code = run_logged(
            [
                sys.executable, COMPARE_SCRIPT,
                "--compare-root", RESULTS,
                "--out", RESULTS / "comparison",
            ],
            RESULTS / f"comparison_{tag}.log",
            env,
        )
        run_deck(RESULTS / f"deck_{tag}.log", env)
        append_progress((
            tag, finished_at, f"{wall_clock:.3f}", code,
            f"{status};case_plot_exit_{plot_code};comparison_plot_exit_{compare_code}",
        ))
        print(
            f"{tag}: simulation={code}, case_plot={plot_code}, "
            f"comparison_plot={compare_code}, deck=updated, wall={wall_clock:.1f}s"
        )


if __name__ == "__main__":
    main()
