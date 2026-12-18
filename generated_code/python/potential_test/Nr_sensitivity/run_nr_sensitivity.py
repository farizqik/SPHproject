import csv
import datetime
import difflib
import os
from pathlib import Path
import re
import shutil
import subprocess
import time


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[3]
RUN_ROOT = ROOT / "potential_test" / "Nr_sensitivity"
ORIGINAL = ROOT / "EWCSPHCylinder.cpp"
CODE_DIR = ROOT / "generated_code" / "potential_test" / "Nr_sensitivity"
COMPILER = shutil.which("g++") or "g++"
BUILD_FLAGS = ("-std=c++17", "-O3", "-march=native", "-fopenmp")
CASES = (("P0_Nr200", 180), ("P2_Nr200", 360))


def replace_once(text, old, new, description):
    if text.count(old) != 1:
        raise RuntimeError(f"Expected one {description} setting, found {text.count(old)}.")
    return text.replace(old, new, 1)


def make_case_source(tag, ntheta, newline):
    original = ORIGINAL.read_bytes().decode("utf-8")
    normalized = original.replace("\r\n", "\n")
    if "const double Re = 2000.0;" not in normalized:
        raise RuntimeError("The original source must retain Re = 2000.")
    if "const double viscosity = inletVelocity*Dcylinder/Re;" not in normalized:
        raise RuntimeError("The original physical-viscosity formula was not found.")

    edits = []
    source = normalized
    for old, new, description in (
        (
            "const double Totaltime = 100.0 + OutputTimeInterval;",
            "const double Totaltime = 20.0;",
            "Totaltime",
        ),
        (
            "const double deltadifussion = 0.0;",
            "const double deltadifussion = 0.1;",
            "delta",
        ),
        (
            "const int Nr = 100;",
            "const int Nr = 200;",
            "Nr",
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
    ):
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
        f'        string foldername = "potential_test/Nr_sensitivity/{tag}";'
    )
    if source.count(old_folder_block) != 1:
        raise RuntimeError("Expected one output-folder setup block.")
    source = source.replace(old_folder_block, new_folder_block, 1)
    edits.append((old_folder_block, new_folder_block, "output folder"))

    restored = source
    for old, new, description in reversed(edits):
        restored = replace_once(restored, new, old, description)
    if restored != normalized:
        raise RuntimeError(f"{tag}: found an unexpected source change.")

    cpp_path = CODE_DIR / f"EWCSPHCylinder_{tag}.cpp"
    cpp_path.write_bytes(source.replace("\n", newline.decode("ascii")).encode("utf-8"))
    diff = difflib.unified_diff(
        normalized.splitlines(keepends=True),
        source.splitlines(keepends=True),
        fromfile="EWCSPHCylinder.cpp",
        tofile=f"generated_code/potential_test/Nr_sensitivity/{cpp_path.name}",
        n=3,
    )
    cpp_path.with_suffix(".diff").write_text("".join(diff), encoding="utf-8")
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


def physical_core_count():
    try:
        result = subprocess.check_output(
            [
                "powershell",
                "-NoProfile",
                "-Command",
                "(Get-CimInstance Win32_Processor | Measure-Object -Property NumberOfCores -Sum).Sum",
            ],
            text=True,
            stderr=subprocess.DEVNULL,
        )
        return max(1, int(result.strip()))
    except (OSError, ValueError, subprocess.SubprocessError):
        return os.cpu_count() or 1


def end_time(case_dir):
    constants = {}
    with (case_dir / "SimulationConstants.csv").open(
        newline="", encoding="utf-8"
    ) as source:
        for row in csv.reader(source):
            if len(row) >= 2:
                constants.setdefault(row[0], row[1])
    factor = float(constants["inletVelocity"]) / float(constants["Dcylinder"])
    snapshot_times = []
    for path in case_dir.glob("EWCSPH_hdp_*_t_*.csv"):
        match = re.search(r"_t_([0-9.eE+-]+)\.csv$", path.name)
        if match:
            snapshot_times.append(float(match.group(1)) * factor)
    return max(snapshot_times) if snapshot_times else None, constants


def main():
    RUN_ROOT.mkdir(parents=True, exist_ok=True)
    existing_cases = [
        RUN_ROOT / tag
        for tag, _ in CASES
        if (RUN_ROOT / tag).exists() and any((RUN_ROOT / tag).iterdir())
    ]
    if existing_cases:
        raise FileExistsError(
            "Refusing to overwrite existing cases: "
            + ", ".join(str(path) for path in existing_cases)
        )
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(physical_core_count())
    env["OMP_PROC_BIND"] = "close"
    env["OMP_PLACES"] = "cores"
    raw_source = ORIGINAL.read_bytes()
    newline = b"\r\n" if b"\r\n" in raw_source else b"\n"

    progress_path = RUN_ROOT / "progress.log"
    with progress_path.open("w", newline="", encoding="utf-8") as progress:
        writer = csv.writer(progress)
        writer.writerow(
            ("case", "status", "tstar_end", "wall_clock_s", "finish_time_utc", "exit_code")
        )

    for tag, ntheta in CASES:
        case_dir = RUN_ROOT / tag
        case_dir.mkdir(parents=True, exist_ok=True)
        cpp_path = make_case_source(tag, ntheta, newline)
        executable = CODE_DIR / f"EWCSPHCylinder_{tag}.exe"
        compile_code = run_logged(
            [COMPILER, *BUILD_FLAGS, cpp_path, "-o", executable],
            CODE_DIR / f"{tag}_compiler.log",
            env,
        )
        if compile_code != 0:
            raise RuntimeError(f"Compilation failed for {tag}; see its compiler log.")

        started = time.perf_counter()
        run_code = run_logged(
            [executable],
            case_dir / "simulation.log",
            env,
            input_text="wendland\n",
        )
        wall_clock = time.perf_counter() - started
        finished_at = datetime.datetime.now(datetime.timezone.utc).isoformat(
            timespec="seconds"
        )
        tstar_end, constants = end_time(case_dir)
        valid_setup = (
            constants.get("Nr") == "200"
            and constants.get("NTheta") == str(ntheta)
            and constants.get("boundaryCondition") == "free-slip"
            and abs(float(constants.get("viscosity", "0")) - 5.0e-6) < 1.0e-12
        )
        status = (
            "finished"
            if run_code == 0 and valid_setup and tstar_end is not None and tstar_end >= 19.8
            else "failed"
        )
        with progress_path.open("a", newline="", encoding="utf-8") as progress:
            csv.writer(progress).writerow(
                (
                    tag,
                    status,
                    f"{tstar_end:.6f}" if tstar_end is not None else "",
                    f"{wall_clock:.3f}",
                    finished_at,
                    run_code,
                )
            )
        print(
            f"{tag}: {status}, t*={tstar_end}, wall={wall_clock:.1f}s, "
            f"OMP_NUM_THREADS={env['OMP_NUM_THREADS']}"
        )


if __name__ == "__main__":
    main()
