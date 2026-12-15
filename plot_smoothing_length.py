"""
Test A2: velocity-gradient L2 error against h/dp (Wendland C2), from EWCSPHCylinder.cpp
with SmoothingLengthTest = true.

Reads
  SmoothingLengthL2.csv          summary written in the working directory of the run
                                 (kernel,ch,field,method,region,...,count,h_over_D,
                                  delta_over_h,L2,L2_area)
  <run folder>_Ch_<h/dp>_.../SmoothingLengthLocalError.csv   (optional, one per h/dp)
                                 (i,x,y,r_over_D,h,dp_over_h,exact*/sph* gradients,error)

Writes (next to the CSV, or in --out)
  A2_L2_vs_hdp.png               L2 and area-weighted L2 against h/dp, log scale
  A2_local_error_vs_r.png        ring-averaged local error against r/D for a few h/dp
  A2_summary.csv                 the numbers in the first figure

Usage
  python plot_smoothing_length.py path/to/folder_with_SmoothingLengthL2.csv
  python plot_smoothing_length.py path/to/SmoothingLengthL2.csv --mark 2 --out figures
  python plot_smoothing_length.py        (no path: a folder dialog opens; Spyder: just Run)
Options
  --mark H      h/dp used in the simulations, highlighted (default 2)
  --local LIST  h/dp values for the local-error figure, e.g. "1.5,2,3,6" (default: up to 5)
  --dpi N       figure resolution (default 300)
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

PURPLE, YELLOW, GREY, DARK = "#660099", "#FFCC33", "#999999", "#333333"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Open Sans", "Arial", "DejaVu Sans"],
    "font.size": 11, "axes.labelsize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.bbox": "tight",
})


def ask_path(title="Choose the folder with SmoothingLengthL2.csv"):
    """Folder picker for running without arguments (Spyder Run / %runfile)."""
    import tkinter as tk
    from tkinter import filedialog
    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    root.update()
    try:
        path = filedialog.askdirectory(parent=root, mustexist=True, title=title)
        if not path:
            path = filedialog.askopenfilename(parent=root, title="Or choose SmoothingLengthL2.csv",
                                              filetypes=[("CSV files", "*.csv"), ("All files", "*.*")])
    finally:
        root.destroy()
    if not path:
        raise SystemExit("No folder or file chosen.")
    return path


def find_summary(path):
    if os.path.isfile(path):
        return path
    f = os.path.join(path, "SmoothingLengthL2.csv")
    if os.path.isfile(f):
        return f
    hits = glob.glob(os.path.join(path, "**", "SmoothingLengthL2.csv"), recursive=True)
    if not hits:
        raise SystemExit(f"No SmoothingLengthL2.csv in {path}")
    return sorted(hits)[0]


def local_files(root):
    """{h/dp: path} for every SmoothingLengthLocalError.csv below root."""
    out = {}
    for f in glob.glob(os.path.join(root, "**", "SmoothingLengthLocalError.csv"), recursive=True):
        m = re.search(r"_Ch_([0-9.]+)_", f.replace("\\", "/"))
        if m:
            out[float(m.group(1))] = f
    return dict(sorted(out.items()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", nargs="?", default=None)
    ap.add_argument("--mark", type=float, default=2.0)
    ap.add_argument("--local", default=None)
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--out", default=None)
    a, _ = ap.parse_known_args()

    summary = find_summary(a.path or ask_path())
    root = os.path.dirname(os.path.abspath(summary))
    out = a.out or root
    os.makedirs(out, exist_ok=True)

    df = pd.read_csv(summary)
    df = df.drop_duplicates(subset=["kernel", "ch", "field", "method", "region"], keep="last")
    df = df.sort_values("ch")
    groups = list(df.groupby(["kernel", "field", "method", "region"]))
    print(f"File: {summary}\n{len(df)} rows, {len(groups)} series")

    # ---- figure 1: L2 vs h/dp -------------------------------------------------
    fig, ax = plt.subplots(figsize=(6.1, 4.6))
    styles = [(PURPLE, "o"), (DARK, "s"), (GREY, "^"), ("#B8860B", "D")]
    for k, (key, g) in enumerate(groups):
        c, mk = styles[k % len(styles)]
        lab = key[3].replace("_", " ") if len(groups) > 1 else ""
        ax.plot(g["ch"], g["L2_area"], "-", marker=mk, color=c, ms=5,
                label=(r"$L_2^{A}$ " + lab).strip())
        ax.plot(g["ch"], g["L2"], "--", marker=mk, mfc="white", color=c, ms=5,
                label=(r"$L_2$ " + lab).strip())
    ax.set_yscale("log")
    ax.set_xlabel(r"$h/\Delta p$")
    ax.set_ylabel(r"$\varepsilon_{\nabla\mathbf{u}}$")
    ax.axvline(a.mark, color=YELLOW, lw=6, alpha=0.5, zorder=0)
    ax.text(a.mark, ax.get_ylim()[1], rf"  $h/\Delta p = {a.mark:g}$", va="top", ha="left", fontsize=9, color=DARK)
    ax.grid(True, which="major", color="#e6e6e6", lw=0.6)
    ax.legend(frameon=False, fontsize=9)
    f1 = os.path.join(out, "A2_L2_vs_hdp.png")
    fig.savefig(f1, dpi=a.dpi)
    plt.close(fig)
    print("saved", f1)

    cols = ["kernel", "ch", "region", "count", "h_over_D", "delta_over_h", "L2", "L2_area"]
    df[[c for c in cols if c in df]].to_csv(os.path.join(out, "A2_summary.csv"), index=False)
    print(df[["ch", "count", "L2", "L2_area"]].to_string(index=False))
    best = df.loc[df["L2_area"].idxmin()]
    print(f"Lowest area-weighted L2: h/dp = {best['ch']:g}  (L2_area = {best['L2_area']:.3e})")
    if a.mark in set(df["ch"]):
        m = df[df["ch"] == a.mark].iloc[0]
        print(f"At h/dp = {a.mark:g}: L2 = {m['L2']:.3e}, L2_area = {m['L2_area']:.3e}, "
              f"count = {int(m['count'])}")
    print("Note: the count of untruncated particles falls as h/dp grows, so a large h/dp is "
          "scored on fewer particles (no wall or outer-ring particles).")

    # ---- figure 2: local error vs r/D -----------------------------------------
    loc = local_files(root)
    if not loc:
        print("No SmoothingLengthLocalError.csv found: local figure skipped.")
        return
    if a.local:
        want = [float(v) for v in a.local.split(",")]
    else:
        keys = list(loc)
        idx = np.unique(np.linspace(0, len(keys) - 1, min(5, len(keys))).round().astype(int))
        want = sorted(set([keys[i] for i in idx] + ([a.mark] if a.mark in loc else [])))
    cmap = plt.get_cmap("viridis")
    fig, ax = plt.subplots(figsize=(6.1, 4.6))
    for k, ch in enumerate(want):
        if ch not in loc:
            print(f"h/dp = {ch:g}: no local file")
            continue
        d = pd.read_csv(loc[ch])
        ring = d.groupby(d["r_over_D"].round(10))["error"].mean()
        lw, col = (2.2, PURPLE) if ch == a.mark else (1.2, cmap(k / max(1, len(want) - 1)))
        ax.plot(ring.index, ring.values, color=col, lw=lw, label=rf"$h/\Delta p = {ch:g}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$r/D$")
    ax.set_ylabel(r"$\langle \varepsilon_i \rangle_\theta$")
    ax.grid(True, which="major", color="#e6e6e6", lw=0.6)
    ax.legend(frameon=False, fontsize=9)
    f2 = os.path.join(out, "A2_local_error_vs_r.png")
    fig.savefig(f2, dpi=a.dpi)
    plt.close(fig)
    print("saved", f2)


if __name__ == "__main__":
    main()
