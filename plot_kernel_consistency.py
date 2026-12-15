#!/usr/bin/env python3
"""
Plot the kernel consistency test (test A1) written by EWCSPHCylinder.cpp.

Reads   <run folder>/particles_hdp_<h/dp>.csv
Plots   1) map of the partition-of-unity error  |P_i - 1|,   P_i = sum_j W_ij V_j
        2) map of the kernel-gradient error      h_i |G_i|,   G_i = sum_j grad_i W_ij V_j
        3) both errors against r/D (azimuthal mean and max per ring)
and prints the L2 norms, computed exactly as in the C++ code
(over all fluid particles, and over particles with untruncated support).

h_i is not written to the CSV, so it is rebuilt from the particle rings in the
same way as the C++ code:  h_i = C_h * sqrt(dr_i * r_i * dtheta),
dr_i = r_out - r_in, with r_in/r_out the mid-points to the neighbouring rings
(first fluid ring: r_in = (r0 + r_1)/2).  C_h is read from the file name.

Usage
    python plot_kernel_consistency.py path/to/particles_hdp_2.000000.csv
    python plot_kernel_consistency.py path/to/run_folder --zoom 3 --out figures
    python plot_kernel_consistency.py            (no path: a dialog asks for the run folder)
In Spyder just press Run (F5) or use %runfile with no args: a folder dialog opens and
every particles_hdp_*.csv in the chosen folder is plotted (one set of figures per h/dp).
Options
    --zoom Z      half-width of the near-cylinder maps in units of D (default 2)
    --full        also draw the full-domain maps
    --support S   truncation check uses S*h (default 3, the Gaussian support)
    --dpi N       figure resolution (default 300)
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

KERNELS = [  # label, P column, grad-x column, grad-y column, line colour
    ("Gaussian", "PGauss", "dPGaussX", "dPGaussY", "#660099"),
    ("Cubic spline", "PCubic", "dPCubicX", "dPCubicY", "#999999"),
    ("Wendland C2", "PWed", "dPWednX", "dPWednY", "#333333"),
]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Open Sans", "Arial", "DejaVu Sans"],
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.bbox": "tight",
})


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------
def find_files(path):
    """All particles_hdp_*.csv in a folder, or the single file given."""
    if os.path.isdir(path):
        files = sorted(glob.glob(os.path.join(path, "particles_hdp_*.csv")))
        if not files:
            raise SystemExit(f"No particles_hdp_*.csv in {path}")
        return files
    if not os.path.isfile(path):
        raise SystemExit(f"Not found: {path}")
    return [path]


def ask_path():
    """Folder picker (tkinter) used when no path is given, e.g. Run in Spyder.
    Choosing Cancel on the folder dialog offers a file dialog instead."""
    import tkinter as tk
    from tkinter import filedialog
    root = tk.Tk()
    root.withdraw()                      # no empty main window
    root.attributes("-topmost", True)    # dialog in front of Spyder
    root.update()
    try:
        path = filedialog.askdirectory(parent=root, mustexist=True,
                                       title="Choose the run folder with particles_hdp_*.csv")
        if not path:
            path = filedialog.askopenfilename(parent=root,
                                              title="Or choose a particles_hdp_*.csv file",
                                              filetypes=[("Particle files", "particles_hdp_*.csv"),
                                                         ("CSV files", "*.csv"), ("All files", "*.*")])
    finally:
        root.destroy()                   # closes cleanly in Spyder's IPython console
    if not path:
        raise SystemExit("No folder or file chosen.")
    return path


def read_particles(fname):
    header, l2 = {}, {}
    with open(fname) as f:
        lines = f.read().splitlines()
    # key,value block at the top
    k = 0
    while k < len(lines) and lines[k].strip():
        key, val = lines[k].split(",")[:2]
        header[key] = float(val)
        k += 1
    # L2 block (written by the C++ code; may or may not contain L2normG*)
    while k < len(lines) and not lines[k].startswith("L2normPGauss"):
        k += 1
    names = [s for s in lines[k].split(",") if s]
    vals = [float(s) for s in lines[k + 1].split(",") if s]
    l2 = dict(zip(names, vals))
    # particle table
    while not lines[k].startswith("ID,"):
        k += 1
    cols = lines[k].split(",")
    rows = [ln.split(",") for ln in lines[k + 1:] if ",fluid," in ln]
    if not rows:
        raise SystemExit(f"{fname}: no fluid rows with kernel sums. Run the C++ code with "
                         "KernelConsistencyTest = true to produce test A1 output.")
    data = {}
    for c_idx, c in enumerate(cols):
        if not c or c == "Type":
            continue
        data[c] = np.array([float(r[c_idx]) for r in rows])
    if all(np.all(data.get(c, np.zeros(1)) == 0) for c in ("PGauss", "PCubic", "PWed")):
        raise SystemExit(f"{fname}: the kernel sums are all zero. Run the C++ code with "
                         "KernelConsistencyTest = true to produce test A1 output.")
    m = re.search(r"hdp_([0-9.]+)\.csv", os.path.basename(fname))
    ch = float(m.group(1)) if m else 2.0
    return header, l2, data, ch


def to_grid(data, header, ch):
    """Reshape fluid particles to (Nr, Ntheta) arrays and rebuild h."""
    nth = int(header["Ntheta"])
    nr = int(header["Nr"])
    order = np.lexsort((data["theta"], data["r"]))
    g = {c: v[order].reshape(nr, nth) for c, v in data.items()}
    r_ring = g["r"][:, 0]
    r0 = header["r0"]
    dth = 2.0 * np.pi / nth
    r_in = np.empty(nr)
    r_out = np.empty(nr)
    r_in[0] = 0.5 * (r0 + r_ring[0])
    r_in[1:] = 0.5 * (r_ring[1:] + r_ring[:-1])
    r_out[:-1] = 0.5 * (r_ring[:-1] + r_ring[1:])
    # last fluid ring: next ring is the first buffer ring (same geometric law)
    q = (r_ring[-1] - r_ring[-2]) / (r_ring[-2] - r_ring[-3])
    r_next = r_ring[-1] + q * (r_ring[-1] - r_ring[-2])
    r_out[-1] = 0.5 * (r_ring[-1] + r_next)
    h_ring = ch * np.sqrt((r_out - r_in) * r_ring * dth)
    g["h"] = np.repeat(h_ring[:, None], nth, axis=1)
    return g, r_ring, h_ring


# --------------------------------------------------------------------------
# Errors
# --------------------------------------------------------------------------
def errors(g):
    out = {}
    for label, pc, gx, gy, _ in KERNELS:
        out[label] = {
            "P": np.abs(g[pc] - 1.0),
            "G": g["h"] * np.hypot(g[gx], g[gy]),
        }
    return out


def l2_norms(err, mask):
    rows = []
    for label, *_ in KERNELS:
        e = err[label]
        rows.append((label,
                     np.sqrt(np.mean(e["P"] ** 2)),
                     np.sqrt(np.mean(e["P"][mask] ** 2)),
                     np.sqrt(np.mean(e["G"] ** 2)),
                     np.sqrt(np.mean(e["G"][mask] ** 2))))
    return rows


# --------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------
def polar_map(ax, g, field, D, norm, lim):
    # close the azimuthal gap by repeating the first column
    x = np.hstack([g["x"], g["x"][:, :1]]) / D
    y = np.hstack([g["y"], g["y"][:, :1]]) / D
    f = np.hstack([field, field[:, :1]])
    f = np.where(f > 0, f, norm.vmin)
    pc = ax.pcolormesh(x, y, f, shading="gouraud", norm=norm, cmap="magma_r", rasterized=True)
    ax.add_patch(plt.Circle((0, 0), 0.5, color="white", zorder=3))
    ax.add_patch(plt.Circle((0, 0), 0.5, fill=False, color="#333333", lw=0.8, zorder=4))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x/D$")
    return pc


def map_figure(g, err, key, D, lim, title, cbar_label, fname, dpi):
    vals = np.concatenate([err[k][key].ravel() for k, *_ in KERNELS])
    vals = vals[vals > 0]
    norm = LogNorm(vmin=max(np.percentile(vals, 1), vals.max() * 1e-6), vmax=vals.max())
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4), constrained_layout=True)
    for ax, (label, *_) in zip(axs, KERNELS):
        pc = polar_map(ax, g, err[label][key], D, norm, lim)
        ax.set_title(label)
    axs[0].set_ylabel(r"$y/D$")
    cb = fig.colorbar(pc, ax=axs, shrink=0.9, pad=0.01)
    cb.set_label(cbar_label)
    fig.suptitle(title, fontsize=13)
    fig.savefig(fname, dpi=dpi)
    plt.close(fig)
    print("saved", fname)


def radial_figure(err, r_ring, h_ring, r0, rmax, support, D, fname, dpi):
    rD = r_ring / D
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.4), constrained_layout=True)
    for ax, key, ylab in [(axs[0], "P", r"$|P_i - 1|$"),
                          (axs[1], "G", r"$h_i\,|\mathbf{G}_i|$")]:
        for label, _, _, _, col in KERNELS:
            e = err[label][key]
            mean, mx = e.mean(axis=1), e.max(axis=1)
            ax.plot(rD, mean, color=col, lw=2, label=label)
            # the arrangement is axisymmetric, so max = mean unless something varies with theta
            if np.any(mx > 1.01 * mean):
                ax.plot(rD, mx, color=col, lw=1, ls="--", label=label + r" ($\max_\theta$)")
        # shade rings whose support is cut by the wall or the outer edge
        trunc_in = r_ring - support * h_ring < r0
        trunc_out = r_ring + support * h_ring > rmax
        if trunc_in.any():
            ax.axvspan(rD[0], rD[trunc_in][-1], color="#999999", alpha=0.15, lw=0)
        if trunc_out.any():
            ax.axvspan(rD[trunc_out][0], rD[-1], color="#999999", alpha=0.15, lw=0)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(r"$r/D$")
        ax.set_ylabel(ylab)
        ax.grid(True, which="major", color="#DDDDDD", lw=0.6)
    axs[0].set_title(r"$P_i = \sum_j W_{ij} V_j$")
    axs[1].set_title(r"$\mathbf{G}_i = \sum_j \nabla_i W_{ij} V_j$")
    axs[1].legend(fontsize=9, frameon=False, loc="upper right")
    fig.text(0.5, -0.03, rf"shaded: $r_i - {support:g}h_i < r_0$  or  $r_i + {support:g}h_i > r_{{N_r}}$",
             ha="center", fontsize=9, color="#666666")
    fig.savefig(fname, dpi=dpi)
    plt.close(fig)
    print("saved", fname)


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", nargs="?", default=None,
                    help="particles_hdp_*.csv or the run folder (omit to choose in a dialog)")
    ap.add_argument("--zoom", type=float, default=2.0)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--support", type=float, default=3.0)
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--out", default=None, help="output folder (default: next to the CSV)")
    a, _ = ap.parse_known_args()        # tolerate extra args from IDEs

    path = a.path or ask_path()
    files = find_files(path)
    print(f"{len(files)} file(s) in {path}")
    for fname in files:
        process(fname, a)
    print("Done.")


def process(fname, a):
    header, l2cpp, data, ch = read_particles(fname)
    g, r_ring, h_ring = to_grid(data, header, ch)
    err = errors(g)
    r0 = header["r0"]
    D = 2.0 * r0
    rmax = r_ring[-1]
    ri = g["r"]
    mask = (ri - a.support * g["h"] >= r0) & (ri + a.support * g["h"] <= rmax)

    out = a.out or os.path.dirname(os.path.abspath(fname))
    os.makedirs(out, exist_ok=True)
    tag = f"hdp_{ch:g}"

    print(f"\nFile: {fname}\nC_h = {ch:g}, fluid particles = {mask.size}, untruncated = {mask.sum()}")
    print(f"{'kernel':14s} {'L2(P-1) all':>13s} {'L2(P-1) untr.':>14s} {'L2(h|G|) all':>14s} {'L2(h|G|) untr.':>15s}")
    for row in l2_norms(err, mask):
        print(f"{row[0]:14s} {row[1]:13.4e} {row[2]:14.4e} {row[3]:14.4e} {row[4]:15.4e}")
    if l2cpp:
        print("C++ values from the file header:", ", ".join(f"{k}={v:.4e}" for k, v in l2cpp.items()))

    map_figure(g, err, "P", D, a.zoom, r"$|P_i - 1|$",
               r"$|P_i - 1|$", os.path.join(out, f"A1_PoU_map_{tag}.png"), a.dpi)
    map_figure(g, err, "G", D, a.zoom, r"$h_i\,|\mathbf{G}_i|$",
               r"$h_i\,|\mathbf{G}_i|$", os.path.join(out, f"A1_gradient_map_{tag}.png"), a.dpi)
    if a.full:
        lim = rmax / D
        map_figure(g, err, "P", D, lim, r"$|P_i - 1|$,  $r \leq R$",
                   r"$|P_i - 1|$", os.path.join(out, f"A1_PoU_map_full_{tag}.png"), a.dpi)
        map_figure(g, err, "G", D, lim, r"$h_i\,|\mathbf{G}_i|$,  $r \leq R$",
                   r"$h_i\,|\mathbf{G}_i|$", os.path.join(out, f"A1_gradient_map_full_{tag}.png"), a.dpi)
    radial_figure(err, r_ring, h_ring, r0, rmax, a.support, D,
                  os.path.join(out, f"A1_error_vs_r_{tag}.png"), a.dpi)


if __name__ == "__main__":
    main()
