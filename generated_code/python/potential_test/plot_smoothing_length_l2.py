"""Plot untruncated-fluid potential-flow gradient L2, PNG only.

By default, reads SmoothingLengthL2.csv and writes figures in the repository root:
    python generated_code/python/potential_test/plot_smoothing_length_l2.py

Optional:
    python generated_code/python/potential_test/plot_smoothing_length_l2.py /path/to/SmoothingLengthL2.csv --error L2
"""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, LogLocator, LogFormatterMathtext, MaxNLocator


def load_data(path, error_key):
    groups = {}
    with path.open('r', newline='', encoding='utf-8-sig') as handle:
        reader = csv.DictReader(handle)
        required = {'kernel', 'ch', 'field', 'method', 'region', 'h_over_D',
                    'delta_over_h', error_key}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError('Missing CSV columns: ' + ', '.join(sorted(missing)) +
                             '. Regenerate the CSV using the updated C++ function and 12-column header.')
        for row in reader:
            if (row['region'].strip() != 'untruncated_fluid' or
                row['field'].strip() != 'potential_flow' or
                row['method'].strip() != 'standard'):
                continue
            try:
                x_dp = 1.0 / float(row['delta_over_h'])
                x_D = float(row['h_over_D'])
                y = float(row[error_key])
            except (ValueError, ZeroDivisionError):
                continue
            if not all(map(math.isfinite, (x_dp, x_D, y))) or min(x_dp, x_D) <= 0 or y < 0:
                continue
            kernel = row['kernel'].strip().lower()
            # Last entry wins when rerunning a configuration in append-mode CSV.
            groups.setdefault(kernel, {})[float(row['ch'])] = (x_dp, x_D, y)
    if not groups:
        raise ValueError('No valid untruncated_fluid records found in ' + str(path))
    return groups


def style():
    plt.rcParams.update({
        'font.family': 'serif', 'mathtext.fontset': 'dejavuserif',
        'font.size': 10, 'axes.labelsize': 11, 'axes.linewidth': 0.9,
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.top': True, 'ytick.right': True,
        'xtick.minor.visible': True, 'ytick.minor.visible': True,
        'xtick.major.size': 5, 'ytick.major.size': 5,
        'xtick.minor.size': 2.5, 'ytick.minor.size': 2.5,
        'legend.frameon': False, 'savefig.dpi': 400,
    })


def make_plot(groups, out_dir, xindex, xlabel, suffix, scale):
    fig, ax = plt.subplots(figsize=(5.4, 3.8))
    styles = ['-', '--', '-.', ':']
    markers = ['o', 's', '^', 'd', 'v']
    for k, (kernel, records) in enumerate(sorted(groups.items())):
        pairs = sorted((value[xindex], value[2]) for value in records.values())
        if scale == 'loglog':
            pairs = [(x, y) for x, y in pairs if y > 0]
        if not pairs:
            continue
        xs, ys = zip(*pairs)
        ax.plot(xs, ys, color='black', linestyle=styles[k % len(styles)],
                marker=markers[k % len(markers)], markersize=3.5,
                markerfacecolor='white', markeredgewidth=0.85,
                linewidth=1.25, label=kernel.capitalize())
    if not ax.lines:
        plt.close(fig)
        return
    if scale in ('semilogx', 'loglog'):
        ax.set_xscale('log')
        ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5), numticks=40))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
        ax.xaxis.set_minor_locator(AutoMinorLocator())
    if scale == 'loglog':
        ax.set_yscale('log')
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=10))
        ax.yaxis.set_major_formatter(LogFormatterMathtext())
    else:
        ax.set_ylim(bottom=0)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=7))
        ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.set_xlabel(xlabel)
    ax.set_ylabel(r'$L_{2,\nabla\mathbf{u}}\;(\mathrm{s}^{-1})$')
    ax.grid(axis='y', which='major', color='0.88', linewidth=0.5)
    if len(groups) > 1:
        ax.legend(loc='best')
    fig.tight_layout()
    target = out_dir / f'L2_untruncated_vs_{suffix}_{scale}.png'
    fig.savefig(target, dpi=400, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('Saved:', target.resolve())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', nargs='?', help='CSV path (default: repository root)')
    parser.add_argument('--error', choices=['L2_area', 'L2'], default='L2_area')
    args = parser.parse_args()
    here = Path(__file__).resolve().parents[3]
    csv_path = Path(args.csv).resolve() if args.csv else here / 'SmoothingLengthL2.csv'
    if not csv_path.is_file():
        raise FileNotFoundError(f'CSV not found: {csv_path}')
    groups = load_data(csv_path, args.error)
    style()
    # Save all PNGs in the script folder, regardless of terminal working directory.
    for scale in ('linear', 'semilogx', 'loglog'):
        make_plot(groups, here, 0, r'$h/\Delta p$', 'h_over_dp', scale)
        make_plot(groups, here, 1, r'$\overline{h}/D$', 'h_over_D', scale)
    print('Finished. PNG figures are in:', here)


if __name__ == '__main__':
    main()
