#!/usr/bin/env python3
"""Recovery curves for the Sailfish trees: NMI against p, one curve per size.

The paper's left-hand panel, on this data. Everything else in the r-grid work
reduces each tree to a single ``p_hat_star``; this is the curve that number is
read off, so it shows what the read-off throws away -- how sharp the transition
is, and whether a size that reaches the threshold late does so because its whole
curve is shifted or because it is merely flatter.

Averaged across trees at each ``p``, which is the aggregation ``compute_pstar``
uses, so a threshold crossing here is the same event as the one the grid scores.
The band is the interquartile range across trees: with ~13x tree-to-tree scatter
in ``p_hat_star`` the mean alone would imply far more agreement than there is.

    python scripts/plot_recovery_curves.py
    python scripts/plot_recovery_curves.py --arm L
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

CACHE = ROOT.parent / "results" / "real_data" / "_cache"
OUT = ROOT / "analysis" / "notebooks_cache" / "r_grid"
THRESHOLD = 0.90
ARM_LABEL = {"S": r"$L = D - S$", "Lsym": r"$L_{sym}$"}
#: i.i.d. sets only, pooling the "_b2" batches; a "_buckets" set is conditioned
#: on eta, so its curve is the average over a population we chose, not the prior.
IID = re.compile(r"^sailfish_yule_n(?P<m>\d+)_l(?P<L>\d+)_g1x4(_b\d+)?$")


def collect(arm: str = "Lsym", seq_len: int = 1000) -> dict:
    """``{m: (p_values, nmi matrix of shape (trees, len(p)))}``."""
    key, acc = f"nmi_{arm}_vs_fullmatrix", {}
    for d in sorted(CACHE.iterdir()):
        s = IID.match(d.name)
        if not s or int(s["L"]) != seq_len or not (d / "sweep").is_dir():
            continue
        for f in sorted((d / "sweep").glob("*.npz")):
            z = np.load(f, allow_pickle=True)
            if key not in z.files:
                continue
            p, v = np.asarray(z["p_values"], float), np.asarray(z[key], float)
            m = int(s["m"])
            if m in acc and len(acc[m][0]) != len(p):
                continue           # a different p grid is a different experiment
            acc.setdefault(m, (p, []))[1].append(v)
    return {m: (p, np.vstack(rows)) for m, (p, rows) in sorted(acc.items())}


def pstar_of(data: dict, threshold: float = THRESHOLD) -> dict:
    """``{m: (p* of the mean curve, per-tree q1, per-tree q3)}``.

    The point is read off the MEAN curve, which is what the paper reports and what
    ``compute_pstar`` computes. The quartiles come from reading each tree's own
    curve, and are carried because the p grid has 20 points: the mean-curve value
    can only land on one of them, so two sizes printing the same number may be a
    grid step apart rather than equal.
    """
    from src.utils.threshold_utils import find_discrete_threshold

    out = {}
    for m, (p, v) in data.items():
        ps = find_discrete_threshold(p, np.nanmean(v, axis=0), threshold)
        per = [find_discrete_threshold(p, row, threshold) for row in v]
        per = np.array([x for x in per if x is not None], float)
        if ps is None or not len(per):
            continue
        out[m] = (float(ps), float(np.percentile(per, 25)),
                  float(np.percentile(per, 75)))
    return out


def draw(data: dict, arm: str = "Lsym", threshold: float = THRESHOLD):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator

    sizes = list(data)
    shades = plt.get_cmap("viridis")(np.linspace(0, 0.88, len(sizes)))

    fig, (ax, axR) = plt.subplots(1, 2, figsize=(13.6, 5.0))
    for colour, m in zip(shades, sizes):
        p, v = data[m]
        mean = np.nanmean(v, axis=0)
        lo, hi = (np.nanpercentile(v, q, axis=0) for q in (25, 75))
        ax.fill_between(p, lo, hi, color=colour, alpha=0.15, lw=0)
        ax.plot(p, mean, "-o", ms=4, lw=1.8, color=colour,
                label=f"m={m:,} (n={v.shape[0]})")
    ax.axhline(threshold, color="#b91c1c", ls="--", lw=1.4)
    # On the right: the legend sits upper-left, where this label used to land.
    ax.annotate(f"NMI = {threshold:g}", (p.max(), threshold), xytext=(-4, 5),
                textcoords="offset points", ha="right", color="#b91c1c",
                fontsize=9)

    ax.set_xscale("log")
    ax.set_xlim(p.min(), p.max())
    ax.set_ylim(0, 1.03)
    ax.xaxis.set_major_locator(LogLocator(base=10.0))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel(r"sampling rate $p$", fontsize=11)
    ax.set_ylabel("NMI against the full-matrix partition", fontsize=11)
    ax.set_title(f"Sailfish recovery curves, {ARM_LABEL[arm]}"
                 "   (mean over trees, band = IQR)", fontsize=11)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="upper left", fontsize=9, framealpha=0.95)

    # ---- right: p* against size, the paper's second panel ------------------
    from analysis.utils.sweep_plots_two_panel import median_ratio_C

    star = pstar_of(data, threshold)
    ms = np.array(sorted(star), float)
    ys = np.array([star[int(m)][0] for m in ms])
    q1 = np.array([star[int(m)][1] for m in ms])
    q3 = np.array([star[int(m)][2] for m in ms])

    axR.vlines(ms, q1, q3, color="#9ca3af", lw=1.4, zorder=1)
    for colour, m in zip(shades, sizes):
        if m in star:
            axR.plot(m, star[m][0], "o", ms=9, color=colour, zorder=3)

    # The constant is the median of the per-point ratios, not a least-squares
    # fit: on a linear scale the fit is set almost entirely by the largest p*,
    # which is the smallest tree.
    C, spread = median_ratio_C(ms, ys)
    grid = np.geomspace(ms.min() * 0.85, ms.max() * 1.18, 60)
    axR.plot(grid, C * np.log(grid) / grid, ":", color="#111827", lw=1.8,
             label=rf"$C\log m/m$,  $C$={C:.2f}  (spread {spread:.1f}x)")

    axR.set_xscale("log"); axR.set_yscale("log")
    for a in (axR.xaxis, axR.yaxis):
        a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axR.xaxis.set_major_locator(LogLocator(base=10.0, subs=(0.5, 1, 2, 5)))
    axR.set_xlabel(r"number of taxa $m$", fontsize=11)
    axR.set_ylabel(rf"$\hat p^\star$  (NMI $\geq$ {threshold:g})", fontsize=11)
    axR.set_title("read off the mean curve; bars are the per-tree IQR",
                  fontsize=11)
    axR.grid(True, which="both", alpha=0.3)
    axR.legend(loc="upper right", fontsize=9, framealpha=0.95)

    fig.tight_layout()
    return fig


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", default="Lsym", choices=("L", "Lsym"))
    ap.add_argument("--threshold", type=float, default=THRESHOLD)
    args = ap.parse_args()

    data = collect(args.arm)
    if not data:
        print(f"no i.i.d. Sailfish sweeps carrying the {args.arm} arm")
        return 1

    from src.utils.threshold_utils import find_discrete_threshold
    print(f"{ARM_LABEL[args.arm]}   mean NMI over trees\n")
    print(f"{'m':>7} {'trees':>6} {'p* (mean curve)':>16} {'NMI at p=1':>11}")
    for m, (p, v) in data.items():
        mean = np.nanmean(v, axis=0)
        ps = find_discrete_threshold(p, mean, args.threshold)
        print(f"{m:>7,} {v.shape[0]:>6} "
              f"{'never' if ps is None else f'{ps:.4f}':>16} {mean[-1]:>11.3f}")

    import matplotlib
    matplotlib.use("Agg")
    fig = draw(data, args.arm, args.threshold)
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"recovery_curves_{args.arm}.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
