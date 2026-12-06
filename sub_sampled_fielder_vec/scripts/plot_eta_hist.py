#!/usr/bin/env python3
"""Eta distribution of Sailfish trees, L = D - S against L_sym.

The iso-``r`` grid wants trees at low eta, and the L arm does not supply them: its
cut is lopsided, so the population sits far above every target and acceptance runs
at ~1%. The symmetric Laplacian cuts the same trees differently, and the question
is whether its eta lands where the grid can use it.

Only VALID splits are counted -- a cut that does not separate a real tree edge has
an eta but not a meaning -- and the two arms are gated separately, so the two
panels are not over the same trees.

    python scripts/plot_eta_hist.py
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
ARMS = ("S", "Lsym")
ARM_LABEL = {"S": r"$L = D - S$", "Lsym": r"$L_{sym}$"}


def collect(sizes, seq_len: int = 1000) -> dict:
    """``{arm: {m: etas}}`` for the i.i.d. Sailfish sets.

    The ``_buckets`` sets are excluded on purpose: they are rejection-sampled to
    eta targets, so their histogram is the target and not the distribution.
    """
    out = {a: {} for a in ARMS}
    for m in sizes:
        # Batches of one size are pooled: "_b2" exists only because generation
        # refuses to top up a dataset that already exists, so it is the same
        # i.i.d. draw continued, not a second population.
        parts = sorted(CACHE.glob(f"sailfish_yule_n{m}_l{seq_len}_g1x4"))
        parts += sorted(CACHE.glob(f"sailfish_yule_n{m}_l{seq_len}_g1x4_b*"))
        rows = []
        for part in parts:
            f = part / "screen.npz"
            if f.exists():
                rows.extend(np.load(f, allow_pickle=True)["rows"])
        if not rows:
            continue
        for arm in ARMS:
            e = np.array([q.get(f"eta_{arm}", np.nan) for q in rows], float)
            v = np.array([bool(q.get(f"valid_{arm}", False)) for q in rows])
            keep = v & np.isfinite(e)
            if keep.any():
                out[arm][m] = e[keep]
    return out


CACHE_NB = ROOT / "analysis" / "notebooks_cache" / "r_grid"
POOL_FILES = {"S": CACHE_NB / "pool_nmi.csv",        # unnormalized L, sign cut
              "Lsym": CACHE_NB / "pool_lsym_nmi.csv"}  # L_sym, k-means cut


def collect_pool() -> dict:
    """``{arm: {m: etas}}`` for the Kingman pool.

    NOT the same kind of sample as :func:`collect`. These trees were rejection-
    sampled to the eta buckets {1, 5, 10, 15}, so the histogram shows the targets
    the pool was built to, not what the Kingman prior produces. It is here to
    compare the two ARMS on one population, which is a fair comparison, and not
    to be read as a distribution.
    """
    import pandas as pd

    # The L arm ONLY. The pool stores one eta per tree, written by the sign rule
    # on M, and the cached L_sym sweeps carry none of their own -- so an L_sym
    # panel here would repeat this one's numbers under another operator's name.
    f = POOL_FILES["S"]
    if not f.exists():
        return {}
    d = pd.read_csv(f)
    return {"S": {int(m): g.eta.to_numpy(float) for m, g in d.groupby("m")}}


def draw(data: dict, sizes, pool: dict | None = None) -> list:
    """One standalone figure per (population, operator).

    Separate figures rather than a grid: a shared axis or a shared legend makes
    one panel's range decide what another one can show, and every panel here has
    its own eta range, its own sizes and its own tree counts.
    """
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator

    present = [m for m in sizes if any(m in data[a] for a in ARMS)]
    pops = [("Sailfish (i.i.d. draws)", data, present)]
    if pool:
        pops.append((r"Kingman pool (rejection-sampled to $\eta\in\{1,5,10,15\}$)",
                     pool, sorted({m for a in ARMS for m in pool.get(a, {})})))

    cmap = plt.get_cmap("viridis")
    allm = sorted(set(present) | {m for a in ARMS for m in (pool or {}).get(a, {})})
    colour = {m: cmap(i / max(1, len(allm) - 1)) for i, m in enumerate(allm)}

    figs = []
    for row_label, src, row_sizes in pops:
        for arm in ARMS:
            fig, ax = plt.subplots(figsize=(7.2, 4.6))
            figs.append((f"{row_label} / {arm}", fig))
            if arm not in src:
                ax.text(0.5, 0.5, "no $\\eta_{L_{sym}}$ recorded for these trees\n"
                                  "(the pool stores the sign-rule $\\eta$ only)",
                        transform=ax.transAxes, ha="center", va="center",
                        fontsize=11, color="#6b7280")
                ax.set_xticks([]); ax.set_yticks([])
            else:
                # Bins from THIS panel's trees: a shared binning spreads a narrow
                # distribution over two bars and hides its shape.
                here = [src[arm][m] for m in row_sizes if m in src[arm]]
                everything = np.concatenate(here) if here else np.array([1.0, 2.0])
                bins = np.geomspace(max(everything.min() * 0.95, 1.0),
                                    everything.max() * 1.05, 24)
                for m in row_sizes:
                    e = src[arm].get(m)
                    if e is None:
                        continue
                    ax.hist(e, bins=bins, histtype="stepfilled", alpha=0.45,
                            color=colour[m], edgecolor=colour[m], lw=1.6,
                            label=f"m={m:,} (n={len(e)}, med {np.median(e):.1f})")
                ax.set_xscale("log")
                ax.xaxis.set_major_locator(LogLocator(base=10.0, subs=(1, 2, 5)))
                ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
                ax.set_ylabel("trees", fontsize=11)
                ax.legend(fontsize=8.5, framealpha=0.95,
                          ncol=2 if len(row_sizes) > 4 else 1)
            ax.set_xlabel(r"$\eta$ of the split (valid splits only)", fontsize=11)
            ax.set_title(f"{ARM_LABEL[arm]}   —   {row_label}", fontsize=11)
            ax.grid(True, which="both", alpha=0.3)
            fig.tight_layout()
    return figs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sizes", type=int, nargs="+",
                    default=[500, 1000, 2000, 3000, 4000, 5000, 6000, 8000])
    ap.add_argument("--seq-len", type=int, default=1000)
    args = ap.parse_args()

    data = collect(args.sizes, args.seq_len)
    if not any(data[a] for a in ARMS):
        print("no i.i.d. Sailfish screens found")
        return 1

    print(f"{'m':>6}  {'arm':<5} {'n':>4} {'median':>7} {'p90':>7} {'max':>7}  "
          f"{'eta<=8':>7}")
    for m in args.sizes:
        for arm in ARMS:
            e = data[arm].get(m)
            if e is None:
                continue
            print(f"{m:>6}  {arm:<5} {len(e):>4} {np.median(e):>7.1f} "
                  f"{np.percentile(e, 90):>7.1f} {e.max():>7.1f}  "
                  f"{100 * (e <= 8).mean():>6.0f}%")

    import matplotlib
    matplotlib.use("Agg")
    OUT.mkdir(parents=True, exist_ok=True)
    print()
    for i, (name, fig) in enumerate(draw(data, args.sizes, collect_pool()), 1):
        out = OUT / f"eta_hist_{i}.png"
        fig.savefig(out, dpi=200, bbox_inches="tight")
        print(f"  wrote {out.name}   {name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
