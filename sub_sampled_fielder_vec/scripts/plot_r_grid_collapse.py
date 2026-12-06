#!/usr/bin/env python3
"""A second reading of the iso-``r`` sweep: the exponent, not the bands.

``plot_r_grid.py`` asks whether each band is flat, one panel per target. That is the
grid's own question, but it answers it four times and never puts a number on the
disagreement. This script asks the same data one question instead:

    how fast does the threshold actually grow with imbalance?

Panel (a) divides the size term out, so every cell lands on one axis and the slope
*is* the exponent. Panel (b) redraws the map with both families of bands -- the ones
the grid was built from, and the ones the measurement implies -- because the finding
is not that a band is tilted but that the bands run in a different direction.

    python scripts/plot_r_grid_collapse.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from analysis.utils.r_grid import EXPONENT, R_TARGETS, R_MAX, eta_for, r_of  # noqa: E402
from plot_r_grid import IN, THRESHOLD, pstar_table, fit_exponent  # noqa: E402

ETA_COLORS = ["#4b5563", "#1d4ed8", "#ea580c", "#b91c1c", "#065f46",
              "#7c3aed", "#b45309", "#0e7490"]


POOL = IN.parent / "pool_nmi.csv"
POOL_LSYM = IN.parent / "pool_lsym_nmi.csv"
SAILFISH = IN.parent / "sailfish_nmi.csv"
LSYM = IN.parent / "lsym_nmi.csv"


def load_trees(path: Path, source: str, min_n: int, L: int | None = None,
               by_r: bool = False):
    """Per-cell medians of one tree population's p_hat_star.

    One tree is not comparable to one synthetic cell: the synthetic cell is a
    closed-form matrix swept 8 times, while a tree is one draw from a prior whose
    p* varies by ~13x at fixed (eta, m). So trees enter as a median per
    (eta bin, m) cell, carrying the min and max of its trees so the scatter the
    median hides stays visible. ``L`` keeps one alignment length per row.
    """
    import pandas as pd

    if not path.exists():
        return pd.DataFrame()
    d = pd.read_csv(path)
    d = d[~d.censored]
    if L is not None and "L" in d:
        d = d[d.L == L]
    if by_r:
        # An i.i.d. tree carries no bucket, so its cell is cut here from the eta
        # that was measured -- which is the whole design: select after the fact,
        # and no cell can come out empty because it was aimed at and missed.
        from analysis.utils.r_grid import bin_by_r
        d = d.assign(eta_bin=bin_by_r(d.eta.to_numpy(float), d.m.to_numpy(float)))
        d = d[d.eta_bin.notna()]
    g = (d.groupby(["m", "eta_bin"])
           .agg(eta=("eta", "median"), p_star=("p_star", "median"),
                lo=("p_star", "min"), hi=("p_star", "max"), n=("p_star", "size"))
           .reset_index())
    g = g[g.n >= min_n]
    g["source"] = source
    # Exactly the trees behind the cells that survived: a point with no median
    # under it is not evidence for the median, and it made the legend's count
    # disagree with the number of cells.
    kept = d.merge(g[["m", "eta_bin"]], on=["m", "eta_bin"])
    # The trees behind each cell. Held beside the table rather than on it:
    # DataFrame.attrs does not survive the concat that assembles the populations.
    TREES[source] = kept[["m", "eta_bin", "eta", "p_star"]].copy()
    g["reached"] = True
    g["censored"] = False
    g["r_target"] = np.nan
    return g


def load_pool():
    """The Kingman eta-pool, as ``load_trees`` reads it."""
    return load_trees(POOL, "kingman_pool", min_n=5)


def load_table(threshold: float = THRESHOLD, sailfish_L: int = 1000):
    """``(table, exponent, spread, n_measured)`` from the sweep on disk.

    The exponent, spread and count are the synthetic grid's; the tree populations
    are appended for ``draw`` to fit on their own.

    Raises ``FileNotFoundError`` when the sweep has not run, and ``ValueError``
    when too few cells are measured to fit -- a partial sweep is the normal state
    while the large cells are still going, so it has to say which it is.
    """
    import pandas as pd

    if not IN.exists():
        raise FileNotFoundError(f"{IN} -- run scripts/sweep_r_grid.py first")
    tab = pstar_table(pd.read_csv(IN), threshold)
    ok = tab[tab.reached & ~tab.censored]
    if len(ok) < 3:
        raise ValueError(f"only {len(ok)} measured cells -- not enough to fit")
    a_fit, spread, n = fit_exponent(tab)
    trees = [load_pool(),
             load_trees(SAILFISH, "sailfish", min_n=2, L=sailfish_L),
             # The same Sailfish trees read through L_sym, which cuts them far
             # more evenly -- a different operator, so a separate population.
             load_trees(LSYM, "lsym", min_n=3, L=sailfish_L, by_r=True)]
    tab = pd.concat([tab, *[t for t in trees if len(t)]], ignore_index=True)
    return tab, a_fit, spread, n


def collapse_spread(ok, exponent: float) -> float:
    """How badly ``r`` at this exponent disagrees with itself.

    ``r`` is proposed as the coordinate that decides recovery, so if it is the right
    one then ``p*`` is a function of ``r`` alone. Fit that function as a straight
    line in log-log and the residual spread -- ``max/min`` of the per-cell ratios,
    the convention ``median_ratio_C`` already uses -- is what is left over.
    """
    rr = r_of(ok.eta.to_numpy(float), ok.m.to_numpy(float), exponent)
    ps = ok.p_star.to_numpy()
    fit = np.polyfit(np.log(rr), np.log(ps), 1)
    res = np.exp(np.log(ps) - np.polyval(fit, np.log(rr)))
    return float(res.max() / res.min())


#: One row per tree model, in this order. Each row is fitted on its own: the
#: models have different constants and possibly different exponents, so one fit
#: across them would average two laws into a third that neither obeys.
#: Tick positions for panel (a), in eta. Round values only; the axis is
#: logarithmic in 1+eta, so these are not evenly spaced.
ETA_TICKS = (1, 2, 3, 5, 8, 12, 16)

#: Per-tree rows behind each population's cell medians, filled by
#: :func:`load_trees`. The synthetic row never appears here: one of its
#: cells is a closed-form matrix, not a sample.
TREES: dict = {}

#: "kingman_lsym" is deliberately absent: the pool stores a single eta,
#: measured by the sign rule on M (the L arm), and the cached L_sym sweeps
#: carry none of their own -- so that row would plot p*(L_sym) against
#: eta(L). Re-screening those trees with Lsym is what would restore it.
ROWS = ("synthetic", "kingman_pool", "lsym")
SOURCE_LABEL = {"synthetic": "synthetic flat CBM",
                "kingman_pool": "Kingman pool (cell median)",
                "sailfish": "Yule: IQ-TREE + Sailfish (cell median)",
                # The same Sailfish trees read through the symmetric Laplacian,
                # which cuts them far more evenly: a different operator, so a
                # separate population rather than a variant of the row above.
                "lsym": r"Yule via $L_{sym}$ (cell median)",
                # The same Kingman trees as the row above, swept through the
                # symmetric Laplacian instead: one population, two operators.
                "kingman_lsym": r"Kingman via $L_{sym}$ (cell median)"}


def source_fits(tab) -> dict:
    """``{source: (cells, exponent)}`` for every source with enough cells to fit."""
    out = {}
    for src in ROWS:
        sub = tab[(tab.source == src) & tab.reached & ~tab.censored]
        if len(sub) >= 3:
            out[src] = (sub, fit_exponent(sub)[0])
    return out


def _group(sub):
    """The same-eta key: the integer eta of a synthetic cell, the bin of a tree."""
    if "eta_bin" in sub and sub.eta_bin.notna().all():
        return sub.eta_bin.to_numpy()
    return sub.eta.round().to_numpy()


#: Size classes for the colour. m is discrete: the trees come at fixed sizes and
#: each class holds exactly one of them, while a synthetic cell joins the class
#: its m falls in. Edges sit between the tree sizes.
#: Above this many distinct sizes a row shows a gradient instead of a
#: legend: the synthetic grid picks a different m per cell, so listing
#: them is a wall of numbers rather than a key.
MAX_LEGEND_SIZES = 8
EMPTY = __import__("pandas").DataFrame({"m": []})

M_EDGES = (80, 300, 750, 1500, 2500, 3500, 5000, 7000, 13000)
M_LABELS = ("<300", "300-750", "750-1.5k", "1.5k-2.5k", "2.5k-3.5k",
            "3.5k-5k", "5k-7k", ">7k")


def _scaled(sub):
    m = sub.m.to_numpy(float)
    return m / np.log(m)


def draw(tab, a_fit: float = None):
    """Rows = tree model, columns = (a) exponent, (b) grid's r, (c) row's own r.

    Colour is m throughout, on one log scale for the whole figure: eta is already
    an axis in (a) and inside r in (b)/(c), while m was otherwise invisible. In
    (b)/(c) a thin line joins the cells of one eta, so a stack at one r reads as
    either a size effect (colour changes along it) or an eta effect (lines apart).

    (a) anchors both references at the row's balanced end, where there is nothing
    to disagree about -- a reference floated through the cloud is a slope guide,
    not a prediction. ``a_fit`` is accepted for the old call signature; every row
    is fitted from its own cells.
    """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullLocator

    fits = source_fits(tab)
    allc = tab[tab.source.isin(list(fits))]
    base = plt.get_cmap("viridis")

    def row_colours(src, sub):
        """``(colour_of, legend_values)`` for one row.

        A row whose ``m`` takes few values gets one colour each and a legend;
        a row that sweeps ``m`` continuously keeps a logarithmic gradient and
        returns no legend, because 30 entries is not a legend.
        """
        vals = sorted(set(sub.m.astype(int)) |
                      {int(v) for v in TREES.get(src, EMPTY).m.unique()})
        if len(vals) <= MAX_LEGEND_SIZES:
            shades = base(np.linspace(0, 0.88, len(vals)))
            lut = {m: shades[i] for i, m in enumerate(vals)}
            return (lambda ser: np.array([lut[int(v)] for v in ser])), vals, lut
        lo, hi = np.log(min(vals)), np.log(max(vals))
        return (lambda ser: base(0.88 * (np.log(np.asarray(ser, float)) - lo)
                                 / max(hi - lo, 1e-9))), [], None

    fig, axes = plt.subplots(len(fits), 1, figsize=(7.4, 4.4 * len(fits)),
                             squeeze=False, layout="constrained")
    for row, (src, (sub, a_src)) in zip(axes, fits.items()):
        axA = row[0]
        eta, ps = sub.eta.to_numpy(float), sub.p_star.to_numpy()
        colour_of, legend_m, lut = row_colours(src, sub)
        col = colour_of(sub.m)
        has_bar = "lo" in sub and sub.lo.notna().all()

        # ---- (a) size divided out: the slope is the exponent ----------------
        x, y = 1.0 + eta, ps * _scaled(sub)
        if has_bar:
            axA.vlines(x, sub.lo * _scaled(sub), sub.hi * _scaled(sub),
                       color="#9ca3af", lw=1.2, zorder=1)
        # Every tree, faint, under its cell's median. A cell of the synthetic row
        # is one closed-form matrix rather than a sample of trees, so it has no
        # cloud to draw and shows a single marker -- the legend says which is which.
        trees = TREES.get(src)
        if trees is not None and len(trees):
            tx = 1.0 + trees.eta.to_numpy(float)
            ty = trees.p_star.to_numpy() * (trees.m.to_numpy() / np.log(trees.m.to_numpy()))
            axA.scatter(tx, ty, c=colour_of(trees.m), s=14, alpha=0.30,
                        zorder=2, edgecolors="none",
                        label=f"{len(trees)} trees in these {len(sub)} cells")
        axA.scatter(x, y, c=col, s=70, zorder=3, edgecolors="white", linewidths=0.8,
                    label="cell median" if trees is not None and len(trees)
                    else "cell (one matrix)")
        x0 = x.min()
        y0 = float(np.exp(np.mean(np.log(y[x == x0]))))
        xs = np.linspace(x.min() * 0.95, x.max() * 1.05, 60)
        axA.plot(xs, y0 * (xs / x0) ** a_src, "-", color="#111827", lw=2,
                 label=rf"measured: $(1+\eta)^{{{a_src:.2f}}}$")
        axA.plot(xs, y0 * (xs / x0) ** EXPONENT, "--", color="#b91c1c", lw=2,
                 label=rf"theory: $(1+\eta)^{{{EXPONENT:g}}}$")
        axA.set_xscale("log"); axA.set_yscale("log")
        # Count, not a list: the synthetic row holds a different m per cell, so
        # naming them ran a line of text the width of the figure and pushed the
        # axes out of the layout.
        ms = sorted(set(sub.m.astype(int)))
        axA.set_ylabel(f"{SOURCE_LABEL[src]}\n" + r"$\hat p^\star \cdot m / \log m$",
                       fontsize=10.5)
        # Inside the axes, not a right-aligned title: on the first row that
        # collides with the figure's own title.
        axA.text(0.985, 0.03, f"{len(ms)} sizes swept, {ms[0]:,}-{ms[-1]:,}",
                 transform=axA.transAxes, ha="right", va="bottom",
                 fontsize=8.5, color="#6b7280")
        axA.add_artist(axA.legend(loc="upper left", fontsize=9, framealpha=0.95))
        if legend_m:
            axA.legend(handles=[Line2D([], [], ls="none", marker="o", ms=7,
                                       color=lut[v], label=f"m={v:,}")
                                for v in legend_m],
                       loc="lower right", fontsize=8.5, framealpha=0.95,
                       ncol=2 if len(legend_m) > 4 else 1)


    for ax in axes.ravel():
        ax.grid(True, which="both", alpha=0.3)
    # Each row is scaled to its own eta, not to the widest row: L_sym cuts every
    # tree near eta=1.5 and never passes 3.3, so a shared axis reaching the pool's
    # eta=16 squeezes that row into a corner and hides the spread being fitted.
    # y stays shared, which is what keeps the rows comparable in p*.
    # Nothing is shared between rows. A shared axis makes a row's own range
    # invisible, and it is what hid the L_sym row in a corner of the pool's.
    for ax, (src, (sub, _)) in zip(axes[:, 0], fits.items()):
        xr = 1.0 + sub.eta.to_numpy(float)
        yr = sub.p_star.to_numpy() * _scaled(sub)
        trees = TREES.get(src)
        if trees is not None and len(trees):
            xr = np.concatenate([xr, 1.0 + trees.eta.to_numpy(float)])
            yr = np.concatenate([yr, trees.p_star.to_numpy()
                                 * (trees.m.to_numpy() / np.log(trees.m.to_numpy()))])
        ax.set_xlim(xr.min() * 0.92, xr.max() * 1.10)
        ax.set_ylim(yr.min() * 0.45, yr.max() * 2.2)
        # Ticked and labelled in eta, though the coordinate is 1+eta: the power
        # law needs the shift, but an axis reading "17" for a tree at eta=16 is
        # a trap for whoever reads the figure. Only the ticks this row's range
        # actually contains, so a narrow row is not labelled for a wide one.
        lo, hi = ax.get_xlim()
        inside = [e for e in ETA_TICKS if lo <= 1 + e <= hi]
        if len(inside) < 3:
            inside = sorted({round(v - 1, 1)
                             for v in np.geomspace(lo, hi, 4)})
        ax.xaxis.set_major_locator(FixedLocator([1 + e for e in inside]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v - 1:g}"))
    axes[0, 0].set_title("(a)  size divided out: the slope is the exponent",
                         fontsize=10.5)
    for ax in axes[:, 0]:
        # Ticks read eta; the label names the coordinate they sit on, because the
        # power law is in 1+eta and a reader fitting a slope by eye off the axis
        # needs to know which of the two the spacing belongs to.
        ax.set_xlabel(r"clan imbalance $\eta$   (axis is $1+\eta$)", fontsize=10.5)

    return fig


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=IN.parent)
    ap.add_argument("--threshold", type=float, default=THRESHOLD)
    ap.add_argument("--sailfish-L", type=int, default=1000,
                    help="alignment length of the Yule row (one L per row)")
    args = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")

    try:
        tab, a_fit, spread, n = load_table(args.threshold, args.sailfish_L)
    except (FileNotFoundError, ValueError) as exc:
        print(exc)
        return 1

    print(f"{n} measured cells   fitted exponent {a_fit:.2f}   "
          f"constants span {spread:.2f}x   grid built at {EXPONENT:g}")
    for src, (sub, a_src) in source_fits(tab).items():
        print(f"  {src:13s} {len(sub):3d} cells  exponent {a_src:.2f}  "
              f"left over {collapse_spread(sub, EXPONENT):.1f}x at {EXPONENT:g}, "
              f"{collapse_spread(sub, a_src):.1f}x at own")

    fig = draw(tab, a_fit)
    out = args.out / "exponent_collapse.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"wrote {out}")
    return 0


def _m_for_eta1(r: float) -> float:
    """The size at which eta=1 sits on target ``r`` under the grid's exponent."""
    from analysis.utils.r_grid import m_for
    return m_for(r, 1.0, EXPONENT)


if __name__ == "__main__":
    raise SystemExit(main())
