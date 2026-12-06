# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Reporting results

After running something, report the **finding**, not the deliverable.

- The first line says what is now true, never what was built or which file holds it.
- One fact per line, ≤6 lines. Bare numbers inline (`drops 2x to 7x`); no `file:line`
  trail, no "measured over N cells via X".
- No list of changed files and no links to them unless asked.
- Anything still running gets one short line at the end.

A sweep's output is a number about the problem. The script that produced it is not the
result, and an inventory of paths buries the number inside the proof of it.

## Repository layout (two distinct projects in one repo)

This repo contains two related but separate codebases. Don't mix imports between them.

1. **`spectraltree/`** — installable Python package (`pip install -e .`) implementing phylogenetic tree reconstruction methods (STDR, SNJ, NJ, RAxML wrapper, etc.). Stable, paper-backing code. Tests live in `tests/`.
2. **`sub_sampled_fielder_vec/`** — active research framework for analyzing Fiedler-vector quality under matrix sub-sampling. **Not pip-installed**; scripts add the package root to `sys.path` and import as `from src.<module> ...`. This is where most current development happens.

## Common commands

### `spectraltree` package
```bash
pip install -e .                              # install once
python -m unittest discover                   # run full test suite
python -m unittest tests.test_snj             # run a single module
python -m unittest tests.test_snj.TestSNJ.test_xxx   # run a single test
python setup.py build_sphinx                  # build docs (output in docs/_build/html)
```
Some third-party method tests (Forrest, RG, RAxML) are flaky — they should PASS or FAIL but never ERROR. RAxML and Octave-based tests need external binaries (`octave` via `conda install -c conda-forge octave`).

### `sub_sampled_fielder_vec` experiments
```bash
cd sub_sampled_fielder_vec
python scripts/interactive_run.py             # menu-driven launcher (recommended)
python scripts/run_experiment.py              # edit SWEEP_CONFIG dict at top, then run
```
Both branches of `interactive_run.py` — real FASTA datasets and simulated trees — run the
**same** experiment since 2026-09-16: screen (eta + validity per operator) → gate → per-tree
p-sweep → one run directory, aggregated as a median over trees. It is one code path,
`src/runners/experiment_run.py`, and the two data sources differ only in a `Source`'s
loader (`RealLoader` / `GeneratedLoader`). `scripts/run_sweep.py` is the non-interactive
twin and takes `--dataset-rule` (`both`, `valid_L`, `valid_Lsym`, `valid_B`, `any`, `all`)
plus `--dry-run` to see the selection without starting anything.

**Simulating a dataset (Sailfish, 2026-10-25).** A third way to get trees, beside the
downloaded FASTA sets and the in-process `GeneratedLoader`:

```bash
python scripts/generate_dataset.py --n-taxa 1000 --n-trees 10 --dry-run   # cost, no write
python scripts/generate_dataset.py --n-taxa 1000 --n-trees 10             # generate + check
python scripts/generate_dataset.py --check --name sailfish_yule_n1000_L1000_g1x4
```

IQ-TREE random (Yule–Harding) trees with `-rlen 0.001 0.1 0.5`, then
[Sailfish/msasim](https://github.com/elyawy/Sailfish-backend) for JC + Γ(4) alignments —
the lab's cluster recipe (`~/Downloads/create_{trees,msa}_10k.sh`, `README_shared.md`),
run locally. Needs `pip install msasim` and `brew install iqtree3`. Core is
`src/models/sailfish_sim.py`; the CLI is `scripts/generate_dataset.py`.

It writes `data/tree_sets/<name>/{fasta,newick}` + `manifest.json`, and **that is the whole
integration** — `list_datasets()` claims any dir with those two subdirectories, so
`RealLoader`, the screen, the gate, the η buckets and the p-sweep all run unchanged. No new
`Source` type, no menu branch. The dataset name carries the parameters
(`sailfish_yule_n{m}_L{L}_g{alpha}x{cats}`) so two generations cannot share a screen cache.

What this adds that nothing else here has: **Γ rate heterogeneity across sites**
(`sequence_models.py` registers no `+G`) and **IQ-TREE's topology/branch-length model**
(none of the four builders in `generated_trees.py` is Yule–Harding). `--root-seq-size` is
the alignment length L, and it is a CLI argument, so L is sweepable.

**Indels are off and that is load-bearing.** `JC_similarity_matrix` takes k from the data
(`spectraltree/similarities.py:39`), so one gap character makes k=5: the JC correction is
then wrong and gap-vs-base scores as a substitution. With `insertion_rate = deletion_rate
= 0` msasim takes an explicit no-indel path and every sequence is exactly `root_seq_size`
long over {A,C,G,T}. `--indels` exists but refuses without `--i-know-about-k5`.

⚠️ **This already bites the existing data.** `data/tree_sets/1000 taxa` is **88.3% gap**
(1000×8675, k=5 confirmed through `charmatrix2array`), while `6000 taxa` is pure ACGT — so
the two datasets the pipeline compares are not measuring the same quantity. Unresolved;
nothing here changes it.

**`--fill-buckets` rejection-samples to the η targets** instead of drawing blind, which is
what you usually want: the sweep only reports η ∈ {1, 5, 10, 15}, so a blind run pays the
O(m³) screen for trees `select_ids` then discards (49 of 69 valid trees unbucketed at
m=6000). The loop is generate → screen → bucket? → valid split? → keep or delete and
advance the seed (`src/runners/sailfish_pool.py`), the sibling of
`scripts/build_eta_pool.py` for the file-based source.

```bash
python scripts/generate_dataset.py --n-taxa 1000 --fill-buckets --calibrate 200  # hit rate
python scripts/generate_dataset.py --n-taxa 1000 --fill-buckets --workers 6      # fill
```

**Acceptance runs the SCREEN's η, not the pool's, and that is the whole correctness
argument.** `build_eta_pool.py` accepts on `estimate_features_from_M` (the sign rule alone),
while the screen scores both cut rules and keeps the more balanced (`operators.choose_cut`,
`rule_policy="best"`). A tree admitted on sign-η can be re-scored under k-means into a
different bucket or out of every bucket, and the sampling would be silently pointless. So
the loop calls `operator_screen.screen_one` and `eta_buckets.bucket_of` — the same functions
`select_ids` uses — and **writes the row it gets into the screen cache**, so an accepted tree
is never screened twice. `run_sweep --stage sweep` then goes straight to sweeping. Measured:
10 screened → 10 bucketed, `no bucket` = 0.

**Always `--calibrate` before a long fill.** Measured at m=1000 over 200 attempts: η_S median
19.8 (the mass sits *above* every target), 40% of splits valid, 7% accepted overall — η01 was
inside its window 3 times and valid 0 times, η05 2.0%, η10 3.5%, η15 1.5%. The report
separates "window never reached" (widen `--eta-tol`) from "reached, never valid" (more
attempts); they call for opposite actions. Filling 3/3/2/2 took 335 attempts and 56 s at
m=1000 with 6 workers; the same at m=10000 is ~100 s/attempt, so calibrate first.

Accepted trees are named `eta05_003` so `ls` answers which bucket a tree is in, the dataset
name gains `_buckets` (a conditioned population must never share a screen cache with an
i.i.d. one), and `manifest.json` carries a `fill` block with the targets, caps, cumulative
attempts, acceptance rate and `last_seed`. Re-running the same command **resumes** from that
seed — raising `--per-bucket` tops the buckets up without re-drawing anything.

The launcher reaches all of this: `interactive_run.py` → "simulate a dataset" asks the size,
offers the calibration, fills, then hands over to the dataset list. That list now labels
every entry `downloaded` / `simulated` / `simulated, eta-filled` with its bucket counts — it
used to present a simulator's output under the heading "real data — FASTA alignments with
their true trees", which is the one thing a reader must not believe.

**Running a fill on the cluster.** The loop is built to survive one, and the three things
that make it so were each a measured bug first:

- **SIGTERM** (what SLURM sends at the time limit) is caught and unwound like Ctrl+C, so the
  final checkpoint and the staging cleanup still run.
- **The manifest is written on every accept**, not at the end. It is the only record of
  which seeds were tried; leaving it to the end meant a killed job resumed by re-drawing
  every tree it had already rejected.
- **Output is flushed per line.** Python block-buffers stdout when it is not a TTY — exactly
  the `nohup … > run.log` case. Measured before the fix: a run killed after accepting 18
  trees had *zero* progress lines in its log.

So a job that hits its time limit is resumed by **re-submitting the same script**; nothing
is recomputed. `brew install iqtree3` is Mac-only — on a cluster use `module load iqtree`
or a conda env and pass `--iqtree-bin`. Set `--workers` to `--cpus-per-task`; the loop pins
BLAS to one thread per worker so they do not oversubscribe.

```bash
#SBATCH --cpus-per-task=8 --mem=16G --time=12:00:00
python scripts/generate_dataset.py --n-taxa 6000 --fill-buckets \
    --workers 8 --iqtree-bin iqtree2 --max-attempts 5000 > fill.log 2>&1
```

**One attempt does not build the distance matrix.** Only the griffing arm `B` reads `D`
(`operators.Operator.vector`); `S` and `Lsym` never touch it, and it is a second O(m²L) pass
— measured **54% of the load at m=1000, 58% at m=2000**. `RealLoader(…, need_distance=False)`
skips it, which made an S-only attempt 33% faster at m=1000 and 47% at m=2000 with
bit-identical η. The default is still `True`, so the three-operator benchmark is unchanged;
`operators.needs_distance()` decides per run, and it lives beside the operator table because
all three callers ask it.

**The screen and the sweep take that saving too** (`experiment_run.loader_for`, 2026-11-25).
Both used to build `D` and then ignore it on every Fiedler-only run — which is every run
since the sweep went S-only. One helper trims the source's loader when no selected operator
reads `D`: measured **49% off a load at m=2000, 48% at m=4000**, with the screen row and all
56 sweep columns bit-identical (`sigma2_*` moves ~1e-7 either way, from the global-RNG
`TruncatedSVD` noted below). A loader without the switch is returned untouched.

Generation is free (~0.2 s/tree at m=10000, 10 MB of FASTA); **reading** it is the cost, so
`--dry-run` reports disk and the downstream screening estimate rather than its own runtime.
`-r` is undocumented in IQ-TREE 3's `-h` but still generates a Yule–Harding tree (verified
on 3.1.4); AliSim's `-t RANDOM{...}` would insist on simulating an alignment too. For sizes
this Mac cannot carry, the SLURM route in `README_shared.md` is still the way.

A sweep reads **the similarity arm L(S) alone** (`experiment_run.DEFAULT_OPERATORS`,
2026-10-14 — the distance route is no longer run), and the default gate is
**`valid_L`**, not `both` (`DEFAULT_GATE`): gating on B's validity while never sweeping B
throws away trees that are fine for L. `gate_operators("valid_L")` is `("S",)`, so the η
cap and the η buckets both weigh S without anything else being said. L_sym and B stay in
`ALL_OPERATORS` — the screen still records their validity and η (B's eigensolve is ~3% of a
tree, `GRIFFING_COST_SHARE`), every screen cache keeps its meaning, the
`valid_Lsym`/`valid_B`/`both` gates keep working, and `--operators S,Lsym,B` still sweeps
all three.

**η buckets decide which trees are swept at all** (`src/runners/eta_buckets.py`,
2026-10-14). The paper reports at η ∈ {1, 5, 10, 15}; a run that sweeps the whole valid
population pays in full for trees that never reach a figure. Selection is now three filters
in `select_ids` — `screened → [gate] → [η ≤ max_eta] → [per-bucket cap] → swept` — and the
third one is where the time goes: each tree joins the nearest target within `eta_tol`
(default 1.0), at most `per_bucket` per target (default 10/10/3/3, from
`eta_pool_sweep.ETA_SAMPLE_CAP`), and **anything matching no target is dropped**. Membership
is `eta_pool_cache.closest_target`, reused unchanged — the same rule the η pool's rejection
sampler accepts by, so the windows are disjoint *with gaps* rather than a partition of the η
axis. `--no-buckets` restores the old behaviour. Because the bucket windows are far tighter
than `MAX_ETA=20`, the η cap is subsumed when buckets are on and is kept only so turning
them off restores what it meant.

**The occupancy panel is the feature, not decoration.** Measured on the screen caches, at
tol=1 on `eta_S`:

| source | screened | valid for S | η01 | η05 | η10 | η15 | unbucketed |
|---|---|---|---|---|---|---|---|
| 1000 taxa | 66 | 32 | 0 | 1 | 0 | 3 | 28 |
| 6000 taxa | 100 | 69 | 6 | 6 | 4 | 4 | 49 |

`eta_S` has median 24.6 (m=1000) and 17.8 (m=6000) — the mass sits *above* the largest
target, so ±1 keeps 12–29% of the valid trees. At m=6000 that is 18 swept instead of 38
(9 h instead of 19 h); at m=1000 it is a four-tree run with two empty buckets. So the panel
(`eta_buckets.panel_lines`, drawn by the menu prompt *and* by `--dry-run`, from the same
numbers via `experiment_run.bucket_panel`) shows four **tree counts** per bucket —
`matched` (screened trees within the tolerance), `using` (how many of those the cap lets
this run take), `done` (already swept on this p-grid, so reused) and `to run` — plus a
`no bucket` row for the trees too far from every target,
which is the saving. The bar beside each row is one cell per tree and as long as that
bucket's cap, so its composition replaces what text flags used to say: `█` swept, `░`
this run computes, `·` capacity no tree filled. A bucket that cannot fill ends in `·`,
which is the fact a "short" tag carried, without a word. **This panel is the launcher's
status table, and it is the first thing a run shows** — drawn in `_run` straight after
the source is picked, before the stage menu and the configuration. The generated branch
starts from `generated_prompts.baseline_plan()` (per-model defaults assembled from
`MODEL_PROPS` + the pool's own `POOL_*` constants) and prints one line describing it, so
**nothing at all is asked before the status**: the six-step dialogue is the third entry
on the `Run:` menu ("change the data settings"), reached through `_run`'s `reconfigure`
callback. Changing settings is something you do after seeing the defaults do not suit,
not before. Reaching the table went from ten prompts to zero on the generated branch,
and one (the dataset pick) on the real one. The old framed screening table (per-operator columns plus eight lines of
legend, 19 lines for two sources) is one line per source now, and the config summary
carries only the knobs that vary — status + config + panel went from ~48 lines to 26.
"Use eta pooling?" defaults to **yes**: the buckets are what a run selects on, and a pool
built to those targets is the only way a generated run fills them. Neither the window nor the cap is a column: both are constant down
their column, so they are stated once in the header; a per-row copy of a constant reads
as data and invites arithmetic across the row. **`using` is not that** and was added
2026-11-04: without it the row mixed two populations — `matched` counted every tree in
the window while `done`/`to run` counted only what survived the cap — so a bucket reading
`10 matched, 3 done, 0 to run` looked like seven trees had vanished. They were capped
away. The row now reads `matched >= using == done + to run` throughout, and the
multi-dataset table prints `min(matched, cap)/cap` for the same reason: it used to print
`10/3`, which reads as an overflow rather than as a cap. `done` comes from
`already_swept`, which asks `load_tree_sweep` whether a cached tree is genuinely reusable
rather than globbing `*.npz` — at 1000 taxa two η15 trees had a cache file and one was
reusable, so a glob would have promised half the work that remained. `PlanRow.hours` is
net of `done` for the same reason.

**The panel draws on EVERY run** — real or generated, screening or sweep — before the
"Edit this configuration?" confirm, not only inside the edit branch — its job is to show the tree count before it is agreed to, and the default
caps keep a minority of the valid trees, so hiding it behind an opt-in edit is how a
four-tree run gets launched in the belief it was thirty. On a screening run it selects nothing (a screen screens every tree) and instead reports
how full the buckets are, with an `unscreened` row for the trees whose eta is not known
yet — a bucket is a MEASURED eta, so it cannot be guessed before the screen. `default_gate`
likewise starts
from `DEFAULT_GATE` rather than the strictest gate that selects anything: "strictest"
stopped being right when the sweep went S-only, because `both` filters on B, an operator
the run never sweeps. Menu and command line now pick the same gate on the same data.

The tolerance is promptable — widening to ±2 fills every bucket at m=6000.
Bucketing is **the same code for real and generated** — one filter in `select_ids`,
source-agnostic. What the eta pool changes is not the mechanism but what the buckets are
expected to hold, and what you can do about an empty one: for generated trees you can
simulate more (Step 6 of the generated menu, `build_eta_pool`), while a real dataset is
finite, so the only lever is the tolerance. A run pooled to targets therefore selects on
the terms it was *built* on — `run_generated_menu` passes the plan's `etas`/`per_cell`
through as the sweep's `eta_targets`/`per_bucket`. Without that, a pool built at 10 per
cell was cut to the paper's 10/10/3/3 and silently dropped 14 of its 40 trees.

**Generated pooled sources do not have this problem**: the pool is rejection-sampled *to*
the targets, and the screened `eta_S` lands in the intended bin every time (measured: 12/12,
zero unbucketed). The asymmetry is the data, not the code.

The run directory records it: `eta_buckets.png` beside `curves.csv`, a `bucket` column in
`screening.csv`, and `summary.json` carrying the bucket config plus per-bucket got-vs-want so
a summary cannot imply four even buckets where the data has two empty ones. Check occupancy
for any dataset and tolerance, without launching a run, with
`python scripts/check_eta_buckets.py --tol 1 2 3`.

The p-grid is swept **middle-out with a two-sided early stop** (`--early-stop N`, default 2;
`--no-early-stop` measures every p). Seed the middle p, walk both ways one step at a time,
and stop each end once the curve has settled — NMI == 1.0 twice above, NMI <= 0.10 twice
below — extrapolating the rest. **Both endpoints are always measured**: `p_min` anchors
the floor the grid exists to show, and `p_max` is anchored because at p=1 the sampler is
the identity but the B arm's ARPACK solve still lands ~1e-4 from 1.0 — measuring it is
what makes a `--no-early-stop` run and an early-stopped one agree *exactly* rather than
to solver tolerance. (`traversal="ascending"` is the one exception: it fills through
`p_max`, because the 503 migrated eta-pool entries were produced that way.)

Both inner sweeps seed from the p INDEX, so the traversal is bit-exact on every point it still computes, and `p̂*` is unchanged at any threshold <= 1.0.
Measured 21.7% of grid points skipped across the cached trees, but only 0.3% of the DENSE
ones (p > 0.1, where `FiedlerVectorComputer` switches to `eigh`) — the saving is real in
point count and small in wall time; dropping L_sym is the larger lever. Verify with
`python scripts/check_early_stop.py`.

`scripts/run_benchmark.py` (the operator-comparison benchmark, real *and* generated
trees) runs the same sweep through `benchmark_workers.py` and takes the same knob via
`BenchmarkConfig.early_stop`, default 2. Its key is `BenchmarkConfig.sweep_meta()`, which
emits `early_stop` only when non-zero: an output directory written before the early stop
existed still resumes at 0, and `check_meta` refuses to merge an extrapolated run into a
fully measured directory. It keeps all three operators and
`rule_policy="kmeans"`/`aggregation="per_rep"` — those are like-for-like with Figs 2/4 and
are not the sweep default.

**The sweep parallelises across trees** (`operator_sweep.run_sweep(workers=...)`,
2026-11-03). It used to loop trees serially — `--workers` fed the screen only — so a
50-core node sat 98% idle through the job's dominant cost. Trees are independent
(`seed_for` keys the RNG on the tree's own number, each tree writes its own cache file),
so the curves do not depend on ordering or worker count; BLAS is pinned to one thread per
worker, since oversubscribing the eigensolve costs more than the parallelism gains. At
m=8000 with 40 trees this turns ~47 h into ~1.2 h. Memory is the limit, not cores: ~2 GB
per concurrent tree at m=8000.

Verified by running the same dataset at `--workers 1` and `--workers 6` and comparing
every cached array: **every metric the paper scores is exactly equal** — nmi, ari,
agreement, dot, sign_agreement, eta, split, measured. What did *not* match were the
`extra_metrics` diagnostics, and chasing that found a **pre-existing** reproducibility
hole: `metrics.top_singular_value` called `eigsh` with no `v0`, so ARPACK started from a
vector drawn from numpy's GLOBAL RNG and the result moved in its last digits with call
order (measured spread 3e-11, up to 5e-6 through `sigma2`). `v0` is pinned now.
A second source remains and is **not** fixed, because it is in paper-backing code:
`spectraltree/spectral_tree_reconstruction.py:76` builds `SVD2_OBJ = TruncatedSVD(...)`
with no `random_state`, so the randomized SVD behind `sigma2_of_partition` also draws from
the global RNG. It affects `sigma2_*` and `rank_op_sub_std` only — never a paper metric.

**The size series ships as a cluster job** (`sub_sampled_fielder_vec/cluster/`,
2026-11-03): `sailfish_sizes.sbatch` is a SLURM array with one task per taxon count
(1000/2000/4000/6000/8000), each filling 10 trees per eta bucket, then screening, then
sweeping. **Everything is configured by one file, `cluster/series.json`** — sizes, buckets,
alignment length, p-grid, workers, **operators and gate** — read by `scripts/run_series.py`,
which is also the no-SLURM entry point (`--only 8000`, `--dry-run`). `operators` and `gate`
drive BOTH halves since 2026-11-25: the fill screens every operator listed and accepts on the
gate's arm, so `["S", "Lsym"]` with `valid_L` writes both verdicts at fill time while still
selecting the η_S buckets the figures are stated in, and the sweep then reads both arms. They
used to reach the sweep alone, which is how a run meant to carry L_sym filled a pool that had
never heard of it. `generate_dataset.py --operators` is the same knob for a hand-run fill.
η_Lsym is NOT interchangeable with η_S: measured over 830 screened trees its median is 1.5 at
every size and it never exceeded ~6, so a pool conditioned on `valid_Lsym` fills η01 and η05
and can never fill η10 or η15. One file because the job has two halves
that used to be configured differently: the simulation took CLI flags while the sweep took
a `config.json`, which is how a series gets launched with the caps you meant and the p-grid
you did not. **One invocation writes ONE run directory**, holding every size it ran, with the dataset
as the first column of every CSV (`execute` has always taken a list of sources; the series
driver called it once per size, scattering one experiment over five timestamps). The array
runs one size per task and a task is its own process, so it still leaves one directory per
size -- `run_series.py --gather` sweeps nothing, finds every tree cached and exports them
all into a single directory in seconds. One task per size because they
are independent and unequal — extrapolated from measured attempt costs (0.57 s at
m=1000, 1.08 s at m=2000, 3.48 s at m=4000) and the measured ~30 min/tree sweep at
m=6000, the total is **~74 h of sweep with 90% of it in m=6000 and m=8000**, while m=1000
finishes in minutes. The fill parallelises across cores; the sweep does not, so more cores
do not shorten it. Every stage resumes, so a killed task is fixed by resubmitting the
identical command. `cluster/README.md` carries the per-size table and the install.

**Birth-death topologies come from AliSim, and the call SEGFAULTS by design**
(`sailfish_sim._make_bd_tree`, `cluster/series_bd.json`, 2026-12-06). `-r` builds
Yule-Harding trees and nothing else, so `tree_model="bd"` goes through
`--alisim -t "RANDOM{bd{birth/death},n}"`, which insists on simulating an alignment after
writing the tree — and on IQ-TREE 3.1.4 that stage segfaults (measured on macOS for `bd`
and for `yh` alike, so it is the alignment stage, not the model). The tree is already
complete when it happens: 30-leaf trees parse, `-rlen` is honoured (min 0.0016, mean 0.105,
max 0.4993 at `-rlen 0.001 0.1 0.5`) and the same seed gives the same tree. So the exit
code cannot be the test — `_leaf_count` is, and the alignment msasim will replace is
deleted. The default path (`-r`) is untouched.

The dataset name carries the model (`sailfish_bd0.1-0.05_n1000_L10000_g1x4_buckets`), so a
birth-death population never shares a screen cache with a Yule one — and nothing is pooled
under that name yet, so every tree is drawn from scratch. `--calibrate` before the job.

**Kingman without IQ-TREE is the same series, another source**
(`cluster/series_kingman.json`, 2026-11-26). `"source": "generated"` builds the trees in
process from `src/models/tree_models.py` instead of calling IQ-TREE and msasim: the η pool
supplies them, `resolve_pool_ids` reuses every sample on disk and builds only the short
cells, and everything after that — screen, gate, buckets, sweep, export — is the same code
on the same terms. Pooled at 10/cell today: m=1000/2000/4000 (m=6000 short 14 samples,
m=8000 short 36).

The same pass fixed what would have made it pointless: the generated source's cache slug
hashed the plan's whole `models`/`n_values` lists, so the m=1000 cell of a five-size series
got a DIFFERENT slug (`#ed25d7`) from a run of m=1000 alone (`#c987ce`) — the 40 trees
already swept there would have been recomputed and the cache fragmented by how many sizes
a run happened to ask for. The fingerprint is per cell now, which is what it always meant:
the cell's own model and size are already in the readable part of the name.

**What a pool was CONDITIONED on is part of the dataset name** (`SailfishSpec.bucket_arm`,
2026-12-06). Trees accepted on L(S)'s η and trees accepted on L_sym's η are two different
populations, and refilling one dataset under the other gate mixes them with nothing in the
name to say so — measured: an m=80 set filled under `valid_L` and re-run under
`valid_Lsym` reported its buckets full and then selected none of them. A pool gated on
L_sym is `..._bucketsLsym`; `None`/`"S"` keeps the plain `_buckets` every dataset on disk
carries.

**η from L_sym is small, and that is why the set gates on it.** Measured over 268
valid-L_sym trees (8 sizes): deciles 1.11 / 1.25 / **1.53** / 2.01 / 2.89, p99 4.39, max
6.94 — against 20–50 for η from L(S). At targets {1,3,5,7,10} ±1 that is 199 / 63 / 5 / 1
/ **0** trees, so η1 and η3 fill, η5 is rare and η7/η10 exhaust `max_attempts`; the
targets are kept anyway (author's call) and the empty buckets are dropped from the figure
rather than padded. The only five-target set where every bucket can hold 10 is
{1, 1.5, 2, 2.5, 3.5} at tol 0.25 (67 / 106 / 46 / 15 / 10), which is what fractional
targets exist for.

**The cluster set is one config per tree model** (2026-12-06): `series_yule`,
`series_bd` (IQ-TREE draws the tree) and `series_kingman` (we draw it) differ in the tree
model and in nothing else — same p-grid, both Laplacian
arms, `valid_Lsym`, and **η ∈ {1, 3, 5, 7, 10} at 10 trees each**, which is NOT the code's
default {1, 5, 10, 15} / 10,10,3,3: the targets live in the config, so the defaults are
left as the paper's. η3 and η7 are new cells everywhere and the η_S mass sits well above
them, so the fill is the front-loaded cost — `--calibrate` one size first.
`cluster/series.sbatch <config>` runs any of them as one job, one run directory.

**One loop draws every tree now** (`sailfish_sim.INSILICO_MODELS`, 2026-12-06). The
generated route used to read the η pool, whose sampler accepts on the L(S) sign rule — so
a run gated on L_sym drew trees by one η and selected them by another, and its high
buckets could never fill however long it ran. The pool is out of the path: `tree_model` may
now name one of our own builders (`kingman`, …), `make_tree` draws it, the SAME msasim
JC+Γ(4) alignment follows, and `sailfish_pool`'s loop screens every requested operator and
keeps the tree only if the GATE's arm puts it in a bucket. Branch lengths are multiplied by
`mutation_rate` on the way out, because a coalescent tree's lengths are in coalescent units
and msasim reads substitutions per site (mean 0.0067 at mu=0.1, against 0.1 for `-rlen`).
Accepted trees are kept as files, which is what makes a rejection-sampled tree reproducible
at all — dendropy's draws use their own global RNG.

**The birth-death config is ULTRAMETRIC, and that took a third implementation**
(`tree_model="bd_ultra"`, 2026-12-06). dendropy's sampler asked for `num_extant_tips` with
`is_retain_extinct_tips=False` gives exactly m LIVE taxa, all contemporaneous — measured
root-to-leaf spread 3e-15 at every death rate — and takes `rng=`, so unlike the Kingman
draw it does not ride the global RNG. The two routes it replaces are both still there and
both wrong for this: `spectraltree.unrooted_birth_death_tree` asks for `num_total_tips`,
which counts the EXTINCT lineages, so a death rate loses taxa (measured 45, 63 and 72 of
120 at death 0.25 — caught by the leaf-count guard, which names the cause); IQ-TREE's
AliSim birth-death (`tree_model="bd"`) has an exact count but takes its lengths from
`-rlen`, so it is not ultrametric.

`tree_height` pins root-to-tip divergence on an ultrametric tree and is refused on any
other. It has to be pinned: a birth-death tree's height moves with the death rate (5.73 /
6.62 / 10.53 at b=0.5 and d=0 / 0.25 / 0.4) and `× mutation_rate` alone lands at 1.81,
past JC saturation. 0.2 is where the Kingman config sits (measured 0.12–0.21), so the two
are comparable in divergence. The scale is in the dataset name either way — `_h0.2` or
`_mu0.1`.

**A run is replayable from its own `config.json`** (2026-10-29). Every run already
wrote that file before starting, so `--config` reads back what it wrote rather than
inventing a second format:

```bash
python scripts/run_sweep.py --dataset <name> --stage sweep --save-config run.json
python scripts/run_sweep.py --config run.json                    # no prompts
python scripts/run_sweep.py --config run.json --workers 16       # flags still win
python scripts/run_sweep.py --config results/real_data/runs/<ts>/config.json
```

Flags typed alongside `--config` override the file (tracked by inspecting `sys.argv`, so
a default never silently beats a saved value) — one file runs on any node with `--workers`
matched to it. The last form replays **any past run** straight from its directory. The
menu offers to write one after "Not running here", which is the shape an sbatch script
wants: diffable, editable, and not a 200-character command line.

**The sweep's progress is the occupancy panel, filling in**
(`operator_sweep.SweepProgress`, rebuilt 2026-11-04). Not a new picture: it draws
`eta_buckets.panel_lines` — the same table the run already showed before it started —
with `done` growing as trees finish, so cells cross from `░` to `█` and TOTAL counts
down. The first version here invented a five-level NMI shading that reused `█`, `░` and
`·` with *different* meanings from the panel's own legend; two vocabularies for the same
glyphs in one run is a defect, not a richer display.

The arm it shades is the run's FIRST, not the constant `"L"`, and the key it reads a
finished tree's curve by is `nmi_<arm>_vs_fullmatrix`. Both were wrong: the key had the arm
and the reference the other way round, so it never matched a column and **every parallel
sweep — the cluster default — handed the panel no curve at all**, drawing cells that never
filled, while the serial path (which calls back per p) filled correctly.

It repaints to **`sys.__stdout__`**, not `sys.stdout`: a run replaces the latter with a
`Tee` into `run.log`, so repainting there fills the log with escape codes, while testing
it for `isatty` reports "not a terminal" and the panel never draws at all. Writing to the
real terminal gives the live panel on screen and leaves `run.log` plain (verified: zero
escape bytes). Per-tree lines still reach `experiment.log` through `log_info`.

The per-(tree, p) `BOOTSTRAP_SWEEP` line is no longer `force=True` — 161 of them on an
8-tree run buried the display. It still reaches **`experiment.log`** in full, including
every `EXTRAPOLATED` marker, and `--display-mode debug` still prints it to the terminal.
`run.log` is the tee of what you saw; `experiment.log` is the detail.

**The fill contract is load-bearing** (`p_sweep_inner.MiddleOut`): an extrapolated p carries
only what its side's rule supports — nmi/ari/agreement and, on the high side, the reference
partition — and NaN for `dot`, `sign_agreement` and every S-side diagnostic, none of which
follow from a settled partition. `run_export._stats` drops NaN and reports `n`, so
`curves.csv` says which rows were measured; `per_tree.csv` carries `measured_{arm}` per p and
the run log marks those lines `EXTRAPOLATED`. `measured_{arm}` is an **additive** column, not
in `operator_sweep.META_KEYS`, so no cached tree was invalidated. `early_stop` IS in the
stored meta but compared under a partial order: a tree swept with a smaller (or no) stop
holds strictly more measurement and is reused; a run that asked for measurement is never
handed an extrapolated tail.

**The ARM is the other half of that key** (2026-11-25). The operator list is deliberately out
of `META_KEYS`, and a missing column reads as NaN rather than as a miss — so `--operators
Lsym` over a finished L cache reported every tree cached and exported NaN. A cached tree now
records the `arms` it holds (inferred from the columns for older files), `load_tree_sweep`
takes `require=` and misses on an arm the tree never swept, and `_save_tree_sweep` MERGES
arm-suffixed columns instead of replacing the file — sweeping L_sym into a directory holding
L used to delete L. The merged `early_stop` is the max of the two, since a file is only as
measured as its weakest arm. So both arms live in one file per tree and each is computed
once. The panel's `done` column follows the same rule, so a two-arm run shows the L-only
trees as work rather than as finished.

**Ctrl+C during a screen exits immediately and keeps what finished.** `run_screen`
installs its own SIGINT handler for the life of the pool: it saves the rows, prints the
count, kills the workers and calls `os._exit(130)`. Raising `KeyboardInterrupt` there
cannot be made reliable — the interpreter's exit runs
`concurrent.futures.process._python_exit`, which joins the executor's manager thread, and
that thread will not finish while multiprocessing's non-daemon queue feeder is blocked
writing to workers that are gone (confirmed by SIGUSR1 stack dump: main thread in
`_python_exit -> join -> _wait_for_tstate_lock`, feeder in `queues.py:_feed`). Cancelling
futures, killing the workers and bounding the queued jobs each helped and none fixed it.
The screen cache is resumable by design, so the only cost is that an interrupted screen
writes no run directory; re-running exports it from the same cache. Jobs are also
submitted a few at a time rather than all at once, which is what keeps the feeder from
backing up in the first place.

Results land in `results/real_data/runs/<timestamp>-<name>/` (config, summary, screening.csv,
per_tree.csv, curves.csv, recovery_curve.png, logs), with resumable state in
`results/real_data/_cache/<source>/`.

The pre-2026-09 single-tree flow — ONE simulated tree per `(n_taxa, seq_len)`, spread from
bootstrap replicates, results under `results/<tree_model>/<sampling>/<timestamp>-<run_name>/n{taxa}_L{seq_len}/` —
is off the menu but still reachable via `scripts/run_experiment.py` and
`interactive_run.single_tree_menu()`. It remains the only path producing the per-p
coherence / spectral-gap / dk_ratio / IPR diagnostics, middle-out and guardrails. Matrix
caches live in `sub_sampled_fielder_vec/src/cache/` (gitignored, keyed by
`(n_taxa, seq_len, mu, tree_model, seq_model)`).

There is no test suite for `sub_sampled_fielder_vec/` — see `tests/README.md` for why (a bare
`test*.py` in `.gitignore` made any test file uncommittable; now negated for that dir). Validate
changes with:

```bash
python -m src.cache_io                        # cache key/sentinel smoke checks
python scripts/check_early_stop.py            # early-stop assumptions + traversal coverage
python scripts/check_eta_buckets.py           # bucket occupancy per dataset + cap invariants
python scripts/sync_paper_figures.py --check  # figure provenance; non-zero on problems
python scripts/collate_open_items.py          # regenerates + lints the open-items register
```

`collate_open_items.py` currently **exits 1** on one pre-existing lint warning
(`12-A3.md [A3/01]`, Item longer than 3 sentences). It still writes `OPEN_ITEMS.md`
correctly — that non-zero exit is not a regression.

plus a small experiment (e.g. `taxa_values=[256], bootstrap_reps=2, p_values=[0.1, 0.5, 1.0]`).

## Architecture: `spectraltree`

Top-level `spectraltree/__init__.py` re-exports the public API — import via `import spectraltree` and use `spectraltree.balanced_binary(...)`, `spectraltree.Jukes_Cantor()`, etc. Inside the package, use **relative imports** (`from . import utils`).

Reconstruction pipeline:
1. `generation.py` simulates sequences on a tree (Dendropy-backed; `Jukes_Cantor`, `HKY`, `GTR`, ...).
2. `similarities.py` builds a similarity/distance matrix from observations (`paralinear_distance`, `JC_similarity_matrix`, `HKY_similarity_matrix(obs)(metaHKY)`).
3. A `ReconstructionMethod` subclass consumes that matrix:
   - `reconstruct_tree.py`: `NeighborJoining`, `TreeSVD`, base classes.
   - `snj.py`: `SpectralNeighborJoining` (uses 2nd singular value criterion).
   - `spectral_tree_reconstruction.py`: `STDR` (top-down spectral recovery).
   - `recursive_str.py`: `STR`.
   - `raxml_reconstruction.py`: external RAxML wrapper.
   - `choi_reconstruction.py`, `forrest_reconstruction.py`: legacy/optional, currently commented out of `__init__.py`.

Interface convention (post-2021 refactor): pass method-specific args to the constructor; call the instance with only `(observations, taxon_metadata)`. `spectral_tree_reconstruction` is the lone exception — leave its interface alone.

## Architecture: `sub_sampled_fielder_vec`

This framework asks: *if we replace the full similarity matrix `M` with a sub-sampled `S` (sampling rate `p`), how well does the Fiedler vector of `L(S)` recover the partition that `L(M)` would produce?*

### Data flow (one experiment)
`scripts/run_experiment.py` → `extract_config_values` → `ExperimentRunner.run()` → for each `(n_taxa, seq_len)` calls `sweep_for_params(cfg, n, L, run_dir)` in `src/runners/bootstrap_sweep.py`. That function:
1. Generates sequences on a tree (`src/models/`).
2. Builds the full similarity matrix `M` and computes the **reference Fiedler vector** at `p=1.0`.
3. For each `p` in `cfg.experiment.p_values`: runs a bootstrap loop of `K` reps, each time sub-sampling `M → S_k` uniformly, maintaining a streaming average `S̄` via Welford, computing the Fiedler of `L(S_k)`, sign-aligning to the reference, and accumulating.
4. After the loop, computes partition-agreement metrics (`partition_agreement_M`, `partition_agreement_S`), `dot_product`, `sign_agreement` in `src/utils/metrics.py` and writes `results.json` + plots.

### Configuration system
Pydantic v2 models in `src/config/base_config.py`: `StructuredConfig` bundles `TreeConfig`, `SequenceConfig`, `ExperimentConfig`, `SamplingConfig`, `MetricsConfig`, `GuardrailsConfig`, `CacheConfig`, `OutputConfig`. Build via `src/config/presets.py:custom_config(...)`. The script-level `SWEEP_CONFIG` dict is flattened into these by `extract_config_values()`.

### Sweep cache schemas

`src/utils/sweep_cache.py` is at **v4** (2026-09-17). v3 -> v4 renamed
`early_stop_consecutive_100` to `early_stop` (the trigger is NMI now, not
`agreement == 100`), added `traversal` (`ascending` | `middle_out` — two different sweeps,
never pooled), and stopped the fill fabricating `dot_product = 1.0` /
`sign_agreement = 100.0` in the skipped tail; both are NaN now. On a cached entry that
was 12 of 25 points of the `dot` column.

The 503 entries under `sub_sampled_fielder_vec/cache/bootstrap_sweep` were **re-keyed and
corrected in place** by `scripts/migrate_sweep_cache_v4.py`, not recomputed — the old fill
boundary is exactly reproducible from the stored agreement curve, and a rebuild is ~60 h of
dense solves. `partition_nmi_M`/`_ari_M`/`_agreement_M` are byte-identical across the
migration and are the only fields `eta_pool_sweep` reads, so Fig 7 does not move.
`eta_pool_sweep` pins `traversal="ascending"`, which is what keeps those entries hitting
under the middle-out default. The v3 directories are still there; drop them with
`--drop-v3` once the figure has been rebuilt once.

### Sampling (`src/core/sampling/`)
**`uniform` is the only method** — sample `O(p·n²)` upper-triangular entries uniformly
and debias by `1/p`. `SamplingConfig.method` is `Literal["uniform"]`; it survives only
because it names the results directory (`results/<tree_model>/<method>/`).

The leveraged (IALM) and LDS samplers were **removed on 2026-09-17** along with
`src/utils/sampling_logger.py` and their ~15 `results.json` diagnostic columns
(`leverage_*`, `ialm_iterations`, `phase1_*`, `tau_floor`). Nothing had selected them
since the screen→gate→p-sweep flow landed, and every result the manuscript rests on is
uniform. History is in git (`src/core/sampling/leveraged/`, removed at the commit
carrying this note). The same pass deleted `analysis/legacy/leveraged_sampling_analysis/`,
`analysis/legacy/scripts/analyze_lds_experiment.py`, and all of `docs/deprecated/`.

What remains on `SamplingConfig`: `truncation_threshold`, `matrix_kind`
(`"similarity"` | `"distance"`), `distance_alpha`.

### Performance constraints (load-bearing)
The November-2025 optimizations in `src/core/` are why experiments at `n=8192` are tractable. Don't regress them:
- Fiedler computation uses partial eigendecomposition (`scipy.linalg.eigh` exploiting symmetry), not full SVD.
- Sub-sampling uses vectorized boolean masks, not `np.random.choice` on `n²` elements.
- Laplacians are computed once per `p` (when needed for metrics), not per bootstrap iteration.
- M-based metrics (operator norm, coherence) are cached before the `p`-loop.

### Cross-project boundary
`sub_sampled_fielder_vec` does **not** import from `spectraltree`. Tree generation lives in `src/models/tree_models.py`; sequence simulation in `src/models/sequence_models.py`. If you need something from `spectraltree`, port it — don't add a cross-import.

### Analysis notebooks

`analysis/` is flat and holds exactly four things:

- **`paper/`** — the 3 notebooks that produce a manuscript figure, named `figNN_*` so `ls`
  answers "which notebook makes Figure 3?". The prefix is the filename, not the printed
  number: `fig02`→Fig 3, `fig03`→Fig 4, `fig05`→Fig 2 (Figs 5–6 are the distance pair, built
  from `supporting/`). Notebooks leave `paper/` when their float leaves the manuscript: two
  on 2026-08-04 with App G, and `fig04_hbm_spectral_gap` → `supporting/hbm_spectral_gap` on
  2026-08-26 with the HBM appendix. **`PAPER_MAP.md` is the authority, not this list.**
- **`supporting/`** — 13 files: 10 that produce no paper figure, plus 3 figure producers that
  were promoted without being moved (`eta_by_operator` → Fig 7, `pstar_flat_cbm_distance` →
  Fig 5, `pstar_eta_pool_distance` → Fig 6). Flat, one file each.
- **`utils/`** — shared code, imported as `analysis.utils`. **Do not move it.**
- **`notebooks_cache/`** — every `.npz` a notebook computes, tracked so re-plotting works
  in a fresh clone. Data does NOT live beside notebooks.

There is no per-topic nesting: 18 notebooks previously sat in 16 directories, which
grouped nothing.

Its one sibling is **`analysis/legacy/`** — four superseded packages (`comparison`,
`generic_analysis`, `notebooks`, `spectral_analysis`) plus `plot_phase_transition.py`.
Unmaintained; don't add to them, and don't revive an import from them.
`leveraged_sampling_analysis/` and `scripts/` went with the leveraged samplers on
2026-09-17.

**`PAPER_MAP.md` is the authority** for which notebook produces which figure, which
claim it supports, which cache it consumes, and how to rebuild it. It is *generated*
from `paper_figures.py` — edit that, then run
`python scripts/sync_paper_figures.py --write-map`. Validate with `--check`, which
cross-checks the manifest against every `\includegraphics` in `v9/sections/*.tex` and
exits non-zero on a mismatch.

Load-bearing invariants:

- **`src/` must never import from `analysis/`.** Two modules used to be pulled in by
  bare name through `sys.path` hacks (`partition_validity`, `tree_plots`), which meant
  `import src` only worked by accident. Both now live in `src/utils/`.
- Some `notebook_dir(...)` arguments are **historical cache keys, not paths** —
  `"01_cbm_theory/balanced_binary_threshold"` and `"03_sampling_methods/nnm_vs_ipw"`.
  The directories are gone; renaming the keys orphans real cached results.
- A cell that looks like setup may launch a sweep (`pstar_flat_cbm_distance` and
  `pstar_eta_pool_distance` both kick off their grid from cell 2).
- Editing a notebook cell clears its stored outputs, and the 7 figure-producing notebooks
  hold the published numbers there. Patch the JSON `source` arrays instead of round-tripping.

Key docs: `docs/RUNBOOK.md` (rebuild figure N, with costs), `docs/CACHE_AND_RESULTS.md`
(all 7 cache scopes, what's orphaned), `scripts/README.md` (which `plot_*` files are
libraries that notebooks import, so must not be moved).

## Thesis presentation (`sub_sampled_fielder_vec/docs/thesis_seminar.html`)

Single self-contained HTML file — all CSS, JS, and canvas drawing code inline. MathJax loaded from CDN (requires internet to render LaTeX). Open with `open sub_sampled_fielder_vec/docs/thesis_seminar.html`.

### Slide structure (21 slides)
| Part | Slides | Topic |
|------|--------|-------|
| I | 1–6 | Domain intro, STDR |
| II | 7–9 | The sub-sampling problem |
| III | 10–13 | Building S (CBM) |
| IV | 14–16 | Bridging tree topology to linear algebra |
| V | 17–21 | Empirical results |

### FIG registry pattern
All canvas figures live in `const FIG = { key: cv => drawFn(cv._x, cv._w, cv._h, opts) }`. To add a new figure: add an entry here, then reference it with `<canvas data-fig="key" width="W" height="H"></canvas>` in a slide. The deck engine calls `hidpi(cv)` and then `FIG[key](cv)` for every canvas on the current slide.

**Currently defined but not yet placed on any slide:** `phase`, `bern`, `compare`.

### `lineChart` options
```js
lineChart(ctx, W, H, {
  xData,          // array of p values (log x-axis)
  curves,         // [{label, color, y:[]}]
  yRange,         // default [0,1] — e.g. [0.4,1] to zoom
  threshold,      // red dashed horizontal line (e.g. 0.95)
  title,          // top label
  yLabel,         // rotated y-axis label, default 'NMI'
  compact,        // true → tighter padding (for small multi-panel layouts)
  noYAxis,        // true → hide y-axis ticks and label
  noLegend,       // true → hide in-chart legend
})
```

### CSS color semantics — don't cross these
- `--blue` / `--orange` — **clan A / clan B** exclusively. Don't use for neutral UI chrome.
- `--green` — recovery / success regions.
- `--red` — thresholds, split edges, error.
- `--line` / `--ink-dim` — neutral borders, secondary text.

### Python editing trap — LaTeX backslash corruption
When writing HTML content containing MathJax LaTeX from Python strings, `\r`, `\t`, `\n` are interpreted as control characters. `\rho` → CR + `ho`; `\text` → tab + `ext`. Always use **raw strings** (`r"..."`) or **double backslashes** (`\\rho`, `\\text`) when constructing HTML with Python.

## The v9 manuscript (`sub_sampled_fielder_vec/docs/overleafs/v9/`)

Thin master `thesis_v9.tex` + `sections/*.tex`; figures in `figures/`; open questions in
`open-items/` (collated to `OPEN_ITEMS.md`). Related Work is **not** at
`deferred/related.tex` — that dir is empty and the master's claim is stale; the outline is
`sections/related.tex`.

- **v9 is now TRACKED by git** — `.tex`, `figures/`, `open-items/`, and the PDF. It is also
  self-contained: every `\includegraphics` resolves inside `v9/figures/`, so do **not** re-add
  `{../}` to `\graphicspath` (that is what made Figure 5 depend on assets outside the tree).
  Build artifacts are excluded by `v9/.gitignore`.
- **`v7/`, `v8/` and `distance approach/` are still untracked AND gitignored** — for those,
  assume nothing is recoverable and snapshot before destructive edits.
- **`sections/` filenames encode position** (renamed 2026-08-23): `0-abstract`,
  `1-introduction`, `2-generative-model`, `3-problem-setting`, `4-main-result`,
  `5-topological-scaling`, `6-proof-outline`, `7-empirical-study`, then the appendices by
  their compiled letter — `A-spectral-geometry`, `B-laplacian-sampling-error`,
  `C-entrywise-perturbation`, `D-hierarchical-block-model`, `E-neumann-vs-davis-kahan`,
  `F-operator-split-choice`. The old appendix filename/letter mismatch (`appendix-G.tex`
  → App F, `appendix-H.tex` → App G) is gone with it, and the number is now the
  authority for reading order. Historical filenames survive inside `% [Reviewer Note: ...]`
  blocks and refer to files that no longer exist: `problem.tex` (split into
  `2-generative-model` + `3-problem-setting`, 2026-08-17), `appendix-emp.tex` (the old
  App G, deleted 2026-08-04, recoverable from `70b67ce`), `main-result-dist.tex`.
- **Section order is not the writing order** (2026-08-23): the main result is §4 and
  `5-topological-scaling` follows it. The rule is that everything needed to *read*
  `thm:main-sim` precedes it — `def:cfbm`/`prop:cfbm`, `def:fiedler`, η, ρ,
  `thm:stdr-split`, `\Pisp{}`, Condition C1, the observation model, `eq:entrywise` — and
  everything else follows. `thm:main-sim` concludes the entry-wise criterion and nothing
  more; `lem:A-decomp`, `cor:root-split`, `Δλ` and the coherence live in §5.
  `A-spectral-geometry.tex` must keep its internal order (`lem:A-decomp`,
  `prop:coherence`, `lem:gap`, `cor:root-split`) — that is what makes the
  identification non-circular.
- ALWAYS build with `latexmk -pdf -interaction=nonstopmode thesis_v9.tex` **from inside the v9
  directory** (the shell cwd is not where you think after backgrounded commands), and verify with
  `grep -c "undefined" thesis_v9.log` against a baseline taken *before* editing. Zero is the
  expected value. A truncated `.aux`/`.out` from an interrupted run causes
  `File ended while scanning use of \@newl@bel`; fix with `latexmk -C` then rebuild.
- **Keep `.tex` comments minimal** (author instruction, 2026-08-23). Each `sections/*.tex`
  carries a 2–4 line header stating the *point* of the section — what it delivers and what
  it deliberately leaves to another section — plus operational one-liners (a label that must
  stay unique, a macro that is easy to confuse). Restructure rationale, before/after
  commentary and `% [Reviewer Note: ...]` narration do **not** go in the `.tex`: that history
  belongs in the commit message. The whole `sections/` tree was cut from 429 comment lines to
  ~40 on that date; keep the ratio near 3%. Code comments inside TikZ figures are fine.
- **NEVER write confession prose into the `.tex`.** This is a document we intend to publish. It
  states results and the conditions under which they hold. It never narrates what was not done,
  what it would cost, or what a future experiment might show, and it never disparages its own
  evidence. Every one of these is a defect, not a virtue of honesty:
  *"a birth–death cohort or a larger m would be needed to test that"*, *"says nothing about"*,
  *"not resolved within budget"*, *"we did not test"*, *"remains to be verified"*, *"future work"*,
  *"this configuration cannot show"*.
  A scope statement in the paper is a **positive boundary on the claim** — "the result is stated
  for Kingman trees at m=1000, where both rules clear the validity gate" — from which a consequence
  is drawn. It is never an apology. Everything genuinely missing (untested regimes, blocked items,
  compute that was cut) goes to `open-items/`; that register exists precisely so the manuscript does
  not have to carry it. Honesty about limits lives in the *scope of the claim*, not in a confession
  about the authors.
  Acceptance test before any `.tex` prose is committed — must return 0 on the file you touched:
  ```bash
  grep -nEi "would be needed|would be required|not (yet )?(tested|resolved|attempted|verified)|\
we did not|did not (test|resolve|attempt)|says nothing|cannot show|future work|within budget|\
remains to be|is left to|no attempt|untested" sections/*.tex
  ```
  It currently returns 0 across the whole manuscript. Keep it that way.
- **NEVER attach a bare `\label{}` to unnumbered material** (after `\subsection*`, `\paragraph`, or
  mid-paragraph). It binds to the last stepped counter and `\Cref` then prints a figure or lemma
  number. When a heading or `definition` environment is dissolved, either keep a numbered anchor or
  retarget every reference — `\Cref{def:x}` → `\eqref{eq:x}`, `\Cref{sec:sub}` → the parent section.
- ALWAYS re-grep for orphaned targets after removing structure; appendices reference main-text
  labels heavily (`appendix-emp.tex` alone held 9 references to two dissolved subsections).
- ALWAYS preserve every `\cite{}` key when collapsing bullet lists into prose, and keep the
  claim discipline in `open-items/12-A3.md`: "sufficient", never "tight"/"optimal"; `cor:tolerance`
  is *necessary*; `cor:infeasible` means the guarantee goes silent, not a converse.

### Paper figure conventions (established in the v9 refine pass)

- **NEVER leave matplotlib titles or `suptitle` in a paper figure** — the LaTeX caption carries that
  text. Same for parameter labels: the η (or other sweep parameter) belongs in the `\subcaption`,
  not inside the image.
- ALWAYS emit **one image file per panel-group and tile in LaTeX**, not one giant multi-row PNG.
  The 2×2 pattern: `subfigure[t]{0.49\textwidth}` with
  `\captionsetup{singlelinecheck=false, justification=raggedright, skip=1pt}` and the `\subcaption`
  *before* `\includegraphics` (that is what puts the "(a) η=1" in the upper-left corner). Keep the
  outer `\label` so existing `\Cref`s resolve; add per-cell labels for individual citation.
- ALWAYS size type for the **printed** scale, not the PNG: a 7in-wide figure in a
  `0.49\textwidth` subfigure is scaled ~0.46×, so anything under ~13pt lands under 6pt on paper.
- At subfigure size, NEVER put a multi-entry legend or explanatory text inside the axes — state the
  colour order, marker roles and fitted constants once in the caption. Thin the ticks
  (`NMI_TICKS`, `N_TICKS` in `sweep_plots_two_panel.py`).
- ALWAYS reuse the same plotting function across figures that should look alike
  (`plot_pstar_pair`) and parameterize the differences (`n_ticks`, `size_label`) rather than
  copying the drawing code.
- ALWAYS plot **one** reference curve. Two renderings of the same rate (a fitted `C log n/n` beside
  the theorem's own constant) confuse rather than corroborate.
- Estimating `C` in `p* = C log n / n`: ALWAYS use the **median of the per-point ratios**
  (`median_ratio_C`), never a linear-scale least-squares fit — the latter is set almost entirely by
  the largest `p*`, i.e. by the smallest trees. Report the max/min spread of those per-point ratios
  when it is large; it is the honest statement of how well one constant fits.
- The theorem's own constant `8(1+η)³β₀²log m/[m·margin²]` (`cbm_sufficient_p`) is **not plottable
  on measured data**: rebuilt per size from pool medians it swings an order of magnitude between
  neighbouring `n`, and it is `nan` wherever the measured margin `ρ − η·S_out^max` goes
  non-positive (most sizes at η ≥ 10 in the Kingman pool). Keep it as a printed diagnostic.
- `p̂*` = smallest grid `p` with mean metric ≥ threshold. **0.90, not 0.95** — at 0.95 the read-off
  lands on the flat top of the transition where one noisy sample moves `p̂*` a whole grid step.
- **NEVER report ad-hoc diagnostics (fit exponents, RMSE) as if they were the paper's metrics.**
  The paper scores NMI; anything else is scaffolding and must be labelled as such.
- ALWAYS re-read the prose when a figure gains panels: adding η rows falsified the "increasing η
  shifts the curve upward" claim (the fitted constants are not monotone through η=15). Flag the
  contradiction instead of letting stale text stand.
- matplotlib mathtext: `\le`/`\ge` are **not** symbols — use `\leq`/`\geq` (this also bites in
  titles and annotations, not just labels).

### Notebook ↔ paper-figure workflow

- **NEVER let a preview run overwrite `docs/overleafs/v9/figures/`.** The figure cells save to
  `FIG_DIR`; when exploring, exec the cells headlessly with `FIG_DIR` redirected to scratch.
- Editing a notebook cell **clears its stored outputs**, so the notebook shows stale figures until
  it is re-run. To show a result without republishing the paper asset: exec the cell with `FIG_DIR`
  diverted, then write the PNG back into the `.ipynb` as a base64 `display_data` output.
- ALWAYS strip `%` magics before `exec`-ing notebook cells from a script.

### Sweep economics (`analysis/`)

- Cost per `(η, m)` cell is `N_TRIALS × |P_GRID|` sub-sampled Fiedler solves, and each solve is
  `O(m³)` once `p > 0.1` (dense `scipy.linalg.eigh`; sparse `eigsh` below that). Measured: m=1536
  → 39 s, m=2816 → 3 min, m≈11k → ~3 h. ALWAYS extrapolate before launching a full grid, and
  prefer fewer sizes / fewer trials over an overnight tail — the largest point buys one dot on a
  log axis.
- Every trial is cached individually, so runs are **resumable and safely interruptible**; a smaller
  `N_TRIALS` just reads the first seeds of an existing cache, keeping old and new η comparable.
- ALWAYS check what is already cached (`cache/full_matrix`, `cache/sweep_trial`; a complete flat-CBM
  cell has 480 trial dirs = 24 four-decimal `p` keys × 20 seeds) before recomputing.
- Flat-CBM grids: `m` must be divisible by `1+η` for `n1 = m/(1+η)` to be exact, so **each η needs
  its own m grid** (÷2, ÷6, ÷11, ÷16 for η = 1, 5, 10, 15). Reusing one grid silently shifts the
  realised η (m=90 at η=15 gives 17.0).
- Long runs go in the background with progress to a log, smallest sizes first, so the figure is
  assemblable before the tail finishes.

## Conventions worth knowing

- `gemini.md` (sister AI instructions) sets stylistic preferences: keep files ≲200 lines, one function = one logic, type-hint matrix inputs as `np.ndarray`, prefer `_v2`/`temp_` naming over overwriting working code during experiments. Apply these to new `sub_sampled_fielder_vec` code.
- LaTeX is fine in docstrings/comments when describing matrix math.
- The `legacy/` subdirs in both `spectraltree/` and `tests/` are historical; don't add to them.
