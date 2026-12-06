# Running the size series on a cluster

Five taxon counts — 1000, 2000, 4000, 6000, 8000 — each simulated until all four eta
buckets hold 10 trees, then screened, then swept.

Everything is configured by **`cluster/series.json`** — sizes, trees per bucket,
alignment length, the p-grid, workers. Edit that file; the scripts read it.

```bash
git clone <this repo> ~/spectral-tree-inference
cd ~/spectral-tree-inference

python -m venv ~/venvs/str && source ~/venvs/str/bin/activate
pip install -r requirements-cluster.txt      # includes msasim
pip install -e . --no-deps

# IQ-TREE is a binary, not a pip package. No compiler needed.
curl -LO https://github.com/iqtree/iqtree3/releases/download/v3.1.4/iqtree-3.1.4-Linux-intel.tar.gz
tar xzf iqtree-3.1.4-Linux-intel.tar.gz      # -Linux-arm if `uname -m` says aarch64

cd sub_sampled_fielder_vec
#  edit REPO and VENV at the top of cluster/sailfish_sizes.sbatch, and
#  anything you want changed in cluster/series.json, then:
sbatch cluster/sailfish_sizes.sbatch
```

No SLURM: `python scripts/run_series.py --config cluster/series.json`
(same work, sizes in turn). One size only: `--only 8000`. See the plan without
running it: `--dry-run`.

## What it costs

One array task per size, because they are independent and wildly unequal. Extrapolated
from measured single-core times (0.57 s per fill attempt at m=1000, 1.08 s at m=2000,
3.48 s at m=4000) and the project's measured ~30 min/tree sweep at m=6000:

At **L=10000** (`seq_len` in `series.json`). The alignment length multiplies the
O(m²L) matrix build on *every* attempt, so it is the second-biggest lever after `m` —
roughly 4–8× the L=1000 figures on the fill, less on the sweep where the O(m³)
eigensolve dominates.

| m | fill (40 trees) | sweep / tree | sweep, 50 workers |
|---|---|---|---|
| 1000 | ~30 min | ~1 min | ~1 min |
| 2000 | ~1.5 h | ~2 min | ~2 min |
| 4000 | ~3 h | ~11 min | ~11 min |
| 6000 | ~5 h | ~34 min | ~34 min |
| 8000 | ~6 h | ~78 min | ~1.3 h |

**The fill now dominates, not the sweep** — it is ~16 h in total against ~2.5 h of
sweeping, the reverse of the L=1000 case. The fill parallelises across workers, so that
16 h is wall-clock-divided by `workers`; the per-size numbers above are single-core.

**The sweep runs one tree per worker** (since 2026-11-03). With 50 cores and 40 trees per
size, every tree of a size runs at once, so a size costs about one tree's time rather than
forty — m=8000 drops from ~47 h to ~1.2 h. Memory is the limit, not cores: ~2 GB per
concurrent tree at m=8000, so 40 of them want ~80 GB, which is why the job asks for 128G.
Drop `--cpus-per-task` if your node has less.

`--time=24:00:00` is generous for these numbers. If a task is killed,
**resubmit the identical command** — the fill resumes from `manifest.json`'s `last_seed`,
the screen reuses its cached rows, the sweep skips trees already cached. Nothing is
recomputed, and partial results stay valid.

## What to check when it finishes

```bash
python scripts/check_eta_buckets.py      # every bucket at its cap, "no bucket" = 0
python scripts/run_sweep.py --list       # the five datasets and their tree counts
```

A fill that ends `INCOMPLETE` names the short bucket and says which fix it wants: a bucket
whose *window was never reached* needs a wider `--eta-tol`; one *reached but never valid*
needs more attempts. The two are different problems and the message distinguishes them.
Whether eta=1 and eta=15 fill at m=8000 is not known in advance — the eta distribution
shifts with m, and at m=1000 the measured median was 19.8, above every target.

Results land in `results/real_data/runs/<timestamp>/` (curves.csv, recovery_curve.png,
per_tree.csv, eta_buckets.png) with resumable state in `results/real_data/_cache/`.

## One config per tree model

Four configs, differing ONLY in the tree model. All four sweep both Laplacian arms
(`L(S)` and `L_sym`), gate on `valid_L` so the buckets keep meaning eta_S, and are
bucketed to **eta 1, 3, 5, 7, 10 at 10 trees each** -- 50 trees per size, 250 per model.

| config | trees | needs |
|---|---|---|
| `series_yule.json`    | IQ-TREE Yule-Harding (`-r`)              | IQ-TREE + msasim |
| `series_bd.json`      | IQ-TREE birth-death (AliSim), 0.1 / 0.05 | IQ-TREE + msasim |
| `series_kingman.json` | in-process Kingman coalescent            | nothing external |
| `series_bdgen.json`   | in-process birth-death                   | nothing external |

One job script takes any of them:

```bash
sbatch cluster/series.sbatch cluster/series_yule.json
sbatch cluster/series.sbatch cluster/series_bd.json
sbatch cluster/series.sbatch cluster/series_kingman.json
sbatch cluster/series.sbatch cluster/series_bdgen.json
```

Each writes ONE run directory with all five sizes in it, and resubmitting the identical
line resumes from the cache.

The buckets weigh **L_sym's** eta (`gate: valid_Lsym`), which is the point: measured over
268 valid-L_sym trees, eta from L_sym has median 1.53, p99 4.39 and max 6.94, while eta
from L(S) sits at 20-50. The pool is conditioned on that eta, and the dataset name says
so -- `..._bucketsLsym`, never mixed with the `_buckets` sets already on disk, which were
accepted on L(S)'s eta.

At eta {1,3,5,7,10} that means eta1 and eta3 fill, eta5 is rare, and eta7 and eta10 will
exhaust `max_attempts` (2000 per size). A bucket that cannot fill is reported short and
left empty -- nothing is padded -- so the figure can simply drop it.

Two more things to know before launching all four:

- **eta 3 and eta 7 are new cells everywhere.** Nothing is pooled at those targets, and
  the eta_S mass sits well above them (median 20-50 on the simulated sets), so the
  rejection sampling is the front-loaded cost. Measure one size first:

  ```bash
  python scripts/generate_dataset.py --n-taxa 1000 --root-seq-size 10000 \
      --tree-model bd --fill-buckets --calibrate 200 --workers 8
  ```

- **`series_bdgen.json`'s rates are fixed.** The eta pool's cache key has no slot for
  birth and death rates, so two settings would share a cell. Rates that matter belong in
  `series_bd.json`, where the dataset name carries them.

`series.json` and `sailfish_sizes.sbatch` are the older Yule job at eta {1,5,10,15} as an
array, one task per size. They still work; new runs go through the set above.
