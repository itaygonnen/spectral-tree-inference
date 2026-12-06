#!/bin/bash
# One series, one job, one run directory. The config says which tree model.
#
#   sbatch cluster/series.sbatch cluster/series_yule.json
#   sbatch cluster/series.sbatch cluster/series_bd.json
#   sbatch cluster/series.sbatch cluster/series_kingman.json
#   sbatch cluster/series.sbatch cluster/series_bdgen.json
#
# One task, not an array: every size has to land in ONE run directory, and an array is
# one process per size. The four configs differ only in the tree model -- same eta
# buckets (1,3,5,7,10 at 10 trees each), same p-grid, both Laplacian arms.
#
# series_yule and series_bd call IQ-TREE and msasim: `module load iqtree` (or a conda
# env) and set iqtree_bin in the JSON. series_kingman and series_bdgen build their trees
# in process and need nothing external.
#
# EVERY STAGE RESUMES. If this hits the time limit, submit the identical line again:
# pooled samples, screen rows and swept trees all come back from the cache.
#
# Edit the two paths below; everything else is in the JSON.

#SBATCH --job-name=series
#SBATCH --cpus-per-task=50
#SBATCH --mem=128G
#SBATCH --time=96:00:00
#SBATCH --output=logs/series_%j.out
#SBATCH --error=logs/series_%j.err

set -euo pipefail

REPO=$HOME/spectral-tree-inference        # where you cloned it
VENV=$HOME/venvs/str/bin/activate         # your own python env

CONFIG=${1:-}
if [[ -z "$CONFIG" ]]; then
    echo "usage: sbatch cluster/series.sbatch <config.json>" >&2
    exit 2
fi

cd "$REPO/sub_sampled_fielder_vec"
mkdir -p logs
# shellcheck disable=SC1090
source "$VENV"

if [[ ! -f "$CONFIG" ]]; then
    echo "no such config: $CONFIG" >&2
    exit 2
fi

WORKERS=${SLURM_CPUS_PER_TASK:-4}
echo "=== $(basename "$CONFIG") | $WORKERS workers | $(date) ==="
python scripts/run_series.py --config "$CONFIG" --workers "$WORKERS"
echo "=== $(basename "$CONFIG") done | $(date) ==="
