#!/bin/bash
# The whole Kingman series in ONE job, configured by cluster/kingman_series.json.
#
#   sbatch cluster/kingman_sizes.sbatch
#
# One task, not an array: every size goes into ONE run directory, which is the point --
# curves.csv, per_tree.csv and screening.csv carry the dataset as their first column, so
# all five m's are one table. An array would be five processes and so five directories.
#
# No IQ-TREE and no msasim: the trees are built in process from src/models/tree_models.py
# and drawn from the eta pool, so there is nothing external to module-load.
#
# EVERY STAGE RESUMES. If this hits the time limit, submit the identical script again:
# pooled samples, screen rows and swept trees are all read back from the cache.
#
# Edit the two paths below and everything else in cluster/kingman_series.json.

#SBATCH --job-name=kingman
#SBATCH --cpus-per-task=50
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --output=logs/kingman_%j.out
#SBATCH --error=logs/kingman_%j.err

set -euo pipefail

REPO=$HOME/spectral-tree-inference        # where you cloned it
VENV=$HOME/venvs/str/bin/activate         # your own python env

cd "$REPO/sub_sampled_fielder_vec"
mkdir -p logs
# shellcheck disable=SC1090
source "$VENV"

WORKERS=${SLURM_CPUS_PER_TASK:-4}
echo "=== kingman series | $WORKERS workers | $(date) ==="
python scripts/run_series.py --config cluster/kingman_series.json --workers "$WORKERS"
echo "=== kingman series done | $(date) ==="
