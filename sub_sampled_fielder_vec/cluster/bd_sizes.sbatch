#!/bin/bash
# The whole Kingman series in ONE job, configured by cluster/bd_series.json.
#
#   sbatch cluster/bd_sizes.sbatch
#
# One task, not an array: every size goes into ONE run directory, which is the point --
# curves.csv, per_tree.csv and screening.csv carry the dataset as their first column, so
# all five m's are one table. An array would be five processes and so five directories.
#
# This one DOES need IQ-TREE and msasim: the trees come from AliSim under a birth-death
# model and the alignments from msasim. `module load iqtree` (or a conda env) and set
# iqtree_bin in the JSON. Nothing is pooled under this name yet -- a bd population has
# its own dataset name and so its own screen cache -- so every tree is drawn from
# scratch and the rejection sampling is the front-loaded cost. 96 h for that reason.
#
# EVERY STAGE RESUMES. If this hits the time limit, submit the identical script again:
# pooled samples, screen rows and swept trees are all read back from the cache.
#
# Edit the two paths below and everything else in cluster/bd_series.json.

#SBATCH --job-name=sailfish-bd
#SBATCH --cpus-per-task=50
#SBATCH --mem=128G
#SBATCH --time=96:00:00
#SBATCH --output=logs/bd_%j.out
#SBATCH --error=logs/bd_%j.err

set -euo pipefail

REPO=$HOME/spectral-tree-inference        # where you cloned it
VENV=$HOME/venvs/str/bin/activate         # your own python env

cd "$REPO/sub_sampled_fielder_vec"
mkdir -p logs
# shellcheck disable=SC1090
source "$VENV"

WORKERS=${SLURM_CPUS_PER_TASK:-4}
echo "=== birth-death series | $WORKERS workers | $(date) ==="
python scripts/run_series.py --config cluster/bd_series.json --workers "$WORKERS"
echo "=== birth-death series done | $(date) ==="
