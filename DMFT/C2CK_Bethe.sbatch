#!/usr/bin/env bash
#SBATCH --job-name=C2CK-Bethe
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail

module load matlab 

# Run from the directory where this job is submitted so relative paths such as
# ./_data/C2CK-Bethe remain valid.
cd "${SLURM_SUBMIT_DIR:-$PWD}"

MATLAB_BIN="matlab -nodesktop -nosplash"
"$MATLAB_BIN" -batch "run('C2CK_Bethe.m')"
