#!/bin/bash
#SBATCH --job-name=canon_bennett
#SBATCH --partition=condo
#SBATCH --constraint=harris
#SBATCH --nodes=1
#SBATCH --qos=comp
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=2400:00:00
#SBATCH --export=NONE
#SBATCH --output=pydream_%j.out
#SBATCH --error=pydream_%j.err
#SBATCH --mail-type=END,FAIL,TIME_LIMIT

set -e
cd "$SLURM_SUBMIT_DIR"
mode=${1:-run}
case "$mode" in
    preflight|run|resume) ;;
    *) echo 'Use preflight, run or resume' >&2; exit 2 ;;
esac
if (( $# > 2 )); then echo 'Expected a mode and optional output path' >&2; exit 2; fi
module purge
module load python/anaconda-3.12
if ! declare -F conda >/dev/null; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
fi
conda activate testenv
set -uo pipefail
export PYTHONPATH="$PWD:$HOME/PyDREAM${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg
# Parallelism comes from PyDREAM workers. Avoid 32 BLAS threads per worker.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
driver="$PWD/run_tibd_rankli_pydream_joint.py"
out=${2:-"$PWD/results"}
echo "Job $SLURM_JOB_ID on $(hostname) mode=$mode python=$(command -v python)"
python -u "$driver" check-data
if [[ "$mode" == preflight ]]; then
    exec python -u "$driver" preflight
fi
echo "Output directory $out"
# Keep concurrent submissions from sharing checkpoint files.
mkdir -p "$out"
exec 9>"$out.lock"
flock -n 9 || { echo "Another job has locked $out" >&2; exit 1; }
exec python -u "$driver" "$mode" --output "$out"
