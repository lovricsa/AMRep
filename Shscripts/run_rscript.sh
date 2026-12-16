#!/bin/bash
# ---------------------------------------------------------------------------
# Generic SLURM wrapper for the AMRep pipeline.
#
# Usage, from the repository root:
#     mkdir -p logs
#     sbatch --job-name=script03 Shscripts/run_rscript.sh \
#            Rscripts/script03_aggregate_signatures.R
#
# Monitor:
#     squeue -u $USER
#     tail -f logs/script03_<jobid>.out
# Cancel:
#     scancel <jobid>
#
# Memory and time are set for the heaviest step (script03, the rank
# aggregation). Override per job on the command line, e.g.
#     sbatch --job-name=script02 --mem-per-cpu=8G --time=00:30:00 \
#            Shscripts/run_rscript.sh Rscripts/script02_repurposing_hub.R
# ---------------------------------------------------------------------------

#SBATCH -J amrep
#SBATCH --nodes=1                 # one node is enough; the job is serial
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1         # R here is single-threaded
#SBATCH --mem-per-cpu=32G         # script01 reads a 450 MB text file
#SBATCH --time=48:00:00           # script03 walks a 33 GB HDF5 ten times
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

# Uncomment to be emailed when the job ends or fails:
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=your.address@example.org

# Stop on errors, undefined variables and failed pipes.
set -euo pipefail

RSCRIPT_FILE="${1:?usage: sbatch Shscripts/run_rscript.sh Rscripts/scriptNN_name.R}"

# sbatch starts the job in the directory it was submitted from, but be explicit
# so that here::here() and the relative log paths both resolve.
cd "${SLURM_SUBMIT_DIR:-$PWD}"

if [[ ! -f "$RSCRIPT_FILE" ]]; then
  echo "No such R script: $RSCRIPT_FILE" >&2
  exit 1
fi

# If the cluster uses environment modules, load R here.
export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE
# module load R/4.4.1

echo "=================================================================="
echo "job        : ${SLURM_JOB_NAME:-local} (${SLURM_JOB_ID:-no id})"
echo "node       : $(hostname)"
echo "directory  : $PWD"
echo "script     : $RSCRIPT_FILE"
echo "R version  : $(Rscript -e 'cat(R.version.string)')"
echo "started    : $(date)"
echo "=================================================================="

Rscript "$RSCRIPT_FILE"
status=$?

echo "=================================================================="
echo "finished   : $(date)"
echo "exit status: $status"
echo "=================================================================="

exit $status
