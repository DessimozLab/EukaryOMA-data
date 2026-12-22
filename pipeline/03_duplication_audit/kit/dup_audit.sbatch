#!/bin/bash
#SBATCH --job-name=dup_audit
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --output=dup_audit_%j.log
# add your partition/account if needed, e.g.:
##SBATCH --partition=cpu
##SBATCH --account=cdessim2_default
#
# Duplication audit (dup_audit.py through run_dup_audit.sh): pyham on batches of rootHOGs, unfiltered and with the
# 0.3 completeness filter, every duplication of the audited branches with the facts that tell its causes apart.
# Needs python with pyham, lxml, ete3, numpy: the conda env 'eukaryoma' is activated if it exists (DUP_ENV=<env> to
# change, DUP_ENV=none to use the current one).
# usage (from the kit folder):  sbatch dup_audit.sbatch --run <FastOMA run folder> [options]
# (--run: the folder that holds the run; -w <Nextflow work folder> also works; options: bash run_dup_audit.sh -h)
cd "${SLURM_SUBMIT_DIR:-.}"
if [ "${DUP_ENV:-eukaryoma}" != none ] && command -v conda > /dev/null 2>&1; then
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate "${DUP_ENV:-eukaryoma}" 2>/dev/null || echo "conda env ${DUP_ENV:-eukaryoma} not found; using the current python" >&2
fi
bash run_dup_audit.sh --jobs "${SLURM_CPUS_PER_TASK:-4}" "$@"
