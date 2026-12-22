#!/bin/bash
#SBATCH --job-name=eukfig_reroot
#SBATCH --mail-type=FAIL,END
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -t 0-12
#SBATCH -p cpu
#SBATCH -o pipeline/02_hogs_ancestral_genomes/slurm_logs/%x-%j.out
#
# hogs: reroot (config/figures.yaml): cut every rootHOG of the run at its supported level
# (pipeline/02_hogs_ancestral_genomes/orthoxml_reroot.py) into <cluster.work_dir>/FastOMA_HOGs.reroot.orthoxml, which the
# extraction and profile jobs then read; reroot_report.tsv.gz and reroot_stats.json go to
# <cluster.results_dir>/. Does nothing if that file is up to date (--force to redo).
# Submit from the repository root (bash pipeline/02_hogs_ancestral_genomes/submit_all.sh submits it first):
#   sbatch pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch
#
# Memory: the gene -> species map (~100 bytes per gene: ~4 GB for 34 M genes) + one rootHOG.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"   # not dirname $0: sbatch runs a spooled copy of this script

# conda's activate/deactivate hooks are not written for `set -u` (on the cluster the libxml2
# deactivate.d script reads an unset xml_catalog_files_libxml2), so relax -e/-u around conda
set +eu
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${EUKFIG_ENV:-eukaryoma}" || { echo "conda activate ${EUKFIG_ENV:-eukaryoma} failed"; exit 1; }
set -eu

echo "host $(hostname)  repo $(git describe --always --dirty 2>/dev/null || echo no-git)"
TIMER=""   # GNU time: peak memory ("Maximum resident set size") at the end of the log
if /usr/bin/time -v true >/dev/null 2>&1; then TIMER="/usr/bin/time -v"; fi
$TIMER python pipeline/02_hogs_ancestral_genomes/extract_intermediate.py --reroot-only "$@"
