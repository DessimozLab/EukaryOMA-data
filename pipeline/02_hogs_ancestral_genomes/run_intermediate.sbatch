#!/bin/bash
#SBATCH --job-name=eukfig
#SBATCH --mail-type=FAIL,END
#SBATCH -c 2
#SBATCH --mem=180G
#SBATCH -t 3-0
#SBATCH -p cpu
#SBATCH -o pipeline/02_hogs_ancestral_genomes/slurm_logs/%x-%j.out
#
# pyham tables of ONE orthoXML filter of the FastOMA run named in config/paths.yaml.
# Submit from the repository root (the log path is relative to it):
#   sbatch pipeline/02_hogs_ancestral_genomes/run_intermediate.sbatch unfiltered
#   sbatch --mem=120G pipeline/02_hogs_ancestral_genomes/run_intermediate.sbatch 0.3
#   sbatch pipeline/02_hogs_ancestral_genomes/run_intermediate.sbatch 0.3 --steps events --force     # extra args go to the script
# or all filters at once: bash pipeline/02_hogs_ancestral_genomes/submit_all.sh
#
# Memory: pyham keeps the whole orthoXML in memory. The unfiltered 1,328-species orthoXML
# (~6 GB) needs ~180 GB (60 GB was OOM-killed in the size-varied runs); filtered files need less.
# A filter (0.1, 0.2, 0.3) is first computed from the original orthoXML with the CompletenessScore
# stored in it (streamed, pipeline/02_hogs_ancestral_genomes/orthoxml_filter.py) into a temporary file in cluster.work_dir.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"   # not dirname $0: sbatch runs a spooled copy of this script
FILT=${1:?usage: sbatch pipeline/02_hogs_ancestral_genomes/run_intermediate.sbatch <unfiltered|0.1|0.2|0.3> [extra args]}
shift

# conda's activate/deactivate hooks are not written for `set -u` (on the cluster the libxml2
# deactivate.d script reads an unset xml_catalog_files_libxml2), so relax -e/-u around conda
set +eu
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${EUKFIG_ENV:-eukaryoma}" || { echo "conda activate ${EUKFIG_ENV:-eukaryoma} failed"; exit 1; }
set -eu

echo "host $(hostname)  filter $FILT  repo $(git describe --always --dirty 2>/dev/null || echo no-git)"
TIMER=""   # GNU time: peak memory ("Maximum resident set size") at the end of the log
if /usr/bin/time -v true >/dev/null 2>&1; then TIMER="/usr/bin/time -v"; fi
$TIMER python pipeline/02_hogs_ancestral_genomes/extract_intermediate.py --filt "$FILT" "$@"
