#!/bin/bash
#SBATCH --job-name=eukfig_profiles
#SBATCH --mail-type=FAIL,END
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 0-8
#SBATCH -p cpu
#SBATCH -o pipeline/02_hogs_ancestral_genomes/slurm_logs/%x-%j.out
#
# Genes per species of the Fig 4 rootHOGs, streamed from the unfiltered orthoXML (no pyham): FastOMA's,
# or its re-rooted copy (hogs: reroot; made by pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch first).
#   sbatch pipeline/02_hogs_ancestral_genomes/run_profiles.sbatch                    # HOGs of the Fig 4 families
#   sbatch pipeline/02_hogs_ancestral_genomes/run_profiles.sbatch --hogs HOG:0016046 # plus extra HOGs
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# conda's activate/deactivate hooks are not written for `set -u` (on the cluster the libxml2
# deactivate.d script reads an unset xml_catalog_files_libxml2), so relax -e/-u around conda
set +eu
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${EUKFIG_ENV:-eukaryoma}" || { echo "conda activate ${EUKFIG_ENV:-eukaryoma} failed"; exit 1; }
set -eu
python pipeline/02_hogs_ancestral_genomes/extract_hog_profiles.py "$@"
