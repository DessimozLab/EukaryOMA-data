#!/bin/bash
# Submit the whole cluster step for the run of config/paths.yaml: one pyham job per orthoXML
# filter of config/figures.yaml (`thresholds`) and one job for the Fig 4 profiles. With
# `hogs: reroot` a re-rooting job comes first (pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch; it returns at once when its
# re-rooted orthoXML is up to date) and the other jobs wait for it.
#   bash pipeline/02_hogs_ancestral_genomes/submit_all.sh
#   EUKFIG_HOGS=fastoma bash pipeline/02_hogs_ancestral_genomes/submit_all.sh     # FastOMA's HOGs, whatever figures.yaml says
#   FILTERS="0.3 0.2" bash pipeline/02_hogs_ancestral_genomes/submit_all.sh       # a subset
#   MEM_FILTERED=90G bash pipeline/02_hogs_ancestral_genomes/submit_all.sh        # memory of the filtered jobs (default 120G)
#   MEM_UNFILTERED=300G bash pipeline/02_hogs_ancestral_genomes/submit_all.sh     # memory of the unfiltered job (default 180G)
# Run on the login node from anywhere inside the repository.
set -euo pipefail
cd "$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
# a clone on /scratch can lose files (and git objects) to the automatic clean-up: do not submit jobs from it
if ! git diff --quiet --diff-filter=D 2>/dev/null; then
  echo "files of the repository are missing in $(pwd) (/scratch clean-up?): clone it again (pipeline/02_hogs_ancestral_genomes/README.md)"
  exit 1
fi
# conda's activate/deactivate hooks are not written for `set -u` (on the cluster the libxml2
# deactivate.d script reads an unset xml_catalog_files_libxml2), so relax -e/-u around conda
set +eu
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${EUKFIG_ENV:-eukaryoma}" || { echo "conda activate ${EUKFIG_ENV:-eukaryoma} failed"; exit 1; }
set -eu
mkdir -p pipeline/02_hogs_ancestral_genomes/slurm_logs

TAG=$(python -c "import sys; sys.path.insert(0, '.'); from eukfig import config; print(config.load().tag)")
HOGS=$(python -c "import sys; sys.path.insert(0, '.'); from eukfig import config; print(config.load().hogs)")
FILTERS=${FILTERS:-$(python -c "import sys; sys.path.insert(0, '.'); from eukfig import config; print(' '.join(config.load().thresholds))")}
OUT=$(python -c "import sys; sys.path.insert(0, '.'); from eukfig import config; print(config.load().cluster['fastoma_out_folder'])")
HOST=$(python -c "import sys; sys.path.insert(0, '.'); from eukfig import config; print(config.load().cluster.get('ssh_host', ''))")
RES=$(python -c "import sys; sys.path.insert(0, '.'); from eukfig import config; print(config.load().cluster_results())")
[ -f "$OUT/FastOMA_HOGs.orthoxml" ] || { echo "not found: $OUT/FastOMA_HOGs.orthoxml (check cluster.fastoma_out_folder in config/paths.yaml)"; exit 1; }
echo "dataset $TAG"
echo "hogs    $HOGS"
echo "run     $OUT"
echo "tables  $RES"
DEP=()
if [ "$HOGS" != fastoma ]; then
  JID=$(sbatch --parsable pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch)
  echo "re-rooting job $JID (the other jobs wait for it)"
  DEP=(--dependency="afterok:${JID%%;*}")
fi
for f in $FILTERS; do
  mem=${MEM_UNFILTERED:-180G}
  [ "$f" = unfiltered ] || mem=${MEM_FILTERED:-120G}
  sbatch ${DEP[@]+"${DEP[@]}"} --mem="$mem" --job-name="eukfig_${f}" pipeline/02_hogs_ancestral_genomes/run_intermediate.sbatch "$f"
done
sbatch ${DEP[@]+"${DEP[@]}"} pipeline/02_hogs_ancestral_genomes/run_profiles.sbatch
echo
echo "when the jobs are done, on the laptop:"
echo "  rsync -av ${HOST:-$(hostname)}:$RES/ data/intermediate/$TAG/"
