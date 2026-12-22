#!/usr/bin/env bash
# Duplication audit of a FastOMA run (dup_audit.py): where the duplications that pyham's phylostratigraphy counts on
# selected branches come from. Output folder packed into <out>.tar.gz.
#
#   sbatch dup_audit.sbatch --run <FastOMA run folder> [options]   (recommended)
#   bash run_dup_audit.sh --run <FastOMA run folder> [options]
#
# Options:
#   --run DIR         folder of the run: its Nextflow work folder is found inside (DIR itself, or DIR[/*[/*]]/work)
#   -w DIR            the Nextflow work folder itself (instead of --run)
#   -o DIR            output folder (default: ./dup_audit_<date>)
#   --rh DIR          infer_roothogs task dir   (skip auto-detection)
#   --cs DIR          collect_subhogs task dir  (skip auto-detection)
#   --orthoxml F      orthoXML (default: <cs>/FastOMA_HOGs.orthoxml or the published copy of the same run)
#   --roothogs F      RootHOGs.tsv (default <cs>/RootHOGs.tsv); with a re-rooted orthoXML, the one of reroot_roothogs.py
#   --filters LIST    'unfiltered' and/or CompletenessScore thresholds (default unfiltered,0.3)
#   --branches LIST   child nodes of the audited branches (default: dup_audit.py's list around Metazoa)
#   --jobs N          pyham worker processes (default: $SLURM_CPUS_PER_TASK or 4)
#   --python P        python interpreter with pyham, lxml, ete3, numpy (default python3)
# Every examples/*.tsv of the kit (label, taxid, md5; e.g. the members of a website HOG) is located in the run.

set -u
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/run_paths.sh" || { echo "run_paths.sh is missing next to $0" >&2; exit 1; }
RUN_DIR=""; NF_WORK=""; OUT=""; RH=""; CS=""; OXML=""; ROOTHOGS=""; PY=python3; FILTERS="unfiltered,0.3"; BRANCHES=""; JOBS=${SLURM_CPUS_PER_TASK:-4}
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN_DIR=$2; shift 2;;
    -w) NF_WORK=$2; shift 2;;
    -o) OUT=$2; shift 2;;
    --rh) RH=$2; shift 2;;
    --cs) CS=$2; shift 2;;
    --orthoxml) OXML=$2; shift 2;;
    --roothogs) ROOTHOGS=$2; shift 2;;
    --filters) FILTERS=$2; shift 2;;
    --branches) BRANCHES=$2; shift 2;;
    --jobs) JOBS=$2; shift 2;;
    --python) PY=$2; shift 2;;
    -h|--help) sed -n '2,21p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
"$PY" -c "import pyham, lxml, ete3, numpy" 2>/dev/null || { echo "$PY needs pyham, lxml, ete3 and numpy (e.g. conda activate eukaryoma)" >&2; exit 1; }
locate_run
TREE=$(ls "$CS"/species_tree_checked.nwk "$RH"/species_tree_checked.nwk 2>/dev/null | head -1)
[ -n "$TREE" ] || { echo "species_tree_checked.nwk not found in $CS or $RH" >&2; exit 1; }
OXML=${OXML:-$CS/FastOMA_HOGs.orthoxml}
if [ ! -e "$OXML" ]; then
  log "no orthoXML in the collect_subhogs task folder; looking for the published one"
  OXML=$(published_oxml) || { echo "orthoXML of this run not found: pass --orthoxml /path/to/FastOMA_HOGs.orthoxml" >&2; exit 1; }
  log "using $OXML (its RootHOGs.tsv is identical to the work folder's)"
fi
OUT=${OUT:-$PWD/dup_audit_$(date +%Y%m%d_%H%M)}
mkdir -p "$OUT"
EX=""
if ls "$HERE"/examples/*.tsv > /dev/null 2>&1; then
  EX="$OUT/examples_input.tsv"
  awk 'FNR == 1 && NR != 1 {next} {print}' "$HERE"/examples/*.tsv > "$EX"
fi
{ echo "run folder     : ${RUN_DIR:-}"; echo "work folder    : ${NF_WORK:-}"; echo "run name       : $(run_name)"
  echo "infer_roothogs : $RH"; echo "collect_subhogs: $CS"; echo "orthoXML       : $OXML"; echo "RootHOGs.tsv   : ${ROOTHOGS:-$CS/RootHOGs.tsv}"
  echo "species tree   : $TREE"
  echo "filters        : $FILTERS"; echo "examples       : ${EX:-none}"
  echo "kit commit     : $(git -C "$HERE" rev-parse --short HEAD 2>/dev/null)"
  echo "kit version    : $(git -C "$HERE" describe --tags --always --dirty 2>/dev/null)"; } | tee "$OUT/run_paths.txt" >&2
cp "$TREE" "$OUT/species_tree_checked.nwk"

ARGS=(--orthoxml "$OXML" --tree "$TREE" --out "$OUT" --roothogs-tsv "${ROOTHOGS:-$CS/RootHOGs.tsv}" --hogmaps "$RH/hogmaps"
      --proteomes "$RH/proteome" --oma-shared "$HERE/oma_shared/oma_shared_main.tsv.gz" --filters "$FILTERS" --jobs "$JOBS")
[ -n "$BRANCHES" ] && ARGS+=(--branches "$BRANCHES")
[ -n "$EX" ] && ARGS+=(--examples "$EX")
if [ -n "$NF_WORK" ]; then   # FastOMA's own fragment detection (logged, then ignored) in the subHOG tasks
  log "collecting 'found fragments' lines of the infer_subhogs task logs"
  find "$NF_WORK" -mindepth 3 -maxdepth 3 -name .command.sh -exec grep -l -- fastoma-infer-subhogs {} + 2>/dev/null \
    | xargs -r -n1 dirname | while read -r d; do grep -h "found fragments:" "$d"/.command.err 2>/dev/null \
      || grep -h "found fragments:" "$d"/.command.log 2>/dev/null; done | sed -E 's/ with .*$//' | gzip > "$OUT/fastoma_fragments.txt.gz"
  ARGS+=(--fastoma-fragments "$OUT/fastoma_fragments.txt.gz")
fi
log "running dup_audit.py (log: $OUT/dup_audit.log)"
TIMER=""
/usr/bin/time -v true > /dev/null 2>&1 && TIMER="/usr/bin/time -v"   # GNU time: peak memory in the log
$TIMER "$PY" "$HERE/dup_audit.py" "${ARGS[@]}" 2> >(tee "$OUT/dup_audit.log" >&2)
rc=$?
tar -czf "$OUT.tar.gz" -C "$(dirname "$OUT")" "$(basename "$OUT")"
log "exit code $rc"
cat >&2 <<EOF

folder : $OUT
archive: $OUT.tar.gz  [$(ls -lh "$OUT.tar.gz" | awk '{print $5}')]
copy to your laptop, into reports/$(run_name)/ (use the login node name if a compute node is shown):
  scp $(hostname):$OUT.tar.gz .
EOF
exit $rc
