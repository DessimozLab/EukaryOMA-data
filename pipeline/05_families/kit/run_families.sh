#!/usr/bin/env bash
# Compare the families of families.tsv between the OMA database and a FastOMA run (Nextflow).
# One report folder per family + SUMMARY.md, packed into <out>.tar.gz.
#
#   sbatch run_families.sbatch --run <FastOMA run folder> [options]   (recommended)
#   bash run_families.sh --run <FastOMA run folder> [options]
#
# Options:
#   --run DIR       folder of the run: its Nextflow work folder is found inside (DIR itself, or DIR[/*[/*]]/work)
#   -w DIR          the Nextflow work folder itself (instead of --run)
#   -o DIR          output folder (default: ./family_reports_<date>)
#   --only LIST     comma-separated family names (default: all rows of families.tsv)
#   --families F    family table (default: families.tsv next to this script)
#   --rh DIR        infer_roothogs task dir   (skip auto-detection)
#   --cs DIR        collect_subhogs task dir  (skip auto-detection)
#   --orthoxml F    orthoXML (default <cs>/FastOMA_HOGs.orthoxml or the published copy); "none" skips the level-by-level section
#   --roothogs F    RootHOGs.tsv (default <cs>/RootHOGs.tsv); with a re-rooted orthoXML, the one of reroot_roothogs.py
#   --python P      python interpreter (default python3)
# The first run streams the whole orthoXML (slow); the extract is cached next to this script and reused.

set -u
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/run_paths.sh" || { echo "run_paths.sh is missing next to $0" >&2; exit 1; }
RUN_DIR=""; NF_WORK=""; OUT=""; ONLY=""; FAMS="$HERE/families.tsv"; RH=""; CS=""; OXML=""; ROOTHOGS=""; PY=python3
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN_DIR=$2; shift 2;;
    -w) NF_WORK=$2; shift 2;;
    -o) OUT=$2; shift 2;;
    --only) ONLY=$2; shift 2;;
    --families) FAMS=$2; shift 2;;
    --rh) RH=$2; shift 2;;
    --cs) CS=$2; shift 2;;
    --orthoxml) OXML=$2; shift 2;;
    --roothogs) ROOTHOGS=$2; shift 2;;
    --python) PY=$2; shift 2;;
    -h|--help) sed -n '2,20p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
locate_run
TREE=$(ls "$CS"/species_tree_checked.nwk "$RH"/species_tree_checked.nwk 2>/dev/null | head -1)
[ -z "$TREE" ] && [ -n "$NF_WORK" ] && TREE=$(find "$NF_WORK" -mindepth 3 -maxdepth 3 -name species_tree_checked.nwk 2>/dev/null | head -1)
OXML=${OXML:-$CS/FastOMA_HOGs.orthoxml}
if [ "$OXML" != "none" ] && [ ! -e "$OXML" ]; then
  log "no orthoXML in the collect_subhogs task folder; looking for the published one"
  if OXML=$(published_oxml); then log "using $OXML (its RootHOGs.tsv is identical to the work folder's)"
  else OXML=none; log "WARNING: orthoXML of this run not found -> section D (level by level) skipped; pass --orthoxml /path/to/FastOMA_HOGs.orthoxml"
  fi
fi
OUT=${OUT:-$PWD/family_reports_$(date +%Y%m%d_%H%M)}
mkdir -p "$OUT"

ISO_ARGS=()
[ -d "$RH/selected_isoforms" ] && ISO_ARGS+=(--selected-isoforms "$RH/selected_isoforms")
[ -d "$RH/splice" ] && ISO_ARGS+=(--splice "$RH/splice")
OX_ARGS=()
[ "$OXML" != "none" ] && [ -e "$OXML" ] && OX_ARGS+=(--orthoxml "$OXML")
[ -n "$TREE" ] && OX_ARGS+=(--species-tree "$TREE")
ONLY_ARGS=()
[ -n "$ONLY" ] && ONLY_ARGS+=(--only "$ONLY")

{ echo "run folder     : ${RUN_DIR:-}"; echo "work folder    : ${NF_WORK:-}"; echo "run name       : $(run_name)"
  echo "infer_roothogs : $RH"; echo "collect_subhogs: $CS"; echo "orthoXML       : $OXML"; echo "RootHOGs.tsv   : ${ROOTHOGS:-$CS/RootHOGs.tsv}"
  echo "species tree   : ${TREE:-none}"
  echo "isoforms       : ${ISO_ARGS[*]:-none (no selected_isoforms/splice folder; every protein is its own gene)}"; echo "kit commit     : $(git -C "$HERE" rev-parse --short HEAD 2>/dev/null)"
  echo "kit version    : $(git -C "$HERE" describe --tags --always --dirty 2>/dev/null)"; } | tee "$OUT/run_info.txt" >&2

log "running family_compare.py (see $OUT/family_compare.log)"
"$PY" "$HERE/family_compare.py" --families "$FAMS" --anchors-dir "$HERE/anchors" \
  --oma-shared "$HERE/oma_shared/oma_shared_main.tsv.gz" --taxonomy-names "$HERE/taxonomy/euk_taxid_names.tsv.gz" \
  --proteomes "$RH/proteome" --hogmaps "$RH/hogmaps" --rhog-folder "$RH/omamer_rhogs" \
  --merging "$RH/merging_rhogs.txt" --roothogs-tsv "${ROOTHOGS:-$CS/RootHOGs.tsv}" \
  ${ISO_ARGS[@]+"${ISO_ARGS[@]}"} ${OX_ARGS[@]+"${OX_ARGS[@]}"} ${ONLY_ARGS[@]+"${ONLY_ARGS[@]}"} \
  --out-dir "$OUT" --cache-dir "$HERE" \
  2> >(tee "$OUT/family_compare.log" >&2)
rc=$?
tar -czf "$OUT.tar.gz" -C "$(dirname "$OUT")" "$(basename "$OUT")"
log "exit code $rc"
cat >&2 <<EOF

summary : $OUT/SUMMARY.md
families: $OUT/families/<family>/report.md
archive : $OUT.tar.gz  [$(ls -lh "$OUT.tar.gz" | awk '{print $5}')]
copy to your laptop, into reports/$(run_name)/ (use the login node name if a compute node is shown):
  scp $(hostname):$OUT.tar.gz .
EOF
exit $rc
