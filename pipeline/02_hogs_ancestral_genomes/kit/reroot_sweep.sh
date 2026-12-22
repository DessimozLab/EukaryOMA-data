#!/usr/bin/env bash
# Re-rooting parameter sweep on one run (README 3.26). For each setting MIN_FRAC:MIN_SPECIES of the re-rooting rule
# (orthoxml_reroot.py, the rule of root_balance.py): reroot.sh, the RootHOGs.tsv of the re-rooted orthoXML and its
# duplication audit (reroot_reports.sh --steps audit, with pyham_fix.py), and the rootHOG rows of the 11 OMA genomes;
# then one HOG benchmark over the run and every setting. On SLURM: one job per setting, and a last job after all of them
# that packs what reroot_sweep_report.py needs into <out>.tar.gz (no orthoXML, no RootHOGs.tsv). Eukaryoma environment.
#
#   bash reroot_sweep.sh --run <FastOMA run folder> --audit dup_audit_e85f9oWLKo -o reroot_sweep_e85f9oWLKo
#
# Options: --run DIR / -w DIR (as run_families.sh); --audit DIR (the run's own dup_audit folder, the 'before' of the
# benchmark and of the report); --settings LIST (default "0.01:2 0.02:2 0.05:2 0.1:2 0.2:2 0.05:1 0.05:3"; 0.05:2 is the
# default rule); --orthoxml FILE (default: the run's published orthoXML); -o DIR (default ./reroot_sweep_<run>_<date>);
# --clean (delete each setting's re-rooted orthoXML after its audit, and the RootHOGs.tsv files after the benchmark;
# otherwise each setting keeps about the size of the run's orthoXML on disk); --time T / --mem M / --cpus N (per setting
# job, default 12:00:00, 64G, 8); --dry-run (print the sbatch commands); --local (no SLURM: every step here, in turn).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/run_paths.sh" || { echo "run_paths.sh is missing next to $0" >&2; exit 1; }
RUN_DIR=""; NF_WORK=""; RH=""; CS=""; AUDIT=""; OX=""; OUT=""; SETTINGS="0.01:2 0.02:2 0.05:2 0.1:2 0.2:2 0.05:1 0.05:3"
CLEAN=0; TIME=12:00:00; MEM=64G; CPUS=8; MODE=submit; ONE=""
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN_DIR=$2; shift 2;;
    -w) NF_WORK=$2; shift 2;;
    --audit) AUDIT=${2%/}; shift 2;;
    --settings) SETTINGS=$2; shift 2;;
    --orthoxml) OX=$2; shift 2;;
    -o) OUT=$2; shift 2;;
    --clean) CLEAN=1; shift;;
    --time) TIME=$2; shift 2;;
    --mem) MEM=$2; shift 2;;
    --cpus) CPUS=$2; shift 2;;
    --dry-run) MODE=dry; shift;;
    --local) MODE=local; shift;;
    --one) MODE=one; ONE=$2; shift 2;;     # internal: one setting (a SLURM job)
    --final) MODE=final; shift;;          # internal: benchmark and archive (the last SLURM job)
    -h|--help) sed -n '2,17p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
for s in $SETTINGS; do
  [[ "$s" =~ ^[0-9.]+:[0-9]+$ ]] || { echo "setting '$s' is not MIN_FRAC:MIN_SPECIES" >&2; exit 1; }
done
[ -s "$AUDIT/roothogs.tsv.gz" ] || { echo "--audit: the run's dup_audit folder (roothogs.tsv.gz) is needed" >&2; exit 1; }
AUDIT=$(cd "$AUDIT" && pwd)
RUNARG=(--run "$RUN_DIR"); [ -z "$RUN_DIR" ] && RUNARG=(-w "$NF_WORK")
locate_run
OUT=${OUT:-$PWD/reroot_sweep_$(run_name)_$(date +%Y%m%d_%H%M)}
mkdir -p "$OUT" && OUT=$(cd "$OUT" && pwd)
[ -n "$OX" ] && OX=$(cd "$(dirname "$OX")" && pwd)/$(basename "$OX")
OMA11=$'\t(HUMAN|AMPQE|CAEEL|CHLRE|DANRE|DROME|MNELE|MONBE|NEMVE|TRIAD|YEAST)[0-9]'
tag() { echo "f${1%%:*}_s${1##*:}"; }

one_setting() {   # $1 = MIN_FRAC:MIN_SPECIES
  local t D
  t=$(tag "$1"); D="$OUT/$t"; mkdir -p "$D"; rm -f "$D/DONE"
  log "$t: re-rooting (--min-frac ${1%%:*} --min-species ${1##*:})"
  bash "$HERE/reroot.sh" "${RUNARG[@]}" ${OX:+--orthoxml "$OX"} --min-frac "${1%%:*}" --min-species "${1##*:}" \
    -o "$D/reroot" || return 1
  log "$t: RootHOGs.tsv and duplication audit of the re-rooted orthoXML"
  bash "$HERE/reroot_reports.sh" "${RUNARG[@]}" --reroot "$D/reroot" --steps audit --jobs "$CPUS" -o "$D/reports" || return 1
  { grep -E "$OMA11" "$D/reports/RootHOGs.tsv" || true; } | gzip > "$D/oma11_rows.tsv.gz"
  [ "$CLEAN" = 1 ] && rm -f "$D/reroot/FastOMA_HOGs.orthoxml"
  touch "$D/DONE"
}

final() {
  local s t D A rc=0 ARGS
  mkdir -p "$OUT/before/dup_audit"
  for f in branch_counts.tsv branch_counts_by_origin.tsv roothogs.tsv.gz run_info.txt run_paths.txt species_tree_checked.nwk; do
    [ -e "$AUDIT/$f" ] && cp "$AUDIT/$f" "$OUT/before/dup_audit/"
  done
  { grep -E "$OMA11" "$CS/RootHOGs.tsv" || true; } | gzip > "$OUT/before/oma11_rows.tsv.gz"
  ARGS=(--run before "${RUN_DIR:-$NF_WORK}" "$AUDIT")
  for s in $SETTINGS; do
    t=$(tag "$s"); D="$OUT/$t"; A=$(ls -d "$D"/reports/dup_audit_*_reroot 2>/dev/null | head -1)
    if [ -e "$D/DONE" ] && [ -n "$A" ] && [ -s "$D/reports/RootHOGs.tsv" ]; then
      ARGS+=(--run "$t" "${RUN_DIR:-$NF_WORK}" "$A" --roothogs "$t" "$D/reports/RootHOGs.tsv")
    else
      log "$t is incomplete (see $D): left out"; rc=1
    fi
  done
  log "HOG benchmark of the run and the settings"
  bash "$HERE/run_hog_benchmark.sh" "${ARGS[@]}" -o "$OUT/hog_benchmark" || rc=1
  tar -czf "$OUT.tar.gz" --exclude='*.orthoxml' --exclude='RootHOGs.tsv' --exclude='events.tsv.gz' \
    --exclude='event_genes.tsv.gz' --exclude='event_features.tsv.gz' --exclude='fastoma_fragments.txt.gz' \
    --exclude='*.tar.gz' -C "$(dirname "$OUT")" "$(basename "$OUT")"
  [ "$CLEAN" = 1 ] && rm -f "$OUT"/*/reports/RootHOGs.tsv
  log "exit code $rc; copy $OUT.tar.gz [$(ls -lh "$OUT.tar.gz" | awk '{print $5}')] to the laptop (reports/<run>/)"
  return $rc
}

case "$MODE" in
  one) one_setting "$ONE"; exit $?;;
  final) final; exit $?;;
esac
{ echo "run folder : ${RUN_DIR:-$NF_WORK}"; echo "orthoXML   : ${OX:-published}"; echo "audit      : $AUDIT"
  echo "settings   : $SETTINGS"; echo "kit commit : $(git -C "$HERE" rev-parse --short HEAD 2>/dev/null)"; } | tee "$OUT/sweep_info.txt" >&2
if [ "$MODE" = local ]; then
  rc=0
  for s in $SETTINGS; do one_setting "$s" || { log "$(tag "$s") failed"; rc=1; }; done
  final || rc=1
  exit $rc
fi
PASS=("${RUNARG[@]}" --audit "$AUDIT" --settings "$SETTINGS" -o "$OUT" --cpus "$CPUS")
[ -n "$OX" ] && PASS+=(--orthoxml "$OX")
[ "$CLEAN" = 1 ] && PASS+=(--clean)
Q=$(printf '%q ' "${PASS[@]}"); SELF=$(printf '%q' "$HERE/reroot_sweep.sh")
ids=()
for s in $SETTINGS; do
  t=$(tag "$s"); mkdir -p "$OUT/$t"
  cmd=(sbatch --parsable -J "rsweep_$t" -t "$TIME" --mem "$MEM" -c "$CPUS" -o "$OUT/$t/slurm_%j.log" --wrap "bash $SELF --one $s $Q")
  if [ "$MODE" = dry ]; then printf '%q ' "${cmd[@]}"; echo; continue; fi
  id=$("${cmd[@]}") || { echo "sbatch failed for $t" >&2; exit 1; }
  ids+=("${id%%;*}"); log "$t: job ${id%%;*}"
done
dep="--dependency=afterany:$(IFS=:; echo "${ids[*]:-<setting jobs>}")"
cmd=(sbatch --parsable -J rsweep_final "$dep" -t 6:00:00 --mem 96G -c 1 -o "$OUT/final_slurm_%j.log" --wrap "bash $SELF --final $Q")
if [ "$MODE" = dry ]; then printf '%q ' "${cmd[@]}"; echo; exit 0; fi
id=$("${cmd[@]}") || { echo "sbatch failed for the last job" >&2; exit 1; }
log "last job ${id%%;*} (benchmark and archive) runs after the settings; it writes $OUT.tar.gz"
