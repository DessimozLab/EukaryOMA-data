#!/usr/bin/env bash
# Family reports, duplication audit and HOG benchmark of a re-rooted orthoXML (reroot.sh), to compare with the reports
# of the same run before re-rooting (README 3.24). Writes the RootHOGs.tsv of the re-rooted orthoXML
# (reroot_roothogs.py), then runs run_families.sh, run_dup_audit.sh and run_hog_benchmark.sh (the run before and after
# re-rooting) on it. Needs the eukaryoma environment (pyham, lxml, ete3, numpy). Each report is packed into its own
# <folder>.tar.gz inside the output folder.
#
#   sbatch -t 24:00:00 --mem 64G -c 8 --wrap "bash reroot_reports.sh --run <FastOMA run folder> \
#          --reroot reroot_eukaryoma_1328sp_20260929_<date> --audit dup_audit_20261015_0119"
#
# Options: --run DIR (as run_families.sh); --reroot DIR|FILE (output folder of reroot.sh, or the re-rooted orthoXML);
# --audit DIR (the run's dup_audit folder before re-rooting, for the benchmark; without it the benchmark is skipped);
# --steps LIST (comma-separated among families,audit,benchmark; default all three); --jobs N (pyham workers,
# default $SLURM_CPUS_PER_TASK or 4); -o DIR (default ./reroot_reports_<run name>_<date>).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/run_paths.sh" || { echo "run_paths.sh is missing next to $0" >&2; exit 1; }
RUN_DIR=""; NF_WORK=""; RH=""; CS=""; RR=""; AUDIT=""; STEPS="families,audit,benchmark"; JOBS=${SLURM_CPUS_PER_TASK:-4}; OUT=""
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN_DIR=$2; shift 2;;
    -w) NF_WORK=$2; shift 2;;
    --reroot) RR=$2; shift 2;;
    --audit) AUDIT=${2%/}; shift 2;;
    --steps) STEPS=$2; shift 2;;
    --jobs) JOBS=$2; shift 2;;
    -o) OUT=$2; shift 2;;
    -h|--help) sed -n '2,16p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
[ -d "$RR" ] && RR="$RR/FastOMA_HOGs.orthoxml"
[ -s "$RR" ] || { echo "give the re-rooted orthoXML (or reroot.sh's folder) with --reroot" >&2; exit 1; }
RR=$(cd "$(dirname "$RR")" && pwd)/$(basename "$RR")
locate_run
OUT=${OUT:-$PWD/reroot_reports_$(run_name)_$(date +%Y%m%d_%H%M)}
mkdir -p "$OUT" && OUT=$(cd "$OUT" && pwd)
D=$(date +%Y%m%d_%H%M)
{ echo "run folder      : ${RUN_DIR:-$NF_WORK}"; echo "re-rooted oxml  : $RR"; echo "audit before    : ${AUDIT:-none}"
  echo "steps           : $STEPS"; echo "kit commit      : $(git -C "$HERE" rev-parse --short HEAD 2>/dev/null)"; } | tee "$OUT/run_info.txt" >&2
RT="$OUT/RootHOGs.tsv"
log "RootHOGs.tsv of the re-rooted orthoXML -> $RT"
python3 "$HERE/reroot_roothogs.py" --orthoxml "$RR" --roothogs-tsv "$CS/RootHOGs.tsv" --out "$RT" 2>&1 | tee -a "$OUT/run_info.txt" >&2
[ -s "$RT" ] || { echo "reroot_roothogs.py wrote no table" >&2; exit 1; }
RUNARG=(--run "${RUN_DIR:-}"); [ -z "$RUN_DIR" ] && RUNARG=(-w "$NF_WORK")
rc=0
if [[ ",$STEPS," == *",families,"* ]]; then
  log "family reports"
  bash "$HERE/run_families.sh" "${RUNARG[@]}" --orthoxml "$RR" --roothogs "$RT" -o "$OUT/family_reports_${D}_reroot" || rc=1
fi
if [[ ",$STEPS," == *",audit,"* ]]; then
  log "duplication audit"
  bash "$HERE/run_dup_audit.sh" "${RUNARG[@]}" --orthoxml "$RR" --roothogs "$RT" --jobs "$JOBS" -o "$OUT/dup_audit_${D}_reroot" || rc=1
fi
if [[ ",$STEPS," == *",benchmark,"* ]]; then
  if [ -n "$AUDIT" ] && [ -s "$OUT/dup_audit_${D}_reroot/roothogs.tsv.gz" ]; then
    log "HOG benchmark: before and after re-rooting"
    bash "$HERE/run_hog_benchmark.sh" --run before "${RUN_DIR:-$NF_WORK}" "$AUDIT" --run reroot "${RUN_DIR:-$NF_WORK}" \
      "$OUT/dup_audit_${D}_reroot" --roothogs reroot "$RT" -o "$OUT/hog_benchmark_${D}_reroot" || rc=1
  else
    log "HOG benchmark skipped: it needs --audit and the re-rooted duplication audit"
  fi
fi
log "exit code $rc; copy $OUT/*.tar.gz to the laptop (reports/<run>/)"
exit $rc
