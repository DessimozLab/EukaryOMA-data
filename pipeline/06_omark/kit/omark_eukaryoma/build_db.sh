#!/usr/bin/env bash
# Step 4a of the annotation-quality benchmark (omark_eukaryoma/README.md): the EukaryOMA omamer database, built by hand
# from the outputs of nf-oma-browser-build. The pipeline's own build (OMAMER_BUILD, --omamer_levels) crashed with
# omamer 2.1.0. This runs the same command with omamer from the branch 3-pr-merge (setup_venv.sh):
#   omamer mkdb --oma_path <data> --min_fam_size 6 --min_fam_completeness 0.5 --logic OR --k 6
# Root taxon: the species tree's root, unless --root is given (the pipeline used the --omamer_levels name).
#
# Before mkdb, in FILE.oma_path/ (OmaServer.h5 linked, speciestree.nwk rewritten):
#   - newick_quotes.py: pyoma puts names with spaces in double quotes, which the branch's tree reader (Bio.Phylo) cuts
#     into pieces; the copy has them in single quotes;
#   - check_oma_path.py (seconds): the names mkdb will match, read with omamer's own reader, against OmaServer.h5.
#
#   bash omark_eukaryoma/build_db.sh --browser <outdir> -o $B/EukaryOMA.h5 --check      # login node: checks only
#   sbatch -c 8 --mem 300G -t 48:00:00 --wrap "bash omark_eukaryoma/build_db.sh --browser <outdir> -o $B/EukaryOMA.h5"
#
# Options:
#   --browser DIR    the pipeline's output folder holding data/OmaServer.h5 and data/speciestree.nwk (or that data/)
#   -o FILE          the new database (refused if it exists, unless --force)
#   --check          stop after the checks (no mkdb)
#   --root LEVEL     root taxon (default: the tree's root)
#   --hidden FILE    taxa whose k-mers are left out of the index (omamer --hidden_taxa; holdout_db.sh makes the list)
#   -t N             threads (default: SLURM_CPUS_PER_TASK, else 1); mkdb's k-mer table steps use them (numba)
#   --omamer CMD     default: omamer (on PATH: activate the venv of setup_venv.sh)
#   --force          overwrite FILE
# Writes FILE, FILE.build.txt (inputs, omamer version and source, checks, settings, time and peak memory, omamer info),
# FILE.mkdb.log (omamer's log) and FILE.oma_path/.
# Memory: about 18 bytes per residue of the families kept (suffix array + k-mer table arrays), plus the tables.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BR=""; OUTDB=""; ROOT=""; HIDDEN=""; THREADS=${SLURM_CPUS_PER_TASK:-1}; OMAMER=omamer; FORCE=0; CHECK=0
while [ $# -gt 0 ]; do
  case "$1" in
    --browser) BR=${2%/}; shift 2;;
    -o) OUTDB=$2; shift 2;;
    --check) CHECK=1; shift;;
    --root) ROOT=$2; shift 2;;
    --hidden) HIDDEN=$2; shift 2;;
    -t) THREADS=$2; shift 2;;
    --omamer) OMAMER=$2; shift 2;;
    --force) FORCE=1; shift;;
    -h|--help) sed -n '2,29p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
[ -n "$BR" ] && [ -n "$OUTDB" ] || { echo "give --browser DIR and -o FILE (-h for help)" >&2; exit 1; }
D=$BR; [ -s "$BR/data/OmaServer.h5" ] && D=$BR/data
[ -s "$D/OmaServer.h5" ] && [ -s "$D/speciestree.nwk" ] || { echo "no OmaServer.h5 + speciestree.nwk in $BR(/data)" >&2; exit 1; }
if [ -e "$OUTDB" ] && [ "$CHECK" = 0 ]; then
  [ "$FORCE" = 1 ] || { echo "$OUTDB exists: remove it or give --force" >&2; exit 1; }
  rm -f "$OUTDB"
fi
[ -z "$HIDDEN" ] || [ -s "$HIDDEN" ] || { echo "no hidden-taxa file $HIDDEN" >&2; exit 1; }
command -v "${OMAMER%% *}" > /dev/null || { echo "$OMAMER not found: source the venv of setup_venv.sh first" >&2; exit 1; }
mkdir -p "$(dirname "$OUTDB")"
export HDF5_USE_FILE_LOCKING=FALSE   # one writer; locking fails on some cluster file systems
OPY="$(dirname "$(command -v "${OMAMER%% *}")")/python"   # the venv's python: omamer's reader, omamer's source
PYX=python3; [ -x "$OPY" ] && PYX=$OPY
md5() { { md5sum "$1" 2>/dev/null || md5 -q "$1" 2>/dev/null; } | cut -c1-32; }

# the inputs as mkdb will read them: OmaServer.h5 linked, the tree with single quotes
STAGE="$OUTDB.oma_path"
mkdir -p "$STAGE"
ln -sfn "$(cd "$D" && pwd -P)/OmaServer.h5" "$STAGE/OmaServer.h5"
"$PYX" "$HERE/newick_quotes.py" "$D/speciestree.nwk" "$STAGE/speciestree.nwk" 2> "$OUTDB.check.txt"
rc=$?
if [ "$rc" = 0 ]; then
  "$PYX" "$HERE/check_oma_path.py" --oma-path "$STAGE" ${ROOT:+--root "$ROOT"} >> "$OUTDB.check.txt" 2>&1
  rc=$?
fi
cat "$OUTDB.check.txt" >&2
INFO="$OUTDB.build.txt"
{ echo "date        : $(date '+%F %T') on $(hostname)"
  echo "omamer      : $($OMAMER -v 2>&1 | tail -1) ($(command -v "${OMAMER%% *}"))"
  [ -x "$OPY" ] && echo "source      : $("$OPY" -m pip freeze 2>/dev/null | grep -i '^omamer' || echo unknown)"
  echo "OmaServer.h5: $(ls -lL "$D/OmaServer.h5" | awk '{print $5, $6, $7, $8}') $D/OmaServer.h5"
  echo "tree        : $(md5 "$D/speciestree.nwk") $D/speciestree.nwk"
  echo "tree, read  : $(md5 "$STAGE/speciestree.nwk") $STAGE/speciestree.nwk (names in single quotes)"
  echo "root taxon  : ${ROOT:-root of the species tree}"
  echo "hidden taxa : ${HIDDEN:-none}"
  echo "threads     : $THREADS"
  echo "--- checks (exit code $rc)"; cat "$OUTDB.check.txt"; } > "$INFO"
if [ "$rc" != 0 ]; then
  log "the checks failed (exit code $rc): mkdb not started; see $OUTDB.check.txt"; exit "$rc"
fi
if [ "$CHECK" = 1 ]; then
  log "checks passed; --check: mkdb not started"; exit 0
fi
args=(--db "$OUTDB" --oma_path "$STAGE" --min_fam_size 6 --min_fam_completeness 0.5 --logic OR --k 6
      -t "$THREADS" --log_level info)
[ -n "$ROOT" ] && args+=(--root_taxon "$ROOT")
[ -n "$HIDDEN" ] && args+=(--hidden_taxa "$HIDDEN")
echo "command     : $OMAMER mkdb ${args[*]}" >> "$INFO"
TIMER=(); [ -x /usr/bin/time ] && /usr/bin/time -v true > /dev/null 2>&1 && TIMER=(/usr/bin/time -v -o "$OUTDB.time.txt")
log "omamer mkdb started (log: $OUTDB.mkdb.log)"
# shellcheck disable=SC2086  # OMAMER may hold a command with arguments
${TIMER[@]+"${TIMER[@]}"} $OMAMER mkdb "${args[@]}" > "$OUTDB.mkdb.log" 2>&1
rc=$?
tail -n 5 "$OUTDB.mkdb.log" >&2
if [ -s "$OUTDB.time.txt" ]; then
  grep -E "Elapsed \(wall clock\)|Maximum resident set size" "$OUTDB.time.txt" \
    | sed -E 's/^[[:space:]]*/time        : /' >> "$INFO"
  rm -f "$OUTDB.time.txt"
fi
echo "exit code   : $rc" >> "$INFO"
if [ "$rc" != 0 ]; then
  rm -f "$OUTDB"   # this run's partial database (an existing one was refused or removed above)
  log "omamer mkdb failed (exit code $rc), partial database removed: see $OUTDB.mkdb.log and $INFO"; exit "$rc"
fi
{ echo "--- omamer info"; $OMAMER info -d "$OUTDB" 2>&1; } >> "$INFO"
log "done: $OUTDB ($(du -h "$OUTDB" | cut -f1)); details in $INFO"
