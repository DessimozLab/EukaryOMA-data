#!/usr/bin/env bash
# Steps 3 and 5 of the annotation-quality benchmark (omark_eukaryoma/README.md): omamer search + OMArk on the
# panel's proteomes against one omamer database (oma: the OMA database LUCA.h5; euk: the EukaryOMA database of
# nf-oma-browser-build). One SLURM array task per chunk of proteomes: the task concatenates its proteomes (ids
# prefixed with <k>__), runs one omamer search (the database is loaded once), splits the result per proteome, then
# runs OMArk on each. Finished proteomes are skipped, so a rerun only does what is missing.
#
#   sbatch --array=1-20 -c 8 --mem 96G -t 24:00:00 --wrap \
#       "bash omark_eukaryoma/run_omark.sh OUT --db oma=/path/LUCA.h5 --chunks 20 -e /path/taxa.sqlite"
#   bash omark_eukaryoma/run_omark.sh OUT --db euk=/path/EukaryOMA.h5 --only LUK_Toxoplasma_gondii   # one, no SLURM
#   sbatch --array=1-20 -c 2 --mem 64G -t 24:00:00 --wrap "bash omark_eukaryoma/run_omark.sh OUT \
#       --db euk_eukaryota=/path/EukaryOMA.h5 --placements euk --rank domain --chunks 20 -e /path/taxa.sqlite"
#       (the control at the Eukaryota level: OMArk again on the placements of the euk run, no omamer search)
#
# OUT: the folder of proteomes.sh (OUT/proteomes.tsv: name, set, fasta). Options:
#   --db LABEL=FILE    the omamer database and the label of its results (oma, euk, euk_hidden, ...)
#   -e FILE            ete3 taxa.sqlite for OMArk (omark -e). Compute nodes without internet need it, and it must be
#                      at least as recent as the database's TaxIDs (db_info.py checks; default ~/.etetoolkit/taxa.sqlite)
#   --omamer CMD       omamer command (default: omamer; 2.1.2 reads 2.0 and 2.1 databases)
#   --omark CMD        omark command (default: omark; 0.5.0)
#   --list FILE        other proteomes (name, set, fasta), e.g. the simulations' variants.tsv
#   --sets LIST        only these panel sets (default: all rows of the list)
#   --chunks N / --only NAME   as run_busco.sh
#   --og-fasta         also write OMArk's per-clade FASTA files (omark -of; for contamination checks)
#   --rank RANK        omark -r RANK: the highest clade of that NCBI rank above the query, instead of the narrowest
#                      with >= 5 species (domain = Eukaryota in NCBI dumps from 2025, superkingdom before)
#   --placements LAB   OMArk on the omamer files of the run LAB (OUT/omark/LAB, the same --db file), linked instead
#                      of searching again
# A run goes on only with its first --db file (or a TaxID-patched copy of it: patch_db_taxonomy.py, which OMArk 0.5 may
# need when a proteome stops with TypeError) and its first --rank/--placements; OUT/omark/<label>/database.txt records them.
# Output: OUT/omark/<label>/<name>/<name>.omamer (omamer search, one row per protein: top_n_fams 1) and OMArk's
# files <name>.sum, .omq (conserved HOGs by status), .ump (proteins by class), .tax, _detailed_summary.txt, .png/.pdf.
# OMArk runs in its automatic mode (no -t): the query taxon is detected from the placements, and both databases are
# run alike. OMArk has no option naming its clade (-r only sets an NCBI rank; README, "What the scripts rely on").
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:?give the output folder of proteomes.sh}; shift
LABEL=""; DB=""; ETE="$HOME/.etetoolkit/taxa.sqlite"; OMAMER=omamer; OMARK=omark; LIST=""; SETS=""; CHUNKS=1; ONLY=""
OGF=0; CPUS=${SLURM_CPUS_PER_TASK:-4}; TASK=${SLURM_ARRAY_TASK_ID:-1}; RANK=""; PL=""
while [ $# -gt 0 ]; do
  case "$1" in
    --db) [[ "$2" == *=* ]] || { echo "--db $2: give it as LABEL=FILE" >&2; exit 1; }; LABEL=${2%%=*}; DB=${2#*=}; shift 2;;
    -e) ETE=$2; shift 2;;
    --omamer) OMAMER=$2; shift 2;;
    --omark) OMARK=$2; shift 2;;
    --list) LIST=$2; shift 2;;
    --sets) SETS=$2; shift 2;;
    --chunks) CHUNKS=$2; shift 2;;
    --only) ONLY=$2; shift 2;;
    --og-fasta) OGF=1; shift;;
    --rank) RANK=$2; shift 2;;
    --placements) PL=$2; shift 2;;
    -h|--help) sed -n '2,34p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
[ -n "$LABEL" ] || { echo "give the database as --db LABEL=FILE" >&2; exit 1; }
[[ "$LABEL" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "--db $LABEL=...: LABEL takes letters, digits, _ . - only" >&2; exit 1; }
[ -n "$DB" ] || { echo "--db $LABEL=: no file after '=' (was the variable empty when the job was submitted?)" >&2; exit 1; }
[ -s "$DB" ] || { echo "--db $LABEL=$DB: no such file, or empty" >&2; exit 1; }
[ -s "$ETE" ] || log "warning: no ete3 taxa.sqlite at $ETE; OMArk will try to download the NCBI taxonomy"
LIST=${LIST:-$OUT/proteomes.tsv}
[ -s "$LIST" ] || { echo "no proteome list $LIST (run proteomes.sh first)" >&2; exit 1; }
same_db() {   # $1 recorded, $2 given: the same file, or $2 a copy of $1 with patched TaxIDs (patch_db_taxonomy.py: $2.source)
  local a b s
  a=$(readlink -f "$1" 2>/dev/null); a=${a:-$1}; b=$(readlink -f "$2" 2>/dev/null); b=${b:-$2}
  [ "$a" = "$b" ] && return 0
  s=$(head -1 "$2.source" 2>/dev/null)
  [ -n "$s" ] && { [ "$s" = "$1" ] || [ "$s" = "$a" ]; }
}
OPTS="omark options: ${RANK:+-r }${RANK:-automatic}"; PLS="placements: ${PL:+linked from omark/}${PL:-omamer search}"
undouble() {   # records from 73f1155 to 2026-11-25 wrote the value twice ("-r domaindomain", "omark/eukeuk")
  local s=${1#"$2"} h
  h=${s:0:$((${#s} / 2))}
  if [ -n "$h" ] && [ "$s" = "$h$h" ]; then printf '%s%s' "$2" "$h"; else printf '%s' "$1"; fi
}
if [ -n "$PL" ]; then   # the placements must come from the same database file
  [ "$PL" != "$LABEL" ] || { echo "--placements must name another run than --db $LABEL" >&2; exit 1; }
  [ -d "$OUT/omark/$PL" ] || { echo "no $OUT/omark/$PL: run OMArk with --db $PL=... first" >&2; exit 1; }
  pdb=$(head -1 "$OUT/omark/$PL/database.txt" 2>/dev/null)
  same_db "$pdb" "$DB" || { echo "the placements of omark/$PL come from ${pdb:-an unknown database}, not $DB" >&2; exit 1; }
fi
R="$OUT/omark/$LABEL"
if [ -s "$R/database.txt" ]; then   # a run goes on as it began: same database (or a TaxID-patched copy), same options
  rdb=$(head -1 "$R/database.txt"); ro=$(sed -n 2p "$R/database.txt"); rp=$(sed -n 3p "$R/database.txt")
  case "$ro" in "omark options: "*) ;; *) ro="omark options: automatic"; rp="placements: omamer search";; esac   # before 73f1155
  case "$ro" in "omark options: -r "*) ro=$(undouble "$ro" "omark options: -r ");; esac
  case "$rp" in "placements: linked from omark/"*) rp=$(undouble "$rp" "placements: linked from omark/");; esac
  same_db "$rdb" "$DB" || { echo "omark/$LABEL was run with $rdb, not $DB (give that file, or another label)" >&2; exit 1; }
  [ "$ro" = "$OPTS" ] && [ "$rp" = "$PLS" ] || { echo "omark/$LABEL was run with other settings ($ro; $rp)" >&2; exit 1; }
  # one line per copy, also when the array's tasks start together: the task that creates the marker writes it
  if [ "$rdb" != "$DB" ] && ! grep -qF "continued with $DB (" "$R/database.txt" \
     && ( set -C; : > "$R/.continued.$(printf '%s' "$DB" | cksum | cut -d' ' -f1)" ) 2>/dev/null; then
    if [ -s "$DB.source" ]; then note="a copy with patched TaxIDs, $DB.taxid_changes.tsv; same placements"; else note="the same file"; fi
    echo "continued with $DB ($note; from $(date +%F))" >> "$R/database.txt"
  fi
fi
mkdir -p "$R"
[ -s "$R/database.txt" ] || { echo "$DB"; echo "$OPTS"; echo "$PLS"; $OMAMER info -d "$DB" 2>&1 | head -30; } > "$R/database.txt"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/omark.XXXXXX"); trap 'rm -rf "$TMP"' EXIT

# proteomes of this task that still need omamer (no <name>.omamer) or OMArk (no <name>.sum)
i=0; : > "$TMP/todo.tsv"
while IFS=$'\t' read -r name set fasta rest; do
  [ "$name" = name ] && continue
  i=$((i + 1))
  if [ -n "$ONLY" ]; then [ "$name" = "$ONLY" ] || continue
  elif [ $(( (i - 1) % CHUNKS + 1 )) -ne "$TASK" ]; then continue; fi
  [ -n "$SETS" ] && [[ ",$SETS," != *",$set,"* ]] && continue
  [ -s "$R/$name/$name.sum" ] && continue
  printf '%s\t%s\n' "$name" "$fasta" >> "$TMP/todo.tsv"
done < "$LIST"
n=$(wc -l < "$TMP/todo.tsv"); log "task $TASK/$CHUNKS, database $LABEL: $n proteomes to do"
[ "$n" -gt 0 ] || exit 0

# --placements: the omamer files of the run PL, linked (relative links: the omark folder can be moved as a whole)
if [ -n "$PL" ]; then
  while IFS=$'\t' read -r name fasta; do
    [ -s "$R/$name/$name.omamer" ] && continue
    [ -s "$OUT/omark/$PL/$name/$name.omamer" ] || continue
    mkdir -p "$R/$name"; ln -sfn "../../$PL/$name/$name.omamer" "$R/$name/$name.omamer"
  done < "$TMP/todo.tsv"
fi
# otherwise one omamer search for every proteome without a .omamer file
k=0; : > "$TMP/query.fa"; : > "$TMP/keys.tsv"
while IFS=$'\t' read -r name fasta; do
  k=$((k + 1)); printf '%s\t%s\n' "$k" "$name" >> "$TMP/keys.tsv"
  [ -n "$PL" ] && continue
  [ -s "$R/$name/$name.omamer" ] && continue
  case "$fasta" in *.gz) cat_=(gzip -dc);; *) cat_=(cat);; esac
  "${cat_[@]}" "$fasta" | awk -v k="$k" '/^>/ {sub(/^>[ \t]*/, ">" k "__")} {print}' >> "$TMP/query.fa"
done < "$TMP/todo.tsv"
if [ -s "$TMP/query.fa" ]; then
  log "omamer search: $(grep -c '^>' "$TMP/query.fa") proteins, $CPUS threads"
  if ! $OMAMER search -d "$DB" -q "$TMP/query.fa" -o "$TMP/all.omamer" -t "$CPUS" > "$TMP/omamer.log" 2>&1; then
    log "omamer search failed: $(tail -5 "$TMP/omamer.log" | tr '\n' ' ')"; exit 1
  fi
  # split per proteome: the comment lines and the header go to every file, the prefix <k>__ is removed
  awk -F'\t' -v OFS='\t' -v R="$R" -v keys="$TMP/keys.tsv" '
    BEGIN {while ((getline l < keys) > 0) {split(l, a, "\t"); nm[a[1]] = a[2]}}
    /^!/ {head = head $0 "\n"; next}
    $1 == "qseqid" {head = head $0 "\n"; next}
    {p = index($1, "__"); k = substr($1, 1, p - 1); $1 = substr($1, p + 2)
     if (!(k in seen)) {seen[k] = 1; f[k] = R "/" nm[k] "/" nm[k] ".omamer.part"; system("mkdir -p \"" R "/" nm[k] "\"")
                        printf "%s", head > f[k]}
     print > f[k]}
    END {for (k in f) close(f[k])}' "$TMP/all.omamer"
  while IFS=$'\t' read -r k name; do
    [ -s "$R/$name/$name.omamer.part" ] && mv "$R/$name/$name.omamer.part" "$R/$name/$name.omamer"
  done < "$TMP/keys.tsv"
fi

# OMArk on each proteome
ok=0; fail=0; rargs=()
[ -n "$RANK" ] && rargs=(-r "$RANK")
while IFS=$'\t' read -r name fasta; do
  d="$R/$name"
  [ -s "$d/$name.omamer" ] || { log "$name: no omamer output${PL:+ in omark/$PL (not run yet?)}"; fail=$((fail + 1)); continue; }
  extra=()
  if [ "$OGF" = 1 ]; then
    case "$fasta" in *.gz) gzip -dc "$fasta" > "$TMP/$name.fa"; extra=(-of "$TMP/$name.fa");; *) extra=(-of "$fasta");; esac
  fi
  if $OMARK -f "$d/$name.omamer" -d "$DB" -o "$d" -e "$ETE" ${rargs[@]+"${rargs[@]}"} ${extra[@]+"${extra[@]}"} \
       > "$d/omark.log" 2>&1 && [ -s "$d/$name.sum" ]; then
    ok=$((ok + 1))
  else
    log "$name: OMArk failed: $(tail -3 "$d/omark.log" | tr '\n' ' ')"; fail=$((fail + 1))
  fi
  rm -f "$TMP/$name.fa"
done < "$TMP/todo.tsv"
log "task $TASK/$CHUNKS, database $LABEL: OMArk done for $ok proteomes, $fail failed"
