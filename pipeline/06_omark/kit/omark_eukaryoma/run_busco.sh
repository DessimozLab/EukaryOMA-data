#!/usr/bin/env bash
# Step 2 of the annotation-quality benchmark (omark_eukaryoma/README.md): BUSCO in protein mode on the panel's
# proteomes, with eukaryota_<series> and the panel's most specific dataset of that series. One SLURM array task per
# chunk of proteomes; finished proteomes are skipped, so a rerun only does what is missing.
#
#   sbatch --array=1-20 -c 8 --mem 16G -t 24:00:00 --wrap \
#       "bash omark_eukaryoma/run_busco.sh OUT --series odb12.2 --download /path/busco_downloads --chunks 20"
#   bash omark_eukaryoma/run_busco.sh OUT --series odb10 --busco 'apptainer exec busco_v5.8.3.sif busco' \
#       --download /path/busco_downloads --only Tgondii          # one proteome, no SLURM
#
# OUT: the folder of proteomes.sh (OUT/proteomes.tsv: name, set, fasta). Options:
#   --series odb10|odb12|odb12.2   OrthoDB series of the datasets (odb12.2 needs BUSCO >= 6.1.0; odb10 is the series
#                                  of BUSCO v5 and of most published protist genomes)
#   --download DIR                 BUSCO's --download_path, holding lineages/<dataset> (download once on a node with
#                                  internet: busco --download_path DIR --download <datasets>, see datasets_<series>.txt
#                                  written by --list-datasets)
#   --busco CMD                    BUSCO command (default: busco). A container sees only the folders bound into it:
#                                  'singularity exec -B /scratch,/work IMAGE busco' when proteomes are on /work.
#                                  Before running BUSCO, the script checks that the container can read the task's
#                                  proteomes and write OUT/busco, and stops otherwise.
#   --list FILE                    other proteomes (name, set, fasta), e.g. the simulations' variants.tsv
#   --chunks N                     number of array tasks (default: 1; task k takes rows k, k+N, ...)
#   --only NAME                    one proteome
#   --eukaryota-only               skip the specific datasets
#   --list-datasets                write OUT/busco/datasets_<series>.txt (datasets the panel needs) and exit
#   --panel FILE                   default: panel.tsv next to this script
# Output per dataset and proteome: OUT/busco/<dataset>/<name>/ with short_summary.specific.<dataset>.<name>.{txt,json},
# run_<dataset>/full_table.tsv and missing_busco_list.tsv (hmmer_output and busco_sequences are removed).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:?give the output folder of proteomes.sh}; shift
SERIES=odb12.2; DL=""; BUSCO=busco; LIST=""; CHUNKS=1; ONLY=""; EUKONLY=0; LISTDS=0; PANEL="$HERE/panel.tsv"
CPUS=${SLURM_CPUS_PER_TASK:-4}; TASK=${SLURM_ARRAY_TASK_ID:-1}
while [ $# -gt 0 ]; do
  case "$1" in
    --series) SERIES=$2; shift 2;;
    --download) DL=$2; shift 2;;
    --busco) BUSCO=$2; shift 2;;
    --list) LIST=$2; shift 2;;
    --chunks) CHUNKS=$2; shift 2;;
    --only) ONLY=$2; shift 2;;
    --eukaryota-only) EUKONLY=1; shift;;
    --list-datasets) LISTDS=1; shift;;
    --panel) PANEL=$2; shift 2;;
    -h|--help) sed -n '2,28p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
col="busco_${SERIES//./_}"
LIST=${LIST:-$OUT/proteomes.tsv}
[ -s "$LIST" ] || { echo "no proteome list $LIST (run proteomes.sh first)" >&2; exit 1; }
mkdir -p "$OUT/busco"
# dataset of each panel name for this series (variants name__<variant> take their proteome's dataset)
declare -A DS
while IFS=$'\t' read -r n d; do DS[$n]=$d; done < <(awk -F'\t' -v c="$col" 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i
  if (!(c in h)) {print "panel has no column " c > "/dev/stderr"; exit 1}; next} {print $h["name"] "\t" $h[c]}' "$PANEL")
if [ "$LISTDS" = 1 ]; then
  { echo "eukaryota_$SERIES"; printf '%s\n' "${DS[@]}"; } | grep -v '^$' | sort -u > "$OUT/busco/datasets_$SERIES.txt"
  log "$(wc -l < "$OUT/busco/datasets_$SERIES.txt") datasets -> $OUT/busco/datasets_$SERIES.txt; download them with:"
  echo "$BUSCO --download_path ${DL:-DIR} --download $(tr '\n' ' ' < "$OUT/busco/datasets_$SERIES.txt")"
  exit 0
fi
[ -n "$DL" ] && [ -d "$DL/lineages" ] || { echo "give --download DIR (with DIR/lineages/<dataset>)" >&2; exit 1; }
TMP=$(mktemp -d "${TMPDIR:-/tmp}/busco.XXXXXX"); trap 'rm -rf "$TMP"' EXIT
# BUSCO in a container (singularity/apptainer exec ... IMAGE busco): can it read this task's proteomes and write
# OUT/busco? A folder that is not bound (e.g. /work with -B /scratch only) would make every run fail.
if [[ "$BUSCO" == *singularity\ * || "$BUSCO" == *apptainer\ * ]] && [ "${BUSCO##* }" = busco ]; then
  ins=(); i=0
  while IFS=$'\t' read -r name set fasta rest; do
    [ "$name" = name ] && continue
    i=$((i + 1))
    if [ -n "$ONLY" ]; then [ "$name" = "$ONLY" ] || continue
    elif [ $(( (i - 1) % CHUNKS + 1 )) -ne "$TASK" ]; then continue; fi
    ins+=("$fasta")
  done < "$LIST"
  bad=$(${BUSCO% *} sh -c 'for f in "$@"; do [ -r "$f" ] || echo "$f"; done; [ -w "$0" ] || echo "$0 (not writable)"' \
        "$OUT/busco" ${ins[@]+"${ins[@]}"} 2> "$TMP/container.err") \
    || { log "the BUSCO container did not run: $(tail -3 "$TMP/container.err" | tr '\n' ' ')"; exit 1; }
  if [ -n "$bad" ]; then
    log "$(echo "$bad" | wc -l | tr -d ' ') paths of this task are not visible in the BUSCO container, e.g. $(echo "$bad" | head -1)"
    log "bind their filesystems into it: --busco 'singularity exec -B /scratch,/work IMAGE busco'"
    exit 1
  fi
fi
i=0; done_n=0; fail=0
while IFS=$'\t' read -r name set fasta rest; do
  [ "$name" = name ] && continue
  i=$((i + 1))
  if [ -n "$ONLY" ]; then [ "$name" = "$ONLY" ] || continue
  elif [ $(( (i - 1) % CHUNKS + 1 )) -ne "$TASK" ]; then continue; fi
  base=${name%%__*}
  sets=("eukaryota_$SERIES")
  spec=${DS[$base]:-}
  [ "$EUKONLY" = 0 ] && [ -n "$spec" ] && [ "$spec" != "eukaryota_$SERIES" ] && sets+=("$spec")
  in=$fasta
  # a gzipped proteome is unpacked in OUT/busco, which the container sees (checked above), not in TMPDIR
  case "$fasta" in *.gz) in="$OUT/busco/.unpacked_${TASK}_$name.fa"; gzip -dc "$fasta" > "$in";; esac
  for ds in "${sets[@]}"; do
    d="$OUT/busco/$ds/$name"
    if ls "$d"/short_summary.specific.*.json >/dev/null 2>&1; then continue; fi
    [ -d "$DL/lineages/$ds" ] || { log "$ds is not in $DL/lineages: skipped for $name"; fail=$((fail + 1)); continue; }
    mkdir -p "$OUT/busco/$ds"
    rm -rf "$d"
    log "$name: BUSCO $ds"
    if $BUSCO -i "$in" -m proteins -l "$ds" -o "$name" --out_path "$OUT/busco/$ds" -c "$CPUS" --offline \
         --download_path "$DL" -f > "$TMP/busco.log" 2>&1; then
      rm -rf "$d/run_$ds/hmmer_output" "$d/run_$ds/busco_sequences" "$d/logs/hmmsearch_"*.log
      done_n=$((done_n + 1))
    else
      log "BUSCO failed for $name / $ds: $(tail -3 "$TMP/busco.log" | tr '\n' ' ')"
      cp "$TMP/busco.log" "$OUT/busco/$ds/$name.failed.log"; fail=$((fail + 1))
    fi
  done
  [ "$in" != "$fasta" ] && rm -f "$in"
done < "$LIST"
log "task $TASK/$CHUNKS: $done_n BUSCO runs done, $fail failed or skipped"
