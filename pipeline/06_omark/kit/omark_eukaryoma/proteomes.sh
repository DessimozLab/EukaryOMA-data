#!/usr/bin/env bash
# Step 1 of the annotation-quality benchmark (omark_eukaryoma/README.md): the proteome file of every panel row on the
# cluster, their statistics, and the run's protein -> species table. Minutes; little memory.
#
#   bash omark_eukaryoma/proteomes.sh --run <FastOMA run folder> --dataset DIR [--dataset DIR2] -o OUT
#
# reference rows      <infer_roothogs task>/proteome/<taxid>.fa of the run (found as by the kit's other scripts); when
#                     that copy is gone (/scratch deletes old files), or with --collection-only, the collection's
#                     <name>.fa in the --dataset folders
# held-out rows       <name>.fa in the --dataset folders, in the order given (.fa, .fasta, .faa and .gz are tried)
# --dataset DIR: a folder of the input collection (DIR/proteome/<name>.fa) or its proteome/ folder itself; repeat it
# to search several (e.g. the run's version of the collection first, then a newer one). The folders are only read
# (they may be on /work): every output goes to OUT.
# Options: --run DIR / -w DIR / --rh DIR (as run_families.sh); --dataset DIR; --collection-only (every row from the
# --dataset folders, none from the run); --panel FILE (default: panel.tsv next to this script); --sets LIST (default
# reference,heldout,heldout_same_species); -o OUT (default ./omark_eukaryoma_bench). To replace the list of a running
# benchmark, write the new one to another folder and use switch_list.sh.
# Writes OUT/proteomes.tsv (name, set, fasta), OUT/missing.tsv, OUT/proteome_stats.tsv (proteome_stats.py) and, when
# every proteome of the run is still there, OUT/protein_species.tsv.gz (protein, taxid; for reference_families.py).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
KIT=$(dirname "$HERE")
. "$KIT/run_paths.sh" || { echo "run_paths.sh is missing in $KIT" >&2; exit 1; }
RUN_DIR=""; NF_WORK=""; RH=""; CS=-; DATASETS=(); PANEL="$HERE/panel.tsv"; SETS="reference,heldout,heldout_same_species"; CO=0
OUT="$PWD/omark_eukaryoma_bench"
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN_DIR=$2; shift 2;;
    -w) NF_WORK=$2; shift 2;;
    --rh) RH=$2; shift 2;;
    --dataset) DATASETS+=("${2%/}"); shift 2;;
    --collection-only) CO=1; shift;;
    --panel) PANEL=$2; shift 2;;
    --sets) SETS=$2; shift 2;;
    -o) OUT=$2; shift 2;;
    -h|--help) sed -n '2,19p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
[ -s "$PANEL" ] || { echo "panel $PANEL not found" >&2; exit 1; }
PDIRS=()   # the folders holding <name>.fa: DIR/proteome, or DIR when it is that folder
for d in ${DATASETS[@]+"${DATASETS[@]}"}; do
  if [ -d "$d/proteome" ]; then PDIRS+=("$d/proteome")
  elif [ -d "$d" ]; then PDIRS+=("$d")
  else echo "--dataset $d: no such folder" >&2; exit 1; fi
done
locate_run
[ -d "$RH/proteome" ] || { echo "no proteome folder in $RH" >&2; exit 1; }
mkdir -p "$OUT" && OUT=$(cd "$OUT" && pwd)
# the OMA omamer database FastOMA placed the run's proteins with; use that file for OMArk-OMA (run_omark.sh --db oma=).
# A hogmap that is still there names it (!db-path): omamer writes the path it was given, in FastOMA the file linked into
# the omamer task's folder. Else the --omamer_db of the Nextflow command (.nextflow.log), relative to the launch folder
# unless absolute. Links are followed to the file itself.
odb=""; osrc=""
for h in "$RH"/hogmaps/*hogmap; do
  [ -r "$h" ] || continue
  odb=$(head -20 "$h" | grep -m1 '^!db-path:' | sed 's/^!db-path:[[:space:]]*//'); osrc="!db-path $odb of $h"
  case "$odb" in ""|/*) ;; *) odb="$(dirname "$(readlink -f "$h")")/$odb";; esac
  break
done
if [ -z "$odb" ]; then   # the logs of the launch folder (the work folder's parent) and of the run folder, if any
  for b in ${NF_WORK:+"$(dirname "$NF_WORK")"} ${RUN_DIR:+"${RUN_DIR%/}"}; do
    for l in "$b"/.nextflow.log*; do
      [ -f "$l" ] || continue
      odb=$(grep -o -E -- "--omamer_db[ =][^ ]+" "$l" < /dev/null 2>/dev/null | head -1 | sed -E 's/--omamer_db[ =]//')
      [ -n "$odb" ] || continue
      osrc="--omamer_db $odb of $l"
      case "$odb" in /*|*://*) ;; *) odb="$(cd "$(dirname "$l")" && pwd)/$odb";; esac
      break 2
    done
  done
fi
if [ -z "$odb" ]; then oinfo="not found (no hogmap left, nor --omamer_db in .nextflow.log)"
elif [[ "$odb" == *://* ]]; then oinfo="$odb (a URL: Nextflow downloaded it into the work folder; from the $osrc)"
elif [ -s "$odb" ]; then oinfo="$(readlink -f "$odb") (from the $osrc)"
else oinfo="gone: $odb is missing (from the $osrc)"; fi
{ echo "run folder : ${RUN_DIR:-$NF_WORK}"; echo "proteomes  : $RH/proteome"
  echo "dataset    : ${PDIRS[*]:-none}"
  echo "panel      : $PANEL"; echo "sets       : $SETS"; echo "kit commit : $(git -C "$KIT" rev-parse --short HEAD 2>/dev/null)"
  echo "FastOMA's omamer database (OMA): $oinfo"
} | tee "$OUT/proteomes_info.txt" >&2

in_dataset() {   # first <name>.<ext> of the --dataset folders
  local p ext
  for p in ${PDIRS[@]+"${PDIRS[@]}"}; do
    for ext in fa fasta faa fa.gz fasta.gz faa.gz; do
      [ -s "$p/$1.$ext" ] && { echo "$p/$1.$ext"; return 0; }
    done
  done
  return 1
}
printf 'name\tset\tfasta\n' > "$OUT/proteomes.tsv"
printf 'name\tset\twhere\n' > "$OUT/missing.tsv"
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
            {print $c["name"] "\t" $c["set"] "\t" $c["run_fasta"]}' "$PANEL" |
while IFS=$'\t' read -r name set runfa; do
  [[ ",$SETS," == *",$set,"* ]] || continue
  f=""; where=""
  if [ "$CO" = 0 ] && [ "$set" = reference ] && [ -n "$runfa" ]; then
    [ -s "$RH/proteome/$runfa" ] && f="$RH/proteome/$runfa"
    where="$RH/proteome/$runfa"
  fi
  if [ -z "$f" ]; then
    f=$(in_dataset "$name")
    where="${where:+$where, }${PDIRS[*]:-(no --dataset)}: $name.*"
  fi
  if [ -n "$f" ]; then printf '%s\t%s\t%s\n' "$name" "$set" "$f" >> "$OUT/proteomes.tsv"
  else printf '%s\t%s\t%s\n' "$name" "$set" "$where" >> "$OUT/missing.tsv"; fi
done
n=$(($(wc -l < "$OUT/proteomes.tsv") - 1)); m=$(($(wc -l < "$OUT/missing.tsv") - 1))
log "$n proteomes found, $m missing (missing.tsv)"
log "found by set: $(awk -F'\t' 'NR > 1 {n[$2]++} END {for (s in n) printf "%s %d; ", s, n[s]}' "$OUT/proteomes.tsv")"
log "taken from: $(awk -F'\t' -v rh="$RH/proteome/" 'NR > 1 {d = $3; sub(/\/[^\/]*$/, "", d)
  n[index($3, rh) == 1 ? "the run" : d]++} END {for (s in n) printf "%s %d; ", s, n[s]}' "$OUT/proteomes.tsv")"
python3 "$HERE/proteome_stats.py" --list "$OUT/proteomes.tsv" --out "$OUT/proteome_stats.tsv" || exit 1
# protein -> taxid of every proteome of the run (not only the panel's), for reference_families.py: only when the run
# still has them all (the protein ids must be the run's own); the panel's reference rows tell whether files are gone
gone=$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
                   $c["set"] == "reference" && $c["run_fasta"] != "" {print $c["run_fasta"]}' "$PANEL" |
       while read -r r; do [ -s "$RH/proteome/$r" ] || echo "$r"; done | wc -l | tr -d ' ')
tot=0; ok=0
for f in "$RH"/proteome/*.fa; do [ -e "$f" ] || [ -L "$f" ] || continue; tot=$((tot + 1)); [ -s "$f" ] && ok=$((ok + 1)); done
if [ "$tot" -gt 0 ] && [ "$ok" = "$tot" ] && [ "$gone" = 0 ]; then
  for f in "$RH"/proteome/*.fa; do
    t=$(basename "$f" .fa)
    awk -v t="$t" '/^>/ {sub(/^>/, ""); split($0, a, /[ \t]/); print a[1] "\t" t}' "$f"
  done | gzip > "$OUT/protein_species.tsv.gz"
  log "protein -> species: $(gzip -dc "$OUT/protein_species.tsv.gz" | wc -l) proteins -> $OUT/protein_species.tsv.gz"
else
  rm -f "$OUT/protein_species.tsv.gz"
  log "protein -> species not written: $RH/proteome has $ok readable files, and $gone of the panel's reference" \
      "proteomes are gone from it (only reference_families.py --protein-species needs this table)"
fi
