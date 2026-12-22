#!/usr/bin/env bash
# Replace the benchmark's proteome list (OUT/proteomes.tsv, step 1) with a new one, e.g. made from another version of
# the collection, keeping the results of every proteome whose sequences did not change (omark_eukaryoma/README.md).
#
#   bash omark_eukaryoma/proteomes.sh --run RUN --dataset COLLECTION --collection-only -o OUT/next   # the new list
#   bash omark_eukaryoma/switch_list.sh OUT OUT/next             # compare only: OUT/next/switch.tsv and counts
#   bash omark_eukaryoma/switch_list.sh OUT OUT/next --apply     # switch; no job of OUT may be running
#
# Status of each name: identical (the same sequences, compared after gunzip, whatever the path), changed, old_missing
# (the old file cannot be read any more, so its results cannot be checked), gone (only in OUT's list) or new (only in
# the new list). --apply moves the results of the changed, old_missing and gone proteomes (OUT/busco/*/<name> and its
# .failed.log, OUT/omark/*/<name>) to OUT/superseded/<date>/ together with the old list files: nothing is deleted.
# Then it copies the new proteomes.tsv, missing.tsv, proteome_stats.tsv and proteomes_info.txt into OUT. Run BUSCO and
# OMArk again afterwards: they redo only the proteomes without results.
set -u
export LC_ALL=C
OUT=${1:?give the benchmark folder}; NEW=${2:?give the folder of the new list}; APPLY=0
case "${3:-}" in --apply) APPLY=1;; "") ;; *) echo "unknown option $3" >&2; exit 1;; esac
OUT=${OUT%/}; NEW=${NEW%/}
[ -s "$OUT/proteomes.tsv" ] || { echo "no $OUT/proteomes.tsv" >&2; exit 1; }
[ -s "$NEW/proteomes.tsv" ] || { echo "no $NEW/proteomes.tsv (run proteomes.sh -o $NEW first)" >&2; exit 1; }
[ "$(cd "$OUT" && pwd -P)" != "$(cd "$NEW" && pwd -P)" ] || { echo "the new list must be in another folder than $OUT" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
TMP=$(mktemp -d "${TMPDIR:-/tmp}/switch.XXXXXX"); trap 'rm -rf "$TMP"' EXIT

same() {   # the same bytes once decompressed (a file that is not gzipped is read as it is)
  local gz=0
  [ "$1" = "$2" ] && return 0
  case "$1" in *.gz) gz=1;; esac
  case "$2" in *.gz) gz=1;; esac
  if [ "$gz" = 1 ]; then cmp -s <(gzip -dcf "$1") <(gzip -dcf "$2")
  else [ "$(wc -c < "$1" | tr -d ' ')" = "$(wc -c < "$2" | tr -d ' ')" ] && cmp -s "$1" "$2"; fi
}

# name, set, old file, new file ("-": not in that list)
awk -F'\t' -v OFS='\t' 'FNR == 1 {f++; next} f == 1 {o[$1] = $3; s[$1] = $2; next} {n[$1] = $3; s[$1] = $2}
  END {for (k in s) print k, s[k], (k in o ? o[k] : "-"), (k in n ? n[k] : "-")}' \
  "$OUT/proteomes.tsv" "$NEW/proteomes.tsv" | sort > "$TMP/pairs"
printf 'name\tset\tstatus\told\tnew\n' > "$TMP/switch.tsv"
while IFS=$'\t' read -r name set fo fn; do
  if [ "$fn" = - ]; then st=gone
  elif [ "$fo" = - ]; then st=new
  elif [ ! -r "$fo" ]; then st=old_missing
  elif same "$fo" "$fn"; then st=identical
  else st=changed; fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$set" "$st" "$fo" "$fn"
done < "$TMP/pairs" >> "$TMP/switch.tsv"
cp "$TMP/switch.tsv" "$NEW/switch.tsv"
log "$NEW/switch.tsv, proteomes by set and status:"
awk -F'\t' 'NR > 1 {n[$2 "\t" $3]++} END {for (k in n) print n[k] "\t" k}' "$NEW/switch.tsv" | sort -k2,2 -k3,3 >&2
[ "$APPLY" = 1 ] || { log "nothing changed in $OUT (add --apply to switch)"; exit 0; }

S="$OUT/superseded/$(date +%Y%m%d_%H%M%S)"; mkdir -p "$S"
for f in proteomes.tsv missing.tsv proteome_stats.tsv proteomes_info.txt; do [ -e "$OUT/$f" ] && cp -p "$OUT/$f" "$S/"; done
cp -p "$NEW/switch.tsv" "$S/"
moved=0; redo=0
while read -r name; do
  redo=$((redo + 1))
  for d in "$OUT"/busco/*/"$name" "$OUT"/busco/*/"$name".failed.log "$OUT"/omark/*/"$name"; do
    [ -e "$d" ] || [ -L "$d" ] || continue
    rel=${d#"$OUT"/}; mkdir -p "$S/$(dirname "$rel")"
    mv "$d" "$S/$rel" || { echo "could not move $d" >&2; exit 1; }
    moved=$((moved + 1))
  done
done < <(awk -F'\t' 'NR > 1 && ($3 == "changed" || $3 == "old_missing" || $3 == "gone") {print $1}' "$NEW/switch.tsv")
for f in proteomes.tsv missing.tsv proteome_stats.tsv proteomes_info.txt; do [ -e "$NEW/$f" ] && cp -p "$NEW/$f" "$OUT/$f"; done
log "switched: $redo proteomes changed or left the list; $moved result folders and logs moved to $S"
log "the new list is $OUT/proteomes.tsv; run BUSCO and OMArk again to fill in the changed and new proteomes"
[ -d "$OUT/sim" ] && log "warning: $OUT/sim was made from the old files: run sim_prepare.sh again"
exit 0
