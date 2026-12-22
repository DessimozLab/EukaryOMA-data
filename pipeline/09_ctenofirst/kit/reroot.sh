#!/usr/bin/env bash
# Re-root every rootHOG of a run at its supported level (orthoxml_reroot.py: the rule of root_balance.py) and write a
# re-rooted copy of the run's orthoXML, with no gene lost: members outside the supported clade become rootHOGs of their
# own (<root>.r<k>_<taxon>) or singletons, and the HOGs that change get their TaxRange, taxonId and CompletenessScore
# recomputed (README 3.23). Optionally FastOMA's completeness filter on top (--filter). Needs lxml and ete3 (the
# eukaryoma environment). The small files (report, counts, log) are packed into <out>.tar.gz; the orthoXMLs stay in <out>.
#
#   sbatch -t 6:00:00 --mem 32G --wrap "bash reroot.sh --run <FastOMA run folder>"
#   sbatch -t 6:00:00 --mem 32G --wrap "bash reroot.sh --run <FastOMA run folder> --filter '0.3 0.2'"
#
# Options: --run DIR / -w DIR / --cs DIR (as run_families.sh); --orthoxml FILE (default: the run's published
# FastOMA_HOGs.orthoxml); --min-frac F (default 0.05) and --min-species N (default 2), as root_balance.py;
# --filter "THR ..." (also <out>/FastOMA_HOGs.orthoxml_filt_<THR>.orthoxml); -o DIR (default ./reroot_<run name>_<date>);
# --browser (also <out>/FastOMA_HOGs.browser.orthoxml for nf-oma-browser-build: rootHOGs numbered 1..N, subHOG ids as
# pyoma derives them, orthoxml_browser_ids.py, README 3.28; the website cannot import the re-rooted ids as they are).
# Writes <out>/FastOMA_HOGs.orthoxml (same file name as FastOMA's, for the tools that read a run's output folder),
# FastOMA_HOGs.orthoxml.json (counts), reroot_report.tsv.gz (per input rootHOG: the columns of root_balance.tsv.gz, then
# action, new_id, new_level, genes_kept, split_off, singletons), species_tree_checked.nwk, run_info.txt, reroot.log.
# orthoxml_reroot.py and orthoxml_filter.py are copies of eukaryoma_paper_figure_generation/cluster/ (the paper's
# figures use them; tests/smoke_test.py there checks them): change both copies together.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/run_paths.sh" || { echo "run_paths.sh is missing next to $0" >&2; exit 1; }
RUN_DIR=""; NF_WORK=""; RH=""; CS=""; OX=""; OUT=""; FILT=""; BROWSER=0; EXTRA=()   # RH: for the run name (proteome count)
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN_DIR=$2; shift 2;;
    -w) NF_WORK=$2; shift 2;;
    --cs) CS=$2; shift 2;;
    --orthoxml) OX=$2; shift 2;;
    --min-frac|--min-species) EXTRA+=("$1" "$2"); shift 2;;
    --filter) FILT=$2; shift 2;;
    --browser) BROWSER=1; shift;;
    -o) OUT=$2; shift 2;;
    -h|--help) sed -n '2,21p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
locate_run
OX=${OX:-$(published_oxml)}
[ -s "$OX" ] || { echo "no published FastOMA_HOGs.orthoxml found for this run: give it with --orthoxml" >&2; exit 1; }
OUT=${OUT:-$PWD/reroot_$(run_name)_$(date +%Y%m%d_%H%M)}
mkdir -p "$OUT" && OUT=$(cd "$OUT" && pwd)
cp "$CS/species_tree_checked.nwk" "$OUT/"
{ echo "orthoXML : $OX"; echo "tree     : $CS/species_tree_checked.nwk"
  echo "options  : ${EXTRA[*]:-default}${FILT:+; --filter $FILT}"; echo "script   : orthoxml_reroot.py $(python3 "$HERE/orthoxml_reroot.py" --version)"
} | tee "$OUT/run_info.txt" >&2
# shellcheck disable=SC2086  # FILT: one argument per threshold
python3 "$HERE/orthoxml_reroot.py" --orthoxml "$OX" --tree "$CS/species_tree_checked.nwk" --out "$OUT/FastOMA_HOGs.orthoxml" \
  --report "$OUT/reroot_report.tsv.gz" ${EXTRA[@]+"${EXTRA[@]}"} ${FILT:+--filter $FILT} > "$OUT/reroot.log" 2>&1
rc=$?
tail -n 30 "$OUT/reroot.log" >&2
if [ "$BROWSER" = 1 ] && [ "$rc" = 0 ]; then
  python3 "$HERE/orthoxml_browser_ids.py" --orthoxml "$OUT/FastOMA_HOGs.orthoxml" --out "$OUT/FastOMA_HOGs.browser.orthoxml" \
    > "$OUT/browser_ids.log" 2>&1
  rc=$?
  tail -n 12 "$OUT/browser_ids.log" >&2
  log "orthoXML for nf-oma-browser-build: $OUT/FastOMA_HOGs.browser.orthoxml (exit code $rc)"
fi
tar -czf "$OUT.tar.gz" --exclude='*.orthoxml' -C "$(dirname "$OUT")" "$(basename "$OUT")"
log "exit code $rc; re-rooted orthoXML: $OUT/FastOMA_HOGs.orthoxml; report and counts (no orthoXML): $OUT.tar.gz"
exit $rc
