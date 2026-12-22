# Locate the parts of a FastOMA Nextflow run for the kit's cluster scripts (sourced by run_families.sh,
# run_dup_audit.sh and collect_report.sh):
#   RUN_DIR  --run: a folder that holds the run, e.g. <FastOMA run folder> (the Nextflow work folder is
#            the folder itself or a folder named 'work' up to three levels below it)
#   NF_WORK  -w: the Nextflow work folder itself (task folders <2 hex>/<hash>/.command.sh)
#   RH, CS   the infer_roothogs and collect_subhogs task folders (--rh, --cs: skip the search)
# The variables are not called WORK: clusters often set WORK to the user's work file system.

log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
latest() { [ $# -gt 0 ] && ls -td "$@" 2>/dev/null | head -1; }

has_tasks() {  # $1 is a Nextflow work folder
  local d
  for d in "$1"/[0-9a-f][0-9a-f]; do
    [ -d "$d" ] && [ -n "$(find "$d" -mindepth 2 -maxdepth 2 -name .command.sh -print -quit 2>/dev/null)" ] && return 0
  done
  return 1
}

find_task_in() {  # newest task folder of work folder $1 whose .command.sh contains $2
  local d; d=$(find "$1" -mindepth 3 -maxdepth 3 -name .command.sh -exec grep -l -- "$2" {} + 2>/dev/null | xargs -r -n1 dirname)
  [ -n "$d" ] && latest $d
}

find_task() { find_task_in "$NF_WORK" "$1"; }

nf_work_in() {  # the Nextflow work folder of run folder $1; with several, the one with the newest collect_subhogs task
  local r=${1%/} c t cands=() withcs=()
  has_tasks "$r" && { echo "$r"; return 0; }
  for c in "$r"/work "$r"/*/work "$r"/*/*/work; do
    [ -d "$c" ] && has_tasks "$c" && cands+=("$c")
  done
  [ ${#cands[@]} -gt 0 ] || return 1
  if [ ${#cands[@]} -gt 1 ]; then
    log "several Nextflow work folders in $r: ${cands[*]}"
    for c in "${cands[@]}"; do
      t=$(find_task_in "$c" fastoma-collect-subhogs)
      [ -n "$t" ] && withcs+=("$t")
    done
    if [ ${#withcs[@]} -gt 0 ]; then
      t=$(latest "${withcs[@]}")
      echo "${t%/*/*}"
      return 0
    fi
  fi
  echo "${cands[0]}"
}

locate_run() {  # sets NF_WORK (from RUN_DIR), RH and CS, or exits with a message
  NF_WORK=${NF_WORK%/}
  if [ -n "$RUN_DIR" ] && [ -z "$NF_WORK" ]; then
    [ -d "$RUN_DIR" ] || { echo "run folder $RUN_DIR not found" >&2; exit 1; }
    NF_WORK=$(nf_work_in "$RUN_DIR") \
      || { echo "no Nextflow work folder (task folders with .command.sh) in $RUN_DIR; give it with -w" >&2; exit 1; }
    log "Nextflow work folder: $NF_WORK"
  fi
  if [ -z "$RH" ] || [ -z "$CS" ]; then
    [ -n "$NF_WORK" ] && [ -d "$NF_WORK" ] \
      || { echo "give the run folder with --run, the Nextflow work folder with -w, or --rh and --cs" >&2; exit 1; }
    log "locating task directories in $NF_WORK"
    [ -z "$RH" ] && RH=$(find_task fastoma-infer-roothogs)
    [ -z "$CS" ] && CS=$(find_task fastoma-collect-subhogs)
  fi
  [ -n "$RH" ] && [ -n "$CS" ] || { echo "infer_roothogs ($RH) or collect_subhogs ($CS) task not found" >&2; exit 1; }
}

same_run() {  # the RootHOGs.tsv next to a candidate orthoXML is identical to the collect_subhogs task's one
  local d; d=$(dirname "$1")
  [ -e "$d/RootHOGs.tsv" ] && cmp -s "$d/RootHOGs.tsv" "$CS/RootHOGs.tsv"
}

published_oxml() {  # the run's orthoXML outside the task folder: --output_folder of .nextflow.log, else up to 2 levels
  local base of c   # below the launch folder (the work folder's parent) and the run folder
  for base in ${NF_WORK:+"$(dirname "$NF_WORK")"} ${RUN_DIR:+"${RUN_DIR%/}"}; do
    of=$(grep -h -o -E -- "--output_folder[ =][^ ]+" "$base"/.nextflow.log* 2>/dev/null | head -1 | sed -E 's/--output_folder[ =]//')
    if [ -n "$of" ]; then
      case "$of" in /*) ;; *) of="$base/$of";; esac
      c="${of%/}/FastOMA_HOGs.orthoxml"
      [ -e "$c" ] && same_run "$c" && { echo "$c"; return 0; }
    fi
    for c in "$base"/FastOMA_HOGs.orthoxml "$base"/*/FastOMA_HOGs.orthoxml "$base"/*/*/FastOMA_HOGs.orthoxml; do
      [ -e "$c" ] && same_run "$c" && { echo "$c"; return 0; }
    done
  done
  return 1
}

run_name() {  # suggested name of the run's reports folder: eukaryoma_<proteomes>sp_<date of RootHOGs.tsv>
  local n d
  n=$(ls "$RH/proteome" 2>/dev/null | wc -l | tr -d ' ')
  d=$(date -r "$CS/RootHOGs.tsv" +%Y%m%d 2>/dev/null || stat -c %y "$CS/RootHOGs.tsv" 2>/dev/null | cut -c1-10 | tr -d -)
  echo "eukaryoma_${n}sp_${d:-date}"
}
