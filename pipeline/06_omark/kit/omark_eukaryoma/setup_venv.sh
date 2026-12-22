#!/usr/bin/env bash
# Step 0 of the annotation-quality benchmark (omark_eukaryoma/README.md): the Python environment, without conda.
# A venv with:
#   - omamer from DessimozLab/omamer, branch 3-pr-merge (commit 7818330), with the 'build' extra (pysais) for mkdb.
#     That branch fixes the mkdb loop on HOGs with nested duplications and the ete3 tree reading (README, step 4a).
#     It is part of omamer 2.2.0 (PyPI), which adds a fix for --reduced_alphabet only.
#   - OMArk 0.5.0 (with ete3; six added, which ete3 needs and does not declare).
# omamer needs Python >= 3.10 and OMArk 0.5.0 < 3.13. pysais is compiled here: a C compiler is needed.
#
# on the cluster (login node, internet), once:
#   module load gcc python/3.12.12
#   bash omark_eukaryoma/setup_venv.sh --venv $HOME/venvs/omark_bench --taxa $SCRATCH/omark_bench/taxa.sqlite
# Then in every new shell, before running or submitting anything (sbatch passes the environment on to the jobs):
#   module load gcc python/3.12.12; source $HOME/venvs/omark_bench/bin/activate
#
# Options:
#   --venv DIR       the venv (default: $HOME/venvs/omark_bench); created if missing, else updated
#   --omamer SPEC    pip requirement for omamer (default: the branch's commit, see OMAMER_DEFAULT below);
#                    e.g. 'omamer[build]==2.2.0' for the PyPI release
#   --omark VERSION  default 0.5.0
#   --taxa FILE      also build ete3's NCBI taxonomy (OMArk -e, db_info.py -e) there; downloads the NCBI taxdump
#   --python PY      interpreter for the venv (default: python3 on PATH)
# Writes DIR/omark_bench_env.txt: the interpreter, pip freeze and the versions.
set -euo pipefail
OMAMER_DEFAULT="omamer[build] @ git+https://github.com/DessimozLab/omamer.git@7818330a468e9e0ff44025f92fec2dc149309612"
VENV="$HOME/venvs/omark_bench"; OMAMER_SPEC="$OMAMER_DEFAULT"; OMARK_VERSION=0.5.0; TAXA=""; PY=python3
while [ $# -gt 0 ]; do
  case "$1" in
    --venv) VENV=$2; shift 2;;
    --omamer) OMAMER_SPEC=$2; shift 2;;
    --omark) OMARK_VERSION=$2; shift 2;;
    --taxa) TAXA=$2; shift 2;;
    --python) PY=$2; shift 2;;
    -h|--help) sed -n '2,25p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 1;;
  esac
done
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
command -v "$PY" > /dev/null || { echo "no $PY on PATH (on the cluster: module load gcc python/3.12.12)" >&2; exit 1; }
"$PY" -c 'import sys; sys.exit(0 if (3, 10) <= sys.version_info[:2] <= (3, 12) else 1)' || {
  echo "$("$PY" --version 2>&1) at $(command -v "$PY"): need Python 3.10-3.12 (omamer >= 3.10, OMArk 0.5.0 < 3.13)" >&2; exit 1; }
command -v gcc > /dev/null || command -v cc > /dev/null || log "warning: no C compiler on PATH; pysais (mkdb) will not build"
if [ ! -x "$VENV/bin/python" ]; then
  log "creating $VENV with $("$PY" --version 2>&1) ($(command -v "$PY"))"
  mkdir -p "$(dirname "$VENV")"
  "$PY" -m venv "$VENV"
fi
VPY="$VENV/bin/python"
log "pip, setuptools, wheel"
"$VPY" -m pip install --quiet --upgrade pip setuptools wheel
log "omamer: $OMAMER_SPEC"
"$VPY" -m pip install --quiet "$OMAMER_SPEC"
log "OMArk $OMARK_VERSION (keeps the omamer above: it asks for omamer >= 2.1.0)"
"$VPY" -m pip install --quiet "omark==$OMARK_VERSION" six
"$VPY" - <<'EOF'
import importlib.metadata as md
import PySAIS, tables, numba, ete3, omamer, omark  # noqa: F401  (mkdb, HDF5, OMArk, NCBI taxonomy)
print("ok: omamer", md.version("omamer"), "| omark", md.version("omark"), "| tables", tables.__version__,
      "| numba", numba.__version__, "| numpy", md.version("numpy"))
EOF
SRC=$("$VPY" -m pip freeze 2>/dev/null | grep -i '^omamer' || true)
[ "$OMAMER_SPEC" = "$OMAMER_DEFAULT" ] && { echo "$SRC" | grep -q 7818330a468e9e0ff44025f92fec2dc149309612 \
  || { echo "omamer is not the 3-pr-merge commit: $SRC" >&2; exit 1; }; }
if [ -n "$TAXA" ]; then
  if [ -s "$TAXA" ]; then
    log "NCBI taxonomy: $TAXA exists, kept"
  else
    mkdir -p "$(dirname "$TAXA")"
    log "NCBI taxonomy -> $TAXA (downloads the NCBI taxdump, a few minutes)"
    (cd "$(dirname "$TAXA")" && "$VPY" -c "import sys; from ete3 import NCBITaxa; NCBITaxa(dbfile=sys.argv[1])" "$TAXA")
  fi
fi
{ echo "date      : $(date '+%F %T')"; echo "python    : $("$VPY" --version 2>&1) (from $(command -v "$PY"))"
  echo "omamer    : $SRC"; echo "--- pip freeze"; "$VPY" -m pip freeze; } > "$VENV/omark_bench_env.txt"
log "done: $VENV (versions in $VENV/omark_bench_env.txt). Activate with: source $VENV/bin/activate"
