# 03 Duplication audit of FastOMA's HOGs

Feeds: `data/external/dup_audit_roothogs.tsv.gz` (per rootHOG: root level and species before
re-rooting).

Inputs (primary): the FastOMA run (orthoXML, RootHOGs.tsv, tree, hogmaps, proteomes) and the OMA entries of step 04
(`pipeline/04_oma_benchmark/kit/oma_shared/`).

- `kit/dup_audit.sbatch --run <FastOMA run> --filters unfiltered,0.3` -> `kit/run_dup_audit.sh` (paths in
  `kit/run_paths.sh`) -> `kit/dup_audit.py` (imports `kit/pyham_fix.py`). Kit commit in `kit/KIT_COMMIT`.
- The figures use only the per-rootHOG table `roothogs.tsv.gz` of the audit.
