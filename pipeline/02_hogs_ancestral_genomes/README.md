# 02 HOGs re-rooted at their supported level, and the ancestral genomes

Feeds: `data/intermediate/<run>.reroot_f0.05_s1/` (branch statistics, events, genes per species, HOG profiles, node
names, the re-rooting report) and `data/external/oma11_rows_before_reroot.tsv.gz`.

Inputs (primary): the FastOMA run (`FastOMA_HOGs.orthoxml` 6.3 GB, `RootHOGs.tsv` 1 GB, `species_tree_checked.nwk`).
Keys of `config/paths.yaml`: `dataset_tag` and the `cluster:` section. Parameters: `config/figures.yaml` (`reroot`,
`extract`). Runs on a SLURM cluster, from the repository root.

`bash pipeline/02_hogs_ancestral_genomes/submit_all.sh` submits, in this order:
1. `run_reroot.sbatch` (32 GB): `extract_intermediate.py --reroot-only` -> `orthoxml_reroot.py`. Each rootHOG is cut at
   the deepest level where the child lineages other than the dominant one have members in at least 5% of their species
   and in at least 1 species; members left out become rootHOGs of their own or singletons. Writes the re-rooted
   orthoXML (also the input of the website, step 08) and `reroot_report.tsv.gz`.
2. `run_intermediate.sbatch <filter>` for unfiltered, 0.1, 0.2 and 0.3 (180 GB unfiltered, 120 GB filtered; hours):
   `extract_intermediate.py --filt <f>` drops the HOGs below the completeness threshold (`orthoxml_filter.py`, the rule
   of FastOMA's filter), loads the orthoXML with pyham 1.2.0 and `pyham_fix.py` (a HOG topped by a duplication is
   placed at the level of the duplication, so that no gene is carried up to the root) and writes the tables.
3. `run_profiles.sbatch` (16 GB): `extract_hog_profiles.py`, genes per species of the HOGs of the protein families;
   needs the family report of step 05 and `config/fig4_families.tsv`.

Also here:
- `kit/reroot_roothogs.py` (started by `kit/reroot_reports.sh`): RootHOGs.tsv of the re-rooted HOGs, for steps 04, 07
  and 08 (key `roothogs_table`).
- The rows of the 11 genomes shared with OMA, from FastOMA's RootHOGs.tsv (before the re-rooting; `kit/reroot_sweep.sh`,
  function `final`) and, with the same command, from the re-rooted one (key `oma11_roothogs`, for step 04):
  `grep -E $'\t(HUMAN|AMPQE|CAEEL|CHLRE|DANRE|DROME|MNELE|MONBE|NEMVE|TRIAD|YEAST)[0-9]' RootHOGs.tsv | gzip`
- `check_reroot.py`: the re-rooted orthoXML against the rule (a check).
