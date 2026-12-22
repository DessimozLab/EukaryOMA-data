# 05 Protein families: benchmark, controls, case studies

Feeds: `figure_sources/families/data/` (family reports).

Inputs (primary): the FastOMA run, including the work folder of FastOMA's `infer_roothogs` step (proteomes, hogmaps,
`omamer_rhogs/`, `merging_rhogs.txt`), RootHOGs.tsv, orthoXML, tree; the OMA browser API; InterPro.

1. `kit/fetch_families.py --families kit/families.tsv --out-dir kit/anchors`: the OMA anchors of each family.
2. `kit/run_families.sbatch --run <FastOMA run>` -> `kit/run_families.sh` -> `kit/family_compare.py` (+
   `kit/hog_split_compare.py`): per family, its rootHOGs in the run, their members, levels and anchors (FastOMA's HOGs
   before re-rooting; the re-rooted levels come from step 02).
3. `kit/fetch_domains.py <report folder>`: domain architectures (OMA browser, InterPro).
4. `config/fig4_families.tsv`: the families of the figures, their category and reference.
