# 06 OMArk with EukaryOMA as the reference

Feeds: `figure_sources/omark/data/`.

Inputs (primary): the proteome collection, the EukaryOMA database (from the website's OmaServer.h5), OMA LUCA.h5
All.May2026, BUSCO datasets (odb10, odb12.2), the NCBI taxonomy. Tools: OMArk 0.5.0, omamer (branch 3-pr-merge,
7818330), BUSCO 5.8.2 (odb10) and 6.1.0 (odb12.2).

Order (scripts in `kit/omark_eukaryoma/`, README there): `make_panel.py` (the proteomes: held out, sets) ->
`proteomes.sh` (`proteome_stats.py`) -> `setup_venv.sh` -> `run_busco.sh`; `build_db.sh` (`newick_quotes.py`,
`check_oma_path.py`) + `db_info.py` (`h5io.py`) + `patch_db_taxonomy.py`; `run_omark.sh` (OMA and EukaryOMA
databases, automatic and Eukaryota levels) -> `ref_membership.py` -> `collect.py` -> `reference_families.py` ->
`analyze_benchmark.py` -> `omark_detection.py`; `switch_list.sh` compares two lists of proteomes. The cluster runs were
made at kit commit ea2775e; the scripts here are the later version (`kit/KIT_COMMIT`), which added the analysis
scripts. The two proteomes shown in detail also need OMArk's per-protein
files (`.ump`) of their runs (archived with the per-proteome outputs).
