# 04 OMA on the 11 genomes shared with OMA

Feeds: `figure_sources/oma_benchmark/data/oma11/`, `data/cache/oma_taxonomy.tsv`.

Inputs: the proteomes of the 11 genomes in the FastOMA run, the OMA browser API (OMA All.May2026; answers cached in
the outputs), the EukaryOMA website (protein lists), the tables of step 02 (`oma11_roothogs`, HOG statistics).

1. `kit/fetch_oma_shared.py --species kit/shared_species.tsv`: OMA entries of the 11 genomes (`kit/oma_shared/`).
2. `kit/oma_gene_ages.py match --proteomes <11 proteomes> --oma-shared kit/oma_shared/oma_shared_main.tsv.gz`: run
   proteins matched to OMA entries by sequence (MD5) -> `run2oma.tsv`; `kit/oma_gene_ages.py fetch`: OMA root HOG and
   level of each entry -> `oma_root_levels.json.gz`.
3. `fetch_oma_taxonomy.py`: OMA's taxonomy (All.May2026).
4. `stage_oma11.py`: every gene of the 11 genomes with its OMA root HOG and level and its EukaryOMA rootHOG, level and
   completeness -> `genes.tsv.gz`, `relatives.tsv`.
5. `fetch_oma_metazoa_hogs.py`: members and completeness of every OMA Metazoa root HOG (OMA API) ->
   `oma_metazoa_hogs.tsv.gz`.
