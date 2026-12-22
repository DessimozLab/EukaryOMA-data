# 01 Dataset: the proteome collection, the filtered dataset, the species tree

Feeds: `figure_sources/dataset/data/`.

Inputs (primary): the EukaryOMA proteome collection 1.3 (3,314 proteomes; species list
`eukaryoma_OG_dataset_1.3_species_list.csv`) and the OMArk results of every proteome (curation).

1. Filtering: `python select_dataset.py <collection/> <output/> <LUCA.h5>` (a few seconds), with `EukFiltering` of
   `euk_filtering.py`. Best proteome per species, the 2 best species per genus by OMArk quality (mean of % markers not
   missing and % proteins not fragmented), at most 10 proteomes per order and 100 per class, 34 selected species always
   kept; no OMArk thresholds. (The dataset's folder name, `..._p200c10o5g2`, gives a first number that is not the cap
   used.) The order and class caps keep the first proteomes in arbitrary order: a rerun on 3,301 of the 3,314 proteomes
   gave 1,326 proteomes, 1,111 of them among the 1,330 of the paper and the others from the same taxa. The selection of
   the paper is `figure_sources/dataset/data/dataset/` of EukaryOMA-figures.
2. Species trees: written by the same command (`EukFiltering.write_taxa_tree`): the NCBI taxonomy, and the same with its
   uncertain nodes resolved, with the sponges (PORIFIRST, used for the paper) or the ctenophores (CTENOFIRST) sister to
   the other animals; each with a report of the changes.
3. `python pipeline/01_dataset/stage_inputs.py --only fig1` copies the filtered table, `proteomes.txt`,
   `filter_report.tsv`, the tree and its resolution report, and the OMArk summaries of five unicellular holozoans.
   `inputs/manual_lineages.tsv`: lineages, from NCBI, of taxa newer than the local copy of the NCBI taxonomy.

`plot_all_results.py` is OMArk's reader of its result files (LGPL, header in the file).
