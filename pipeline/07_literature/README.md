# 07 Earlier reconstructions of the animal ancestor

Feeds: `figure_sources/ancestral_metazoa/data/literature/`.

Inputs: the supplementary data of Paps & Holland 2018 (Supplementary Data 10), Richter et al. 2018 (figshare
5686984), Fernández & Gabaldón 2020; the human and mouse proteomes of the run; Ensembl GRCh38 peptides; the RootHOGs
of step 02; the EukaryOMA website; the AlphaFold database; TM-align.

- `stage_literature.py`: the families of each paper on the run's human genes (mouse genes mapped to human for
  Richter et al.).
- `stage_older_support.py`: evidence for the families that EukaryOMA dates older than the animal stem (website
  members, AlphaFold models, TM-scores).
- `inputs/key_families.tsv`, `inputs/literature_numbers.tsv`: curated by hand from the reviews (Sebé-Pedrós 2017,
  Ros-Rocher 2021, Brunet & King) and the papers' own numbers.
