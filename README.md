# EukaryOMA: data and analyses behind the figures

The analyses that turn the FastOMA run of EukaryOMA, and the public resources it is compared with, into the tables
the figures of the paper are drawn from. The figures and those tables are in
[EukaryOMA-figures](https://github.com/DessimozLab/EukaryOMA-figures).

## Steps

Each folder of `pipeline/` is one analysis. Its README gives the inputs, the commands and what they make. Scripts in
`kit/` come from the lab's FastOMA analysis kit, at the commit in `kit/KIT_COMMIT` (the version that made the results);
small curated inputs are in `inputs/`.

| step | analysis | runs on | needs steps | makes (paths in EukaryOMA-figures) |
|---|---|---|---|---|
| `01_dataset` | proteome collection -> filtered dataset, species tree | laptop | - | `figure_sources/dataset/data/` |
| `02_hogs_ancestral_genomes` | HOGs re-rooted at their supported level; ancestral genomes with pyham at four completeness filters | cluster | FastOMA run (05 for the HOG profiles) | `data/intermediate/<run>/` |
| `03_duplication_audit` | root level and species of FastOMA's rootHOGs | cluster | FastOMA run, OMA entries of 04 | `data/external/dup_audit_roothogs.tsv.gz` |
| `04_oma_benchmark` | the 11 genomes shared with OMA: the OMA and EukaryOMA HOG of every gene | laptop, internet | 02, website | `figure_sources/oma_benchmark/data/` |
| `05_families` | benchmark, control and case-study protein families | cluster, internet | FastOMA run, OMA entries of 04 | `figure_sources/families/data/` |
| `06_omark` | OMArk and BUSCO, with OMA and EukaryOMA as references | cluster | website database, 02, 03 | `figure_sources/omark/data/` |
| `07_literature` | families of earlier reconstructions of the animal ancestor | laptop, internet | 02, website | `figure_sources/ancestral_metazoa/data/literature/` |
| `08_website_go_domains` | website, GO enrichment, CATH domains | internet | 02 | `data/website/`, `figure_sources/ancestral_metazoa/data/{go_enrichment,domains}/` |
| `09_ctenofirst` | the animal ancestor under a ctenophore-first tree | cluster, internet | both FastOMA runs, 07, 08 | `figure_sources/ctenofirst/data/` |
| `10_taxonomy` | the NCBI taxa and names the figures use | laptop | EukaryOMA-figures | `data/taxonomy/`, `data/cache/taxonomy_names.tsv` |

## Running a step

1. Get the primary data (below) and fill in `config/paths.yaml`; parameters are in `config/figures.yaml`.
2. Run the commands of the step's README from the root of this repository. Outputs are written in the layout of
   EukaryOMA-figures under the root (`figure_sources/`, `data/`; not tracked by git here).
3. `python tools/verify_outputs.py .` compares them with the published files.

`outputs/MANIFEST.tsv` lists every input file of EukaryOMA-figures with the step that makes it, its size and md5.
Results that come from services that change (OMA browser, EukaryOMA website, AlphaFold database, InterPro) are the
answers of October to December 2026; a rerun can differ.

Curated by hand: the reference families and numbers of `07_literature/inputs/`, `config/fig4_families.tsv`,
`05_families/kit/families.tsv`. Run in a web interface: the GO enrichment of step 08.

## Primary data

| data | used by | where |
|---|---|---|
| FastOMA run of the paper (1,328 proteomes; orthoXML 6.3 GB, RootHOGs.tsv 1 GB, hogmaps, species tree), and its re-rooted orthoXML | 02-09 | Zenodo (DOI to be added on publication) |
| FastOMA run on the ctenophore-first tree | 09 | the same Zenodo record |
| proteome collection 1.3 (3,314 proteomes) and its OMArk results | 01, 06 | the same Zenodo record |
| EukaryOMA website and database, release All.Nov2026 | 04, 06-09 | https://eukaryoma.unil.ch |
| OMA, release All.May2026 (LUCA.h5) and the OMA browser API | 03-06 | https://omabrowser.org |
| supplementary data of the earlier reconstructions | 07 | references in the step's README |

## License

Mozilla Public License 2.0 (`LICENSE`), as FastOMA. `pipeline/01_dataset/plot_all_results.py` is part of OMArk
(GNU LGPL 3 or later). Data taken from OMA, the EukaryOMA website, the AlphaFold
database, InterPro and the cited papers keep the terms of their sources.
