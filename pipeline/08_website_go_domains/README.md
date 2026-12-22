# 08 The EukaryOMA website, GO enrichment, domains

Feeds: `data/website/roothog_ids_human.tsv.gz`, `figure_sources/ancestral_metazoa/data/go_enrichment/`,
`figure_sources/ancestral_metazoa/data/domains/`.

- The website (https://eukaryoma.unil.ch, release All.Nov2026) is built from the re-rooted orthoXML of step 02 with
  the browser ids of `kit/orthoxml_browser_ids.py` (nf-oma-browser-build).
- `check_website.py`: the website against the tables of step 02; the website's id of each human gene's rootHOG.
- GO enrichment: run in the website (genes gained or duplicated at Metazoa, rootHOGs with completeness >= 0.3, against
  all HOGs of the animal ancestor); parameters in the folder's `input_parameters.txt`. GO-Figure summaries
  (`-j standard-plus -v 0.05 -si 0.3 -a 20`, terms of depth >= 3). `stage_go_hogs.py`: the HOGs and human genes of
  the enriched terms.
- `stage_domains.py`: CATH/Gene3D domains of the human genes (website API).
