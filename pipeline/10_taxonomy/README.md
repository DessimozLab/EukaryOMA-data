# 10 NCBI taxonomy and names used by the figures

Feeds: `data/taxonomy/taxa_subset.sqlite`, `data/cache/taxonomy_names.tsv`.

The figures look up NCBI lineages, ranks and names with ete3. EukaryOMA-figures ships ete3's own database restricted
to the taxa the figures ask for (8,441 taxa, 1.7 MB instead of 0.6 GB): every figure is built on the full database
(ete3 3.1.3 taxa.sqlite of 2024-01-16) with the recorder of `eukfig/taxonomy.py` (`EUKFIG_TAXONOMY_RECORD`), then
`taxa_subset.py` copies those taxa, all their ancestors, the merged ids among them and the synonyms of the names
looked up, with the same schema and version. It answers every recorded query as the full database does.
`sitecustomize.py` (on `PYTHONPATH`, with `EUKFIG_AUDIT_DIR`) logs every file a build reads: the list of the figures'
inputs (`outputs/MANIFEST.tsv`). `taxonomy_names.tsv`: names of the run's nodes, cached.
