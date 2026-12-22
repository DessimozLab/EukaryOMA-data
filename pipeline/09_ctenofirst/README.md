# 09 The animal ancestor under a ctenophore-first species tree

Feeds: `figure_sources/ctenofirst/data/`.

Inputs (primary): a second FastOMA run with the ctenophores sister to the other animals (CTENOFIRST), the run of the
paper, both re-rooted with the same rule (0.05 / 1).

- Re-rooting and RootHOGs of both runs: `kit/reroot.sh`, `kit/orthoxml_reroot.py`, `kit/reroot_roothogs.py`;
  duplication audits of all branches and of the backbone (`kit/dup_audit.py --branches 33208,6072,6040,10197,Parahoxozoa
  --detail-max-species 800`). `kit/` holds its own copies of the scripts it shares with steps
  02 and 03, at the commit used here (`kit/KIT_COMMIT`).
- Protein -> species of each run: from the species list in the orthoXML header.
- `stage_cteno.py`: branch counts, duplications, families of each run's animal ancestor and their pairing;
  `stage_cteno_domains.py`: domain support of the families found in one ancestor only (website; uses `stage_older_support.py` of step 07).
