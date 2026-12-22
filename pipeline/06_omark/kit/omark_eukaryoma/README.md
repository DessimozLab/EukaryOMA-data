# EukaryOMA as an OMArk reference: annotation quality of protists

A new branch of the kit, separate from the FastOMA debugging (README.md section 5 points here).

**Question.** BUSCO scores are said to be unreliable for protists. Does OMArk with an omamer database built from
EukaryOMA estimate the quality of a protist proteome better than BUSCO and than OMArk with the OMA database? And how
often does it use protein families that are robust in EukaryOMA but absent from OMA?

**Reference.** The run of 2026-11-01, trimmed at 0.05 / 1 (`orthoxml_reroot.py` 1.2), is the file of the figures, the paper and the website.
Its omamer database is built by hand from the outputs of nf-oma-browser-build (`build_db.sh`, step 4a), with omamer
from the branch `3-pr-merge`: the pipeline's own build (`OMAMER_BUILD`, omamer 2.1.0) crashed.

## Design

**Three tools, run on the same proteomes:**

| method | reference | markers |
|---|---|---|
| BUSCO, protein mode | OrthoDB: `eukaryota_<series>` plus the most specific dataset of the series (panel columns `busco_odb10`, `busco_odb12_2`) | odb10: 255 eukaryota; odb12.2: 125 eukaryota |
| OMArk-OMA | the OMA omamer database (LUCA.h5) that FastOMA used for the run | conserved HOGs of the selected clade |
| OMArk-EukaryOMA | the EukaryOMA omamer database | conserved HOGs of the selected clade |

BUSCO runs in two series:
- odb10 with BUSCO 5.8.2 (the newest BUSCO 5 container): what most protist genome papers report;
- odb12.2 with BUSCO 6.1.0: the current one, with new protist datasets (amoebozoa, ciliophora, rhodophyta, bacillariophyta, oomycota).

No BUSCO dataset exists for Rhizaria, Haptophyta, Cryptophyta, Choanoflagellata, Metamonada or Discoba as a whole (only Euglenozoa). 337 of the 839 panel proteomes therefore get only `eukaryota_odb12.2`.

**Panel** (`panel.tsv`, `make_panel.py`; protists = outside Metazoa, Fungi and Embryophyta):

| set | proteomes | use |
|---|---:|---|
| `reference` | 543 | In the run, so OMArk-EukaryOMA sees its own proteins. Use them for the reference side, coverage and the "beyond OMA" counts, **not** for completeness claims. |
| `heldout` | 113 (99 species) | Not in the run: the fair test. 85 are congeners of a run species. The deeper ones include *Palpitomonas*, *Mantamonas*, *Barthelona*, *Collodictyon*, *Tripos*, *Vitrella*, *Chromera* and nine MAST single-cell genomes. The MAST genomes have no taxid, so their nearest clade is only "Stramenopiles". |
| `heldout_same_species` | 183 | Another proteome (source, strain or assembly) of a run species: re-annotating a species that is already in the reference. |
| flag `hide` | 32 | One reference species per subgroup, for the leave-out database (5b). |
| flag `sim` | 22 | One held-out species per subgroup, for the simulations (step 7). |

The panel also has the input curation's OMArk-OMA scores (`cur_*`) and the nearest run clade of each held-out proteome (`closest_*`).

**Measures** (one figure panel each):
1. Markers per proteome and the clade that defines them (BUSCO dataset; OMArk's selected clade and its species).
2. Completeness: BUSCO C/S/D/F/M; OMArk S/D/M.
3. Share of the proteome that OMArk can judge: consistent / inconsistent / contaminant / unknown.
4. **Beyond OMA:** each OMArk-EukaryOMA marker found in a proteome, classed by the OMA placement of its proteins:
   - `no_oma_family`: no protein has an OMA family;
   - `oma_not_marker`: placed in OMA, but not as an OMArk-OMA marker;
   - `oma_marker`.

   This is crossed with how robust the HOG is in EukaryOMA (CompletenessScore and members, from the database) and with the origin of its run rootHOG: OMA-derived, or linclust (no OMA family; `reference_families.py`).
5. **Simulations with a known answer:**
   - removing 10, 25 or 50% of the genes (observed against expected completeness, and the spread over replicates);
   - fragmenting 20% of the proteins;
   - adding 5 or 10% proteins of a distant protist (the share of contaminant proteins that OMArk calls contamination).
6. Leave-out: the hide species scored with the full and with the hidden-k-mer database (5b).
7. **Control at the same depth** (5c): completeness at Eukaryota for all methods, with BUSCO `eukaryota_<series>` and OMArk forced to Eukaryota. The main runs use each tool as people do (BUSCO's most specific dataset, OMArk's automatic clade), so their markers come from different depths. The control separates the reference (OrthoDB, OMA, EukaryOMA) from the choice of clade.

Each reference's own species are flagged in `reference_membership.tsv` (OMA, EukaryOMA, each BUSCO dataset; species and genus). The comparison is then equally fair to BUSCO and to OMArk-OMA.

## Already computed on the laptop

In `reports/eukaryoma_1328sp_20261101/omark_eukaryoma/` (see its README):
- `curation_baseline/` (`curation_baseline.py`): the input curation's OMArk-OMA scores. Protists have a median of 46% unknown proteins (animals 11%) and 35% consistent (animals 83%). For 199 of 543 protists OMArk detected only Eukaryota or LUCA.
- `reference_families/` (`reference_families.py`): EukaryOMA rootHOGs that are OMA-derived or linclust (OMA has no family for them).
  - 543,486 linclust rootHOGs would enter an omamer database: ≥ 6 genes or CompletenessScore ≥ 0.5, as nf-oma-browser-build filters.
  - 6,924 robust linclust rootHOGs are rooted in protist-only clades, next to 9,656 robust OMA-derived ones (robust: ≥ 6 genes, ≥ 3 species, CompletenessScore ≥ 0.5).

## Steps on the cluster

The kit clone is `$SCRATCH/fastoma_debug_kit` (`git pull`). Below, `B=$SCRATCH/omark_bench` is the benchmark folder; the commands are run from the kit clone. No conda: a venv holds omamer and OMArk, and BUSCO runs from containers.

**0. Environments and data, once (login node).**
```bash
module load gcc python/3.12.12 singularityce
bash omark_eukaryoma/setup_venv.sh --venv $HOME/venvs/omark_bench --taxa $B/taxa.sqlite
mkdir -p $B/containers
singularity pull --dir $B/containers docker://ezlabgva/busco:v6.1.0_cv3
singularity pull --dir $B/containers docker://ezlabgva/busco:v5.8.2_cv1
```
`setup_venv.sh` builds a venv with three things:
- **omamer** from the branch `3-pr-merge` of DessimozLab/omamer (commit 7818330), with pysais for `mkdb` (step 4a).
  - The branch reports itself as 2.1.2. `<venv>/omark_bench_env.txt` records the commit.
  - omamer 2.2.0 (PyPI) contains the branch, plus a fix for `--reduced_alphabet` only.
  - The branch reads LUCA.h5 (a v2.0 database) and new databases. Avoid 2.1.1: it writes N/A everywhere, and OMArk excludes it.
- **OMArk 0.5.0**, with ete3.
- **The NCBI taxonomy** for `omark -e`, built by `--taxa`. Recent taxids need a recent dump.

It needs Python 3.10–3.12 (omamer needs ≥ 3.10, OMArk 0.5.0 < 3.13) and a C compiler, because pysais is compiled.

**In every new shell**, before running or submitting anything (jobs inherit the environment):
```bash
module load gcc python/3.12.12 singularityce; source $HOME/venvs/omark_bench/bin/activate
```

**1. Proteomes** (minutes):
```bash
D=$WORK/eumetazoa_stuff/ulti_dataset/final_datasets
bash omark_eukaryoma/proteomes.sh --run <FastOMA run folder> --dataset $D/eukaryoma1.3 --collection-only -o $B
```
- **Which collection: 1.3 only**, the current one (decided 2026-11-24). `--collection-only` takes every row from it, the reference rows too.
  - The run itself was built from `eukaryoma1.2/proteome`: its input list (`proteomes.txt` of `unres_nemachanged_newdb2_wHplus30_p200c10o5g2`) names that folder for 1,318 of its 1,329 species. A reference row's 1.3 file can therefore differ from the sequences in EukaryOMA; `switch_list.sh` (step 1b) says which.
  - The first lists searched 1.2 first, then 1.3, for every row. All 839 files hold the same sequences in 1.3 (`switch.tsv`, 2026-11-24), so no result changed when the list was switched to 1.3.
- **Where each proteome comes from.**
  - `--dataset` is a folder of the input collection (`proteome/<name>.fa`) or its `proteome/` folder itself. Repeat it to search several folders, in the order given.
  - Without `--collection-only`, reference rows take the run's own copy (`<infer_roothogs task>/proteome/<taxid>.fa`) while it exists. By 2026-11-23, 542 of the 543 copies were gone (`/scratch` deletes old files when space runs short).
- **Two reference rows differ from the run.** The run took 11 species from OMA (`OMA_proteomes/<code>.fa`). Two are panel reference rows, `BR3_M_brevicollis` (MONBE) and `LUK_Chlamydomonas_reinhardtii` (CHLRE): the collection's file is another annotation of the species than the one in EukaryOMA.
- The collection is on `/work`. The scripts only read it: every output goes to `$B` on `/scratch`. The containers must bind `/work` (step 2).
- `protein_species.tsv.gz` (the run's protein ids) is written only while the run still has all its proteomes. Only `reference_families.py --protein-species` needs it.
- `$B/missing.tsv` lists the files that were not found.
- `$B/proteomes_info.txt` names the OMA database FastOMA used: use that file in step 3.
  - It comes from a hogmap that is still there, else from `--omamer_db` in `.nextflow.log`. A relative path (the Snakemake runs give `in_folder/omamerdb.h5`) is taken from the launch folder, and links are followed to the file itself.
  - If the file is gone, the line says so: use a backup copy, or the current `LUCA.h5` from https://omabrowser.org/All/LUCA.h5.
- Also written: `proteome_stats.tsv` (start-Met share, lengths: hints at genome vs transcriptome) and `protein_species.tsv.gz`.

**1b. Switching to another list** (e.g. from the 2026-11-23 lists to 1.3 only), once no job of `$B` is running:
```bash
bash omark_eukaryoma/proteomes.sh --run <FastOMA run folder> --dataset $D/eukaryoma1.3 --collection-only -o $B/next13
bash omark_eukaryoma/switch_list.sh $B $B/next13              # compare only: $B/next13/switch.tsv, counts by set
bash omark_eukaryoma/switch_list.sh $B $B/next13 --apply      # switch
```
- Each proteome is `identical` (the same sequences, whatever the path; gzip is undone first), `changed`, `old_missing` (the old file is gone, so it cannot be checked), `gone` (not in the new list) or `new`.
- `--apply` moves the results of the changed, old_missing and gone proteomes to `$B/superseded/<date>/`, with the old list (nothing is deleted), and installs the new list in `$B`.
- Then submit steps 2, 3, 5 and 5c again: they redo only the proteomes without results. For OMArk-OMA use `$B/LUCA.taxfix.h5`.

**2. BUSCO**, both series (protein mode; about 5-15 min per proteome and dataset), from the containers:
```bash
BU6="singularity exec -B /scratch,/work $B/containers/busco_v6.1.0_cv3.sif busco"
bash omark_eukaryoma/run_busco.sh $B --series odb12.2 --busco "$BU6" --download $B/busco_downloads --list-datasets   # prints the download command; run it here
sbatch --array=1-20 -c 8 --mem 16G -t 24:00:00 --wrap "bash omark_eukaryoma/run_busco.sh $B --series odb12.2 --busco '$BU6' --download $B/busco_downloads --chunks 20"
BU5="singularity exec -B /scratch,/work $B/containers/busco_v5.8.2_cv1.sif busco"   # then the same two commands with --series odb10 --busco "$BU5"
```
- A container sees only the folders bound into it. `-B /scratch,/work` makes both the benchmark folder (`/scratch`) and the held-out proteomes (`/work`) visible.
- Before running BUSCO, `run_busco.sh` checks that the container can read the task's proteomes and write `$B/busco`. If it can't, the script stops and names the path.
- 5.8.2 is the newest BUSCO 5 image (there is no 5.8.3 image).

**3. OMArk-OMA** (one omamer search per array task, then OMArk on each proteome):
```bash
python3 omark_eukaryoma/db_info.py --db <LUCA.h5> -o $B/db/oma -e $B/taxa.sqlite      # HOG table + TaxID check
sbatch --array=1-20 -c 8 --mem 96G -t 24:00:00 --wrap "bash omark_eukaryoma/run_omark.sh $B --db oma=<LUCA.h5> --chunks 20 -e $B/taxa.sqlite"
```
- `--db` takes `LABEL=FILE`. In a `--wrap` command a variable such as `$O` is filled in when you submit: if it is empty, every task stops at once (`--db oma=: no file after '='`). Check it first with `ls -lL $O`.
- **`TypeError: 'NoneType' object is not iterable`** in a proteome's `omark.log`: OMArk 0.5.0 placed the proteome mostly at OMA's root, `LUCA`, whose TaxID is 0 (step 4, "Why that matters"). The input curation detected `LUCA` for 29 panel proteomes, several with under 200 proteins. Redo them with a copy of the database whose `LUCA` has TaxID 131567 (cellular organisms):
  ```bash
  sbatch -c 1 --mem 16G -t 2:00:00 --wrap "python3 omark_eukaryoma/patch_db_taxonomy.py --db $O --out $B/LUCA.taxfix.h5 -e $B/taxa.sqlite --root-taxid 131567"
  ```
  Then submit the step 3 and 5c commands again with `$B/LUCA.taxfix.h5` in place of `$O`. Only the proteomes without `.sum` are redone, on their existing placements, and `database.txt` records the copy. The copy changes nothing for the others: their clade never had TaxID 0, and `LUCA` is not of rank `domain`.
  - On the run's LUCA.h5 the copy changed 6,596 rows: `LUCA` (0 → 131567) and 6,595 negative or unknown TaxIDs (OMA gives some genomes, e.g. bacterial strains, negative ids), each set to its nearest valid ancestor's.

## The EukaryOMA omamer database

**4a. Build it by hand** (once; several hours). First the checks, on the login node (seconds), then the build:
```bash
bash omark_eukaryoma/build_db.sh --browser <nf-oma-browser-build outdir> -o $B/EukaryOMA.h5 --check
sbatch -c 8 --mem 300G -t 48:00:00 --wrap "bash omark_eukaryoma/build_db.sh --browser <nf-oma-browser-build outdir> -o $B/EukaryOMA.h5"
```
- **Input.** The outdir is the pipeline's `--outdir` of the website build (the 1.2 trimmed file, converted by `orthoxml_browser_ids.py`). It holds `data/OmaServer.h5` and `data/speciestree.nwk`.
- **Command.** The same as the pipeline's `OMAMER_BUILD`: `omamer mkdb --oma_path <data> --min_fam_size 6 --min_fam_completeness 0.5 --logic OR --k 6`. The root taxon is the tree's root, i.e. all of EukaryOMA; `--root LEVEL` builds a clade.
- **Why by hand.** With `--omamer_levels`, nf-oma-browser-build 1.6 builds with omamer 2.1.0, on 1 CPU and with 18 GB for a level other than LUCA or Metazoa. On EukaryOMA it crashed (its error is not recorded here). Among the fixes of the branch `3-pr-merge`:
  - an endless loop on duplications nested directly in another duplication (FastOMA output): `HOG:1.1a.1a` without `HOG:1.1a` became its own parent, and memory grew until the job died;
  - duplicate taxon names below the root, which also looped (now an error);
  - tree reading: the species tree is read with Bio.Phylo, and numeric internal names (taxids) stay names.
- **Before mkdb** (in `EukaryOMA.h5.oma_path/`: `OmaServer.h5` linked, the tree rewritten):
  - **Quotes** (`newick_quotes.py`). pyoma's `speciestree.nwk` puts a scientific name with a space (or `'`, `()`, `[]`) in double quotes. The branch reads the tree with Bio.Phylo, which only knows single quotes: it cut such names at their spaces and commas, and mkdb stopped with `taxon names ... must be unique, 87 names are used more than once: acuminata", affinis", ...`. The copy has the names in single quotes, with a `'` inside a name doubled (`''`, the Newick rule), which Bio.Phylo (1.88) reads as pyoma wrote them. Three species have such names: Bergia sp. 'catenularis', Coregonus sp. 'balchen' and Ostreococcus sp. 'lucimarinus'. omamer 2.1.x read them with ete3 (`quoted_node_names=True`), and 2.2.0 has the branch's reader.
  - **Names** (`check_oma_path.py`). The tree is read with omamer's own reader: names must be unique, non-empty and ASCII below the root taxon. Every leaf must also be a `/Genome` SciName or UniProtSpeciesCode. Every name must be a `/Taxonomy` Name: mkdb looks the NCBI TaxIDs up this way at the very end of the build, and stops otherwise. Exit code 3 if not.
- **Outputs.**
  - `EukaryOMA.h5`.
  - `EukaryOMA.h5.check.txt`: the checks.
  - `EukaryOMA.h5.build.txt`: omamer commit, inputs, settings, time, peak memory and `omamer info`.
  - `EukaryOMA.h5.mkdb.log`: omamer's log; follow it with `tail -f`.
- **Memory.** About 18 bytes per residue of the families kept (suffix array plus k-mer arrays), plus the tables. 300 GB leaves room. The peak is in `.build.txt`, and `sacct -j <job> -o JobID,State,Elapsed,MaxRSS` shows it too.
- **Other input, not used here.** `omamer mkdb --orthoxml FILE --sequences FASTA... --species_tree NWK` builds from an orthoXML and the proteomes directly. On the branch it gives the same database as the browser build.

**4. Check the database before OMArk.**
```bash
python3 omark_eukaryoma/db_info.py --db $B/EukaryOMA.h5 -o $B/db/euk -e $B/taxa.sqlite --ids <the website's .browser.orthoxml>.ids.tsv.gz
```
`SUMMARY.md` lists the HOG levels whose TaxID is 0, negative or unknown to `taxa.sqlite`.
- **Why that matters.** OMArk 0.5 calls `ete3 get_lineage()` on the TaxID of the clade it starts from: the most frequent level of the query's placements. A TaxID of 0 then raises TypeError, and an unknown one raises ValueError.
- **The risk** is custom clades (`Opimoda_plus`, `internal_0`, ...) and taxids newer than the dump.

If any are listed:
```bash
python3 omark_eukaryoma/patch_db_taxonomy.py --db $B/EukaryOMA.h5 --out $B/EukaryOMA.taxfix.h5 -e $B/taxa.sqlite
```
- This changes only `/Taxonomy/TaxID`: the name's taxid, else the nearest valid ancestor's, else `--root-taxid` (default 2759). The placements and OMArk's walk up the database tree are unchanged.
- The copy names its original (`.source`): `run_omark.sh` accepts it as the same database, to go on with a run or a control begun with the original.
- `--ids` maps each family to the run's rootHOG (via `orthoxml_browser_ids.py`).

**5. OMArk-EukaryOMA:** as step 3 with `--db euk=$B/EukaryOMA.h5` (or the `.taxfix.h5`).

**5b. Leave-out database (optional):**
```bash
sbatch -c 8 --mem 300G -t 48:00:00 --wrap "bash omark_eukaryoma/holdout_db.sh --browser <nf-oma-browser-build outdir> -o $B/EukaryOMA_hidden.h5"
```
Then run step 5 with `--db euk_hidden=$B/EukaryOMA_hidden.h5 --sets reference`.

omamer only drops the hidden species' k-mers. Their proteins, HOGs and taxonomy stay, and OMArk counts them in its choice of clade and in the 80% rule. This removes the query's placement advantage, not its weight in the markers.

**5c. Control at the Eukaryota level.** OMArk again on the placements of steps 3 and 5 (linked, no new omamer search), with `-r domain`. Submit each with a dependency on its automatic run (`J_OMA`, `J_EUK`: the job ids of steps 3 and 5; `--db` must be the same file):
```bash
sbatch --dependency=afterany:$J_EUK --array=1-20 -c 2 --mem 64G -t 24:00:00 --wrap "bash omark_eukaryoma/run_omark.sh $B --db euk_eukaryota=$B/EukaryOMA.taxfix.h5 --placements euk --rank domain --chunks 20 -e $B/taxa.sqlite"
sbatch --dependency=afterany:$J_OMA --array=1-20 -c 2 --mem 64G -t 24:00:00 --wrap "bash omark_eukaryoma/run_omark.sh $B --db oma_eukaryota=<LUCA.h5> --placements oma --rank domain --chunks 20 -e $B/taxa.sqlite"
```
- **Rank name.** `domain` is Eukaryota's NCBI rank in dumps from 2025; older dumps call it `superkingdom`. Check with `NCBITaxa(dbfile=...).get_rank([2759])`.
- **Clade reached.** `-r` takes the highest clade of that rank above the query, judged by the database TaxIDs.
  - For EukaryOMA this must be the root, `internal_0`, so its TaxID must be 2759. `patch_db_taxonomy.py` gives it 2759 if it had no valid taxid (`.taxid_changes.tsv`); otherwise see `db/euk/taxonomy.tsv`.
  - Custom clades below the root that also carry 2759 are passed over on the way up.
  - For OMA it is `Eukaryota`.
  - The `.sum` names the clade: check one proteome first.
- **Use completeness only.** At the Eukaryota level almost every placed protein is consistent, so consistency says little.
- **Time.** OMArk took 8 h 40 min for 42 proteomes at the Eukaryota level with the OMA database (one task, 2026-11-23). A task that hits its time limit leaves proteomes without `.sum`; submitting again does the rest.
- **Outputs.** `omark/euk_eukaryota/` and `omark/oma_eukaryota/` become the methods `omark_euk_eukaryota` and `omark_oma_eukaryota` in `collect.py` and `analyze_benchmark.py`. BUSCO's `eukaryota_<series>` is the matching method.

**6. Collect** (cluster; then copy `$B/results` to the laptop):
```bash
python3 omark_eukaryoma/ref_membership.py --panel omark_eukaryoma/panel.tsv --db oma=$B/db/oma/taxonomy.tsv --db euk=$B/db/euk/taxonomy.tsv --busco-download $B/busco_downloads -e $B/taxa.sqlite -o $B/reference_membership.tsv
python3 omark_eukaryoma/collect.py $B --db-info euk=$B/db/euk --db-info oma=$B/db/oma -o $B/results
```

**7. Simulations** (before step 6): `bash omark_eukaryoma/sim_prepare.sh $B`. Then run steps 2, 3 and 5 again with `--list $B/sim/proteomes.tsv`.

**8. Laptop.**
```bash
python3 omark_eukaryoma/analyze_benchmark.py results --panel omark_eukaryoma/panel.tsv --families reports/eukaryoma_1328sp_20261101/omark_eukaryoma/reference_families -o reports/eukaryoma_1328sp_20261101/omark_eukaryoma/benchmark_<date>
```
It writes `per_species.tsv`, `by_group.tsv`, `agreement.tsv`, `beyond_oma_species.tsv`, `beyond_oma_levels.tsv`, `simulations.tsv` and `draft.png`. Their columns are described in the script.
- **Flags in `per_species.tsv`.**
  - `oma_domain` is the clade the OMArk-OMA control reached. `Bacteria` or `LUCA` means that OMArk-OMA judged a protist outside eukaryotes: 30 of 838 proteomes on 2026-11-25.
  - `euk_at_root`: OMArk-EukaryOMA found no clade below the database root (25 of 112 held-out proteomes).
- **Origin of the run rootHOGs.** In `links.tsv.gz` they carry the top group's id suffix (`HOG:0221387_1`, from the browser ids). The analysis drops it to find their origin in `reference_families/roothogs.tsv.gz`, and prints how many it found.
- **Long fields.** A marker of a large family can list over 16,000 proteins in one field, so the script lifts csv's default field limit (131,072 characters).
- `excluded.tsv` (next to the script) lists proteomes left out of every table, with the reason; the output's `excluded.tsv` repeats them. `MICH_Amoebidium_appalachense_Trinity_nonfilt` (held out) is not a protein file, in 1.2 and in 1.3: both BUSCO versions stop with "Please provide a protein file as input", and OMArk's results on it mean nothing.

## What the scripts rely on

Read from the sources on 2026-11-06: OMArk 0.5.0, omamer 2.1.2, BUSCO 6.1.0 / 5.8.3, nf-oma-browser-build 1.6.0; on
2026-11-22: the omamer branch `3-pr-merge` (commit 7818330) and the pipeline's `OMAMER_BUILD` settings.

**OMArk**
- Writes `<name>.sum`, `.omq` (conserved HOGs by status: Single / Overspecific_S / Underspecific = S; Duplicated = D unexpected; Overspecific_D = D expected; Lost = M), `.ump` (proteins by class), `.tax` and `_detailed_summary.txt`.
- **Query taxon** (the `.tax` file's `Closest`, read in the v0.5.0 source on 2026-11-25). It is found from the placements on the database's own tree, by clade name, not by TaxID.
  - The search walks down from the root (`get_likely_spec`). A child clade is taken only if its placements pass count thresholds relative to its parent's. Where no child passes, the search stays at the current clade.
  - With EukaryOMA it stayed at the root for 25 of the 112 held-out proteomes: *Salpingoeca*, *Chromera*, *Vitrella*, *Palpitomonas*, MAST.
  - **The thresholds** (read verbatim in species_determination.py, files.py and omark.py).
    - Only full-length placements count: overlap ≥ 0.8, length ≥ half the sub-HOG's median, and family_p > 70.
    - Each HOG counts once, at its own level. Levels with ≤ 2 HOGs drop out. A clade's score is the share of its HOGs that are hit.
    - A node considers only the candidate clade from below with the highest score. It takes that clade only if both hold:
      - the clade's HOGs hit > the node's HOGs hit × (the node's HOGs with a sub-HOG at that clade / all the node's HOGs);
      - the clade's score > the node's score × the clade's share of the node's species.
    - Otherwise the node returns itself.
    - Other clades that pass become contaminant clades. `Closest` is the detected clade with the most proteins.
  - **`omark_detection.py`** redoes this from the tables of `db_info.py`. It prints both tests at the root (or `--node`) for every candidate clade. It gives OMArk's `Closest` for all 113 held-out proteomes.
  - `--exclude-ump` leaves out the proteins another OMArk run called contamination.
  ```bash
  python3 omark_eukaryoma/omark_detection.py --db $B/db/euk $B/omark/euk/<name>/<name>.omamer [...] [--exclude-ump $B/omark/oma/<name>/<name>.ump] --tsv detection.tsv
  ```
  - Example, *Salpingoeca punica*: it hits 1,704 root HOGs but only 72 choanoflagellate HOGs, against a bar of 287, so OMArk stays at the root. Held-out proteomes pass through a close relative in the database, e.g. *Alphamonas* through *Voromonas* (61 against 26).
- **Bacteria.** EukaryOMA has no prokaryotes, so OMArk-EukaryOMA calls no bacterial contamination and counts bacterial proteins placed in eukaryotic families as consistent. Of the 4,149 proteins of *S. punica* that OMArk-OMA calls Bacteroidia, EukaryOMA places 93%.
- **Clade:** walks up the database taxonomy from the start clade to the first clade with ≥ 5 species (`-n`).
- **Conserved HOG:** spans the clade in ≥ 80% of its species. The query species is **not** excluded.
- A protein counts as placed with any hogid; no score filter.
- **No option names the clade.**
  - `-t TAXID` only replaces the detection of the query taxon: OMArk maps the taxid's NCBI lineage onto the database taxonomy by name. The EukaryOMA database has pyoma's NCBI scientific names, so it would work there.
  - `-r RANK` makes OMArk take the highest clade of that NCBI rank on its way up, judged from the database TaxIDs. Unranked NCBI clades (Alveolata, Stramenopiles, Sar) cannot be chosen this way. Eukaryota is `superkingdom` in NCBI dumps before 2025 and `domain` after.
  - `-c` outputs the conserved HOGs only. It is not a clade option.
- All runs use the automatic mode: the query taxon is detected from the placements, and both databases run alike.
- **TaxIDs.** OMArk calls ete3 `get_lineage()` on the TaxID of the clade it detects, in every mode. A TaxID of 0 (EukaryOMA's custom clades, OMA's `LUCA`) stops it with `TypeError: 'NoneType' object is not iterable`; a taxid unknown to `taxa.sqlite`, with ValueError. `patch_db_taxonomy.py` makes a copy without them.
- `run_omark.sh` goes on with a run only with its first database (or a TaxID-patched copy of it) and its first `--rank`/`--placements`, as recorded in `omark/<label>/database.txt`.
  - The records of the controls written before 2026-11-25 show the value twice (`-r domaindomain`, `linked from omark/eukeuk`). They are read as `-r domain` and `omark/euk`.

**omamer mkdb** (branch `3-pr-merge`)
- Two inputs:
  - `--oma_path DIR`: OmaServer.h5 and speciestree.nwk; a `data/` subfolder is found by itself;
  - `--orthoxml` + `--sequences`, plus `--species_tree` unless the orthoXML has a taxonomy.
- The root taxon defaults to the tree's root. Taxon names below it must be unique and ASCII.
- The tree is read with Bio.Phylo: names with spaces must be in single quotes (pyoma writes double quotes: `newick_quotes.py`).
- `-t` sets numba's threads for the k-mer table; the suffix array (pysais) uses one thread. `-t` may not exceed the job's CPUs.
- pysais (`omamer[build]`) is needed for `mkdb` only.

**omamer search**
- One row per protein (`top_n_fams` 1).
- Several rows (FastOMA's hogmaps) inflate OMArk's counts, so the benchmark searches again.
- Sequences shorter than k = 6 are dropped; gzipped queries are not read.
- `-d/-q/-o/-t` = `--db/--query/--out/--nthreads`.

**BUSCO**
- Always give the full dataset name; the default series differs by version.
- `full_table.tsv` is read by its `# Busco id` header.
- `info/species.info` lists the dataset's species (odb10: taxid TAB name; odb12: taxid space name).

## Caveats

- The `reference` set is circular for OMArk-EukaryOMA. OMArk-OMA is circular too for the 11 genomes OMA shares with the run (`shared_species.tsv`) and any other OMA species (`reference_membership.tsv`).
- The held-out set is mostly congeners: it tests a new genome of a sampled genus, not a new lineage. The deeper held-out proteomes are few.
- `data_type_guess` knows genomes only from NCBI/Ensembl file names. Use `proteome_stats.tsv` (start-Met share) as the data-type covariate.
- Simulated removal is random; real annotation gaps are not.

## Self-test

`bash omark_eukaryoma/tests/selftest.sh` runs every step on stub tools that write the formats above (seconds).
