#!/usr/bin/env python3
"""Species panel of the annotation-quality benchmark (omark_eukaryoma/README.md): the unicellular eukaryotes (protists)
of the EukaryOMA input collection, inside and outside the run, with what the cluster scripts need to find their
proteomes and what the analysis needs to stratify them.

  python3 omark_eukaryoma/make_panel.py \
      --full  ../../eukaryoma_input/bu30_10503005_resolved/omark_df_saved_basic_ultrafilt_wHplus30_p100c50o30g5_wTaxId.csv \
      --final ../../eukaryoma_input/newdb2_wHplus30_p200c10o5g2/filtered_df_saved_newdb2_wHplus30_p200c10o5g2.csv \
      --proteomes ../../eukaryoma_input/newdb2_wHplus30_p200c10o5g2/proteomes.txt \
      --tree  <run>/species_tree_checked.nwk [--busco-lineages omark_eukaryoma/busco_lineages.tsv] \
      -o omark_eukaryoma/panel.tsv

Protists: everything outside Metazoa, Fungi and Embryophyta (NCBI taxonomy, ete3's local database).
Sets:
  reference             in the run (proteome file <taxid>.fa of the run, a leaf of its species tree)
  heldout_same_species  not in the run, but another proteome of the same taxid is
  heldout               not in the run, nor its taxid; closest_* give the lowest NCBI clade with a run species
Flags (fixed rules, no randomness):
  hide  one reference species per subgroup with >= 4 reference species (highest OMArk completeness of the input
        curation, then most proteins): the species to hide in a leave-out omamer database (holdout_db.sh)
  sim   one heldout species per subgroup (highest curation completeness, >= 50%): the proteomes of the simulations
        (degrade.py)
BUSCO lineages (--busco-lineages busco_lineages.tsv; columns dataset, odb, taxid, n_buscos): per OrthoDB series (odb10,
odb12, odb12.2; columns busco_odb10, busco_odb12, busco_odb12_2), the most specific dataset whose taxid is in the
species' lineage (eukaryota_<odb> at least).
"""
import argparse
import collections
import csv
import re
import sys
import warnings

NON_PROTIST = {33208: "Metazoa", 4751: "Fungi", 3193: "Embryophyta"}
# major groups: NCBI clade name -> group name (resolved to taxids with ete3; checked in this order)
GROUP_NAMES = [
    ("Alveolata", "Alveolata"), ("Stramenopiles", "Stramenopiles"), ("Rhizaria", "Rhizaria"),
    ("Haptista", "Haptista"), ("Cryptophyceae", "Cryptista"), ("Rhodophyta", "Rhodophyta"),
    ("Rhodelphea", "Rhodelphea"), ("Glaucocystophyceae", "Glaucophyta"), ("Chlorophyta", "Chlorophyta"),
    ("Prasinodermophyta", "Prasinodermophyta"), ("Streptophyta", "Streptophyte algae"),
    ("Discoba", "Discoba"), ("Metamonada", "Metamonada"), ("Amoebozoa", "Amoebozoa"),
    ("Choanoflagellata", "Holozoa (protists)"), ("Ichthyosporea", "Holozoa (protists)"),
    ("Filasterea", "Holozoa (protists)"),
    ("Opisthokonta incertae sedis", "Holozoa (protists)"),   # Corallochytrium, Syssomonas, Tunicaraptor
    ("Rotosphaerida", "Holomycota (protists)"), ("Aphelida", "Holomycota (protists)"),
]
GROUPS = []   # (taxid, group), filled in main()
COLS = ["name", "taxid", "taxid_ncbi", "lineage_source", "species", "group", "subgroup", "set", "closest_clade",
        "closest_rank",
        "closest_n_ref", "run_fasta", "dataset_fasta", "data_type_guess", "n_proteins",
        "cur_complete", "cur_single", "cur_duplicated", "cur_missing", "cur_consistent", "cur_inconsistent",
        "cur_contaminant", "cur_unknown", "cur_detected", "busco_odb10", "busco_odb10_n", "busco_odb12",
        "busco_odb12_n", "busco_odb12_2", "busco_odb12_2_n", "hide", "sim"]
SERIES = ("odb10", "odb12", "odb12.2")


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def name_key(fn):
    """(genus, epithet, strain) of a proteome file name without its source prefix, lower case, alphanumerics only."""
    s = re.sub(r"^(NCBI|ENS)_", "", re.sub(r"^[A-Z]+\d*_", "", fn))
    if re.match(r"GC[AF]_", s):   # assembly accessions carry no name
        return None
    t = [re.sub(r"[^a-z0-9]", "", x.lower()) for x in s.split("_")]
    return tuple((t + ["", "", ""])[:3])


def same_strain(a, b):
    """Two proteome names of one organism: same binomial, or same genus + 'sp' + strain names where one starts with
    the other (Blastocystis_sp_subtype4-isolateWR1 / Blastocystis_sp_subtype4)."""
    ka, kb = name_key(a), name_key(b)
    if ka is None or kb is None or ka[0] != kb[0] or not ka[0]:
        return False
    if ka[1] != "sp" and kb[1] != "sp":
        return ka[1] == kb[1] and ka[1] != ""
    if ka[1] == kb[1] == "sp" and len(ka[2]) >= 3 and len(kb[2]) >= 3:
        return ka[2].startswith(kb[2]) or kb[2].startswith(ka[2])
    return False


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", required=True, help="OMArk curation table of all candidate proteomes (with Taxid)")
    ap.add_argument("--final", required=True, help="table of the proteomes selected for the run")
    ap.add_argument("--proteomes", required=True, help="proteomes.txt of the run's input: path,taxid")
    ap.add_argument("--tree", required=True, help="the run's species tree (leaves are taxids)")
    ap.add_argument("--busco-lineages", help="busco_lineages.tsv (dataset, odb, taxid, n_buscos)")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    from ete3 import NCBITaxa, Tree
    ncbi = NCBITaxa()
    tr = ncbi.get_name_translator([n for n, _ in GROUP_NAMES])
    for n, g in GROUP_NAMES:
        if n not in tr:
            sys.exit(f"NCBI taxonomy has no clade named {n}")
        GROUPS.append((tr[n][0], g))

    tree = Tree(a.tree, format=1)
    leaf_node = {int(lf.name): lf for lf in tree.get_leaves()}
    run_file = {}   # Filename -> taxid used as the run's proteome file name
    with open(a.proteomes) as fh:
        for line in fh:
            path, _, tx = line.strip().rpartition(",")
            if path and tx.isdigit() and int(tx) in leaf_node:
                run_file[re.sub(r"\.fa$", "", path.rsplit("/", 1)[-1])] = int(tx)
    final = {r["Filename"]: r for r in read_csv(a.final)}
    rows = read_csv(a.full)
    run_taxa = set(run_file.values())

    lin_cache = {}

    def ncbi_lineage(t):
        if t not in lin_cache:
            try:
                lin_cache[t] = ncbi.get_lineage(t)
            except ValueError:
                lin_cache[t] = None
        return lin_cache[t]

    def lineage(tx, fn):
        """(lineage, source): NCBI; for a taxid newer than the local NCBI database, the lineage of its nearest
        ancestor in the run's species tree (run species) or of the genus in the proteome's name (others)."""
        lin = ncbi_lineage(tx) if tx else None
        if lin:
            return lin, "ncbi"
        if tx in leaf_node:
            node = leaf_node[tx].up
            while node is not None:
                if node.name.isdigit() and ncbi_lineage(int(node.name)):
                    return ncbi_lineage(int(node.name)) + [tx], "tree"
                node = node.up
        genus = re.sub(r"^[A-Z]+\d*_", "", fn).split("_")[0]
        if genus.startswith("MAST"):   # uncultured marine stramenopiles (single-cell genomes), no taxid
            genus = "Stramenopiles"
        t = ncbi.get_name_translator([genus]).get(genus)
        if t and ncbi_lineage(t[0]):
            return ncbi_lineage(t[0]) + ([tx] if tx else []), "name"
        return None, ""

    def taxid_of(r):
        fn = r["Filename"]
        if fn in run_file:
            return run_file[fn]
        for src in (final.get(fn, {}), r):
            v = src.get("Taxid", "")
            if v not in ("", "nan", None):
                return int(float(v))
        return None

    # the same organism from another source often has no taxid (EUK3_Choanocystis_sp_HF-7 vs LUK_Choanocystis_sp_HF-7):
    # compare the names without the source prefix
    run_by_genus = collections.defaultdict(list)
    for fn in run_file:
        if name_key(fn) is not None:
            run_by_genus[name_key(fn)[0]].append(fn)

    # every NCBI ancestor of the run's species -> number of run species below it
    n_ref_below = collections.Counter()
    for fn, t in run_file.items():
        for x in lineage(t, fn)[0] or []:
            n_ref_below[x] += 1

    out = []
    for r in rows:
        tx = taxid_of(r)
        lin, lsrc = lineage(tx, r["Filename"])
        if lin is None:
            print(f"no lineage for {r['Filename']} ({tx}); skipped", file=sys.stderr)
            continue
        if any(k in lin for k in NON_PROTIST):
            continue
        names = ncbi.get_taxid_translator(lin)
        sp_name = names.get(lin[-1], "") if lsrc == "ncbi" else \
            (final.get(r["Filename"], {}).get("species") or re.sub(r"^[A-Z]+\d*_", "", r["Filename"]).replace("_", " "))
        group = next((g for k, g in GROUPS if k in lin), None)
        i = lin.index(2759) if 2759 in lin else 0
        below = [names.get(x, sp_name) for x in lin[i + 1:]]
        if group is None:   # orphan lineages: CRuMs, Ancyromonadida, Telonemida, ...
            group = "Other lineages"
            sub = below[1] if below and below[0] == "Eukaryota incertae sedis" and len(below) > 1 else \
                (below[0] if below else "?")
        else:
            gk = next(k for k, g in GROUPS if k in lin)
            j = lin.index(gk)
            sub = names.get(lin[j + 1], sp_name) if j + 1 < len(lin) else names[gk]
            if group in ("Holozoa (protists)", "Holomycota (protists)"):
                sub = names[gk]
        fn = r["Filename"]
        if fn in run_file:
            st, cl, rk, nref = "reference", "self", "", ""
        else:
            # lowest NCBI clade of the species' lineage (itself included: a run strain below it) with a run species;
            # at or below the species rank, it is the same species (another proteome, strain or subspecies)
            anc = next((x for x in reversed(lin) if n_ref_below[x] > 0), None)
            ranks = ncbi.get_rank(lin)
            sp_i = next((k for k, x in enumerate(lin) if ranks.get(x) == "species"), None)
            same = tx in run_taxa or (anc is not None and sp_i is not None and lin.index(anc) >= sp_i) \
                or (name_key(fn) is not None and any(same_strain(fn, g) for g in run_by_genus.get(name_key(fn)[0], [])))
            st = "heldout_same_species" if same else "heldout"
            cl = names.get(anc, "") if anc else ""
            rk = ("species" if same else ranks.get(anc, "")) if anc else ""
            nref = n_ref_below[anc] if anc else 0
        dt = "genome" if re.search(r"_(NCBI|ENS)_", fn) else ("transcriptome" if re.search(r"trinity|transcript", fn, re.I)
                                                              else "unknown")
        cur = final.get(fn, r)
        out.append({
            "name": fn, "taxid": tx if tx else "", "taxid_ncbi": lin[-1] if lsrc == "ncbi" else "",
            "lineage_source": lsrc, "species": sp_name, "group": group,
            "subgroup": sub, "set": st, "closest_clade": cl, "closest_rank": rk, "closest_n_ref": nref,
            "run_fasta": f"{run_file[fn]}.fa" if fn in run_file else "", "dataset_fasta": f"proteome/{fn}.fa",
            "data_type_guess": dt, "n_proteins": r.get("Protein_number", ""),
            "cur_complete": cur.get("Complete", ""), "cur_single": cur.get("Single", ""),
            "cur_duplicated": cur.get("Duplicated", ""), "cur_missing": cur.get("Missing", ""),
            "cur_consistent": cur.get("Consistent", ""), "cur_inconsistent": cur.get("Inconsistent", ""),
            "cur_contaminant": cur.get("Contaminant_Total", ""), "cur_unknown": cur.get("Unknown", ""),
            "cur_detected": cur.get("Detected_Main_Species", ""), "_lin": lin,
        })

    if a.busco_lineages:
        bl = collections.defaultdict(list)
        for d in csv.DictReader(open(a.busco_lineages), delimiter="\t"):
            if d.get("taxid", "").isdigit():
                bl[d["odb"]].append((int(d["taxid"]), d["dataset"], d.get("n_buscos", "")))
        for o in out:
            for odb in SERIES:
                best = None
                for tx, ds, n in bl.get(odb, []):
                    if tx in o["_lin"]:
                        depth = o["_lin"].index(tx)
                        if best is None or depth > best[0]:
                            best = (depth, ds, n)
                col = "busco_" + odb.replace(".", "_")
                o[col], o[col + "_n"] = (best[1], best[2]) if best else ("", "")

    # flags
    by_sub = collections.defaultdict(list)
    for o in out:
        by_sub[(o["group"], o["subgroup"], o["set"])].append(o)
    key = lambda o: (-num(o["cur_complete"]) if num(o["cur_complete"]) == num(o["cur_complete"]) else 0,
                     -int(o["n_proteins"] or 0), o["name"])
    for (g, s, st), lst in by_sub.items():
        if st == "reference" and len({o["taxid"] for o in lst}) >= 4:
            sorted(lst, key=key)[0]["hide"] = 1
        if st == "heldout":
            good = [o for o in lst if num(o["cur_complete"]) >= 50]
            if good:
                sorted(good, key=key)[0]["sim"] = 1
    out.sort(key=lambda o: (o["group"], o["subgroup"], o["set"] != "reference", o["species"], o["name"]))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for o in out:
            o.setdefault("hide", 0)
            o.setdefault("sim", 0)
            w.writerow(o)
    c = collections.Counter(o["set"] for o in out)
    print(f"{len(out)} protist proteomes: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items()))
          + f"; hide {sum(o['hide'] for o in out)}, sim {sum(o['sim'] for o in out)} -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
