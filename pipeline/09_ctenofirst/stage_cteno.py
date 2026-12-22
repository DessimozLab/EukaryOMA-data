#!/usr/bin/env python
"""Stage the comparison of the paper run (PORIFIRST) with the CTENOFIRST run (supplementary figure, figure_sources/ctenofirst/).

The two runs differ only in the species tree (the analysis kit, reports/eukaryoma_1328sp_20261204_ctenofirst/). Both are
trimmed at 0.05 / 1 with orthoxml_reroot.py 1.2. Plan and results: analysis/ctenofirst/. Inputs (config/paths.yaml):
  cteno_audit_<run>     the kit's audit of the trimmed orthoXML: roothogs.tsv.gz (level `taxrange`, completeness
                        `score`), branch_counts.tsv, events.tsv.gz + event_genes.tsv.gz, species_tree_checked.nwk
  cteno_roothogs_<run>  the trimmed RootHOGs.tsv (rootHOG, protein), fetched from /scratch
  cteno_species         protein -> species (tree leaf), streamed from the orthoXML header (same proteomes in both runs)
Rules: nodes are matched by their species, never by name (node 6072 is Ctenophora + Parahoxozoa in the paper tree and
Porifera + Parahoxozoa in CTENOFIRST); rootHOGs are matched by their genes, never by id; species are counted from the
protein -> species map (the audit's g_* columns count genes).

Writes figure_sources/ctenofirst/data/:
  node_match.tsv            internal nodes of the two trees matched by species set
  partition.tsv             paper rootHOGs with an identical gene set in CTENOFIRST, by where they start and whether
                            their source family (all trimmed pieces of one untrimmed rootHOG) has animal genes
  genes_one_file.tsv        proteins in one trimmed file only, by clade and by where their rootHOG starts
  gene_levels.tsv           genes in both files: level of their rootHOG in each run (rootHOGs at Metazoa or 6072 in
                            either run), counts per pair of levels
  human_levels.tsv          every human gene: rootHOG and its level in each run
  pairs_<run>.tsv.gz        the rootHOGs of <run> at Metazoa or 6072 in either run (all rootHOGs with animal genes:
                            data/cache/ctenofirst/pairs_<run>_all.tsv.gz): level (species-content label), completeness,
                            genes; species of sponges / ctenophores / parahoxozoans / non-animals; human genes; best
                            partner in the other run (most shared genes), Jaccard, reciprocity, class (identical,
                            matched, split, merged, dissolved), the partner's level and species
  dup_copies_<run>.tsv.gz   duplications on the five backbone branches (into Metazoa, 6072, sponges, ctenophores,
                            Parahoxozoa): species of each copy by clade (cteno_dup_detail_<run>: every event)
  dup_events_<run>.tsv.gz   the same events: species of all their copies together, by clade
  branch_counts_<run>.tsv, tree_<run>.nwk   copies

    python pipeline/09_ctenofirst/stage_cteno.py
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from ete3 import Tree

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
from eukfig import config  # noqa: E402

OUT = REPO / "figure_sources/ctenofirst" / "data"
RUNS = ("paper", "cteno")
OTHER = {"paper": "cteno", "cteno": "paper"}
CLADES = ("sponge", "ctenophore", "parahoxozoan", "non-animal")
COLS = ["roothog", "taxrange", "score", "genes", "top_paralog"]


def leaves_by_node(t: Tree) -> dict[str, frozenset]:
    return {n.name: frozenset(n.get_leaf_names()) for n in t.traverse() if not n.is_leaf()}


def level_labels(trees: dict[str, Tree]):
    """Per run: node name -> label by species content (the paper's name when both trees have the node)."""
    sets = {r: leaves_by_node(t) for r, t in trees.items()}
    by_set = {r: {s: n for n, s in sets[r].items()} for r in RUNS}
    special = {("paper", "6072"): "Ctenophora+Parahoxozoa", ("cteno", "6072"): "Porifera+Parahoxozoa"}
    rows, lab = [], {r: {} for r in RUNS}
    for r in RUNS:
        for n, s in sets[r].items():
            m = by_set[OTHER[r]].get(s)
            lab[r][n] = special.get((r, n)) or by_set["paper"].get(s) or n
            if r == "paper" or m is None:
                rows.append({"run": r, "node": n, "species": len(s), "same_species_node_in_other": m or "",
                             "label": lab[r][n]})
        for leaf in trees[r].get_leaf_names():
            lab[r][leaf] = leaf
    return lab, pd.DataFrame(rows)


def level_class(trees: dict[str, Tree]):
    out = {}
    for r, t in trees.items():
        met = t.search_nodes(name="33208")[0]
        anc = {a.name for a in met.get_ancestors()}
        inside = {n.name for n in met.traverse()} - {"33208"}
        out[r] = {n.name: ("Metazoa" if n.name == "33208" else "before Metazoa" if n.name in anc else
                           "inside animals" if n.name in inside else "outside animals") for n in t.traverse()}
    return out


def clade_of_leaf(t: Tree) -> dict[str, str]:
    """sponge (Porifera 6040), ctenophore (Ctenophora 10197), parahoxozoan, non-animal."""
    out = {leaf: "non-animal" for leaf in t.get_leaf_names()}
    for name, c in (("33208", "parahoxozoan"), ("6040", "sponge"), ("10197", "ctenophore")):
        for leaf in t.search_nodes(name=name)[0].get_leaf_names():
            out[leaf] = c
    return out


def main() -> int:
    cfg = config.load()
    OUT.mkdir(parents=True, exist_ok=True)
    audit = {r: cfg.path(f"cteno_audit_{r}") for r in RUNS}
    trees = {}
    for r in RUNS:
        shutil.copy(audit[r] / "branch_counts.tsv", OUT / f"branch_counts_{r}.tsv")
        shutil.copy(audit[r] / "species_tree_checked.nwk", OUT / f"tree_{r}.nwk")
        trees[r] = Tree(str(audit[r] / "species_tree_checked.nwk"), format=1)
    lab, nm = level_labels(trees)
    nm.to_csv(OUT / "node_match.tsv", sep="\t", index=False)
    print("nodes without the same species set in the other tree:",
          ", ".join(nm[nm.same_species_node_in_other == ""].run + ":" + nm[nm.same_species_node_in_other == ""].node))
    lcls = level_class(trees)
    clade = clade_of_leaf(trees["paper"])
    assert clade == clade_of_leaf(trees["cteno"]), "the clades of the two trees differ"
    n_clade = pd.Series(clade).value_counts()
    print("species per clade:", n_clade.to_dict())

    rh = {}
    for r in RUNS:
        t = pd.read_csv(audit[r] / "roothogs.tsv.gz", sep="\t", usecols=COLS, dtype={"taxrange": str, "roothog": str})
        t["level"] = t.taxrange.map(lab[r])
        t["level_class"] = t.taxrange.map(lcls[r])
        rh[r] = t.set_index("roothog")

    # proteins as integer codes; rootHOG and species of each
    tabs = {r: pd.read_csv(cfg.path(f"cteno_roothogs_{r}"), sep="\t", usecols=["RootHOG", "Protein"],
                           dtype={"RootHOG": "category", "Protein": str}, engine="pyarrow") for r in RUNS}
    prot = pd.Index(tabs["paper"].Protein.values).union(pd.Index(tabs["cteno"].Protein.values))
    n = len(prot)
    rh_of = {}
    for r in RUNS:
        a = np.full(n, -1, dtype=np.int64)
        a[prot.get_indexer(tabs[r].Protein.values)] = tabs[r].RootHOG.cat.codes.values
        rh_of[r] = a
    cats = {r: tabs[r].RootHOG.cat.categories.values.astype(str) for r in RUNS}
    del tabs
    sp = pd.read_csv(cfg.path("cteno_species"), sep="\t", header=None, names=["species", "protein"],
                     dtype=str, engine="pyarrow")
    species = pd.Index(sorted(set(sp.species)))
    sp_of = np.full(n, -1, dtype=np.int64)
    idx = prot.get_indexer(sp.protein.values)
    ok = idx >= 0
    sp_of[idx[ok]] = species.get_indexer(sp.species.values[ok])
    del sp
    print(f"proteins of the RootHOGs files without a species: {(sp_of < 0).sum():,} of {n:,}")
    clade_codes = {c: i for i, c in enumerate(CLADES)}
    clade_of_sp = np.array([clade_codes[clade[s]] for s in species])
    cl_of = np.where(sp_of >= 0, clade_of_sp[np.maximum(sp_of, 0)], -1)
    is_human = prot.str.startswith("HUMAN")

    # genes in one file only
    rows = []
    for r in RUNS:
        only = (rh_of[r] >= 0) & (rh_of[OTHER[r]] < 0)
        lv = pd.Series(cats[r][rh_of[r][only]]).map(rh[r].level_class).values
        cl = pd.Series(cl_of[only]).map(dict(enumerate(CLADES))).fillna("unknown").values
        for (a, b), k in pd.crosstab(lv, cl).stack().items():
            rows.append({"only_in": r, "rootHOG_starts": a, "clade": b, "genes": int(k)})
    pd.DataFrame(rows).to_csv(OUT / "genes_one_file.tsv", sep="\t", index=False)

    # per rootHOG: species per clade
    sp_counts = {}
    for r in RUNS:
        m = (rh_of[r] >= 0) & (sp_of >= 0)
        d = pd.DataFrame({"rh": rh_of[r][m], "sp": sp_of[m]}).drop_duplicates()
        d["cl"] = clade_of_sp[d.sp.values]
        c = d.groupby(["rh", "cl"]).size().unstack(fill_value=0).reindex(columns=range(len(CLADES)), fill_value=0)
        c.columns = [f"sp_{x.replace('-', '_')}" for x in CLADES]
        c.index = cats[r][c.index]
        # the same per source family (all trimmed pieces of one untrimmed rootHOG: id without .r<k>): a lineage absent
        # from a rootHOG but present in another piece was cut off by the trimming, not absent from the family
        src = pd.Series(cats[r]).str.replace(r"\.r\d+$", "", regex=True).values
        d["src"] = src[d.rh.values]
        sc = d.drop_duplicates(["src", "sp"]).groupby(["src", "cl"]).size().unstack(fill_value=0).reindex(
            columns=range(len(CLADES)), fill_value=0)
        sc.columns = [f"source_sp_{x.replace('-', '_')}" for x in CLADES]
        c = c.join(sc.reindex(pd.Index(c.index).str.replace(r"\.r\d+$", "", regex=True)).set_axis(c.index))
        sp_counts[r] = c

    # best partners and reciprocity
    best, pairs = {}, {}
    for a in RUNS:
        b = OTHER[a]
        m = rh_of[a] >= 0
        df = pd.DataFrame({"a": rh_of[a][m], "b": rh_of[b][m]})
        size_a = df.groupby("a").size()
        absent = df[df.b < 0].groupby("a").size()
        size_b = pd.Series(rh_of[b][rh_of[b] >= 0]).value_counts()
        sh = df[df.b >= 0].groupby(["a", "b"]).size().rename("shared").reset_index()
        sh = sh.sort_values(["a", "shared", "b"], ascending=[True, False, True])
        nb = sh.groupby("a").size()
        top = sh.drop_duplicates("a").set_index("a")
        p = pd.DataFrame({"size": size_a})
        p["absent_in_other"] = absent.reindex(p.index).fillna(0).astype(int)
        p["partner_code"] = top.b.reindex(p.index).fillna(-1).astype(int)
        p["shared"] = top.shared.reindex(p.index).fillna(0).astype(int)
        p["partners"] = nb.reindex(p.index).fillna(0).astype(int)
        p["partner_size"] = p.partner_code.map(size_b).fillna(0).astype(int)
        p["jaccard"] = (p.shared / (p["size"] + p.partner_size - p.shared)).where(p.partner_code >= 0, 0.0)
        best[a] = p.partner_code
        pairs[a] = p
    for a in RUNS:
        p, b = pairs[a], OTHER[a]
        back = best[b]
        p["reciprocal"] = [(x >= 0 and back.get(x, -2) == i) for i, x in zip(p.index, p.partner_code)]
        share = p.shared / p["size"]
        p["class"] = np.select(
            [p.jaccard == 1, p.reciprocal & (p.jaccard >= 0.5), p.absent_in_other / p["size"] > 0.5, share < 0.5,
             p.shared < 0.5 * p.partner_size],
            ["identical", "matched", "dissolved", "split", "merged"], "other")
        p["human_genes"] = pd.Series(is_human[rh_of[a] >= 0]).groupby(rh_of[a][rh_of[a] >= 0]).sum().reindex(
            p.index).fillna(0).astype(int)
        p.index = cats[a][p.index]
        p["partner"] = np.where(p.partner_code >= 0, cats[b][np.maximum(p.partner_code, 0)], "")
        pairs[a] = p.drop(columns="partner_code")

    # partition (noise floor): by where the paper rootHOG starts and whether its source family has animal genes
    pp = pairs["paper"].join(rh["paper"][["level_class"]]).join(sp_counts["paper"])
    anim = pp[["sp_sponge", "sp_ctenophore", "sp_parahoxozoan"]].fillna(0).sum(axis=1) > 0
    pp["source"] = pp.index.str.replace(r"\.r\d+$", "", regex=True)
    pp["source_with_animals"] = pp.source.map(anim.groupby(pp.source).max())
    part = pp.groupby(["level_class", "source_with_animals"]).agg(
        roothogs=("size", "size"), genes=("size", "sum"),
        identical=("class", lambda s: int((s == "identical").sum())),
        matched=("class", lambda s: int((s == "matched").sum())),
        dissolved=("class", lambda s: int((s == "dissolved").sum())))
    part["identical_pct"] = (100 * part.identical / part.roothogs).round(2)
    part.to_csv(OUT / "partition.tsv", sep="\t")
    print(part.to_string())

    # gene levels in both runs (genes in both files whose rootHOG starts at Metazoa or 6072 in either run)
    both = (rh_of["paper"] >= 0) & (rh_of["cteno"] >= 0)
    lv = {r: pd.Series(cats[r][rh_of[r][both]]).map(rh[r].level).values for r in RUNS}
    keep = np.isin(lv["paper"], ["Metazoa", "Ctenophora+Parahoxozoa"]) | \
        np.isin(lv["cteno"], ["Metazoa", "Porifera+Parahoxozoa"])
    gl = pd.DataFrame({"paper_level": lv["paper"][keep], "cteno_level": lv["cteno"][keep],
                       "clade": pd.Series(cl_of[both][keep]).map(dict(enumerate(CLADES))).fillna("unknown").values})
    gl.value_counts().rename("genes").reset_index().to_csv(OUT / "gene_levels.tsv", sep="\t", index=False)

    # human genes
    hc = np.where(is_human)[0]
    hl = pd.DataFrame({"prot_id": prot[hc]})
    for r in RUNS:
        hl[f"{r}_roothog"] = np.where(rh_of[r][hc] >= 0, cats[r][np.maximum(rh_of[r][hc], 0)], "")
        hl[f"{r}_level"] = hl[f"{r}_roothog"].map(rh[r].level).fillna("9606 (no rootHOG)")
    hl.to_csv(OUT / "human_levels.tsv", sep="\t", index=False)

    # pair tables for rootHOGs with animal species
    for a in RUNS:
        b = OTHER[a]
        p = pairs[a].join(rh[a][["level", "level_class", "score", "top_paralog"]]).join(sp_counts[a])
        p = p[p[["sp_sponge", "sp_ctenophore", "sp_parahoxozoan"]].fillna(0).sum(axis=1) > 0].copy()
        q = rh[b][["level", "score"]].join(sp_counts[b]).add_prefix("partner_")
        p = p.join(q, on="partner")
        hum = pd.Series(hl.prot_id.values, index=hl[f"{a}_roothog"].values)
        hum = hum[hum.index != ""]
        p["human_ids"] = hum.groupby(level=0).apply(lambda s: ",".join(sorted(s))).reindex(p.index).fillna("")
        p.index.name = "roothog"
        full = REPO / "data" / "cache" / "ctenofirst" / f"pairs_{a}_all.tsv.gz"     # every animal rootHOG (git-ignored)
        full.parent.mkdir(parents=True, exist_ok=True)
        p.to_csv(full, sep="\t")
        around = {"33208", "Ctenophora+Parahoxozoa", "Porifera+Parahoxozoa"}   # what the figure uses
        p[p.level.isin(around) | p.partner_level.isin(around)].to_csv(OUT / f"pairs_{a}.tsv.gz", sep="\t")
        print(f"pairs_{a}: {len(p):,} rootHOGs with animal species; classes:",
              p["class"].value_counts().to_dict())

    # duplications on the five backbone branches: species of each copy by clade. Every event has its gene lists in
    # the analysis kit's backbone audit (cteno_dup_detail_<run>); the full audit has them for a 5% sample only.
    for r in RUNS:
        det = cfg.path(f"cteno_dup_detail_{r}", required=False)
        src = det if det is not None and det.exists() else audit[r]
        if src == audit[r]:
            print(f"WARNING: no backbone detail for {r}: gene lists of the 5% sample only")
        ev = pd.read_csv(src / "events.tsv.gz", sep="\t", usecols=["event", "filter", "parent", "child", "root_id",
                                                               "root_taxrange", "root_score", "k"], dtype=str)
        ev = ev[ev.child.isin(["33208", "6072", "6040", "10197", "Parahoxozoa"])]
        eg = pd.read_csv(src / "event_genes.tsv.gz", sep="\t", dtype=str)
        eg = eg[eg.event.isin(set(ev.event))]
        eg["clade"] = eg.species.map(clade).fillna("unknown")
        cc = eg.drop_duplicates(["event", "copy", "species"]).groupby(["event", "copy", "clade"]).size().unstack(
            fill_value=0).reindex(columns=list(CLADES), fill_value=0)
        cc.columns = [f"sp_{x.replace('-', '_')}" for x in cc.columns]
        cc["genes"] = eg.groupby(["event", "copy"]).size()
        cc = cc.reset_index().merge(ev, on="event")
        cc["child_level"] = cc.child.map(lab[r])
        cc.to_csv(OUT / f"dup_copies_{r}.tsv.gz", sep="\t", index=False)
        ue = eg.drop_duplicates(["event", "species"]).groupby(["event", "clade"]).size().unstack(
            fill_value=0).reindex(columns=list(CLADES), fill_value=0)
        ue.columns = [f"sp_{x.replace('-', '_')}" for x in ue.columns]
        ue = ev.merge(ue.reset_index(), on="event", how="left")
        ue["genes"] = ue.event.map(eg.groupby("event").size())
        ue.to_csv(OUT / f"dup_events_{r}.tsv.gz", sep="\t", index=False)
        miss = set(ev.event) - set(cc.event)
        print(f"dup_copies_{r}: {cc.event.nunique():,} events, {len(cc):,} copies ({src.name}); events without genes: "
              f"{len(miss):,}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
