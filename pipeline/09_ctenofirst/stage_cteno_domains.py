#!/usr/bin/env python
"""Domain support of the families that are in the animal ancestor of one tree only (figure_sources/ctenofirst/, after stage_cteno.py).

A family here is a rootHOG that starts at Metazoa in one run, has no gene (or one gene, cut by the trimming) of that
run's absent lineage, and whose reciprocal partner in the other run (Jaccard >= 0.5) starts at the absent lineage's
sister clade (node 6072 of the other tree): group P (PORIFIRST only: sponges + parahoxozoans) and group C (CTENOFIRST
only: ctenophores + parahoxozoans). eukfig/cteno.py defines the words.

For each family in scope (it has human genes, or parahoxozoans in >= 10% of the 670 parahoxozoan species):
  reference   the domain set (CATH/Gene3D superfamilies, as in Figure 4C) most common among its human genes, else among
              up to 3 parahoxozoan members (from the species with the most complete proteomes, OMArk); at least two
              superfamilies, else the family is "single domain" (any homolog has it: not informative)
  deciding    up to 2 members per species of the deciding lineage (sponges for P, ctenophores for C): does the member
              carry the reference fully (all its superfamilies), partly, or not
  absence     the absent lineage's proteins (up to 2 per species) in the other rootHOGs of the same omamer family
              (RootHOGs.tsv names one per rootHOG): do they carry the reference fully? Then the absence may be an
              orthology split or a paralog, not a loss (a homology test: shared domains do not prove orthology)
  proteomes   OMArk completeness of the deciding lineage's species with members (Fig 1 dataset table)
Domains: EukaryOMA website (the same proteomes), cached in data/cache/eukaryoma_web/web_cache.json.gz.

Writes figure_sources/ctenofirst/data/family_support_<run>.tsv and family_proteins_<run>.tsv.gz.

    python pipeline/09_ctenofirst/stage_cteno_domains.py [--offline] [--workers 6] [--max-families 1500]
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "pipeline" / "07_literature"))
import stage_older_support as so  # noqa: E402
from eukfig import config, cteno as ct  # noqa: E402

PER_SPECIES = 2
PARAHOX_REF = 3
MIN_PARAHOX_COV = 0.10


def scope(run: str) -> pd.DataFrame:
    m = ct.metazoa(run)
    f = m[m.category.isin([ct.CATS[1], ct.CATS[2]]) & m.partner_at_six].copy()
    f["in_scope"] = (f.human_genes > 0) | (f.cov_parahoxozoan >= MIN_PARAHOX_COV)
    return f


def members(path: Path, want: set[str]) -> pd.DataFrame:
    t = pd.read_csv(path, sep="\t", usecols=["RootHOG", "Protein"], dtype=str, engine="pyarrow")
    t = t[t.RootHOG.isin(want)]
    return t.rename(columns={"RootHOG": "roothog", "Protein": "protein"})


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--max-families", type=int, default=1500, help="per run, the best covered first")
    a = ap.parse_args(argv)
    cfg = config.load()
    web = so.Web(so.WEB_CACHE, a.offline, a.workers)
    sp = pd.read_csv(cfg.path("cteno_species"), sep="\t", header=None, names=["species", "protein"], dtype=str,
                     engine="pyarrow")
    clade = ct_clades()
    om = pd.read_csv(REPO / "figure_sources/dataset/data/dataset/filtered_df_saved_newdb2_wHplus30_p200c10o5g2.csv", dtype={"Taxid": str})
    omark = om.groupby("Taxid").Complete.max().to_dict()
    hd = pd.read_csv(REPO / "figure_sources/ancestral_metazoa/data/domains/human_domains.tsv.gz", sep="\t", dtype=str).fillna("")
    hum_set = {r.prot_id: frozenset(r.superfamilies.split()) for r in hd.itertuples() if r.superfamilies}
    hum_arch = dict(zip(hd.prot_id, hd.architecture))

    for run in ct.RUNS:
        f = scope(run)
        sel_f = f[f.in_scope].sort_values(["human_genes", "cov_parahoxozoan"], ascending=False).head(a.max_families)
        print(f"{run}: {len(f):,} tree-specific families matched to the other tree; in scope {f.in_scope.sum():,}; "
              f"annotated {len(sel_f):,}", flush=True)
        allm = pd.read_csv(cfg.path(f"cteno_roothogs_{run}"), sep="\t", dtype=str, engine="pyarrow").rename(
            columns={"RootHOG": "roothog", "Protein": "protein", "OMAmerRootHOG": "omamer"})
        allm = allm.merge(sp, on="protein", how="left")
        allm["clade"] = allm.species.map(clade)
        mem = allm[allm.roothog.isin(set(sel_f.index))].copy()
        mem["omark"] = mem.species.map(omark)
        dec, absent = ct.DECIDE[run], ct.ABSENT[run]
        # the absent lineage's proteins in other rootHOGs of the same omamer family (homologs placed elsewhere)
        fam_om = mem.drop_duplicates("roothog").set_index("roothog").omamer
        oth = allm[(allm.clade == absent) & allm.omamer.isin(set(fam_om))]
        pick = []
        for h, d in mem.groupby("roothog"):
            for s_, ds in d[d.clade == dec].groupby("species"):
                pick += [(h, p_, s_, dec, "deciding") for p_ in sorted(ds.protein)[:PER_SPECIES]]
            ph = d[d.clade == "parahoxozoan"].sort_values(["omark", "protein"], ascending=[False, True])
            ph = ph.drop_duplicates("species").head(PARAHOX_REF)
            pick += [(h, p_, s_, "parahoxozoan", "reference") for p_, s_ in zip(ph.protein, ph.species)]
            o = oth[(oth.omamer == fam_om[h]) & (oth.roothog != h)]
            for s_, ds in o.groupby("species"):
                pick += [(h, p_, s_, absent, "absent elsewhere") for p_ in sorted(ds.protein)[:PER_SPECIES]]
        pick = pd.DataFrame(pick, columns=["roothog", "protein", "species", "clade", "role"])
        ids = sorted(set(pick.protein))
        print(f"  {len(ids):,} proteins to annotate ({int((pick.role == 'absent elsewhere').sum()):,} of the absent "
              f"lineage in other rootHOGs of the same omamer family)", flush=True)
        info = entries(web, ids, a.offline)
        items = [(f"dom:{info[p_]['entry']}", f"{so.WEB}/api/protein/{info[p_]['entry']}/domains/") for p_ in ids
                 if p_ in info]
        web.many(items, "domains")
        web.save()
        dom = {p_: so.cath(web.c.get(f"dom:{info[p_]['entry']}")) for p_ in ids if p_ in info}
        lvl = pd.read_csv(REPO / "data" / "cache" / "ctenofirst" / f"pairs_{run}_all.tsv.gz", sep="\t", usecols=["roothog", "level"], dtype=str
                          ).set_index("roothog").level

        def classify(p_, ref):
            ds = frozenset(x for x, _, _ in dom.get(p_) or [])
            return ("not annotated" if p_ not in info or dom.get(p_) is None else "no domain" if not ds else
                    "full" if ref and ref <= ds else "partial" if ref & ds else "other")

        def prot_row(h, p_, s_, cl, role, k):
            return {"roothog": h, "protein": p_, "species": s_, "clade": cl, "role": role, "class": k,
                    "architecture": hum_arch.get(p_) or so.architecture(dom.get(p_) or []),
                    "length": info.get(p_, {}).get("length"),
                    "regions": repr([(x, a0, b0) for x, _, segs in dom.get(p_) or [] for a0, b0 in segs])}

        rows, prots = [], []
        for h, r in sel_f.iterrows():
            hum = [g for g in r.human_ids.split(",") if g]
            refs = list(pick.protein[(pick.roothog == h) & (pick.role == "reference")])
            c = Counter(hum_set[g] for g in hum if g in hum_set)
            src = "human"
            if not c:      # no human gene, or human genes without CATH domains: the parahoxozoan members
                c = Counter(frozenset(x for x, _, _ in dom[p_]) for p_ in refs if dom.get(p_))
                src = "parahoxozoan"
            ref = max(c, key=lambda s_: (c[s_], len(s_), sorted(s_))) if c else frozenset()
            ex = next((g for g in hum if hum_set.get(g) == ref), "") if src == "human" else \
                next((p_ for p_ in refs if dom.get(p_) and frozenset(x for x, _, _ in dom[p_]) == ref), "")
            cls, abs_cls = {}, {}
            for _, x in pick[(pick.roothog == h) & (pick.role.isin(["deciding", "absent elsewhere"]))].iterrows():
                k = classify(x.protein, ref)
                (cls if x.role == "deciding" else abs_cls).setdefault(x.species, set()).add(k)
                prots.append(prot_row(h, x.protein, x.species, x.clade, x.role, k))
            if ex:
                prots.append(prot_row(h, ex, "9606" if src == "human" else "", src, "reference", "reference"))
            ann = {s_ for s_, v in cls.items() if v - {"not annotated", "no domain"}}
            full = {s_ for s_, v in cls.items() if "full" in v}
            part = {s_ for s_, v in cls.items() if v & {"full", "partial"}}
            abs_full = {s_ for s_, v in abs_cls.items() if "full" in v}
            o = oth[(oth.omamer == fam_om[h]) & (oth.roothog != h)]
            o_full = o[o.protein.isin({x["protein"] for x in prots if x["roothog"] == h and x["role"] ==
                                       "absent elsewhere" and x["class"] == "full"})]
            sps = set(pick.species[(pick.roothog == h) & (pick.role == "deciding")])
            rows.append({"roothog": h, "reference_source": src if ref else "", "reference": " ".join(sorted(ref)),
                         "reference_superfamilies": len(ref), "reference_protein": ex,
                         "deciding_species": r[f"sp_{dec}"], "deciding_species_annotated": len(ann),
                         "deciding_species_full": len(full), "deciding_species_partial": len(part),
                         "deciding_omark_median": float(pd.Series([omark.get(x) for x in sps]).median())
                         if sps else float("nan"),
                         "deciding_species_full_list": ",".join(sorted(full)),
                         "omamer_family": fam_om.get(h, ""),
                         "absent_species_same_omamer": int(o.species.nunique()),
                         "absent_species_full_elsewhere": len(abs_full),
                         "absent_full_roothogs": ",".join(sorted(set(o_full.roothog))),
                         "absent_full_levels": ",".join(sorted({str(lvl.get(x, "")) for x in o_full.roothog}))})
        pd.DataFrame(rows).to_csv(ct.DATA / f"family_support_{run}.tsv", sep="\t", index=False)
        pd.DataFrame(prots).to_csv(ct.DATA / f"family_proteins_{run}.tsv.gz", sep="\t", index=False)
        print(f"  wrote family_support_{run}.tsv ({len(rows):,} families)", flush=True)
        del allm, oth
    return 0


def ct_clades() -> dict[str, str]:
    from ete3 import Tree
    t = Tree(str(ct.DATA / "tree_paper.nwk"), format=1)
    out = {leaf: "non-animal" for leaf in t.get_leaf_names()}
    for name, c in (("33208", "parahoxozoan"), ("6040", "sponge"), ("10197", "ctenophore")):
        for leaf in t.search_nodes(name=name)[0].get_leaf_names():
            out[leaf] = c
    return out


def entries(web, ids, offline) -> dict:
    """protein id -> website entry (bulk_retrieve, 100 ids per request; cached as bulk:<id>)."""
    import concurrent.futures as cf
    todo = [i for i in ids if f"bulk:{i}" not in web.c]
    if todo and not offline:
        chunks = [todo[i:i + 100] for i in range(0, len(todo), 100)]
        print(f"  website entries: {len(todo):,} ids ({len(chunks)} requests)", flush=True)

        def bulk(ch):
            try:
                return ch, so.Web.request(f"{so.WEB}/api/protein/bulk_retrieve/", {"ids": ch})
            except Exception as exc:  # noqa: BLE001
                print(f"    bulk: {exc}", file=sys.stderr)
                return ch, None
        with cf.ThreadPoolExecutor(web.workers) as ex:
            for ch, res in ex.map(bulk, chunks):
                if res is None:
                    continue
                got = {x.get("query_id"): x.get("target") for x in res}
                for i in ch:
                    web.c[f"bulk:{i}"] = got.get(i)
        web.save()
    info = {}
    for i in ids:
        t = web.c.get(f"bulk:{i}")
        if t:
            info[i] = {"entry": t.get("entry_nr"), "length": t.get("sequence_length")}
    print(f"  {len(info):,}/{len(ids):,} found on the website", flush=True)
    return info


if __name__ == "__main__":
    sys.exit(main())
