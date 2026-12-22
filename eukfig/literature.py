"""Shared logic of the Fig 3 literature comparison (figure_sources/ancestral_metazoa/make_literature.py, pipeline/07_literature/stage_older_support.py).

Human genes are the common unit: Paps & Holland 2018 list human genes per homology group (HG); Richter et al. 2018
list mouse proteins per gene family, placed on the run's human proteins by sequence (pipeline/07_literature/stage_literature.py);
EukaryOMA gives every human gene the root level of its rootHOG (species_genes_9606.tsv). The reviews enter through
the families they discuss (figure_sources/ancestral_metazoa/data/literature/key_families.tsv).
"""
from __future__ import annotations

from collections import Counter
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
LIT = REPO / "figure_sources/ancestral_metazoa" / "data" / "literature"
OLDER_DIR = LIT / "older"          # support of the families that EukaryOMA dates older (pipeline/07_literature/stage_older_support.py)

# origin bins on the human lineage, oldest first; the papers' nodes and EukaryOMA's levels both map onto them
BINS = ["pre-Holozoa", "Holozoa", "Filozoa", "Choanozoa", "Metazoa", "Eumetazoa", "Parahoxozoa", "Planulozoa",
        "Bilateria", "younger", "no HOG"]
NODE_BIN = {"Holozoa": "Holozoa", "Filozoa": "Filozoa", "Choanozoa": "Choanozoa", "33208": "Metazoa",
            "6072": "Eumetazoa", "Parahoxozoa": "Parahoxozoa", "Planulozoa": "Planulozoa", "33213": "Bilateria",
            "pre-Opisthokonta": "pre-Holozoa", "33154": "pre-Holozoa"}
NOT_IN = "not in the paper's families"
# literature statements that are ranges: the EukaryOMA bins they accept
RANGES = {"pre-Holozoa": {"pre-Holozoa"}, "Holozoa": {"Holozoa", "Filozoa", "Choanozoa"},
          "pre-Metazoa": {"pre-Holozoa", "Holozoa", "Filozoa", "Choanozoa"}, "Metazoa": {"Metazoa"},
          "Choanozoa": {"Choanozoa"}, "Filozoa": {"Filozoa"}, "Bilateria": {"Bilateria"}}
OLDER = {"pre-Holozoa", "Holozoa", "Filozoa", "Choanozoa"}
YOUNGER = {"Eumetazoa", "Parahoxozoa", "Planulozoa", "Bilateria", "younger"}
PAPERS = {"ph": "Paps & Holland 2018", "ri": "Richter et al. 2018"}
SHORT = {"ph": "Paps & Holland", "ri": "Richter et al."}
# the sources of the key-family comparison (fig3e_key_families_summary and fig3e_key_families). Richter et al. 2018 is one source since 2026-12-16: its
# text (key_families.tsv richter2018_text) and its data (the family's human genes, column 'ri') combined by
# richter_merged() into the column 'richter2018'
SOURCES = [("sebepedros2017", "Sebé-Pedrós 2017"), ("rosrocher2021", "Ros-Rocher 2021"),
           ("brunetking2017", "Brunet & King 2017"), ("fernandezgabaldon2020", "Fernández & Gabaldón 2020"),
           ("richter2018", "Richter 2018"), ("ph", "Paps & Holland 2018")]
TEXT_SOURCES = ["sebepedros2017", "rosrocher2021", "brunetking2017", "fernandezgabaldon2020"]   # the reviews (no data)

# non-animal clades of the run's species tree (internal node names), nearest to the animals first; a species
# belongs to the first clade whose node is among its ancestors
OUTGROUPS = [("Choanoflagellata", "28009"), ("Filasterea", "Filasterea_Atreyea"), ("Teretosporea", "Teretosporea"),
             ("Holomycota", "Holomycota"), ("other Amorphea", "Amorphea"), ("other eukaryotes", None)]
UNICELLULAR_HOLOZOA = ("Choanoflagellata", "Filasterea", "Teretosporea")


# ---- inputs ---------------------------------------------------------------------------------------------
def lineage(cfg) -> list[str]:
    from ete3 import Tree
    t = Tree(str(cfg.run_file("species_tree_checked.nwk")), format=1)
    return [n.name for n in reversed((t & "9606").get_ancestors())] + ["9606"]


def euk_bin_fn(lin):
    idx = {n: i for i, n in enumerate(lin)}
    hol, bil = idx["Holozoa"], idx["33213"]

    def f(level) -> str:
        if not isinstance(level, str) or level in ("", "9606"):
            return "no HOG"
        if level in NODE_BIN and level not in ("pre-Opisthokonta", "33154"):
            return NODE_BIN[level]
        i = idx.get(level)
        if i is None:
            return "younger"
        return "pre-Holozoa" if i < hol else ("younger" if i > bil else NODE_BIN.get(level, "younger"))
    return f


def load(cfg, filters):
    hp = pd.read_csv(LIT / "human_proteins.tsv", sep="\t", dtype=str).fillna("")
    ph = pd.read_csv(LIT / "paps_holland_2018.tsv", sep="\t", dtype=str).fillna("")
    ri = pd.read_csv(LIT / "richter_2018.tsv", sep="\t", dtype=str).fillna("")
    mh = pd.read_csv(LIT / "richter_2018_mouse_human.tsv.gz", sep="\t", dtype=str).fillna("")
    md = LIT / "richter_2018_mouse_run.tsv.gz"
    md = pd.read_csv(md, sep="\t", dtype=str).fillna("") if md.exists() else None
    kf = pd.read_csv(LIT / "key_families.tsv", sep="\t", dtype=str).fillna("")
    sg = {f: pd.read_csv(cfg.intermediate(f) / "species_genes_9606.tsv", sep="\t", dtype=str).set_index("prot_id")
          for f in filters if (cfg.intermediate(f) / "species_genes_9606.tsv").exists()}
    return hp, ph, ri, mh, md, kf, sg


def paper_bins(ph, ri, mh, run_ids) -> dict[str, pd.Series]:
    """Origin bin of every run human gene according to each paper (NOT_IN when it is in none of their families)."""
    p = ph[ph.prot_id.isin(run_ids)].drop_duplicates("prot_id").set_index("prot_id").ph_origin.map(NODE_BIN)
    fam_origin = dict(zip(ri.family, ri.richter_origin.map(NODE_BIN)))
    m = mh[mh.human_prot_id.isin(run_ids)].copy()
    m["bin"] = m.family.map(fam_origin)
    m = m.dropna(subset=["bin"])

    def plurality(s):  # ties: the oldest bin
        c = Counter(s)
        top = max(c.values())
        return min((b for b, n in c.items() if n == top), key=BINS.index)
    r = m.groupby("human_prot_id").bin.agg(plurality)
    idx = pd.Index(sorted(run_ids))
    return {"ph": p.reindex(idx).fillna(NOT_IN), "ri": r.reindex(idx).fillna(NOT_IN)}


def accepts(origin: str) -> set:
    """the EukaryOMA bins a literature origin accepts (a range such as pre-Metazoa accepts every node before Metazoa)"""
    return RANGES.get(origin, {origin})


def range_relation(origin: str, euk_bin: str) -> str:
    """EukaryOMA's bin against a literature origin (possibly a range): same / older / younger / none (no HOG)"""
    if euk_bin == "no HOG":
        return "none"
    a = accepts(origin)
    if euk_bin in a:
        return "same"
    return "older" if BINS.index(euk_bin) < min(BINS.index(x) for x in a) else "younger"


def richter_merged(text: str, data: str) -> tuple[str, str]:
    """Richter et al. 2018 as one source: the origin its text gives a family and the origin in its data (plurality of
    the family's human genes) -> (origin, how). When both are given and one lies within the other (e.g. text 'before
    Metazoa', data 'Choanozoa'), the narrower one is kept: both statements hold. A conflict keeps the text (the
    authors' statement on the family) and is flagged."""
    if text and data:
        if accepts(data) <= accepts(text):
            return data, "text + data" if data == text else "text + data (data narrower)"
        if accepts(text) <= accepts(data):
            return text, "text + data (text narrower)"
        return text, "text + data CONFLICT (text kept)"
    if text:
        return text, "text"
    return (data, "data") if data else ("", "")


def animal_innovation(origins: list[str]) -> str:
    """How the literature dates a family against the animal stem (the key-family panel, fig3e_key_families_summary):
    'only Metazoa' = every source that dates it says Metazoa (an animal innovation only, the panel's right part);
    'Metazoa and other' = at least one source says Metazoa, another an older origin (a unicellular ancestor,
    'before Metazoa') or a younger one; 'not Metazoa' = no source says Metazoa."""
    k = sum(v == "Metazoa" for v in origins)
    return "only Metazoa" if origins and k == len(origins) else ("Metazoa and other" if k else "not Metazoa")


def agreement_class(origins: list[str], euk_bin: str) -> str:
    """EukaryOMA's placement against all the sources that date a family (Figure S11C; the key-family panel's right
    part until 2026-12-16)"""
    k = sum(euk_bin in accepts(v) for v in origins)
    return "agrees with all" if k == len(origins) else ("agrees with some" if k else "agrees with none")


def relation(paper_bin: str, euk_bin: str) -> str:
    if euk_bin == "no HOG":
        return "none"
    if euk_bin == paper_bin:
        return "same"
    return "older" if BINS.index(euk_bin) < BINS.index(paper_bin) else "younger"


def oldest_class(genes, bins: pd.Series) -> str:
    """EukaryOMA origin of a family relative to Metazoa: the oldest root level among its human genes."""
    placed = [bins[g] for g in genes if bins[g] != "no HOG"]
    return relation("Metazoa", min(placed, key=BINS.index)) if placed else "none"


def paper_families(key, ph, ri, run_ids) -> tuple[dict, int]:
    """The paper's animal-stem families -> their human genes in the run; and the number of such families."""
    if key == "ph":
        stem = ph[ph.ph_origin == "33208"]
        g = stem[stem.prot_id.isin(run_ids)].groupby("hg").prot_id.apply(lambda s: sorted(set(s)))
        return g.to_dict(), 1189   # Supplementary Data 10 lists 1,189 novel HGs; those without human genes are not here
    stem = ri[ri.richter_origin == "33208"]
    g = stem.set_index("family").human_prot_ids.str.split(",").apply(lambda v: sorted({x for x in v if x in run_ids}))
    return {k: v for k, v in g.items() if v}, len(stem)


def orig_bins(cfg, sgf: pd.DataFrame, ebin) -> pd.Series:
    """Origin bin of every human gene in FastOMA's HOGs before the re-rooting: the level of its rootHOG's original
    rootHOG (same number; split-offs '.r<k>' come from it) in the re-rooting report."""
    rep = cfg.intermediate() / "reroot_report.tsv.gz"
    if not rep.exists():
        return sgf.root_level.map(ebin)
    rr = pd.read_csv(rep, sep="\t", dtype=str, usecols=["hog_id", "level"])
    orig = dict(zip(rr.hog_id.str.replace(r"_[^_]+$", "", regex=True), rr.level))
    num = sgf.root_hog.fillna("").str.replace(r"(\.r\d+)?_[^_.]+$", "", regex=True)
    return num.map(orig).fillna(sgf.root_level).map(ebin)


def key_family_genes(kf: pd.DataFrame, hp: pd.DataFrame, run_ids) -> dict[str, list[str]]:
    """Curated families (key_families.tsv) -> the run's human proteins of their gene symbols."""
    by_sym = {}
    for p, s in zip(hp.prot_id, hp.symbol):
        by_sym.setdefault(s.upper(), p)
    out = {}
    for _, r in kf.iterrows():
        genes = [by_sym.get(s.strip().upper()) for s in r.symbols.split(",")]
        out[r.family] = [g for g in genes if g and g in run_ids]
    return out


def strip_level(hog_id: str) -> str:
    """HOG:1400135_950 (orthoXML / pyham, level suffix) -> HOG:1400135 (RootHOGs.tsv, kit)"""
    import re
    return re.sub(r"_[^_.]+$", "", hog_id)


def older_candidates(ph, ri, kf, hp, sgf: pd.DataFrame, e: pd.Series, pb: dict) -> pd.DataFrame:
    """Families a source dates to the animal stem (Metazoa) that EukaryOMA dates older.

    One row per family: the source, its human genes, the oldest EukaryOMA bin among them, the human genes at that
    bin ('driver' genes: they make the family older) and their rootHOGs. Sources: Paps & Holland's and Richter's
    animal-stem families (their data) and the curated families that a review, or the papers' data, dates to
    Metazoa (key_families.tsv)."""
    run_ids = set(sgf.index)
    sym = dict(zip(hp.prot_id, hp.symbol))
    rows = []

    def add(source, fam_id, label, claimed, genes):
        if oldest_class(genes, e) != "older":
            return
        ob = min((e[g] for g in genes if e[g] != "no HOG"), key=BINS.index)
        drv = sorted(g for g in genes if e[g] == ob)
        rows.append({"family_key": f"{source}:{fam_id}", "source": source, "family_id": fam_id, "label": label,
                     "claimed_by": claimed, "n_human": len(genes), "human_genes": ",".join(genes),
                     "oldest_bin": ob, "n_driver": len(drv), "driver_genes": ",".join(drv),
                     "driver_symbols": ",".join((sym.get(g) or g) for g in drv),
                     "driver_roothogs": ";".join(sorted({sgf.root_hog[g] for g in drv})),
                     "driver_levels": ";".join(sorted({sgf.root_level[g] for g in drv}))})

    for key in ("ph", "ri"):
        fams, _ = paper_families(key, ph, ri, run_ids)
        for fam_id, genes in fams.items():
            add(key, str(fam_id), "", PAPERS[key] + " (data)", genes)
    kg = key_family_genes(kf, hp, run_ids)
    labels = dict(SOURCES)
    for _, r in kf.iterrows():
        genes = kg[r.family]
        if not genes:
            continue
        claimed = [labels[k] for k in TEXT_SOURCES if r[k] == "Metazoa"]
        data = {}
        for k in ("ph", "ri"):   # the papers' data, for the family's genes (plurality, as in fig3e)
            v = [pb[k][g] for g in genes if pb[k][g] != NOT_IN]
            data[k] = Counter(v).most_common(1)[0][0] if v else ""
        if richter_merged(r.richter2018_text, data["ri"])[0] == "Metazoa":
            claimed.append(labels["richter2018"])
        if data["ph"] == "Metazoa":
            claimed.append(labels["ph"])
        if claimed:
            add("key", r.family, r.family, "; ".join(claimed), genes)
    return pd.DataFrame(rows)
