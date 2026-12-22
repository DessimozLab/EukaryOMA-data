"""The CTENOFIRST run against the paper run (PORIFIRST): tables of the supplementary figure (figure_sources/ctenofirst/).

Data: figure_sources/ctenofirst/data/ (pipeline/09_ctenofirst/stage_cteno.py, pipeline/09_ctenofirst/stage_cteno_domains.py). Plan and results: analysis/ctenofirst/.

Words used here:
- the deciding lineage of a run: the early-branching lineage whose genes, with parahoxozoan genes, put a family at
  Metazoa only in that run's tree: sponges in PORIFIRST (Metazoa = Porifera + [Ctenophora + Parahoxozoa]),
  ctenophores in CTENOFIRST (Metazoa = Ctenophora + [Porifera + Parahoxozoa]);
- the absent lineage: the other one. A rootHOG at Metazoa without the absent lineage (or with one of its genes, which
  the trimming keeps because it sits inside the dominant child) is tree-specific: under the other tree it starts at
  the clade of the absent lineage's sister (node 6072 of the other tree);
- artefact: a rootHOG with a duplication at its top, written one level up (pyham's convention); all rootHOGs at
  Metazoa that break the (sponge, ctenophore) rule are of this kind.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from ete3 import Tree

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "figure_sources/ctenofirst" / "data"
RUNS = ("paper", "cteno")
OTHER = {"paper": "cteno", "cteno": "paper"}
NAME = {"paper": "PORIFIRST (paper)", "cteno": "CTENOFIRST"}
META = "33208"
SIX = {"paper": "Ctenophora+Parahoxozoa", "cteno": "Porifera+Parahoxozoa"}
DECIDE = {"paper": "sponge", "cteno": "ctenophore"}
ABSENT = {"paper": "ctenophore", "cteno": "sponge"}
N_SP = {"sponge": 38, "ctenophore": 25, "parahoxozoan": 670}
CATS = ["both lineages", "absent lineage: none", "absent lineage: 1 gene cut", "artefact (duplication on top)"]
SP = ["sp_sponge", "sp_ctenophore", "sp_parahoxozoan", "sp_non_animal"]


def pairs(run: str) -> pd.DataFrame:
    p = pd.read_csv(DATA / f"pairs_{run}.tsv.gz", sep="\t", dtype={"level": str, "partner_level": str,
                                                                    "human_ids": str}).set_index("roothog")
    for c in [c for c in p.columns if c.startswith(("sp_", "source_sp_", "partner_sp_"))]:
        p[c] = p[c].fillna(0).astype(int)
    p["human_ids"] = p.human_ids.fillna("")
    p["matched"] = p["class"].isin(["identical", "matched"])
    return p


def metazoa(run: str, p: pd.DataFrame | None = None) -> pd.DataFrame:
    """The rootHOGs that start at Metazoa in `run`, with their category."""
    p = pairs(run) if p is None else p
    m = p[p.level == META].copy()
    ab = m[f"sp_{ABSENT[run]}"]
    m["category"] = np.select([m.top_paralog == 1, ab >= 2, ab == 1], [CATS[3], CATS[0], CATS[2]], CATS[1])
    m["partner_at_six"] = m.matched & (m.partner_level == SIX[OTHER[run]])
    m["partner_at_metazoa"] = m.matched & (m.partner_level == META)
    for k in ("sponge", "ctenophore", "parahoxozoan"):
        m[f"cov_{k}"] = m[f"sp_{k}"] / N_SP[k]
    m["absent_elsewhere"] = m[f"source_sp_{ABSENT[run]}"] > m[f"sp_{ABSENT[run]}"]
    return m


def branch_counts(run: str) -> pd.DataFrame:
    b = pd.read_csv(DATA / f"branch_counts_{run}.tsv", sep="\t", dtype={"tail_node": str, "head_node": str})
    return b


def lmca(run: str) -> dict:
    """Events on the branch Choanozoa -> Metazoa (same species in both trees), unfiltered and 0.3."""
    b = branch_counts(run)
    out = {}
    for f in ("unfiltered", "0.3"):
        r = b[(b["filter"] == f) & (b.tail_node == "Choanozoa") & (b.head_node == META)].iloc[0]
        out[f] = {"retained": int(r.retained), "duplicated": int(r.duplicated_head), "gained": int(r.gained),
                  "lost": int(r.lost), "size": int(r.head_genome_size), "tail_size": int(r.tail_genome_size)}
    return out


def species_sets(run: str) -> dict[str, frozenset]:
    t = Tree(str(DATA / f"tree_{run}.nwk"), format=1)
    return {n.name: frozenset(n.get_leaf_names()) for n in t.traverse()}


def matched_branches(filt: str = "unfiltered") -> pd.DataFrame:
    """The branches of the two runs matched by the species of their child node (the parents may differ: Porifera
    hangs from Metazoa in PORIFIRST and from 6072 in CTENOFIRST); the two 6072 branches have no match."""
    sets = {r: species_sets(r) for r in RUNS}
    rows = {}
    for r in RUNS:
        b = branch_counts(r)
        b = b[b["filter"] == filt]
        for x in b.itertuples():
            key = sets[r].get(x.head_node)
            rows.setdefault(key, {})[r] = x
    out = []
    for head, d in rows.items():
        if len(d) < 2:
            continue
        p, c = d["paper"], d["cteno"]
        out.append({"head": p.head_node, "tail_paper": p.tail_node, "tail_cteno": c.tail_node, "head_species": len(head),
                    **{f"{k}_{r}": int(getattr(d[r], k)) for r in RUNS
                       for k in ("gained", "lost", "retained", "duplicated_head", "head_genome_size")}})
    t = pd.DataFrame(out)
    animal = sets["paper"][META]
    t["animal_or_ancestor"] = [bool(sets["paper"].get(h, frozenset()) & animal) for h in t["head"]]
    return t


def human_levels() -> pd.DataFrame:
    return pd.read_csv(DATA / "human_levels.tsv", sep="\t", dtype=str)


# ---- the tree-specific families (the user's figure) ------------------------------------------------------------------
# verdicts (Figure 4C's rules, adapted). Reference: the domain set (CATH superfamilies) of the family's human genes, else
# of a few parahoxozoan members. Presence: the deciding lineage's species with a member carrying the reference fully.
# Absence: the absent lineage's proteins in other rootHOGs of the same omamer family that carry it fully (a homolog
# with the same domains sits elsewhere: the absence may be an orthology split or a paralog, not a loss).
VERDICTS = ["well supported", "supported", "absent lineage has the domains elsewhere", "not supported",
            "one domain only", "no reference domains", "not assessed"]
MIN_PARAHOX_COV = 0.10       # the scope of the domain check
MIN_SCORE = 0.5              # completeness of a well-supported family (Figure 4C)


def human_symbols() -> dict:
    hp = pd.read_csv(REPO / "figure_sources/ancestral_metazoa" / "data" / "literature" / "human_proteins.tsv", sep="\t", dtype=str).fillna("")
    return dict(zip(hp.prot_id, hp.symbol))


def families(run: str) -> pd.DataFrame:
    """Tree-specific rootHOGs of `run` (at Metazoa, the absent lineage missing or cut to one gene, not an artefact)
    whose reciprocal partner (Jaccard >= 0.5) starts at the other tree's node 6072; with their domain support."""
    m = metazoa(run)
    f = m[m.category.isin([CATS[1], CATS[2]]) & m.partner_at_six].copy()
    s = DATA / f"family_support_{run}.tsv"
    if s.exists():
        f = f.join(pd.read_csv(s, sep="\t", dtype={"reference": str, "reference_protein": str,
                                                    "deciding_species_full_list": str}).set_index("roothog"))
    dec = DECIDE[run]
    f["deciding_species"] = f[f"sp_{dec}"]
    f["cov_deciding"] = f[f"cov_{dec}"]
    def col(k):
        return f[k] if k in f else pd.Series(np.nan, index=f.index)
    full, ann, nsf = col("deciding_species_full"), col("deciding_species_annotated"), col("reference_superfamilies")
    absf = col("absent_species_full_elsewhere").fillna(0)
    f["share_full"] = (full / ann).where(ann > 0)
    f["verdict"] = np.select(
        [nsf.isna(), nsf == 0, nsf == 1, ann.fillna(0) == 0, full == 0, absf >= 1,
         (full >= 2) & (full >= 0.5 * ann) & (f.score >= MIN_SCORE)],
        [VERDICTS[6], VERDICTS[5], VERDICTS[4], VERDICTS[6], VERDICTS[3], VERDICTS[2], VERDICTS[0]], VERDICTS[1])
    sym = human_symbols()
    f["human_symbols"] = [",".join(sorted({sym.get(g, g) for g in h.split(",") if g})) for h in f.human_ids]
    return f


def regions_human(s: str) -> list[tuple[str, int, int]]:
    out = []
    for x in (s or "").split(";"):
        if ":" in x and "-" in x:
            sf, r = x.rsplit(":", 1)
            a, b = r.split("-")
            out.append((sf, int(a), int(b)))
    return out


# ---- where a Metazoa rootHOG of one tree starts in the other ---------------------------------------------------------
FATES = ["Metazoa", "other tree's 6072", "inside sponges", "inside ctenophores", "older than Metazoa",
         "elsewhere (Parahoxozoa or below)", "split, merged or dissolved"]


def clade_nodes() -> dict[str, set]:
    t = Tree(str(DATA / "tree_paper.nwk"), format=1)
    out = {k: {n.name for n in t.search_nodes(name=x)[0].traverse()} for k, x in (("sponge", "6040"),
                                                                                   ("ctenophore", "10197"))}
    out["older"] = {a.name for a in t.search_nodes(name=META)[0].get_ancestors()}
    return out


def row_class(m: pd.DataFrame) -> pd.Series:
    """sponge / ctenophore / parahoxozoan species as 0, 1, >=2 (parahoxozoans: none or some)."""
    def c3(x):
        return np.select([x == 0, x == 1], ["0", "1"], "≥2")
    return pd.Series([f"s {a} · c {b} · p {'yes' if p else 'no'}" for a, b, p in
                      zip(c3(m.sp_sponge), c3(m.sp_ctenophore), m.sp_parahoxozoan > 0)], index=m.index)


def fates(run: str, m: pd.DataFrame | None = None) -> pd.DataFrame:
    """Metazoa rootHOGs of `run` (artefacts apart) with their reciprocal partner's level in the other tree."""
    m = metazoa(run) if m is None else m
    cn = clade_nodes()
    pl = m.partner_level.fillna("")
    m = m.copy()
    m["fate"] = np.select(
        [~m.matched, pl == META, pl == SIX[OTHER[run]], pl.isin(cn["sponge"]), pl.isin(cn["ctenophore"]),
         pl.isin(cn["older"])],
        [FATES[6], FATES[0], FATES[1], FATES[2], FATES[3], FATES[4]], FATES[5])
    m["row"] = row_class(m)
    return m


DUP_CATS = ["both lineages", "deciding lineage, 1 absent species", "deciding lineage only", "< 2 deciding species"]


def dup_events(run: str) -> pd.DataFrame:
    """Every duplication on the branches into Metazoa and into the run's 6072 (the analysis kit's backbone audit: gene lists
    for every event), by the species of all its copies together: >= 2 sponge and >= 2 ctenophore species ('both
    lineages'); >= 2 species of the deciding lineage and 1 or 0 of the absent one (tree-specific, cf. the gained families
    of panel A); < 2 species of the deciding lineage (and < 2 of the absent one). k = ancestral copies (the branch's
    duplicated_head). Events of duplication-topped rootHOGs are not set apart (unlike panel A's artefacts)."""
    e = pd.read_csv(DATA / f"dup_events_{run}.tsv.gz", sep="\t", dtype={"parent": str, "child": str})
    e = e[((e.parent == "Choanozoa") & (e.child == META)) | ((e.parent == META) & (e.child == "6072"))].copy()
    e["branch"] = np.where(e.child == META, "Choanozoa → Metazoa", "Metazoa → " + SIX[run])
    ab, de = e[f"sp_{ABSENT[run]}"], e[f"sp_{DECIDE[run]}"]
    e["category"] = np.select([(ab >= 2) & (de >= 2), (de >= 2) & (ab == 1), (de >= 2) & (ab == 0)], DUP_CATS[:3],
                              DUP_CATS[3])
    return e
