#!/usr/bin/env python
"""Stage the literature data of the Fig 3 comparison (metazoan innovations) into figure_sources/ancestral_metazoa/data/literature/.

Reads the downloads in data/cache/literature/ (git-ignored; see figure_sources/ancestral_metazoa/data/literature/README.md for
their sources) and the run's human proteome (data/cache/run_proteome_human/9606.fa, from the run's
infer_roothogs proteome/ folder), and writes small tables keyed by the run's human protein ids
(HUMAN029365), the ids of data/intermediate/<tag>/<filter>/species_genes_9606.tsv:

  human_proteins.tsv        run protein -> Ensembl gene, HGNC id, gene symbol (Ensembl GRCh38 pep)
  paps_holland_2018.tsv     human genes of the homology groups (HG) of Paps & Holland 2018, with the
                            node where the HG is novel (Supplementary Data 10, sponge-first tree)
  richter_2018.tsv          gene families of Richter et al. 2018 with their inferred origin
                            (figshare 5686984, file 6) and the run's human proteins of their mouse members
  richter_2018_mouse_human.tsv   the mouse -> human mapping (best hit by shared 6-mers; no BLAST here)

    python pipeline/07_literature/stage_literature.py
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
CACHE = REPO / "data" / "cache"
LIT = CACHE / "literature"
OUT = REPO / "figure_sources/ancestral_metazoa" / "data" / "literature"

# Paps & Holland 2018, Supplementary Data 10: one folder per node; Nodes 0-2 are the three holozoan nodes
# of the paper (389, 340 and 399 novel HGs: Holozoa, Filozoa = Capsaspora + Choanozoa, Choanozoa).
PH_NODES = [  # (node of the run's tree, folder/file of the "Novel" HGs, folder/file of the "Ancestral" HGs)
    ("Holozoa", "Node 0 - Holozoa/Holozoa Novel all genes IDs.out", "Node 0 - Holozoa/Holozoa Ancestral all genes IDs.out"),
    ("Filozoa", "Node 1/Node 1 Novel all genes IDs.out", "Node 1/Node 1 Ancestral all genes IDs.out"),
    ("Choanozoa", "Node 2/Node 2 Novel all genes IDs.out", "Node 2/Node 2 Ancestral all genes IDs.out"),
    ("33208", "Node 3 - Metazoa/Porifera-first/Metazoa Novel all genes IDs.out",
     "Node 3 - Metazoa/Porifera-first/Metazoa Ancestral all genes IDs.out"),
    ("6072", "Node 4 - Eumetazoa/Placozoa - first planulozoans/Eumetazoa Novel all genes IDs.out",
     "Node 4 - Eumetazoa/Placozoa - first planulozoans/Eumetazoa Ancestral all genes IDs.out"),
    ("Planulozoa", "Node 5 - Planulozoa/Planulozoa Novel all genes IDs.out", "Node 5 - Planulozoa/Planulozoa Ancestral all genes IDs.out"),
    ("33213", "Node 6 - Bilateria/Bilateria Novel all genes IDs.out", "Node 6 - Bilateria/Bilateria Ancestral all genes IDs.out"),
]
PH_CORE = "Node 3 - Metazoa/Metazoa Novel Core all genes IDs.out"
PH_LOST = "Node 3 - Metazoa/Metazoa Losses all genes IDs.out"

# Richter et al. 2018, file 6: the ancestor where a family was gained. Their only holozoan outside Choanozoa
# is Capsaspora, so their "Urholozoan" is the Filozoa ancestor of the run's tree.
RICHTER_NODES = [("Uropisthokont", "33154"), ("Urholozoan", "Filozoa"), ("Urchoanozoan", "Choanozoa"),
                 ("Urmetazoan", "33208")]
# Table 1 of Richter et al. 2018: the 39 "core animal-specific" families (present in all 21 animals)
RICHTER_CORE39 = [6201, 8693, 5720, 5290, 6241, 7805, 6675, 3849, 6532, 4891, 6254, 3570, 441, 5637, 6000, 6831, 804,
                  4442, 7164, 8024, 4993, 476, 7929, 8406, 7174, 6010, 495, 4051, 2737, 5675, 6842, 621, 7916, 6512,
                  7146, 6163, 6251, 6366, 8587]
OLDER = "pre-Opisthokonta"


def log(msg):
    print(f"[stage-literature] {msg}", flush=True)


def opener(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path: Path):
    pid, head, seq = None, None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if pid is not None:
                    yield pid, head, "".join(seq)
                head = line[1:].rstrip("\n")
                pid, seq = head.split()[0], []
            else:
                seq.append(line.strip())
    if pid is not None:
        yield pid, head, "".join(seq)


# ---- human proteins of the run ----------------------------------------------------------------------
def human_proteins(run_fasta: Path, ensembl_pep: Path) -> pd.DataFrame:
    sym_by_ensg, sym_by_hgnc = {}, {}
    for _, head, _ in read_fasta(ensembl_pep):
        g = re.search(r"gene:(ENSG\d+)", head)
        s = re.search(r"gene_symbol:(\S+)", head)
        h = re.search(r"Acc:HGNC:(\d+)", head)
        if g and s:
            sym_by_ensg.setdefault(g.group(1), s.group(1))
            if h:
                sym_by_hgnc.setdefault(h.group(1), s.group(1))
    rows = []
    for pid, head, seq in read_fasta(run_fasta):
        ensg = re.search(r"(ENSG\d+)", head)
        hgnc = re.search(r"HGNC:(\d+)", head)
        uni = re.search(r"\b([A-Z0-9]+_HUMAN)\b", head)
        ensg = ensg.group(1) if ensg else ""
        hgnc = hgnc.group(1) if hgnc else ""
        symbol = sym_by_ensg.get(ensg) or sym_by_hgnc.get(hgnc) or (uni.group(1).split("_")[0] if uni else "")
        rows.append({"prot_id": pid, "symbol": symbol, "ensg": ensg, "hgnc": hgnc,
                     "uniprot": uni.group(1) if uni else "", "length": len(seq)})
    t = pd.DataFrame(rows)
    log(f"run human proteins: {len(t):,}; with a gene symbol: {(t.symbol != '').sum():,}")
    return t


# ---- Paps & Holland 2018 ------------------------------------------------------------------------------
_PH_HSAP = re.compile(r"^Hsap_Ensmbl(\d+)(?:_.*?HGNC_Symbol_Acc_(\d+)_(\S+))?")


def _ph_groups(path: Path) -> dict[str, list[str]]:
    groups = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts and parts[0].startswith("HG_"):
                groups[parts[0]] = [p for p in parts[1:] if p]
    return groups


def paps_holland(ext: Path, hp: pd.DataFrame) -> pd.DataFrame:
    """One row per human gene of an HG present in the holozoan ancestor or novel later, with its origin."""
    by_ensg = dict(zip(hp.ensg, hp.prot_id))
    by_hgnc = {h: p for h, p in zip(hp.hgnc, hp.prot_id) if h}
    by_sym = {s.upper(): p for s, p in zip(hp.symbol, hp.prot_id) if s}
    origin, members = {}, {}
    for node, novel, ancestral in PH_NODES:
        nov = _ph_groups(ext / novel)
        for hg, genes in nov.items():
            origin.setdefault(hg, node)
            members[hg] = genes
        for hg, genes in _ph_groups(ext / ancestral).items():
            members.setdefault(hg, genes)
            if node == "Holozoa":
                origin.setdefault(hg, OLDER)   # ancestral in the holozoan ancestor, not novel there
    core = set(_ph_groups(ext / PH_CORE))
    lost = set(_ph_groups(ext / PH_LOST))
    log(f"Paps & Holland: {len(origin):,} HGs with an origin; novel at Metazoa "
        f"{sum(o == '33208' for o in origin.values()):,}, core {len(core)}, lost at Metazoa {len(lost)}")
    rows, unmatched = [], 0
    for hg, genes in members.items():
        for g in genes:
            m = _PH_HSAP.match(g)
            if not m:
                continue
            ensg = "ENSG" + m.group(1).zfill(11)
            pid = by_ensg.get(ensg) or by_hgnc.get(m.group(2) or "-") or by_sym.get((m.group(3) or "-").upper())
            unmatched += pid is None
            rows.append({"hg": hg, "ph_origin": origin.get(hg, ""), "ph_core": hg in core, "ensg": ensg,
                         "hgnc": m.group(2) or "", "ph_symbol": m.group(3) or "", "prot_id": pid or ""})
    t = pd.DataFrame(rows).drop_duplicates()
    log(f"Paps & Holland human genes: {len(t):,} rows, {t.prot_id.ne('').sum():,} matched to run proteins "
        f"({unmatched:,} not matched: other Ensembl version or patch genes)")
    return t


# ---- Richter et al. 2018 --------------------------------------------------------------------------------
AA = {a: i for i, a in enumerate("ACDEFGHIKLMNPQRSTVWY")}
K = 6


def kmer_codes(seq: str) -> np.ndarray:
    v = np.array([AA.get(c, -1) for c in seq.upper()], dtype=np.int64)
    if len(v) < K:
        return np.zeros(0, dtype=np.int64)
    win = np.lib.stride_tricks.sliding_window_view(v, K)
    ok = (win >= 0).all(axis=1)
    codes = (win[ok] * (20 ** np.arange(K - 1, -1, -1))).sum(axis=1)
    return np.unique(codes)


class KmerIndex:
    """Best hit of a query protein among the targets by the number of shared 6-mers (no alignment)."""

    def __init__(self, ids: list[str], seqs: list[str], max_occ: int = 50):
        codes, owner = [], []
        for i, s in enumerate(seqs):
            c = kmer_codes(s)
            codes.append(c)
            owner.append(np.full(len(c), i, dtype=np.int32))
        codes, owner = np.concatenate(codes), np.concatenate(owner)
        order = np.argsort(codes, kind="stable")
        self.codes, self.owner, self.ids, self.max_occ = codes[order], owner[order], ids, max_occ

    def best(self, seq: str):
        q = kmer_codes(seq)
        if not len(q):
            return None, 0.0, 0.0
        lo = np.searchsorted(self.codes, q, "left")
        hi = np.searchsorted(self.codes, q, "right")
        n = hi - lo
        keep = (n > 0) & (n <= self.max_occ)          # skip low-complexity words shared by many proteins
        if not keep.any():
            return None, 0.0, 0.0
        lo, n = lo[keep], n[keep]
        idx = np.repeat(lo - np.cumsum(n) + n, n) + np.arange(n.sum())
        counts = np.bincount(self.owner[idx], minlength=len(self.ids))
        top = np.argsort(counts)[-2:][::-1]
        first = counts[top[0]] / len(q)
        second = counts[top[1]] / len(q) if len(top) > 1 else 0.0
        return self.ids[top[0]], float(first), float(second)


def richter(rdir: Path, run_fasta: Path, min_shared: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    nodes = pd.read_csv(rdir / "6_gene_families.ancestral_node_presence_gain_loss.txt.gz", sep="\t")
    nodes.columns = [c.strip() for c in nodes.columns]

    def origin(r):
        for name, node in RICHTER_NODES:
            if r[f"{name} Gained"] == 1:
                return node
        return OLDER if r["Ureukaryote Present"] == 1 else ""
    nodes["richter_origin"] = nodes.apply(origin, axis=1)
    nodes = nodes[nodes.richter_origin != ""]
    fams = set(nodes.Gene_Family_ID)
    log(f"Richter: {len(nodes):,} families with an origin; gained on the animal stem "
        f"{(nodes.richter_origin == '33208').sum():,}")
    mouse = []
    with gzip.open(rdir / "4_gene_families.protein_sequences.txt.gz", "rt") as fh:
        next(fh)
        for line in fh:
            fid, sp, pid, seq = line.rstrip("\n").split("\t")
            if sp == "32_Mus_musculus" and int(fid) in fams:
                mouse.append((int(fid), pid, seq))
    log(f"Richter: {len(mouse):,} mouse proteins in these families; indexing the run's human proteins")
    ids, seqs = zip(*[(p, s) for p, _, s in read_fasta(run_fasta)])
    index = KmerIndex(list(ids), list(seqs))
    rows = []
    for i, (fid, pid, seq) in enumerate(mouse, 1):
        hit, f1, f2 = index.best(seq)
        rows.append({"family": fid, "mouse_gi": pid, "human_prot_id": hit if f1 >= min_shared else "",
                     "shared_6mers": round(f1, 3), "second_best": round(f2, 3)})
        if i % 5000 == 0:
            log(f"  ... {i:,}/{len(mouse):,}")
    mh = pd.DataFrame(rows)
    log(f"Richter mouse -> human: {mh.human_prot_id.ne('').sum():,}/{len(mh):,} mapped (>= {min_shared:.0%} shared 6-mers)")
    fam = nodes[["Gene_Family_ID", "richter_origin"]].rename(columns={"Gene_Family_ID": "family"})
    fam["core39"] = fam.family.isin(RICHTER_CORE39)
    hum = (mh[mh.human_prot_id != ""].groupby("family").human_prot_id
           .apply(lambda s: ",".join(sorted(set(s)))).rename("human_prot_ids"))
    nm = mh.groupby("family").size().rename("mouse_proteins")
    fam = fam.join(nm, on="family").join(hum, on="family").fillna({"mouse_proteins": 0, "human_prot_ids": ""})
    fam["mouse_proteins"] = fam.mouse_proteins.astype(int)
    return fam, mh


def richter_mouse_direct(rdir: Path, mouse_fasta: Path, roothogs: Path, hog_stats: Path,
                         min_shared: float = 0.5) -> pd.DataFrame:
    """Richter's mouse proteins placed directly in the run's HOGs: matched to the run's own mouse proteome
    (identical sequence, else best 6-mer hit), then the rootHOG of that protein (the kit's RootHOGs.tsv of the
    re-rooted run) and its root level (hog_stats of the unfiltered HOGs). A check of the mouse -> human bridge."""
    import hashlib
    run_ids, run_seqs = [], []
    for pid, _, seq in read_fasta(mouse_fasta):
        run_ids.append(pid)
        run_seqs.append(seq)
    by_md5 = {}
    for pid, seq in zip(run_ids, run_seqs):
        by_md5.setdefault(hashlib.md5(seq.upper().rstrip("*").encode()).hexdigest(), pid)
    index = KmerIndex(run_ids, run_seqs)
    fams = set(pd.read_csv(rdir / "6_gene_families.ancestral_node_presence_gain_loss.txt.gz", sep="\t").Gene_Family_ID)
    rows = []
    with gzip.open(rdir / "4_gene_families.protein_sequences.txt.gz", "rt") as fh:
        next(fh)
        for line in fh:
            fid, sp, gi, seq = line.rstrip("\n").split("\t")
            if sp != "32_Mus_musculus" or int(fid) not in fams:
                continue
            hit = by_md5.get(hashlib.md5(seq.upper().rstrip("*").encode()).hexdigest())
            match, shared = ("md5", 1.0) if hit else ("", 0.0)
            if hit is None:
                hit, shared, _ = index.best(seq)
                match = "kmer" if hit and shared >= min_shared else ""
                hit = hit if match else ""
            rows.append({"family": int(fid), "mouse_gi": gi, "run_mouse_prot": hit, "match": match, "shared_6mers": round(shared, 3)})
    t = pd.DataFrame(rows)
    want = set(t.run_mouse_prot) - {""}
    root_of = {}
    with open(roothogs) as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) > 1 and p[1] in want:
                root_of[p[1]] = p[0]
    hs = pd.read_csv(hog_stats, sep="\t", usecols=["hog_id", "root_level"], dtype=str)
    level = dict(zip(hs.hog_id.str.replace(r"_[^_.]+$", "", regex=True), hs.root_level))
    t["roothog"] = t.run_mouse_prot.map(root_of).fillna("")
    t["root_level_unfiltered"] = t.roothog.map(level).fillna("")
    log(f"Richter mouse -> run mouse: {(t.match == 'md5').sum():,} identical, {(t.match == 'kmer').sum():,} by 6-mers, "
        f"{(t.match == '').sum():,} unmatched; in a rootHOG {t.roothog.ne('').sum():,}/{len(t):,}")
    return t


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--min-shared", type=float, default=0.15,
                    help="minimum fraction of a mouse protein's 6-mers in its human hit (default 0.15)")
    ap.add_argument("--roothogs", help="RootHOGs.tsv (rootHOG, protein) of the run's HOGs, for the direct mouse check "
                    "(default: laptop.roothogs_table of config/paths.yaml)")
    a = ap.parse_args(argv)
    run_fasta = CACHE / "run_proteome_human" / "9606.fa"
    for p in (run_fasta, LIT / "ensembl" / "Homo_sapiens.GRCh38.pep.all.fa.gz"):
        if not p.exists():
            sys.exit(f"missing {p} (see figure_sources/ancestral_metazoa/data/literature/README.md)")
    OUT.mkdir(parents=True, exist_ok=True)
    hp = human_proteins(run_fasta, LIT / "ensembl" / "Homo_sapiens.GRCh38.pep.all.fa.gz")
    hp.to_csv(OUT / "human_proteins.tsv", sep="\t", index=False)
    ph = paps_holland(LIT / "paps_holland_2018" / "extracted", hp)
    ph.to_csv(OUT / "paps_holland_2018.tsv", sep="\t", index=False)
    fam, mh = richter(LIT / "richter_2018", run_fasta, a.min_shared)
    fam.to_csv(OUT / "richter_2018.tsv", sep="\t", index=False)
    mh.to_csv(OUT / "richter_2018_mouse_human.tsv.gz", sep="\t", index=False)
    mouse_fasta = CACHE / "run_proteome_mouse" / "10090.fa"
    sys.path.insert(0, str(REPO))
    from eukfig import config
    cfg = config.load()
    roothogs = Path(a.roothogs) if a.roothogs else cfg.path("roothogs_table", required=False)
    if mouse_fasta.exists() and roothogs and roothogs.exists():
        md = richter_mouse_direct(LIT / "richter_2018", mouse_fasta, roothogs,
                                  cfg.intermediate("unfiltered") / "hog_stats.tsv.gz")
        md.to_csv(OUT / "richter_2018_mouse_run.tsv.gz", sep="\t", index=False)
    else:
        log(f"no direct mouse check (needs {mouse_fasta} and laptop.roothogs_table)")
    log(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
