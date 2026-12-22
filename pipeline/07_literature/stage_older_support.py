#!/usr/bin/env python
"""Stage the evidence behind the families that the literature dates to the animal stem but EukaryOMA dates older
(Fig 3 literature: fig3f and the supplementary table). Laptop, internet: EukaryOMA website API, AlphaFold DB.

The families come from eukfig.literature.older_candidates: Paps & Holland's and Richter's animal-stem families
(their data) and the curated families that a review dates to Metazoa, whose oldest human gene sits in a rootHOG
older than Metazoa. That rootHOG (the 'driver' rootHOG) is checked:
  members       RootHOGs.tsv of the run (paths.yaml laptop.roothogs_table). The species of a member comes from its
                id: a taxid suffix or a proteome prefix, learnt from the website's genome listing (the website
                serves the same 1,328 proteomes); ids with neither belong to animal proteomes (RefSeq, GenBank or
                Ensembl ids). RootHOGs.tsv names one OMAmer family per rootHOG (the OMA root HOG it was seeded from).
  completeness  the rootHOG's completeness score (species_genes_9606.tsv root_quality; the score of the website's
                HOG page): the share of the species below its root level that have a member.
  domains       CATH/Gene3D domains of the human members and of up to 3 members per non-animal species (one per
                species outside the unicellular holozoans), from the EukaryOMA website
                (/api/protein/<entry>/domains/, the annotation of its HOG tables).
  3D            AlphaFold DB models of a human member and of up to 3 non-animal members that carry the human
                members' full domain architecture and have a UniProt entry (website cross-references); TM-score
                with TMalign on the residues with pLDDT >= 70, normalised by the shorter model.
Writes figure_sources/ancestral_metazoa/data/literature/older/: candidates.tsv, roothog_support.tsv, proteins.tsv.gz, structures.tsv.
The verdicts (well supported or not) are made by figure_sources/ancestral_metazoa/make_literature.py from these tables and the
thresholds in config/figures.yaml (fig3_literature.older).
Caches (git-ignored): data/cache/eukaryoma_web/web_cache.json.gz, data/cache/alphafold/.

    python pipeline/07_literature/stage_older_support.py [--offline] [--workers 4] [--no-structures] [--max-models 250]
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
from eukfig import config  # noqa: E402
from eukfig import literature as lit  # noqa: E402

WEB = "https://eukaryoma.unil.ch"
AFDB = "https://alphafold.ebi.ac.uk"
UA = "eukfig/stage_older_support (DessimozLab)"
CACHE = REPO / "data" / "cache"
WEB_CACHE = CACHE / "eukaryoma_web" / "web_cache.json.gz"
AF_CACHE = CACHE / "alphafold"
OUT = lit.OLDER_DIR
# members per species whose domains are fetched: unicellular holozoans / other species; species per clade outside
# Holozoa (the first by taxid)
PER_SPECIES = {"uni": 3, "other": 1}
CLADE_CAP = {"Holomycota": 12, "other Amorphea": 8, "other eukaryotes": 12}
MAX_HUMAN = 25
PLDDT_MIN = 70


# ---- website ------------------------------------------------------------------------------------------------
class Web:
    """JSON answers of the website / AlphaFold DB, cached by key (None = not found)."""

    def __init__(self, path: Path, offline: bool, workers: int):
        self.path, self.offline, self.workers = path, offline, workers
        self.c = json.load(gzip.open(path, "rt")) if path.exists() else {}
        self.n_new = 0

    def save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".part")
        with gzip.open(tmp, "wt") as fh:
            json.dump(self.c, fh)
        tmp.replace(self.path)

    @staticmethod
    def request(url, data=None, tries=5):
        for k in range(tries):
            try:
                req = urllib.request.Request(url, data=json.dumps(data).encode() if data is not None else None,
                                             headers={"User-Agent": UA, "Accept": "application/json",
                                                      "Content-Type": "application/json"})
                with urllib.request.urlopen(req, timeout=180) as r:
                    return json.loads(r.read().decode())
            except urllib.error.HTTPError as exc:
                if exc.code in (400, 404):
                    return None
                if k == tries - 1:
                    raise
            except (urllib.error.URLError, TimeoutError, ConnectionError, json.JSONDecodeError):
                if k == tries - 1:
                    raise
            time.sleep(3 * (k + 1))

    def get(self, key, url, data=None):
        if key not in self.c and not self.offline:
            self.c[key] = self.request(url, data)
            self.n_new += 1
        return self.c.get(key)

    def many(self, items, what=""):
        """items: [(key, url)] fetched in parallel; failures are left out of the cache (retried next time)."""
        todo = list({k: u for k, u in items if k not in self.c}.items())
        if todo and not self.offline:
            print(f"  {what}: {len(todo):,} requests", flush=True)

            def one(u):
                try:
                    return self.request(u)
                except Exception as exc:  # noqa: BLE001
                    print(f"    {u}: {exc}", file=sys.stderr)
                    return ValueError
            with cf.ThreadPoolExecutor(self.workers) as ex:
                futs = {ex.submit(one, u): k for k, u in todo}
                for i, f in enumerate(cf.as_completed(futs), 1):
                    v = f.result()
                    if v is not ValueError:
                        self.c[futs[f]] = v
                        self.n_new += 1
                    if i % 1000 == 0:
                        print(f"    {i:,}/{len(todo):,}", flush=True)
                        self.save()
            self.save()
        return {k: self.c.get(k) for k, _ in items}


def species_of_ids(web: Web, leaves: set[str]):
    """id -> taxid of the run's tree, from the first protein ids of every genome on the website."""
    genomes = web.get("genomes", f"{WEB}/api/genome/?per_page=2000") or []
    first = web.many([(f"first:{g['code']}", f"{WEB}/api/genome/{g['code']}/proteins/?per_page=3&page=1")
                      for g in genomes], "genome listing")
    suffix, prefix, codes = {}, [], {}
    for g in genomes:
        tx = str(g["taxon_id"])
        if tx not in leaves:
            raise SystemExit(f"website genome {g['code']} taxid {tx} is not a leaf of the run's tree: another run?")
        ids = [x["canonicalid"] for x in (first.get(f"first:{g['code']}") or [])]
        if not ids:
            continue
        sufs = {m.group(1) for i in ids for m in [re.search(r"_(\d+)$", i)] if m}
        if len(sufs) == 1 and all(re.search(r"_\d+$", i) for i in ids) and len(next(iter(sufs))) < 9:
            suffix[sufs.pop()] = tx
            continue
        m = [re.match(r"^([A-Z][A-Z0-9]{4})\d+$", i) for i in ids]
        if all(m) and len({x.group(1) for x in m}) == 1:
            codes[m[0].group(1)] = tx
            continue
        stems = {re.sub(r"(\.\d+\._|_P\d+_|\.\d+_|_m\.\d+_)$", "", i) for i in ids}
        stems = {re.sub(r"\.\d+\._$", "", s) for s in stems}
        if len(stems) == 1 and len(next(iter(stems))) >= 6:
            prefix.append((next(iter(stems)), tx))
    prefix.sort(key=lambda x: -len(x[0]))

    def f(pid: str) -> str | None:
        m = re.search(r"_(\d+)$", pid)
        if m and m.group(1) in suffix:
            return suffix[m.group(1)]
        m = re.match(r"^([A-Z][A-Z0-9]{4})\d+$", pid)
        if m and m.group(1) in codes:
            return codes[m.group(1)]
        for p, tx in prefix:
            if pid.startswith(p):
                return tx
        return None
    return f, {g["code"]: str(g["taxon_id"]) for g in genomes}, {str(g["taxon_id"]): g["species"] for g in genomes}


def clade_of_leaves(tree) -> dict[str, str]:
    out = {}
    for leaf in tree.get_leaves():
        anc = {a.name for a in leaf.get_ancestors()}
        if "33208" in anc:
            out[leaf.name] = "Metazoa"
            continue
        out[leaf.name] = next(c for c, node in lit.OUTGROUPS if node is None or node in anc)
    return out


# ---- members ------------------------------------------------------------------------------------------------
def read_members(path: Path, want: set[str]) -> pd.DataFrame:
    rows = []
    with open(path) as fh:
        next(fh)
        for line in fh:
            h, _, rest = line.partition("\t")
            if h in want:
                prot, _, om = rest.rstrip("\n").partition("\t")
                rows.append((h, prot, om))
    return pd.DataFrame(rows, columns=["roothog_id", "protein", "omamer"])


def cath(d) -> list[tuple[str, str, list[tuple[int, int]]]]:
    """[(CATH superfamily, name, segments)] in sequence order; OMA's 'n/a' placeholders are not domains"""
    out = []
    for r in (d or {}).get("regions", []) or []:
        if r.get("source") == "n/a" or not (r.get("domainid") or "").strip():
            continue
        locs = [int(x) for x in str(r.get("location", "")).split(":") if x.strip().isdigit()]
        segs = sorted(zip(locs[0::2], locs[1::2]))
        if segs:
            out.append((r["domainid"].strip(), (r.get("name") or "").strip(), segs))
    return sorted(out, key=lambda x: x[2][0][0])


def architecture(doms) -> str:
    arch = []
    for did, _, _ in doms:
        if arch and arch[-1][0] == did:
            arch[-1][1] += 1
        else:
            arch.append([did, 1])
    return " ".join(d + (f"x{n}" if n > 1 else "") for d, n in arch)


def uniprot_acc(xrefs) -> str:
    """the UniProtKB accession among a protein's website cross-references (Swiss-Prot first)"""
    acc = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")
    for src in ("UniProtKB/SwissProt", "UniProtKB/TrEMBL"):
        for x in xrefs or []:
            if x.get("source") == src and acc.match(x.get("xref", "")):
                return x["xref"]
    return ""


# ---- structures ---------------------------------------------------------------------------------------------
def model_path(web: Web, acc: str) -> Path | None:
    """local file of the AlphaFold model of a UniProt accession (None: AlphaFold DB has no model)"""
    meta = web.get(f"af:{acc}", f"{AFDB}/api/prediction/{acc}")
    url = (meta[0] if meta else {}).get("pdbUrl")
    return AF_CACHE / Path(urllib.parse.urlparse(url).path).name if url else None


def alphafold_model(web: Web, acc: str, budget: list[int]) -> tuple[Path | None, str]:
    path = model_path(web, acc)
    if path is None:
        return None, "no AlphaFold model"
    if path.exists():
        return path, ""
    if web.offline or budget[0] <= 0:
        return None, "model budget used up"
    url = web.c[f"af:{acc}"][0]["pdbUrl"]
    AF_CACHE.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=300) as r, open(path.with_suffix(".part"), "wb") as fh:
        shutil.copyfileobj(r, fh)
    path.with_suffix(".part").replace(path)
    budget[0] -= 1
    return path, ""


def trimmed(pdb: Path, out: Path) -> int:
    """ATOM records of residues with pLDDT (B-factor) >= PLDDT_MIN; returns their number of residues"""
    keep, res = [], set()
    for line in open(pdb):
        if line.startswith("ATOM") and float(line[60:66]) >= PLDDT_MIN:
            keep.append(line)
            res.add(line[22:27])
    out.write_text("".join(keep) + "END\n")
    return len(res)


def tmalign(a: Path, b: Path) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        ta, tb = Path(tmp) / "a.pdb", Path(tmp) / "b.pdb"
        la, lb = trimmed(a, ta), trimmed(b, tb)
        if min(la, lb) < 30:
            return {"len_a": la, "len_b": lb, "tm_a": None, "tm_b": None, "tm": None, "rmsd": None, "aligned": None}
        out = subprocess.run(["TMalign", str(ta), str(tb)], capture_output=True, text=True, timeout=900).stdout
    tm = [float(x) for x in re.findall(r"TM-score= ([\d.]+) \(if normalized by length of Chain", out)]
    m = re.search(r"Aligned length=\s*(\d+), RMSD=\s*([\d.]+)", out)
    tm_short = tm[0] if la <= lb else tm[1]
    return {"len_a": la, "len_b": lb, "tm_a": tm[0], "tm_b": tm[1], "tm": tm_short,
            "rmsd": float(m.group(2)) if m else None, "aligned": int(m.group(1)) if m else None}


# ---- main ---------------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--offline", action="store_true", help="use the caches only")
    ap.add_argument("--workers", type=int, default=4, help="parallel requests to the website (default 4)")
    ap.add_argument("--no-structures", action="store_true", help="skip AlphaFold models and TM-scores")
    ap.add_argument("--max-models", type=int, default=250, help="AlphaFold models to download at most (default 250)")
    ap.add_argument("--limit", type=int, help="only the first N driver rootHOGs (test)")
    a = ap.parse_args(argv)
    if not a.no_structures and not shutil.which("TMalign"):
        sys.exit("TMalign is not on the PATH (or use --no-structures)")
    cfg = config.load()
    conf = ((cfg.fig.get("fig3_literature") or {}).get("older") or {})
    excluded = {str(k): v for k, v in (conf.get("exclude_species") or {}).items()}
    from ete3 import Tree
    tree = Tree(str(cfg.run_file("species_tree_checked.nwk")), format=1)
    leaves = {x.name for x in tree.get_leaves()}
    clade = clade_of_leaves(tree)
    clade_size = Counter(clade.values())
    names = dict(pd.read_csv(cfg.run_file("node_names.tsv"), sep="\t", dtype=str).iloc[:, :2].values)

    # candidates and their driver rootHOGs
    lin = lit.lineage(cfg)
    ebin = lit.euk_bin_fn(lin)
    hp, ph, ri, mh, md, kf, sg = lit.load(cfg, ["unfiltered"])
    sgf = sg["unfiltered"]
    e = sgf.root_level.map(ebin)
    pb = lit.paper_bins(ph, ri, mh, set(sgf.index))
    cand = lit.older_candidates(ph, ri, kf, hp, sgf, e, pb)
    sym = dict(zip(hp.prot_id, hp.symbol))
    key_label = {}
    for _, r in cand[cand.source == "key"].iterrows():
        for h in r.driver_roothogs.split(";"):
            key_label.setdefault(h, r.label)
    cand["label"] = [r.label or key_label.get(r.driver_roothogs.split(";")[0]) or
                     (", ".join(r.driver_symbols.split(",")[:4]) + (f" +{r.n_driver - 4}" if r.n_driver > 4 else ""))
                     for _, r in cand.iterrows()]
    drivers = sorted({h for v in cand.driver_roothogs for h in v.split(";")})
    if a.limit:
        drivers = drivers[:a.limit]
    print(f"{len(cand):,} families dated older than Metazoa ({dict(Counter(cand.source))}); "
          f"{len(drivers):,} driver rootHOGs", flush=True)

    # members and their species
    web = Web(WEB_CACHE, a.offline, a.workers)
    sp_of, code_tax, sp_name = species_of_ids(web, leaves)
    want = {lit.strip_level(h): h for h in drivers}
    mem = read_members(cfg.path("roothogs_table"), set(want))
    mem["roothog"] = mem.roothog_id.map(want)
    mem["taxid"] = [sp_of(p) for p in mem.protein]
    mem["taxid"] = mem.taxid.where(mem.taxid.notna(), "animal")   # ids without a non-animal pattern: animals
    mem["clade"] = mem.taxid.map(lambda t: "Metazoa" if t == "animal" else clade[t])
    mem["excluded"] = mem.taxid.isin(excluded)
    print(f"{len(mem):,} members; non-animal: {int((mem.clade != 'Metazoa').sum()):,}; "
          f"in excluded proteomes: {int(mem.excluded.sum()):,}", flush=True)
    missing = set(want) - set(mem.roothog_id)
    if missing:
        sys.exit(f"{len(missing)} driver rootHOGs are not in {cfg.path('roothogs_table')}: another run? {sorted(missing)[:5]}")

    # human members of each rootHOG (the families' driver genes first); the rootHOG's OMAmer family (one per rootHOG)
    hum = sgf[sgf.root_hog.isin(drivers)]
    drv_of = defaultdict(list)
    for _, r in cand.iterrows():
        for g in r.driver_genes.split(","):
            if sgf.root_hog[g] in want.values() and g not in drv_of[sgf.root_hog[g]]:
                drv_of[sgf.root_hog[g]].append(g)
    human_of = {h: sorted(drv_of[h]) + sorted(set(d.index) - set(drv_of[h])) for h, d in hum.groupby("root_hog")}
    om = dict(zip(mem.protein, mem.omamer))
    fam_omamer = {h: Counter(om.get(g, "") for g in (drv_of[h] or human_of.get(h, [])) if om.get(g)) for h in drivers}

    # proteins whose domains are fetched
    sel = []
    for h, d in mem.groupby("roothog"):
        sel += [(h, g, "9606", "Metazoa") for g in human_of.get(h, [])[:MAX_HUMAN]]
        na = d[(d.clade != "Metazoa") & ~d.excluded]
        for c, dc in na.groupby("clade"):
            uni = c in lit.UNICELLULAR_HOLOZOA
            per = PER_SPECIES["uni" if uni else "other"]
            order = sorted(dc.taxid.unique())
            if not uni:
                order = order[:CLADE_CAP[c]]
            for t in order:
                sel += [(h, p, t, c) for p in sorted(dc.protein[dc.taxid == t])[:per]]
    sel = pd.DataFrame(sel, columns=["roothog", "protein", "taxid", "clade"]).drop_duplicates(["roothog", "protein"])
    ids = sorted(set(sel.protein))
    print(f"{len(ids):,} proteins to annotate ({int((sel.clade == 'Metazoa').sum()):,} human)", flush=True)

    # website entries (bulk, 100 per request), then domains
    info = {}
    todo = [i for i in ids if f"bulk:{i}" not in web.c]
    if todo and not web.offline:
        print(f"  website entries: {len(todo):,} ids", flush=True)
        chunks = [todo[i:i + 100] for i in range(0, len(todo), 100)]

        def bulk(ch):
            try:
                return ch, Web.request(f"{WEB}/api/protein/bulk_retrieve/", {"ids": ch})
            except Exception as exc:  # noqa: BLE001
                print(f"    bulk: {exc}", file=sys.stderr)
                return ch, None
        with cf.ThreadPoolExecutor(a.workers) as ex:
            for ch, res in ex.map(bulk, chunks):
                if res is None:
                    continue
                got = {x.get("query_id"): x.get("target") for x in res}
                for i in ch:
                    web.c[f"bulk:{i}"] = got.get(i)
        web.save()
    miss = [i for i in ids if not web.c.get(f"bulk:{i}")]
    if miss:   # not found by id: the website's own search by source id
        res = web.many([(f"xs:{i}", f"{WEB}/api/xref/?search={urllib.parse.quote(i)}") for i in miss], "id search")
        for i in miss:
            hits = [x for x in (res.get(f"xs:{i}") or []) if x.get("xref") == i and x.get("entry_nr")]
            if hits:
                web.c[f"bulk:{i}"] = {"entry_nr": hits[0]["entry_nr"], "canonicalid": i, "sequence_md5": "",
                                      "species": {"taxon_id": hits[0]["genome"]["taxon_id"]}}
    miss = [i for i in ids if not web.c.get(f"bulk:{i}")]
    if miss and not web.offline:   # still missing (some long ids): the genome's protein listing has them
        code_of = {t: c for c, t in code_tax.items()}
        by_code = defaultdict(set)
        for i in miss:
            if sp_of(i) in code_of and f"listed:{code_of[sp_of(i)]}" not in web.c:
                by_code[code_of[sp_of(i)]].add(i)
        for code, want_ids in sorted(by_code.items()):
            print(f"  genome listing {code}: {len(want_ids)} ids", flush=True)
            page = 1
            while want_ids:
                res = Web.request(f"{WEB}/api/genome/{code}/proteins/?per_page=5000&page={page}") or []
                for x in res:
                    if x.get("canonicalid") in want_ids:
                        web.c[f"bulk:{x['canonicalid']}"] = x
                        want_ids.discard(x["canonicalid"])
                if len(res) < 5000:
                    break
                page += 1
            web.c[f"listed:{code}"] = True
        web.save()
    for i in ids:
        t = web.c.get(f"bulk:{i}")
        if t:
            info[i] = {"entry": t.get("entry_nr"), "md5": t.get("sequence_md5", ""), "length": t.get("sequence_length"),
                       "web_taxid": str((t.get("species") or {}).get("taxon_id", ""))}
    print(f"  {len(info):,}/{len(ids):,} found on the website", flush=True)
    bad = [p for p in ids if p in info and sp_of(p) and info[p]["web_taxid"] and sp_of(p) != info[p]["web_taxid"]]
    if bad:
        print(f"  WARNING: {len(bad)} proteins whose website species differs from the id rule: {bad[:5]}", file=sys.stderr)

    def fetch_domains(prot_ids):
        items = [(f"dom:{info[p]['entry']}", f"{WEB}/api/protein/{info[p]['entry']}/domains/") for p in prot_ids if p in info]
        return web.many(items, "domains")
    hum_ids = sorted(set(sel.protein[sel.clade == "Metazoa"]))
    fetch_domains(hum_ids)
    dom = {p: cath(web.c.get(f"dom:{info[p]['entry']}")) for p in hum_ids if p in info}
    ref = {}   # the reference architecture: the most common domain set of the driver genes (else of the human members)
    for h in drivers:
        for genes in (drv_of[h], human_of.get(h, [])[:MAX_HUMAN]):
            c = Counter(s for s in (frozenset(d for d, _, _ in dom.get(g, [])) for g in genes) if s)
            if c:
                break
        ref[h] = max(c, key=lambda s: (c[s], len(s), sorted(s))) if c else frozenset()
    with_ref = {h for h, r in ref.items() if r}
    na_ids = sorted(set(sel.protein[(sel.clade != "Metazoa") & sel.roothog.isin(with_ref)]))
    fetch_domains(na_ids)
    for p in na_ids:
        if p in info:
            dom[p] = cath(web.c.get(f"dom:{info[p]['entry']}"))

    # per protein
    dname = {}
    rows = []
    for _, r in sel.iterrows():
        d = dom.get(r.protein)
        for did, nm, _ in d or []:
            if nm:
                dname.setdefault(did, nm)
        s = frozenset(x for x, _, _ in d or [])
        rf = ref.get(r.roothog, frozenset())
        if r.protein not in info or d is None:
            cls = "not annotated"
        elif not s:
            cls = "no domain"
        elif not rf:
            cls = "no reference"
        elif rf <= s:
            cls = "full"
        elif rf & s:
            cls = "partial"
        else:
            cls = "other"
        rows.append({"roothog": r.roothog, "protein": r.protein, "symbol": sym.get(r.protein, ""), "taxid": r.taxid,
                     "species": sp_name.get(r.taxid, ""), "clade": r.clade,
                     "entry": (info.get(r.protein) or {}).get("entry", ""), "md5": (info.get(r.protein) or {}).get("md5", ""),
                     "length": (info.get(r.protein) or {}).get("length", ""), "architecture": architecture(d or []),
                     "domains": ";".join(f"{x}:{'+'.join(f'{a}-{b}' for a, b in segs)}" for x, _, segs in d or []),
                     "architecture_class": cls})
    prot = pd.DataFrame(rows)

    # structures: a human member and up to 3 non-animal members with the full architecture, one per clade
    st_rows = []
    if not a.no_structures:
        budget = [a.max_models]
        cs = dict(zip(hum.root_hog, hum.root_quality.astype(float)))
        full = prot[prot.architecture_class == "full"]
        score = full.groupby("roothog").taxid.nunique()
        order = sorted(score.index, key=lambda h: (-score[h], -cs.get(h, 0)))
        xr = web.many([(f"xref:{info[p]['entry']}", f"{WEB}/api/protein/{info[p]['entry']}/xref/")
                       for p in sorted(set(full.protein) | set(prot.protein[prot.clade == "Metazoa"]))
                       if p in info], "cross-references")
        acc = {p: uniprot_acc(xr.get(f"xref:{info[p]['entry']}")) for p in prot.protein if p in info}
        prot["uniprot"] = prot.protein.map(lambda p: acc.get(p, ""))
        for h in order:
            hd = prot[(prot.roothog == h) & (prot.clade == "Metazoa") & (prot.uniprot != "")]
            rf = ref[h]
            hd = hd[hd.architecture.map(lambda x: rf <= frozenset(y.split("x")[0] for y in x.split()))]
            if hd.empty:
                continue
            hrow = hd.sort_values("length", key=lambda s: pd.to_numeric(s, errors="coerce"), ascending=False).iloc[0]
            cands = full[(full.roothog == h)].merge(prot[["roothog", "protein", "uniprot"]], on=["roothog", "protein"])
            cands = cands[cands.uniprot != ""].copy()
            # members whose model is already here first (the downloads are capped), then by id
            cands["cached"] = cands.uniprot.map(lambda u: bool(model_path(web, u) and model_path(web, u).exists()))
            picks = []
            for c, _ in lit.OUTGROUPS:
                dc = cands[cands.clade == c].sort_values(["cached", "protein"], ascending=[False, True])
                if len(dc):
                    picks.append(dc.iloc[0])
                if len(picks) == 3:
                    break
            if not picks:
                continue
            ma, why_a = alphafold_model(web, hrow.uniprot, budget)
            for pk in picks:
                mb, why_b = alphafold_model(web, pk.uniprot, budget)
                if ma is None or mb is None:
                    st_rows.append({"roothog": h, "human": hrow.protein, "human_symbol": hrow.symbol,
                                    "human_uniprot": hrow.uniprot, "other": pk.protein, "other_species": pk.species,
                                    "other_clade": pk.clade, "other_uniprot": pk.uniprot,
                                    "note": f"human: {why_a}" if ma is None else why_b})
                    continue
                key = f"tm:{ma.name}|{mb.name}|{PLDDT_MIN}"   # TMalign results are cached with the website answers
                if key not in web.c:
                    web.c[key] = tmalign(ma, mb)
                res = web.c[key]
                st_rows.append({"roothog": h, "human": hrow.protein, "human_symbol": hrow.symbol,
                                "human_uniprot": hrow.uniprot, "other": pk.protein, "other_species": pk.species,
                                "other_clade": pk.clade, "other_uniprot": pk.uniprot, "model_human": ma.name,
                                "model_other": mb.name, "residues_human": res["len_a"], "residues_other": res["len_b"],
                                "tm_human": res["tm_a"], "tm_other": res["tm_b"], "tm_score": res["tm"],
                                "rmsd": res["rmsd"], "aligned": res["aligned"], "note": ""})
            web.save()
        print(f"  structures: {len(st_rows)} pairs, {a.max_models - budget[0]} models downloaded", flush=True)
    else:
        prot["uniprot"] = ""
    st = pd.DataFrame(st_rows)

    # per rootHOG
    rr = []
    q = hum.drop_duplicates("root_hog").set_index("root_hog")
    for h in drivers:
        d = mem[mem.roothog == h]
        na = d[(d.clade != "Metazoa") & ~d.excluded]
        p = prot[(prot.roothog == h) & (prot.clade != "Metazoa")]
        row = {"roothog": h, "roothog_id": lit.strip_level(h), "root_level": q.root_level.get(h, ""),
               "root_level_name": names.get(q.root_level.get(h, ""), q.root_level.get(h, "")),
               "completeness": float(q.root_quality.get(h, "nan")), "n_species": int(q.root_n_species.get(h, 0)),
               "n_members": int(q.root_n_members.get(h, 0)), "n_human": len(human_of.get(h, [])),
               "driver_genes": ",".join(drv_of[h]), "driver_symbols": ",".join((sym.get(g) or g) for g in drv_of[h]),
               "families": ";".join(cand.family_key[cand.driver_roothogs.str.split(";").map(lambda v: h in v)]),
               "human_symbols": ",".join(sorted((sym.get(g) or g) for g in human_of.get(h, []))),
               "oma_family": ";".join(f for f, _ in fam_omamer[h].most_common(3)),
               "excluded_members": int(d.excluded.sum())}
        for c, _ in lit.OUTGROUPS:
            row[f"sp_{c}"] = int(na[na.clade == c].taxid.nunique())
            row[f"genes_{c}"] = int((na.clade == c).sum())
            row[f"size_{c}"] = clade_size[c]
        row["na_species"] = int(na.taxid.nunique())
        row["reference_architecture"] = " ".join(sorted(ref.get(h, [])))
        row["reference_names"] = "; ".join(dname.get(x, x) for x in sorted(ref.get(h, [])))
        ann = p[~p.architecture_class.isin(["not annotated", "no reference"])]
        row["na_species_annotated"] = int(ann.taxid.nunique())
        row["na_species_full"] = int(ann[ann.architecture_class == "full"].taxid.nunique())
        row["na_species_partial"] = int(ann[ann.architecture_class.isin(["full", "partial"])].taxid.nunique())
        best = p[p.architecture_class == "full"]
        if best.empty:
            best = p[p.architecture_class == "partial"]
        if len(best):
            b = best.assign(o=best.clade.map([c for c, _ in lit.OUTGROUPS].index)).sort_values(["o", "protein"]).iloc[0]
            row.update({"best_other": b.protein, "best_other_species": b.species, "best_other_clade": b.clade,
                        "best_other_architecture": b.architecture, "best_other_class": b.architecture_class})
        s = st[(st.roothog == h) & st.tm_score.notna()] if len(st) and "tm_score" in st else pd.DataFrame()
        if len(s):
            t = s.sort_values("tm_score", ascending=False).iloc[0]
            row.update({"tm_score": t.tm_score, "tm_pair": f"{t.human_symbol} ({t.human_uniprot}) vs "
                                                          f"{t.other_species} ({t.other_uniprot})",
                        "tm_pairs": len(s), "tm_pairs_above_05": int((s.tm_score >= 0.5).sum())})
        rr.append(row)
    sup = pd.DataFrame(rr)

    OUT.mkdir(parents=True, exist_ok=True)
    cand.to_csv(OUT / "candidates.tsv", sep="\t", index=False)
    sup.to_csv(OUT / "roothog_support.tsv", sep="\t", index=False)
    prot.to_csv(OUT / "proteins.tsv.gz", sep="\t", index=False)
    st.to_csv(OUT / "structures.tsv", sep="\t", index=False)
    pd.DataFrame(sorted(dname.items()), columns=["cath", "name"]).to_csv(OUT / "cath_names.tsv", sep="\t", index=False)
    web.save()
    print(f"written: {OUT}/ (candidates, roothog_support, proteins, structures, cath_names)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
