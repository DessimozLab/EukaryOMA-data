"""Display names and ranks for tree nodes (NCBI taxids or custom clade names).

Name lookup order: config `node_labels` -> names tables (data/intermediate/<tag>/node_names.tsv
written on the cluster, data/cache/taxonomy_names.tsv) -> local ete3 NCBI taxonomy -> the
raw label with '_' shown as ' '. Names found with ete3 are added to the cache table, so the
same names are used on every machine once cached.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import pandas as pd

from .config import CACHE_DIR

NAMES_CACHE = CACHE_DIR / "taxonomy_names.tsv"
RANKS = ["species", "genus", "family", "order", "class", "phylum", "kingdom"]

_ncbi = {}

# The publication copy of the figures ships ete3's NCBI database restricted to the taxa the figures use
# (a build on the full database with EUKFIG_TAXONOMY_RECORD=<dir> records them).


class _Recorder:
    """Wraps NCBITaxa and records what the build asks for, to write the snapshot (EUKFIG_TAXONOMY_RECORD)."""

    def __init__(self, db, folder: Path):
        import atexit
        self.db, self.folder = db, Path(folder)
        self.lineages, self.nodes, self.names = {}, set(), {}
        atexit.register(self.flush)

    def get_lineage(self, taxid):
        lin = self.db.get_lineage(taxid)
        self.lineages[int(taxid)] = lin
        self.nodes.update(lin)
        return lin

    def get_rank(self, taxids):
        taxids = list(taxids)
        self.nodes.update(int(t) for t in taxids)
        return self.db.get_rank(taxids)

    def get_taxid_translator(self, taxids):
        taxids = list(taxids)
        self.nodes.update(int(t) for t in taxids)
        return self.db.get_taxid_translator(taxids)

    def get_name_translator(self, names):
        out = self.db.get_name_translator(list(names))
        for n in names:
            self.names[n] = out.get(n, [])
            self.nodes.update(out.get(n, []))
        return out

    def flush(self):
        """Append this process's records (the export merges and completes them with ranks and names)."""
        import os
        self.folder.mkdir(parents=True, exist_ok=True)
        with open(self.folder / f"record_{os.getpid()}.tsv", "a") as fh:
            for t, lin in self.lineages.items():
                fh.write(f"lineage\t{t}\t{';'.join(map(str, lin))}\n")
            for t in self.nodes:
                fh.write(f"node\t{t}\t\n")
            for n, ts in self.names.items():
                fh.write(f"name\t{n}\t{';'.join(map(str, ts))}\n")


def ncbi(dbfile: str | Path | None = None):
    """ete3 NCBITaxa on the configured database (None if ete3 or the database is missing). With
    EUKFIG_TAXONOMY_RECORD=<dir>, the taxa asked for are recorded there."""
    import os
    key = str(dbfile or "")
    warnings.filterwarnings("ignore", message=r"taxid \d+ was translated into")  # merged NCBI taxids
    if key not in _ncbi:
        have_db = bool(dbfile) and Path(dbfile).expanduser().exists()
        try:
            from ete3 import NCBITaxa
            if have_db:
                _ncbi[key] = NCBITaxa(dbfile=str(Path(dbfile).expanduser()))
                if os.environ.get("EUKFIG_TAXONOMY_RECORD"):
                    _ncbi[key] = _Recorder(_ncbi[key], os.environ["EUKFIG_TAXONOMY_RECORD"])
            elif dbfile:
                warnings.warn(f"NCBI taxonomy database {dbfile} not found; using ete3 default")
                _ncbi[key] = NCBITaxa()
            else:
                _ncbi[key] = NCBITaxa()
        except Exception as exc:  # no ete3 / no db: names fall back to raw labels
            warnings.warn(f"ete3 NCBI taxonomy unavailable ({exc}); raw labels will be shown")
            _ncbi[key] = None
    return _ncbi[key]


def _is_taxid(label) -> bool:
    return str(label).isdigit()


class Names:
    def __init__(self, cfg=None, tables=(), dbfile=None, overrides=None, use_ete=True):
        self.overrides = dict(overrides or {})
        self.dbfile = dbfile
        if cfg is not None:
            self.overrides.update({str(k): v for k, v in (cfg.fig.get("node_labels") or {}).items()})
            self.dbfile = dbfile or cfg.path("ncbi_taxonomy_db", required=False)
            tables = list(tables) + [cfg.run_file("node_names.tsv")]
        self.use_ete = use_ete
        self.table: dict[str, str] = {}
        self.rank: dict[str, str] = {}
        for t in list(tables) + [NAMES_CACHE]:
            t = Path(t)
            if t.exists():
                df = pd.read_csv(t, sep="\t", dtype=str).fillna("")
                for _, r in df.iterrows():
                    self.table.setdefault(r["node"], r["name"])
                    if r.get("rank"):
                        self.rank.setdefault(r["node"], r["rank"])
        self._new: dict[str, tuple[str, str]] = {}

    def _lookup(self, labels):
        missing = [int(x) for x in labels if _is_taxid(x) and x not in self.table]
        if not missing or not self.use_ete:
            return
        db = ncbi(self.dbfile)
        if db is None:
            return
        tr = db.get_taxid_translator(missing)
        rk = db.get_rank(list(tr))
        for t, n in tr.items():
            self.table[str(t)] = n
            self.rank[str(t)] = rk.get(t, "")
            self._new[str(t)] = (n, rk.get(t, ""))

    def name(self, label) -> str:
        label = str(label)
        if label in self.overrides:
            return self.overrides[label]
        if label not in self.table:
            self._lookup([label])
        if label in self.table:
            return self.table[label]
        return label.replace("_", " ")

    def names(self, labels) -> dict:
        labels = [str(x) for x in labels]
        self._lookup([x for x in labels if x not in self.overrides])
        return {x: self.name(x) for x in labels}

    def save_cache(self) -> None:
        if not self._new:
            return
        NAMES_CACHE.parent.mkdir(parents=True, exist_ok=True)
        old = pd.read_csv(NAMES_CACHE, sep="\t", dtype=str) if NAMES_CACHE.exists() else pd.DataFrame(columns=["node", "name", "rank"])
        new = pd.DataFrame([(k, n, r) for k, (n, r) in self._new.items()], columns=["node", "name", "rank"])
        pd.concat([old, new]).drop_duplicates("node", keep="first").sort_values("node").to_csv(NAMES_CACHE, sep="\t", index=False)
        self._new = {}


def lineages(taxids, dbfile=None) -> dict[int, list[int]]:
    """NCBI lineage (root -> taxon) per taxid; taxids unknown to the local database are omitted."""
    db = ncbi(dbfile)
    out = {}
    if db is None:
        return out
    for t in sorted({int(x) for x in taxids}):
        try:
            out[t] = db.get_lineage(t)
        except ValueError:
            pass
    return out


def rank_table(taxids, dbfile=None, ranks=RANKS) -> pd.DataFrame:
    """One row per taxid with the scientific name at each rank ('' if the lineage has no
    such rank, NaN for every rank if the taxid is unknown to the local NCBI database)."""
    db = ncbi(dbfile)
    taxids = sorted({int(x) for x in taxids})
    lin = lineages(taxids, dbfile)
    allnodes = sorted({n for v in lin.values() for n in v})
    rank_of = db.get_rank(allnodes) if db is not None and allnodes else {}
    name_of = db.get_taxid_translator(allnodes) if db is not None and allnodes else {}
    rows = []
    for t in taxids:
        row = {"taxid": t}
        if t in lin:
            by_rank = {rank_of.get(n): name_of.get(n, "") for n in lin[t]}
            row.update({r: by_rank.get(r, "") for r in ranks})
            row["source"] = "ncbi_local"
        else:
            row.update({r: None for r in ranks})
            row["source"] = "missing"
        rows.append(row)
    return pd.DataFrame(rows, columns=["taxid", *ranks, "source"])
