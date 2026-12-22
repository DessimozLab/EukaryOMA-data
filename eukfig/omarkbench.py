"""OMArk with EukaryOMA as the reference database (Fig 5): the tables of the OMArk benchmark.

The benchmark (the analysis kit, omark_eukaryoma/; tables of analyze_benchmark.py and collect.py) scored
838 protist proteomes with BUSCO and with OMArk on two omamer databases; `python run.py stage --only fig5` copies its
tables into figure_sources/omark/data/. Methods (columns <method>.<metric> of per_species.tsv):

  busco_odb10_best, busco_odb12_2_best   BUSCO 5.8.2 with OrthoDB 10 / BUSCO 6.1.0 with OrthoDB 12.2, protein mode, the
                                         most specific dataset of the species' lineage (else eukaryota)
  omark_oma, omark_euk                   OMArk 0.5.0 with the OMA database FastOMA used (All.May2026, 2,983 species) /
                                         with the EukaryOMA database (the website's HOGs, All.Nov2026, 1,328 species),
                                         at the clade OMArk chose from the placements (automatic mode)
  <the same>_eukaryota                   the control at the same depth: BUSCO eukaryota_<odb>, OMArk on the same
                                         placements forced to the Eukaryota level (-r domain; EukaryOMA: its root)

Metrics: complete (BUSCO: complete markers, fragments not included; OMArk: single + duplicated conserved HOGs, % of the
markers), n_markers, unknown (OMArk: % of the proteins without a family, i.e. not placed in any HOG).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import style
from .config import CACHE_DIR, REPO

DATA = REPO / "figure_sources/omark" / "data"

# NCBI clades of the kit's make_panel.py: protists = outside these
NON_PROTIST = {33208: "Metazoa", 4751: "Fungi", 3193: "Embryophyta"}
# protist groups: NCBI clade name -> group (checked in this order; make_panel.py GROUP_NAMES)
GROUP_NAMES = [
    ("Alveolata", "Alveolata"), ("Stramenopiles", "Stramenopiles"), ("Rhizaria", "Rhizaria"),
    ("Haptista", "Haptista"), ("Cryptophyceae", "Cryptista"), ("Rhodophyta", "Rhodophyta"),
    ("Rhodelphea", "Rhodelphea"), ("Glaucocystophyceae", "Glaucophyta"), ("Chlorophyta", "Chlorophyta"),
    ("Prasinodermophyta", "Prasinodermophyta"), ("Streptophyta", "Streptophyte algae"),
    ("Discoba", "Discoba"), ("Metamonada", "Metamonada"), ("Amoebozoa", "Amoebozoa"),
    ("Choanoflagellata", "Holozoa (protists)"), ("Ichthyosporea", "Holozoa (protists)"),
    ("Filasterea", "Holozoa (protists)"),
    ("Opisthokonta incertae sedis", "Holozoa (protists)"),
    ("Rotosphaerida", "Holomycota (protists)"), ("Aphelida", "Holomycota (protists)"),
]

# method -> (label, colour); BUSCO in greys so that the OMA / EukaryOMA contrast (Fig 2 colours) stands out. Names in the
# paper: OMArk-OMADB (OMArk on the OMA database) and OMArk-EukDB (OMArk on the EukaryOMA database)
METHODS = {
    "busco_odb10_best": ("BUSCO odb10", "#b0aea6"),
    "busco_odb12_2_best": ("BUSCO odb12.2", style.INK_2),
    "omark_oma": ("OMArk-OMADB", style.OMA),
    "omark_euk": ("OMArk-EukDB", style.EUKARYOMA),
    "busco_odb10_eukaryota": ("BUSCO odb10", "#b0aea6"),
    "busco_odb12_2_eukaryota": ("BUSCO odb12.2", style.INK_2),
    "omark_oma_eukaryota": ("OMArk-OMADB", style.OMA),
    "omark_euk_eukaryota": ("OMArk-EukDB", style.EUKARYOMA),
}
AS_USED = ["busco_odb10_best", "busco_odb12_2_best", "omark_oma", "omark_euk"]
AT_EUKARYOTA = ["busco_odb10_eukaryota", "busco_odb12_2_eukaryota", "omark_oma_eukaryota", "omark_euk_eukaryota"]
OMA_METHODS = ("omark_oma", "omark_oma_eukaryota")
METRICS = ["n_markers", "complete", "single", "duplicated", "fragmented", "missing", "unknown", "consistent",
           "inconsistent", "contaminant"]
ROOT_CLADES = {"Eukaryota", "internal_0", "LUCA"}   # OMArk's clade at (or above) the eukaryote root

# protist groups in the scatter plots: colour + marker (colour alone fails the CVD check for 5 groups)
GROUP_STYLE = {
    "Stramenopiles": (style.ORANGE, "o"),
    "Alveolata": (style.VIOLET, "s"),
    "Chlorophyta": (style.AQUA, "D"),
    "Holozoa (protists)": (style.MAGENTA, "^"),
    "Haptista": (style.YELLOW, "v"),
}
OTHER_STYLE = ("#b0aea6", "o")

# "beyond OMA": EukaryOMA markers found, by where OMA places their proteins (collect.py oma_status)
OMA_STATUS = {
    "no_oma_family": ("no OMA family", style.EUKARYOMA),
    "oma_not_marker": ("in OMA, not an OMArk-OMADB marker", "#9ec5f4"),
    "oma_marker": ("also an OMArk-OMADB marker", style.OMA),
}
BEYOND_COLS = ["euk_markers", "euk_found", "no_oma_family", "oma_not_marker", "oma_marker", "robust_found",
               "robust_no_oma_family", "robust_oma_not_marker", "robust_oma_marker", "origin_OMA", "origin_linclust",
               "origin_unknown", "origin_linclust_no_oma_family", "origin_linclust_oma_not_marker",
               "origin_linclust_oma_marker", "oma_markers", "oma_found"]


def group_style(group: str):
    return GROUP_STYLE.get(group, OTHER_STYLE)


def is_specific(method: str, clade) -> bool:
    """The markers come from a clade below the eukaryote root (BUSCO: a dataset other than eukaryota_<odb>)."""
    if not isinstance(clade, str) or not clade:
        return False
    if method.startswith("busco"):
        return not clade.startswith("eukaryota_")
    return clade not in ROOT_CLADES and clade[:3] not in ("p__", "c__", "o__", "f__", "g__", "s__", "d__")


# ---- protist groups of NCBI taxids (OMA's genomes) --------------------------------------------------------
def protist_group(lineage: list[int], group_taxids: list[tuple[int, str]]) -> str | None:
    """make_panel.py's rule: None outside eukaryotes or inside Metazoa / Fungi / Embryophyta; else the first group
    whose clade is in the lineage, else 'Other lineages'."""
    if 2759 not in lineage or any(t in lineage for t in NON_PROTIST):
        return None
    return next((g for t, g in group_taxids if t in lineage), "Other lineages")


def oma_protists(dbfile=None) -> pd.DataFrame:
    """The protist genomes of the OMA release cached for Fig 4 (data/cache/oma_taxonomy.tsv: the OMA database FastOMA
    used, All.May2026), with their protist group. OMA's pseudo-taxids (negative) take their nearest NCBI ancestor in
    OMA's taxonomy path."""
    from .taxonomy import ncbi
    db = ncbi(dbfile)
    if db is None:
        raise RuntimeError("ete3 NCBI taxonomy needed (paths.yaml ncbi_taxonomy_db)")
    tax = pd.read_csv(CACHE_DIR / "oma_taxonomy.tsv", sep="\t", dtype=str)
    tr = db.get_name_translator([n for n, _ in GROUP_NAMES])
    group_taxids = [(tr[n][0], g) for n, g in GROUP_NAMES if n in tr]
    rows = []
    for r in tax.itertuples(index=False):
        path = [int(x) for x in str(r.path).split(",") if x.lstrip("-").isdigit()]
        lin, used = None, None
        for t in reversed(path):   # the genome's own taxid first, then its ancestors in OMA's taxonomy
            if t <= 0:
                continue
            try:
                lin, used = db.get_lineage(t), t
                break
            except ValueError:
                continue
        g = protist_group(lin or [], group_taxids)
        if g:
            rows.append({"code": r.code, "name": r.name, "taxon_id": r.taxon_id, "ncbi_taxid": used, "group": g,
                         "oma_release": r.oma_release})
    return pd.DataFrame(rows)


# ---- the benchmark tables ---------------------------------------------------------------------------------
def load(data: Path = DATA) -> pd.DataFrame:
    """One row per proteome (all sets): per_species.tsv plus the scored protein count (proteome_stats.tsv; the panel's
    n_proteins was counted on another copy of the files), the reference membership, the beyond-OMA counts and
    `same_as`: the proteome with the same content statistics in another collection (EUK3_ / LUK_ / MICH_), if any."""
    b = data / "benchmark"
    ps = pd.read_csv(b / "per_species.tsv", sep="\t")
    st = pd.read_csv(data / "cluster_results" / "proteome_stats.tsv", sep="\t")
    ps = ps.merge(st[["name", "proteins", "median_length", "n50_length", "start_met"]], on="name", how="left")
    rm = pd.read_csv(data / "cluster_results" / "reference_membership.tsv", sep="\t")
    keep = ["name", "in_oma", "genus_in_oma", "in_euk", "genus_in_euk"]
    ps = ps.merge(rm[keep], on="name", how="left")
    bo = pd.read_csv(b / "beyond_oma_species.tsv", sep="\t")
    ps = ps.merge(bo[["name"] + BEYOND_COLS], on="name", how="left")
    fp = ps[["proteins", "median_length", "n50_length", "start_met"]].astype(str).agg("|".join, axis=1)
    first = {}
    same = []
    for n, f, sp in zip(ps.name, fp, ps.species):
        key = (sp, f)
        same.append(first.get(key, ""))
        first.setdefault(key, n)
    ps["same_as"] = same
    ps["oma_outside_eukaryota"] = ps.oma_domain.fillna("") != "Eukaryota"
    ps["euk_at_root"] = ps.euk_at_root.fillna(0).astype(int)
    return ps


def mask_oma(ps: pd.DataFrame) -> pd.DataFrame:
    """OMArk-OMA's completeness and markers left out where OMArk-OMA judged the proteome outside eukaryotes (the
    share of proteins without a family is kept: it does not depend on the clade)."""
    out = ps.copy()
    bad = out.oma_outside_eukaryota
    for m in OMA_METHODS:
        for k in METRICS:
            if k != "unknown" and f"{m}.{k}" in out:
                out.loc[bad, f"{m}.{k}"] = np.nan
    return out


def per_species(ps: pd.DataFrame, exclude_oma: bool = True) -> pd.DataFrame:
    """One row per species: the median of its proteomes for every metric (after `mask_oma`), the clade of its first
    proteome (the proteomes of a held-out species always got the same clades), the flags, the proteome count; the
    beyond-OMA counts are the mean of its proteomes."""
    d = mask_oma(ps) if exclude_oma else ps.copy()
    num = [c for c in d.columns if "." in c and not c.endswith((".clade", ".clade_species"))]
    first = [c for c in d.columns if c.endswith((".clade", ".clade_species"))] + [
        "group", "subgroup", "set", "closest_clade", "closest_rank", "in_oma", "genus_in_oma", "in_euk", "genus_in_euk"]
    g = d.groupby("species", sort=False)
    out = g[num].median()
    out = out.join(g[first].first())
    out = out.join(g[BEYOND_COLS].mean())
    out["proteomes"] = g.size()
    out["distinct_proteomes"] = g.same_as.apply(lambda s: int((s == "").sum()))
    out["names"] = g.name.apply(lambda s: ",".join(s))
    out["oma_outside_eukaryota"] = g.oma_outside_eukaryota.all()
    out["oma_domain"] = g.oma_domain.first()
    out["euk_at_root"] = g.euk_at_root.max()
    out["proteins"] = g.proteins.median()
    return out.reset_index()


def units(ps: pd.DataFrame, species: bool, exclude_oma: bool = True) -> pd.DataFrame:
    """The points of the figure: species (median of their proteomes) or proteomes."""
    if species:
        return per_species(ps, exclude_oma)
    d = mask_oma(ps) if exclude_oma else ps.copy()
    d["proteomes"] = 1
    return d


def root_detection(data: Path = DATA) -> pd.DataFrame:
    """The kit's redo of OMArk-EukaryOMA's clade detection for the held-out proteomes (omark_detection.py;
    benchmark/root_detection/heldout.tsv): per proteome, the best candidate below the root and OMArk's two tests
    (A: HOGs hit above the bar; B: score above the bar). The excluded proteomes are left out (the kit's row for
    Amoebidium has one field too many, 2026-11-25)."""
    import csv
    f = data / "benchmark" / "root_detection" / "heldout.tsv"
    if not f.exists():
        return pd.DataFrame()
    with open(f) as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    head = rows[0]
    t = pd.DataFrame([(r + [""] * len(head))[:len(head)] for r in rows[1:]], columns=head)
    ex = data / "benchmark" / "excluded.tsv"
    if ex.exists():
        t = t[~t.name.isin(pd.read_csv(ex, sep="\t").name)]
    return t.reset_index(drop=True)


# ---- single proteomes in detail (Figure 5, example panel) ------------------------------------------------------
# The kit's tables of every marker (markers.tsv.gz) and of every EukaryOMA marker found with the OMA placement of its
# proteins (links.tsv.gz) cover all proteomes; data/examples/<name>/ keeps only the rows of the example proteomes.
# OMArk's per-protein classes (<name>.ump of the runs omark/oma and omark/euk) are used when present in
# data/examples/<name>/omark_oma/ and omark_euk/: they give the full cross-tabulation of the proteins between the two
# databases; without them only the net change of the unknown proteins is known (a lower bound, see example_numbers).
EXAMPLES_DIR = DATA / "examples"
EXAMPLE_TABLES = ("runs.tsv", "scores.tsv", "markers.tsv.gz", "links.tsv.gz")
UMP_CLASS = {"Consistent": "consistent", "Inconsistent": "inconsistent", "Contamination": "contaminant",
             "Unknown": "unknown"}
PROTEIN_CLASSES = ["consistent", "inconsistent", "contaminant", "unknown"]

# OMArk's own colours (DessimozLab/OMArk, src/omark/graphics.py, commit de45a33 of 2025-12-02; the same values in
# utils/plot_all_results.py, which draws Unknown in #000000 instead of #36454f) -> toned-down versions used in the
# example panel: HLS saturation x 0.75 and lightness 15% of the way to 0.80 (consistent +10%, inconsistent -5%, so
# that the two stay apart for deuteranopes; duplicated: saturation only; unknown: x 0.7, 40%, which keeps it apart from inconsistent).
# python -m eukfig.palette_check: adjacent pairs pass CVD separation and the normal-vision floor (worst
# consistent-inconsistent dE 12.9 deutan; inconsistent-unknown 12.7 deutan, 15.7 normal).
OMARK_ORIGINAL = {"single": "#46bea1", "duplicated": "#cfee8e", "missing": "#ed1c5a", "consistent": "#3db7e9",
                  "inconsistent": "#8a5df1", "contaminant": "#e69f00", "unknown": "#36454f"}
OMARK_TONED = {"single": "#64b6a2", "duplicated": "#cbe29a", "missing": "#d74872", "consistent": "#69b9d9",
               "inconsistent": "#9676e0", "contaminant": "#dfa521", "unknown": "#6a7d89"}
# The marker-link column of the example (found markers, split by the link to the other database) uses shades of the
# single colour (found) and the toned missing; the markers without a protein in OMA keep EukaryOMA's green.
MARKER_LINK = {"shared": "#3f8a78", "not_shared": "#a9d6cb", "no_oma_family": style.EUKARYOMA,
               "missing": OMARK_TONED["missing"]}


def stage_examples(names, results_dir: Path, dest: Path = EXAMPLES_DIR) -> pd.DataFrame:
    """Copy the rows of the proteomes `names` from the kit's results/ tables (runs, scores, markers, links) into
    dest/<name>/; one pass over each table. Returns a manifest (file, source, rows, md5)."""
    import gzip
    import hashlib
    names = set(names)
    rows = []
    for t in EXAMPLE_TABLES:
        src = Path(results_dir) / t
        op = gzip.open if t.endswith(".gz") else open
        outs = {}
        with op(src, "rt") as fh:
            head = fh.readline()
            for line in fh:
                n = line.split("\t", 1)[0]
                if n in names:
                    outs.setdefault(n, []).append(line)
        for n in sorted(names):
            d = Path(dest) / n
            d.mkdir(parents=True, exist_ok=True)
            f = d / t
            with op(f, "wt") as fh:
                fh.write(head)
                fh.writelines(outs.get(n, []))
            rows.append({"file": str(f.relative_to(REPO)), "source": str(src), "rows": len(outs.get(n, [])),
                         "md5": hashlib.md5(f.read_bytes()).hexdigest()})
    return pd.DataFrame(rows)


def read_ump(path: Path) -> pd.Series:
    """OMArk's .ump: '>Class_Subclass' sections with one protein per line -> protein -> class (consistent,
    inconsistent, contaminant, unknown; the full / partial / fragment hits pooled)."""
    import gzip
    out, cur = {}, None
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = UMP_CLASS.get(line[1:].split("_")[0])
            elif line and cur:
                out[line] = cur
    return pd.Series(out, dtype=str)


def load_example(name: str, dest: Path = EXAMPLES_DIR) -> dict:
    d = Path(dest) / name
    ex = {"name": name}
    for t in EXAMPLE_TABLES:
        ex[t.split(".")[0]] = pd.read_csv(d / t, sep="\t", dtype=str, keep_default_na=False)
    for lab in ("oma", "euk"):
        f = next((g for g in (d / f"omark_{lab}" / f"{name}.ump.gz", d / f"omark_{lab}" / f"{name}.ump") if g.exists()),
                 None)
        ex[f"ump_{lab}"] = read_ump(f) if f is not None else None
    return ex


def _prots(col) -> set:
    return {p for s in col for p in str(s).split(";") if p}


def example_numbers(ex: dict) -> dict:
    """The numbers of the example panel for one proteome.

    busco / omark: per method the dataset or clade, the markers, and the counts single / duplicated / fragmented /
    missing (OMArk: duplicated = unexpected + expected, OMArk's D and E).
    proteins: per OMArk database the % of the proteome consistent / inconsistent / contaminant / unknown (OMArk).
    link (markers of the two OMArk runs linked through the query's proteins; the two marker sets are HOGs of different
    databases, so a marker of one has no counterpart in the other except through the proteins):
      OMADB: found and sharing a protein with a found EukDB marker / found, sharing none / missing;
      EukDB (links.tsv oma_status): found, a protein supports a found OMADB marker / found, proteins in an OMA family
      that is not an OMADB marker / found, no protein placed in OMA (unknown to OMArk-OMADB) / missing.
      A missing marker has no protein, so it cannot be followed into the other database.
    flow: OMADB class -> EukDB class of every protein (% of the proteome) when both .ump files are present; else
      None and `unknown_to_placed_min` = unknown(OMADB) - unknown(EukDB), the least share of the proteome that
      OMArk-OMADB leaves unknown and OMArk-EukDB places (same proteins in both runs)."""
    runs, sc, mk, lk = ex["runs"], ex["scores"], ex["markers"], ex["links"]
    val = {(r.method, r.metric): float(r.value) for r in sc.itertuples() if r.value != ""}
    out = {"name": ex["name"], "busco": {}, "omark": {}}
    for series in ("odb10", "odb12.2"):
        ms = [m for m in runs.method if m.startswith("busco:") and m.endswith(series)]
        best = next((m for m in ms if not m.startswith("busco:eukaryota_")), ms[0] if ms else None)
        if best is None:
            continue
        st = mk[mk.method == best].status.value_counts()
        out["busco"][series] = dict(method=best, clade=best.split(":")[1], n=int(st.sum()), S=int(st.get("S", 0)),
                                    D=int(st.get("D", 0)), F=int(st.get("F", 0)), M=int(st.get("M", 0)))
    for lab in ("oma", "euk"):
        m = f"omark:{lab}"
        r = runs[runs.method == m].iloc[0]
        st = mk[mk.method == m].status.value_counts()
        out["omark"][lab] = dict(clade=r.clade_name, clade_species=int(float(r.clade_species)),
                                 n=int(st.sum()), S=int(st.get("S", 0)), D=int(st.get("D", 0)) + int(st.get("E", 0)),
                                 F=0, M=int(st.get("M", 0)), proteins=int(val[(m, "proteins")]),
                                 **{c: val[(m, c)] for c in PROTEIN_CLASSES})
    om, em = mk[mk.method == "omark:oma"], mk[mk.method == "omark:euk"]
    om_f, em_f = om[om.status != "M"], em[em.status != "M"]
    pe = _prots(em_f.proteins)
    shared = int(sum(bool(set(str(p).split(";")) & pe) for p in om_f.proteins))
    lst = lk.oma_status.value_counts()
    out["link"] = {
        "oma": {"found_shared": shared, "found_other": len(om_f) - shared, "missing": int((om.status == "M").sum())},
        "euk": {"oma_marker": int(lst.get("oma_marker", 0)), "oma_not_marker": int(lst.get("oma_not_marker", 0)),
                "no_oma_family": int(lst.get("no_oma_family", 0)), "missing": int((em.status == "M").sum())},
    }
    assert sum(out["link"]["euk"].values()) - out["link"]["euk"]["missing"] == len(em_f), "links.tsv vs markers.tsv"
    out["unknown_to_placed_min"] = out["omark"]["oma"]["unknown"] - out["omark"]["euk"]["unknown"]
    out["flow"] = None
    if ex.get("ump_oma") is not None and ex.get("ump_euk") is not None:
        j = pd.concat([ex["ump_oma"].rename("oma"), ex["ump_euk"].rename("euk")], axis=1).dropna()
        ct = pd.crosstab(j.oma, j.euk).reindex(index=PROTEIN_CLASSES, columns=PROTEIN_CLASSES, fill_value=0)
        out["flow"] = ct / len(j) * 100
        out["flow_proteins"] = len(j)
    return out


def wilcoxon(x, y):
    try:
        from scipy.stats import wilcoxon as w
        ok = ~(np.isnan(x) | np.isnan(y))
        return float(w(np.asarray(x)[ok], np.asarray(y)[ok]).pvalue)
    except Exception:
        return float("nan")


def spearman(x, y):
    s = pd.DataFrame({"x": x, "y": y}).dropna()
    return float(s.x.rank().corr(s.y.rank())) if len(s) > 4 else float("nan")


def pfmt(p: float) -> str:
    if p != p:
        return "p = n/a"
    if p < 1e-4:
        e = int(np.floor(np.log10(p)))
        return f"p = {p / 10 ** e:.0f}e{e}"
    return f"p = {p:.2g}"
