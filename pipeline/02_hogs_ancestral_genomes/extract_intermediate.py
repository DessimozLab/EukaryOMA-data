#!/usr/bin/env python
"""Heavy step: load one orthoXML of a FastOMA run with pyham and write the small tables the
figures need. Run it where the run lives (cluster), one orthoXML filter per job.

    python pipeline/02_hogs_ancestral_genomes/extract_intermediate.py --filt unfiltered
    python pipeline/02_hogs_ancestral_genomes/extract_intermediate.py --filt 0.3
    python pipeline/02_hogs_ancestral_genomes/extract_intermediate.py --filt 0.3 --orthoxml X.orthoxml --tree T.nwk --out DIR   # explicit
    python pipeline/02_hogs_ancestral_genomes/extract_intermediate.py --reroot-only     # hogs: reroot: make the re-rooted orthoXML

Paths default to config/paths.yaml (cluster: fastoma_out_folder, work_dir), parameters to
config/figures.yaml (hogs, reroot, extract:). The orthoXML read is the run's FastOMA_HOGs.orthoxml
(hogs: fastoma), or its re-rooted copy <cluster.work_dir>/FastOMA_HOGs.reroot.orthoxml (hogs: reroot;
pipeline/02_hogs_ancestral_genomes/orthoxml_reroot.py, made by --reroot-only = pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch, which also writes
reroot_report.tsv.gz and reroot_stats.json to <cluster.results_dir>/).
A filter (0.1, 0.2, 0.3 ...) is computed from it with the CompletenessScore stored in every HOG
(pipeline/02_hogs_ancestral_genomes/orthoxml_filter.py: streamed, same groups as FastOMA's filter_orthoxml_completeness.py,
`extract.filter_mode` / --filter-mode; the re-rooting recomputes the scores of the HOGs it changes).
The filtered copy is a temporary file in cluster.work_dir, deleted once pyham has loaded it
(--keep-filtered keeps it); --filtered-orthoxml uses a made one.

Writes <cluster.results_dir>/<filter>/ (default data/intermediate/<tag>/<filter>/; tag = dataset_tag + .reroot)
  branch_stats.tsv          per branch of the run tree: gained, retained, duplicated, lost, genome sizes
                            (columns of eukaryoma toolbox.get_measures)
  hog_stats.tsv.gz          per root HOG: completeness of the species coverage, implied losses, duplications
  node_events_<node>_vs_<anc>.tsv  HOGs gained / duplicated / lost between an ancestor and a node,
                            with the members of the annotation species (input for GO tools)
  species_genes_<taxid>.tsv per gene of a species: parent HOG, root HOG, root level, root quality
  run_info.json             inputs, versions, timings
and once per run, in <cluster.results_dir>/: species_tree_checked.nwk, run_species.txt,
node_names.tsv (NCBI names of the tree nodes, so the laptop does not depend on its own taxonomy).

pyham needs ~180 GB RAM and hours for the unfiltered 1,328-species orthoXML (see pipeline/02_hogs_ancestral_genomes/README.md).
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import itertools
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))

from eukfig import config  # noqa: E402  (yaml only; no matplotlib on the cluster)


def log(msg):
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


# ---- inputs ---------------------------------------------------------------------------
def original_orthoxml(cfg, explicit=None) -> Path:
    """The orthoXML of the HOGs of the config: FastOMA's, or the re-rooted copy (hogs: reroot)."""
    if explicit:
        return Path(explicit)
    path = cfg.hogs_orthoxml()
    if cfg.hogs != "fastoma" and not (path.exists() and Path(f"{path}.json").exists()):
        sys.exit(f"re-rooted orthoXML not found: {path}\nmake it first: sbatch pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch "
                 "(bash pipeline/02_hogs_ancestral_genomes/submit_all.sh submits it before the extraction jobs)")
    return path


def make_reroot(cfg, force=False) -> int:
    """hogs: reroot: the re-rooted orthoXML of the run in cluster.work_dir (kept: every extraction
    job reads it), its report and counts in cluster.results_dir. Skipped if it is up to date."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from orthoxml_reroot import __version__ as reroot_version, reroot_orthoxml
    if cfg.hogs == "fastoma":
        log("hogs: fastoma: nothing to re-root")
        return 0
    src = Path(cfg.cluster["fastoma_out_folder"]) / "FastOMA_HOGs.orthoxml"
    tree = Path(cfg.cluster["fastoma_out_folder"]) / "species_tree_checked.nwk"
    dest, res = cfg.hogs_orthoxml(), cfg.cluster_results()
    done = Path(f"{dest}.json")
    if done.exists() and dest.exists() and not force:
        st = json.loads(done.read_text())
        same = (st.get("orthoxml") == str(src) and st.get("orthoxml_bytes") == src.stat().st_size
                and st.get("min_frac") == cfg.reroot["min_frac"] and st.get("min_species") == cfg.reroot["min_species"]
                and st.get("version") == reroot_version)
        if same:
            log(f"up to date: {dest} (--force to redo)")
            return 0
        log(f"{dest} is from orthoxml_reroot.py {st.get('version')} or other inputs: re-rooting again")
    log(f"re-rooting {src} (min_frac {cfg.reroot['min_frac']}, min_species {cfg.reroot['min_species']}) -> {dest}")
    st = reroot_orthoxml(src, dest, tree, cfg.reroot["min_frac"], cfg.reroot["min_species"],
                         report=res / "reroot_report.tsv.gz")
    st["repo_commit"] = git_commit()
    st["dataset_tag"] = cfg.tag
    res.mkdir(parents=True, exist_ok=True)
    (res / "reroot_stats.json").write_text(json.dumps(st, indent=2) + "\n")
    log(f"rootHOGs {st['root_hogs_in']:,}: {st['unchanged']:,} unchanged, {st['rerooted']:,} re-rooted, "
        f"{st['dissolved']:,} dissolved; {st['split_off']:,} split-off rootHOGs, {st['singletons']:,} genes to "
        f"singletons ({st['seconds']} s)")
    return 0


def filtered_orthoxml(original: Path, thr: str, mode: str, tmp_dir: Path) -> tuple[Path, dict]:
    """Stream the completeness filter of the original orthoXML into a temporary file."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from orthoxml_filter import filter_orthoxml
    tmp_dir.mkdir(parents=True, exist_ok=True)
    dest = tmp_dir / f"{original.name}_filt_{thr}_{mode}_{os.getpid()}.orthoxml"
    log(f"filtering {original} at CompletenessScore {thr} (mode {mode}) -> {dest}")
    t0 = time.time()
    stats = filter_orthoxml(original, dest, float(thr), mode)
    stats["seconds"] = round(time.time() - t0)
    log(f"filtered: root HOGs {stats['root_hogs_in']:,} -> {stats['root_hogs_out']:,}, genes in HOGs "
        f"{stats['generefs_in']:,} -> {stats['generefs_out']:,} ({stats['seconds']} s)")
    return dest, stats


def load_ham(tree: Path, orthoxml: Path, duplication_fix: bool = True):
    import pyham
    if duplication_fix:  # pipeline/02_hogs_ancestral_genomes/pyham_fix.py: no phantom genes for duplications at a HOG's own level
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from pyham_fix import patch_pyham
        patch_pyham()
    log(f"pyham {pyham.__version__}{' + duplication-level fix (pyham_fix.py)' if duplication_fix else ''}: "
        f"loading {orthoxml} ({orthoxml.stat().st_size / 1e9:.2f} GB)")
    t0 = time.time()
    ham = pyham.Ham(str(tree), str(orthoxml), tree_format="newick", use_internal_name=True)
    log(f"loaded in {time.time() - t0:.0f} s")
    return ham


def genome(ham, name):
    name = str(name)
    try:
        return ham.get_ancestral_genome_by_name(name)
    except Exception:
        return ham.get_extant_genome_by_name(name)


def hog_id(h) -> str:
    """HOG id; an extant gene is named by its protein id; HOGs without an id (older FastOMA)
    are named <rootHOG>@<level> as in analysis_v1.ipynb."""
    if getattr(h, "hog_id", None):
        return h.hog_id
    if hasattr(h, "prot_id"):
        return h.prot_id
    return f"{hog_id(h.get_top_level_hog())}@{h.genome.name}"


def members(h, species) -> dict[str, str]:
    if not hasattr(h, "get_all_descendant_genes_clustered_by_species"):  # an extant gene
        return {h.genome.name: h.prot_id} if h.genome.name in species else {}
    by_sp = h.get_all_descendant_genes_clustered_by_species()
    out = {}
    for g, genes in by_sp.items():
        if g.name in species:
            out[g.name] = ",".join(sorted(x.prot_id for x in genes))
    return out


# ---- tables -----------------------------------------------------------------------------
def measures(ham):
    """Port of eukaryoma toolbox.get_measures (A. Altenhoff). Branches come from pyham's own
    taxonomy tree, so clade names with '_' (e.g. Filasterea_Atreyea) stay intact (the
    notebook read the newick with dendropy, which turns '_' into ' ')."""
    hog_rows = []
    t0 = time.time()
    for i, (hid, hog) in enumerate(ham.top_level_hogs.items()):
        x = hog.get_all_descendant_genes_clustered_by_species()
        n_sp = len(x)
        n_genes = sum(len(v) for v in x.values())
        n_below = len(hog.genome.taxon.get_leaf_names())
        hog_rows.append((hid, n_sp / n_below, n_below, n_sp, n_genes, hog.genome.name))
        if i and i % 100000 == 0:
            log(f"  hog_stats {i:,} root HOGs ({time.time() - t0:.0f} s)")
    hs = pd.DataFrame(hog_rows, columns=["hog_id", "qual", "n_species_below_root", "n_species_observed",
                                         "n_members", "root_level"])
    implied_losses, duplication_events = Counter(), Counter()
    stats = []
    nodes = [n for n in ham.taxonomy.tree.traverse("levelorder") if n.up is not None]
    t0 = time.time()
    for i, node in enumerate(nodes):
        tail, head = node.up.genome, node.genome
        vmap = ham.compare_genomes_vertically(head, tail)
        lost = vmap.get_lost()
        dup = vmap.get_duplicated()
        retained = vmap.get_retained()
        for g in lost:
            implied_losses[g.get_top_level_hog().hog_id] += 1
        for g_p, g_c in dup.items():
            duplication_events[g_p.get_top_level_hog().hog_id] += len(g_c) - 1
        stats.append({
            "tail_node": node.up.name, "head_node": node.name,
            "retained_head": len(retained.values()), "retained_tail": len(retained.keys()),
            "gained": len(vmap.get_gained()),
            "duplicated_head": len(list(itertools.chain.from_iterable(dup.values()))),
            "duplicated_tail": len(dup.keys()), "lost": len(lost),
            "tail_genome_size": len(tail.genes), "head_genome_size": len(head.genes),
            "branch_type": "terminal" if node.is_leaf() else "internal",
        })
        if i and i % 200 == 0:
            log(f"  branch_stats {i:,}/{len(nodes):,} branches ({time.time() - t0:.0f} s)")
    bs = pd.DataFrame(stats)
    hs["implied_losses"] = hs["hog_id"].map(implied_losses).fillna(0).astype(int)
    hs["duplication_events"] = hs["hog_id"].map(duplication_events).fillna(0).astype(int)
    hs["norm_losses"] = hs["implied_losses"] / hs["n_members"]
    hs["norm_loss_events"] = hs["implied_losses"] / hs["n_species_below_root"]
    hs["n_events"] = hs["implied_losses"] + hs["duplication_events"]
    return bs, hs


def node_events(ham, node, ancestor=None, annotation_species=()) -> pd.DataFrame:
    g = genome(ham, node)
    anc = genome(ham, ancestor) if ancestor else g.taxon.up.genome
    vmap = ham.compare_genomes_vertically(g, anc)
    species = {str(s) for s in annotation_species}
    rows = []

    def add(event, h, level, children=()):
        r = {"hog_id": hog_id(h), "event": event, "level": level,
             "root_hog": hog_id(h.get_top_level_hog()) if hasattr(h, "get_top_level_hog") else "",
             "children": ";".join(sorted(hog_id(c) for c in children)), "n_children": len(children)}
        m = {}
        for c in (children or [h]):
            for sp, ids in members(c, species).items():
                m.setdefault(sp, []).extend(ids.split(","))
        for sp in sorted(species):
            r[f"members_{sp}"] = ",".join(sorted(m.get(sp, [])))
        rows.append(r)

    for h in vmap.get_gained():
        add("gained", h, g.name)
    for p, cs in vmap.get_duplicated().items():
        add("duplicated", p, anc.name, cs)
    for h in vmap.get_lost():
        add("lost", h, anc.name)
    df = pd.DataFrame(rows)  # pyham returns sets: sort for files that do not change between reruns
    return df.sort_values(list(df.columns)).reset_index(drop=True) if len(df) else df


def species_genes(ham, taxid) -> pd.DataFrame:
    """Per gene: parent HOG (prot_id if in no HOG), root HOG, root level and the root HOG's
    species coverage (n species observed / n species below the root level), as in
    toolbox.OmaDBcompare.generate_data_df."""
    gen = ham.get_extant_genome_by_name(str(taxid))
    cache, rows = {}, []
    for gene in gen.genes:
        if gene.parent:
            top = gene.get_top_level_hog()
            if top.hog_id not in cache:
                x = top.get_all_descendant_genes_clustered_by_species()
                n_below = len(top.genome.taxon.get_leaf_names())
                cache[top.hog_id] = (len(x) / n_below, len(x), sum(len(v) for v in x.values()))
            q, nsp, nmem = cache[top.hog_id]
            rows.append((gene.prot_id, hog_id(gene.parent), top.hog_id, top.genome.name, q, nsp, nmem))
        else:
            rows.append((gene.prot_id, gene.prot_id, "", gene.genome.name, 1.0, 1, 1))
    return pd.DataFrame(rows, columns=["prot_id", "parent_hog", "root_hog", "root_level", "root_quality",
                                       "root_n_species", "root_n_members"])


def node_names(nodes) -> pd.DataFrame:
    names, ranks = {}, {}
    try:
        from ete3 import NCBITaxa
        ncbi = NCBITaxa()
        ids = [int(n) for n in nodes if str(n).isdigit()]
        names = {str(k): v for k, v in ncbi.get_taxid_translator(ids).items()}
        ranks = {str(k): v for k, v in ncbi.get_rank(ids).items()}
    except Exception as exc:
        log(f"  no NCBI names ({exc}); node_names.tsv keeps raw labels")
    return pd.DataFrame({"node": list(nodes), "name": [names.get(str(n), str(n)) for n in nodes],
                         "rank": [ranks.get(str(n), "") for n in nodes]})


def atomic_write(df: pd.DataFrame, path: Path, gz=False):
    tmp = path.with_name(path.name + ".part")
    if gz:
        with gzip.open(tmp, "wt") as fh:
            df.to_csv(fh, sep="\t", index=False)
    else:
        df.to_csv(tmp, sep="\t", index=False)
    tmp.rename(path)


def git_commit() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "describe", "--always", "--dirty"], capture_output=True,
                              text=True, timeout=10).stdout.strip()
    except Exception:
        return ""


# ---- main ---------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--filt", help="unfiltered | 0.1 | 0.2 | 0.3 ...")
    ap.add_argument("--reroot-only", action="store_true", help="only make the re-rooted orthoXML (hogs: reroot)")
    ap.add_argument("--orthoxml", help="the orthoXML to read (default: <fastoma_out_folder>/FastOMA_HOGs.orthoxml, "
                                       "or its re-rooted copy with hogs: reroot)")
    ap.add_argument("--filtered-orthoxml", help="use this already filtered orthoXML instead of filtering the original")
    ap.add_argument("--filter-mode", choices=["fastoma", "score"], help="default: extract.filter_mode (fastoma)")
    ap.add_argument("--keep-filtered", action="store_true", help="keep the temporary filtered orthoXML")
    ap.add_argument("--tmp-dir", help="folder of the temporary filtered orthoXML (default: cluster.work_dir)")
    ap.add_argument("--tree", help="species tree of the run (default: <out_folder>/species_tree_checked.nwk)")
    ap.add_argument("--out", help="output folder (default: <cluster.results_dir>/<filt>)")
    ap.add_argument("--steps", default="measures,events,species,names",
                    help="comma-separated subset of measures,events,species,names")
    ap.add_argument("--force", action="store_true", help="recompute tables that already exist")
    a = ap.parse_args(argv)
    cfg = config.load()
    if a.reroot_only:
        return make_reroot(cfg, a.force)
    if not a.filt:
        ap.error("--filt is required (or --reroot-only)")
    filt = config.canonical_filt(a.filt)
    ex = cfg.fig.get("extract", {})
    original = original_orthoxml(cfg, a.orthoxml)
    mode = a.filter_mode or ex.get("filter_mode", "fastoma")
    tree = Path(a.tree) if a.tree else Path(cfg.cluster["fastoma_out_folder"]) / "species_tree_checked.nwk"
    out = Path(a.out) if a.out else cfg.cluster_results(filt)
    base = out.parent
    out.mkdir(parents=True, exist_ok=True)
    steps = set(a.steps.split(","))
    fix = bool(ex.get("pyham_duplication_fix", True))
    force = a.force
    if (out / "run_info.json").exists() and not force:   # tables of another pyham reading or orthoXML: make them again
        mtime = dt.datetime.fromtimestamp(original.stat().st_mtime).isoformat(timespec="seconds")
        try:
            prev = json.loads((out / "run_info.json").read_text())
        except ValueError:
            prev = {}
        if prev.get("pyham_duplication_fix", False) != fix:
            force = True
            log(f"the tables in {out} were made with pyham_duplication_fix = {not fix}: recomputing them")
        elif (prev.get("orthoxml_original") != str(original) or prev.get("orthoxml_bytes") != original.stat().st_size
              or prev.get("orthoxml_mtime") != mtime):
            # e.g. the re-rooted orthoXML was made again (orthoxml_reroot.py 1.2 writes other levels and scores)
            force = True
            log(f"the tables in {out} were made from another orthoXML ({prev.get('orthoxml_original')}, "
                f"{prev.get('orthoxml_mtime')}) than {original} ({mtime}): recomputing them")
    t_start = time.time()
    info = {"dataset_tag": cfg.tag, "hogs": cfg.hogs, "pyham_duplication_fix": fix, "filter": filt,
            "orthoxml_original": str(original), "tree": str(tree),
            "orthoxml_bytes": original.stat().st_size,
            "orthoxml_mtime": dt.datetime.fromtimestamp(original.stat().st_mtime).isoformat(timespec="seconds"),
            "host": platform.node(), "started": dt.datetime.now().isoformat(timespec="seconds"),
            "repo_commit": git_commit(), "timings_s": {}}
    if filt == "unfiltered":
        orthoxml, temporary = original, False
        info["filtering"] = "none"
    elif a.filtered_orthoxml:
        orthoxml, temporary = Path(a.filtered_orthoxml), False
        info["filtering"] = f"given file {orthoxml}"
    else:
        orthoxml, temporary = None, True  # made only if pyham is needed
        info["filtering"] = f"CompletenessScore < {filt} removed from the original orthoXML, mode {mode}"
    if cfg.hogs != "fastoma" and not a.orthoxml:
        info["reroot"] = json.loads(Path(f"{original}.json").read_text())
    try:
        import FastOMA
        info["fastoma"] = getattr(FastOMA, "__version__", "")
    except Exception:
        pass

    need_ham = any(s in steps for s in ("measures", "events", "species"))
    todo_measures = "measures" in steps and (force or not (out / "branch_stats.tsv").exists())
    ham = None
    if need_ham:
        if orthoxml is None:
            tmp_dir = Path(a.tmp_dir) if a.tmp_dir else Path(cfg.cluster.get("work_dir") or out)
            orthoxml, info["filter_stats"] = filtered_orthoxml(original, filt, mode, tmp_dir)
        info["orthoxml_loaded"] = str(orthoxml) + (" (temporary)" if temporary and not a.keep_filtered else "")
        t = time.time()
        try:
            ham = load_ham(tree, orthoxml, fix)
        finally:
            if temporary and not a.keep_filtered and orthoxml.exists():
                orthoxml.unlink()
                log(f"removed the temporary {orthoxml.name}")
        import pyham
        info["pyham"] = pyham.__version__
        info["timings_s"]["load"] = round(time.time() - t)
    if todo_measures:
        t = time.time()
        bs, hs = measures(ham)
        atomic_write(bs, out / "branch_stats.tsv")
        atomic_write(hs, out / "hog_stats.tsv.gz", gz=True)
        info["timings_s"]["measures"] = round(time.time() - t)
        log(f"branch_stats: {len(bs):,} branches; hog_stats: {len(hs):,} root HOGs")
    if "events" in steps:
        t = time.time()
        annot = ex.get("annotation_species") or []
        annot = [str(x) for x in (annot if isinstance(annot, list) else [annot])]
        pairs = [(str(n), None) for n in ex.get("focus_nodes", [])] + [(str(n), str(m)) for n, m in ex.get("compare_nodes", [])]
        for node, anc in pairs:
            try:
                df = node_events(ham, node, anc, annot)
            except Exception as exc:
                log(f"  node events {node} vs {anc}: {exc!r}")
                continue
            anc_name = anc or genome(ham, node).taxon.up.name
            atomic_write(df, out / f"node_events_{node}_vs_{anc_name}.tsv")
            log(f"node events {node} vs {anc_name}: " + ", ".join(f"{k} {v:,}" for k, v in df["event"].value_counts().items()))
        info["timings_s"]["events"] = round(time.time() - t)
    if "species" in steps:
        t = time.time()
        for sp in ex.get("species_genes", []):
            f = out / f"species_genes_{sp}.tsv"
            if f.exists() and not force:
                continue
            try:
                atomic_write(species_genes(ham, sp), f)
                log(f"species genes {sp}: written")
            except Exception as exc:
                log(f"  species genes {sp}: {exc!r}")
        info["timings_s"]["species"] = round(time.time() - t)
    if "names" in steps:
        from ete3 import Tree
        t_ = Tree(str(tree), format=1)
        nodes = [n.name for n in t_.traverse()]
        if not (base / "node_names.tsv").exists() or force:
            atomic_write(node_names(nodes), base / "node_names.tsv")
        (base / "run_species.txt").write_text("\n".join(sorted(l.name for l in t_)) + "\n")
        if tree.resolve() != (base / "species_tree_checked.nwk").resolve():
            shutil.copy2(tree, base / "species_tree_checked.nwk")
    info["timings_s"]["total"] = round(time.time() - t_start)
    info["finished"] = dt.datetime.now().isoformat(timespec="seconds")
    (out / "run_info.json").write_text(json.dumps(info, indent=2) + "\n")
    log(f"done: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
