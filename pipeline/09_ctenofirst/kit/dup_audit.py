#!/usr/bin/env python3
"""Duplication audit: where do the duplications of a FastOMA run's phylostratigraphy come from?

pyham's phylostratigraphy (branch_stats.tsv: gained / duplicated / retained / lost per branch) counts a gene of the
child level as 'duplicated' when a duplication lies between it and its parent-level HOG. For selected branches
parent -> child this script lists every such duplication with the facts that tell its possible causes apart:

  structure  how the parent-level HOG arises in the orthoXML: an explicit orthologGroup; an MRCA HOG that pyham adds
             because a paralogGroup sits in a group further up; or a rootHOG whose top element is a paralogGroup
             (FastOMA's v0.3 wrapper), which pyham roots one level above FastOMA's TaxRange ('pushed root');
  copies     species of each copy and their overlap (disjoint copies = orthologs that subHOG inference did not merge
             at the child level; FastOMA's orthoXML writer puts unmerged subHOGs of one clade into a paralogGroup);
             near-identical sequences of one species in different copies (isoforms, alleles, assembly duplicates);
             fragments (omamer qseq_overlap and length against the subfamily median);
  sister     genes of the parent-level HOG in the sister lineage(s) of the child. Without any: genes of the sister
             lineage from the same omamer input rootHOG that sit in another FastOMA rootHOG (split during subHOG
             inference: the tubulin pattern) and, for the OMA proteomes, where OMA's orthologs of the copies went
             (another input rootHOG = omamer placed them in another family);
  filter     for a completeness-filtered orthoXML, whether the duplication is there without the filter.

pyham runs on batches of rootHOGs: rootHOGs are independent, so the summed counts equal one pyham run on the whole
file (check against branch_stats.tsv) with a fraction of the memory. The completeness filter is applied to each
rootHOG with the rules of FastOMA's utils/filter_orthoxml_completeness.py (an orthologGroup with CompletenessScore
below the threshold is removed with everything below it; a parent left without orthologGroup children goes too).
pyham is patched with pyham_fix.py (README 3.25): a HOG is at least at the level of every duplication among its
children, as FastOMA's TaxRange says; as released, pyham puts such a HOG at the MRCA of its children and adds a phantom
gene to every ancestral genome up to the root, lost on every side branch (--no-pyham-fix: audits before 2026-10-23).

Usage (cluster, see dup_audit.sbatch):
  dup_audit.py --orthoxml FastOMA_HOGs.orthoxml --tree species_tree_checked.nwk --out DIR
               [--roothogs-tsv RootHOGs.tsv] [--hogmaps DIR] [--proteomes DIR] [--oma-shared oma_shared_main.tsv.gz]
               [--filters unfiltered,0.3] [--branches Teretosporea,2687318,28009,...] [--examples examples.tsv]
               [--jobs 8] [--batch-genes 200000]
Outputs (DIR): branch_counts.tsv, events.tsv.gz, event_genes.tsv.gz, event_features.tsv.gz, roothogs.tsv.gz,
examples.tsv, run_info.txt. plot_dup_audit.py turns them into the report.
"""
import argparse
import collections
import concurrent.futures as cf
import copy
import csv
import gzip
import hashlib
import io
import logging
import os
import re
import sys
import time
import zlib
from pathlib import Path

NS = "{http://orthoXML.org/2011/}"
T0 = time.time()
DEFAULT_BRANCHES = ["Holozoa", "Teretosporea", "Filozoa", "2687318", "Filasterea_Atreyea", "Choanozoa", "28009", "33208",
                    "6040", "6072", "10197", "Parahoxozoa", "Planulozoa", "6073", "33213"]


def log(*a):
    print(f"[{time.time() - T0:7.0f}s]", *a, file=sys.stderr, flush=True)


def opener(p, mode="rt"):
    return gzip.open(p, mode) if str(p).endswith(".gz") else open(p, mode)


def base_id(hog_id):
    """orthoXML rootHOG id -> RootHOGs.tsv id ('HOG:0000001_166' -> 'HOG:0000001')"""
    return hog_id.rsplit("_", 1)[0] if "_" in hog_id else hog_id


# ----------------------------------------------------------------------------------------------- species tree
class SpeciesTree:
    def __init__(self, path):
        from ete3 import Tree
        self.newick = open(path).read().strip()
        t = Tree(self.newick, format=1)
        self.parent, self.children, self.leaves = {}, {}, {}
        for n in t.traverse("postorder"):
            self.children[n.name] = [c.name for c in n.children]
            self.leaves[n.name] = {n.name} if n.is_leaf() else set().union(*(self.leaves[c.name] for c in n.children))
            if n.up is not None:
                self.parent[n.name] = n.up.name
        self.root = t.name
        self.species = self.leaves[self.root]
        self.edges = [(p, c) for c, p in self.parent.items()]

    def is_leaf(self, name):
        return not self.children.get(name)


# ----------------------------------------------------------------------------------------------- FastOMA filter
def fastoma_filter(root_el, thr):
    """copy of one rootHOG after FastOMA's completeness filter (zoo/hog/filter_orthoxml.py); None if the root goes"""
    from lxml import etree as ET
    wrapper = ET.Element("wrapper")
    el = copy.deepcopy(root_el)
    wrapper.append(el)
    to_rem = []
    for hog in wrapper.iter(NS + "orthologGroup"):
        score = hog.find(NS + "score")
        if score is not None and score.get("id") == "CompletenessScore" and thr > float(score.get("value")):
            to_rem.append(hog)
    for h in to_rem:            # grows while iterating, as in FastOMA
        parent = h.getparent()
        if parent is not None:  # FastOMA: `if parent:` (lxml: has children; it holds h)
            parent.remove(h)
            if sum(c.tag == NS + "orthologGroup" for c in parent) == 0:
                to_rem.append(parent)
    return el if el.getparent() is wrapper else None


# ----------------------------------------------------------------------------------------------- pyham worker
W = {}  # per worker process: tree newick, branches, species sets


def _init_worker(newick, edges, focus, leaves_of, sister_nodes, detail_max, detail_sample, pyham_fix=True):
    logging.disable(logging.CRITICAL)
    W.update(newick=newick, edges=edges, focus=focus, leaves=leaves_of, sister=sister_nodes, detail_max=detail_max,
             detail_sample=detail_sample)
    if pyham_fix:   # pyham_fix.py: no phantom genes for a duplication at a HOG's own level (README 3.25)
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from pyham_fix import patch_pyham
        patch_pyham()


def _phantoms(top):
    """pyham HOGs of a rootHOG at a level above the rootHOG's own: the phantom genes pyham adds up to the root for a
    duplication above the HOG's level (none with pyham_fix.py); (all, at the root)"""
    d0, n, at_root, stack = top.genome.taxon.depth, 0, 0, list(top.children)
    while stack:
        h = stack.pop()
        if _is_hog(h):
            if h.genome.taxon.depth < d0:
                n += 1
                at_root += h.genome.taxon.depth == 0
            stack.extend(h.children)
    return n, at_root


def _detail(C, ev):
    """gene lists for every event of small child clades, for a fixed sample (by event id) of the others"""
    if len(W["leaves"][C]) <= W["detail_max"]:
        return True
    return zlib.crc32(ev.encode()) % 10000 < W["detail_sample"] * 10000


def _genome(ham, name, leaf):
    try:
        return ham.get_extant_genome_by_name(name) if leaf else ham.get_ancestral_genome_by_name(name)
    except Exception:
        return None


def _explicit(h):
    """an orthologGroup of the orthoXML (marked by the main process); pyham's MRCA / missing-level HOGs are not"""
    return "DA_TaxRange" in getattr(h, "_properties", {})


def _level(h):
    return h._properties.get("DA_TaxRange", "")


def _is_hog(h):
    return hasattr(h, "get_all_descendant_genes")


def _genes(h):
    return h.get_all_descendant_genes() if _is_hog(h) else [h]


def _copy_top(h):
    """FastOMA level of a copy: TaxRange of the first explicit group down a single-child chain, 'gene', or 'dup'"""
    node = h
    while _is_hog(node) and not _explicit(node):
        if len(node.children) != 1:
            return "dup"
        node = node.children[0]
    return _level(node) if _is_hog(node) else "gene"


def _score(h):
    try:
        return round(h.score("CompletenessScore"), 4)
    except Exception:
        return ""


def _kind(ho):
    """explicit: an orthologGroup of the orthoXML (explicit_root: the rootHOG itself); mrca: added by pyham because
    a paralogGroup sits in a group further up (its copies were not merged with anything else at this level)"""
    if _explicit(ho):
        return "explicit_root" if ho.parent is None else "explicit"
    return "missing_level" if hasattr(ho, "_missing_in_xml") else "mrca"


def _explicit_above(ho):
    h = ho.parent
    while h is not None and not _explicit(h):
        h = h.parent
    return (h.genome.name, _level(h)) if h is not None else ("", "")


def run_batch(task):
    """task: (batch_no, origin of its rootHOGs, {filter: orthoXML string}) -> counts, events, copies (gene lists),
    failures"""
    import pyham
    batch_no, origin, xmls = task
    out = {"batch": batch_no, "origin": origin, "counts": collections.Counter(), "events": [], "genes": [], "fail": [],
           "stats": collections.Counter()}
    hams = {}
    for filt, xml in xmls.items():
        if not xml:
            continue
        try:
            hams[filt] = pyham.Ham(W["newick"], xml, orthoXML_as_string=True, use_internal_name=True,
                                   tree_format="newick_string")
        except Exception as exc:
            out["fail"].append(f"{filt}: pyham failed on batch {batch_no}: {exc!r}")
    for filt, ham in hams.items():
        cache = {}
        for top in ham.get_list_top_level_hogs():
            n, at_root = _phantoms(top)
            out["stats"][f"{filt}: phantom HOGs (pyham HOGs above their rootHOG's level)"] += n
            out["stats"][f"{filt}: phantom HOGs at the root"] += at_root
            out["stats"][f"{filt}: rootHOGs at the root (pyham)"] += top.genome.taxon.depth == 0

        def gen(name, leaf=False):
            if name not in cache:
                cache[name] = _genome(ham, name, leaf)
            return cache[name]

        for P, C, leaf in W["edges"]:
            gP, gC = gen(P), gen(C, leaf)
            if gP is None and gC is None:
                continue
            key = (filt, P, C)
            cnt = out["counts"]
            if gP is None:
                cnt[key + ("gained",)] += len(gC.genes)
                cnt[key + ("head_genome_size",)] += len(gC.genes)
                continue
            if gC is None:
                cnt[key + ("lost",)] += len(gP.genes)
                cnt[key + ("tail_genome_size",)] += len(gP.genes)
                continue
            vm = ham.compare_genomes_vertically(gC, gP)
            dup = vm.get_duplicated()
            cnt[key + ("retained",)] += len(vm.get_retained())
            cnt[key + ("duplicated_tail",)] += len(dup)
            cnt[key + ("duplicated_head",)] += sum(len(v) for v in dup.values())
            cnt[key + ("lost",)] += len(vm.get_lost())
            cnt[key + ("gained",)] += len(vm.get_gained())
            cnt[key + ("tail_genome_size",)] += len(gP.genes)
            cnt[key + ("head_genome_size",)] += len(gC.genes)
            if (P, C) not in W["focus"] or not dup:
                continue
            c_sp = W["leaves"][C]
            unf = hams.get("unfiltered") if filt != "unfiltered" else None
            for i, (ho, hys) in enumerate(dup.items()):
                ev = f"{filt}|{C}|{batch_no}.{i}"
                root = ho.get_top_level_hog()
                copies = [_genes(h) for h in hys]
                sp_sets = [{g.genome.name for g in gs} for gs in copies]
                union = set().union(*sp_sets)
                jac = [len(a & b) / len(a | b) for j, a in enumerate(sp_sets) for b in sp_sets[j + 1:]]
                sup = [x for x in sp_sets if len(x) >= 2]
                sjac = [len(a & b) / len(a | b) for j, a in enumerate(sup) for b in sup[j + 1:]]
                sis = [g for g in _genes(ho) if g.genome.name not in c_sp]
                sis_sp = {g.genome.name for g in sis}
                sis_nodes = sorted({n for n in W["sister"][(P, C)] if sis_sp & W["leaves"][n]})
                above_level, above_tax = _explicit_above(ho)
                rec = {"event": ev, "filter": filt, "parent": P, "child": C, "root_id": root.hog_id,
                       "root_taxrange": _level(root), "root_level": root.genome.name,
                       "root_score": _score(root), "kind": _kind(ho), "p_taxrange": _level(ho),
                       "above_level": above_level, "above_taxrange": above_tax,
                       "parent_of_p": ho.parent.genome.name if ho.parent is not None else "",
                       "k": len(hys), "copy_genes": ",".join(str(len(g)) for g in copies),
                       "copy_species": ",".join(str(len(s)) for s in sp_sets),
                       "copy_top": ",".join(_copy_top(h) for h in hys),
                       "union_species": len(union), "sum_species": sum(len(s) for s in sp_sets), "c_species": len(c_sp),
                       "max_jaccard": round(max(jac), 4) if jac else 0, "mean_jaccard": round(sum(jac) / len(jac), 4) if jac else 0,
                       "overlap_pairs": sum(1 for x in jac if x > 0), "pairs": len(jac),
                       "copies_1sp": sum(1 for x in sp_sets if len(x) == 1), "k_supported": len(sup),
                       "sup_union_species": len(set().union(*sup)) if sup else 0,
                       "sup_max_jaccard": round(max(sjac), 4) if sjac else "",
                       "sup_mean_jaccard": round(sum(sjac) / len(sjac), 4) if sjac else "",
                       "sister_genes": len(sis), "sister_species": len(sis_sp), "sister_nodes": ";".join(sis_nodes),
                       "unf_n_c": "", "unf_same_p": "", "unf_k": "", "unf_root": ""}
                if unf is not None:
                    gCu, gPu = _genome(unf, C, False), _genome(unf, P, False)
                    c_anc, p_anc, roots = set(), set(), set()
                    for gs in copies:
                        for g in gs:
                            try:
                                gu = unf.get_gene_by_id(g.unique_id)
                            except Exception:
                                continue
                            roots.add(gu.get_top_level_hog().hog_id if gu.parent is not None else "")
                            if gCu is not None:
                                c_anc.add(id(gu.search_ancestor_hog_in_ancestral_genome(gCu)[0]))
                            if gPu is not None:
                                pa = gu.search_ancestor_hog_in_ancestral_genome(gPu)[0]
                                p_anc.add(pa)
                    rec["unf_n_c"] = len(c_anc - {id(None)})
                    rec["unf_same_p"] = int(len(p_anc) == 1 and None not in p_anc)
                    if rec["unf_same_p"]:
                        pa = next(iter(p_anc))
                        rec["unf_k"] = sum(1 for c in pa.children if c.genome == gCu)
                    rec["unf_root"] = ";".join(sorted(r for r in roots if r))
                out["events"].append(rec)
                if _detail(C, ev):
                    for j, gs in enumerate(copies):
                        for g in gs:
                            out["genes"].append((ev, j, g.prot_id, g.genome.name))
        # pyham objects of this filter are no longer needed by later filters except 'unfiltered'
    return out


# ----------------------------------------------------------------------------------------------- streaming
class GeneTable:
    """orthoXML gene id -> (species index, protId) for tens of millions of genes: numeric ids in sorted arrays and
    the protIds in one byte string (a dict is used instead if an id is not a number)"""

    def __init__(self):
        from array import array
        self.ids, self.sp, self.off, self.blob = array("q"), array("H"), array("Q", [0]), bytearray()
        self.d = None

    def add(self, gid, sp, prot):
        if self.d is None:
            try:
                self.ids.append(int(gid))
            except ValueError:
                self.d = {str(i): (s, self.blob[self.off[k]:self.off[k + 1]].decode())
                          for k, (i, s) in enumerate(zip(self.ids, self.sp))}
                self.ids = self.sp = self.off = self.blob = None
        if self.d is not None:
            self.d[gid] = (sp, prot)
            return
        self.sp.append(sp)
        self.blob += prot.encode()
        self.off.append(len(self.blob))

    def freeze(self):
        import numpy as np
        if self.d is None:
            ids = np.frombuffer(self.ids, dtype=np.int64)
            self.order = np.argsort(ids, kind="stable")
            self.sorted = ids[self.order]
            self.sp_np = np.frombuffer(self.sp, dtype=np.uint16)

    def __len__(self):
        return len(self.d) if self.d is not None else len(self.sp)

    def iter_proteins(self):
        if self.d is not None:
            return (v[1] for v in self.d.values())
        blob, off = self.blob, self.off
        return (bytes(blob[off[j]:off[j + 1]]).decode() for j in range(len(self.sp)))

    def all_species(self):
        return (v[0] for v in self.d.values()) if self.d is not None else iter(self.sp)

    def index(self, gids):
        """positions of gene ids (list of str) in the table"""
        import numpy as np
        a = np.array([int(g) for g in gids], dtype=np.int64)
        k = np.searchsorted(self.sorted, a)
        k[k >= len(self.sorted)] = 0
        if not np.array_equal(self.sorted[k], a):
            bad = [g for g, x, y in zip(gids, self.sorted[k], a) if x != y][:3]
            raise KeyError(f"geneRef without a gene entry: {bad}")
        return self.order[k]

    def species(self, gids):
        if self.d is not None:
            return [self.d[g][0] for g in gids]
        return self.sp_np[self.index(gids)].tolist() if gids else []

    def proteins(self, gids):
        if self.d is not None:
            return [self.d[g][1] for g in gids]
        return [bytes(self.blob[self.off[j]:self.off[j + 1]]).decode() for j in self.index(gids)] if gids else []


def stream_roothogs(path, want_species):
    """yields ('genes', gene table) once, then (root_element, gene_ids) for every top-level group"""
    from lxml import etree as ET
    genes, sp_names, taxmap = GeneTable(), [], {}
    sp_index = {}
    cur_sp = None
    depth, in_groups = 0, False
    for ev, el in ET.iterparse(path, events=("start", "end"), huge_tree=True):
        tag = el.tag
        if ev == "start":
            if tag == NS + "species":
                cur_sp = el.get("name")
                if cur_sp not in sp_index:
                    sp_index[cur_sp] = len(sp_names)
                    sp_names.append(cur_sp)
            elif tag == NS + "groups":
                in_groups = True
                genes.freeze()
                yield "genes", (genes, sp_names, taxmap)
            elif in_groups and tag in (NS + "orthologGroup", NS + "paralogGroup"):
                depth += 1
            continue
        if tag == NS + "gene":
            genes.add(el.get("id"), sp_index[cur_sp], el.get("protId") or el.get("id"))
            el.clear()
        elif tag == NS + "species":
            el.clear()
            while el.getprevious() is not None:
                del el.getparent()[0]
        elif tag == NS + "taxonomy":
            for t in el.iter(NS + "taxon"):
                taxmap[t.get("id")] = t.get("name")
            el.clear()
        elif in_groups and tag in (NS + "orthologGroup", NS + "paralogGroup"):
            depth -= 1
            if depth == 0:
                yield "group", el
                el.clear()
                while el.getprevious() is not None:
                    del el.getparent()[0]


def batch_xml(groups, genes, sp_names):
    """mini orthoXML: the species/genes referenced by the groups + the groups"""
    from lxml import etree as ET
    gids, parts = [], []
    for g in groups:
        gids.extend(r.get("id") for r in g.iter(NS + "geneRef"))
        parts.append(ET.tostring(g, encoding="unicode"))
    gids = list(dict.fromkeys(gids))
    by_sp = collections.defaultdict(list)
    for gid, si, prot in zip(gids, genes.species(gids), genes.proteins(gids)):
        by_sp[si].append((gid, prot.replace("&", "&amp;").replace('"', "&quot;").replace("<", "&lt;")))
    buf = io.StringIO()
    buf.write('<?xml version="1.0" encoding="UTF-8"?>\n<orthoXML xmlns="http://orthoXML.org/2011/" version="0.3" '
              'origin="dup_audit" originVersion="1">\n')
    for si, lst in by_sp.items():
        buf.write(f'<species name="{sp_names[si]}" NCBITaxId="0"><database name="db" version="1"><genes>')
        buf.write("".join(f'<gene id="{gid}" protId="{prot}"/>' for gid, prot in lst))
        buf.write("</genes></database></species>\n")
    buf.write("<groups>\n")
    for p in parts:
        buf.write(p)
        buf.write("\n")
    buf.write("</groups>\n</orthoXML>\n")
    return buf.getvalue()


# ----------------------------------------------------------------------------------------------- enrichment
def read_fasta(path, keep=None):
    name, seq = None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (keep is None or name in keep):
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None and (keep is None or name in keep):
        yield name, "".join(seq)


def md5(seq):
    return hashlib.md5(seq.upper().rstrip("*").encode()).hexdigest()


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def run_rule(ov, ql, med):
    """the hit filter of the OMArk-style FastOMA run (parse_hogmap_omamer): a hit is dropped if qseq_overlap < 0.8 or
    qseqlen < 0.5 x subfamily_medianseqlen (no family_p threshold); None if the hogmap lacks these columns"""
    ov, ql, med = fnum(ov), fnum(ql), fnum(med)
    if ov is None or ql is None or med is None:
        return None
    return not (ov < 0.8 or ql < 0.5 * med)


def species_files(folder, suffixes):
    """species name (file stem, also the taxid at its end) -> file"""
    out = {}
    if not folder or not Path(folder).is_dir():
        return out
    for f in Path(folder).iterdir():
        if f.is_file() and any(f.name.endswith(s) for s in suffixes):
            stem = f.name.split(".")[0]
            out.setdefault(stem, f)
            m = re.search(r"(\d+)$", stem)
            if m:
                out.setdefault(m.group(1), f)
    return out


def kmer_set(s, k=5):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def containment(a, b):
    """share of the shorter sequence's 5-mers found in the longer one"""
    if len(a) > len(b):
        a, b = b, a
    ka = kmer_set(a)
    return len(ka & kmer_set(b)) / len(ka) if ka else 0.0


# ----------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orthoxml", required=True)
    ap.add_argument("--tree", required=True, help="species_tree_checked.nwk of the run")
    ap.add_argument("--out", required=True)
    ap.add_argument("--roothogs-tsv", help="RootHOGs.tsv (rootHOG -> protein -> omamer input rootHOG)")
    ap.add_argument("--hogmaps", help="hogmaps folder of infer_roothogs (omamer results)")
    ap.add_argument("--proteomes", help="proteome folder of infer_roothogs (sequences)")
    ap.add_argument("--oma-shared", help="kit oma_shared/oma_shared_main.tsv.gz (OMA root HOGs of the OMA proteomes)")
    ap.add_argument("--filters", default="unfiltered,0.3", help="'unfiltered' and/or CompletenessScore thresholds")
    ap.add_argument("--branches", default=",".join(DEFAULT_BRANCHES),
                    help="child nodes of the branches to audit (each against its parent); unknown names are skipped")
    ap.add_argument("--examples", help="TSV label, taxid, md5 of proteins to locate in this run (e.g. a website HOG)")
    ap.add_argument("--fastoma-fragments", help="'found fragments' lines of the infer_subhogs logs (FastOMA detects "
                                                "same-species fragments but ignores them: 'Handling of fragments not yet implemented')")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--batch-genes", type=int, default=200000, help="genes per pyham batch")
    ap.add_argument("--detail-max-species", type=int, default=150,
                    help="gene lists for every event of children with at most this many species ...")
    ap.add_argument("--detail-sample", type=float, default=0.05, help="... and for this share of the others")
    ap.add_argument("--max-roots", type=int, default=0, help="stop after this many rootHOGs (testing)")
    ap.add_argument("--prefilter", action="store_true",
                    help="skip rootHOGs without genes below the audited parents (faster; the counts of other branches "
                         "are then incomplete)")
    ap.add_argument("--no-pyham-fix", action="store_true",
                    help="pyham as released: a duplication above a HOG's level adds a phantom gene to every ancestral "
                         "genome up to the root (audits before 2026-10-23; pyham_fix.py)")
    a = ap.parse_args()
    import pyham
    from lxml import etree as ET
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    filters = [f.strip() for f in a.filters.split(",") if f.strip()]
    thr = {f: float(f) for f in filters if f != "unfiltered"}

    tree = SpeciesTree(a.tree)
    if Path(a.tree).resolve() != (out / "species_tree_checked.nwk").resolve():
        import shutil
        shutil.copy(a.tree, out / "species_tree_checked.nwk")   # the report reads the tree from the folder
    branches, skipped = [], []
    for c in [x.strip() for x in a.branches.split(",") if x.strip()]:
        (branches.append((tree.parent[c], c)) if c in tree.parent else skipped.append(c))
    if skipped:
        log(f"branches not in the tree (skipped): {', '.join(skipped)}")
    log(f"{len(tree.species)} species, {len(tree.edges)} branches; audited: " + ", ".join(f"{p}->{c}" for p, c in branches))
    sister = {(P, C): [n for n in tree.children[P] if n != C] for P, C in branches}
    tracked = sorted({C for _, C in branches} | {n for v in sister.values() for n in v})
    sp_tracked = collections.defaultdict(list)
    for i, n in enumerate(tracked):
        for s in tree.leaves[n]:
            sp_tracked[s].append(i)
    union_P = set().union(*(tree.leaves[P] for P, _ in branches)) if branches else set()
    edges = [(p, c, tree.is_leaf(c)) for p, c in tree.edges]

    # ---------------------------------------------------------------- 1. stream + pyham batches
    ev_fh = gzip.open(out / "events.tsv.gz.part", "wt")
    gn_fh = gzip.open(out / "event_genes.tsv.gz.part", "wt")
    gn_fh.write("event\tcopy\tprotein\tspecies\n")
    rh_fh = gzip.open(out / "roothogs.tsv.gz.part", "wt")
    rh_fh.write("\t".join(["root_id", "roothog", "taxrange", "omamer_roothog", "score", "top_paralog", "genes", "species"]
                           + [f"n_{f}" for f in filters if f != "unfiltered"] + [f"g_{n}" for n in tracked]) + "\n")
    ev_cols = None
    counts = collections.Counter()
    by_origin = collections.Counter()  # (origin, filter, parent, child, column): rootHOGs of omamer or of linclust
    failures, n_events = [], 0
    stats = collections.Counter()

    def collect(res):
        nonlocal ev_cols, n_events
        counts.update(res["counts"])
        stats.update(res["stats"])
        by_origin.update({(res["origin"],) + k: v for k, v in res["counts"].items()})
        failures.extend(res["fail"])
        for r in res["events"]:
            if ev_cols is None:
                ev_cols = list(r)
                ev_fh.write("\t".join(ev_cols) + "\n")
            ev_fh.write("\t".join(str(r[c]) for c in ev_cols) + "\n")
            n_events += 1
        for g in res["genes"]:
            gn_fh.write("\t".join(map(str, g)) + "\n")

    genes = sp_names = taxmap = None
    # one batch queue per origin of the rootHOGs (omamer family, or linclust cluster of proteins without one), so that
    # the counts can be split by origin; pyham's counts add up over any batching
    origins = ("omamer", "linclust")
    pending = {o: {f: [] for f in filters} for o in origins}
    pending_genes = {o: 0 for o in origins}
    batch_no = 0
    tasks = collections.deque()
    import multiprocessing
    ex = cf.ProcessPoolExecutor(max_workers=a.jobs, mp_context=multiprocessing.get_context("spawn"), initializer=_init_worker,
                                initargs=(tree.newick, edges, set(branches), tree.leaves, sister, a.detail_max_species,
                                          a.detail_sample, not a.no_pyham_fix))
    log(f"pyham {pyham.__version__}" + (" as released (phantom genes)" if a.no_pyham_fix else " + pyham_fix.py"))

    def submit(o):
        nonlocal batch_no
        if not any(pending[o].values()):
            return
        batch_no += 1
        xmls = {f: batch_xml(g, genes, sp_names) if g else "" for f, g in pending[o].items()}
        tasks.append(ex.submit(run_batch, (batch_no, o, xmls)))
        pending[o] = {f: [] for f in filters}
        pending_genes[o] = 0
        while len(tasks) >= 2 * a.jobs:
            collect(tasks.popleft().result())

    in_group = {f: collections.Counter() for f in filters}   # genes per species still in a group
    n_root = 0
    for kind, obj in stream_roothogs(a.orthoxml, union_P):
        if kind == "genes":
            genes, sp_names, taxmap = obj
            log(f"gene table: {len(genes):,} genes of {len(sp_names)} species")
            continue
        if obj.tag != NS + "orthologGroup":
            stats["top-level paralogGroup (skipped)"] += 1
            continue
        n_root += 1
        stats["rootHOGs"] += 1
        refs = [r.get("id") for r in obj.iter(NS + "geneRef")]
        sps = [sp_names[i] for i in genes.species(refs)]
        if a.prefilter and not union_P.intersection(sps):
            stats["rootHOGs without genes below the audited parents (skipped)"] += 1
            continue
        stats["rootHOGs audited"] += 1
        el = copy.deepcopy(obj)      # the streamed element is cleared once the loop moves on
        for og in el.iter(NS + "orthologGroup"):   # mark the groups of the orthoXML (FastOMA level = TaxRange)
            tr = og.find(NS + "property[@name='TaxRange']")
            mark = ET.Element(NS + "property", name="DA_TaxRange",
                              value=tr.get("value") if tr is not None else taxmap.get(og.get("taxonId"), ""))
            og.insert(0, mark)
        tax = el.find(NS + "property[@name='DA_TaxRange']")
        host = el.find(NS + "property[@name='OMAmerRootHOG']")
        score = el.find(NS + "score")
        content = [c for c in el if c.tag in (NS + "orthologGroup", NS + "paralogGroup", NS + "geneRef")]
        top_paralog = int(len(content) == 1 and content[0].tag == NS + "paralogGroup")
        gcount = [0] * len(tracked)
        for sp in sps:
            for i in sp_tracked.get(sp, ()):
                gcount[i] += 1
        kept = []
        o = "linclust" if host is not None and "clust" in host.get("value", "") else "omamer"
        for f in filters:
            if f == "unfiltered":
                pending[o][f].append(el)
                in_group[f].update(sps)
                continue
            fe = fastoma_filter(el, thr[f])
            fr = [r.get("id") for r in fe.iter(NS + "geneRef")] if fe is not None else []
            kept.append(str(len(fr)))
            in_group[f].update(sp_names[i] for i in genes.species(fr))
            if fe is not None:
                pending[o][f].append(fe)
        rid = el.get("id")
        rh_fh.write("\t".join([rid, base_id(rid), tax.get("value") if tax is not None else "",
                               host.get("value") if host is not None else "",
                               score.get("value") if score is not None else "", str(top_paralog),
                               str(len(refs)), str(len(set(sps)))] + kept + [str(x) for x in gcount]) + "\n")
        pending_genes[o] += len(refs)
        if pending_genes[o] >= a.batch_genes:
            submit(o)
        if n_root % 50000 == 0:
            log(f"... {n_root:,} rootHOGs read, {batch_no} batches sent, {n_events:,} events")
        if a.max_roots and n_root >= a.max_roots:
            break
    for o in origins:
        submit(o)
    while tasks:
        collect(tasks.popleft().result())
    ex.shutdown()
    ev_fh.close(), gn_fh.close(), rh_fh.close()
    for f in ("events.tsv.gz", "event_genes.tsv.gz", "roothogs.tsv.gz"):
        os.replace(out / (f + ".part"), out / f)
    log(f"pyham done: {batch_no} batches, {n_events:,} duplication events; " + ", ".join(f"{k} {v:,}" for k, v in stats.items()))
    for msg in failures:
        log("FAILED " + msg)

    per_sp = collections.Counter(sp_names[i] for i in genes.all_species())
    for f in filters:
        for sp, n in per_sp.items():
            extra = n - in_group[f][sp]
            if sp in tree.parent and extra > 0 and not a.prefilter:
                counts[(f, tree.parent[sp], sp, "gained")] += extra
                counts[(f, tree.parent[sp], sp, "head_genome_size")] += extra
                by_origin[("no rootHOG", f, tree.parent[sp], sp, "gained")] += extra
                by_origin[("no rootHOG", f, tree.parent[sp], sp, "head_genome_size")] += extra
    with open(out / "branch_counts.tsv", "w") as fh:
        cols = ["retained", "duplicated_tail", "duplicated_head", "lost", "gained", "tail_genome_size", "head_genome_size"]
        fh.write("filter\ttail_node\thead_node\t" + "\t".join(cols) + "\taudited\n")
        for f in filters:
            for p, c, _ in edges:
                vals = [counts[(f, p, c, k)] for k in cols]
                if any(vals):
                    fh.write(f"{f}\t{p}\t{c}\t" + "\t".join(map(str, vals)) + f"\t{int((p, c) in set(branches))}\n")
    with open(out / "branch_counts_by_origin.tsv", "w") as fh:   # the same counts, by origin of the rootHOGs
        fh.write("filter\ttail_node\thead_node\torigin\t" + "\t".join(cols) + "\taudited\n")
        for f in filters:
            for p, c, _ in edges:
                for o in origins + ("no rootHOG",):
                    vals = [by_origin[(o, f, p, c, k)] for k in cols]
                    if any(vals):
                        fh.write(f"{f}\t{p}\t{c}\t{o}\t" + "\t".join(map(str, vals)) + f"\t{int((p, c) in set(branches))}\n")
    ex_found = set()
    if a.examples and Path(a.examples).exists():
        ids = {r.get("protein") for r in csv.DictReader(open(a.examples), delimiter="\t") if r.get("protein")}
        if ids:
            ex_found = {p for p in genes.iter_proteins() if p in ids}
            log(f"examples: {len(ex_found):,} of {len(ids):,} protein ids are in the run")
    del genes

    # ---------------------------------------------------------------- 2. gene-level facts of the events
    enrich(a, out, tree, branches, sister, tracked, ex_found)
    with open(out / "run_info.txt", "w") as fh:
        fh.write(f"orthoxml\t{a.orthoxml}\ntree\t{a.tree}\nroothogs_tsv\t{a.roothogs_tsv}\nhogmaps\t{a.hogmaps}\n"
                 f"proteomes\t{a.proteomes}\noma_shared\t{a.oma_shared}\nfilters\t{','.join(filters)}\n"
                 f"branches\t{','.join(f'{p}>{c}' for p, c in branches)}\nskipped_branches\t{','.join(skipped)}\n"
                 f"batches\t{batch_no}\nfailed_batches\t{len(failures)}\nevents\t{n_events}\nprefilter\t{int(a.prefilter)}\n"
                 f"pyham\t{pyham.__version__}\npyham_fix\t{int(not a.no_pyham_fix)}\n"
                 + "".join(f"stat\t{k}\t{v}\n" for k, v in stats.items()) + f"seconds\t{time.time() - T0:.0f}\n")
    log(f"done: {out}")
    return 1 if failures else 0


def enrich(a, out, tree, branches, sister, tracked, ex_found=frozenset()):
    """per event: input rootHOG, sister genes in other rootHOGs of the same input rootHOG, omamer facts,
    near-identical sequences across copies, OMA orthologs of the copies (OMA proteomes)"""
    events = list(csv.DictReader(opener(out / "events.tsv.gz"), delimiter="\t"))
    genes = collections.defaultdict(lambda: collections.defaultdict(list))   # event -> copy -> [(prot, sp)]
    need = collections.defaultdict(set)                                     # species -> proteins
    for r in csv.DictReader(opener(out / "event_genes.tsv.gz"), delimiter="\t"):
        genes[r["event"]][int(r["copy"])].append((r["protein"], r["species"]))
        need[r["species"]].add(r["protein"])
    log(f"enrichment: {len(events):,} events, {sum(map(len, need.values())):,} proteins with gene lists")
    roots = {}
    tracked_idx = {n: i for i, n in enumerate(tracked)}
    for r in csv.DictReader(opener(out / "roothogs.tsv.gz"), delimiter="\t"):
        roots[r["root_id"]] = r

    # ---- input rootHOG of every rootHOG (RootHOGs.tsv, else the orthoXML property) + OMA check proteins
    oma_rows, oma_by_md5, oma_codes = [], {}, {}
    if a.oma_shared and Path(a.oma_shared).exists():
        for r in csv.DictReader(opener(a.oma_shared), delimiter="\t"):
            oma_by_md5[(r["taxid"], r["md5"])] = r
            oma_codes[r["taxid"]] = r["code"]
    prot_root, root_host = {}, {}
    run_md5 = {}                     # (species, protein) -> md5 for OMA proteomes and example species
    prot_files = species_files(a.proteomes, (".fa", ".fasta", ".fa.gz", ".fasta.gz", ".faa"))
    ex_rows = []
    if a.examples and Path(a.examples).exists():
        ex_rows = list(csv.DictReader(open(a.examples), delimiter="\t"))
    # example proteins: by id when the id is in the run (same proteomes), else by sequence (md5) among the proteins
    # of that species with the same length; every protein of the OMA proteomes is hashed for the OMA check
    ex_by_id, md5_need = {}, collections.defaultdict(set)
    for i, x in enumerate(ex_rows):
        if x.get("protein") and x["protein"] in ex_found:
            ex_by_id[i] = x["protein"]
        else:
            ln = x.get("length", "")
            md5_need[x["taxid"]].add(int(ln) if ln.isdigit() else None)
    for sp in oma_codes:
        md5_need[sp].add(None)
    n_files = 0
    for sp in sorted(s_ for s_ in md5_need if s_ in tree.species):
        f = prot_files.get(sp)
        if f is None:
            continue
        n_files += 1
        lens = md5_need[sp]
        for pid, s_ in read_fasta(f):
            s_ = s_.rstrip("*")
            if None in lens or len(s_) in lens:
                run_md5[(sp, pid)] = md5(s_)
    log(f"md5 of {len(run_md5):,} proteins of {n_files} OMA / example proteomes; {len(ex_by_id):,} examples matched by id")
    wanted = {p for ps in need.values() for p in ps} | {p for (_, p) in run_md5} | set(ex_by_id.values())
    if a.roothogs_tsv and Path(a.roothogs_tsv).exists():
        with opener(a.roothogs_tsv) as fh:
            next(fh)
            for line in fh:
                g, p, host = line.rstrip("\n").split("\t")[:3]
                root_host.setdefault(g, host)
                if p in wanted:
                    prot_root[p] = g
        log(f"RootHOGs.tsv: {len(root_host):,} rootHOGs, {len(prot_root):,} wanted proteins placed")
    host_of = {}
    for rid, r in roots.items():
        host_of[rid] = root_host.get(r["roothog"]) or r["omamer_roothog"] or ""
    by_host = collections.defaultdict(list)
    for rid, h in host_of.items():
        if h:
            by_host[h].append(rid)

    # ---- omamer facts (first hogmap row = rank 1), and the hit filter of the OMArk-style run on every hit: FastOMA
    # places a protein through its first kept hit, and sends it to linclust when no hit is kept
    hm, passes, rank1_ok = {}, {}, {}
    hog_files = species_files(a.hogmaps, ("hogmap",))
    for sp, ps in need.items():
        f = hog_files.get(sp)
        if f is None:
            continue
        with opener(f) as fh:
            head = None
            for line in fh:
                if line.startswith("!"):
                    continue
                p = line.rstrip("\n").split("\t")
                if head is None and p[0] == "qseqid":
                    head = {k: i for i, k in enumerate(p)}
                    continue
                if p[0] in ps and head:
                    def col(k):
                        return p[head[k]] if k in head and head[k] < len(p) else ""
                    if col("hogid") in ("", "N/A"):
                        continue
                    ok = run_rule(col("qseq_overlap"), col("qseqlen"), col("subfamily_medianseqlen"))
                    if p[0] not in hm:
                        hm[p[0]] = (col("hogid").split(".")[0].replace("HOG:", ""), col("family_p"), col("qseq_overlap"),
                                    col("qseqlen"), col("subfamily_medianseqlen"))
                        rank1_ok[p[0]] = ok
                    if ok is not None:
                        passes[p[0]] = passes.get(p[0], False) or ok
    log(f"hogmaps: rank-1 hits of {len(hm):,} event proteins; {sum(passes.values()):,} with a hit kept by the run's rule, "
        f"{sum(1 for p, ok in rank1_ok.items() if ok is False and passes.get(p)):,} of them through a lower-ranked hit")

    # ---- sequences of the event proteins
    seqs = {}
    for sp, ps in need.items():
        f = prot_files.get(sp)
        if f is not None:
            for pid, s in read_fasta(f, ps):
                seqs[pid] = s.upper().rstrip("*")
    log(f"sequences of {len(seqs):,} event proteins")

    # ---- OMA: run protein -> OMA root; OMA root -> run proteins of each OMA proteome
    oma_root_of, oma_members = {}, collections.defaultdict(list)
    for (sp, pid), h in run_md5.items():
        o = oma_by_md5.get((sp, h))
        if o is not None and o.get("roothog"):
            oma_root_of[pid] = o["roothog"]
            oma_members[o["roothog"]].append((pid, sp))

    # ---- proteins that FastOMA's own fragment detection flagged (and ignored) in subHOG inference
    flagged = set()
    if a.fastoma_fragments and Path(a.fastoma_fragments).exists():
        with opener(a.fastoma_fragments) as fh:
            for line in fh:
                if "found fragments:" not in line:
                    continue
                part = line.split("found fragments:", 1)[1].split(" with ", 1)[0]
                for x in re.findall(r"'([^']+)'", part):
                    flagged.add(x.split("||")[0])
        log(f"FastOMA fragment detection: {len(flagged):,} proteins flagged in the infer_subhogs logs")

    # ---- per event
    cols = ["event", "host", "host_roothogs", "sister_same_host_genes", "sister_same_host_top", "omamer_families",
            "copy_family_split", "genes_listed", "with_hogmap", "fp_lt70", "overlap_lt08", "short_lt05", "fail_new_rule",
            "fail_rule_any", "lower_hit_rule",
            "len_ratio_median", "sp_multi", "sp_redundant", "pairs_checked",
            "pairs_near_identical", "pairs_contained", "sup_sp_multi", "sup_sp_redundant", "sup_pairs_checked",
            "sup_pairs_near_identical", "sup_pairs_contained",
            "oma_genes", "oma_roots", "oma_sister_genes", "oma_sister_same_root", "oma_sister_same_host",
            "oma_sister_other_host", "oma_sister_unplaced", "fastoma_fragment_genes", "single_copies_flagged"]
    with gzip.open(out / "event_features.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for e in events:
            ev, P, C = e["event"], e["parent"], e["child"]
            host = host_of.get(e["root_id"], "")
            r = {k: "" for k in cols}
            r["event"], r["host"] = ev, host
            if host:
                others = [x for x in by_host[host] if x != e["root_id"]]
                r["host_roothogs"] = len(others) + 1
                best, tot = None, 0
                for x in others:
                    n = sum(int(roots[x][f"g_{s}"]) for s in sister[(P, C)])
                    tot += n
                    if n and (best is None or n > best[0]):
                        best = (n, x, roots[x]["taxrange"], roots[x]["genes"])
                r["sister_same_host_genes"] = tot
                r["sister_same_host_top"] = f"{best[1]}|{best[2]}|{best[3]}|{best[0]}" if best else ""
            cp = genes.get(ev)
            if cp:
                allg = [x for c in cp.values() for x in c]
                r["genes_listed"] = len(allg)
                fam = [collections.Counter(hm[p][0] for p, _ in cp[j] if p in hm).most_common(1) for j in sorted(cp)]
                fam = [f[0][0] for f in fam if f]
                r["omamer_families"] = ";".join(sorted(set(fam)))
                r["copy_family_split"] = int(len(set(fam)) > 1)
                h = [hm[p] for p, _ in allg if p in hm]
                r["with_hogmap"] = len(h)

                def num(x):
                    try:
                        return float(x)
                    except ValueError:
                        return None
                fp = [num(x[1]) for x in h]
                ov = [num(x[2]) for x in h]
                ql = [(num(x[3]), num(x[4])) for x in h]
                r["fp_lt70"] = sum(1 for x in fp if x is not None and x < 70)
                r["overlap_lt08"] = sum(1 for x in ov if x is not None and x < 0.8)
                r["short_lt05"] = sum(1 for q, m in ql if q and m and q < 0.5 * m)
                r["fail_new_rule"] = sum(1 for x, y in zip(fp, ov) if x is not None and y is not None and (x < 70 or y < 0.8))
                r["fail_rule_any"] = sum(1 for p, _ in allg if p in passes and not passes[p])
                r["lower_hit_rule"] = sum(1 for p, _ in allg if rank1_ok.get(p) is False and passes.get(p))
                rat = sorted(q / m for q, m in ql if q and m)
                r["len_ratio_median"] = round(rat[len(rat) // 2], 3) if rat else ""
                # near-identical sequences of one species in different copies (all copies, and only the copies
                # found in at least two species = supported copies)
                n_sp = {j: len({sp for _, sp in c}) for j, c in cp.items()}
                for tag, use in (("", set(cp)), ("sup_", {j for j, v in n_sp.items() if v >= 2})):
                    per_sp = collections.defaultdict(lambda: collections.defaultdict(list))
                    for j in use:
                        for p, sp in cp[j]:
                            per_sp[sp][j].append(p)
                    multi = {sp: d for sp, d in per_sp.items() if len(d) > 1}
                    n_red = n_pairs = n_ident = n_cont = 0
                    for sp, d in list(multi.items())[:40]:
                        js = sorted(d)
                        red = False
                        for x in range(len(js)):
                            for y in range(x + 1, len(js)):
                                for p1 in d[js[x]][:3]:
                                    for p2 in d[js[y]][:3]:
                                        s1, s2 = seqs.get(p1), seqs.get(p2)
                                        if not s1 or not s2:
                                            continue
                                        n_pairs += 1
                                        if containment(s1, s2) >= 0.9:
                                            red = True
                                            if min(len(s1), len(s2)) / max(len(s1), len(s2)) >= 0.9:
                                                n_ident += 1
                                            else:
                                                n_cont += 1
                        n_red += int(red)
                    r[tag + "sp_multi"], r[tag + "sp_redundant"], r[tag + "pairs_checked"] = len(multi), n_red, n_pairs
                    r[tag + "pairs_near_identical"], r[tag + "pairs_contained"] = n_ident, n_cont
                if flagged:
                    r["fastoma_fragment_genes"] = sum(1 for p, _ in allg if p in flagged)
                    r["single_copies_flagged"] = sum(1 for c in cp.values()
                                                     if len({sp for _, sp in c}) == 1 and any(p in flagged for p, _ in c))
                # OMA: orthologs of the copies' OMA-proteome genes in the sister lineage, and where they are in the run
                sis_sp = set().union(*(tree.leaves[s] for s in sister[(P, C)])) if sister[(P, C)] else set()
                o_roots = {oma_root_of[p] for p, _ in allg if p in oma_root_of}
                r["oma_genes"] = sum(1 for p, _ in allg if p in oma_root_of)
                r["oma_roots"] = ";".join(sorted(o_roots))
                if o_roots:
                    sis = [(p, sp) for o in o_roots for p, sp in oma_members[o] if sp in sis_sp]
                    r["oma_sister_genes"] = len(sis)
                    cnt = collections.Counter()
                    for p, sp in sis:
                        g = prot_root.get(p)
                        if g is None:
                            cnt["unplaced"] += 1
                        elif g == base_id(e["root_id"]):
                            cnt["same_root"] += 1
                        elif root_host.get(g) == host:
                            cnt["same_host"] += 1
                        else:
                            cnt["other_host"] += 1
                    r["oma_sister_same_root"], r["oma_sister_same_host"] = cnt["same_root"], cnt["same_host"]
                    r["oma_sister_other_host"], r["oma_sister_unplaced"] = cnt["other_host"], cnt["unplaced"]
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    log("event_features.tsv.gz written")

    # ---- examples: where the proteins of e.g. a website HOG are in this run
    if ex_rows:
        md5_to_prot = collections.defaultdict(list)
        for (sp, pid), h in run_md5.items():
            md5_to_prot[(sp, h)].append(pid)
        ev_of = collections.defaultdict(set)
        for ev, cp in genes.items():
            for c in cp.values():
                for p, _ in c:
                    ev_of[p].add(ev)
        with open(out / "examples.tsv", "w") as fh:
            fh.write("label\ttaxid\tmd5\tprotein\troothog\troothog_taxrange\troothog_genes\thost\tevents\tmatch\n")
            rid_of_base = {r["roothog"]: rid for rid, r in roots.items()}
            for i, x in enumerate(ex_rows):
                how = "id" if i in ex_by_id else "md5"
                prots = [ex_by_id[i]] if i in ex_by_id else md5_to_prot.get((x["taxid"], x["md5"]), [])
                if not prots:
                    fh.write(f"{x['label']}\t{x['taxid']}\t{x['md5']}\tnot-in-run\t\t\t\t\t\t\n")
                for p in prots:
                    g = prot_root.get(p, "")
                    rid = rid_of_base.get(g, "")
                    rr = roots.get(rid, {})
                    fh.write(f"{x['label']}\t{x['taxid']}\t{x['md5']}\t{p}\t{g or 'unplaced'}\t{rr.get('taxrange', '')}\t"
                             f"{rr.get('genes', '')}\t{root_host.get(g, '')}\t{';'.join(sorted(ev_of.get(p, ())))}\t{how}\n")
        log("examples.tsv written")


if __name__ == "__main__":
    sys.exit(main())
