#!/usr/bin/env python
"""Re-root the rootHOGs of a FastOMA orthoXML at their supported level.

A rootHOG sits at the last common ancestor of its species, so a few proteins of distant lineages
(e.g. one SAR protein in a holozoan family) put a family at the root of the species tree. The
supported level is the rule of root_balance.py (the analysis kit, README 3.23): from the
rootHOG's level (TaxRange) down, the dominant child is the child lineage with most species with
members; the level is supported when the other children together have members in at least
--min-frac of their species and in at least --min-species species (all of them, when they have
fewer); otherwise the HOG goes down into the dominant child, until a supported level or a species.

A rootHOG whose supported level is lower than its level is cut there, and no gene is lost:
  - the members outside the supported clade are detached: a whole subHOG becomes a rootHOG of its
    own (id <root>.r<k>_<taxon>, property SplitFrom; re-rooted the same way), a single gene becomes
    a singleton (in no HOG), a paralogGroup is split into its members;
  - in what is left, a group with one member is replaced by that member (as FastOMA writes HOGs), a
    subHOG at the level of its parent group is merged into it, and every group whose genes changed
    gets a new level (TaxRange, taxonId) and CompletenessScore = its species / the species of that
    level (FastOMA's definition, 4 decimals), so that the completeness filter can be applied
    afterwards. The level is the one pyham gives the group with pyham_fix.py (the duplication fix
    of the figures and of dup_audit.py): the last common ancestor of its children, or the parent of
    the one level they all share; one level up when the copies of a duplication span it (their
    single ancestor is above; 1.1 only did so when one copy spanned it, as pyham 1.2.0 without the
    fix). Like FastOMA's, these TaxRanges are above the level of every child, also once the filter
    has removed some: pyham 1.2.0 fails on a top-level group whose children all sit at its TaxRange;
  - the rootHOG keeps its number, with the taxon of its new level (HOG:0546261_1 ->
    HOG:0546261_<taxon>), and gets a property RerootedFrom = its old id; if its supported level is a
    species, it dissolves into singletons.
So a rootHOG left with only a duplication at its top sits one level above its supported level, as
FastOMA writes such HOGs. RootHOGs with no gene outside their supported clade keep their genes and
structure (a rootHOG of one species, e.g. in-paralogs, dissolves); so do top-level paralogGroups
(root_balance.py skips them). Since 1.2 such a rootHOG, and a subHOG that becomes a rootHOG as it is,
gets the level pyham gives it when its TaxRange is another one (property RelevelledFrom = its old id;
report column relevelled): FastOMA writes most duplication-topped rootHOGs one level above their
copies, as pyham places them, but some far above (run of 2026-11-01: 3,519 of 5,641, 950 of them at
the root, e.g. 2,344 choanozoan genes at internal_0). pyham ignores the TaxRange; the website (pyoma)
and the completeness filter read it, the latter through a CompletenessScore taken over the wrong clade.
--no-duplication-fix gives the levels of 1.1. The header (species and genes, taxonomy, scores) is copied byte for
byte; the groups are written as FastOMA writes them (default namespace, two-space indentation).

    python orthoxml_reroot.py --orthoxml FastOMA_HOGs.orthoxml --tree species_tree_checked.nwk \\
        --out rerooted/FastOMA_HOGs.orthoxml --report rerooted/reroot_report.tsv.gz
    python orthoxml_reroot.py ... --filter 0.3 0.2    # also <out>_filt_0.3.orthoxml ... (FastOMA's
                                                       # completeness filter, orthoxml_filter.py)

--tree is the species tree of the run (root_balance.py's input, for identical levels); without it,
the <taxonomy> of the orthoXML is used. The report has one row per input rootHOG: the columns of
root_balance.py, then action (unchanged / rerooted / dissolved), new_id, new_level, genes_kept,
split_off (rootHOGs made from its members), singletons. <out>.json holds the parameters and counts.
Needs lxml (and ete3 with --tree). The file is streamed: memory = the gene -> species map
(~100 bytes per gene, ~4 GB for 34 M genes) + one rootHOG.

Copies: eukaryoma_paper_figure_generation/cluster/orthoxml_reroot.py (Figs 2-4; tested by
tests/smoke_test.py there) and the analysis kit/orthoxml_reroot.py (run by reroot.sh).
"""
from __future__ import annotations

import argparse
import bisect
import datetime as dt
import gzip
import json
import re
import sys
import time
from pathlib import Path

__version__ = "1.2"

NS = "{http://orthoXML.org/2011/}"
OG, PG, GENEREF = NS + "orthologGroup", NS + "paralogGroup", NS + "geneRef"
SCORE, PROP = NS + "score", NS + "property"
MEMBER = (OG, PG, GENEREF)
REPORT_COLS = ["hog_id", "level", "completeness", "genes", "species", "dominant_child",
               "other_children_species_with_members", "other_children_species", "supported_level",
               "steps_down", "species_outside_supported", "genes_outside_supported", "children_with_members",
               "action", "new_id", "new_level", "genes_kept", "split_off", "singletons", "relevelled"]


def strip_suffix(hog_id: str) -> str:
    """HOG:0546261_1 -> HOG:0546261 (FastOMA appends the taxon id of the HOG's level)."""
    return re.sub(r"_\d+$", "", hog_id or "")


def prop_value(el, name):
    return next((p.get("value") for p in el.iterchildren(PROP) if p.get("name") == name), None)


# ---- species tree ------------------------------------------------------------------------------
class Taxonomy:
    """Nodes in tree order; leaves numbered depth-first, so that a clade is an interval [lo, hi)."""

    def __init__(self):
        self.name, self.parent, self.children = [], [], []

    def add(self, name, parent=-1) -> int:
        i = len(self.name)
        self.name.append(str(name or ""))
        self.parent.append(parent)
        self.children.append([])
        if parent >= 0:
            self.children[parent].append(i)
        return i

    def finish(self) -> "Taxonomy":
        n = len(self.name)
        self.lo, self.hi, self.depth = [0] * n, [0] * n, [0] * n
        order, stack = [], [0]
        while stack:
            i = stack.pop()
            order.append(i)
            stack.extend(reversed(self.children[i]))
        self.leaf_node = []
        for i in order:
            if self.parent[i] >= 0:
                self.depth[i] = self.depth[self.parent[i]] + 1
            if not self.children[i]:
                self.lo[i] = len(self.leaf_node)
                self.hi[i] = self.lo[i] + 1
                self.leaf_node.append(i)
        for i in reversed(order):
            if self.children[i]:
                self.lo[i] = self.lo[self.children[i][0]]
                self.hi[i] = self.hi[self.children[i][-1]]
        self.node = {}
        for i in order:  # names are unique in FastOMA's trees
            self.node.setdefault(self.name[i], i)
        self.leaf_of = {self.name[i]: self.lo[i] for i in self.leaf_node}
        return self

    @classmethod
    def from_newick(cls, path) -> "Taxonomy":
        from ete3 import Tree
        t = Tree(str(path), format=1)
        tax, ids = cls(), {}
        for nd in t.traverse("preorder"):
            ids[nd] = tax.add(nd.name, ids[nd.up] if nd.up is not None else -1)
        return tax.finish()

    def size(self, i) -> int:
        return self.hi[i] - self.lo[i]

    def is_leaf(self, i) -> bool:
        return not self.children[i]

    def lca(self, leaves_sorted) -> int:
        """Last common ancestor of a sorted list of leaf numbers."""
        i, last = self.leaf_node[leaves_sorted[0]], leaves_sorted[-1]
        while self.hi[i] <= last:
            i = self.parent[i]
        return i

    def mrca(self, nodes) -> int:
        """Last common ancestor of tree nodes."""
        return self.lca([min(self.lo[n] for n in nodes), max(self.hi[n] for n in nodes) - 1])


# ---- re-rooting --------------------------------------------------------------------------------
class Rerooter:
    def __init__(self, tax: Taxonomy, taxon_id: dict, gene_sp: dict, sp_leaf: list, min_frac=0.05, min_species=2,
                 duplication_fix=True):
        self.tax, self.taxon_id = tax, taxon_id
        self.gene_sp, self.sp_leaf = gene_sp, sp_leaf   # gene id -> species number -> leaf number
        self.min_frac, self.min_species = min_frac, min_species
        self.duplication_fix = duplication_fix          # levels as pyham with pyham_fix.py gives them (1.2)
        self.counts = {"level_above_supported": 0,     # kept HOGs placed above their supported level: a duplication's
                                                       # copies span it (their single ancestor is above)
                       "level_differs_other": 0,       # kept HOGs at another level than their supported one (expect 0)
                       "same_level_groups_merged": 0,  # a subHOG at the level of its parent group, merged into it
                       "relevelled_unchanged": 0,      # rootHOGs copied with their genes whose TaxRange was not the
                                                       # genome pyham gives them (FastOMA's duplication-topped HOGs
                                                       # written more than one level above their copies)
                       "relevelled_split_off": 0}      # the same for subHOGs that became rootHOGs as they were

    def leaf(self, generef) -> int:
        try:
            return self.sp_leaf[self.gene_sp[generef.get("id")]]
        except KeyError:
            raise ValueError(f"geneRef {generef.get('id')} is not declared in the <species> of the orthoXML") from None

    def species(self, el) -> list[int]:
        return sorted({self.leaf(g) for g in el.iter(GENEREF)})

    def supported(self, level, sp):
        """As root_balance.py: (supported node or None, steps down, (dominant child, other children
        species with members, other children species, children with members)) for species sp."""
        tax = self.tax
        n = tax.node.get(level)
        if n is None:
            return None, 0, ("", 0, 0, "")
        steps, first = 0, None
        while not tax.is_leaf(n):
            cover = [(bisect.bisect_left(sp, tax.hi[c]) - bisect.bisect_left(sp, tax.lo[c]), tax.size(c), c)
                     for c in tax.children[n]]
            cover.sort(key=lambda x: (-x[0], -x[1]))
            dom = cover[0][2]
            rest_with, rest_all = sum(c[0] for c in cover[1:]), sum(c[1] for c in cover[1:])
            if first is None:
                first = (tax.name[dom], rest_with, rest_all,
                         ";".join(f"{tax.name[c[2]]}:{c[0]}/{c[1]}" for c in cover if c[0])[:400])
            if rest_with >= max(self.min_frac * rest_all, min(self.min_species, rest_all)):  # small sides: all species
                break
            n, steps = dom, steps + 1
        return n, steps, first or ("", 0, 0, "")

    # ---- XML ----
    @staticmethod
    def add_property(el, name, value):
        """After the last score/property child (orthoXML order: scores, properties, members)."""
        k = 0
        for i, c in enumerate(el):
            if c.tag in (SCORE, PROP):
                k = i + 1
        p = el.makeelement(PROP, {"name": name, "value": value})
        el.insert(k, p)
        return p

    # pyham (1.2.0) gives an orthologGroup a genome from its children: their last common ancestor, or the
    # parent of the one genome they all share (a duplication whose copies span it: the copies' single
    # ancestor is above), unless its TaxRange is that genome, when it merges the group into its parent.
    # A top-level group has no parent: pyham 1.2.0 then fails ("'NoneType' object has no attribute
    # 'children'"). FastOMA's TaxRanges are above the genome of every child, so this never happens there.
    def _pyham_children(self, el, dup=False):
        out = []
        for c in el:
            if c.tag == PG:
                out += self._pyham_children(c, True)
            elif c.tag in (OG, GENEREF):
                out.append((c, dup))
        return out

    def pyham_genome(self, el, own_taxrange=True):
        """(the genome pyham gives the group, or None if pyham merges it into its parent; [(genome of each of
        its children, from a duplication)]). own_taxrange=False: as if it had no TaxRange (one we set).
        With pyham_fix.py (the duplication fix the figures and dup_audit.py apply), a group is at least at the
        genome of every duplication among its children: pyham's DuplicationNode.MRCA, one level above the last
        common ancestor of the duplication's copies (a paralogGroup with the paralogGroups nested directly in
        it, as pyham's parser groups them). So a group whose copies span its own genome goes one level up."""
        tax, kids, spans = self.tax, [], []

        def walk(node, open_dups):
            for c in node:
                if c.tag == PG:
                    if not open_dups:   # pyham: a paralogGroup directly in a paralogGroup is the same duplication
                        spans.append([])
                    walk(c, open_dups or [len(spans) - 1])
                    continue
                if c.tag == GENEREF:
                    gs = [tax.leaf_node[self.leaf(c)]]
                    kids.append((gs[0], bool(open_dups)))
                elif c.tag == OG:
                    g, sub = self.pyham_genome(c)
                    if g is None:
                        gs = [x for x, _ in sub]
                        kids.extend((x, bool(open_dups) or d) for x, d in sub)
                    else:
                        gs = [g]
                        kids.append((g, bool(open_dups)))
                else:
                    continue
                for i in open_dups:
                    spans[i].extend(gs)

        walk(el, [])
        nodes = {g for g, _ in kids}
        if len(nodes) == 1:
            g = next(iter(nodes))
            if own_taxrange and prop_value(el, "TaxRange") == tax.name[g]:
                return None, kids
            return tax.parent[g], kids
        g = tax.mrca(nodes)
        if self.duplication_fix and tax.parent[g] >= 0 and any(s and tax.mrca(set(s)) == g for s in spans):
            g = tax.parent[g]   # a duplication's copies span the group's genome: their single ancestor is above
        return g, kids

    def level_of(self, el) -> int:
        """The level of a group we changed: member orthologGroups at the group's own (pyham) level are merged
        into it; the level is pyham's genome for the group, one level up if a copy of a duplication spans
        it. So the TaxRange is above the genome of every child, also after the completeness filter has
        removed some, and pyham never merges a top-level group."""
        while True:
            g, kids = self.pyham_genome(el, own_taxrange=False)
            same = [c for c in el if c.tag == OG and self.pyham_genome(c)[0] == g]
            if not same:
                break
            for c in same:
                k = el.index(c)
                members = [m for m in c if m.tag in MEMBER]
                el.remove(c)
                for j, m in enumerate(members):
                    el.insert(k + j, m)
            self.counts["same_level_groups_merged"] += len(same)
        if g >= 0 and any(k == g for k, _ in kids) and self.tax.parent[g] >= 0:
            g = self.tax.parent[g]
        return g

    def relevel(self, el) -> bool:
        """A group copied with its genes as the top of a rootHOG: if its TaxRange is not the genome pyham gives it
        (pyham ignores the TaxRange, the website and the completeness filter read it), set the level pyham gives
        it (TaxRange, taxonId, id suffix, CompletenessScore). The groups inside are not touched."""
        g, _ = self.pyham_genome(el, own_taxrange=False)
        if g < 0:   # copies spanning the root: the root
            g = 0
        if prop_value(el, "TaxRange") == self.tax.name[g]:
            return False
        self._set_level(el, g, self.species(el))
        return True

    def _set_level(self, el, node, sp, new_id=None):
        tax = self.tax
        name = tax.name[node]
        tid = self.taxon_id.get(name)
        sc = next((s for s in el.iterchildren(SCORE) if s.get("id") == "CompletenessScore"), None)
        if sc is None:
            sc = el.makeelement(SCORE, {"id": "CompletenessScore"})
            el.insert(0, sc)
        sc.set("value", str(round(len(sp) / tax.size(node), 4)))
        tr = next((p for p in el.iterchildren(PROP) if p.get("name") == "TaxRange"), None)
        if tr is None:
            tr = self.add_property(el, "TaxRange", name)
        tr.set("value", name)
        if tid is not None:
            el.set("taxonId", str(tid))
        elif "taxonId" in el.attrib:
            del el.attrib["taxonId"]
        if new_id is None and el.get("id") and tid is not None:
            new_id = re.sub(r"_\d+$", f"_{tid}", el.get("id"))
        if new_id:
            el.set("id", new_id)

    def relabel(self, el, sp=None, new_id=None) -> int:
        """Level (TaxRange, taxonId, id suffix) and CompletenessScore of a group we changed; returns the level."""
        sp = self.species(el) if sp is None else sp
        node = self.level_of(el)
        if node < 0:   # the children span the root of the tree: the root
            node = 0
        self._set_level(el, node, sp, new_id)
        return node

    def cut(self, top, node):
        """Keep in `top` the genes of the clade of `node`: (top or None if nothing is inside,
        detached elements, orthologGroups of top that kept genes and lost some)."""
        lo, hi = self.tax.lo[node], self.tax.hi[node]
        flags = {}

        def mark(el):
            if el.tag == GENEREF:
                inside = lo <= self.leaf(el) < hi
                r = (inside, not inside)
            else:
                a = b = False
                for c in el:
                    if c.tag in MEMBER:
                        x, y = mark(c)
                        a, b = a or x, b or y
                r = (a, b)
            flags[el] = r
            return r

        detached, changed = [], []

        def prune(el):
            for c in list(el):
                if c.tag not in MEMBER:
                    continue
                inside, outside = flags[c]
                if not inside:
                    el.remove(c)
                    detached.append(c)
                elif outside:
                    new = prune(c)
                    if new is not c:
                        el.replace(c, new)
            members = [c for c in el if c.tag in MEMBER]
            if el is not top and len(members) == 1:
                return members[0]   # a group of one member is that member (FastOMA writes no such group)
            if el.tag == OG:
                changed.append(el)
            return el

        if not mark(top)[0]:
            return None, [top], []
        prune(top)
        return top, detached, changed

    def process(self, root, out: list) -> dict:
        """One top-level orthologGroup: appends the rootHOGs to write to `out`; returns the report row."""
        rid = root.get("id") or ""
        level = prop_value(root, "TaxRange")
        score = next((s.get("value") for s in root.iterchildren(SCORE) if s.get("id") == "CompletenessScore"), "")
        genes = list(root.iter(GENEREF))
        leaves = [self.leaf(g) for g in genes]
        sp = sorted(set(leaves))
        node, steps, (dom, rest_with, rest_all, children) = self.supported(level, sp)
        if node is None:
            sup, sp_out, g_out = level, 0, 0
        else:
            sup, lo, hi = self.tax.name[node], self.tax.lo[node], self.tax.hi[node]
            sp_out = sum(1 for s in sp if not lo <= s < hi)
            g_out = sum(1 for s in leaves if not lo <= s < hi)
        row = {"hog_id": rid, "level": level, "completeness": score, "genes": len(genes), "species": len(sp),
               "dominant_child": dom, "other_children_species_with_members": rest_with,
               "other_children_species": rest_all, "supported_level": sup, "steps_down": steps,
               "species_outside_supported": sp_out, "genes_outside_supported": g_out,
               "children_with_members": children}
        if steps == 0 or (g_out == 0 and not self.tax.is_leaf(node)):  # TaxRange above its genes, all inside
            # the supported clade: as FastOMA writes a duplication at the top (a species alone: dissolved below).
            # Its genes stay; its level becomes the genome pyham gives it when FastOMA wrote another (1.2).
            moved = self.duplication_fix and self.relevel(root)
            if moved:
                self.add_property(root, "RelevelledFrom", rid)
                self.counts["relevelled_unchanged"] += 1
            out.append(root)
            row.update(action="unchanged", new_id=root.get("id"), new_level=prop_value(root, "TaxRange"),
                       genes_kept=len(genes), split_off=0, singletons=0, relevelled=int(bool(moved)))
            return row
        acc = {"k": 0, "split_off": 0, "singletons": 0}
        row["relevelled"] = 0
        main = self.reroot(root, node, strip_suffix(rid), rid, out, acc, main=True)
        if main is None:
            row.update(action="dissolved", new_id="", new_level="", genes_kept=0)
        else:
            row.update(action="rerooted", new_id=main.get("id"), new_level=prop_value(main, "TaxRange"),
                       genes_kept=sum(1 for _ in main.iter(GENEREF)))
        row.update(split_off=acc["split_off"], singletons=acc["singletons"])
        return row

    def reroot(self, top, node, base, origin, out, acc, main):
        """Cut `top` at `node`, append what is left (if it is still a HOG) and the split-off HOGs to out.
        `main`: the rootHOG itself (keeps its number) or a part split off from it (<base>.r<k>)."""
        tax = self.tax
        kept, detached, changed = self.cut(top, node)
        result = None
        if kept is not None and tax.is_leaf(node):   # supported at a species: its genes are singletons
            acc["singletons"] += sum(1 for _ in kept.iter(GENEREF))
            kept = None
        dropped = {top}
        while kept is not None:
            members = [c for c in kept if c.tag in MEMBER]
            if len(members) == 1 and members[0].tag == GENEREF:
                acc["singletons"] += 1
                kept = None
            elif len(members) == 1 and members[0].tag == OG:   # the group is its only subHOG (also a chain
                sub = members[0]                               # of one-member groups left by a filter)
                for p in list(kept.iterchildren(PROP)):   # keep e.g. OMAmerRootHOG
                    if p.get("name") != "TaxRange" and prop_value(sub, p.get("name")) is None:
                        self.add_property(sub, p.get("name"), p.get("value"))
                dropped.add(kept)
                kept = sub
                continue
            break
        if kept is not None:
            for g in changed:   # inner groups first (post-order)
                if g is not kept and g not in dropped:
                    self.relabel(g)
            sp = self.species(kept)
            if main:
                new_id = base
            else:
                acc["k"] += 1
                acc["split_off"] += 1
                new_id = f"{base}.r{acc['k']}"
            lvl = self.relabel(kept, sp, new_id)
            tid = self.taxon_id.get(tax.name[lvl])
            kept.set("id", f"{new_id}_{tid}" if tid is not None else (new_id if not main else origin))
            if lvl != node:
                above = tax.lo[lvl] <= tax.lo[node] and tax.hi[node] <= tax.hi[lvl]
                self.counts["level_above_supported" if above else "level_differs_other"] += 1
            self.add_property(kept, "RerootedFrom" if main else "SplitFrom", origin)
            out.append(kept)
            result = kept
        for el in detached:
            self.settle(el, base, origin, out, acc)
        return result

    def settle(self, el, base, origin, out, acc):
        """A detached element: a gene is a singleton, a paralogGroup splits into its members, an
        orthologGroup is a rootHOG of its own, re-rooted the same way."""
        if el.tag == GENEREF:
            acc["singletons"] += 1
            return
        if el.tag == PG:
            for c in list(el):
                if c.tag in MEMBER:
                    self.settle(c, base, origin, out, acc)
            return
        level = prop_value(el, "TaxRange")
        sp = self.species(el)
        node, steps, _ = self.supported(level, sp)
        if steps and (self.tax.is_leaf(node) or any(not self.tax.lo[node] <= x < self.tax.hi[node] for x in sp)):
            self.reroot(el, node, base, origin, out, acc, main=False)
            return
        acc["k"] += 1
        acc["split_off"] += 1
        if self.duplication_fix and self.relevel(el):
            self.counts["relevelled_split_off"] += 1
            level = prop_value(el, "TaxRange")
        tid = self.taxon_id.get(level)
        el.set("id", f"{base}.r{acc['k']}" + (f"_{tid}" if tid is not None else ""))
        self.add_property(el, "SplitFrom", origin)
        out.append(el)


# ---- streaming ---------------------------------------------------------------------------------
def _attr(v: str) -> str:
    return v.replace("&", "&amp;").replace("<", "&lt;").replace('"', "&quot;").replace("\n", "&#10;")


def serialize(el, depth=2, out=None) -> list:
    """The group as FastOMA writes it: default namespace (no prefix), two spaces per level. (lxml
    re-declares the namespace with generated prefixes on elements moved between trees.)"""
    out = [] if out is None else out
    tag = el.tag.rpartition("}")[2]
    pad = "  " * depth
    attrs = "".join(f' {k.rpartition("}")[2]}="{_attr(v)}"' for k, v in el.attrib.items())
    kids = [c for c in el if isinstance(c.tag, str)]
    text = (el.text or "").strip()
    if kids:
        out.append(f"{pad}<{tag}{attrs}>\n")
        for c in kids:
            serialize(c, depth + 1, out)
        out.append(f"{pad}</{tag}>\n")
    elif text:
        out.append(f"{pad}<{tag}{attrs}>{_attr(text)}</{tag}>\n")
    else:
        out.append(f"{pad}<{tag}{attrs}/>\n")
    return out


def _copy_header(fi, fo):
    """The bytes up to and including <groups> (species, taxonomy, score definitions), unchanged."""
    buf, tag = b"", b"<groups>"
    while True:
        chunk = fi.read(1 << 22)
        if not chunk:
            raise ValueError("no <groups> element")
        buf += chunk
        k = buf.find(tag)
        if k >= 0:
            fo.write(buf[: k + len(tag)] + b"\n")
            return
        fo.write(buf[: -len(tag)])
        buf = buf[-len(tag):]


def reroot_orthoxml(src, dest, tree=None, min_frac=0.05, min_species=2, report=None, log_every=200_000,
                    duplication_fix=True) -> dict:
    """Write the re-rooted orthoXML of src to dest (+ dest.json, + the report); returns the counts."""
    from lxml import etree
    src, dest = Path(src), Path(dest)
    t0 = time.time()
    rule_tax = Taxonomy.from_newick(tree) if tree else None
    xml_tax, stack, taxon_id = Taxonomy(), [], {}
    species_names, gene_sp = [], {}
    stats = {"version": __version__, "orthoxml": str(src), "orthoxml_bytes": src.stat().st_size,
             "orthoxml_mtime": dt.datetime.fromtimestamp(src.stat().st_mtime).isoformat(timespec="seconds"),
             "tree": str(tree) if tree else "the <taxonomy> of the orthoXML",
             "min_frac": min_frac, "min_species": min_species, "duplication_fix": duplication_fix,
             "root_hogs_in": 0, "unchanged": 0, "rerooted": 0, "dissolved": 0, "split_off": 0, "singletons": 0,
             "root_hogs_out": 0, "top_level_paralog_groups": 0, "generefs_in": 0, "generefs_out": 0}
    rr = None
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    rep = rep_tmp = None
    if report:
        report = Path(report)
        report.parent.mkdir(parents=True, exist_ok=True)
        rep_tmp = report.with_name(report.name + ".part")
        rep = gzip.open(rep_tmp, "wt") if report.name.endswith(".gz") else open(rep_tmp, "w")
        rep.write("\t".join(REPORT_COLS) + "\n")
    with open(src, "rb") as fi, open(tmp, "wb") as fo:
        _copy_header(fi, fo)
        cur = -1
        for ev, el in etree.iterparse(str(src), events=("start", "end"),
                                      tag=(NS + "species", NS + "gene", NS + "taxon", OG, PG)):
            tag = el.tag
            if tag == NS + "gene":
                if ev == "end":
                    gene_sp[el.get("id")] = cur
                    el.clear()
                    while el.getprevious() is not None:
                        del el.getparent()[0]
                continue
            if tag == NS + "species":
                if ev == "start":
                    species_names.append(el.get("name"))
                    cur = len(species_names) - 1
                else:
                    el.clear()
                    while el.getprevious() is not None:
                        del el.getparent()[0]
                continue
            if tag == NS + "taxon":
                if ev == "start":
                    stack.append(xml_tax.add(el.get("name"), stack[-1] if stack else -1))
                    if el.get("id") is not None:
                        taxon_id.setdefault(str(el.get("name")), el.get("id"))
                else:
                    stack.pop()
                continue
            if ev == "start":
                continue
            parent = el.getparent()
            if parent is None or parent.tag != NS + "groups":
                continue  # nested group: handled with its rootHOG
            if rr is None:
                rr = _rerooter(rule_tax, xml_tax, taxon_id, species_names, gene_sp, min_frac, min_species, stats,
                               duplication_fix)
            stats["root_hogs_in"] += 1
            stats["generefs_in"] += sum(1 for _ in el.iter(GENEREF))
            parent.remove(el)  # out of the parsed document, so that it stays small
            out = []
            if tag == PG:
                stats["top_level_paralog_groups"] += 1
                out.append(el)
            else:
                if not stats.get("taxonomy_in_orthoxml"):
                    for g in el.iter(OG):  # no <taxonomy>: learn the taxon ids from the groups
                        if g.get("taxonId") is not None and prop_value(g, "TaxRange") is not None:
                            taxon_id.setdefault(prop_value(g, "TaxRange"), g.get("taxonId"))
                row = rr.process(el, out)
                for k in ("split_off", "singletons"):
                    stats[k] += row[k]
                stats[row["action"]] += 1
                if rep is not None:
                    rep.write("\t".join(str(row[c]) for c in REPORT_COLS) + "\n")
            for x in out:
                stats["generefs_out"] += sum(1 for _ in x.iter(GENEREF))
                stats["root_hogs_out"] += 1
                fo.write("".join(serialize(x)).encode())
            if log_every and stats["root_hogs_in"] % log_every == 0:
                print(f"  reroot: {stats['root_hogs_in']:,} rootHOGs read, {stats['rerooted']:,} re-rooted "
                      f"({time.time() - t0:.0f} s)", flush=True)
        fo.write(b"  </groups>\n</orthoXML>\n")
    if rep is not None:
        rep.close()
    stats["genes_declared"] = len(gene_sp)
    stats.update(rr.counts if rr is not None else {})
    stats["seconds"] = round(time.time() - t0)
    if stats["generefs_in"] != stats["generefs_out"] + stats["singletons"]:
        raise AssertionError(f"genes lost: {stats}")
    if rep is not None:
        rep_tmp.rename(report)
    tmp.rename(dest)
    Path(f"{dest}.json").write_text(json.dumps(stats, indent=2) + "\n")
    return stats


def _rerooter(rule_tax, xml_tax, taxon_id, species_names, gene_sp, min_frac, min_species, stats,
              duplication_fix=True) -> Rerooter:
    """At the first group: the tree of the rule, and the species -> leaf numbers."""
    stats["taxonomy_in_orthoxml"] = bool(xml_tax.name)
    if rule_tax is None:
        if not xml_tax.name:
            raise ValueError("the orthoXML has no <taxonomy>: give the species tree with --tree")
        tax = xml_tax.finish()
    else:
        tax = rule_tax
        if xml_tax.name:
            names = set(xml_tax.name) - {""}
            stats["taxonomy_names_not_in_tree"] = len(names - set(tax.name))
            stats["tree_names_not_in_taxonomy"] = len(set(tax.name) - {""} - names)
    missing = [s for s in species_names if s not in tax.leaf_of]
    if missing:
        raise ValueError(f"{len(missing)} species of the orthoXML are not leaves of the tree, e.g. {missing[:5]}")
    return Rerooter(tax, taxon_id, gene_sp, [tax.leaf_of[s] for s in species_names], min_frac, min_species,
                    duplication_fix)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orthoxml", required=True, help="FastOMA_HOGs.orthoxml of the run")
    ap.add_argument("--out", required=True, help="the re-rooted orthoXML")
    ap.add_argument("--tree", help="species tree of the run (species_tree_checked.nwk); default: the orthoXML's <taxonomy>")
    ap.add_argument("--report", help="per rootHOG TSV (.gz to compress)")
    ap.add_argument("--min-frac", type=float, default=0.05)
    ap.add_argument("--min-species", type=int, default=2)
    ap.add_argument("--filter", type=float, nargs="*", default=[], metavar="THR",
                    help="also write <out>_filt_<THR>.orthoxml, completeness-filtered after re-rooting")
    ap.add_argument("--filter-mode", default="fastoma", choices=["fastoma", "score"], help="see orthoxml_filter.py")
    ap.add_argument("--no-duplication-fix", action="store_true",
                    help="levels as pyham 1.2.0 gives them without pyham_fix.py, and unchanged rootHOGs keep FastOMA's "
                         "TaxRange (version 1.1)")
    ap.add_argument("--version", action="version", version=__version__)
    a = ap.parse_args(argv)
    stats = reroot_orthoxml(a.orthoxml, a.out, a.tree, a.min_frac, a.min_species, a.report,
                            duplication_fix=not a.no_duplication_fix)
    print(json.dumps(stats, indent=2))
    if a.filter:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from orthoxml_filter import filter_orthoxml
        for thr in a.filter:
            dest = Path(f"{a.out}_filt_{thr}.orthoxml")
            fs = filter_orthoxml(a.out, dest, thr, a.filter_mode)
            Path(f"{dest}.json").write_text(json.dumps(fs, indent=2) + "\n")
            print(f"filter {thr}: rootHOGs {fs['root_hogs_in']:,} -> {fs['root_hogs_out']:,} -> {dest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
