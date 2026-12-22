#!/usr/bin/env python
"""Completeness filter of a FastOMA orthoXML, computed from the original file.

FastOMA stores a CompletenessScore in every (sub)HOG of FastOMA_HOGs.orthoxml (fraction of the
species below the HOG's level that have a gene in it). The filter removes the HOGs scoring below a
threshold. It streams the file (one root HOG in memory at a time), so it needs neither the
pre-made FastOMA_HOGs.orthoxml_filt_<thr>.orthoxml files nor a DOM of the whole orthoXML.

mode 'fastoma' (default) gives the same groups as FastOMA's own filter (FastOMA/zoo/hog/
  filter_orthoxml.py, run by utils/filter_orthoxml_completeness.py), i.e. the same content as the
  _filt_<thr>.orthoxml files of earlier analyses:
    1. every orthologGroup whose CompletenessScore is below the threshold is removed, with
       everything below it (its genes are then in no HOG);
    2. a parent (orthologGroup or paralogGroup) left without any orthologGroup child is removed
       too, even if it still holds genes or its own score passes; this repeats up the tree.
mode 'score': only rule 1.

    python pipeline/02_hogs_ancestral_genomes/orthoxml_filter.py FastOMA_HOGs.orthoxml 0.3 out.orthoxml [--mode score]

Copies: eukaryoma_paper_figure_generation/cluster/orthoxml_filter.py (Figs 2-4) and
the analysis kit/orthoxml_filter.py (used by orthoxml_reroot.py --filter).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

NS = "{http://orthoXML.org/2011/}"
OG, PG, SCORE, GENEREF = NS + "orthologGroup", NS + "paralogGroup", NS + "score", NS + "geneRef"


def _low(group, threshold) -> bool:
    """FastOMA's HOGFilter: the first <score> child, CompletenessScore below the threshold."""
    s = group.find(SCORE)
    return s is not None and s.get("id") == "CompletenessScore" and threshold > float(s.get("value"))


def filter_root(root_hog, threshold: float, mode: str = "fastoma") -> tuple[bool, int, int]:
    """Filter one root HOG in place. Returns (root kept, groups removed by score, removed as emptied parents)."""
    from lxml import etree
    wrapper = etree.Element(NS + "groups")  # stands for <groups>; FastOMA's rules never cross root HOGs
    wrapper.append(root_hog)
    to_rem = [g for g in root_hog.iter(OG) if _low(g, threshold)]
    n_score, n_parent = len(to_rem), 0
    i = 0
    while i < len(to_rem):
        h = to_rem[i]
        i += 1
        parent = h.getparent()
        if parent is None:  # already detached with an ancestor
            continue
        parent.remove(h)
        if mode == "fastoma" and parent is not wrapper and not any(c.tag == OG for c in parent):
            to_rem.append(parent)
            n_parent += 1
    kept = root_hog.getparent() is wrapper
    if kept:
        wrapper.remove(root_hog)
    return kept, n_score, n_parent


def filter_orthoxml(src, dest, threshold: float, mode: str = "fastoma", log_every: int = 200_000) -> dict:
    """Write the filtered orthoXML of src to dest; returns counts."""
    from lxml import etree
    if mode not in ("fastoma", "score"):
        raise ValueError(f"unknown filter mode {mode!r}")
    src, dest = Path(src), Path(dest)
    stats = {"threshold": threshold, "mode": mode, "root_hogs_in": 0, "root_hogs_out": 0,
             "groups_removed_score": 0, "groups_removed_parent": 0, "generefs_in": 0, "generefs_out": 0}
    tmp = dest.with_name(dest.name + ".part")
    with open(src, "rb") as fi, open(tmp, "wb") as fo:
        # header (species, taxonomy, scores) copied as is, up to and including <groups>
        buf, tag = b"", b"<groups>"
        while True:
            chunk = fi.read(1 << 22)
            if not chunk:
                raise ValueError(f"{src}: no <groups> element")
            buf += chunk
            k = buf.find(tag)
            if k >= 0:
                fo.write(buf[: k + len(tag)] + b"\n")
                break
            fo.write(buf[: -len(tag)])
            buf = buf[-len(tag):]
        for _event, elem in etree.iterparse(str(src), events=("end",), tag=(NS + "species", OG, PG)):
            parent = elem.getparent()
            if elem.tag == NS + "species":
                elem.clear()  # the gene lists are already in the copied header
                continue
            if parent is None or parent.tag != NS + "groups":
                continue  # nested group: handled with its root HOG
            stats["root_hogs_in"] += 1
            stats["generefs_in"] += sum(1 for _ in elem.iter(GENEREF))
            kept, n_s, n_p = filter_root(elem, threshold, mode)
            stats["groups_removed_score"] += n_s
            stats["groups_removed_parent"] += n_p
            if kept:
                stats["root_hogs_out"] += 1
                stats["generefs_out"] += sum(1 for _ in elem.iter(GENEREF))
                elem.tail = "\n"
                fo.write(b"    " + etree.tostring(elem))
            elem.clear()  # filter_root moved it out of <groups>, so the parsed tree stays small
            if log_every and stats["root_hogs_in"] % log_every == 0:
                print(f"  filter {threshold}: {stats['root_hogs_in']:,} root HOGs read", flush=True)
        fo.write(b"  </groups>\n</orthoXML>\n")
    tmp.rename(dest)
    return stats


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("orthoxml")
    ap.add_argument("threshold", type=float)
    ap.add_argument("out")
    ap.add_argument("--mode", default="fastoma", choices=["fastoma", "score"])
    a = ap.parse_args(argv)
    print(json.dumps(filter_orthoxml(a.orthoxml, a.out, a.threshold, a.mode), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
