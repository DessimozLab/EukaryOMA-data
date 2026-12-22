#!/usr/bin/env python3
"""RootHOGs.tsv of a re-rooted orthoXML (reroot.sh), for the kit's tools that read a run's RootHOGs.tsv.

  python3 reroot_roothogs.py --orthoxml <reroot>/FastOMA_HOGs.orthoxml --roothogs-tsv <cs>/RootHOGs.tsv \
                             --out <reroot>/RootHOGs.tsv

One row per protein of a top-level HOG of the re-rooted orthoXML, as FastOMA writes RootHOGs.tsv: the rootHOG id
without its _<taxon> suffix (HOG:0546261 for a re-rooted rootHOG, HOG:0546261.r1 for one made of split-off members),
the protein as written in the run's RootHOGs.tsv, and its OMAmerRootHOG there (re-rooting does not change the input
rootHOG a protein comes from). Proteins that re-rooting turned into singletons are left out, as FastOMA leaves
singletons out of RootHOGs.tsv. The orthoXML is streamed.
"""
import argparse
import collections
import re
import sys

from lxml import etree as ET

NS = "{http://orthoXML.org/2011/}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orthoxml", required=True, help="re-rooted orthoXML (reroot.sh)")
    ap.add_argument("--roothogs-tsv", required=True, help="RootHOGs.tsv of the run that was re-rooted")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    orig = {}   # protein id (before ||) -> (protein as written, OMAmerRootHOG, rootHOG)
    with open(args.roothogs_tsv) as fh:
        header = next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                orig[p[1].split("||", 1)[0]] = (p[1], p[2], p[0])
    gene_prot, n_hogs, n_rows, missing, seen = {}, 0, 0, 0, set()
    moved = collections.Counter()
    with open(args.out, "w") as out:
        out.write(header if header.startswith("RootHOG") else "RootHOG\tProtein\tOMAmerRootHOG\n")
        for ev, el in ET.iterparse(args.orthoxml, events=("end",)):
            if el.tag == NS + "gene":
                gene_prot[el.get("id")] = el.get("protId")
                el.clear()
                while el.getprevious() is not None:
                    del el.getparent()[0]
            elif el.tag == NS + "orthologGroup" and el.getparent() is not None and el.getparent().tag == NS + "groups":
                rid = re.sub(r"_\d+$", "", el.get("id") or "")
                n_hogs += 1
                for g in el.iter(NS + "geneRef"):
                    prot = gene_prot.get(g.get("id"))
                    o = orig.get(prot)
                    if o is None:
                        missing += 1
                        continue
                    out.write(f"{rid}\t{o[0]}\t{o[1]}\n")
                    n_rows += 1
                    seen.add(prot)
                    moved["same rootHOG" if o[2] == rid else "another rootHOG"] += 1
                el.clear()
                while el.getprevious() is not None:
                    del el.getparent()[0]
    print(f"{n_hogs:,} rootHOGs, {n_rows:,} proteins written ({dict(moved)}); "
          f"{len(set(orig) - seen):,} proteins of the run's RootHOGs.tsv are now singletons; "
          f"{missing:,} geneRefs not in it", file=sys.stderr)


if __name__ == "__main__":
    main()
