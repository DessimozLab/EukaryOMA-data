#!/usr/bin/env python
"""HOG ids of an orthoXML as the OMA browser build needs them: rootHOGs 1..N, subHOG ids from the duplications.

nf-oma-browser-build imports the HOGs with pyoma (`oma-build hog`, pyoma/browser/build/hogconvert.py). pyoma
takes a rootHOG's family number from its id (the digits of HOG:0546261_<taxon>) and needs what FastOMA writes:
  1. one rootHOG per number, numbered 1..N with no number unused. The family index of the proteins
     (/Protein/FamIndex/Lookup, builder.py) has one row per number in use, and member_of_fam(f) (db.py) reads row f:
     from the first unused number on, every family reads another family's proteins, and the cache builder stops
     with "DBConsistencyError: family index inconsistent with hogid column";
  2. subHOG ids that follow the duplications (HOG:0546261.1a.2b_<taxon>). pyoma names the HOG of every gene from
     the paralogGroups above it, but keeps an orthologGroup's id as written when it looks like a HOG id: an id that
     does not follow the duplications names a subHOG that no gene's HOG id starts with.
A trimmed orthoXML (orthoxml_reroot.py) breaks both: a dissolved rootHOG leaves its number unused, split-offs
(<root>.r<k>_<taxon>) share the number of the family they come from, and a paralogGroup cut down to one member
leaves subHOG ids with a duplication suffix but no duplication. A completeness-filtered orthoXML (orthoxml_filter.py,
FastOMA's _filt_ files) has unused numbers too. FastOMA's own orthoXML passes the check unchanged.

The script changes only the id attributes of the orthologGroups. The rootHOGs are numbered 1..N in file order, and
every orthologGroup gets the id pyoma gives it: its rootHOG's number, then for each paralogGroup above it .<n> (the
n-th duplication at that depth of the rootHOG) and the letter of its branch (a, b, ...), then _<taxonId>. Each
rootHOG gets a property InputId, its id in the input (kept if it already has one). The header (species, genes,
taxonomy) is copied byte for byte, and the groups are written as FastOMA writes them. Also written:
<out>.ids.tsv.gz (new id, input id, TaxRange, genes per rootHOG) and <out>.json (counts, and the check of <out>).

    python orthoxml_browser_ids.py --orthoxml FastOMA_HOGs.reroot_f0.05_s1.orthoxml \\
        --out FastOMA_HOGs.reroot_f0.05_s1.browser.orthoxml
    python orthoxml_browser_ids.py --check FastOMA_HOGs.orthoxml   # check only; exit code 1 if pyoma would build
                                                                   # an inconsistent database from it

The check reads a file as pyoma does: the family numbers, the family index pyoma builds from the genes' HOG ids
and member_of_fam's test of it, the subHOG ids pyoma keeps but no gene's HOG id starts with, orthologGroups
without a taxonId (pyoma needs one), top-level paralogGroups and rootHOGs without genes. Needs lxml. The file is
streamed: memory = one rootHOG.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import gzip
import json
import re
import string
import sys
import time
from pathlib import Path

__version__ = "1.0"

NS = "{http://orthoXML.org/2011/}"
OG, PG, GENEREF = NS + "orthologGroup", NS + "paralogGroup", NS + "geneRef"
SCORE, PROP, SPECIES, GROUPS = NS + "score", NS + "property", NS + "species", NS + "groups"
# pyoma's HOGID_RE (hogconvert.py): the family number and the duplication suffix of a HOG id
HOGID_RE = re.compile(r"HOG:(?P<rel>[A-Z])?(?P<fam>\d+)(?:\.(?P<subhog>[a-z0-9.]*))?(?:_(?P<taxid>-?\d+))?")


def branch_suffix(prefix: str, nr: int) -> str:
    """The letters of the nr-th child of a duplication (pyoma's _encodeParalogClusterId): a, b, ..., z, aa, ab, ..."""
    letters = []
    while nr // 26 > 0:
        letters.append(string.ascii_lowercase[nr % 26])
        nr = nr // 26 - 1
    letters.append(string.ascii_lowercase[nr % 26])
    return prefix + "".join(letters[::-1])


def hog_ids(root, fam: int):
    """The HOG ids pyoma gives in a rootHOG (Annotator.update_hogids), without the _<taxon> suffix:
    ([(orthologGroup, id)], [(geneRef, HOG id of the gene)]), in document order. The children of an orthologGroup
    get its id; a paralogGroup at duplication depth d adds .<n>, n counting the paralogGroups of depth d in the
    rootHOG, and its k-th child element the k-th letter."""
    count = collections.defaultdict(int)
    groups, genes = [], []

    def walk(node, og, depth):
        if node.tag == OG:
            groups.append((node, og))
            for c in node:
                if isinstance(c.tag, str):
                    walk(c, og, depth)
        elif node.tag == PG:
            depth += 1
            count[depth] += 1
            dup = f"{og}.{count[depth]}"
            for k, c in enumerate(c for c in node if isinstance(c.tag, str)):
                walk(c, branch_suffix(dup, k), depth)
        elif node.tag == GENEREF:
            genes.append((node, og))

    walk(root, f"HOG:{fam:07d}", 0)
    return groups, genes


def id_as_pyoma_keeps(hog_id):
    """The id pyoma gives an orthologGroup with this id (without _<taxon>): its own number and suffix if it reads as
    a HOG id; None if pyoma replaces it (no id, digits only, not a HOG id). (pyoma puts the release letter of the
    database in front of both ids; FastOMA's have none.)"""
    if not hog_id or hog_id.isdigit():
        return None
    m = HOGID_RE.match(hog_id)
    if m is None:
        return None
    return f"HOG:{int(m.group('fam')):07d}" + (f".{m.group('subhog')}" if m.group("subhog") is not None else "")


def prop_value(el, name):
    return next((p.get("value") for p in el.iterchildren(PROP) if p.get("name") == name), None)


def add_property(el, name, value):
    """After the last score/property child (orthoXML order: scores, properties, members)."""
    k = 0
    for i, c in enumerate(el):
        if c.tag in (SCORE, PROP):
            k = i + 1
    el.insert(k, el.makeelement(PROP, {"name": name, "value": value}))


# ---- streaming (as orthoxml_reroot.py) ---------------------------------------------------------
def _attr(v: str) -> str:
    return v.replace("&", "&amp;").replace("<", "&lt;").replace('"', "&quot;").replace("\n", "&#10;")


def serialize(el, depth=2, out=None) -> list:
    """The group as FastOMA writes it: default namespace (no prefix), two spaces per level."""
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


def top_level_groups(path, counts):
    """Yield the top-level orthologGroups of an orthoXML, each detached from the parsed document once used.
    Counts the top-level paralogGroups (pyoma reads each orthologGroup in them as a rootHOG) in counts."""
    from lxml import etree
    for _ev, el in etree.iterparse(str(path), events=("end",), tag=(SPECIES, OG, PG)):
        if el.tag == SPECIES:
            el.clear()
            while el.getprevious() is not None:
                del el.getparent()[0]
            continue
        parent = el.getparent()
        if parent is None or parent.tag != GROUPS:
            continue  # nested group: comes with its rootHOG
        parent.remove(el)
        if el.tag == PG:
            counts["top_level_paralog_groups"] += 1
            continue
        yield el


# ---- check -------------------------------------------------------------------------------------
def check_orthoxml(path, examples=5, log_every=500_000) -> dict:
    """What pyoma makes of the HOG ids of an orthoXML (module docstring); 'ok' if the database will be consistent."""
    t0 = time.time()
    c = collections.Counter()
    fam_roots = collections.Counter()   # family number -> rootHOGs with it
    fam_genes = set()                   # family numbers of the genes' HOG ids
    ex = collections.defaultdict(list)
    for root in top_level_groups(path, c):
        c["root_hogs"] += 1
        rid = root.get("id") or ""
        m = HOGID_RE.match(rid)
        if m is None or rid.isdigit():
            fam = int(rid) if rid.isdigit() else None
        else:
            fam = int(m.group("fam"))
        if fam is None:
            c["root_hogs_unreadable_id"] += 1   # pyoma stops: "cannot parse roothog id"
            len(ex["unreadable"]) < examples and ex["unreadable"].append(rid)
            continue
        fam_roots[fam] += 1
        groups, genes = hog_ids(root, fam)
        c["groups"] += len(groups)
        c["generefs"] += len(genes)
        if genes:
            fam_genes.add(fam)
        else:
            c["root_hogs_without_genes"] += 1
        for g, og in groups:
            if g.get("taxonId") is None:
                c["groups_without_taxonId"] += 1
                len(ex["no_taxonId"]) < examples and ex["no_taxonId"].append(g.get("id"))
            kept = id_as_pyoma_keeps(g.get("id"))
            if kept is not None and kept != og:
                c["ids_not_following_duplications"] += 1
                len(ex["ids"]) < examples and ex["ids"].append(f"{g.get('id')} (genes below: {og}...)")
        if log_every and c["root_hogs"] % log_every == 0:
            print(f"  check: {c['root_hogs']:,} rootHOGs ({time.time() - t0:.0f} s)", flush=True)
    nums = sorted(fam_roots)
    present = sorted(fam_genes)
    # builder.py: Lookup row i = i-th family number in use (row 0: proteins in no HOG); member_of_fam(f) reads row f
    wrong = [f for i, f in enumerate(present, start=1) if f != i]
    res = {
        "orthoxml": str(path), "version": __version__,
        "root_hogs": c["root_hogs"], "family_numbers": len(nums),
        "family_number_min": nums[0] if nums else None, "family_number_max": nums[-1] if nums else None,
        "numbers_unused": (nums[-1] - sum(1 for n in nums if n >= 1)) if nums else 0,   # of 1..max
        "numbers_shared": sum(1 for v in fam_roots.values() if v > 1),
        "root_hogs_sharing_a_number": sum(v for v in fam_roots.values() if v > 1),
        "families_reading_another_family": len(wrong),
        "first_family_reading_another": f"HOG:{wrong[0]:07d}" if wrong else "",
        "ids_not_following_duplications": c["ids_not_following_duplications"],
        "groups_without_taxonId": c["groups_without_taxonId"],
        "root_hogs_unreadable_id": c["root_hogs_unreadable_id"],
        "root_hogs_without_genes": c["root_hogs_without_genes"],
        "top_level_paralog_groups": c["top_level_paralog_groups"],
        "groups": c["groups"], "generefs": c["generefs"],
        "examples": dict(ex), "seconds": round(time.time() - t0),
    }
    res["ok"] = bool(nums) and nums == list(range(1, len(nums) + 1)) and not any(
        res[k] for k in ("numbers_shared", "families_reading_another_family", "ids_not_following_duplications",
                         "groups_without_taxonId", "root_hogs_unreadable_id", "root_hogs_without_genes",
                         "top_level_paralog_groups"))
    return res


def check_summary(r: dict) -> str:
    lines = [f"{r['orthoxml']}: {r['root_hogs']:,} rootHOGs, numbers {r['family_number_min']}..{r['family_number_max']}",
             f"  numbers unused: {r['numbers_unused']:,}; numbers shared by several rootHOGs: {r['numbers_shared']:,} "
             f"({r['root_hogs_sharing_a_number']:,} rootHOGs)",
             f"  families whose index row holds another family (member_of_fam fails): "
             f"{r['families_reading_another_family']:,}" + (f", from {r['first_family_reading_another']}"
                                                            if r["first_family_reading_another"] else ""),
             f"  subHOG ids that do not follow the duplications: {r['ids_not_following_duplications']:,}",
             f"  orthologGroups without taxonId: {r['groups_without_taxonId']:,}; rootHOGs without genes: "
             f"{r['root_hogs_without_genes']:,}; top-level paralogGroups: {r['top_level_paralog_groups']:,}; "
             f"unreadable rootHOG ids: {r['root_hogs_unreadable_id']:,}",
             "  OK for the OMA browser build" if r["ok"] else "  NOT OK for the OMA browser build"]
    for k, v in r["examples"].items():
        lines.append(f"  e.g. ({k}): " + "; ".join(v))
    return "\n".join(lines)


# ---- conversion --------------------------------------------------------------------------------
def browser_ids(src, dest, check=True, log_every=500_000) -> dict:
    """Write src with browser ids to dest (+ dest.ids.tsv.gz, dest.json); returns the counts."""
    src, dest = Path(src), Path(dest)
    if src.resolve() == dest.resolve():
        raise ValueError("--out must differ from --orthoxml")
    t0 = time.time()
    c = collections.Counter()
    in_nums = collections.Counter()
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    ids_path = Path(f"{dest}.ids.tsv.gz")
    ids_tmp = ids_path.with_name(ids_path.name + ".part")
    with open(src, "rb") as fi, open(tmp, "wb") as fo, gzip.open(ids_tmp, "wt") as ft:
        _copy_header(fi, fo)
        ft.write("new_id\tinput_id\tlevel\tgenes\n")
        for root in top_level_groups(src, c):
            c["root_hogs"] += 1
            fam = c["root_hogs"]
            rid = root.get("id") or ""
            m = HOGID_RE.match(rid)
            if m is not None:
                in_nums[int(m.group("fam"))] += 1
            groups, genes = hog_ids(root, fam)
            for g, og in groups:
                tid = g.get("taxonId")
                if tid is None:
                    raise ValueError(f"an orthologGroup of rootHOG {rid or fam} has no taxonId: pyoma needs one")
                new = f"{og}_{tid}"
                if g.get("id") != new:
                    c["root_ids_changed" if g is root else "subhog_ids_changed"] += 1
                    g.set("id", new)
            c["subhogs"] += len(groups) - 1
            if prop_value(root, "InputId") is None:
                add_property(root, "InputId", rid)
            c["generefs"] += len(genes)
            ft.write(f"HOG:{fam:07d}\t{rid}\t{prop_value(root, 'TaxRange') or ''}\t{len(genes)}\n")
            fo.write("".join(serialize(root)).encode())
            if log_every and fam % log_every == 0:
                print(f"  browser ids: {fam:,} rootHOGs ({time.time() - t0:.0f} s)", flush=True)
        fo.write(b"  </groups>\n</orthoXML>\n")
    if c["top_level_paralog_groups"]:
        raise ValueError(f"{c['top_level_paralog_groups']} top-level paralogGroups: not handled (FastOMA writes none)")
    nums = sorted(in_nums)
    stats = {"version": __version__, "orthoxml": str(src), "out": str(dest),
             "orthoxml_mtime": dt.datetime.fromtimestamp(src.stat().st_mtime).isoformat(timespec="seconds"),
             "root_hogs": c["root_hogs"], "subhogs": c["subhogs"], "generefs": c["generefs"],
             "input_numbers_unused": (nums[-1] - sum(1 for n in nums if n >= 1)) if nums else 0,
             "input_numbers_shared": sum(1 for v in in_nums.values() if v > 1),
             "root_ids_changed": c["root_ids_changed"], "subhog_ids_changed": c["subhog_ids_changed"],
             "seconds": round(time.time() - t0)}
    ids_tmp.rename(ids_path)
    tmp.rename(dest)
    if check:
        res = check_orthoxml(dest, log_every=log_every)
        stats["check"] = {k: v for k, v in res.items() if k not in ("orthoxml", "version")}
        print(check_summary(res), flush=True)
        if res["generefs"] != c["generefs"] or res["root_hogs"] != c["root_hogs"]:
            stats["check"]["ok"] = False
    Path(f"{dest}.json").write_text(json.dumps(stats, indent=2) + "\n")
    return stats


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orthoxml", help="orthoXML to convert (e.g. the trimmed orthoXML of orthoxml_reroot.py)")
    ap.add_argument("--out", help="orthoXML with browser ids (also <out>.ids.tsv.gz and <out>.json)")
    ap.add_argument("--check", metavar="ORTHOXML", help="only check this orthoXML")
    ap.add_argument("--no-check", action="store_true", help="do not check the output")
    ap.add_argument("--version", action="version", version=__version__)
    a = ap.parse_args(argv)
    if a.check:
        res = check_orthoxml(a.check)
        print(check_summary(res))
        return 0 if res["ok"] else 1
    if not (a.orthoxml and a.out):
        ap.error("give --orthoxml and --out, or --check")
    stats = browser_ids(a.orthoxml, a.out, check=not a.no_check)
    print(json.dumps({k: v for k, v in stats.items() if k != "check"}, indent=2))
    return 0 if stats.get("check", {}).get("ok", True) else 1


if __name__ == "__main__":
    sys.exit(main())
