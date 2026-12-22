#!/usr/bin/env python3
"""OMArk's clade detection, redone with a trace: why a proteome gets a clade, or stays at the database root.

This follows the OMArk 0.5.0 source, read verbatim at the v0.5.0 tag on 2026-11-25:
  - omark.py, get_omamer_qscore;
  - files.py, parseOmamer and filter_partial_matches;
  - species_determination.py: get_present_lineages, get_likely_spec, get_prot_by_clades, compute_protein_breakdown
    and reorganized_placement;
  - omamer_utils.py, get_nb_hogs_by_clade and get_prop_duplicated.
The steps are:
  1. Placed proteins (hogid not na / N/A). The detection uses full matches only: qseq_overlap >= 0.8 and qseqlen >=
     0.5 x subfamily_medianseqlen. It also needs family_p > 70 (omamer 2 output).
  2. Each hogid counts once, at the HOG's level (hoglevel); levels with <= 2 HOGs drop out.
       numb  = the HOGs hit at that level only, not its subtree;
       score = numb / the database's HOGs at that level.
  3. From the leaves up, a node takes a candidate clade from below (what its children returned) only if both hold:
       A: candidate numb > node numb x prop, where prop = (HOGs at the node with a descendant HOG at the candidate's
          level) / (all HOGs at the node);
       B: candidate score > node score x candidate species / node species.
     The node returns the qualified candidate whose score is the highest of all candidates, plus the other
     qualified ones as contaminants. If there is no such candidate, it returns itself. At the top this is the root
     (EukaryOMA: internal_0).
  4. Closest (the .tax file): the main clade and the contaminant clades are ranked by the proteins attributed to
     them. All placed proteins count here, partial ones included, and those at the clades' shared ancestors stay
     unattributed. Closest is the clade with the most.
The script prints both tests at the root (or --node) for every candidate clade. It shows which candidate failed, and
by how much.
  python3 omark_detection.py --db OUT/db/euk OMAMER [OMAMER ...] [--node NAME] [--exclude-ump UMP] [--tsv OUT.tsv]
  --db           folder of db_info.py: hogs.tsv.gz (hog, level, parent, family; a family's HOGs in one block) and
                 taxonomy.tsv (name, parent, species)
  --exclude-ump  leaves out the proteins that another OMArk run (e.g. OMArk-OMA) classed as Contamination. It checks
                 whether they change the clade (one OMAMER only).
  --tsv          one row per OMAMER, with these columns:
                   name;
                   clade: the redone Closest;
                   omark_closest: OMArk's .tax next to the OMAMER, if any;
                   main and contaminants: step 3;
                   node, node_hogs, node_score;
                   best: the candidate with the highest score there;
                   best_hogs, bar_a, prop, test_a, best_score, bar_b, test_b.
Reading the database tables takes about 10 s for EukaryOMA (6.9 M HOGs).
"""
import argparse
import collections
import csv
import gzip
import os
import sys

FAMILY_SCORE, MIN_HOGS = 70, 2      # get_present_lineages: family_score_filter, cutoff_nb_prot
OVERLAP, FRAGMENT = 0.8, 0.5        # filter_partial_matches: overlap_threshold, fragment_threshold


def read_db(d):
    parent, nsp = {}, {}
    with open(os.path.join(d, "taxonomy.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            parent[r["name"]] = r["parent"]
            nsp[r["name"]] = int(r["species"])
    roots = [n for n, p in parent.items() if not p]
    if len(roots) != 1:
        sys.exit(f"taxonomy.tsv: {len(roots)} clades without a parent")
    hog_by_tax = collections.Counter()                     # every HOG at a level (also prop's denominator)
    trans = collections.defaultdict(collections.Counter)   # level -> descendant level -> HOGs

    def family(rows):
        lvl = {h: l for h, l, p in rows}
        par = {h: p for h, l, p in rows}
        kids = collections.defaultdict(list)
        for h, l, p in rows:
            if p:
                kids[p].append(h)
        depth = {}
        for h in lvl:
            path, x = [], h
            while x not in depth and par.get(x):
                path.append(x)
                x = par[x]
            d0 = depth.setdefault(x, 0)
            for i, y in enumerate(reversed(path)):
                depth[y] = d0 + i + 1
        desc = {}
        for h in sorted(lvl, key=lambda x: -depth[x]):
            s = set()
            for c in kids.get(h, ()):
                s.add(lvl[c])
                s |= desc.pop(c, set())
            desc[h] = s
            for x in s:
                trans[lvl[h]][x] += 1

    done, cur, rows = set(), None, []
    with gzip.open(os.path.join(d, "hogs.tsv.gz"), "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        ih, il, ip, iff = (head.index(c) for c in ("hog", "level", "parent", "family"))
        for line in f:
            x = line.rstrip("\n").split("\t")
            hog_by_tax[x[il]] += 1
            if x[iff] != cur:
                if rows:
                    family(rows)
                    done.add(cur)
                if x[iff] in done:
                    sys.exit(f"hogs.tsv.gz: the HOGs of family {x[iff]} are not in one block")
                cur, rows = x[iff], []
            rows.append((x[ih], x[il], x[ip]))
        if rows:
            family(rows)
    prop = {x: {y: n / hog_by_tax[x] for y, n in t.items()} for x, t in trans.items()}
    return parent, nsp, roots[0], hog_by_tax, prop


def contaminants(ump):
    out, cls = set(), ""
    with open(ump) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                cls = line[1:]
            elif line and cls.startswith("Contamination"):
                out.add(line)
    return out


def omark_closest(omamer):
    tax = omamer[:-len(".omamer")] + ".tax" if omamer.endswith(".omamer") else omamer + ".tax"
    if not os.path.exists(tax):
        return ""
    lines = [x.strip() for x in open(tax)]
    for i, x in enumerate(lines[:-1]):
        if x == ">Closest":
            return lines[i + 1]
    return ""


def read_omamer(path, exclude):
    """parseOmamer (placed rows, in file order) and filter_partial_matches (the full matches among them)."""
    with open(path) as f:
        line = f.readline()
        while line.startswith("!"):
            line = f.readline()
        cols = []
        for x in line.rstrip("\n").split("\t"):
            x = x.replace("_", "-")
            cols.append({"qseq-overlap": "overlap", "family-p": "family-score"}.get(x, x))
        rows = []
        for line in f:
            r = dict(zip(cols, line.rstrip("\n").split("\t")))
            if r["hogid"] not in ("na", "N/A") and r["qseqid"] not in exclude:
                rows.append(r)
    full = [r for r in rows if float(r["overlap"]) >= OVERLAP
            and float(r["qseqlen"]) >= FRAGMENT * float(r["subfamily-medianseqlen"])]
    return rows, full


def lineage(n, parent):
    out = [n]
    while parent.get(n):
        n = parent[n]
        out.append(n)
    return out


def detect(path, db, exclude=frozenset()):
    parent, nsp, root, hog_by_tax, prop = db
    rows, full = read_omamer(path, exclude)
    seen, cnt = set(), {}
    for r in full:
        if float(r["family-score"]) <= FAMILY_SCORE or r["hogid"] in seen:
            continue
        seen.add(r["hogid"])
        cnt[r["hoglevel"]] = cnt.get(r["hoglevel"], 0) + 1
    numb = {k: v for k, v in sorted(cnt.items(), key=lambda kv: kv[1], reverse=True) if v > MIN_HOGS}
    for k in [k for k in numb if k not in parent or not hog_by_tax.get(k)]:
        print(f"WARNING: {path}: level {k} is not in the database tables; left out", file=sys.stderr)
        del numb[k]
    score = dict(sorted(((k, v / hog_by_tax[k]) for k, v in numb.items()), key=lambda kv: kv[1], reverse=True))
    kids, existing = collections.defaultdict(list), {root}
    for k in score:                                  # tree_from_taxlist: children in the order they are added
        cur = root
        for c in reversed(lineage(k, parent)[:-1]):
            if c not in existing:
                kids[cur].append(c)
                existing.add(c)
            cur = c
    log = {}

    def rec(t):
        cs, cn, csp = score.get(t, 0), numb.get(t, 0), nsp[t]
        if not kids.get(t):
            return [(t, cs, cn, 0)]
        cand = []
        for c in kids[t]:
            cand += rec(c)
        top, q, low, tests = 0, [], 0, []
        for c in cand:
            if c[1] > top:
                top = c[1]
            pa = prop.get(t, {}).get(c[0], 0)
            a, b = c[2] > cn * pa, c[1] > cs * (nsp[c[0]] / csp)
            tests.append((c, pa, a, b))
            if a and b:
                q.append(c)
                low += c[3] <= 1
        if not (len(q) == 1 or (len(q) > 1 and not (low > 0 and csp < 20) and low != len(q))):
            q = [x for x in q if x[1] > cs]
        main, cont = None, []
        for x in q:
            if x[1] == top:
                main = (x[0], x[1], x[2], x[3] + 1)
            else:
                cont.append((x[0], x[1], x[2], x[3] + 1))
        if not main:
            main, cont = (t, cs, cn, 0), []
        log[t] = (cs, cn, tests)
        return [main] + cont

    plac = rec(root)
    return plac, closest_of(plac, rows, parent), log


def closest_of(plac, rows, parent):
    """get_prot_by_clades + reorganized_placement: proteins per detected clade, all placed rows; the most first."""
    per_level = collections.Counter(r["hoglevel"] for r in rows)
    tkids = collections.defaultdict(list)
    nodes = set()
    for lv in per_level:
        for n in lineage(lv, parent):
            if n in nodes:
                break
            nodes.add(n)
            if parent.get(n):
                tkids[parent[n]].append(n)

    def below(n):
        out, stack = [], list(tkids.get(n, ()))
        while stack:
            x = stack.pop()
            out.append(x)
            stack += tkids.get(x, ())
        return out

    def lca(a, b):
        la = set(lineage(a, parent))
        return next(x for x in lineage(b, parent) if x in la)

    names = [p[0] for p in plac]
    anc = [[lca(a, b) for b in names] for a in names]
    seen, count = set(), collections.Counter()
    for i, clade in enumerate(names):
        cur, inc = clade, [clade]
        while True:
            unexplored = False
            if cur in anc[i] and cur != clade:
                for j, e in enumerate(anc[i]):
                    if e == cur:
                        inc.append(names[j])
                        if names[j] not in seen:
                            unexplored = True
            if unexplored:
                break
            target = inc[0] if len(inc) == 1 else tuple(sorted(inc))
            count[target] += 0
            for n in [cur] + below(cur):
                if n not in seen:
                    count[target] += per_level.get(n, 0)
                    seen.add(n)
            if not parent.get(cur):
                break
            cur = parent[cur]
    ranked = sorted(((n, count[n]) for n in names), key=lambda x: x[1], reverse=True)
    return ranked


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("omamer", nargs="+")
    ap.add_argument("--db", required=True, help="folder of db_info.py (hogs.tsv.gz, taxonomy.tsv)")
    ap.add_argument("--node", help="clade whose tests are shown (default: the root)")
    ap.add_argument("--exclude-ump", help="OMArk .ump: leave out its Contamination proteins (one OMAMER only)")
    ap.add_argument("--tsv", help="write one row per OMAMER")
    a = ap.parse_args()
    if a.exclude_ump and len(a.omamer) > 1:
        sys.exit("--exclude-ump takes one OMAMER")
    db = read_db(a.db)
    node = a.node or db[2]
    if node not in db[1]:
        sys.exit(f"--node {node} is not in taxonomy.tsv")
    excl = contaminants(a.exclude_ump) if a.exclude_ump else frozenset()
    out = []
    for p in a.omamer:
        plac, ranked, log = detect(p, db, excl)
        name = os.path.basename(p)
        name = name[:-len(".omamer")] if name.endswith(".omamer") else name
        oc = omark_closest(p)
        cont = [x[0] for x in plac[1:]]
        print(f"== {name}: {ranked[0][0]}" + (f"; OMArk's .tax Closest: {oc}" if oc else "")
              + (f"; without {len(excl):,} contaminant proteins" if excl else ""))
        if cont:
            print(f"   main clade {plac[0][0]}, contaminant clades {', '.join(cont)}; proteins: "
                  + ", ".join(f"{n} {c:,}" for n, c in ranked))
        row = [name, ranked[0][0], oc, plac[0][0], ";".join(cont), node]
        if node not in log:
            print(f"   {node}: no candidate clade below it (not on the path of any level hit)")
            out.append(row + [""] * 11)
            continue
        cs, cn, tests = log[node]
        print(f"   at {node}: {cn:,} HOGs hit (full matches, family_p > {FAMILY_SCORE}), score {cs:.4f}, "
              f"{db[1][node]:,} species")
        print("   candidate\tHOGs hit\tbar A = node HOGs x prop\tA\tscore\tbar B = node score x species share\tB")
        tests = sorted(tests, key=lambda x: -x[0][1])
        for c, pa, ta, tb in tests[:8]:
            print(f"   {c[0]}\t{c[2]:,}\t{cn * pa:,.1f} (prop {pa:.3f})\t{'pass' if ta else 'FAIL'}\t{c[1]:.4f}\t"
                  f"{cs * db[1][c[0]] / db[1][node]:.4f}\t{'pass' if tb else 'FAIL'}")
        c, pa, ta, tb = tests[0]
        out.append(row + [cn, f"{cs:.4f}", c[0], c[2], f"{cn * pa:.1f}", f"{pa:.4f}", "pass" if ta else "FAIL",
                          f"{c[1]:.4f}", f"{cs * db[1][c[0]] / db[1][node]:.4f}", "pass" if tb else "FAIL"])
    if a.tsv:
        with open(a.tsv, "w") as f:
            f.write("name\tclade\tomark_closest\tmain\tcontaminants\tnode\tnode_hogs\tnode_score\tbest\tbest_hogs\t"
                    "bar_a\tprop\ttest_a\tbest_score\tbar_b\ttest_b\n")
            for r in out:
                f.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
