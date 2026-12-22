#!/usr/bin/env python3
"""Compare a reference HOG (e.g. OMA browser HOG:F0839882) with the HOGs of a FastOMA run, level by level.

Anchors = members of the reference HOG (from fetch_oma_hog.py: <prefix>.tsv + <prefix>.fa).
For every anchor the script
  1. finds the protein in the run's proteomes (identical sequence via MD5; fallback: best 5-mer containment
     within the proteome of the same NCBI taxid, >= --min-kmer),
  2. reads its omamer rank-1 hit, the omamer rootHOG it was fed into (OMAmerRootHOG) and the final FastOMA
     rootHOG (RootHOGs.tsv),
  3. reads its chain of nested HOGs from the FastOMA orthoXML,
and then, for every taxonomic level on the path of --path-anchor (default ITB1_HUMAN), reports whether the
anchors below that level are in ONE FastOMA HOG at that level or SPLIT, into which HOGs, and why:
  - different OMAmer input rootHOGs  -> split happened before subHOG inference (omamer placement / merging)
  - same input rootHOG, different HOG -> split happened in subHOG inference (gene tree / MSA filter / freezing)

Usage:
  python3 hog_split_compare.py --anchors anchors/F0839882_oma \
     --proteomes <infer_roothogs task>/proteome --hogmaps <infer_roothogs task>/hogmaps \
     --merging <infer_roothogs task>/merging_rhogs.txt \
     --roothogs-tsv <collect_subhogs task>/RootHOGs.tsv --orthoxml <collect_subhogs task>/FastOMA_HOGs.orthoxml \
     --out-prefix split_F0839882
The orthoXML pass is slow on big runs; its extract is cached in <out-prefix>.oxml_cache.json and reused.
"""
import argparse
import collections
import hashlib
import json
import os
import re
import statistics
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

DEFAULT_FOCUS = "HUMAN,MOUSE,DANRE,BRAFL,DROME,CAEEL,CRAGI,NEMVE,HYDVU,TRIAD,AMPQE"


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def md5(seq):
    return hashlib.md5(seq.upper().rstrip("*").encode()).hexdigest()


def kmers(seq, k=5):
    s = seq.upper()
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def taxid_of(stem):
    m = re.search(r"(\d+)$", stem)
    return m.group(1) if m else None


def root_id(hogid):
    return hogid.split(".")[0].split(":")[1]


# ----------------------------------------------------------------------------- anchors -> run proteins
def map_anchors(anchors, seqs, proteome_dir, min_kmer, scan_all):
    by_md5 = collections.defaultdict(list)
    by_taxid = collections.defaultdict(list)
    for a in anchors:
        by_md5[a["sequence_md5"]].append(a)
        by_taxid[a["taxon_id"]].append(a)
    files = [f for f in sorted(Path(proteome_dir).iterdir()) if f.is_file()]
    stems = {f: f.name.split(".")[0] for f in files}
    todo = [f for f in files if scan_all or taxid_of(stems[f]) in by_taxid]
    log(f"scanning {len(todo)}/{len(files)} proteomes")
    for n, f in enumerate(todo, 1):
        stem, tx = stems[f], taxid_of(stems[f])
        recs = list(read_fasta(f))
        for pid, s in recs:
            for a in by_md5.get(md5(s), []):
                a["matches"].append((stem, pid, "md5", 1.0))
        missing = [a for a in by_taxid.get(tx, []) if not a["matches"]]
        if missing:
            pk = [(pid, kmers(s)) for pid, s in recs]
            for a in missing:
                ak = kmers(seqs.get(a["omaid"], ""))
                if not ak:
                    continue
                best = max(((len(ak & k) / len(ak), pid) for pid, k in pk), default=(0, None))
                if best[0] >= min_kmer:
                    a["matches"].append((stem, best[1], "kmer", round(best[0], 3)))
        if n % 50 == 0:
            log(f"... {n}/{len(todo)} proteomes")
    for a in anchors:  # keep the best match (md5 first, then highest k-mer score)
        a["matches"].sort(key=lambda m: (m[2] != "md5", -m[3]))


# ----------------------------------------------------------------------------- orthoXML
def parse_orthoxml(path, wanted_prot):
    """returns taxonomy parent map, gene chains {protId: [(group_id, taxrange, n_genes), ...]}"""
    def tag(e):
        return e.tag.rsplit("}", 1)[-1]

    gid2prot, parent, taxname = {}, {}, {}
    chains, cur_species, in_groups, depth = {}, None, False, 0
    ctx = ET.iterparse(path, events=("start", "end"))
    n_top = 0
    for ev, el in ctx:
        t = tag(el)
        if ev == "start":
            if t == "species":
                cur_species = el.get("name")
            elif t == "groups":
                in_groups = True
            elif in_groups and t in ("orthologGroup", "paralogGroup"):
                depth += 1
            continue
        # end events
        if t == "gene":
            if el.get("protId") in wanted_prot:
                gid2prot[el.get("id")] = (el.get("protId"), cur_species)
            el.clear()
        elif t == "species":
            el.clear()  # free the gene list of this species
        elif t == "taxonomy":
            def walk(node, par):
                for c in node:
                    if tag(c) == "taxon":
                        taxname[c.get("id")] = c.get("name")
                        parent[c.get("name")] = par
                        walk(c, c.get("name"))
            walk(el, None)
            el.clear()
        elif in_groups and t in ("orthologGroup", "paralogGroup"):
            depth -= 1
            if depth == 0:
                n_top += 1
                if n_top % 20000 == 0:
                    log(f"... {n_top} rootHOGs read")
                refs = [g.get("id") for g in el.iter() if tag(g) == "geneRef"]
                if any(r in gid2prot for r in refs):
                    process_group(el, [], chains, gid2prot, taxname, tag)
                el.clear()
    return parent, chains


def process_group(el, chain, chains, gid2prot, taxname, tag):
    """recursively record the chain of orthologGroups above every anchor gene; returns #genes below el"""
    t = tag(el)
    if t == "geneRef":
        g = el.get("id")
        if g in gid2prot:
            chains[gid2prot[g][0]] = {"species": gid2prot[g][1], "chain": chain}  # entries get their gene count later
        return 1
    if t == "orthologGroup":
        prop = [c for c in el if tag(c) == "property" and c.get("name") == "TaxRange"]
        tr = prop[0].get("value") if prop else taxname.get(el.get("taxonId"), "?")
        entry = [el.get("id"), tr, 0]
        chain = chain + [entry]
        n = sum(process_group(c, chain, chains, gid2prot, taxname, tag) for c in el)
        entry[2] = n
        return n
    if t == "paralogGroup":
        return sum(process_group(c, chain, chains, gid2prot, taxname, tag) for c in el)
    return 0


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchors", required=True, help="prefix of fetch_oma_hog.py output (<prefix>.tsv/.fa)")
    ap.add_argument("--proteomes", required=True)
    ap.add_argument("--orthoxml", required=True)
    ap.add_argument("--roothogs-tsv", required=True)
    ap.add_argument("--hogmaps")
    ap.add_argument("--merging", help="merging_rhogs.txt (input rootHOG of unplaced proteins)")
    ap.add_argument("--path-anchor", default="ITB1_HUMAN", help="omaid or canonical id whose lineage defines the levels")
    ap.add_argument("--levels", help="comma-separated level names to report instead of the path of --path-anchor")
    ap.add_argument("--focus", default=DEFAULT_FOCUS, help="OMA species codes listed individually per level")
    ap.add_argument("--min-kmer", type=float, default=0.6)
    ap.add_argument("--scan-all-proteomes", action="store_true")
    ap.add_argument("--out-prefix", default="hog_split")
    ap.add_argument("--cache", help="orthoXML extract cache (default <out-prefix>.oxml_cache.json)")
    args = ap.parse_args()

    # anchors
    anchors = []
    with open(args.anchors + ".tsv") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            a = dict(zip(hdr, line.rstrip("\n").split("\t")))
            a["code"] = re.sub(r"\d+$", "", a["omaid"])
            a["matches"] = []
            anchors.append(a)
    seqs = {k: s for k, s in read_fasta(args.anchors + ".fa")}
    log(f"{len(anchors)} anchors from {len({a['species'] for a in anchors})} species")

    map_anchors(anchors, seqs, args.proteomes, args.min_kmer, args.scan_all_proteomes)
    mapped = [a for a in anchors if a["matches"]]
    for a in mapped:
        a["run_species"], a["run_prot"], a["match"], a["score"] = a["matches"][0]
    wanted = {a["run_prot"] for a in mapped}
    log(f"mapped {len(mapped)}/{len(anchors)} anchors ({sum(a['match'] == 'md5' for a in mapped)} identical)")

    # final rootHOGs
    final = {}
    with open(args.roothogs_tsv) as fh:
        next(fh)
        for line in fh:
            g, p, om = line.rstrip("\n").split("\t")[:3]
            if p in wanted:
                final[p] = (g, om)

    # omamer rank-1 + input rootHOG for unplaced
    rank1 = {}
    if args.hogmaps:
        by_sp = collections.defaultdict(set)
        for a in mapped:
            by_sp[a["run_species"]].add(a["run_prot"])
        for sp, prots in by_sp.items():
            hm = sorted(Path(args.hogmaps).glob(f"{sp}.*hogmap"))
            if not hm:
                continue
            cols = None
            with open(hm[0]) as fh:
                for line in fh:
                    if line.startswith("!"):
                        continue
                    p = line.rstrip("\n").split("\t")
                    if cols is None:
                        cols = {c: i for i, c in enumerate(p)}
                        continue
                    q = p[cols["qseqid"]]
                    if q in prots and q not in rank1 and p[cols["hogid"]] != "N/A":
                        rank1[q] = (p[cols["hogid"]], float(p[cols["family_p"]]))
    host_of = {}
    if args.merging:
        with open(args.merging) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                ids = [x for x in line.rstrip("\n").split("\t") if x]
                for x in ids:
                    host_of[x] = ids[0]

    # orthoXML (cached)
    cache = Path(args.cache or args.out_prefix + ".oxml_cache.json")
    st = os.stat(args.orthoxml)
    source = {"path": os.path.abspath(args.orthoxml), "size": st.st_size, "mtime": int(st.st_mtime)}
    cached = json.load(open(cache)) if cache.exists() else {}
    if cached.get("wanted") == sorted(wanted) and cached.get("source") == source:
        c = json.load(open(cache))
        parent, chains = c["parent"], c["chains"]
        log(f"using cached orthoXML extract {cache}")
    else:
        log(f"parsing {args.orthoxml} (slow for big runs) ...")
        parent, chains = parse_orthoxml(args.orthoxml, wanted)
        json.dump({"wanted": sorted(wanted), "parent": parent, "chains": chains, "source": source}, open(cache, "w"))

    def ancestors(name):
        out = []
        while name is not None:
            out.append(name)
            name = parent.get(name)
        return out  # self -> root

    anc_cache = {}

    def anc(name):
        if name not in anc_cache:
            anc_cache[name] = ancestors(name)
        return anc_cache[name]

    def hog_at(a, level):
        p = a["run_prot"]
        if p not in chains:
            fh = final.get(p)
            return ("unplaced", None, 0) if fh is None else ("not-in-orthoxml", fh[0], 0)
        ch = chains[p]["chain"]
        older = set(anc(level))
        for gid, tr, n in reversed(ch):
            if tr in older:
                return ("hog", gid, n)
        gid, tr, n = ch[0]
        return ("younger-roothog", f"{gid.split('_')[0]} (root level {tr})", n)

    for a in mapped:
        p = a["run_prot"]
        r1 = rank1.get(p)
        a["rank1_root"] = root_id(r1[0]) if r1 else "NA"
        a["rank1_fp"] = r1[1] if r1 else float("nan")
        if p in final:
            a["final_roothog"], a["input_roothog"] = final[p][0], final[p][1].replace("HOG:", "")
        else:
            a["final_roothog"] = "unplaced"
            a["input_roothog"] = host_of.get(a["rank1_root"], a["rank1_root"]) + "?"
        ch = chains.get(p, {}).get("chain")
        a["root_level"] = ch[0][1] if ch else "NA"

    # ------------------------------------------------------------------ per-anchor table
    with open(args.out_prefix + ".anchors.tsv", "w") as fh:
        cols = ["omaid", "canonicalid", "species", "taxon_id", "oma_hog_id", "run_species", "run_prot", "match",
                "score", "rank1_root", "rank1_fp", "input_roothog", "final_roothog", "root_level"]
        fh.write("\t".join(cols) + "\n")
        for a in anchors:
            fh.write("\t".join(str(a.get(c, "")) for c in cols) + "\n")

    out = open(args.out_prefix + ".report.md", "w")

    def P(s=""):
        out.write(s + "\n")

    P(f"# Reference HOG vs FastOMA HOGs: {Path(args.anchors).name}")
    P(f"- anchors: {len(anchors)} proteins / {len({a['species'] for a in anchors})} species; "
      f"mapped to run: {len(mapped)} ({sum(a['match'] == 'md5' for a in mapped)} identical sequence, "
      f"{sum(a['match'] == 'kmer' for a in mapped)} by k-mer >= {args.min_kmer})")
    unm = collections.Counter(a["species"] for a in anchors if not a["matches"])
    P(f"- unmapped anchors: {sum(unm.values())} (top species: {', '.join(f'{k}:{v}' for k, v in unm.most_common(8))})")

    def lca_oma(group):
        lv = [a["hog_levels"].split("|") for a in group if a["hog_levels"]]
        if not lv:
            return "?"
        common = set(lv[0]).intersection(*map(set, lv[1:]))
        return next((x for x in lv[0] if x in common), "?")

    focus = args.focus.split(",")

    P("\n## 1. Final FastOMA rootHOGs containing the anchors")
    P("final_rootHOG | root_level(run) | n_anchors | n_species | OMA LCA of these anchors | input omamer rootHOGs | median rank1 fp | focus anchors")
    P("---|---|---|---|---|---|---|---")
    groups = collections.defaultdict(list)
    for a in mapped:
        groups[a["final_roothog"]].append(a)
    for g, grp in sorted(groups.items(), key=lambda x: -len(x[1])):
        fps = [a["rank1_fp"] for a in grp if a["rank1_fp"] == a["rank1_fp"]]
        inp = collections.Counter(a["input_roothog"] for a in grp).most_common(3)
        foc = ",".join(f"{a['canonicalid'] or a['omaid']}" for a in grp if a["code"] in focus)
        roots = collections.Counter(a["root_level"] for a in grp).most_common(1)
        P(f"{g} | {roots[0][0] if roots else 'NA'} | {len(grp)} | {len({a['species'] for a in grp})} | {lca_oma(grp)} | "
          + " ".join(f"{k}:{v}" for k, v in inp) + f" | {statistics.median(fps) if fps else 'NA'} | {foc[:300]}")

    # ------------------------------------------------------------------ level table
    path_a = next((a for a in mapped if args.path_anchor in (a["omaid"], a["canonicalid"])), None)
    if args.levels:
        levels = args.levels.split(",")
    elif path_a:
        levels = list(reversed(anc(path_a["run_species"])))[:-1]  # root -> parent of species
    else:
        levels = []
        P(f"\n(path anchor {args.path_anchor} not mapped; use --path-anchor or --levels)")
    P(f"\n## 2. Level by level: are the anchors below each level in ONE FastOMA HOG?")
    if path_a:
        P(f"levels = lineage of {args.path_anchor} ({path_a['run_prot']}, run species {path_a['run_species']}); "
          f"its final rootHOG {path_a['final_roothog']} starts at {path_a['root_level']}")
    split_levels = []
    for L in levels:
        below = [a for a in mapped if L in anc(a["run_species"])]
        if not below:
            continue
        buckets = collections.defaultdict(list)
        for a in below:
            buckets[hog_at(a, L)].append(a)
        placed = [k for k in buckets if k[0] == "hog"]
        status = "UNIQUE" if len(placed) == 1 and len(buckets) == 1 else ("SPLIT" if len(buckets) > 1 else "ABSENT")
        if status == "SPLIT":
            split_levels.append((L, buckets))
        P(f"\n### {L}: {status} - {len(below)} anchors / {len({a['species'] for a in below})} species below")
        for (kind, gid, n), grp in sorted(buckets.items(), key=lambda x: -len(x[1])):
            foc = collections.Counter(a["code"] for a in grp if a["code"] in focus)
            fps = [a["rank1_fp"] for a in grp if a["rank1_fp"] == a["rank1_fp"]]
            label = {"hog": f"HOG {gid} ({n} genes)", "younger-roothog": f"in rootHOG {gid}, not yet a HOG at {L}",
                     "unplaced": "unplaced (singleton/removed)", "not-in-orthoxml": f"{gid} (not in orthoXML)"}[kind]
            P(f"- {label}: {len(grp)} anchors, {len({a['species'] for a in grp})} sp, OMA-LCA {lca_oma(grp)}, "
              f"median fp {round(statistics.median(fps), 1) if fps else 'NA'}; focus: "
              + (", ".join(f"{k}x{v}" for k, v in sorted(foc.items())) or "-"))

    # ------------------------------------------------------------------ why split
    P("\n## 3. Why are they split? (deepest SPLIT level on the path, largest buckets)")
    if split_levels:
        L, buckets = split_levels[0]
        top = sorted(buckets.items(), key=lambda x: -len(x[1]))[:6]
        P(f"level **{L}**")
        P("bucket | n | input omamer rootHOG(s) | final rootHOG(s) | rank1 fp<70 | OMA sub-HOGs (top) | examples")
        P("---|---|---|---|---|---|---")
        inputs = {}
        for (kind, gid, n), grp in top:
            inp = collections.Counter(a["input_roothog"] for a in grp)
            inputs[(kind, gid)] = set(inp)
            fin = collections.Counter(a["final_roothog"] for a in grp).most_common(3)
            low = sum(a["rank1_fp"] < 70 for a in grp)
            sub = collections.Counter(".".join(a["oma_hog_id"].split(".")[:3]) for a in grp).most_common(4)
            ex = ", ".join((a["canonicalid"] or a["omaid"]) + f"[{a['species']}]" for a in
                           sorted(grp, key=lambda a: a["code"] not in focus)[:4])
            P(f"{gid if kind != 'unplaced' else 'unplaced'} | {len(grp)} | " + " ".join(f"{k}:{v}" for k, v in inp.most_common(3))
              + " | " + " ".join(f"{k}:{v}" for k, v in fin) + f" | {low}/{len(grp)} | "
              + " ".join(f"{k}:{v}" for k, v in sub) + f" | {ex}")
        keys = list(inputs)
        P("")
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                a, b = keys[i], keys[j]
                shared = inputs[a] & inputs[b]
                why = (f"SAME input rootHOG {','.join(sorted(shared))} -> separated during subHOG inference "
                       f"(check level files HOG_<host>_<level>_* : rows removed by the MSA row filter = frozen, "
                       f"or a duplication above the top speciation node)") if shared else \
                      ("DIFFERENT input rootHOGs -> separated before subHOG inference (omamer rank-1 placement / "
                       "rootHOG merging in infer_roothogs)")
                P(f"- {a[1]} vs {b[1]}: {why}")
    else:
        P("no SPLIT level on the path.")
    out.close()
    log(f"wrote {args.out_prefix}.report.md and {args.out_prefix}.anchors.tsv")


if __name__ == "__main__":
    main()
