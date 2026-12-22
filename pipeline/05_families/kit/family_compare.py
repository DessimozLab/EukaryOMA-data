#!/usr/bin/env python3
"""Compare protein families between the OMA database and a FastOMA (eukaryoma) run, one report per family.

For every family in families.tsv (anchors = members of the family's OMA root HOG(s), from fetch_families.py):

 A. Exact gene-level comparison on the proteomes shared 1:1 by OMA and the run (oma_shared table):
    the OMA root HOG's genes vs the FastOMA rootHOGs that contain them (split), and the other OMA root HOGs
    that FastOMA put into the same rootHOG (merge) -> recall, purity, verdict.
 B. Why: omamer rank-1 hit + family_p of the genes involved, the omamer input rootHOG (OMAmerRootHOG) and the
    rootHOG-merging line (merging_rhogs.txt) -> placement / rootHOG merging / subHOG inference / unplaced.
 C. All anchors (all species, mapped by identical sequence or k-mer fallback): the FastOMA rootHOGs that contain
    them, their clade composition and fraction of weak omamer placements (rank-1 family_p < 70).
 D. Level by level along the lineage of the family's path anchor (UNIQUE / SPLIT per level, from the orthoXML).
Also writes SUMMARY.md with one line per family and a global split/merge overview of all OMA root HOGs.

Usage: see run_families.sh (finds the task folders and runs this script).
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
import re
import statistics
import sys
import time
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hog_split_compare import parse_orthoxml  # noqa: E402

CLADES = ["Metazoa", "Choanoflagellata", "Filasterea", "Ichthyosporea", "Corallochytrea", "Fungi", "Holozoa",
          "Opisthokonta", "Amoebozoa", "Apusozoa", "Viridiplantae", "Rhodophyta", "Glaucocystophyceae",
          "Stramenopiles", "Alveolata", "Rhizaria", "Sar", "Haptista", "Cryptophyceae", "Discoba", "Metamonada"]
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.0f}s]", *a, file=sys.stderr, flush=True)


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def read_fasta(path):
    name, seq = None, []
    with opener(path) as fh:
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


def taxid_of(stem):
    m = re.search(r"(\d+)$", stem)
    return m.group(1) if m else stem


def root_of(hogid):
    return hogid.split(".")[0].split(":")[-1] if hogid else ""


def pct(a, b):
    return f"{100 * a / b:.0f}%" if b else "NA"


def parse_newick_parents(path):
    """minimal newick parser -> {node_name: parent_name}"""
    s = open(path).read().strip().rstrip(";")
    parent, stack, cur_children, i, n_anon = {}, [], [], 0, 0
    last_closed = None
    pending = []  # children of the node being closed
    while i < len(s):
        c = s[i]
        if c == "(":
            stack.append([])
            i += 1
        elif c in ",)":
            i += 1
            if c == ")":
                pending = stack.pop()
                j = i
                while j < len(s) and s[j] not in ",():;":
                    j += 1
                label = s[i:j].split(":")[0].strip().strip("'\"")
                if not label:
                    n_anon += 1
                    label = f"_anon{n_anon}"
                for ch in pending:
                    parent[ch] = label
                if stack:
                    stack[-1].append(label)
                last_closed = label
                i = j
        else:
            j = i
            while j < len(s) and s[j] not in ",()":
                j += 1
            label = s[i:j].split(":")[0].strip().strip("'\"")
            if label and stack:
                stack[-1].append(label)
            i = j
    if last_closed:
        parent.setdefault(last_closed, None)
    return parent


class Taxonomy:
    def __init__(self, parent, names):
        self.parent, self.names, self._anc = parent, names, {}

    def anc(self, node):  # self -> root
        if node not in self._anc:
            out, n = [], node
            while n is not None:
                out.append(n)
                n = self.parent.get(n)
            self._anc[node] = out
        return self._anc[node]

    def label(self, node):
        n = self.names.get(node, node)
        return n if n == node else f"{n} [{node}]"

    def name(self, node):
        return self.names.get(node, node)

    def clade(self, species):
        for a in self.anc(species)[1:]:
            nm = self.names.get(a, a)
            if nm in CLADES:
                return nm
        return "other"


# ------------------------------------------------------------------------------------------- loading
def load_families(args):
    fams = [r for r in csv.DictReader(open(args.families), delimiter="\t") if r["family"] and not r["family"].startswith("#")]
    if args.only:
        keep = set(args.only.split(","))
        fams = [f for f in fams if f["family"] in keep]
    resolved = collections.defaultdict(list)
    rp = Path(args.anchors_dir) / "families_resolved.tsv"
    if rp.exists():
        for r in csv.DictReader(open(rp), delimiter="\t"):
            resolved[r["family"]].append(r)
    out = []
    for f in fams:
        p = Path(args.anchors_dir) / f"{f['family']}.tsv.gz"
        if not p.exists():
            log(f"WARNING: no anchors for {f['family']} ({p}); run fetch_families.py")
            continue
        anchors = []
        for a in csv.DictReader(opener(p), delimiter="\t"):
            a["code"] = re.sub(r"\d+$", "", a["omaid"])
            a["family"] = f["family"]
            anchors.append(a)
        f["anchors"] = anchors
        f["resolved"] = resolved.get(f["family"], [])
        f["roots"] = sorted({r["roothog"].replace("HOG:", "") for r in f["resolved"] if r["roothog"]}) or \
            sorted({a["oma_roothog"].replace("HOG:", "") for a in anchors})
        out.append(f)
    return out


def load_oma_shared(path):
    by_md5, root_label, root_size, shared_tx = {}, collections.defaultdict(list), collections.Counter(), {}
    for r in csv.DictReader(opener(path), delimiter="\t"):
        shared_tx[r["taxid"]] = r["code"]
        by_md5.setdefault((r["taxid"], r["md5"]), r)
        if r["rootHog" if "rootHog" in r else "roothog"]:
            root = r["roothog"]
            root_size[root] += 1
            if r["code"] == "HUMAN" and len(root_label[root]) < 3 and r["canonicalid"]:
                root_label[root].append(r["canonicalid"])
    # fall back to another species for roots without human genes
    for r in csv.DictReader(opener(path), delimiter="\t"):
        if r["roothog"] and not root_label[r["roothog"]] and r["canonicalid"]:
            root_label[r["roothog"]].append(f"{r['canonicalid']}({r['code']})")
    return by_md5, root_label, root_size, shared_tx


# ------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--families", required=True)
    ap.add_argument("--anchors-dir", required=True)
    ap.add_argument("--oma-shared", required=True, help="oma_shared_main.tsv.gz from fetch_oma_shared.py")
    ap.add_argument("--taxonomy-names", help="taxid -> name table (taxonomy/euk_taxid_names.tsv.gz)")
    ap.add_argument("--proteomes", required=True)
    ap.add_argument("--hogmaps", required=True)
    ap.add_argument("--rhog-folder", required=True, help="omamer_rhogs folder of infer_roothogs")
    ap.add_argument("--merging", required=True, help="merging_rhogs.txt")
    ap.add_argument("--roothogs-tsv", required=True)
    ap.add_argument("--orthoxml", help="FastOMA_HOGs.orthoxml (for the level-by-level section)")
    ap.add_argument("--species-tree", help="species_tree_checked.nwk (taxonomy without parsing the orthoXML)")
    ap.add_argument("--selected-isoforms", help="selected_isoforms folder of infer_roothogs")
    ap.add_argument("--splice", help="splice folder (used if --selected-isoforms is missing)")
    ap.add_argument("--out-dir", default="family_reports")
    ap.add_argument("--cache-dir", default=".")
    ap.add_argument("--only", help="comma-separated families")
    ap.add_argument("--min-kmer", type=float, default=0.6)
    ap.add_argument("--no-kmer", action="store_true")
    ap.add_argument("--anchor-species-only", action="store_true",
                    help="scan only proteomes whose taxid matches an anchor (faster; misses strain/species taxid mismatches)")
    ap.add_argument("--weak-fp", type=float, default=70, help="family_p below which an omamer placement is 'weak'")
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    fams = load_families(args)
    log(f"{len(fams)} families: {', '.join(f['family'] for f in fams)}")
    oma_by_md5, root_label, root_size, shared_tx = load_oma_shared(args.oma_shared)
    log(f"OMA shared table: {len(oma_by_md5)} main isoforms of {len(shared_tx)} proteomes")
    names = {}
    if args.taxonomy_names:
        for line in opener(args.taxonomy_names):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                names[p[0]] = p[1]

    # ---------------------------------------------------------------- 1. proteome scan (md5)
    anchor_md5 = collections.defaultdict(list)
    anchor_tx = set()
    for f in fams:
        for a in f["anchors"]:
            a["matches"] = []
            anchor_md5[a["sequence_md5"]].append(a)
            anchor_tx.add(a["taxon_id"])
    files = {f.name.split(".")[0]: f for f in Path(args.proteomes).iterdir() if f.is_file()}
    shared_prot_md5 = {}            # (species, prot) -> md5 for shared proteomes
    run_species_of_tx = {}
    todo = [s for s in files if not args.anchor_species_only or taxid_of(s) in anchor_tx or taxid_of(s) in shared_tx]
    log(f"scanning {len(todo)}/{len(files)} proteomes")
    for n, sp in enumerate(todo, 1):
        tx = taxid_of(sp)
        run_species_of_tx[tx] = sp
        is_shared = tx in shared_tx
        for pid, s in read_fasta(files[sp]):
            h = md5(s)
            if is_shared:
                shared_prot_md5[(sp, pid)] = h
            for a in anchor_md5.get(h, ()):
                if a["taxon_id"] == tx or not a["matches"]:
                    a["matches"].append((sp, pid, "md5", 1.0))
        if n % 100 == 0:
            log(f"  ... {n}/{len(todo)}")

    # ---------------------------------------------------------------- 2. isoforms -> genes
    iso_species = set(sp for sp, _ in shared_prot_md5) | {m[0] for f in fams for a in f["anchors"] for m in a["matches"]}
    gene_of, gene_isos = {}, collections.defaultdict(list)
    for sp in iso_species:
        if args.selected_isoforms and (Path(args.selected_isoforms) / f"{sp}_selected_isoforms.fa").exists():
            with open(Path(args.selected_isoforms) / f"{sp}_selected_isoforms.fa") as fh:
                for line in fh:
                    if line.startswith(">"):
                        parts = line[1:].split()
                        main_id = parts[0]
                        minors = parts[1].split("=", 1)[1].split(",") if len(parts) > 1 and "=" in parts[1] else []
                        for iso in [main_id] + [m for m in minors if m]:
                            gene_of[(sp, iso)] = main_id
                            gene_isos[(sp, main_id)].append(iso)
        elif args.splice and (Path(args.splice) / f"{sp}.splice").exists():
            for line in open(Path(args.splice) / f"{sp}.splice"):
                isos = [x for x in line.strip().split(";") if x]
                for iso in isos:
                    gene_of[(sp, iso)] = isos[0]
                    gene_isos[(sp, isos[0])].append(iso)
    log(f"isoform groups for {len(iso_species)} species: {len(gene_isos)} genes with isoform info")

    def gene(sp, pid):
        return gene_of.get((sp, pid), pid)

    def isoforms(sp, g):
        return gene_isos.get((sp, g), [g])

    # ---------------------------------------------------------------- 3. hogmap candidates + k-mer fallback
    unmatched = collections.defaultdict(list)
    for f in fams:
        for a in f["anchors"]:
            if not a["matches"] and a["taxon_id"] in run_species_of_tx:
                unmatched[run_species_of_tx[a["taxon_id"]]].append(a)
    if unmatched and not args.no_kmer:
        log(f"k-mer fallback for {sum(map(len, unmatched.values()))} anchors in {len(unmatched)} proteomes")
        need_ids = {a["omaid"] for alist in unmatched.values() for a in alist}
        aseq = {}
        for f in fams:
            if need_ids & {a["omaid"] for a in f["anchors"]}:
                for k, sq in read_fasta(Path(args.anchors_dir) / f"{f['family']}.fa.gz"):
                    if k in need_ids:
                        aseq[k] = sq
        for n, (sp, alist) in enumerate(unmatched.items(), 1):
            roots = {a["oma_roothog"].replace("HOG:", "") for a in alist}
            cand = set()
            hm = sorted(Path(args.hogmaps).glob(f"{sp}.*hogmap"))
            if hm:
                with open(hm[0]) as fh:
                    for line in fh:
                        if line.startswith(("!", "qseqid")):
                            continue
                        p = line.split("\t", 2)
                        if len(p) > 1 and root_of(p[1]) in roots:
                            cand.add(p[0])
            if cand:
                ck = {pid: {sq[i:i + 5] for i in range(len(sq) - 4)} for pid, sq in read_fasta(files[sp]) if pid in cand}
                for a in alist:
                    sq = aseq.get(a["omaid"], "")
                    ak = {sq[i:i + 5] for i in range(len(sq) - 4)}
                    if not ak:
                        continue
                    best = max(((len(ak & k) / len(ak), pid) for pid, k in ck.items()), default=(0, None))
                    if best[0] >= args.min_kmer:
                        a["matches"].append((sp, best[1], "kmer", round(best[0], 3)))
            if n % 50 == 0:
                log(f"  ... {n}/{len(unmatched)}")
    for f in fams:
        for a in f["anchors"]:
            a["matches"].sort(key=lambda m: (m[2] != "md5", taxid_of(m[0]) != a["taxon_id"], -m[3]))
            if a["matches"]:
                a["run_species"], a["run_prot"], a["match"], a["score"] = a["matches"][0]
                a["run_gene"] = gene(a["run_species"], a["run_prot"])

    # ---------------------------------------------------------------- 4. RootHOGs.tsv (two passes)
    wanted = set()
    for (sp, pid) in shared_prot_md5:
        wanted.add(pid)
    for f in fams:
        for a in f["anchors"]:
            if a.get("run_gene"):
                wanted.update(isoforms(a["run_species"], a["run_gene"]))
    placed = {}
    with open(args.roothogs_tsv) as fh:
        next(fh)
        for line in fh:
            g, p, host = line.rstrip("\n").split("\t")[:3]
            if p in wanted:
                placed[p] = (g, host.replace("HOG:", ""))
    log(f"RootHOGs.tsv pass 1: {len(placed)} wanted proteins placed")

    def placement(sp, g):
        for iso in isoforms(sp, g):
            if iso in placed:
                return iso, placed[iso][0], placed[iso][1]
        return None, "unplaced", None

    for f in fams:
        for a in f["anchors"]:
            if a.get("run_gene"):
                a["placed_prot"], a["final"], a["host"] = placement(a["run_species"], a["run_gene"])
            else:
                a["placed_prot"], a["final"], a["host"] = None, "not-in-run", None

    # shared genes: OMA side (main isoform md5 -> run gene) and run side (run gene -> OMA root)
    shared_genes = {}   # (sp, gene) -> dict
    matched_keys = set()  # (taxid, md5) of OMA main isoforms found in the run
    for (sp, pid), h in shared_prot_md5.items():
        g = gene(sp, pid)
        key = (sp, g)
        rec = shared_genes.setdefault(key, {"sp": sp, "code": shared_tx[taxid_of(sp)], "gene": g, "oma": None})
        o = oma_by_md5.get((taxid_of(sp), h))
        if o is not None:
            matched_keys.add((taxid_of(sp), h))
        if o is not None and (rec["oma"] is None or pid == g):
            rec["oma"] = o
    for key, rec in shared_genes.items():
        rec["placed_prot"], rec["final"], rec["host"] = placement(*key)
        rec["oma_root"] = rec["oma"]["roothog"] if rec["oma"] and rec["oma"]["roothog"] else \
            ("no-HOG-in-OMA" if rec["oma"] else "not-in-OMA")
    not_in_run = collections.Counter(o["code"] for key, o in oma_by_md5.items()
                                     if key not in matched_keys and key[0] in run_species_of_tx)
    n_matched_genes = sum(1 for r in shared_genes.values() if r["oma"])
    log(f"shared proteomes: {len(shared_genes)} run genes, {n_matched_genes} matched to an OMA main isoform "
        f"({len(matched_keys)} distinct sequences)")

    shared_by_final = collections.defaultdict(list)
    shared_by_root = collections.defaultdict(list)
    for r in shared_genes.values():
        shared_by_final[r["final"]].append(r)
        shared_by_root[r["oma_root"]].append(r)
    oma_missing = collections.defaultdict(collections.Counter)   # OMA root -> proteome -> genes not found in run
    for (tx, h), o in oma_by_md5.items():
        if o["roothog"] and (tx, h) not in matched_keys and tx in run_species_of_tx:
            oma_missing[o["roothog"]][o["code"]] += 1
    touched = {a["final"] for f in fams for a in f["anchors"] if a["final"] not in ("unplaced", "not-in-run")}
    touched |= {r["final"] for f in fams for root in f["roots"] for r in shared_by_root.get(root, []) if r["final"] != "unplaced"}
    members = collections.defaultdict(list)
    with open(args.roothogs_tsv) as fh:
        next(fh)
        for line in fh:
            g, p, host = line.rstrip("\n").split("\t")[:3]
            if g in touched:
                members[g].append((p, host.replace("HOG:", "")))
    log(f"RootHOGs.tsv pass 2: {len(touched)} touched rootHOGs, {sum(map(len, members.values()))} members")

    # species of members (from the omamer rootHOG fasta headers) + merge lines
    prot_species = {}
    for host in {h for ms in members.values() for _, h in ms}:
        fa = Path(args.rhog_folder) / f"HOG_{host}.fa"
        if fa.exists():
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        parts = line[1:].split()[0].split("||")
                        if len(parts) >= 2:
                            prot_species[parts[0]] = parts[1]
    merge_line = {}
    for line in open(args.merging):
        if line.startswith("#"):
            continue
        ids = [x for x in line.rstrip("\n").split("\t") if x]
        for x in ids:
            merge_line[x] = ids

    # ---------------------------------------------------------------- 5. hogmap rank-1 of members of touched rootHOGs
    need = collections.defaultdict(set)
    for ms in members.values():
        for p, _ in ms:
            sp = prot_species.get(p)
            if sp:
                need[sp].add(p)
    for (sp, g), rec in shared_genes.items():
        if rec["oma_root"] in {r for f in fams for r in f["roots"]}:
            need[sp].update(isoforms(sp, g))
    rank1 = {}
    log(f"reading hogmaps of {len(need)} species")
    for n, (sp, prots) in enumerate(need.items(), 1):
        hm = sorted(Path(args.hogmaps).glob(f"{sp}.*hogmap"))
        if not hm:
            continue
        cols = None
        with open(hm[0]) as fh:
            for line in fh:
                if line.startswith("!"):
                    continue
                if cols is None:
                    cols = {c: i for i, c in enumerate(line.rstrip("\n").split("\t"))}
                    i_h, i_p = cols["hogid"], cols["family_p"]
                    continue
                q = line.split("\t", 1)[0]  # qseqid is the first column
                if q not in prots or q in rank1:
                    continue
                p = line.rstrip("\n").split("\t")
                if p[i_h] != "N/A":
                    rank1[q] = (root_of(p[i_h]), float(p[i_p]))
        if n % 200 == 0:
            log(f"  ... {n}/{len(need)}")

    def r1(p):
        return rank1.get(p, ("NA", float("nan")))

    # ---------------------------------------------------------------- 6. taxonomy + orthoXML chains
    parent, chains = {}, {}
    if args.orthoxml:
        want_x = {a["placed_prot"] for f in fams for a in f["anchors"] if a.get("placed_prot")}
        st = os.stat(args.orthoxml)
        source = {"path": os.path.abspath(args.orthoxml), "size": st.st_size, "mtime": int(st.st_mtime)}
        # one cache per orthoXML, so that jobs on different runs can share the kit folder
        tag = hashlib.md5(source["path"].encode()).hexdigest()[:10]
        cache = Path(args.cache_dir) / f"family_compare.oxml_cache.{tag}.json"
        c = json.load(open(cache)) if cache.exists() else {}
        if c.get("source") != source:  # extract of another orthoXML (another run): start over
            c = {"done": [], "parent": {}, "chains": {}}
        if want_x - set(c["done"]):
            log(f"parsing orthoXML for {len(want_x | set(c['done']))} proteins (slow) ...")
            parent, chains = parse_orthoxml(args.orthoxml, want_x | set(c["done"]))
            c = {"done": sorted(want_x | set(c["done"])), "parent": parent, "chains": chains, "source": source}
            json.dump(c, open(cache, "w"))
        parent, chains = c["parent"], c["chains"]
        log("orthoXML extract ready")
    if args.species_tree and not parent:
        parent = parse_newick_parents(args.species_tree)
    tax = Taxonomy(parent, names)

    def hog_at(a, level):
        c = chains.get(a.get("placed_prot") or "")
        if c is None:
            return ("unplaced", "singleton") if a["final"] in ("unplaced", "not-in-run") else ("not in orthoXML", a["final"])
        ch = c.get("chain")
        if not ch:
            return ("species-level paralogs", a["final"])
        older = set(tax.anc(level))
        for gid, tr, n in reversed(ch):
            if tr in older:
                return ("hog", gid)
        return ("younger", f"{ch[0][0].split('_')[0]} (starts at {tax.name(ch[0][1])})")

    # ---------------------------------------------------------------- 7. per-family analysis
    summary_rows, fam_table = [], []
    fam_roots_all = {r for f in fams for r in f["roots"]}
    for f in fams:
        fam = f["family"]
        fdir = out_dir / "families" / fam
        fdir.mkdir(parents=True, exist_ok=True)
        roots = f["roots"]
        R = []

        def W(s=""):
            R.append(s)

        seeds = "; ".join(f"{r['seed']} -> {r['omaid']} {r['canonicalid']} {r['oma_hog_id']} (root {r['roothog']} @ {r['root_level']}, "
                          f"{r['n_root_members']} members)" for r in f["resolved"]) or "-"
        W(f"# {fam}: OMA vs FastOMA (eukaryoma run)")
        W(f"- seeds: {seeds}")
        if f.get("expected"):
            W(f"- expected history (table): {f['expected']}")
        if f.get("notes"):
            W(f"- notes (table): {f['notes']}")
        anc_all = f["anchors"]
        mapped = [a for a in anc_all if a.get("run_prot")]
        W(f"- OMA anchors: {len(anc_all)} proteins / {len({a['species'] for a in anc_all})} species in {len(roots)} OMA root HOG(s) "
          f"({', '.join(roots)}); found in the run: {len(mapped)} ({sum(a['match'] == 'md5' for a in mapped)} identical, "
          f"{sum(a['match'] == 'kmer' for a in mapped)} k-mer)")

        # ---- A. shared proteomes, exact
        fam_genes = [r for root in roots for r in shared_by_root.get(root, [])]
        missing = collections.Counter()
        for root in roots:
            missing.update(oma_missing.get(root, {}))
        verdict, causes, main_hog, recall_s, purity_s = "NO SHARED GENES", [], "-", "NA", "NA"
        n_unassigned = "NA"
        oma_levels = ", ".join(sorted({r["root_level"] for r in f["resolved"] if r.get("root_level")})) or "?"

        def fastoma_root_level(hog_id):
            for a in mapped:
                c = chains.get(a.get("placed_prot") or "")
                if a["final"] == hog_id and c and c["chain"]:
                    return tax.name(c["chain"][0][1])
            return "?"
        insert_at = len(R)  # the verdict block is inserted here, right after the header
        W("\n## A. Exact comparison on the 11 shared proteomes (gene level)")
        root_main, mains, per_root_rows, foreign_rows = {}, [], [], []
        n_foreign = n_unassigned_i = n_notoma = in_fam = n_main = 0
        if fam_genes:
            n_fam = len(fam_genes)
            dist = collections.Counter(r["final"] for r in fam_genes)
            # every OMA root HOG is compared with its own main FastOMA rootHOG: when OMA has several root HOGs for a
            # family and FastOMA keeps them apart too, that is agreement, not a split
            split_pieces = []
            for root in roots:
                gr = [r for r in fam_genes if r["oma_root"] == root]
                if not gr:
                    continue
                d = collections.Counter(r["final"] for r in gr)
                pd_ = {k: v for k, v in d.items() if k != "unplaced"}
                m = max(pd_, key=pd_.get) if pd_ else "unplaced"
                root_main[root] = m
                others = sorted(((k, v) for k, v in pd_.items() if k != m), key=lambda x: -x[1])
                if others and sum(v for _, v in others) >= max(2, 0.1 * len(gr)):  # scattered strays add up
                    split_pieces.append((root, m, others, len(gr)))
                per_root_rows.append((root, len(gr), m, d.get(m, 0), others, d.get("unplaced", 0)))
            mains = [m for m in dict.fromkeys(root_main[r] for r in roots if r in root_main) if m != "unplaced"]
            placed_d = {k: v for k, v in dist.items() if k != "unplaced"}
            main_hog = max(placed_d, key=placed_d.get) if placed_d else "unplaced"
            n_in_main = sum(1 for r in fam_genes if r["final"] != "unplaced" and r["final"] == root_main.get(r["oma_root"]))
            recall = n_in_main / n_fam
            # purity over the family's main rootHOG(s): family genes / genes that OMA assigns to some root HOG
            main_rows = [r for m in mains for r in shared_by_final.get(m, [])]
            comp = collections.Counter(r["oma_root"] for r in main_rows)
            in_fam = sum(v for k, v in comp.items() if k in roots)
            n_unassigned = n_unassigned_i = comp.get("no-HOG-in-OMA", 0)
            n_notoma = comp.get("not-in-OMA", 0)
            n_total = sum(comp.values())
            n_main = n_total - n_unassigned_i - n_notoma
            purity = in_fam / n_main if n_main else 0
            recall_s, purity_s = f"{recall:.0%}", (f"{purity:.0%}" if n_main else "NA")
            unpl = dist.get("unplaced", 0)
            foreign = {k: v for k, v in comp.items() if k not in roots and k not in ("no-HOG-in-OMA", "not-in-OMA")}
            foreign_rows = [r for r in main_rows if r["oma_root"] in foreign]
            n_foreign = sum(foreign.values())
            roots_per_final = collections.defaultdict(set)
            for r in fam_genes:
                if r["final"] != "unplaced":
                    roots_per_final[r["final"]].add(r["oma_root"])
            joins = {k: v for k, v in roots_per_final.items() if len(v) > 1}
            flags = []
            if split_pieces:
                flags.append("SPLIT")
            if purity < 0.9 and n_foreign >= 2:
                flags.append("MERGED")
            if unpl >= max(2, 0.2 * n_fam):
                flags.append("GENES UNPLACED")
            if joins:
                flags.append("JOINS OMA ROOTS")
            verdict = " + ".join(flags) if flags else ("CORRESPOND" if recall >= 0.9 else "MINOR DIFFERENCES")
            per_root = collections.Counter(r["oma_root"] for r in fam_genes)
            W(f"OMA: {n_fam} genes in " + ", ".join(f"{r} ({per_root[r]})" for r in roots) + "; per proteome: "
              + ", ".join(f"{c}:{v}" for c, v in sorted(collections.Counter(r["code"] for r in fam_genes).items())))
            if missing:
                W(f"(+ {sum(missing.values())} OMA genes of the family whose sequence is not in the run proteome: "
                  + ", ".join(f"{c}:{v}" for c, v in sorted(missing.items())) + ")")
            W(f"root level: OMA {oma_levels}; FastOMA main rootHOG {fastoma_root_level(main_hog)}")
            W(f"FastOMA: main rootHOG(s) **{', '.join(mains) or 'none'}** hold {n_in_main}/{n_fam} family genes, each OMA root HOG "
              f"counted in its own main rootHOG (recall {recall_s}); they hold {n_total} shared-proteome genes: {in_fam} of the "
              f"family, {n_foreign} of other OMA root HOGs (purity {purity_s}), {n_unassigned_i} that OMA leaves outside any HOG, "
              f"{n_notoma} not matched to OMA")
            W("\nper OMA root HOG:")
            W("OMA root HOG | genes | main FastOMA rootHOG (genes) | other FastOMA rootHOGs (genes) | unplaced")
            W("---|---|---|---|---")
            for root, n, m, nm, others, un in per_root_rows:
                W(f"{root} ({', '.join(root_label.get(root, [])[:2])}) | {n} | {m} ({nm}) | "
                  + (", ".join(f"{k} ({v})" for k, v in others[:5]) or "-") + f" | {un}")
            W("\nfamily genes per FastOMA rootHOG (shared proteomes):")
            W("FastOMA rootHOG | genes | OMA roots | per proteome | omamer input rootHOG(s) | rank-1 roots (family_p median)")
            W("---|---|---|---|---|---")
            for k, v in sorted(dist.items(), key=lambda x: -x[1]):
                gs = [r for r in fam_genes if r["final"] == k]
                hosts = collections.Counter(r["host"] for r in gs if r["host"])
                rr = [r1(r["placed_prot"] or r["gene"]) for r in gs]
                r1s = collections.Counter(x[0] for x in rr)
                fps = [x[1] for x in rr if x[1] == x[1]]
                W(f"{k} | {v} | " + ", ".join(f"{a}:{b}" for a, b in collections.Counter(r["oma_root"] for r in gs).most_common()) + " | "
                  + ", ".join(f"{c}:{n}" for c, n in sorted(collections.Counter(r["code"] for r in gs).items()))
                  + " | " + (", ".join(f"{h}:{n}" for h, n in hosts.most_common(3)) or "-")
                  + " | " + ", ".join(f"{h}:{n}" for h, n in r1s.most_common(3))
                  + f" ({round(statistics.median(fps), 1) if fps else 'NA'})")
            hosts_main = collections.Counter(r["host"] for r in main_rows if r["host"])
            mline = set()
            for h in hosts_main:
                mline |= set(merge_line.get(h, [h]))
            if n_foreign:
                W(f"\nother OMA root HOGs inside the main rootHOG(s) (shared proteomes): {n_foreign} genes from {len(foreign)} "
                  f"root HOGs; omamer input rootHOG(s) {', '.join(sorted(hosts_main)) or '-'}, merge line(s): "
                  f"{' + '.join(sorted(mline)) or '-'}")
                W("OMA root HOG | genes | example ids | their omamer rank-1 roots (family_p median) | in merge line?")
                W("---|---|---|---|---")
                for k, v in sorted(foreign.items(), key=lambda x: -x[1])[:15]:
                    gs = [r for r in foreign_rows if r["oma_root"] == k]
                    rr = [r1(r["placed_prot"]) for r in gs]
                    fps = [x[1] for x in rr if x[1] == x[1]]
                    W(f"{k} | {v} | {', '.join(root_label.get(k, [])[:3]) or '-'} | "
                      + ", ".join(f"{h}:{n}" for h, n in collections.Counter(x[0] for x in rr).most_common(3))
                      + f" ({round(statistics.median(fps), 1) if fps else 'NA'}) | " + ("yes" if k in mline else "no"))
            # ---- B. causes
            for root, m, others, n_root in split_pieces:
                gr = [r for r in fam_genes if r["oma_root"] == root]
                hm = {r["host"] for r in gr if r["final"] == m}
                strays = [r for r in gr if r["final"] not in (m, "unplaced")]
                same = [r for r in strays if r["host"] in hm]
                diff = [r for r in strays if r["host"] not in hm]
                txt = (f"split of {root} ({', '.join(root_label.get(root, [])[:1]) or '-'}): {len(strays)} of {n_root} genes "
                       f"outside its main rootHOG {m}, in {len(others)} other FastOMA rootHOG(s) "
                       f"({', '.join(f'{k}:{v}' for k, v in others[:4])}{', ...' if len(others) > 4 else ''})")
                if same:
                    txt += (f"; {len(same)} from the same omamer input rootHOG ({','.join(sorted(h for h in hm if h))}) -> "
                            f"separated during subHOG inference (MSA row-filter freezing, or a duplication above the top "
                            f"speciation node)")
                if diff:
                    r1s = collections.Counter(r1(r["placed_prot"])[0] for r in diff)
                    txt += (f"; {len(diff)} from other omamer input rootHOGs "
                            f"({','.join(sorted({r['host'] for r in diff if r['host']}))}), omamer rank-1 "
                            + ", ".join(f"{h}:{n}" for h, n in r1s.most_common(3)) + " -> omamer placement / rootHOG merging")
                causes.append(txt)
            if unpl >= max(2, 0.2 * n_fam):
                gs = [r for r in fam_genes if r["final"] == "unplaced"]
                no_hit = sum(r1(r["gene"])[0] == "NA" for r in gs)
                causes.append(f"{unpl} family genes unplaced (not in any FastOMA HOG): {no_hit} without omamer hit, "
                              f"{unpl - no_hit} with a hit (singleton after subHOG inference, or dropped)")
            if n_foreign and purity < 0.9:
                gs = foreign_rows
                weak = sum(r1(r["placed_prot"])[0] in roots and r1(r["placed_prot"])[1] < args.weak_fp for r in gs)
                strong_fam = sum(r1(r["placed_prot"])[0] in roots and r1(r["placed_prot"])[1] >= args.weak_fp for r in gs)
                via_merge = sum(r1(r["placed_prot"])[0] not in roots and r1(r["placed_prot"])[0] in mline for r in gs)
                other = len(gs) - weak - strong_fam - via_merge
                causes.append(f"merge: {len(gs)} genes of other OMA root HOGs in {', '.join(mains)}: {weak} with a weak omamer "
                              f"rank-1 hit to the family (family_p<{args.weak_fp:g}, placed without score threshold), {strong_fam} "
                              f"with a confident rank-1 hit to the family (omamer and OMA disagree), {via_merge} via rootHOG "
                              f"merging (own omamer root in the merge line), {other} other")
            for k, rs_ in joins.items():
                causes.append(f"FastOMA rootHOG {k} joins the OMA root HOGs {', '.join(sorted(rs_))} "
                              f"(input rootHOG(s): {', '.join(sorted({r['host'] for r in fam_genes if r['final'] == k and r['host']}))})")
        else:
            W("no gene of this family in the shared proteomes (OMA main isoforms not found in the run or family absent)")
        block = ["", "## Verdict", "**" + verdict + "**" + (
            f" - main FastOMA rootHOG {main_hog} (root {fastoma_root_level(main_hog)}; OMA root {oma_levels}): recall {recall_s}, "
            f"purity {purity_s} on the shared proteomes" if fam_genes else "")]
        block += [f"- {c}" for c in causes] or (["- no split or merge detected on the shared proteomes"] if fam_genes else
                                                ["- no gene of this family found in the shared proteomes: see section C"])
        R[insert_at:insert_at] = block

        # ---- C. all anchors
        W("\n## C. All OMA anchors (all species found in the run) per FastOMA rootHOG")
        W("FastOMA rootHOG | anchors | anchor species | rootHOG size | species | clades (top) | weak rank-1 (fp<"
          f"{args.weak_fp:g}) | omamer input rootHOG(s) [merge line]")
        W("---|---|---|---|---|---|---|---")
        by_final = collections.defaultdict(list)
        for a in mapped:
            by_final[a["final"]].append(a)
        rh_rows = []
        for i_k, (k, grp) in enumerate(sorted(by_final.items(), key=lambda x: -len(x[1]))):
            if k in members:
                ms = members[k]
                sps = {prot_species.get(p) for p, _ in ms} - {None}
                clades = collections.Counter(tax.clade(s) for s in sps)
                fps = [r1(p)[1] for p, _ in ms if r1(p)[1] == r1(p)[1]]
                weak = sum(x < args.weak_fp for x in fps)
                hosts = collections.Counter(h for _, h in ms)
                hs = ", ".join(f"{h}:{n}" + (f" [{'+'.join(merge_line[h][1:]) if len(merge_line.get(h, [])) > 1 else ''}]"
                                             if len(merge_line.get(h, [])) > 1 else "") for h, n in hosts.most_common(2))
                if i_k < 12:
                    W(f"{k} | {len(grp)} | {len({a['species'] for a in grp})} | {len(ms)} | {len(sps)} | "
                      + ", ".join(f"{c}:{n}" for c, n in clades.most_common(4)) + f" | {pct(weak, len(fps))} | {hs}")
                rh_rows.append([k, len(grp), len({a["species"] for a in grp}), len(ms), len(sps),
                                round(100 * weak / len(fps), 1) if fps else "", ";".join(f"{h}:{n}" for h, n in hosts.most_common()),
                                "+".join(sorted({x for h in hosts for x in merge_line.get(h, [h])})),
                                ";".join(f"{c}:{n}" for c, n in clades.most_common()), fastoma_root_level(k)])
            else:
                if i_k < 12:
                    W(f"{k} | {len(grp)} | {len({a['species'] for a in grp})} | - | - | - | - | -")
                rh_rows.append([k, len(grp), len({a["species"] for a in grp}), "", "", "", "", "", "", ""])

        # ---- D. levels
        pa_id = (f.get("path_anchor") or "").strip()
        pa = next((a for a in mapped if pa_id and pa_id in (a["omaid"], a["canonicalid"])), None)
        if pa is None:
            seed_ids = {r["omaid"] for r in f["resolved"]}
            pa = next((a for a in mapped if a["omaid"] in seed_ids), None)
        W("\n## D. Level by level (lineage of the path anchor; anchors of all species)")
        lv_rows = []
        if pa is None or not chains:
            W("not available (path anchor not found in the run, or no orthoXML given)")
        else:
            W(f"path anchor {pa['canonicalid'] or pa['omaid']} = {pa['placed_prot']} in {pa['final']}")
            W("level | anchors below | status | HOGs at this level (anchors)")
            W("---|---|---|---")
            for i_l, L in enumerate(list(reversed(tax.anc(pa["run_species"])))[:-1]):
                below = [a for a in mapped if L in tax.anc(a["run_species"])]
                if not below:
                    continue
                b = collections.Counter(hog_at(a, L) for a in below)
                hogs = [k for k in b if k[0] == "hog"]
                status = "UNIQUE" if len(b) == 1 and hogs else ("SPLIT" if len(b) > 1 else "NO HOG AT THIS LEVEL")
                W(f"{tax.label(L)} | {len(below)} | {status} | " + "; ".join(
                    f"{'' if k[0] == 'hog' else k[0] + ' '}{k[1]}: {v}" for k, v in b.most_common(4)))
                pb = hog_at(pa, L)
                for (kind, bid), v in b.most_common():
                    lv_rows.append([i_l, L, tax.name(L), len(below), status, kind, bid, v, (kind, bid) == pb])

        (fdir / "report.md").write_text("\n".join(R) + "\n")
        with open(fdir / "anchors.tsv", "w") as fh:
            cols = ["omaid", "canonicalid", "species", "taxon_id", "oma_hog_id", "oma_roothog", "run_species", "run_prot",
                    "match", "score", "run_gene", "placed_prot", "final", "host"]
            fh.write("\t".join(cols + ["rank1_root", "rank1_fp", "species_in_run"]) + "\n")
            for a in anc_all:
                rr = r1(a.get("placed_prot") or a.get("run_prot") or "")
                fh.write("\t".join(str(a.get(c, "")) for c in cols) + f"\t{rr[0]}\t{rr[1]}\t{a['taxon_id'] in run_species_of_tx}\n")
        with open(fdir / "shared_genes.tsv", "w") as fh:
            fh.write("proteome\tgene\tplaced_prot\tOMA_omaid\tOMA_canonical\tOMA_root\tin_family\tFastOMA_rootHOG\thost\t"
                     "rank1_root\trank1_fp\troot_main_rootHOG\n")
            mains_set = set(mains) | ({main_hog} if main_hog not in ("-", "unplaced") else set())
            rel = [r for r in shared_genes.values() if r["oma_root"] in roots or r["final"] in mains_set]
            for r in rel:
                rr = r1(r["placed_prot"] or r["gene"])
                fh.write("\t".join(map(str, [r["code"], r["gene"], r["placed_prot"], r["oma"]["omaid"] if r["oma"] else "",
                                             r["oma"]["canonicalid"] if r["oma"] else "", r["oma_root"], r["oma_root"] in roots,
                                             r["final"], r["host"], rr[0], rr[1], root_main.get(r["oma_root"], "")])) + "\n")
        with open(fdir / "per_root.tsv", "w") as fh:
            fh.write("oma_root\texample_ids\tgenes\tmissing_from_run\tmain_rootHOG\tgenes_in_main\tother_rootHOGs\tunplaced\n")
            for root, n, m, nm, others, un in per_root_rows:
                fh.write(f"{root}\t{','.join(root_label.get(root, [])[:3])}\t{n}\t{sum(oma_missing.get(root, {}).values())}\t{m}\t"
                         f"{nm}\t{';'.join(f'{k}:{v}' for k, v in others)}\t{un}\n")
        with open(fdir / "roothogs.tsv", "w") as fh:
            fh.write("rootHOG\tanchors\tanchor_species\tsize\tspecies\tweak_rank1_pct\tinput_rootHOGs\tmerge_line\tclades\t"
                     "root_level\n")
            for row in rh_rows:
                fh.write("\t".join(map(str, row)) + "\n")
        with open(fdir / "levels.tsv", "w") as fh:
            fh.write("level_index\tlevel\tlevel_name\tanchors_below\tstatus\tbucket_kind\tbucket\tanchors\tpath_anchor_bucket\n")
            for row in lv_rows:
                fh.write("\t".join(map(str, row)) + "\n")
        fam_table.append({
            "family": fam, "oma_roots": ",".join(roots), "oma_root_levels": oma_levels, "shared_genes": len(fam_genes),
            "missing_from_run": sum(missing.values()), "main_rootHOG": main_hog, "main_rootHOGs": ",".join(mains),
            "fastoma_root_level": fastoma_root_level(main_hog) if main_hog not in ("-", "unplaced") else "",
            "recall_pct": round(100 * recall, 1) if fam_genes else "", "purity_pct": round(100 * purity, 1) if fam_genes and n_main else "",
            "genes_in_root_main": sum(r[3] for r in per_root_rows),
            "genes_split": sum(sum(v for _, v in r[4]) for r in per_root_rows), "genes_unplaced": sum(r[5] for r in per_root_rows),
            "foreign_genes": n_foreign, "foreign_roots": len({r["oma_root"] for r in foreign_rows}),
            "outside_oma_genes": n_unassigned_i, "nomatch_genes": n_notoma,
            "anchors": len(anc_all), "anchors_mapped": len(mapped), "anchors_md5": sum(a["match"] == "md5" for a in mapped),
            "verdict": verdict, "causes": " || ".join(causes),
            "path_anchor": (pa["canonicalid"] or pa["omaid"]) if pa else ""})
        summary_rows.append((fam, ", ".join(roots) + f" ({oma_levels})", sum(1 for _ in fam_genes),
                             f"{main_hog} ({fastoma_root_level(main_hog) if main_hog not in ('-', 'unplaced') else '-'})",
                             recall_s, purity_s, n_unassigned, verdict,
                             (causes[0] if causes else "-").replace("|", "/")))
        log(f"{fam}: {verdict}")

    # ---------------------------------------------------------------- 8. global overview + summary
    S = ["# Family comparison: OMA database vs FastOMA eukaryoma run",
         f"- shared proteomes: {', '.join(sorted(set(shared_tx.values())))}; run genes {len(shared_genes)}, "
         f"matched to an OMA main isoform {n_matched_genes}",
         "- OMA main isoforms not found in the run (sequence differs or protein missing): "
         + (", ".join(f"{k}:{v}" for k, v in not_in_run.most_common()) or "none"),
         "", "How to read: OMA side = the OMA root HOG(s) of the family seeds; comparison on the genes of the 11 shared "
         "proteomes (same source in OMA and eukaryoma, matched by identical sequence, isoforms collapsed to genes).",
         "recall = family genes that sit in the main FastOMA rootHOG of their own OMA root HOG / family genes (several OMA "
         "root HOGs kept apart by FastOMA count as agreement); purity = family genes / shared-proteome genes "
         "of the family's main FastOMA rootHOG(s) that OMA assigns to any root HOG (genes OMA leaves outside every HOG are counted separately "
         "as '+ genes outside OMA HOGs': extra coverage of FastOMA, not a merge). Verdicts: CORRESPOND (recall>=90%, purity>=90%); SPLIT (for an OMA root HOG, >= max(2, 10%) of its genes "
         "sit in other FastOMA rootHOGs than its main one, scattered strays included); MERGED (purity<90% and >= 2 genes of other OMA root HOGs); JOINS OMA ROOTS "
         "(the family's OMA root HOGs end up together - may be biologically right when OMA splits a family); GENES UNPLACED "
         "(>= max(2, 20%) family genes not in any FastOMA HOG). Causes: same omamer input rootHOG -> split in subHOG "
         "inference; different input rootHOGs -> split at omamer placement / rootHOG merging; foreign genes with weak omamer "
         "rank-1 (family_p<70) to the family -> placement without score threshold; foreign roots in the merge line -> "
         "merge_rhogs2.",
         "", "## Families", "family | OMA root HOG(s) (root level) | shared genes | main FastOMA rootHOG (root level) | recall | purity "
         "| + genes outside OMA HOGs | verdict | main cause",
         "---|---|---|---|---|---|---|---|---"]
    for row in summary_rows:
        S.append(" | ".join(map(str, row)))
    # global: every OMA root HOG with >= 3 shared genes
    by_root = collections.defaultdict(list)
    for r in shared_genes.values():
        if r["oma"] and r["oma"]["roothog"]:
            by_root[r["oma"]["roothog"]].append(r)
    by_final = collections.defaultdict(list)
    for r in shared_genes.values():
        if r["final"] != "unplaced":
            by_final[r["final"]].append(r)
    stats = collections.Counter()
    split_list, merged_list, global_rows = [], [], []
    for root, gs in by_root.items():
        if len(gs) < 3:
            continue
        d = collections.Counter(r["final"] for r in gs if r["final"] != "unplaced")
        unpl = sum(1 for r in gs if r["final"] == "unplaced")
        if not d:
            stats["all unplaced"] += 1
            global_rows.append([root, ",".join(root_label.get(root, [])[:2]), len(gs), 0, "unplaced", 0, unpl, "", 0, False, False])
            continue
        top, nt = d.most_common(1)[0]
        comp = collections.Counter(r["oma_root"] for r in by_final[top] if r["oma"] and r["oma"]["roothog"])
        purity = comp[root] / sum(comp.values()) if comp else 1.0
        n_foreign_g = sum(v for k, v in comp.items() if k != root)
        split = sum(v for k, v in d.items() if k != top) >= max(2, 0.1 * len(gs))  # scattered strays add up
        merged = purity < 0.9 and n_foreign_g >= 2
        stats["split" if split else "not split"] += 1
        stats["merged (purity<0.9, >=2 foreign genes)" if merged else "pure"] += 1
        global_rows.append([root, ",".join(root_label.get(root, [])[:2]), len(gs), len(d), top, nt, unpl,
                            round(100 * purity, 1), n_foreign_g, bool(split), merged])
        if split:
            split_list.append((len(d), root, len(gs), top))
    for fh_id, gs in by_final.items():
        roots_in = collections.Counter(r["oma_root"] for r in gs if r["oma"] and r["oma"]["roothog"])
        big = [k for k, v in roots_in.items() if v >= 2]
        if len(big) >= 2:
            merged_list.append((len(big), fh_id, len(gs), roots_in.most_common(4)))
    S += ["", "## Global overview (all OMA root HOGs with >= 3 genes in the shared proteomes)",
          ", ".join(f"{k}: {v}" for k, v in stats.most_common()),
          "", "FastOMA rootHOGs joining the most OMA root HOGs (>= 2 shared genes each):",
          "FastOMA rootHOG | OMA roots | shared genes | top OMA roots (example ids)", "---|---|---|---"]
    for n, fh_id, ng, top in sorted(merged_list, reverse=True)[:25]:
        S.append(f"{fh_id} | {n} | {ng} | " + "; ".join(f"{k}:{v} ({','.join(root_label.get(k, [])[:2])})" for k, v in top))
    S += ["", "OMA root HOGs split over the most FastOMA rootHOGs:", "OMA root HOG | FastOMA rootHOGs | shared genes | example ids",
          "---|---|---|---"]
    for n, root, ng, top in sorted(split_list, reverse=True)[:25]:
        S.append(f"{root} | {n} | {ng} | {','.join(root_label.get(root, [])[:3])}")
    (out_dir / "SUMMARY.md").write_text("\n".join(S) + "\n")
    if fam_table:
        with open(out_dir / "families.tsv", "w") as fh:
            cols = list(fam_table[0])
            fh.write("\t".join(cols) + "\n")
            for row in fam_table:
                fh.write("\t".join(str(row[c]) for c in cols) + "\n")
    with open(out_dir / "global_roots.tsv", "w") as fh:
        fh.write("oma_root\texample_ids\tgenes\tn_fastoma_rootHOGs\tmain_rootHOG\tgenes_in_main\tunplaced\tpurity_pct\t"
                 "foreign_genes\tsplit\tmerged\n")
        for row in global_rows:
            fh.write("\t".join(map(str, row)) + "\n")
    with open(out_dir / "report_format.txt", "w") as fh:
        fh.write("3\n")  # 3: split = scattered strays add up (kit v1.0)
    log(f"done: {out_dir}/SUMMARY.md and {len(summary_rows)} family folders")


if __name__ == "__main__":
    main()
