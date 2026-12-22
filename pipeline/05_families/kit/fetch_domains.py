#!/usr/bin/env python3
"""Domain architectures (CATH/Gene3D, from the OMA browser) of the genes behind each family's verdict.

For every family of a family_compare report folder (report format >= 2), the genes are grouped as on the family page:
  main      family genes in a main FastOMA rootHOG (shared proteomes; OMA anchors of other species added when the
            shared proteomes give fewer than 8)
  split     family genes in another FastOMA rootHOG (shared proteomes), plus the OMA anchors (any species) that FastOMA
            put there; the largest such rootHOGs
  unplaced  family genes in no FastOMA HOG
  merged    genes of another OMA root HOG inside the main rootHOG(s) (shared proteomes), one group per OMA root HOG
  outside   genes of the main rootHOG(s) that OMA puts in no HOG
Their domains come from the OMA browser API (/api/protein/<id>/domains/, the annotation the browser shows in its HOG
table; the table export leaves that column empty). An annotation is used only when the MD5 of the annotated sequence
equals the MD5 of the sequence that was compared (OMA release of the kit tables), so it describes exactly that protein.
Domain names: the CATH name given by OMA, completed with the InterPro entry that integrates the Gene3D superfamily
(EBI InterPro API), written to domain_names.tsv in the report folder.
Writes families/<family>/domains.tsv; plot_family_reports.py then adds a domain page after each family page.
Split-tree pages (split_trees.py): the proteins of the frozen MSAs are mostly not in OMA, so their domains come from
the EukaryOMA website API (same proteomes as the eukaryoma runs; the MD5 must equal the run's sequence), written to
families/<family>/split_trees/msa_domains.json; the page then colours each residue by its domain.
Needs internet (run it on the laptop, after copying the report); a cache makes reruns instant:
  python3 the analysis kit/fetch_domains.py reports/<run>/family_reports_<date> [--families a,b]
"""
import argparse
import collections
import csv
import gzip
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).parent
API = "https://omabrowser.org/api"
EUK = "https://eukaryoma.unil.ch/api"
EBI = "https://www.ebi.ac.uk/interpro/api/entry"
UA = "the analysis kit/fetch_domains (DessimozLab)"
PROTEOMES = ["HUMAN", "DANRE", "DROME", "CAEEL", "NEMVE", "TRIAD", "AMPQE", "MNELE", "MONBE", "YEAST", "CHLRE"]
COLS = ["group_kind", "group_id", "group_label", "group_size", "source", "species", "gene", "omaid", "length",
        "md5_ok", "architecture", "regions"]


def tsv(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def get_json(url, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if k == tries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            if k == tries - 1:
                raise
        time.sleep(2 * (k + 1))


def regions_of(d):
    """[(domainid, name, [(start, end), ...])] ordered by start; discontinuous domains keep all their segments"""
    out = []
    for r in (d or {}).get("regions", []):
        if r.get("source") == "n/a" or not (r.get("domainid") or "").strip():
            continue  # OMA's placeholder for a stretch without a CATH assignment: not a domain
        locs = [int(x) for x in str(r.get("location", "")).split(":") if x.strip().isdigit()]
        segs = sorted(zip(locs[0::2], locs[1::2]))
        if segs:
            out.append((r["domainid"].strip(), r.get("name", ""), segs))
    return sorted(out, key=lambda x: x[2][0][0])


def architecture(regs):
    """domain ids in sequence order, consecutive repeats collapsed: '3.40.50.410 2.10.25.10x4'"""
    arch = []
    for did, _, _ in regs:
        if arch and arch[-1][0] == did:
            arch[-1][1] += 1
        else:
            arch.append([did, 1])
    return " ".join(d + (f"x{n}" if n > 1 else "") for d, n in arch) or "no domain"


def interpro_name(did):
    """name of the InterPro entry that integrates the Gene3D superfamily G3DSA:<did> (CATH names are often empty)"""
    m = (get_json(f"{EBI}/cathgene3d/G3DSA:{did}/") or {}).get("metadata", {})
    out = {"interpro_id": m.get("integrated") or "", "interpro_name": "", "interpro_short": ""}
    n = m.get("name")
    if isinstance(n, dict):
        out["interpro_name"], out["interpro_short"] = n.get("name") or "", n.get("short") or ""
    elif isinstance(n, str):
        out["interpro_name"] = n
    if out["interpro_id"]:
        n = ((get_json(f"{EBI}/interpro/{out['interpro_id']}/") or {}).get("metadata", {}).get("name")) or {}
        if isinstance(n, dict) and n.get("name"):
            out["interpro_name"], out["interpro_short"] = n["name"], n.get("short") or ""
    return out


def split_msa_domains(rep, fams, cache, offline):
    """domains of the rows of the frozen MSAs (split_trees/*.json with residue runs) -> split_trees/msa_domains.json"""
    import concurrent.futures as cf
    import re
    import urllib.parse

    def candidates(prot):
        out = [prot, prot.rsplit("_", 1)[0]]
        m = re.match(r"^([A-Z][A-Z0-9]{4})0*(\d+)$", prot)   # OMA proteomes: run HUMAN034529 = OMA HUMAN34529
        if m:
            out.append(m.group(1) + m.group(2).rjust(5, "0"))
        return list(dict.fromkeys(out))

    def fetch(prot):
        try:
            return _fetch(prot)
        except Exception as e:  # not cached: retried on the next run
            print(f"  {prot}: {e}", file=sys.stderr)
            return None

    def _fetch(prot):
        for c in candidates(prot):
            hits = get_json(f"{EUK}/xref/?search={urllib.parse.quote(c)}") or []
            entries = list(dict.fromkeys(h["entry_nr"] for h in hits if h.get("entry_nr")))
            if entries:
                return [get_json(f"{EUK}/protein/{e}/domains/") or {} for e in entries[:3]]
        return []

    n_done = 0
    for row in fams:
        sdir = rep / "families" / row["family"] / "split_trees"
        if not sdir.is_dir():
            continue
        want = {}
        for js in sorted(sdir.glob("*.json")):
            if js.name == "msa_domains.json":
                continue
            d = json.load(open(js))
            for k in ("first", "last"):
                for r in ((d.get(k) or {}).get("msa") or {}).get("rows", []):
                    if r.get("md5"):
                        want[r["id"]] = r["md5"]
        if not want:
            continue
        todo = [p for p in want if f"euk:{p}" not in cache]
        if todo and not offline:
            with cf.ThreadPoolExecutor(max_workers=6) as ex:
                for p, res in zip(todo, ex.map(fetch, todo)):
                    if res is not None:
                        cache[f"euk:{p}"] = res
        out = {}
        for p, md5 in want.items():
            found = cache.get(f"euk:{p}") or []
            d = next((x for x in found if x.get("seq_id") == md5), None)
            out[p] = {"md5_ok": d is not None, "length": (d or {}).get("length", ""),
                      "regions": [[did, name, segs] for did, name, segs in regions_of(d)] if d else []}
        with open(sdir / "msa_domains.json", "w") as fh:
            json.dump(out, fh)
        n_done += len(out)
        print(f"{row['family']}: split-tree MSA rows {sum(v['md5_ok'] for v in out.values())}/{len(out)} annotated "
              "(EukaryOMA website, MD5 equal to the run's sequence)", file=sys.stderr)
    return n_done


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("report", help="family_reports_<date> folder written by family_compare.py (format >= 2)")
    ap.add_argument("--families", help="comma-separated subset")
    ap.add_argument("--kit", default=str(HERE), help="kit folder with oma_shared/ and anchors/ (default: this script's)")
    ap.add_argument("--cache", help="domain cache (default: oma_domains_cache.json.gz next to the report folder)")
    ap.add_argument("--max-anchors", type=int, default=20, help="OMA anchors per split rootHOG (default 20)")
    ap.add_argument("--max-split", type=int, default=4, help="split rootHOGs per family (largest first, default 4)")
    ap.add_argument("--max-merged", type=int, default=5, help="merged OMA root HOGs per family (largest, default 5)")
    ap.add_argument("--offline", action="store_true", help="use the cache only (no network)")
    ap.add_argument("--no-interpro", action="store_true", help="do not look up domain names at InterPro")
    ap.add_argument("--no-split-msa", action="store_true", help="skip the domains of the split-tree MSA rows")
    args = ap.parse_args()
    rep, kit = Path(args.report), Path(args.kit)
    if not (rep / "families.tsv").exists():
        sys.exit(f"{rep}: no families.tsv (report format 1); rerun family_compare with the current kit")
    cache_path = Path(args.cache) if args.cache else rep.parent / "oma_domains_cache.json.gz"
    cache = json.load(gzip.open(cache_path, "rt")) if cache_path.exists() else {}
    n_cached = len(cache)

    md5 = {r["omaid"]: r["md5"] for r in tsv(kit / "oma_shared" / "oma_shared_main.tsv.gz")}
    fams = tsv(rep / "families.tsv")
    if args.families:
        keep = set(args.families.split(","))
        fams = [r for r in fams if r["family"] in keep]
    fetched = failed = 0

    def domains(omaid):
        nonlocal fetched, failed
        if omaid not in cache:
            if args.offline:
                return None
            try:
                cache[omaid] = get_json(f"{API}/protein/{omaid}/domains/")
                fetched += 1
            except Exception as e:  # keep going; the gene is reported without annotation
                print(f"  {omaid}: {e}", file=sys.stderr)
                failed += 1
                return None
            if fetched % 100 == 0:
                print(f"  {fetched} proteins fetched", file=sys.stderr)
        return cache[omaid]

    for row in fams:
        fam = row["family"]
        fdir = rep / "families" / fam
        if not (fdir / "shared_genes.tsv").exists():
            continue
        shared = tsv(fdir / "shared_genes.tsv")
        anchors = tsv(fdir / "anchors.tsv") if (fdir / "anchors.tsv").exists() else []
        akit = kit / "anchors" / f"{fam}.tsv.gz"
        a_md5 = {r["omaid"]: r["sequence_md5"] for r in tsv(akit)} if akit.exists() else {}
        mains = [m for m in row.get("main_rootHOGs", "").split(",") if m]
        fam_rows = [r for r in shared if r["in_family"] == "True"]
        order = {p: i for i, p in enumerate(PROTEOMES)}

        def shared_members(rows):
            rows = sorted(rows, key=lambda r: (order.get(r["proteome"], 99), r["gene"]))
            return [("shared", r["proteome"], r["OMA_canonical"] or r["gene"], r["OMA_omaid"], md5.get(r["OMA_omaid"]))
                    for r in rows if r["OMA_omaid"]]

        def anchor_members(hog, skip, n):
            rows = [a for a in anchors if a.get("final") == hog and a["omaid"] not in skip]
            seen, out = set(), []
            for a in sorted(rows, key=lambda a: a.get("species", "")):  # one per species first, then the rest
                if a.get("species") not in seen:
                    seen.add(a.get("species"))
                    out.append(a)
            out += [a for a in rows if a not in out]
            return [("anchor" if a.get("match") == "md5" else "anchor (k-mer match: run sequence differs)", a.get("species", ""),
                     a.get("canonicalid") or a["omaid"], a["omaid"], a_md5.get(a["omaid"])) for a in out[:n]]

        groups = []  # (kind, id, label, size, members)
        for m in mains:
            mem = shared_members([r for r in fam_rows if r["FastOMA_rootHOG"] == m and r.get("root_main_rootHOG") == m])
            n = len(mem)
            if n < 8:
                mem += anchor_members(m, {x[3] for x in mem}, 8 - n)
            groups.append(("main", m, f"main rootHOG {m}", n, mem))
        split = collections.Counter(r["FastOMA_rootHOG"] for r in fam_rows
                                    if r["FastOMA_rootHOG"] not in (r.get("root_main_rootHOG"), "unplaced"))
        for a in anchors:  # rootHOGs holding family anchors but no shared-proteome gene count too
            hog = a.get("final", "")
            if hog.startswith("HOG") and hog not in mains and hog not in split:
                split[hog] += 0
        n_anchor = collections.Counter(a.get("final") for a in anchors)
        for hog, n in sorted(split.items(), key=lambda x: (-x[1], -n_anchor.get(x[0], 0), x[0]))[:args.max_split]:
            mem = shared_members([r for r in fam_rows if r["FastOMA_rootHOG"] == hog])
            mem += anchor_members(hog, {x[3] for x in mem}, args.max_anchors)
            groups.append(("split", hog, f"split into {hog}", n, mem))
        unpl = [r for r in fam_rows if r["FastOMA_rootHOG"] == "unplaced"]
        if unpl:
            groups.append(("unplaced", "-", "not in any FastOMA HOG", len(unpl), shared_members(unpl)))
        in_main = [r for r in shared if r["FastOMA_rootHOG"] in mains and r["in_family"] != "True"]
        merged = collections.Counter(r["OMA_root"] for r in in_main if r["OMA_root"] not in ("no-HOG-in-OMA", "not-in-OMA"))
        for root, n in merged.most_common(args.max_merged):
            rows = [r for r in in_main if r["OMA_root"] == root]
            ex = next((r["OMA_canonical"] for r in rows if r["OMA_canonical"]), rows[0]["OMA_omaid"])
            groups.append(("merged", root, f"merged in: {root} ({ex})", n, shared_members(rows)))
        out_rows = [r for r in in_main if r["OMA_root"] == "no-HOG-in-OMA"]
        if out_rows:
            groups.append(("outside", "-", "outside OMA HOGs", len(out_rows), shared_members(out_rows)))

        lines, n_ok, n_all = [], 0, 0
        for kind, gid, label, size, mem in groups:
            for source, species, gene, omaid, want in mem:
                d = domains(omaid)
                n_all += 1
                ok = bool(d) and bool(want) and d.get("seq_id") == want
                n_ok += ok
                regs = regions_of(d) if ok else []
                lines.append([kind, gid, label, size, source, species, gene, omaid, (d or {}).get("length", "") if ok else "",
                              ok, architecture(regs) if ok else "", json.dumps(regs) if ok else ""])
        with open(fdir / "domains.tsv", "w") as fh:
            fh.write("\t".join(COLS) + "\n")
            for ln in lines:
                fh.write("\t".join(str(x).replace("\t", " ") for x in ln) + "\n")
        print(f"{fam}: {len(groups)} groups, {n_ok}/{n_all} proteins annotated", file=sys.stderr)

    # proteins of the frozen MSAs of the split-tree pages: EukaryOMA website (by protein id, MD5-checked)
    if not args.no_split_msa:
        n_msa = split_msa_domains(rep, fams, cache, args.offline)
        if n_msa:
            print(f"split-tree MSAs: domains of {n_msa} proteins", file=sys.stderr)

    # domain names over all families of the report: OMA's CATH name, then the InterPro entry integrating it
    names, cath = cache.setdefault("_names", {}), {}
    for fdir in sorted((rep / "families").glob("*/domains.tsv")):
        for r in tsv(fdir):
            for did, name, _ in json.loads(r["regions"] or "[]"):
                cath[did] = cath.get(did) or name
    for f in sorted((rep / "families").glob("*/split_trees/msa_domains.json")):
        for d in json.load(open(f)).values():
            for did, name, _ in d.get("regions", []):
                cath[did] = cath.get(did) or name
    for did in sorted(cath):
        if did not in names and not args.offline and not args.no_interpro:
            try:
                names[did] = interpro_name(did)
            except Exception as e:
                print(f"  InterPro {did}: {e}", file=sys.stderr)
    with open(rep / "domain_names.tsv", "w") as fh:
        fh.write("domainid\tcath_name\tinterpro_id\tinterpro_name\tinterpro_short\n")
        for did in sorted(cath):
            n = names.get(did, {})
            fh.write("\t".join([did, cath[did]] + [n.get(k, "") for k in ("interpro_id", "interpro_name", "interpro_short")])
                     .replace("\r", " ") + "\n")
    if len(cache) != n_cached or names:
        with gzip.open(cache_path, "wt") as fh:
            json.dump(cache, fh)
    print(f"done: families/<family>/domains.tsv in {rep}; {fetched} proteins fetched, {failed} failed, cache {cache_path}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
