#!/usr/bin/env python3
"""Resolve the seed proteins of each family in families.tsv to OMA root HOGs and download all members
(with sequences) of those root HOGs as anchors for family_compare.py.

families.tsv columns: family, seeds (comma-separated: UniProt id/accession, Ensembl ENSP, OMA id),
                      path_anchor (optional seed whose lineage defines the levels), expected, notes
Seeds that are not the OMA main isoform are replaced by their gene's main isoform.

Usage (needs internet; already-downloaded families are skipped unless --force):
  python3 fetch_families.py --families families.tsv --out-dir anchors
Writes anchors/<family>.tsv.gz, anchors/<family>.fa.gz and anchors/families_resolved.tsv
"""
import argparse
import csv
import gzip
import json
import os
import sys
import time
import urllib.error
import urllib.request

API = "https://omabrowser.org/api"


def http(url, payload=None, tries=8):
    data = json.dumps(payload).encode() if payload is not None else None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={
                "Content-Type": "application/json", "Accept": "application/json",
                "User-Agent": "the analysis kit/1.0"})
            with urllib.request.urlopen(req, timeout=600) as r:
                out = json.load(r)
            time.sleep(0.3)  # be gentle with the OMA API
            return out
        except (urllib.error.URLError, TimeoutError) as e:
            if isinstance(e, urllib.error.HTTPError) and e.code in (400, 404):
                raise
            if i == tries - 1:
                raise
            print(f"  retry ({e})", file=sys.stderr)
            time.sleep(5 * (i + 1))


def resolve_seed(seed):
    d = http(f"{API}/protein/{seed}/")
    if isinstance(d, list):
        d = d[0]
    if not d.get("is_main_isoform") or not d.get("oma_hog_id"):
        main = [x for x in http(f"{API}/protein/{d['omaid']}/isoforms/") if x.get("is_main_isoform")]
        if main:
            d = http(f"{API}/protein/{main[0]['omaid']}/")
    hog = d.get("oma_hog_id") or ""
    root = "HOG:" + hog.split(":")[1].split(".")[0] if hog else ""
    return d, hog, root


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--families", required=True)
    ap.add_argument("--out-dir", default="anchors")
    ap.add_argument("--max-members", type=int, default=25000, help="skip root HOGs larger than this")
    ap.add_argument("--only", help="comma-separated family names to (re)fetch")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    fams = [r for r in csv.DictReader(open(args.families), delimiter="\t") if r["family"] and not r["family"].startswith("#")]
    only = set(args.only.split(",")) if args.only else None
    res_path = os.path.join(args.out_dir, "families_resolved.tsv")
    resolved = {}
    if os.path.exists(res_path):
        for r in csv.DictReader(open(res_path), delimiter="\t"):
            resolved.setdefault(r["family"], []).append(r)

    for fam in fams:
        name = fam["family"]
        if only and name not in only:
            continue
        out_tsv = os.path.join(args.out_dir, f"{name}.tsv.gz")
        if os.path.exists(out_tsv) and not args.force and name in resolved:
            print(f"{name}: already fetched", file=sys.stderr)
            continue
        print(f"== {name}", file=sys.stderr)
        rows, roots = [], {}
        for seed in [s.strip() for s in fam["seeds"].split(",") if s.strip()]:
            try:
                d, hog, root = resolve_seed(seed)
            except Exception as e:  # noqa: BLE001
                print(f"  seed {seed}: not resolved ({e})", file=sys.stderr)
                rows.append({"family": name, "seed": seed, "omaid": "", "canonicalid": "", "oma_hog_id": "",
                             "roothog": "", "root_level": "", "n_root_members": "0", "description": f"unresolved: {e}"})
                continue
            info = http(f"{API}/hog/{root}/")[0] if root else {}
            rows.append({"family": name, "seed": seed, "omaid": d["omaid"], "canonicalid": d.get("canonicalid", ""),
                         "oma_hog_id": hog, "roothog": root, "root_level": info.get("level", ""),
                         "n_root_members": "", "description": (info.get("description") or "").replace("\t", " ")})
            if root:
                roots.setdefault(root, []).append(d["omaid"])
            print(f"  {seed} -> {d['omaid']} {d.get('canonicalid')} {hog} (root level {info.get('level')})", file=sys.stderr)

        members = {}
        for root in roots:
            res = http(f"{API}/hog/{root}/members/")
            ids = [m["omaid"] for m in res.get("members", [])]
            for r in rows:
                if r["roothog"] == root:
                    r["n_root_members"] = str(len(ids))
            if len(ids) > args.max_members:
                print(f"  {root}: {len(ids)} members > --max-members, skipped", file=sys.stderr)
                continue
            for i in range(0, len(ids), 100):
                for hit in http(f"{API}/protein/bulk_retrieve/", {"ids": ids[i:i + 100]}):
                    t = hit.get("target")
                    if t:
                        t["_root"] = root
                        members[t["omaid"]] = t
            print(f"  {root}: {len(ids)} members fetched", file=sys.stderr)

        cols = ["omaid", "canonicalid", "species", "taxon_id", "oma_hog_id", "oma_roothog", "is_main_isoform",
                "sequence_md5", "sequence_length", "hog_levels"]
        with gzip.open(out_tsv, "wt") as fh, gzip.open(os.path.join(args.out_dir, f"{name}.fa.gz"), "wt") as fa:
            fh.write("\t".join(cols) + "\n")
            for t in members.values():
                vals = [t["omaid"], t.get("canonicalid") or "", t["species"]["species"], str(t["species"]["taxon_id"]),
                        t.get("oma_hog_id") or "", t["_root"], str(t.get("is_main_isoform")), t["sequence_md5"],
                        str(t["sequence_length"]), "|".join(t.get("hog_levels") or [])]
                fh.write("\t".join(vals) + "\n")
                fa.write(f">{t['omaid']}\n{t['sequence']}\n")
        resolved[name] = rows
        # rewrite the resolution table after every family (resumable)
        hdr = ["family", "seed", "omaid", "canonicalid", "oma_hog_id", "roothog", "root_level", "n_root_members", "description"]
        with open(res_path, "w") as fh:
            fh.write("\t".join(hdr) + "\n")
            for f in fams:
                for r in resolved.get(f["family"], []):
                    fh.write("\t".join(r.get(h, "") for h in hdr) + "\n")


if __name__ == "__main__":
    main()
