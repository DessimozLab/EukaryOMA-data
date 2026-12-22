#!/usr/bin/env python3
"""Download, for the proteomes shared 1:1 between OMA and the eukaryoma run, every OMA main isoform with
its sequence MD5 and OMA HOG id. family_compare.py uses it to compare OMA and FastOMA gene by gene.

Usage (needs internet):
  python3 fetch_oma_shared.py --species shared_species.tsv --out oma_shared/oma_shared_main.tsv.gz
shared_species.tsv: OMA code <tab> NCBI taxid (the name of the run's proteome file), e.g. HUMAN<tab>9606
"""
import argparse
import gzip
import json
import sys
import time
import urllib.error
import urllib.request

API = "https://omabrowser.org/api"


def get(url, tries=8):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "the analysis kit/1.0",
                                                       "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=600) as r:
                return json.load(r)
        except (urllib.error.URLError, TimeoutError) as e:
            if isinstance(e, urllib.error.HTTPError) and e.code in (400, 404):
                raise
            if i == tries - 1:
                raise
            print(f"retry {url}: {e}", file=sys.stderr)
            time.sleep(5 * (i + 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--per-page", type=int, default=5000)
    args = ap.parse_args()
    species = [l.split()[:2] for l in open(args.species) if l.strip() and not l.startswith("#")]
    with gzip.open(args.out, "wt") as out:
        out.write("code\ttaxid\tomaid\tcanonicalid\tmd5\tlength\toma_hog_id\troothog\n")
        for code, taxid in species:
            page, n_all, n_main = 1, 0, 0
            while True:
                rows = get(f"{API}/genome/{code}/proteins/?per_page={args.per_page}&page={page}")
                for p in rows:
                    n_all += 1
                    if not p.get("is_main_isoform"):
                        continue
                    n_main += 1
                    hog = p.get("oma_hog_id") or ""
                    root = hog.split(":")[1].split(".")[0] if hog else ""
                    out.write(f"{code}\t{taxid}\t{p['omaid']}\t{p.get('canonicalid', '')}\t{p['sequence_md5']}\t"
                              f"{p['sequence_length']}\t{hog}\t{root}\n")
                if len(rows) < args.per_page:
                    break
                page += 1
            print(f"{code} ({taxid}): {n_all} entries, {n_main} main isoforms", file=sys.stderr)


if __name__ == "__main__":
    main()
