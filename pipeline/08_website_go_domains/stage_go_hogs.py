#!/usr/bin/env python
"""Stage the HOGs behind the website's GO enrichment (Fig 3c and its report): figure_sources/ancestral_metazoa/data/go_enrichment/foreground_hogs.tsv.

The website enrichment (staged GOEA-*.tsv) lists, for every term, the foreground HOGs annotated with it (website ids of
HOGs at Metazoa, column study_entries_with_go_term); input_parameters.txt lists the whole foreground. This script adds
what is needed to read them, from the EukaryOMA website (laptop, internet; answers cached in
data/cache/eukaryoma_web/website_check.json.gz, shared with pipeline/08_website_go_domains/check_website.py):
  event, completeness, genes, description   /api/hog/?level=Metazoa&compare_with=Choanozoa
  human genes                               the run's human proteins whose website HOG (oma_hog_id) is the foreground
                                            HOG or a HOG inside it (its id extended by '.<n><letter>' at duplications)
One row per foreground HOG.

    python pipeline/08_website_go_domains/stage_go_hogs.py [--offline]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
from eukfig import config  # noqa: E402
from eukfig import literature as lit  # noqa: E402
from eukfig.website import Site  # noqa: E402

GO_DATA = REPO / "figure_sources/ancestral_metazoa" / "data" / "go_enrichment"


def foreground(params: Path) -> list[str]:
    """HOG ids of the foreground in the website's input_parameters.txt (' - HOG:x -> HOG:x')"""
    out = []
    for line in params.read_text().splitlines():
        if line.startswith(" - HOG:"):
            out.append(line[3:].split(" -> ")[0].strip())
    return out


def prefixes(hog_id: str) -> list[str]:
    """HOG:0066443.12a.65c.3b -> HOG:0066443, HOG:0066443.12a, HOG:0066443.12a.65c, HOG:0066443.12a.65c.3b"""
    parts = hog_id.split(".")
    return [".".join(parts[:i]) for i in range(1, len(parts) + 1)]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--offline", action="store_true", help="cached answers only")
    a = ap.parse_args(argv)
    cfg = config.load()
    base = (cfg.laptop.get("eukaryoma_website") or "https://eukaryoma.unil.ch").rstrip("/")
    params = GO_DATA / "input_parameters.txt"
    if not params.exists():
        sys.exit(f"no {params}: python run.py stage --only fig3")
    fg = foreground(params)
    site = Site(base, a.offline)
    keep = ["hog_id", "event", "completeness_score", "nr_genes", "description"]
    met = pd.DataFrame(site.all_pages("/api/hog/?level=Metazoa&compare_with=Choanozoa", "metazoa_vs_choanozoa_desc",
                                      keep=keep))
    met = met.drop_duplicates("hog_id").set_index("hog_id")
    sg = pd.read_csv(cfg.intermediate("unfiltered") / "species_genes_9606.tsv", sep="\t", dtype=str).fillna("")
    print(f"human genes: {len(sg):,} (website HOG ids)", flush=True)
    res = site.bulk(list(sg.prot_id), ["roothog_id", "hog_levels", "oma_hog_id"])
    site.save()
    hp = pd.read_csv(lit.LIT / "human_proteins.tsv", sep="\t", dtype=str).fillna("")
    sym = dict(zip(hp.prot_id, hp.symbol))
    want = set(fg)
    genes = {h: [] for h in fg}
    for p, r in res.items():
        hid = (r or {}).get("oma_hog_id") or ""
        for pre in prefixes(hid):
            if pre in want:
                genes[pre].append(p)
    rows = []
    for h in fg:
        m = met.loc[h] if h in met.index else None
        g = sorted(genes[h], key=lambda x: sym.get(x) or x)
        rows.append({"hog_id": h, "event": m.event if m is not None else "",
                     "completeness": round(float(m.completeness_score), 3) if m is not None else None,
                     "genes": int(m.nr_genes) if m is not None else None,
                     "description": (m.description if m is not None else "") or "",
                     "n_human": len(g), "human_symbols": ",".join(sym.get(x) or x for x in g),
                     "human_ids": ",".join(g), "website": f"{base}/oma/hog/{h}/Metazoa/iham/"})
    t = pd.DataFrame(rows)
    t.to_csv(GO_DATA / "foreground_hogs.tsv", sep="\t", index=False)
    print(f"{len(t):,} foreground HOGs: {t.event.value_counts().to_dict()}; with human genes: {int((t.n_human > 0).sum()):,}; "
          f"not in the website's Metazoa listing: {int((t.event == '').sum())}")
    print(f"written: {GO_DATA / 'foreground_hogs.tsv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
