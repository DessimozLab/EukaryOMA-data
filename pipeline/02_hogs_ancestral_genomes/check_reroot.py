#!/usr/bin/env python
"""Check the re-rooted orthoXML of the cluster step against the kit's root_balance table.

Both apply the same rule to the same orthoXML, so every rootHOG must have the same level, supported
level, steps down, and species and genes outside the supported clade. Also prints what the
re-rooting did (reroot_stats.json).

    python pipeline/02_hogs_ancestral_genomes/check_reroot.py
    python pipeline/02_hogs_ancestral_genomes/check_reroot.py --report R.tsv.gz --root-balance root_balance.tsv.gz

Defaults: data/intermediate/<tag>/reroot_report.tsv.gz (rsynced from the cluster; not committed) and
laptop.root_balance_table of config/paths.yaml. When the kit's counts (FastOMA_HOGs.orthoxml.json, written by
its reroot.sh) are next to that table, the parameters, the input orthoXML (size) and the counts are compared too.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())))

from eukfig import config  # noqa: E402

COLS = ["level", "completeness", "genes", "species", "dominant_child", "other_children_species_with_members",
        "other_children_species", "supported_level", "steps_down", "species_outside_supported",
        "genes_outside_supported", "children_with_members"]
COUNTS = ["orthoxml_bytes", "root_hogs_in", "unchanged", "rerooted", "dissolved", "split_off", "singletons",
          "root_hogs_out", "generefs_in", "generefs_out", "level_above_supported"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report", help="reroot_report.tsv.gz of the re-rooting job")
    ap.add_argument("--root-balance", help="root_balance.tsv.gz of the kit for the same run")
    a = ap.parse_args(argv)
    cfg = config.load()
    if cfg.hogs == "fastoma":
        cfg = config.Config(cfg.raw_paths, {**cfg.fig, "hogs": "reroot"})
    report = Path(a.report) if a.report else cfg.intermediate() / "reroot_report.tsv.gz"
    rb_file = Path(a.root_balance) if a.root_balance else cfg.path("root_balance_table", required=False)
    stats = report.parent / "reroot_stats.json"
    st = json.loads(stats.read_text()) if stats.exists() else None
    if st:
        print(f"re-rooting of {st['orthoxml']} (min_frac {st['min_frac']}, min_species {st['min_species']}):")
        print(f"  rootHOGs {st['root_hogs_in']:,}: {st['unchanged']:,} unchanged, {st['rerooted']:,} re-rooted, "
              f"{st['dissolved']:,} dissolved; {st['split_off']:,} rootHOGs split off, {st['singletons']:,} genes "
              f"made singletons; {st['root_hogs_out']:,} rootHOGs written")
        print(f"  genes in HOGs {st['generefs_in']:,} = {st['generefs_out']:,} + {st['singletons']:,} singletons; "
              f"one level above the supported level for a duplication at the top: {st.get('level_above_supported', 0):,}; "
              f"other level differences: {st.get('level_differs_other', 0):,}; same-level groups merged: "
              f"{st.get('same_level_groups_merged', 0):,}")
    if not report.exists():
        sys.exit(f"no {report} (rsync the results of the re-rooting job)")
    if rb_file is None or not rb_file.exists():
        sys.exit(f"no root_balance table ({rb_file}); give it with --root-balance")
    counts_ok = True
    kit_json = rb_file.parent / "FastOMA_HOGs.orthoxml.json"   # the kit's reroot.sh writes its counts there
    if st and kit_json.exists():
        kc = json.loads(kit_json.read_text())
        if (kc.get("min_frac"), kc.get("min_species")) != (st["min_frac"], st["min_species"]):
            counts_ok = False
            print(f"\nPARAMETERS DIFFER: the kit's table is for min_frac {kc.get('min_frac')}, min_species "
                  f"{kc.get('min_species')}; supported levels and counts will differ. Point laptop.root_balance_table "
                  "(config/paths.yaml) to a table of the same parameters.")
        diff = {k: (st.get(k), kc.get(k)) for k in COUNTS if st.get(k) != kc.get(k)}
        counts_ok = counts_ok and not diff
        print("\ncounts and input size: " + ("same as the kit's" if not diff else f"differ (mine, kit): {diff}"))
    mine = pd.read_csv(report, sep="\t", dtype=str, keep_default_na=False).set_index("hog_id")
    kit = pd.read_csv(rb_file, sep="\t", dtype=str, keep_default_na=False).set_index("hog_id")
    print(f"\n{len(mine):,} rootHOGs in the report, {len(kit):,} in {rb_file.name}")
    only_m, only_k = mine.index.difference(kit.index), kit.index.difference(mine.index)
    if len(only_m) or len(only_k):
        print(f"  only in the report: {len(only_m):,}; only in the kit's table: {len(only_k):,}  e.g. "
              f"{list(only_m[:3]) + list(only_k[:3])}")
    both = mine.index.intersection(kit.index)
    bad = 0
    for c in COLS:
        if c not in kit.columns:
            continue
        diff = (mine.loc[both, c] != kit.loc[both, c])
        bad += int(diff.sum())
        print(f"  {c:<38} {'same' if not diff.any() else f'{int(diff.sum()):,} differ, e.g. ' + str(list(diff[diff].index[:3]))}")
    act = mine["action"].value_counts().to_dict()
    print(f"\nactions: {act}")
    moved = mine[mine["action"] != "unchanged"]
    if len(moved):
        print("levels before -> after, most frequent:")
        print((moved["level"] + " -> " + moved["new_level"].replace("", "(dissolved)")).value_counts().head(12).to_string())
    ok = bad == 0 and not len(only_m) and not len(only_k) and counts_ok
    print("\nOK: the re-rooting follows the kit's table for every rootHOG" if ok else "\nDIFFERENCES found")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
