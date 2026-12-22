#!/usr/bin/env python
"""Copy the small inputs named in config/paths.yaml into figure_sources/<topic>/data/.

The copies are committed with the repository, so every figure can be rebuilt without access
to the original folders. Each figure_sources/<topic>/data/MANIFEST.tsv records source path, size, md5 and date.

    python pipeline/01_dataset/stage_inputs.py                 # all figures
    python pipeline/01_dataset/stage_inputs.py --only fig1,fig3   (fig1, fig3, fig4, fig5)
    python pipeline/01_dataset/stage_inputs.py --link          # symlinks instead of copies (not portable)
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())))

from eukfig import config  # noqa: E402
from eukfig.io import find_one, manifest_row, stage_file, write_manifest  # noqa: E402

REPO = config.REPO


def stage_fig1(cfg, link):
    rows = []
    out = REPO / "figure_sources/dataset" / "data"
    src = cfg.path("unfiltered_species_list")
    dest = out / src.name
    if src.resolve() != dest.resolve():
        rows.append(stage_file(src, dest, link))
    else:  # already inside the repository
        rows.append(manifest_row(src, dest, "in place"))
    ds = cfg.path("dataset_dir")
    rows.append(stage_file(find_one(ds, "filtered_df_saved_*.csv"), out / "dataset" / find_one(ds, "filtered_df_saved_*.csv").name, link))
    for name in ("recap_species_table_taxed.csv", "proteomes.txt", "filter_report.tsv"):
        if (ds / name).exists():
            rows.append(stage_file(ds / name, out / "dataset" / name, link))
        else:
            print(f"  [fig1] not found, skipped: {ds / name}")
    tree = cfg.path("species_tree")
    rows.append(stage_file(tree, out / "species_tree" / tree.name, link))
    for rep in [tree.with_suffix(".resolution_report.md"), tree.parent / "TREE_RESOLUTION_REPORT.md"]:
        if rep.exists():
            rows.append(stage_file(rep, out / "species_tree" / rep.name, link))
    om = cfg.path("omark_example_dir")
    for item in cfg.fig["fig1"]["omark_example"]:
        folder = om / item["id"]
        sums = sorted(folder.resolve().glob("*.sum"))
        if not sums:
            print(f"  [fig1] no OMArk .sum in {folder}")
            continue
        rows.append(stage_file(sums[0], out / "omark_example" / item["id"] / sums[0].name, link))
    write_manifest(rows, out / "MANIFEST.tsv")
    return rows


def stage_fig3(cfg, link):
    rows = []
    out = REPO / "figure_sources/ancestral_metazoa" / "data" / "go_enrichment"
    go = cfg.path("go_enrichment_dir")
    goea = sorted(go.glob("GOEA-*.tsv"))
    if not goea:
        print(f"  [fig3] no GOEA-*.tsv in {go}")
        return rows
    for f in goea + [go / "input_parameters.txt", go / "gofig_inp.tsv"]:
        if f.exists():
            rows.append(stage_file(f, out / f.name, link))
    for gofig in sorted(d for d in go.glob("gofig_out*") if d.is_dir()):   # GO-Figure runs (defaults, summary ...)
        for f in sorted(gofig.glob("*.tsv")) + sorted(gofig.glob("*.png")) + sorted(gofig.glob("logfile*.txt")):
            rows.append(stage_file(f, out / gofig.name / f.name, link))
    revigo = go / "revigo"
    if revigo.is_dir():
        for f in sorted(revigo.iterdir()):
            if f.is_file():
                rows.append(stage_file(f, out / "revigo" / f.name, link))
    write_manifest(rows, REPO / "figure_sources/ancestral_metazoa" / "data" / "MANIFEST.tsv")
    return rows


def stage_fig4(cfg, link):
    rows = []
    out = REPO / "figure_sources/families" / "data" / "family_reports"
    rep = cfg.path("family_reports_dir")
    if out.exists():   # a new kit report replaces the previous one entirely (no file of another run left)
        shutil.rmtree(out)
    for name in ("families.tsv", "metrics.tsv", "global_roots.tsv", "run_info.txt", "report_format.txt", "SUMMARY.md",
                 "domain_names.tsv"):
        if (rep / name).exists():
            rows.append(stage_file(rep / name, out / name, link))
    fam_root = rep / "families" if (rep / "families").is_dir() else rep
    for fam in sorted(p for p in fam_root.iterdir() if p.is_dir()):
        for name in ("per_root.tsv", "roothogs.tsv", "levels.tsv", "shared_genes.tsv", "anchors.tsv", "domains.tsv"):
            if (fam / name).exists():
                rows.append(stage_file(fam / name, out / "families" / fam.name / name, link,
                                       gzip_it=name == "anchors.tsv"))
    write_manifest(rows, REPO / "figure_sources/families" / "data" / "MANIFEST.tsv")
    return rows


def stage_fig5(cfg, link):
    """the analysis kit's OMArk benchmark (read only): the tables of analyze_benchmark.py, the small cluster tables (not
    scores / markers / links: large, and per_species.tsv has what the figure needs), the panel and the records of
    the databases. Also derives figure_sources/omark/data/derived/oma_protists.tsv: the protist genomes of the OMA database, by group."""
    from eukfig import omarkbench
    rows = []
    out = REPO / "figure_sources/omark" / "data"
    bench = cfg.path("omark_benchmark_dir")
    # the kit rewrites root_detection/ with other file names: no stale copy and no stale manifest row stays
    shutil.rmtree(out / "benchmark" / "root_detection", ignore_errors=True)
    (out / "MANIFEST.tsv").unlink(missing_ok=True)
    for name in ("README.md", "per_species.tsv", "by_group.tsv", "agreement.tsv", "beyond_oma_species.tsv",
                 "beyond_oma_levels.tsv", "excluded.tsv", "simulations.tsv"):
        rows.append(stage_file(bench / name, out / "benchmark" / name, link))
    for f in sorted((bench / "root_detection").glob("*")) if (bench / "root_detection").is_dir() else []:
        rows.append(stage_file(f, out / "benchmark" / "root_detection" / f.name, link))   # README "Why the root"
    res = cfg.path("omark_cluster_results_dir")
    for rel in ("README.md", "reference_membership.tsv", "proteome_stats.tsv", "proteomes_info.txt",
                "db/euk/SUMMARY.md", "db/oma/SUMMARY.md", "next13/switch.tsv",
                "omark/euk/database.txt", "omark/oma/database.txt", "omark/euk_eukaryota/database.txt",
                "omark/oma_eukaryota/database.txt"):
        if (res / rel).exists():
            rows.append(stage_file(res / rel, out / "cluster_results" / rel, link))
        else:
            print(f"  [fig5] not found, skipped: {res / rel}")
    rep = cfg.path("omark_report_dir")
    rows.append(stage_file(rep / "panel.tsv", out / "panel.tsv", link))
    rows.append(stage_file(rep / "README.md", out / "README_omark_eukaryoma.md", link))
    for name in ("SUMMARY.md", "summary.tsv", "clades.tsv"):
        rows.append(stage_file(rep / "reference_families" / name, out / "reference_families" / name, link))
    op = omarkbench.oma_protists(cfg.path("ncbi_taxonomy_db", required=False))
    dest = out / "derived" / "oma_protists.tsv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    op.to_csv(dest, sep="\t", index=False)
    from eukfig.io import manifest_row
    rows.append(manifest_row(config.CACHE_DIR / "oma_taxonomy.tsv", dest, "derived (eukfig.omarkbench.oma_protists)"))
    print(f"  [fig5] OMA protist genomes: {len(op)} ({op.oma_release.iloc[0] if len(op) else '?'})")
    write_manifest(rows, REPO / "figure_sources/omark" / "data" / "MANIFEST.tsv")
    return rows


STAGERS = {"fig1": stage_fig1, "fig3": stage_fig3, "fig4": stage_fig4, "fig5": stage_fig5}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="fig1,fig3,fig4,fig5", help="comma-separated: fig1,fig3,fig4,fig5")
    ap.add_argument("--link", action="store_true", help="symlink instead of copying")
    a = ap.parse_args(argv)
    cfg = config.load()
    for key in a.only.split(","):
        key = key.strip().lower()
        if key == "fig2":
            print("[fig2] inputs come from data/intermediate/ (cluster step), nothing to stage")
            continue
        rows = STAGERS[key](cfg, a.link)
        print(f"[{key}] staged {len(rows)} files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
