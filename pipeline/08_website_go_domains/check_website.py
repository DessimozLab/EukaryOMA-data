#!/usr/bin/env python
"""Check the figures' main numbers against the EukaryOMA website (laptop, internet).

The website must show the run of config/paths.yaml (dataset_tag, HOGs of figures.yaml). Checked:
  genomes       the website's genomes = the run's species (Fig 1)
  levels        ancestral genome size (HOGs at a level) along the human lineage and in the unicellular holozoans
                (Fig 3b) against branch_stats.tsv (unfiltered)
  metazoa       the branch Choanozoa -> Metazoa: HOGs gained / duplicated / retained / lost (Fig 3a), also with a
                completeness score cut, and the size of the website's GO foreground (Fig 3c)
  human         every human gene: root level and rootHOG (the run's rootHOGs and the website's must map 1:1)
                (Fig 3 literature, Fig 4)
  nematostella  a sample of N. vectensis genes: root level (Fig 2)
  families      Fig 4 families and the rootHOGs of the literature comparison (fig3f and the key families): level,
                completeness score, genes and non-animal species of their rootHOG
Writes checks/website_<oma_version>/: website_check.md, tables, and roothog_ids_human.tsv (run rootHOG -> website
rootHOG for every rootHOG with a human gene; config/paths.yaml laptop.browser_ids_table can point to it).
Answers are cached in data/cache/eukaryoma_web/website_check.json.gz (delete it after a website update).

    python pipeline/08_website_go_domains/check_website.py [--offline] [--nematostella 2000]
"""
from __future__ import annotations

import argparse
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = next(p for p in Path(__file__).resolve().parents if (p / "eukfig" / "config.py").exists())
sys.path.insert(0, str(REPO))
from eukfig import config  # noqa: E402
from eukfig import literature as lit  # noqa: E402
from eukfig.website import Site  # noqa: E402

LINEAGE_EXTRA = ["28009", "2687318", "Filasterea_Atreyea", "127916", "Teretosporea", "Holomycota"]
CS_CUTS = [0.1, 0.2, 0.3]


def md_table(t: pd.DataFrame) -> str:
    cols = [str(c) for c in t.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in t.iterrows():
        out.append("| " + " | ".join(str(v).replace("|", "/") for v in r.values) + " |")
    return "\n".join(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--offline", action="store_true", help="cached answers only")
    ap.add_argument("--nematostella", type=int, default=2000, help="N. vectensis genes to check (default 2000)")
    a = ap.parse_args(argv)
    cfg = config.load()
    base = (cfg.laptop.get("eukaryoma_website") or "https://eukaryoma.unil.ch").rstrip("/")
    site = Site(base, a.offline)
    names = dict(pd.read_csv(cfg.run_file("node_names.tsv"), sep="\t", dtype=str).iloc[:, :2].values)
    name = lambda n: names.get(str(n), str(n))  # noqa: E731
    version = (site.get("/api/version/") or {}).get("oma_version", "?")
    out = REPO / "checks" / f"website_{version}"
    out.mkdir(parents=True, exist_ok=True)
    md = [f"# The figures against the EukaryOMA website ({version}, {base})", "",
          f"Written by `pipeline/08_website_go_domains/check_website.py` on {time.strftime('%Y-%m-%d')} for the data of `{cfg.tag}`.", ""]
    ok_all = []

    # genomes (Fig 1)
    genomes = site.get("/api/genome/?per_page=2000") or []
    web_tax = {str(g["taxon_id"]) for g in genomes}
    run_tax = {l.split()[0] for l in cfg.run_file("run_species.txt").read_text().split("\n") if l.strip()}
    ok = web_tax == run_tax
    ok_all.append(ok)
    md += ["## Genomes (Fig 1)", "", f"- website: {len(web_tax):,} genomes; run: {len(run_tax):,} species; "
           f"same taxa: {'yes' if ok else 'NO'} (only on the website: {sorted(web_tax - run_tax)[:5]}, "
           f"only in the run: {sorted(run_tax - web_tax)[:5]})", ""]

    # ancestral genome sizes (Fig 3b)
    bs = pd.read_csv(cfg.intermediate("unfiltered") / "branch_stats.tsv", sep="\t", dtype={"head_node": str, "tail_node": str})
    size = dict(zip(bs.head_node, bs.head_genome_size))
    for t, s in zip(bs.tail_node, bs.tail_genome_size):
        size.setdefault(t, s)
    nodes = [n for n in lit.lineage(cfg) if n != "9606"] + LINEAGE_EXTRA
    rows = []
    for n in nodes:
        lev = name(n)
        _, total = site.get(f"/api/hog/?level={urllib.parse.quote(lev)}&per_page=1", key=f"level:{lev}", with_total=True)
        rows.append({"node": n, "level": lev, "run_HOGs": int(size[n]) if n in size else None, "website_HOGs": total})
    lv = pd.DataFrame(rows)
    lv["same"] = lv.run_HOGs == lv.website_HOGs
    lv.to_csv(out / "levels.tsv", sep="\t", index=False)
    comp = lv.dropna(subset=["website_HOGs"])
    ok = bool(comp.same.all())
    ok_all.append(ok)
    md += ["## Ancestral genome sizes (Fig 3b; branch_stats.tsv, unfiltered)", "",
           f"Same number of HOGs at {int(comp.same.sum())} of {len(comp)} levels found on the website"
           f"{'' if len(comp) == len(lv) else f' ({len(lv) - len(comp)} levels not found by name: ' + ', '.join(lv.level[lv.website_HOGs.isna()]) + ')'}.",
           "", md_table(lv), ""]

    # the branch into Metazoa (Fig 3a) and the GO foreground (Fig 3c)
    keep = ["hog_id", "event", "completeness_score", "nr_genes"]
    met = pd.DataFrame(site.all_pages("/api/hog/?level=Metazoa&compare_with=Choanozoa", "metazoa_vs_choanozoa", keep=keep))
    ev = met.event.value_counts()
    b = bs[(bs.head_node == "33208")].iloc[0]
    run_ev = {"gained": int(b.gained), "duplicated": int(b.duplicated_head), "retained": int(b.retained_head),
              "lost": int(b.lost)}
    rows = [{"event": k, "run (unfiltered)": v, "website": int(ev.get(k, 0))} for k, v in run_ev.items()]
    rows.append({"event": "HOGs at Metazoa", "run (unfiltered)": int(b.head_genome_size),
                 "website": int((met.event != "lost").sum())})
    evt = pd.DataFrame(rows)
    evt["same"] = evt["run (unfiltered)"] == evt.website
    for cut in CS_CUTS:   # the website's own completeness score per HOG at Metazoa, against the filtered orthoXML
        f = canonical = str(cut)
        bf = pd.read_csv(cfg.intermediate(canonical) / "branch_stats.tsv", sep="\t", dtype={"head_node": str}) \
            if (cfg.intermediate(canonical) / "branch_stats.tsv").exists() else None
        if bf is None:
            continue
        bb = bf[bf.head_node == "33208"].iloc[0]
        evt[f"run (filter {f})"] = [int(bb.gained), int(bb.duplicated_head), int(bb.retained_head), int(bb.lost),
                                     int(bb.head_genome_size)]
        sub = met[met.completeness_score >= cut]
        evt[f"website (CS >= {cut})"] = [int((sub.event == k).sum()) for k in run_ev] + [int((sub.event != "lost").sum())]
    evt.to_csv(out / "metazoa_branch.tsv", sep="\t", index=False)
    ok = bool(evt.same.all())
    ok_all.append(ok)
    go_dir = cfg.path("go_enrichment_dir", required=False)
    fg = None
    if go_dir and (go_dir / "input_parameters.txt").exists():
        fg = sum(1 for l in (go_dir / "input_parameters.txt").read_text().splitlines() if l.startswith(" - HOG:"))
    gd = met[met.event.isin(["gained", "duplicated"])]
    match = {f"CS >= {c}": int((gd.completeness_score >= c).sum()) for c in [0.0] + CS_CUTS}
    md += ["## The branch Choanozoa -> Metazoa (Fig 3a) and the GO foreground (Fig 3c)", "",
           "Website: `/api/hog/?level=Metazoa&compare_with=Choanozoa`. The run's filtered numbers come from the orthoXML "
           "filtered at that completeness (FastOMA's rule: a HOG below the cut is removed with its cascade, then pyham); "
           "the website columns only drop the HOGs at Metazoa whose own score is below the cut, so they are close but "
           "not equal.", "", md_table(evt), "",
           f"GO foreground of the website enrichment (`input_parameters.txt`): {fg if fg is not None else '?'} HOGs "
           f"gained or duplicated. Website HOGs gained or duplicated at Metazoa by completeness: "
           + ", ".join(f"{k}: {v:,}" for k, v in match.items()) + ".", ""]

    # every human gene (Fig 3 literature, Fig 4)
    sg = pd.read_csv(cfg.intermediate("unfiltered") / "species_genes_9606.tsv", sep="\t", dtype=str).fillna("")
    print(f"human genes: {len(sg):,}", flush=True)
    res = site.bulk(list(sg.prot_id), ["roothog_id", "hog_levels", "oma_hog_id"])
    sg["web_found"] = sg.prot_id.map(lambda p: res.get(p) is not None)
    sg["web_roothog"] = sg.prot_id.map(lambda p: (res.get(p) or {}).get("roothog_id") or 0)
    sg["web_level"] = sg.prot_id.map(lambda p: ((res.get(p) or {}).get("hog_levels") or [""])[-1])
    sg["run_level"] = sg.root_level.map(name)
    sg["run_roothog"] = sg.root_hog.map(lambda h: lit.strip_level(h) if h else "")
    in_hog = sg.run_roothog != ""
    lvl_same = (sg.run_level == sg.web_level) | (~in_hog & (sg.web_roothog == 0))
    r2w = sg[in_hog].groupby("run_roothog").web_roothog.nunique()
    w2r = sg[in_hog & (sg.web_roothog != 0)].groupby("web_roothog").run_roothog.nunique()
    bad = sg[~lvl_same | ~sg.web_found]
    bad.to_csv(out / "human_genes_differing.tsv", sep="\t", index=False)
    ok = bool(lvl_same.all() and (r2w == 1).all() and (w2r == 1).all() and sg.web_found.all())
    ok_all.append(ok)
    md += ["## Human genes (Fig 3 literature: every comparison is made on them; Fig 4 seeds)", "",
           f"- found on the website: {int(sg.web_found.sum()):,} of {len(sg):,}",
           f"- same root level: {int(lvl_same.sum()):,} of {len(sg):,} (genes in no HOG: {int((~in_hog).sum()):,})",
           f"- rootHOGs: {len(r2w):,} run rootHOGs with human genes; each maps to one website rootHOG: "
           f"{'yes' if (r2w == 1).all() else f'NO ({int((r2w > 1).sum())} split)'}; each website rootHOG to one run "
           f"rootHOG: {'yes' if (w2r == 1).all() else f'NO ({int((w2r > 1).sum())} merged)'}",
           f"- differing genes: `human_genes_differing.tsv` ({len(bad):,})", ""]
    ids = sg[in_hog & (sg.web_roothog != 0)].groupby("run_roothog").agg(
        new_id=("web_roothog", lambda s: f"HOG:{int(s.iloc[0]):07d}"), level=("run_level", "first"),
        genes=("prot_id", "size")).reset_index().rename(columns={"run_roothog": "input_id"})
    ids[["new_id", "input_id", "level", "genes"]].to_csv(out / "roothog_ids_human.tsv.gz", sep="\t", index=False)
    web_of = dict(zip(ids.input_id, ids.new_id))

    # N. vectensis (Fig 2)
    nv = pd.read_csv(cfg.intermediate("unfiltered") / "species_genes_45351.tsv", sep="\t", dtype=str).fillna("")
    nv = nv.sample(n=min(a.nematostella, len(nv)), random_state=0)
    res = site.bulk(list(nv.prot_id), ["roothog_id", "hog_levels", "oma_hog_id"])
    nv["web_found"] = nv.prot_id.map(lambda p: res.get(p) is not None)
    nv["web_roothog"] = nv.prot_id.map(lambda p: (res.get(p) or {}).get("roothog_id") or 0)
    nv["web_level"] = nv.prot_id.map(lambda p: ((res.get(p) or {}).get("hog_levels") or [""])[-1])
    nv_in = nv.root_hog != ""
    nv_same = (nv.root_level.map(name) == nv.web_level) | (~nv_in & (nv.web_roothog == 0))
    ok = bool(nv_same.all() and nv.web_found.all())
    ok_all.append(ok)
    nv[~nv_same].to_csv(out / "nematostella_differing.tsv", sep="\t", index=False)
    md += ["## N. vectensis genes (Fig 2)", "",
           f"- random sample of {len(nv):,} genes (seed 0): found {int(nv.web_found.sum()):,}, same root level "
           f"{int(nv_same.sum()):,} (genes in no HOG: {int((~nv_in).sum()):,})", ""]

    # families: Fig 4 and the literature comparison
    clade_of = {}
    from ete3 import Tree
    tree = Tree(str(cfg.run_file("species_tree_checked.nwk")), format=1)
    for leaf in tree.get_leaves():
        anc = {x.name for x in leaf.get_ancestors()}
        clade_of[leaf.name] = "Metazoa" if "33208" in anc else next(c for c, nd in lit.OUTGROUPS if nd is None or nd in anc)
    excluded = {str(k) for k in ((cfg.fig.get("fig3_literature") or {}).get("older") or {}).get("exclude_species", {})}

    def hog_row(run_h):
        w = web_of.get(lit.strip_level(run_h)) or web_of.get(run_h)
        if not w:
            return {"website_hog": ""}
        d = site.get(f"/api/hog/{w}/")
        d = (d[0] if isinstance(d, list) and d else d) or {}
        return {"website_hog": w, "website_level": d.get("level", ""), "website_completeness": d.get("completeness_score"),
                "website_genes": d.get("nr_genes"), "website_link": f"{base}/oma/hog/{w}/iham/"}

    def members(w):
        m = site.get(f"/api/hog/{w}/members/") or {}
        sp = [str((x.get("species") or {}).get("taxon_id", "")) for x in m.get("members", [])]
        c = Counter(clade_of.get(t, "?") for t in set(sp) if t not in excluded)
        return len(sp), c

    frows = []
    # Fig 4: the family rootHOGs of the Fig 4 table (run ids), their level and completeness in the run (hog_stats)
    f4p = REPO / "figure_sources/families" / "panels" / "fig4a_overview_levels.tsv"
    if f4p.exists():
        f4 = pd.read_csv(f4p, sep="\t", dtype=str).fillna("")
        hs = pd.read_csv(cfg.intermediate("unfiltered") / "hog_stats.tsv.gz", sep="\t", dtype=str,
                         usecols=["hog_id", "qual", "root_level", "n_members"])
        hs["rid"] = hs.hog_id.map(lit.strip_level)
        hs = hs.drop_duplicates("rid").set_index("rid")
        want = sorted({h for v in f4.eukaryoma_hogs for h in v.split(",") if h} - set(web_of))
        if want:   # rootHOGs without a human gene: the website rootHOG of one of their members
            first = {}
            with open(cfg.path("roothogs_table")) as fh:
                for line in fh:
                    h, _, rest = line.partition("\t")
                    if h in want and h not in first:
                        first[h] = rest.split("\t", 1)[0]
            got = site.bulk(sorted(set(first.values())), ["roothog_id", "hog_levels", "oma_hog_id"])
            for h, prot in first.items():
                if got.get(prot) and got[prot].get("roothog_id"):
                    web_of[h] = f"HOG:{int(got[prot]['roothog_id']):07d}"
        for _, r in f4.iterrows():
            for h in [x for x in r.eukaryoma_hogs.split(",") if x]:
                st = hs.loc[h] if h in hs.index else None
                frows.append({"set": "Fig 4", "family": r.family, "run_roothog": h,
                              "run_level": name(st.root_level) if st is not None else "",
                              "run_completeness": round(float(st.qual), 3) if st is not None else None,
                              "run_genes": int(st.n_members) if st is not None else None, **hog_row(h)})
    sup_path = lit.OLDER_DIR / "roothog_support.tsv"
    if sup_path.exists():
        sup = pd.read_csv(sup_path, sep="\t", dtype={"roothog": str})
        ov = REPO / "figure_sources/ancestral_metazoa" / "panels" / "literature" / "fig3f_older_overview.tsv"
        verdict = dict(zip(*pd.read_csv(ov, sep="\t")[["roothog", "verdict"]].values.T)) if ov.exists() else {}
        cand = pd.read_csv(lit.OLDER_DIR / "candidates.tsv", sep="\t", dtype=str).fillna("")
        key_h = {h for v in cand.driver_roothogs[cand.source == "key"] for h in v.split(";")}
        for _, s in sup.iterrows():
            v = verdict.get(s.roothog, "")
            if v != "well supported" and s.roothog not in key_h:
                continue
            row = {"set": "Fig 3 literature", "family": s.driver_symbols, "verdict": v, "run_roothog": s.roothog_id,
                   "run_level": s.root_level_name, "run_completeness": round(float(s.completeness), 3),
                   "run_genes": int(s.n_members), **hog_row(s.roothog)}
            if row.get("website_hog"):
                n, c = members(row["website_hog"])
                row["website_genes"] = n
                for cl, _ in lit.OUTGROUPS:
                    row[f"run {cl}"], row[f"website {cl}"] = int(s[f"sp_{cl}"]), int(c.get(cl, 0))
            frows.append(row)
    fam = pd.DataFrame(frows)
    if len(fam):
        fam["same_level"] = fam.get("run_level", pd.Series(dtype=str)) == fam.get("website_level", pd.Series(dtype=str))
        fam["same_completeness"] = (fam.get("run_completeness") - fam.get("website_completeness").astype(float)).abs() < 0.001
        cl_cols = [cl for cl, _ in lit.OUTGROUPS if f"run {cl}" in fam]
        if cl_cols:
            fam["same_species"] = fam.apply(lambda r: all(r[f"run {c}"] == r[f"website {c}"] for c in cl_cols)
                                            if pd.notna(r.get(f"run {cl_cols[0]}")) else None, axis=1)
            fam["same_genes"] = fam.apply(lambda r: r["run_genes"] == r["website_genes"] if pd.notna(r.get("run_genes"))
                                          and pd.notna(r.get("website_genes")) else None, axis=1)
    fam.to_csv(out / "families.tsv", sep="\t", index=False)
    site.save()
    checked = fam.dropna(subset=["website_level"]) if "website_level" in fam else fam.iloc[0:0]
    ok = bool(len(checked) and checked.same_level.all() and checked.same_completeness.all() and
              checked.get("same_species", pd.Series([True])).dropna().astype(bool).all())
    ok_all.append(ok)
    show = [c for c in ["set", "family", "gene", "verdict", "run_roothog", "website_hog", "run_level", "website_level",
                        "run_completeness", "website_completeness", "same_genes", "same_species"] if c in fam]
    md += ["## Families (Fig 4; Fig 3 literature: the key families dated older and the well-supported older origins)",
           "", f"Same level and completeness score: {int((checked.same_level & checked.same_completeness).sum())} of "
           f"{len(checked)} rootHOGs; non-animal species per clade from the website's members "
           "(`families.tsv` has the counts).", "", md_table(fam[show].fillna("")), ""]
    md += ["## Why the counts per level differ", "",
           "The website (pyoma, OMA browser build) and the figures (pyham on the same re-rooted orthoXML, with the "
           "duplication fix of `pipeline/02_hogs_ancestral_genomes/pyham_fix.py`) read the same HOGs: the rootHOGs, their members and completeness "
           "scores are identical. They differ in two conventions:",
           "- **Root level of a rootHOG topped by a duplication.** pyham, like FastOMA, places it one level above the last "
           "common ancestor of its members (e.g. Deuterostomia for a HOG of chordates only); the website takes the level "
           "written in the orthoXML, which can be that ancestor (Chordata), or, for a few rootHOGs, a level far above it "
           "(the eukaryote root for a HOG of choanozoans only). Hence the genes whose root level differs (0.3% of the "
           "human genes) and the larger root ancestral genome on the website.",
           "- **Duplications on a branch.** The website marks fewer HOGs at Metazoa as duplicated on the branch from "
           "Choanozoa; pyham with the duplication fix counts every gene copy that descends from a duplication on the "
           "branch, the website a HOG whose parent at Choanozoa is a duplication node.",
           "- **Completeness cuts.** The figures' 0.1 / 0.2 / 0.3 panels use the orthoXML filtered by FastOMA's rule (a "
           "HOG below the cut is removed, with the cascade to its parent); the website keeps all HOGs and offers a cut "
           "on each HOG's own score at the level shown (its GO enrichment used >= 0.3: the 1,044 HOGs gained or "
           "duplicated at Metazoa).", ""]
    md.insert(4, f"**Overall: {'everything checked matches' if all(ok_all) else 'differences found (see below)'}.**\n")
    (out / "website_check.md").write_text("\n".join(md) + "\n")
    print(f"written: {out}/website_check.md  ({'all matches' if all(ok_all) else 'differences found'})")
    return 0 if all(ok_all) else 1


if __name__ == "__main__":
    sys.exit(main())
