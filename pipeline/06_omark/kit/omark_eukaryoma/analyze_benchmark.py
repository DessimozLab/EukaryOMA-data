#!/usr/bin/env python3
"""Laptop step of the annotation-quality benchmark (omark_eukaryoma/README.md, step 8): tables for the figure, from
collect.py's results folder and the panel. The figures agent builds the paper figure from these tables; draft.png is
only a quick look.

  python3 omark_eukaryoma/analyze_benchmark.py RESULTS --panel omark_eukaryoma/panel.tsv \
      [--families reports/<run>/omark_eukaryoma/reference_families] -o reports/<run>/omark_eukaryoma/benchmark_<date>

Methods (method column): busco_<series>_eukaryota, busco_<series>_specific (the panel's most specific dataset, when
there is one), busco_<series>_best (specific, else eukaryota), omark_<label> (oma, euk, euk_hidden, ...).
Writes:
  per_species.tsv        one row per original proteome: panel columns, two flags, then <method>.<metric> for every
                         method. Flags (empty without the Eukaryota-level controls):
                           oma_domain   the clade the OMArk-OMA control reached from OMArk-OMA's clade: Eukaryota, or
                                        Bacteria / LUCA when OMArk-OMA judged the proteome as a bacterium or at OMA's
                                        root (53 markers); compare OMArk-OMA on the Eukaryota rows only
                           euk_at_root  1 when OMArk-EukaryOMA's own clade is the control's clade, i.e. the
                                        database root: OMArk detected no clade below it
  by_group.tsv           per panel set, protist group and method: proteomes, medians of n_markers, complete,
                         missing, unknown, consistent, contaminant
  agreement.tsv          per panel set: Spearman correlation of completeness between methods, and median difference
  beyond_oma_species.tsv per proteome with OMArk-EukaryOMA and OMArk-OMA: EukaryOMA markers, found, and the found ones
                         by the OMA status of their proteins (no_oma_family / oma_not_marker / oma_marker); also for
                         markers with completeness >= --robust in EukaryOMA, and by the origin of their run rootHOG
                         (OMA-derived or linclust, from --families)
  beyond_oma_levels.tsv  the same, summed per level (clade) of the EukaryOMA HOG
  simulations.tsv        per method, variant kind and fraction: observed - expected completeness after removal (mean,
                         mean absolute, replicate SD), change of contaminant / fragment shares, and the classes OMArk
                         gives the changed proteins
  draft.png              markers, completeness and unknown share per group and method
  excluded.tsv           the proteomes left out of every table (--exclude: name, reason; e.g. a file that is not a
                         proteome), with their panel set and whether the results had them
"""
import argparse
import collections
import csv
import gzip
import math
import os
import re
import statistics
import sys


def roothog_base(x):
    """A run rootHOG without the id suffix of its top group: HOG:0000001_764 -> HOG:0000001, HOG:0000001.r1_12 ->
    HOG:0000001.r1. The orthoXML and the browser ids (db_info.py --ids, so links.tsv.gz) have it; RootHOGs.tsv and
    reference_families.py do not."""
    return re.sub(r"_\d+$", "", x)


def norm_method(m):
    if m.startswith("busco:"):
        ds = m[6:]
        series = ds.split("_", 1)[1] if "_" in ds else ds
        return f"busco_{series.replace('.', '_')}_{'eukaryota' if ds.startswith('eukaryota_') else 'specific'}"
    return m.replace(":", "_")


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def med(xs):
    xs = [x for x in xs if x == x]
    return round(statistics.median(xs), 2) if xs else ""


def spearman(x, y):
    pairs = [(a, b) for a, b in zip(x, y) if a == a and b == b]
    if len(pairs) < 5:
        return ""

    def ranks(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k in range(i, j + 1):
                r[o[k]] = (i + j) / 2 + 1
            i = j + 1
        return r
    rx, ry = ranks([p[0] for p in pairs]), ranks([p[1] for p in pairs])
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return round(num / den, 3) if den else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("--panel", required=True)
    ap.add_argument("--families", help="reference_families.py output (roothogs.tsv.gz: origin of each rootHOG)")
    ap.add_argument("--robust", type=float, default=0.8, help="completeness of a robust EukaryOMA HOG (default 0.8)")
    ap.add_argument("--euk", default="omark_euk")
    ap.add_argument("--oma", default="omark_oma")
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--exclude", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "excluded.tsv"),
                    help="proteomes left out of every table: name, reason (default: excluded.tsv next to this script)")
    a = ap.parse_args()
    # a marker of a large family lists all its proteins in one field of links.tsv.gz (dinoflagellates: up to 709,744
    # characters on 2026-11-25), beyond csv's default limit of 131,072
    lim = sys.maxsize
    while True:
        try:
            csv.field_size_limit(lim)
            break
        except OverflowError:
            lim //= 10
    os.makedirs(a.out, exist_ok=True)
    panel = {r["name"]: r for r in csv.DictReader(open(a.panel), delimiter="\t")}
    excl = {}
    if a.exclude and os.path.exists(a.exclude):
        excl = {r["name"]: r["reason"] for r in csv.DictReader(open(a.exclude), delimiter="\t")}
    seen_excl = set()

    # scores of the original proteomes, wide
    val = collections.defaultdict(dict)   # name -> {(method, metric): value}
    for r in csv.DictReader(open(os.path.join(a.results, "scores.tsv")), delimiter="\t"):
        if r["variant"]:
            continue
        if r["name"] in excl:
            seen_excl.add(r["name"])
            continue
        val[r["name"]][(norm_method(r["method"]), r["metric"])] = fnum(r["value"])
    info = collections.defaultdict(dict)  # name -> {method: (clade, clade_species)}
    for r in csv.DictReader(open(os.path.join(a.results, "runs.tsv")), delimiter="\t"):
        if r["variant"] or r["status"] != "ok" or r["name"] in excl:
            continue
        info[r["name"]][norm_method(r["method"])] = (r["clade_name"] or r["clade"], r["clade_species"])
    # best BUSCO per series: specific if run, else eukaryota
    for n, d in val.items():
        series = {m.rsplit("_", 1)[0] for m, _ in d if m.startswith("busco_")}
        for s in series:
            src = f"{s}_specific" if any(m == f"{s}_specific" for m, _ in d) else f"{s}_eukaryota"
            for (m, k), v in list(d.items()):
                if m == src:
                    d[(f"{s}_best", k)] = v
            if src in info[n]:
                info[n][f"{s}_best"] = info[n][src]
    methods = sorted({m for d in val.values() for m, _ in d})
    metrics = ["n_markers", "complete", "single", "duplicated", "fragmented", "missing", "consistent", "inconsistent",
               "contaminant", "unknown", "placed"]
    pcols = ["name", "species", "group", "subgroup", "set", "closest_clade", "closest_rank", "data_type_guess",
             "n_proteins", "hide", "sim"]
    def flags(n):
        oma_ctl = info[n].get(f"{a.oma}_eukaryota", ("", ""))[0]
        euk, euk_ctl = info[n].get(a.euk, ("", ""))[0], info[n].get(f"{a.euk}_eukaryota", ("", ""))[0]
        return [oma_ctl, "" if not (euk and euk_ctl) else str(int(euk == euk_ctl))]
    fcols = ["oma_domain", "euk_at_root"]
    with open(os.path.join(a.out, "per_species.tsv"), "w") as fh:
        cols = pcols + fcols + [f"{m}.{k}" for m in methods for k in metrics + ["clade", "clade_species"]
                                if k in ("clade", "clade_species") or any((m, k) in d for d in val.values())]
        fh.write("\t".join(cols) + "\n")
        for n in sorted(val, key=lambda x: (panel.get(x, {}).get("group", ""), x)):
            p = panel.get(n, {})
            row = [p.get(c, "") if c != "name" else n for c in pcols] + flags(n)
            for c in cols[len(pcols) + len(fcols):]:
                m, k = c.rsplit(".", 1)
                if k == "clade":
                    row.append(info[n].get(m, ("", ""))[0])
                elif k == "clade_species":
                    row.append(info[n].get(m, ("", ""))[1])
                else:
                    v = val[n].get((m, k), float("nan"))
                    row.append("" if v != v else f"{v:g}")
            fh.write("\t".join(map(str, row)) + "\n")

    # medians per set x group x method
    with open(os.path.join(a.out, "by_group.tsv"), "w") as fh:
        ks = ["n_markers", "complete", "missing", "unknown", "consistent", "contaminant"]
        fh.write("set\tgroup\tmethod\tproteomes\t" + "\t".join(f"median_{k}" for k in ks) + "\n")
        groups = collections.defaultdict(list)
        for n in val:
            p = panel.get(n, {})
            groups[(p.get("set", "?"), p.get("group", "?"))].append(n)
            groups[(p.get("set", "?"), "all protists")].append(n)
        for (st, g), names in sorted(groups.items()):
            for m in methods:
                xs = {k: [val[n].get((m, k), float("nan")) for n in names] for k in ks}
                nn = sum(1 for x in xs["n_markers"] if x == x)
                if nn:
                    fh.write(f"{st}\t{g}\t{m}\t{nn}\t" + "\t".join(str(med(xs[k])) for k in ks) + "\n")

    # agreement of completeness between methods
    with open(os.path.join(a.out, "agreement.tsv"), "w") as fh:
        fh.write("set\tmethod_a\tmethod_b\tproteomes\tspearman\tmedian_b_minus_a\n")
        for st in sorted({p.get("set", "?") for p in panel.values()}):
            names = [n for n in val if panel.get(n, {}).get("set") == st]
            for i, ma in enumerate(methods):
                for mb in methods[i + 1:]:
                    x = [val[n].get((ma, "complete"), float("nan")) for n in names]
                    y = [val[n].get((mb, "complete"), float("nan")) for n in names]
                    pairs = [(u, v) for u, v in zip(x, y) if u == u and v == v]
                    if len(pairs) >= 5:
                        fh.write(f"{st}\t{ma}\t{mb}\t{len(pairs)}\t{spearman(x, y)}\t"
                                 f"{med([v - u for u, v in pairs])}\n")

    # beyond OMA
    origin = {}
    if a.families and os.path.exists(os.path.join(a.families, "roothogs.tsv.gz")):
        with gzip.open(os.path.join(a.families, "roothogs.tsv.gz"), "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                origin[roothog_base(r["roothog"])] = r["origin"]
    lp = os.path.join(a.results, "links.tsv.gz")
    per_sp = collections.defaultdict(collections.Counter)
    per_lv = collections.defaultdict(collections.Counter)
    n_links = n_origin = 0
    if os.path.exists(lp):
        with gzip.open(lp, "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["name"] in excl:
                    continue
                c = per_sp[r["name"]]
                st = r["oma_status"]
                rob = fnum(r["completeness"]) >= a.robust
                org = origin.get(roothog_base(r["run_roothog"]), "unknown")
                n_links += 1
                n_origin += org != "unknown"
                c["found"] += 1
                c[st] += 1
                c[f"origin_{org}"] += 1
                c[f"origin_{org}_{st}"] += 1
                if rob:
                    c["robust_found"] += 1
                    c[f"robust_{st}"] += 1
                lv = per_lv[(r["level_name"] or r["level"], panel.get(r["name"], {}).get("group", "?"))]
                lv["found"] += 1
                lv[st] += 1
    sts = ["no_oma_family", "oma_not_marker", "oma_marker"]
    with open(os.path.join(a.out, "beyond_oma_species.tsv"), "w") as fh:
        cols = (["name", "species", "group", "set", "euk_markers", "euk_found"] + sts +
                ["share_no_oma_family", "robust_found"] + [f"robust_{s}" for s in sts] +
                [f"origin_{o}" for o in ("OMA", "linclust", "unknown")] +
                [f"origin_{o}_{s}" for o in ("OMA", "linclust") for s in sts] +
                ["oma_markers", "oma_found"])
        fh.write("\t".join(cols) + "\n")
        for n, c in sorted(per_sp.items()):
            p = panel.get(n, {})
            nm = val[n].get((a.euk, "n_markers"), float("nan"))
            om = val[n].get((a.oma, "n_markers"), float("nan"))
            ocomp = val[n].get((a.oma, "complete"), float("nan"))
            row = [n, p.get("species", ""), p.get("group", ""), p.get("set", ""), "" if nm != nm else int(nm),
                   c["found"]] + [c[s] for s in sts] + \
                [round(c["no_oma_family"] / c["found"], 4) if c["found"] else "", c["robust_found"]] + \
                [c[f"robust_{s}"] for s in sts] + [c[f"origin_{o}"] for o in ("OMA", "linclust", "unknown")] + \
                [c[f"origin_{o}_{s}"] for o in ("OMA", "linclust") for s in sts] + \
                ["" if om != om else int(om), "" if (om != om or ocomp != ocomp) else round(om * ocomp / 100)]
            fh.write("\t".join(map(str, row)) + "\n")
    with open(os.path.join(a.out, "beyond_oma_levels.tsv"), "w") as fh:
        fh.write("level\tgroup\tfound\t" + "\t".join(sts) + "\n")
        for (lv, g), c in sorted(per_lv.items(), key=lambda kv: -kv[1]["found"]):
            fh.write(f"{lv}\t{g}\t{c['found']}\t" + "\t".join(str(c[s]) for s in sts) + "\n")

    # simulations
    sp = os.path.join(a.results, "sim.tsv")
    if os.path.exists(sp):
        agg = collections.defaultdict(list)
        reps = collections.defaultdict(list)
        cls = collections.defaultdict(collections.Counter)
        for r in csv.DictReader(open(sp), delimiter="\t"):
            m = re.match(r"([a-z]+)([\d.]+)_r(\d+)$", r["variant"])
            if not m or r["base"] in excl:
                continue
            kind, frac = m.group(1), m.group(2)
            meth = norm_method(r["method"])
            if "->" in r["metric"]:
                truth, c = r["metric"].split("->")
                cls[(meth, kind, frac)][c.split("_")[0] if c != "absent" else "absent"] += int(r["value"])
                continue
            v, b, e = fnum(r["value"]), fnum(r["base_value"]), fnum(r["expected"])
            if r["metric"] == "complete" and e == e:
                agg[(meth, kind, frac, "complete_minus_expected")].append(v - e)
                reps[(meth, kind, frac, r["base"])].append(v)
            if r["metric"] in ("complete", "contaminant", "fragmented", "consistent_fragment", "consistent_partial",
                               "duplicated", "unknown") and b == b:
                agg[(meth, kind, frac, f"delta_{r['metric']}")].append(v - b)
        with open(os.path.join(a.out, "simulations.tsv"), "w") as fh:
            fh.write("method\tkind\tfraction\tmeasure\tn\tmean\tmean_abs\treplicate_sd\n")
            for (meth, kind, frac, meas), xs in sorted(agg.items()):
                sds = [statistics.pstdev(v) for (m2, k2, f2, _), v in reps.items()
                       if (m2, k2, f2) == (meth, kind, frac) and len(v) > 1] if meas == "complete_minus_expected" else []
                fh.write(f"{meth}\t{kind}\t{frac}\t{meas}\t{len(xs)}\t{statistics.mean(xs):.3f}\t"
                         f"{statistics.mean(abs(x) for x in xs):.3f}\t{statistics.mean(sds):.3f}\n" if sds else
                         f"{meth}\t{kind}\t{frac}\t{meas}\t{len(xs)}\t{statistics.mean(xs):.3f}\t"
                         f"{statistics.mean(abs(x) for x in xs):.3f}\t\n")
            for (meth, kind, frac), c in sorted(cls.items()):
                tot = sum(c.values())
                for k, v in sorted(c.items()):
                    fh.write(f"{meth}\t{kind}\t{frac}\tclass_of_changed_{k}\t{tot}\t{v / tot:.4f}\t\t\n")

    with open(os.path.join(a.out, "excluded.tsv"), "w") as fh:
        fh.write("name\tset\tin_results\treason\n")
        for n, why in sorted(excl.items()):
            fh.write(f"{n}\t{panel.get(n, {}).get('set', '')}\t{'yes' if n in seen_excl else 'no'}\t{why}\n")
    if not a.no_plot:
        plot(a, val, panel, methods)
    if origin:
        print(f"origin of the run rootHOG found for {n_origin:,} of {n_links:,} EukaryOMA markers found"
              + ("" if n_origin or not n_links else " -- WARNING: none; do the ids of --families and links.tsv.gz "
                 "(run_roothog) match?"), file=sys.stderr)
    print(f"{len(seen_excl)} proteomes excluded ({a.exclude}); tables -> {a.out}", file=sys.stderr)


def plot(a, val, panel, methods):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib missing: no draft.png", file=sys.stderr)
        return
    show = [m for m in methods if m.endswith("_best") or m.startswith("omark_")]
    palette = ["#E69F00", "#CC79A7", "#56B4E9", "#009E73", "#0072B2", "#D55E00"]   # Okabe-Ito
    color = {m: palette[i % len(palette)] for i, m in enumerate(show)}
    groups = sorted({p.get("group", "?") for n, p in panel.items() if n in val})
    fig, axes = plt.subplots(3, 1, figsize=(13, 12), sharex=True)
    w = 0.8 / max(len(show), 1)
    for ax, (k, lab, logy) in zip(axes, [("n_markers", "markers per proteome", True),
                                         ("complete", "completeness (%)", False),
                                         ("unknown", "proteins without a family (%)", False)]):
        for j, m in enumerate(show):
            for gi, g in enumerate(groups):
                ys = [val[n].get((m, k), float("nan")) for n, p in panel.items()
                      if n in val and p.get("group") == g]
                ys = [y for y in ys if y == y]
                if not ys:
                    continue
                x = gi - 0.4 + w * (j + 0.5)
                ax.scatter([x] * len(ys), ys, s=8, color=color[m], alpha=0.45, linewidths=0)
                ax.hlines(statistics.median(ys), x - w * 0.45, x + w * 0.45, color=color[m], lw=2)
        ax.set_ylabel(lab)
        if logy:
            ax.set_yscale("log")
        ax.grid(axis="y", color="#e5e5e5", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].set_xticks(range(len(groups)))
    axes[-1].set_xticklabels(groups, rotation=40, ha="right")
    handles = [plt.Line2D([], [], color=color[m], marker="o", ls="", label=m) for m in show]
    axes[0].legend(handles=handles, ncol=len(show), loc="upper left", bbox_to_anchor=(0, 1.18), frameon=False)
    fig.suptitle("Draft: annotation quality of protist proteomes by method (all panel sets)", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "draft.png"), dpi=130)


if __name__ == "__main__":
    main()
