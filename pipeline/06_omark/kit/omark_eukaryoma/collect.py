#!/usr/bin/env python3
"""Step 6 of the annotation-quality benchmark (omark_eukaryoma/README.md): BUSCO and OMArk outputs as tidy tables,
and the link between the two omamer databases through the query proteins (families of EukaryOMA that OMA lacks).
Runs on the cluster where the outputs are; the results folder is small enough to copy to the laptop.

  python3 omark_eukaryoma/collect.py OUT [--db-info euk=OUT/db/euk --db-info oma=OUT/db/oma] \
      [--euk euk --oma oma] -o OUT/results

Reads OUT/proteomes.tsv (+ OUT/sim/proteomes.tsv and OUT/sim/variants.tsv when present), OUT/busco/<dataset>/<name>/
and OUT/omark/<label>/<name>/. Writes:
  runs.tsv          name, base, variant, method, status, clade, clade_name, clade_species, start_clade, n_markers
                    (method: busco:<dataset> or omark:<label>; clade: BUSCO dataset or OMArk's selected clade)
  scores.tsv        name, base, variant, method, metric, value (long). BUSCO: complete, single, duplicated,
                    fragmented, missing (% of markers), n_markers. OMArk: single, duplicated, dup_unexpected,
                    dup_expected, missing (% of conserved HOGs), complete (single + duplicated), n_markers,
                    consistent, consistent_partial, consistent_fragment, inconsistent(+_partial/_fragment),
                    contaminant(+_partial/_fragment), unknown (% of the proteome), proteins, placed (% with a HOG)
  markers.tsv.gz    original proteomes only: name, method, marker, status, proteins. BUSCO status S/D/F/M; OMArk
                    S (single, overspecific single, underspecific), D (duplicated, unexpected), E (overspecific
                    duplicated, expected), M (lost). OMArk's proteins of a HOG are found as OMArk does: same hogid,
                    else a descendant subHOG, else an ancestor (LOFT ids: a child id extends its parent's with '.')
  links.tsv.gz      original proteomes with both --euk and --oma results: every EukaryOMA marker found (S/D/E),
                    its proteins' OMA placement and oma_status: no_oma_family (no protein placed in OMA),
                    oma_marker (a protein supports one of OMArk-OMA's markers), oma_not_marker; with the HOG's level,
                    members, completeness and run rootHOG from --db-info euk=...
  sim.tsv           simulated variants (degrade.py): per variant and method, the score and its base proteome's,
                    and the expected value after gene removal (from the base's markers: a marker found with k
                    proteins stays found with probability 1 - f^k); for OMArk, the classes of the changed
                    proteins (contaminant / fragmented) from .ump
"""
import argparse
import collections
import csv
import glob
import gzip
import json
import os
import re
import sys

UMP_CLASSES = ["Consistent_Full", "Consistent_Partial", "Consistent_Fragment", "Inconsistent_Full",
               "Inconsistent_Partial", "Inconsistent_Fragment", "Contamination_Full", "Contamination_Partial",
               "Contamination_Fragment", "Unknown"]
OMQ_STATUS = {"Single": "S", "Overspecific_S": "S", "Underspecific": "S", "Duplicated": "D", "Overspecific_D": "E",
              "Lost": "M"}


# ---------------------------------------------------------------- parsers
def sections(path):
    """'>Header' sections of OMArk's .omq / .ump / .tax files -> {header: [lines]}."""
    out, cur = collections.OrderedDict(), None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                cur = line[1:].strip()
                out.setdefault(cur, [])
            elif cur is not None and line.strip():
                out[cur].append(line.strip())
    return out


def parse_sum(path):
    """OMArk .sum (assets/summarized_report.txt of OMArk 0.5)."""
    r = {"contaminants": []}
    lines = open(path, encoding="utf-8").read().splitlines()
    mode = None
    for i, l in enumerate(lines):
        m = re.match(r"#The selected clade was (.*)$", l)
        if m:
            r["clade"] = m.group(1).strip()
            continue
        m = re.match(r"#Number of conserved HOGs is: (\d+)", l)
        if m:
            r["n_markers"] = int(m.group(1))
            continue
        m = re.match(r"S:(\d+),D:(\d+)\[U:(\d+),E:(\d+)\],M:(\d+)$", l)
        if m:
            r["S"], r["D"], r["DU"], r["DE"], r["M"] = map(int, m.groups())
            continue
        m = re.match(r"#On the whole proteome, there are (\d+) proteins", l)
        if m:
            r["proteins"] = int(m.group(1))
            continue
        m = re.match(r"A:(\d+)\[P:(\d+),F:(\d+)\],I:(\d+)\[P:(\d+),F:(\d+)\],C:(\d+)\[P:(\d+),F:(\d+)\],U:(\d+)$", l)
        if m:
            for k, v in zip(["A", "AP", "AF", "I", "IP", "IF", "C", "CP", "CF", "U"], m.groups()):
                r[k] = int(v)
            continue
        if l.startswith("#Clade\t"):
            mode = "main"
            continue
        if l.startswith("#Potential contaminants"):
            mode = "contam"
            continue
        if mode and l and not l.startswith("#"):
            f = l.split("\t")
            if len(f) >= 3:
                if mode == "main" and "detected" not in r:
                    r["detected"], r["detected_taxid"] = f[0], f[1]
                elif mode == "contam":
                    r["contaminants"].append(f[0])
    return r


def parse_busco_dir(d, ds):
    """BUSCO output folder of one proteome: (summary dict, {busco_id: (status, [sequences])})."""
    summ = {}
    js = glob.glob(os.path.join(d, f"short_summary.specific.{ds}.*.json")) or \
        glob.glob(os.path.join(d, "run_*", "short_summary.json"))
    txt = glob.glob(os.path.join(d, f"short_summary.specific.{ds}.*.txt")) or \
        glob.glob(os.path.join(d, "run_*", "short_summary.txt"))
    line = None
    if js:
        try:
            j = json.load(open(js[0]))
            line = j.get("results", {}).get("one_line_summary")
            summ["dataset"] = j.get("lineage_dataset", {}).get("name", ds)
        except (ValueError, OSError):
            pass
    if line is None and txt:
        for l in open(txt[0]):
            if re.search(r"C:[\d.]+%\[S:", l):
                line = l.strip()
                break
    if line:
        m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", line)
        if m:
            c, s, dd, f, mm, n = m.groups()
            summ.update(complete=float(c), single=float(s), duplicated=float(dd), fragmented=float(f),
                        missing=float(mm), n_markers=int(n))
    markers = {}
    ft = glob.glob(os.path.join(d, "run_*", "full_table.tsv"))
    if ft:
        cols = None
        for l in open(ft[0]):
            l = l.rstrip("\n")
            if l.startswith("# Busco id"):
                cols = [c.strip() for c in l[2:].split("\t")]
                continue
            if l.startswith("#") or not l:
                continue
            f = l.split("\t")
            ix = {c: i for i, c in enumerate(cols)} if cols else {"Busco id": 0, "Status": 1, "Sequence": 2}
            bid, st = f[ix["Busco id"]], f[ix["Status"]]
            seq = f[ix["Sequence"]] if len(f) > ix["Sequence"] and st != "Missing" else ""
            code = {"Complete": "S", "Duplicated": "D", "Fragmented": "F", "Missing": "M"}.get(st, "?")
            ent = markers.setdefault(bid, [code, []])
            if seq:
                ent[1].append(seq)
    return summ, markers


def read_omamer(path):
    """omamer search output -> {protein: hogid or ''} (one row per protein with top_n_fams 1; first row kept)."""
    pl = {}
    with open(path) as fh:
        cols = None
        for l in fh:
            if l.startswith("!"):
                continue
            f = l.rstrip("\n").split("\t")
            if cols is None:
                cols = {c: i for i, c in enumerate(f)}
                continue
            q, h = f[cols["qseqid"]], f[cols["hogid"]]
            if q not in pl:
                pl[q] = "" if h in ("na", "N/A", "") else h
    return pl


def ancestors(h):
    """LOFT HOG id and its ancestors: HOG:X.1a.2b -> [HOG:X.1a.2b, HOG:X.1a, HOG:X]."""
    out = [h]
    while "." in h.split(":", 1)[-1]:
        h = h.rsplit(".", 1)[0]
        out.append(h)
    return out


def marker_proteins(omq, placements):
    """{conserved HOG: (status, [proteins])} as OMArk's found_with_omamer matches them."""
    exact, below = collections.defaultdict(list), collections.defaultdict(list)
    for p, h in placements.items():
        if not h:
            continue
        exact[h].append(p)
        for a in ancestors(h)[1:]:
            below[a].append(p)
    res = {}
    for sec, hogs in omq.items():
        st = OMQ_STATUS.get(sec)
        if st is None:
            continue
        for h in hogs:
            if st == "M":
                prots = []
            elif sec in ("Single", "Duplicated"):
                prots = exact.get(h, [])
            elif sec.startswith("Overspecific"):
                prots = below.get(h, [])
            else:   # Underspecific: placements on an ancestor of the HOG
                prots = [p for a in ancestors(h)[1:] for p in exact.get(a, [])]
            res[h] = (st, prots)
    return res


def read_db_info(d):
    hogs, tax = {}, {}
    hp = os.path.join(d, "hogs.tsv.gz")
    if os.path.exists(hp):
        with gzip.open(hp, "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                hogs[r["hog"]] = r
    tp = os.path.join(d, "taxonomy.tsv")
    if os.path.exists(tp):
        for r in csv.DictReader(open(tp), delimiter="\t"):
            tax[r["name"]] = r
    return hogs, tax


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", help="the benchmark folder (proteomes.tsv, busco/, omark/)")
    ap.add_argument("--db-info", action="append", default=[], help="LABEL=DIR of db_info.py (repeat)")
    ap.add_argument("--euk", default="euk", help="label of the EukaryOMA database (default euk)")
    ap.add_argument("--oma", default="oma", help="label of the OMA database (default oma)")
    ap.add_argument("-o", "--results", help="default OUT/results")
    a = ap.parse_args()
    res = a.results or os.path.join(a.out, "results")
    os.makedirs(res, exist_ok=True)

    lists = [os.path.join(a.out, "proteomes.tsv"), os.path.join(a.out, "sim", "proteomes.tsv")]
    prots = []
    for lp in lists:
        if os.path.exists(lp):
            prots += list(csv.DictReader(open(lp), delimiter="\t"))
    variants = {}
    vp = os.path.join(a.out, "sim", "variants.tsv")
    if os.path.exists(vp):
        for r in csv.DictReader(open(vp), delimiter="\t"):
            variants[f"{r['name']}__{r['variant']}_r{r['rep']}"] = r
    dbi = {}
    for x in a.db_info:
        lab, d = x.split("=", 1)
        dbi[lab] = read_db_info(d)
    print(f"{len(prots)} proteomes, {len(variants)} simulated variants, db info: {sorted(dbi)}", file=sys.stderr)

    datasets = sorted(os.path.basename(p) for p in glob.glob(os.path.join(a.out, "busco", "*")) if os.path.isdir(p))
    labels = sorted(os.path.basename(p) for p in glob.glob(os.path.join(a.out, "omark", "*")) if os.path.isdir(p))
    runs = open(os.path.join(res, "runs.tsv"), "w")
    runs.write("name\tbase\tvariant\tmethod\tstatus\tclade\tclade_name\tclade_species\tstart_clade\tn_markers\n")
    scores = open(os.path.join(res, "scores.tsv"), "w")
    scores.write("name\tbase\tvariant\tmethod\tmetric\tvalue\n")
    mk = gzip.open(os.path.join(res, "markers.tsv.gz"), "wt")
    mk.write("name\tmethod\tmarker\tstatus\tproteins\n")
    lk = gzip.open(os.path.join(res, "links.tsv.gz"), "wt")
    lk.write("name\tmarker\tstatus\tlevel\tlevel_name\tmembers\tcompleteness\trun_roothog\tproteins\t"
             "oma_hogs\toma_status\n")
    sim_rows = []
    base_markers = {}   # (base, method) -> {marker: (status, [proteins])}
    var_scores = []

    def put(name, base, var, method, metric, value):
        scores.write(f"{name}\t{base}\t{var}\t{method}\t{metric}\t{value}\n")
        if var:
            var_scores.append((name, base, var, method, metric, value))

    for pr in prots:
        name = pr["name"]
        base, var = (name.split("__", 1) + [""])[:2]
        # BUSCO
        for ds in datasets:
            d = os.path.join(a.out, "busco", ds, name)
            if not os.path.isdir(d):
                continue
            summ, markers = parse_busco_dir(d, ds)
            meth = f"busco:{ds}"
            if "complete" not in summ:
                runs.write(f"{name}\t{base}\t{var}\t{meth}\tfailed\t{ds}\t{ds}\t\t\t\n")
                continue
            runs.write(f"{name}\t{base}\t{var}\t{meth}\tok\t{ds}\t{ds}\t\t\t{summ['n_markers']}\n")
            for k in ("complete", "single", "duplicated", "fragmented", "missing", "n_markers"):
                put(name, base, var, meth, k, summ[k])
            mm = {b: (s, p) for b, (s, p) in markers.items()}
            if not var:
                base_markers[(base, meth)] = mm
                for b, (s, p) in sorted(mm.items()):
                    mk.write(f"{name}\t{meth}\t{b}\t{s}\t{';'.join(p)}\n")
        # OMArk
        omark_mk, placements = {}, {}
        for lab in labels:
            d = os.path.join(a.out, "omark", lab, name)
            meth = f"omark:{lab}"
            sp = os.path.join(d, f"{name}.sum")
            if not os.path.exists(sp):
                if os.path.isdir(d):
                    runs.write(f"{name}\t{base}\t{var}\t{meth}\tfailed\t\t\t\t\t\n")
                continue
            s = parse_sum(sp)
            tax = sections(os.path.join(d, f"{name}.tax")) if os.path.exists(os.path.join(d, f"{name}.tax")) else {}
            start = (tax.get("Closest") or [""])[0]
            clade = s.get("clade", "")
            ti = dbi.get(lab, ({}, {}))[1].get(clade, {})
            cname = ti.get("ncbi_name") or clade
            n = s.get("n_markers", 0)
            runs.write(f"{name}\t{base}\t{var}\t{meth}\tok\t{clade}\t{cname}\t{ti.get('species', '')}\t{start}\t{n}\n")
            if n:
                # .sum: S:s,D:d[U:du,E:de],M:m with d = du + de (single + duplicated + missing = conserved HOGs)
                for k, v in (("single", s["S"]), ("duplicated", s["D"]), ("dup_unexpected", s["DU"]),
                             ("dup_expected", s["DE"]), ("missing", s["M"])):
                    put(name, base, var, meth, k, round(100 * v / n, 2))
                put(name, base, var, meth, "complete", round(100 * (s["S"] + s["D"]) / n, 2))
            put(name, base, var, meth, "n_markers", n)
            P = s.get("proteins", 0)
            if P:
                for k, keys in (("consistent", ["A"]), ("consistent_partial", ["AP"]), ("consistent_fragment", ["AF"]),
                                ("inconsistent", ["I"]), ("inconsistent_partial", ["IP"]),
                                ("inconsistent_fragment", ["IF"]), ("contaminant", ["C"]),
                                ("contaminant_partial", ["CP"]), ("contaminant_fragment", ["CF"]), ("unknown", ["U"])):
                    put(name, base, var, meth, k, round(100 * sum(s.get(x, 0) for x in keys) / P, 2))
                put(name, base, var, meth, "proteins", P)
            om = os.path.join(d, f"{name}.omamer")
            omq = os.path.join(d, f"{name}.omq")
            if os.path.exists(om):
                pl = read_omamer(om)
                placements[lab] = pl
                if pl:
                    put(name, base, var, meth, "placed", round(100 * sum(1 for h in pl.values() if h) / len(pl), 2))
            if os.path.exists(omq) and lab in placements:
                omark_mk[lab] = marker_proteins(sections(omq), placements[lab])
                if not var:
                    base_markers[(base, meth)] = omark_mk[lab]
                    for h, (st, pp) in omark_mk[lab].items():
                        mk.write(f"{name}\t{meth}\t{h}\t{st}\t{';'.join(pp)}\n")
            if var and name in variants and os.path.exists(os.path.join(d, f"{name}.ump")):
                truth_p = os.path.join(os.path.dirname(variants[name]["fasta"]), f"{name}.truth.tsv.gz")
                if os.path.exists(truth_p):
                    truth = {}
                    with gzip.open(truth_p, "rt") as fh:
                        for r in csv.DictReader(fh, delimiter="\t"):
                            if r["status"] in ("contaminant", "fragmented"):
                                truth[r["protein"]] = r["status"]
                    cls = {}
                    for sec, ps in sections(os.path.join(d, f"{name}.ump")).items():
                        for p in ps:
                            cls[p] = sec
                    cnt = collections.Counter((st, cls.get(p, "absent")) for p, st in truth.items())
                    for (st, c), v in cnt.items():
                        sim_rows.append((name, base, var, meth, f"{st}->{c}", v))
        # links: EukaryOMA markers found -> OMA placement of their proteins
        if not var and a.euk in omark_mk and a.oma in omark_mk and a.oma in placements:
            oma_marker_prots = {p for st, pp in omark_mk[a.oma].values() if st != "M" for p in pp}
            hogs = dbi.get(a.euk, ({}, {}))[0]
            tax = dbi.get(a.euk, ({}, {}))[1]
            for h, (st, pp) in sorted(omark_mk[a.euk].items()):
                if st == "M":
                    continue
                oh = [placements[a.oma].get(p, "") for p in pp]
                if not any(oh):
                    os_ = "no_oma_family"
                elif any(p in oma_marker_prots for p in pp):
                    os_ = "oma_marker"
                else:
                    os_ = "oma_not_marker"
                hi = hogs.get(h, {})
                lvl = hi.get("level", "")
                lk.write(f"{name}\t{h}\t{st}\t{lvl}\t{tax.get(lvl, {}).get('ncbi_name', '') or lvl}\t"
                         f"{hi.get('members', '')}\t{hi.get('completeness', '')}\t{hi.get('run_roothog', '')}\t"
                         f"{';'.join(pp)}\t{';'.join(sorted({x.split('.')[0] for x in oh if x}))}\t{os_}\n")
    runs.close(); scores.close(); mk.close(); lk.close()

    # simulations: score of each variant against its base, and the expected value after removal
    base_score = {}
    with open(os.path.join(res, "scores.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r["variant"]:
                base_score[(r["base"], r["method"], r["metric"])] = r["value"]
    with open(os.path.join(res, "sim.tsv"), "w") as fh:
        fh.write("name\tbase\tvariant\tmethod\tmetric\tvalue\tbase_value\texpected\n")
        for name, base, var, meth, metric, value in var_scores:
            exp = ""
            m = re.match(r"remove([\d.]+)_r\d+$", var)
            if m and metric == "complete" and (base, meth) in base_markers:
                f = float(m.group(1))
                bm = base_markers[(base, meth)]
                found = [len(pp) for st, pp in bm.values() if st in ("S", "D", "E")]
                if bm:
                    exp = round(100 * sum(1 - f ** max(k, 1) for k in found) / len(bm), 2)
            fh.write(f"{name}\t{base}\t{var}\t{meth}\t{metric}\t{value}\t{base_score.get((base, meth, metric), '')}"
                     f"\t{exp}\n")
        for name, base, var, meth, metric, value in sim_rows:
            fh.write(f"{name}\t{base}\t{var}\t{meth}\t{metric}\t{value}\t\t\n")
    print(f"results -> {res}", file=sys.stderr)


if __name__ == "__main__":
    main()
