#!/usr/bin/env python3
"""Per-proteome statistics that hint at the data type and the gene-model quality, and the protein -> species table of
the run (omark_eukaryoma/README.md, step 1; called by proteomes.sh).

  python3 proteome_stats.py --list proteomes.tsv --out proteome_stats.tsv [--protein-species protein_species.tsv.gz]

--list: name, set, fasta (proteomes.sh). Columns written: name, set, proteins, median_length, n50_length,
start_met (share of proteins starting with M: ~0.95+ for genome annotations, often lower for transcriptome ORFs),
internal_stop (share with a '*' before the end), x_rich (share with > 10% X), short_100 (share < 100 aa), dup_ids.
With --protein-species, every protein of the 'reference' proteomes is written with the run's taxid (the fasta name
<taxid>.fa) for reference_families.py.
"""
import argparse
import gzip
import os
import statistics
import sys


def fasta_lengths(path):
    op = gzip.open if path.endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0] if line[1:].strip() else "", []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--protein-species")
    a = ap.parse_args()
    ps = gzip.open(a.protein_species, "wt") if a.protein_species else None
    with open(a.list) as fh, open(a.out, "w") as out:
        header = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(header)}
        out.write("name\tset\tproteins\tmedian_length\tn50_length\tstart_met\tinternal_stop\tx_rich\tshort_100"
                  "\tdup_ids\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name, st, fa = f[ix["name"]], f[ix["set"]], f[ix["fasta"]]
            if not os.path.exists(fa):
                print(f"{name}: {fa} missing", file=sys.stderr)
                continue
            lens, met, stop, xr, ids, dup = [], 0, 0, 0, set(), 0
            tx = os.path.basename(fa).split(".")[0] if st == "reference" else None
            for pid, s in fasta_lengths(fa):
                s = s.rstrip("*")
                lens.append(len(s))
                met += s[:1] == "M"
                stop += "*" in s
                xr += len(s) > 0 and s.count("X") / len(s) > 0.1
                dup += pid in ids
                ids.add(pid)
                if ps is not None and tx:
                    ps.write(f"{pid}\t{tx}\n")
            n = len(lens)
            if n == 0:
                continue
            srt, half, acc, n50 = sorted(lens, reverse=True), sum(lens) / 2, 0, 0
            for x in srt:
                acc += x
                if acc >= half:
                    n50 = x
                    break
            out.write(f"{name}\t{st}\t{n}\t{statistics.median(lens):.0f}\t{n50}\t{met / n:.4f}\t{stop / n:.4f}"
                      f"\t{xr / n:.4f}\t{sum(x < 100 for x in lens) / n:.4f}\t{dup}\n")
    if ps is not None:
        ps.close()


if __name__ == "__main__":
    main()
