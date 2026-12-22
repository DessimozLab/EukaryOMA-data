#!/usr/bin/env python
"""Check produced files against outputs/MANIFEST.tsv (md5), e.g. the inputs of a checkout of EukaryOMA-figures:

    python tools/verify_outputs.py /path/to/EukaryOMA-figures [--step 04_oma_benchmark]

or, for the outputs made here, `python tools/verify_outputs.py .` (outputs taken from services that change, such as
the OMA browser or the website, can differ from the published ones; column written_to says where
a step writes a file that EukaryOMA-figures keeps elsewhere).

Each manifest row gives the file's path in EukaryOMA-figures, the step of this repository that makes it, its size
and its md5 (of the uncompressed content for .gz files)."""
import argparse
import gzip
import hashlib
import sys
from pathlib import Path

import pandas as pd



def md5(p):
    """Of the uncompressed content for .gz files."""
    return hashlib.md5(gzip.open(p).read() if p.suffix == ".gz" else p.read_bytes()).hexdigest()


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("root", help="folder laid out as EukaryOMA-figures")
ap.add_argument("--step")
a = ap.parse_args()
man = pd.read_csv(Path(__file__).resolve().parents[1] / "outputs" / "MANIFEST.tsv", sep="\t")
if a.step:
    man = man[man.step == a.step]
bad = 0
for r in man.itertuples():
    f = Path(a.root) / r.figures_path
    if not f.exists():
        print(f"missing  {r.step}  {r.figures_path}")
        bad += 1
    elif md5(f) != r.md5:
        print(f"differs  {r.step}  {r.figures_path}")
        bad += 1
print(f"{len(man) - bad} of {len(man)} files identical")
sys.exit(1 if bad else 0)
