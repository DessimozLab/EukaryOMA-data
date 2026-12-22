"""Small I/O helpers shared by the staging script and the figure scripts."""
from __future__ import annotations

import datetime as _dt
import gzip
import hashlib
import os
import shutil
from pathlib import Path

import pandas as pd

from .config import REPO, canonical_filt


def md5(path, chunk=1 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def stage_file(src, dest, link=False, gzip_it=False) -> dict:
    """Copy (or symlink) src to dest; returns a manifest row."""
    src, dest = Path(src).resolve(), Path(dest)
    if not src.exists():
        raise FileNotFoundError(src)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if gzip_it and not link:
        dest = dest.with_name(dest.name + ".gz")
    if dest.is_symlink() or dest.exists():
        dest.unlink()
    if link:
        os.symlink(src, dest)
    elif gzip_it:
        with open(src, "rb") as fi, gzip.open(dest, "wb", compresslevel=6) as fo:
            shutil.copyfileobj(fi, fo)
    else:
        shutil.copy2(src, dest)
    return manifest_row(src, dest, "link" if link else ("gzip" if gzip_it else "copy"))


def manifest_row(src, dest, mode) -> dict:
    src = Path(src).resolve()
    st = src.stat()
    return {
        "file": os.path.relpath(dest, REPO),
        "source": str(src),
        "bytes": st.st_size,
        "md5": md5(src),
        "source_mtime": _dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M"),
        "staged": _dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "mode": mode,
    }


def write_manifest(rows, path) -> None:
    path = Path(path)
    new = pd.DataFrame(rows)
    if path.exists() and len(new):
        old = pd.read_csv(path, sep="\t", dtype=str)
        old = old[~old["file"].isin(new["file"])]
        new = pd.concat([old, new.astype(str)], ignore_index=True)
    new.sort_values("file").to_csv(path, sep="\t", index=False)


def find_one(folder, pattern) -> Path:
    hits = sorted(Path(folder).glob(pattern))
    if len(hits) != 1:
        raise FileNotFoundError(f"expected exactly one {pattern} in {folder}, found {[h.name for h in hits]}")
    return hits[0]


def read_tsv(path, **kw) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", **kw)


def read_branch_stats(folder) -> pd.DataFrame:
    df = read_tsv(Path(folder) / "branch_stats.tsv", dtype={"tail_node": str, "head_node": str})
    return df


def available_filters(cfg, tag=None) -> list[str]:
    """Filters with a branch_stats.tsv in data/intermediate/<tag>/, in config order."""
    base = cfg.intermediate(tag=tag)
    have = {canonical_filt(p.parent.name) for p in base.glob("*/branch_stats.tsv")} if base.exists() else set()
    return [f for f in cfg.thresholds if f in have] + sorted(have - set(cfg.thresholds))
