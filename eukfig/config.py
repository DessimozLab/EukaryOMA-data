"""Configuration access.

All external paths are in config/paths.yaml, all figure parameters in config/figures.yaml.
Environment overrides: EUKFIG_PATHS (another paths file), EUKFIG_FIGURES (another figures
file), EUKFIG_TAG (another dataset tag, e.g. to plot an older release), EUKFIG_HOGS (the HOGs:
fastoma or reroot, default `hogs` of figures.yaml), EUKFIG_REROOT ("min_frac,min_species", e.g. "0.05,1":
other re-rooting parameters than `reroot` of figures.yaml, with their own data folder), EUKFIG_OUT
(folder that receives figure_sources/<topic>/panels/ and the assembled drafts instead of the repository, e.g. compare/<hogs>/).

HOGs: `fastoma` = the rootHOGs as FastOMA wrote them; `reroot` = every rootHOG first cut at its
supported level (pipeline/02_hogs_ancestral_genomes/orthoxml_reroot.py, parameters `reroot` of figures.yaml). The tables of
the two live in data/intermediate/<dataset_tag>/ and data/intermediate/<dataset_tag>.reroot/ (the kit's
default parameters 0.05 / 2; other parameters: <dataset_tag>.reroot_f<min_frac>_s<min_species>/, e.g.
.reroot_f0.05_s1): `Config.tag` is the dataset tag with that suffix.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
CONFIG_DIR = REPO / "config"
DATA_DIR = REPO / "data"
INTERMEDIATE_DIR = DATA_DIR / "intermediate"
CACHE_DIR = DATA_DIR / "cache"


def canonical_filt(value) -> str:
    """'unfiltered' or the threshold as written by FastOMA's filter ('0.3').
    Accepts 0.3, '0.3', 'filt03', 'filt_0.3', 'none', 'unfiltered'."""
    s = str(value).strip().lower()
    if s in ("", "none", "unfiltered", "raw", "nofilt", "0", "0.0"):
        return "unfiltered"
    m = re.fullmatch(r"filt_?0?(\d+)", s)
    if m:  # filt03 -> 0.3, filt025 -> 0.25
        return str(float("0." + m.group(1)))
    m = re.fullmatch(r"filt_?(0?\.\d+)", s)
    if m:
        s = m.group(1)
    return str(float(s))  # FastOMA writes str(float(thr)): 0.3, 0.25


def filt_label(filt: str) -> str:
    filt = canonical_filt(filt)
    return "unfiltered" if filt == "unfiltered" else f"completeness ≥ {filt}"


def filt_short(filt: str) -> str:
    filt = canonical_filt(filt)
    return "unfiltered" if filt == "unfiltered" else f"CS ≥ {filt}"


HOGS = ("fastoma", "reroot")
REROOT_DEFAULTS = {"min_frac": 0.05, "min_species": 2}   # the rule of root_balance.py (the analysis kit)


def _expand(value: str, tag: str, dataset_tag: str) -> str:
    value = str(value).replace("{tag}", tag).replace("{dataset_tag}", dataset_tag)
    return os.path.expandvars(os.path.expanduser(value))


def hogs_label(label: str) -> dict:
    """Environment for a set of figures: 'fastoma', 'reroot' (figures.yaml) or 'reroot_f<min_frac>_s<min_species>'."""
    if label in HOGS:
        return {"EUKFIG_HOGS": label}
    m = re.fullmatch(r"reroot_f([0-9.]+)_s([0-9]+)", label)
    if not m:
        raise ValueError(f"not a set of HOGs: {label!r} (fastoma, reroot or reroot_f<min_frac>_s<min_species>)")
    return {"EUKFIG_HOGS": "reroot", "EUKFIG_REROOT": f"{m.group(1)},{m.group(2)}"}


def hogs_suffix(hogs: str, reroot: dict | None = None) -> str:
    """'' for FastOMA's HOGs, '.reroot' for the default re-rooting, '.reroot_f0.1_s2' otherwise."""
    if hogs == "fastoma":
        return ""
    p = {**REROOT_DEFAULTS, **(reroot or {})}
    if p == REROOT_DEFAULTS:
        return ".reroot"
    return f".reroot_f{float(p['min_frac']):g}_s{int(p['min_species'])}"


class Config:
    def __init__(self, paths: dict, figures: dict):
        self.raw_paths = paths
        self.dataset_tag = os.environ.get("EUKFIG_TAG") or str(paths["dataset_tag"])
        self.fig = figures
        self.hogs = os.environ.get("EUKFIG_HOGS") or str(figures.get("hogs") or "fastoma")
        if self.hogs not in HOGS:
            raise ValueError(f"hogs must be one of {HOGS}, not {self.hogs!r} (figures.yaml `hogs` / EUKFIG_HOGS)")
        self.reroot = {**REROOT_DEFAULTS, **(figures.get("reroot") or {})}
        if os.environ.get("EUKFIG_REROOT"):
            frac, n = os.environ["EUKFIG_REROOT"].split(",")
            self.reroot = {"min_frac": float(frac), "min_species": int(n)}
        # data/intermediate/<tag>/ and the {tag} of paths.yaml: the dataset and the HOGs
        self.tag = self.dataset_tag + hogs_suffix(self.hogs, self.reroot)
        self.laptop = {k: _expand(v, self.tag, self.dataset_tag) for k, v in (paths.get("laptop") or {}).items() if v is not None}
        self.cluster = {k: _expand(v, self.tag, self.dataset_tag) for k, v in (paths.get("cluster") or {}).items() if v is not None}

    # -- paths -------------------------------------------------------------------
    def path(self, key: str, required: bool = True) -> Path | None:
        """Laptop path from paths.yaml; relative paths are relative to the repository."""
        if key not in self.laptop:
            if required:
                raise KeyError(f"config/paths.yaml: laptop.{key} is not set")
            return None
        p = Path(self.laptop[key])
        return p if p.is_absolute() else REPO / p

    def intermediate(self, filt: str | None = None, tag: str | None = None) -> Path:
        base = INTERMEDIATE_DIR / (tag or self.tag)
        return base if filt is None else base / canonical_filt(filt)

    def run_file(self, name: str) -> Path:
        """A per-run table that does not depend on the HOGs (run_species.txt, node_names.tsv,
        species_tree_checked.nwk): from the folder of these HOGs, else from the dataset's."""
        own = self.intermediate() / name
        return own if own.exists() else self.intermediate(tag=self.dataset_tag) / name

    def hogs_orthoxml(self) -> Path:
        """Cluster: the orthoXML the extraction reads. FastOMA's, or the re-rooted copy that
        pipeline/02_hogs_ancestral_genomes/run_reroot.sbatch writes into cluster.work_dir."""
        original = Path(self.cluster["fastoma_out_folder"]) / "FastOMA_HOGs.orthoxml"
        if self.hogs == "fastoma":
            return original
        work = self.cluster.get("work_dir")
        if not work:
            raise KeyError("config/paths.yaml: cluster.work_dir is needed for the re-rooted orthoXML")
        return Path(work) / f"FastOMA_HOGs{hogs_suffix(self.hogs, self.reroot)}.orthoxml"

    def cluster_results(self, filt: str | None = None) -> Path:
        """Where the cluster scripts write their tables: cluster.results_dir (outside the clone, so
        `git pull` on the cluster never meets untracked copies of committed tables), else
        data/intermediate/<tag>/ of the repository."""
        res = self.cluster.get("results_dir")
        base = Path(res) if res else self.intermediate()
        return base if filt is None else base / canonical_filt(filt)

    @property
    def thresholds(self) -> list[str]:
        return [canonical_filt(x) for x in self.fig.get("thresholds", ["unfiltered"])]

    def node_label(self, name: str) -> str | None:
        return (self.fig.get("node_labels") or {}).get(str(name))


def out_dir(fig: str) -> Path:
    """Where a figure script writes panels/ and its assembled draft: <EUKFIG_OUT or repo>/figure_sources/<topic>."""
    return Path(os.environ.get("EUKFIG_OUT") or REPO) / fig


def load(paths_file: str | os.PathLike | None = None, figures_file: str | os.PathLike | None = None) -> Config:
    paths_file = Path(paths_file or os.environ.get("EUKFIG_PATHS") or CONFIG_DIR / "paths.yaml")
    figures_file = Path(figures_file or os.environ.get("EUKFIG_FIGURES") or CONFIG_DIR / "figures.yaml")
    with open(paths_file) as fh:
        paths = yaml.safe_load(fh)
    with open(figures_file) as fh:
        figures = yaml.safe_load(fh)
    return Config(paths, figures)
