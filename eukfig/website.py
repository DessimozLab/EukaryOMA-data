"""Client of the EukaryOMA website API (https://eukaryoma.unil.ch) with a JSON cache: answers are kept by key, so reruns
need no network (offline=True uses the cache only). Used by pipeline/08_website_go_domains/check_website.py and pipeline/08_website_go_domains/stage_go_hogs.py."""
from __future__ import annotations

import concurrent.futures as cf
import gzip
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CACHE = REPO / "data" / "cache" / "eukaryoma_web" / "website_check.json.gz"
UA = "eukfig (DessimozLab)"


class Site:
    def __init__(self, base: str, offline: bool, cache: Path = CACHE):
        self.base, self.offline, self.cache = base.rstrip("/"), offline, Path(cache)
        self.c = json.load(gzip.open(self.cache, "rt")) if self.cache.exists() else {}

    def save(self):
        self.cache.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.cache.with_suffix(".part")
        with gzip.open(tmp, "wt") as fh:
            json.dump(self.c, fh)
        tmp.replace(self.cache)

    def _req(self, url, data=None, tries=5):
        for k in range(tries):
            try:
                req = urllib.request.Request(url, data=json.dumps(data).encode() if data is not None else None,
                                             headers={"User-Agent": UA, "Accept": "application/json",
                                                      "Content-Type": "application/json"})
                with urllib.request.urlopen(req, timeout=300) as r:
                    return json.loads(r.read().decode()), dict(r.headers)
            except urllib.error.HTTPError as exc:
                if exc.code in (400, 404):
                    return None, {}
                if k == tries - 1:
                    raise
            except (urllib.error.URLError, TimeoutError, ConnectionError, json.JSONDecodeError):
                if k == tries - 1:
                    raise
            time.sleep(3 * (k + 1))

    def get(self, path, key=None, data=None, with_total=False):
        key = key or path
        if key not in self.c and not self.offline:
            v, h = self._req(self.base + path, data)
            self.c[key] = {"v": v, "total": h.get("X-Total-Count")}
        e = self.c.get(key) or {}
        return (e.get("v"), int(e["total"]) if e.get("total") else None) if with_total else e.get("v")

    def all_pages(self, path, key, per_page=2000, keep=None):
        """every row of a paginated list (keep: the fields to cache)"""
        if key in self.c or self.offline:
            return self.c.get(key, [])
        rows, page = [], 1
        while True:
            sep = "&" if "?" in path else "?"
            v, h = self._req(f"{self.base}{path}{sep}per_page={per_page}&page={page}")
            v = v or []
            rows += [{k: r.get(k) for k in keep} for r in v] if keep else v
            total = int(h.get("X-Total-Count") or 0)
            if not v or len(rows) >= total:
                break
            page += 1
        self.c[key] = rows
        self.save()
        return rows

    def many(self, items, workers=6, what=""):
        """items: [(key, path)] fetched in parallel and cached raw under their key (failures are retried next time)."""
        todo = list({k: p for k, p in items if k not in self.c}.items())
        if todo and not self.offline:
            print(f"  {what}: {len(todo):,} requests", flush=True)

            def one(p):
                try:
                    return self._req(self.base + p)[0]
                except Exception as exc:  # noqa: BLE001
                    print(f"    {p}: {exc}", flush=True)
                    return ValueError
            with cf.ThreadPoolExecutor(workers) as ex:
                futs = {ex.submit(one, p): k for k, p in todo}
                for i, f in enumerate(cf.as_completed(futs), 1):
                    v = f.result()
                    if v is not ValueError:
                        self.c[futs[f]] = v
                    if i % 2000 == 0:
                        print(f"    {i:,}/{len(todo):,}", flush=True)
                        self.save()
            self.save()
        return {k: self.c.get(k) for k, _ in items}

    def bulk(self, ids, fields, workers=4):
        todo = [i for i in ids if f"p:{i}" not in self.c]
        if todo and not self.offline:
            chunks = [todo[i:i + 100] for i in range(0, len(todo), 100)]

            def one(ch):
                v, _ = self._req(self.base + "/api/protein/bulk_retrieve/", {"ids": ch})
                return ch, v or []
            with cf.ThreadPoolExecutor(workers) as ex:
                for n, (ch, res) in enumerate(ex.map(one, chunks), 1):
                    got = {x.get("query_id"): x.get("target") for x in res}
                    for i in ch:
                        t = got.get(i)
                        self.c[f"p:{i}"] = {k: t.get(k) for k in fields} if t else None
                    if n % 25 == 0:
                        print(f"    {n * 100:,}/{len(todo):,}", flush=True)
                        self.save()
            self.save()
        return {i: self.c.get(f"p:{i}") for i in ids}
