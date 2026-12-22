"""Download the two public datasets used in this repo and verify their SHA-256.

Raw data is never committed. Files are written under $BATT_DATA (default ~/data/battery).

1. LG 18650HG2 Li-ion Battery Data (P. Kollmeyer, C. Vidal, M. Naguib, M. Skells;
   McMaster University), Mendeley Data, doi:10.17632/cp3473x7xv.3, licence CC BY 4.0.
   Only the files listed in data/manifest.json are fetched (about 48 MB of the 818 MB set).
2. Oxford Battery Degradation Dataset 1 (C. Birkl, University of Oxford), ORA,
   licence ODC Open Database License (ODbL) 1.0.

Usage:  python scripts/fetch_data.py [--only lg|oxford]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "manifest.json"
LG_API = "https://data.mendeley.com/public-api/datasets/cp3473x7xv"
UA = {"User-Agent": "battery-soc-soh-estimation-fetch/1.0"}


def data_dir() -> Path:
    return Path(os.environ.get("BATT_DATA", Path.home() / "data" / "battery"))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_json(url: str):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))


def download(url: str, dest: Path, expect: str | None) -> str:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and (expect is None or sha256(dest) == expect):
        print(f"ok (cached) {dest.name}")
        return sha256(dest)
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            break
        except Exception as e:  # network hiccup: retry
            print(f"retry {attempt + 1} for {dest.name}: {e}")
            time.sleep(5)
    else:
        raise SystemExit(f"download failed: {url}")
    got = sha256(tmp)
    if expect and got != expect:
        tmp.unlink()
        raise SystemExit(f"checksum mismatch for {dest.name}: {got} != {expect}")
    tmp.replace(dest)
    print(f"ok {dest.name} {got[:12]}")
    return got


def fetch_lg(man: dict) -> None:
    meta = get_json(LG_API)
    by_name = {f["filename"]: f for f in meta["files"]}
    for entry in man["lg_hg2"]["files"]:
        f = by_name[entry["filename"]]
        if f["content_details"]["sha256_hash"] != entry["sha256"]:
            raise SystemExit(f"Mendeley hash for {entry['filename']} differs from manifest")
        download(f["content_details"]["download_url"], data_dir() / "lg_hg2" / entry["local"],
                 entry["sha256"])


def fetch_oxford(man: dict) -> None:
    for entry in man["oxford"]["files"]:
        download(entry["url"], data_dir() / "oxford" / entry["local"], entry["sha256"])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["lg", "oxford"])
    a = ap.parse_args()
    man = json.loads(MANIFEST.read_text())
    if a.only in (None, "lg"):
        fetch_lg(man)
    if a.only in (None, "oxford"):
        fetch_oxford(man)
    print("data dir:", data_dir())


if __name__ == "__main__":
    main()
