"""Fetch only products in the frozen plan, verify FITS identity, then install atomically."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path
import time

from astropy.io import fits
import requests

from scripts.candidate_extension.archive import request


def fetch(row, cache):
    dest = cache / row["path"]
    if dest.is_file():
        return row["path"], "cached", dest.stat().st_size, ""
    dest.parent.mkdir(exist_ok=True, parents=True)
    part = dest.with_suffix(f".{os.getpid()}.part")
    try:
        for attempt in range(3):
            try:
                with request("GET", row["url"], stream=True) as r, part.open("wb") as f:
                    for chunk in r.iter_content(1024 * 1024):
                        f.write(chunk)
                break
            except requests.exceptions.ChunkedEncodingError:
                if attempt == 2:
                    raise
                time.sleep(2 ** (attempt + 1))
        tess = row["mission"] == "TESS"
        with fits.open(part, memmap=True) as hdus:
            h = hdus[0].header
            end = hdus[-1].fileinfo()
            if (
                int(h["TICID" if tess else "KEPLERID"]) != int(row["host"])
                or int(h["SECTOR" if tess else "QUARTER"]) != int(row["segment"])
                or "PDCSAP_FLUX" not in hdus[1].columns.names
                or end["datLoc"] + end["datSpan"] > part.stat().st_size
            ):
                raise ValueError("wrong target, segment, columns or truncated FITS")
        part.replace(dest)
        return row["path"], "downloaded", dest.stat().st_size, ""
    except (OSError, ValueError, KeyError, requests.RequestException) as exc:
        return row["path"], "failed", 0, str(exc)
    finally:
        part.unlink(missing_ok=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plan", type=Path)
    p.add_argument("log", type=Path)
    p.add_argument(
        "--cache", type=Path, default=Path.home() / ".lightkurve/cache/mastDownload"
    )
    p.add_argument(
        "--resume", action="store_true", help="Continue an existing download log"
    )
    args = p.parse_args()
    with args.plan.open() as f:
        tasks = {r["path"]: r for r in csv.DictReader(f)}
    resume = args.resume and args.log.exists()
    if resume:
        with args.log.open() as previous:
            for row in csv.DictReader(previous):
                if row["status"] == "failed" or (args.cache / row["path"]).is_file():
                    tasks.pop(row["path"], None)
    with (
        args.log.open("a" if resume else "x", newline="", buffering=1) as f,
        ThreadPoolExecutor(max_workers=4) as pool,
    ):
        w = csv.writer(f, lineterminator="\n")
        if not resume:
            w.writerow(["path", "status", "bytes", "detail"])
        for i, row in enumerate(
            pool.map(lambda r: fetch(r, args.cache), tasks.values()), 1
        ):
            w.writerow(row)
            if i % 250 == 0:
                print(f"{i}/{len(tasks)}", flush=True)


if __name__ == "__main__":
    main()
