#!/usr/bin/env python
"""Collect 'Precession search:' result lines from *.log into a CSV.

Usage: python summarize.py [--dir .] [--out precession_results.csv]
"""
import argparse
import re
from pathlib import Path

import pandas as pd

LINE = re.compile(
    r"Precession search: (?P<n_sectors>\d+) sector\(s\) fitted over (?P<baseline_yr>[\d.]+) yr, "
    r"db/dt=(?P<dbdt>[-\d.eE+]+)±(?P<dbdt_err>[-\d.eE+]+)/yr \((?P<sigma>[-\d.]+) sigma, "
    r"dBIC=(?P<dbic>[-\d.]+)\) -> (?P<verdict>CANDIDATE|no significant trend|[^\[]*?)\s*"
    r"(?:\(.*?\))?\s*(?:\[flags: (?P<flags>[^\]]*)\])?\s*$"
)


def parse_log(path):
    for text in reversed(path.read_text(errors="replace").splitlines()):
        m = LINE.search(text)
        if m:
            return m.groupdict()
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", type=Path, default=Path("."))
    ap.add_argument("--out", type=Path, default=Path("precession_results.csv"))
    args = ap.parse_args(argv)

    rows = []
    for log in sorted(args.dir.glob("*.log")):
        res = parse_log(log)
        rows.append({"TOI": log.stem, **(res or {"verdict": "no result"})})
    df = pd.DataFrame(rows)
    for col in ("n_sectors", "baseline_yr", "dbdt", "dbdt_err", "sigma", "dbic"):
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    df["is_candidate"] = df["verdict"].eq("CANDIDATE")
    df = df.sort_values(["is_candidate", "sigma"], ascending=False)
    df.to_csv(args.out, index=False)
    print(df["verdict"].value_counts().to_string())
    print(f"Saved: {args.out} ({len(df)} targets)")


if __name__ == "__main__":
    main()
