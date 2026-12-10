#!/usr/bin/env python
"""Select confirmed transiting planets (NASA Exoplanet Archive) for the precession search.

Same cuts as get_targets.py (TOI list), minus the TFOPWG disposition (all are confirmed):
  Rp > 8 Re, P <= 10 d, Teff > 6500 K, TESS mag < 13, TESS sector span >= ~1 yr.
The archive has no TESS sector list, so the span comes from TOIs.csv matched on TIC ID.
Planets with no TOI match are kept (coverage unknown); planets whose matched sectors span
less than a year are dropped.

Writes targets.csv: tic_id, pl_name, period_days.
Usage: python get_targets_nexsci.py [--nexsci-csv PATH] [--toi-csv PATH] [--out targets.csv]
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "precession"))
from get_targets import MAX_PERIOD_D, MAX_TMAG, MIN_RADIUS_RE, MIN_SECTOR_SPAN, MIN_TEFF_K, sector_span  # noqa: E402

DATA = Path("~/github/research/project/wakai/data").expanduser()


def select(nexsci, toi):
    s = nexsci[
        (nexsci["tran_flag"] == 1)
        & (nexsci["pl_rade"] > MIN_RADIUS_RE)
        & (nexsci["pl_orbper"] <= MAX_PERIOD_D)
        & (nexsci["st_teff"] > MIN_TEFF_K)
        & (nexsci["sy_tmag"] < MAX_TMAG)
    ].copy()
    s["tic"] = s["tic_id"].astype(str).str.extract(r"(\d+)")[0].astype(float)
    s = s.dropna(subset=["tic"])
    sectors = toi[["TIC ID", "Sectors"]].drop_duplicates("TIC ID").rename(columns={"TIC ID": "tic"})
    s = s.merge(sectors, on="tic", how="left")
    known_short = s["Sectors"].notna() & (s["Sectors"].map(sector_span) < MIN_SECTOR_SPAN)
    return s[~known_short]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--nexsci-csv", type=Path, default=DATA / "nexsci_pscomppars.csv")
    ap.add_argument("--toi-csv", type=Path, default=DATA / "TOIs.csv")
    ap.add_argument("--out", type=Path, default=Path("targets.csv"))
    args = ap.parse_args(argv)
    for f in (args.nexsci_csv, args.toi_csv):
        if not f.is_file():
            sys.exit(f"Not found: {f}")
    sel = select(pd.read_csv(args.nexsci_csv, low_memory=False, comment="#"), pd.read_csv(args.toi_csv))
    out = sel.assign(tic=sel["tic"].astype(int))[["tic", "pl_name", "pl_orbper"]].drop_duplicates("tic")
    out.to_csv(args.out, index=False, header=False)
    print(out.to_string(index=False))
    print(f"\n{len(out)} targets. Saved: {args.out}")


if __name__ == "__main__":
    main()
