"""Pin native TESS inputs from the exact FITS manifest used for the candidate screen."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expanded", type=Path)
    args = parser.parse_args()
    import gzip

    sectors = defaultdict(set)
    with gzip.open(args.expanded / "inputs.csv.gz", "rt") as f:
        for product in csv.DictReader(f):
            path = Path(product["path"])
            if path.parts[0] == "TESS":
                _, sector, tic, *_ = path.parent.name.split("-")
                sectors[int(tic)].add(int(sector[1:]))
    with (args.expanded / "timing_checks.csv").open() as f:
        leads = [
            r
            for r in csv.DictReader(f)
            if r["mode"] == "adjusted" and r["survived"] == "True"
        ]
    output = args.expanded / "native"
    output.mkdir(exist_ok=True)
    with (output / "targets.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "signal",
                "screen_mission",
                "host_id",
                "period_days",
                "tic",
                "pipeline",
                "exptime_s",
                "sectors",
                "status",
            ]
        )
        for row in leads:
            if row["mission"] != "TESS":
                raise ValueError(
                    f"{row['signal']} needs a KIC-to-TIC crossmatch before native TESS validation"
                )
            tic = int(row["host_id"])
            if not sectors[tic]:
                raise ValueError(
                    f"No TESS sectors in the screen manifest for TIC {tic}"
                )
            w.writerow(
                [
                    row["signal"],
                    row["mission"],
                    tic,
                    row["period_days"],
                    tic,
                    "SPOC",
                    120,
                    ",".join(map(str, sorted(sectors[tic]))),
                    "pinned",
                ]
            )


if __name__ == "__main__":
    main()
