"""Replay pinned TESS controls sequentially with the installed Quicklook CLI."""

import argparse
import csv
from pathlib import Path
import shlex
import hashlib
import sys

from audit import write_audit
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("quicklook", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--verify-cache",
        type=Path,
        help="verify the frozen FITS products under this mastDownload directory before running",
    )
    args = parser.parse_args()
    if args.verify_cache is not None:
        with Path(__file__).with_name("products.csv").open() as f:
            for product in csv.DictReader(f):
                path = args.verify_cache / product["cache_path"]
                digest = hashlib.sha256()
                with path.open("rb") as src:
                    for chunk in iter(lambda: src.read(1048576), b""):
                        digest.update(chunk)
                if digest.hexdigest() != product["sha256"]:
                    raise ValueError(f"Product checksum mismatch: {path}")
    args.output.mkdir(parents=True, exist_ok=False)
    with Path(__file__).with_name("targets.csv").open() as f:
        targets = list(csv.DictReader(f))
    for row in targets:
        dest = args.output / row["target"].replace(" ", "_")
        dest.mkdir(parents=True, exist_ok=False)
        period = float(row["period_days"])
        command = [
            str(args.quicklook.resolve()),
            "run",
            "--name",
            "TIC" + row["tic"],
            "--sectors",
            row["sectors"],
            "--exptime",
            row["exptime_s"],
            "--period-limits",
            str(period * 0.95),
            str(period * 1.05),
            "--tdv-mode",
            "planet",
            "--tdv-search",
            "--flatten-method",
            "biweight",
            "--cores",
            "1",
            "--save",
            "--verbose",
            "--outdir",
            str(dest),
        ]
        if row["timing"] == "yes":
            command.append("--ttv-search")
        (dest / "command.txt").write_text(shlex.join(command) + "\n")
        # Keep the supervisor outside the fit's memory-limited scope so it can
        # record a failed child and continue finalizing the batch.
        limits = Path(__file__).resolve().parents[2] / "scripts/limits.sh"
        with (dest / "run.log").open("w") as log:
            result = subprocess.run(
                [str(limits), "1", *command], stdout=log, stderr=subprocess.STDOUT
            )
        code = result.returncode if result.returncode >= 0 else 128 - result.returncode
        (dest / "exit.txt").write_text(f"{code}\n")
    write_audit(args.output)
    summarize = Path(__file__).resolve().parents[1] / "summarize_quicklook.py"
    subprocess.run(
        [sys.executable, str(summarize), str(args.output), "--clean-stale"], check=True
    )


if __name__ == "__main__":
    main()
