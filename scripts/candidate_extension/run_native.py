"""Run the native CLI on pinned candidate inputs and save each command and exit status."""

import argparse
import csv
from pathlib import Path
import os
import shlex
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("targets", type=Path)
    parser.add_argument("quicklook", type=Path)
    parser.add_argument(
        "--signal", action="append", help="Run only this pinned signal (repeatable)"
    )
    args = parser.parse_args()
    with args.targets.open() as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if r["status"] == "pinned"
            and (not args.signal or r["signal"] in args.signal)
        ]
    if args.signal and set(args.signal) != {r["signal"] for r in rows}:
        parser.error("Requested signal has no pinned inputs")
    for row in sorted(rows, key=lambda r: r["signal"] != "TOI-4505.01"):
        folder = args.targets.parent / row["signal"]
        if (folder / "exit.txt").is_file():
            continue
        folder.mkdir(exist_ok=True)
        period = float(row["period_days"])
        method = "notch" if int(row["exptime_s"]) == 120 else "gp"
        command = [
            "scripts/limits.sh",
            "1",
            str(args.quicklook),
            "run",
            "--name",
            "TIC" + row["tic"],
            "--sectors",
            row["sectors"],
            "--exptime",
            row["exptime_s"],
            "--pipeline",
            row["pipeline"].lower(),
            "--period-limits",
            str(0.95 * period),
            str(1.05 * period),
            "--tdv-mode",
            "planet",
            "--tdv-search",
            "--ttv-search",
            "--pg-method",
            "ls",
            "--flatten-method",
            method,
            "--cores",
            "1",
            "--save",
            "--verbose",
            "--outdir",
            str(folder),
        ]
        # Exclusive creation also prevents overwriting another live native run.
        with (folder / "command.txt").open("x") as f:
            f.write("MEMORY_PER_CPU_GB=20 " + shlex.join(command) + "\n")
        with (folder / "run.log").open("x") as log:
            result = subprocess.run(
                command,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=dict(os.environ, MEMORY_PER_CPU_GB="20"),
            )
        code = result.returncode if result.returncode >= 0 else 128 - result.returncode
        (folder / "exit.txt").write_text(f"{code}\n")


if __name__ == "__main__":
    main()
