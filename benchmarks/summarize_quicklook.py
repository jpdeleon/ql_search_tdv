"""Finalize a completed batch of native Quicklook target directories."""

import argparse
import csv
from datetime import datetime
import json
import math
from pathlib import Path
import re
import shlex

import h5py


def slope(data, key, scale):
    pair = [data.get(key), data.get(key + "_err")]
    if any(v is None or not math.isfinite(v) for v in pair):
        return ""
    return " ± ".join(f"{v * scale:.4g}" for v in pair)


def summarize(folder, clean):
    cmd = shlex.split((folder / "command.txt").read_text())
    tic = cmd[cmd.index("--name") + 1]
    log = (folder / "run.log").read_text()
    timestamps = re.findall(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\.\d+)", log, re.M)
    if not timestamps:
        raise ValueError(f"No timestamped run log in {folder}")
    start = datetime.fromisoformat(timestamps[0]).timestamp()
    saved = {Path(p.strip()).name for p in re.findall(r" - Saved: (.+)", log)}
    current = sorted(p for p in folder.iterdir() if p.name in saved and p.is_file())
    missing = saved - {p.name for p in current}
    removed = []
    for p in folder.iterdir():
        native = re.fullmatch(
            re.escape(tic)
            + r"_s[^_]+_(?:pdcsap|sap)_(?:sc|lc)(?:_tdv(?:_folds)?)?\.png|"
            + re.escape(tic)
            + r"_s[^_]+_(?:pdcsap|sap)_(?:sc|lc)_tls\.h5",
            p.name,
        )
        if (
            clean
            and native
            and not p.is_symlink()
            and p.is_file()
            and p.name not in saved
            and p.stat().st_mtime < start
        ):
            p.unlink()
            removed.append(p.name)
    h5 = [p for p in current if p.name.endswith("_tls.h5")]
    data = {}
    if len(h5) > 1:
        raise ValueError(f"Ambiguous HDF5 results in {folder}")
    if h5:
        with h5py.File(h5[0]) as store:
            data = json.loads(store.attrs["_scalar_data"])
    fit = re.findall(r"_log_tdv_results[^\n]*? - TDV search: (.+)", log)
    error = re.search(
        r"^\w+(?:Error|Exception): [^\n]*(?:\n(?![\n╭│]|\d{4}-)[^\n]+)*\s*\Z", log, re.M
    )
    result = data.get("tdv_reason") or (fit[-1] if fit else "")
    status = (
        "incomplete output"
        if missing
        else (
            "candidate"
            if data.get("tdv_candidate")
            else "TDV diagnostic"
            if any(p.name.endswith("_tdv.png") for p in current)
            else "no TDV diagnostic"
            if h5
            else "run failed or incomplete"
        )
    )
    row = dict(
        target=folder.name,
        method=cmd[cmd.index("--flatten-method") + 1],
        exptime_s=cmd[cmd.index("--exptime") + 1],
        status=status,
        result=result,
        duration_slope_min_yr=slope(data, "tdv_dt14_dt", 1440),
        impact_parameter_slope_per_yr=slope(data, "tdv_db_dt", 1),
        flags=data.get("tdv_flags", ""),
        error=" ".join(error[0].split()) if error else "",
        missing_products=", ".join(sorted(missing)),
    )
    text = [
        f"# {folder.name.replace('_', ' ')}",
        "",
        f"{row['method']} detrending, {row['exptime_s']} s exposures. Status: {status}.",
        "",
        fit[-1] if fit else result,
    ]
    for label, key in [
        ("Duration slope (min/yr)", "duration_slope_min_yr"),
        ("Impact-parameter slope (/yr)", "impact_parameter_slope_per_yr"),
        ("Flags", "flags"),
        ("Error", "error"),
        ("Missing products", "missing_products"),
    ]:
        if row[key]:
            text.append(f"{label}: {row[key]}")
    text += ["", *[f"- [{p.name}]({p.name})" for p in current], "- [Run log](run.log)"]
    (folder / "summary.md").write_text("\n".join(text) + "\n")
    return row, removed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    parser.add_argument("--clean-stale", action="store_true")
    args = parser.parse_args()
    folders = sorted(p.parent for p in args.batch.glob("*/command.txt"))
    if not folders:
        parser.error("no target directories containing command.txt")
    rows = []
    for folder in folders:
        row, removed = summarize(folder, args.clean_stale)
        rows.append(row)
        for name in removed:
            print("Removed", folder / name)
    with (args.batch / "results.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
