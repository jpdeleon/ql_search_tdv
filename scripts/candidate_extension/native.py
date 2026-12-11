"""Audit candidate Quicklook products against the requested input and timing-adjusted trend."""

import argparse
import csv
import json
import math
from pathlib import Path
import shlex

import h5py
from PIL import Image

from tdvsurvey.runner import PERIOD_MATCH


def outcome(row, root):
    folder = root / row["signal"]
    result = dict(
        signal=row["signal"],
        screen_mission=row["mission"],
        expected_period_d=row["period_days"],
        timing_slope_min_yr=row["slope_min_yr"],
        eligible_for_vetting=False,
    )
    if not (folder / "exit.txt").exists():
        return dict(result, status="pending native run")
    result["exit_code"] = int((folder / "exit.txt").read_text())
    if result["exit_code"]:
        return dict(result, status="native process failed")
    cmd = shlex.split((folder / "command.txt").read_text())

    def option(name):
        return cmd[cmd.index(name) + 1]

    tic = int(option("--name").removeprefix("TIC"))
    expected_sectors = sorted(map(int, option("--sectors").split(",")))
    paths = list(folder.glob("*_tls.h5"))
    if len(paths) != 1:
        return dict(result, status="missing or ambiguous native HDF5")
    diag = paths[0].with_name(paths[0].name.removesuffix("_tls.h5") + "_tdv.png")
    result.update(
        tic=tic, hdf5=paths[0].name, tdv_png=diag.name if diag.exists() else ""
    )
    with h5py.File(paths[0]) as h:
        d = json.loads(h.attrs["_scalar_data"])
        result["fitted_sectors"] = ",".join(map(str, h.get("tdv_sectors", [])))
    period = float(d["period"])
    expected = float(row["period_days"])
    result.update(
        period_d=period,
        period_fractional_error=abs(period / expected - 1),
        period_matches=abs(period / expected - 1) <= PERIOD_MATCH,
        input_matches=(
            d["ticid"] == tic
            and (row["mission"] != "TESS" or tic == int(row["host_id"]))
            and d["exptime"] == int(option("--exptime"))
            and d["pipeline"].lower()
            == (option("--pipeline").lower() if "--pipeline" in cmd else "spoc")
            and d["flatten_method"] == option("--flatten-method")
            and sorted(d["sector"]) == expected_sectors
        ),
        db_dt_per_yr=d.get("tdv_db_dt"),
        db_dt_error_per_yr=d.get("tdv_db_dt_err"),
        ttv_detected_raw=d.get("ttv_detected_raw"),
        ttv_detected=d.get("ttv_detected"),
        ttv_low_snr=d.get("ttv_low_snr"),
        ttv_snr_median=d.get("ttv_snr_median"),
        ttv_robust_pvalue=d.get("ttv_pvalue_robust"),
        baseline_yr=d.get("tdv_baseline_yr"),
        delta_bic=d.get("tdv_delta_bic"),
        geometry_flag=d.get("tdv_candidate"),
        geometry_reason=d.get("tdv_reason"),
        flags=d.get("tdv_flags"),
    )
    slope = d.get("tdv_dt14_dt")
    error = d.get("tdv_dt14_dt_err")
    if (
        slope is not None
        and error is not None
        and math.isfinite(slope)
        and math.isfinite(error)
        and error > 0
    ):
        result.update(
            duration_min_yr=slope * 1440,
            error_min_yr=error * 1440,
            duration_sigma=abs(slope) / error,
            same_sign=slope * float(row["slope_min_yr"]) > 0,
        )
    if not diag.is_file():
        return dict(result, status="missing native TDV PNG")
    try:
        with Image.open(diag) as image:
            if image.format != "PNG":
                return dict(result, status="invalid native TDV PNG")
            image.verify()
    except (OSError, SyntaxError):
        return dict(result, status="invalid native TDV PNG")
    if not result["input_matches"] or not result["period_matches"]:
        status = "input or period mismatch"
    elif result.get("duration_sigma", 0) < 3 or not result.get("same_sign"):
        status = "native duration trend unconfirmed"
    else:
        result["eligible_for_vetting"] = True
        status = "native duration trend confirmed"
    return dict(result, status=status)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("timing_checks", type=Path)
    p.add_argument("native", type=Path)
    args = p.parse_args()
    with args.timing_checks.open() as f:
        rows = [
            outcome(r, args.native)
            for r in csv.DictReader(f)
            if r["mode"] == "adjusted" and r["survived"] == "True"
        ]
    with (args.native / "outcomes.csv").open("w", newline="") as f:
        fields = list(dict.fromkeys(k for row in rows for k in row)) or [
            "signal",
            "status",
        ]
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
