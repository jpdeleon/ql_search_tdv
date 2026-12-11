"""Score native CLI products against the frozen published-positive denominator."""

import argparse
import csv
import json
import math
import re
from pathlib import Path

import h5py

ROOT = Path(__file__).resolve().parents[2]
# Same relative-period tolerance as tdvsurvey.runner.period_check.
PERIOD_MATCH = 5e-4


def outcome(control, target, root):
    row = dict(
        target=control["signal"],
        expected_sign=control["sign_t14"],
        status="unsupported frozen mission/input",
    )
    if target is None:
        row["stage"] = "input coverage"
        row["status"] = (
            "incomplete frozen K2 ephemeris"
            if control["signal"] == "K2-146 c"
            else "frozen Kepler photometry outside native TESS CLI"
        )
        return row
    folder = root / target["target"].replace(" ", "_")
    if not (folder / "exit.txt").is_file():
        return dict(row, status="unfinished or unattempted")
    exit_code = int((folder / "exit.txt").read_text())
    row["exit"] = exit_code
    log = (folder / "run.log").read_text(errors="replace")
    calls = re.findall(r"quicklook[.\w]*:([a-zA-Z_][a-zA-Z_0-9]*):\d+ -", log)
    row["stage"] = calls[-1] if calls else "startup"
    paths = list(folder.glob("*_tls.h5"))
    if exit_code or len(paths) != 1:
        fits = re.findall(r"_log_tdv_results[^\n]*? - TDV search: (.+)", log)
        periods = re.findall(r"TTV search \(tls\):[^\n]*? P=([0-9.]+) d", log)
        if periods:
            row["logged_tls_period_d"] = float(periods[-1])
        if fits:
            return dict(
                row,
                status="fit logged; native bundle incomplete",
                logged_tdv_result=fits[-1],
            )
        return dict(row, status="failed or incomplete output; see run.log")
    with h5py.File(paths[0]) as h:
        d = json.loads(h.attrs["_scalar_data"])
        row["fitted_sectors"] = ",".join(map(str, h.get("tdv_sectors", [])))
    period = float(target["period_days"])
    sectors = sorted(int(s) for s in target["sectors"].split(","))
    row.update(
        tls_period_d=d["period"],
        period_matches=abs(d["period"] / period - 1) <= PERIOD_MATCH,
        input_matches=(
            d["ticid"] == int(target["tic"])
            and d["exptime"] == int(target["exptime_s"])
            and sorted(d["sector"]) == sectors
            and d["pipeline"] == "spoc"
            and d["flatten_method"] == "biweight"
        ),
        used_sectors=",".join(map(str, d["sector"])),
        geometry_flag=d["tdv_candidate"],
        fit_reason=d["tdv_reason"],
        flags=d["tdv_flags"],
    )
    raw_slope, raw_error = d.get("tdv_dt14_dt"), d.get("tdv_dt14_dt_err")
    slope = 1440 * raw_slope if raw_slope is not None else math.nan
    error = 1440 * raw_error if raw_error is not None else math.nan
    measured = math.isfinite(slope) and math.isfinite(error) and error > 0
    if measured:
        row.update(
            slope_min_yr=slope, error_min_yr=error, duration_sigma=abs(slope) / error
        )
    if not row["input_matches"] or not row["period_matches"]:
        return dict(row, status="input or period mismatch")
    if not measured:
        return dict(row, status="no measurable duration slope")
    diag = paths[0].name.removesuffix("_tls.h5") + "_tdv.png"
    if not (folder / diag).is_file():
        return dict(row, status="missing native TDV diagnostic")
    row["stage"] = "native bundle saved"
    if not row["geometry_flag"] or row["duration_sigma"] < 3:
        return dict(row, status="below joint cut")
    if not control["sign_t14"]:
        return dict(row, status="detected, reference sign unavailable")
    return dict(
        row,
        status="recovered" if slope * float(control["sign_t14"]) > 0 else "wrong sign",
    )


def write_audit(output):
    with Path(__file__).with_name("targets.csv").open() as f:
        targets = {r["target"]: r for r in csv.DictReader(f)}
    with (ROOT / "survey/controls/controls.csv").open() as f:
        rows = [
            outcome(c, targets.get(c["signal"]), output)
            for c in csv.DictReader(f)
            if c["in_tdv_denominator"].lower() == "true"
        ]
    with (output / "recovery.csv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    write_audit(parser.parse_args().output)
