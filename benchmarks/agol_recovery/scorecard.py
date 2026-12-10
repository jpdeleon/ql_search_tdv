"""Export the frozen issue 13 backend results without refitting or changing cuts."""

import argparse
import csv
import json
import math
from pathlib import Path


def finite(x):
    return x is not None and math.isfinite(x)


def agreement(value, expected):
    if expected not in (-1, 1) or not finite(value):
        return None
    return value * expected > 0


def summarize(job, saved):
    q = saved.get("ql") or {}
    s = saved.get("seasonal") or {}
    slope = q.get("dt14_dt_min_yr")
    expected = job["expected"]
    parity = ""
    if s.get("status") == "screened":
        if not all(finite(s.get(k)) for k in ("even_slope", "odd_slope")):
            parity = "unavailable"
        else:
            parity = "agrees" if s["split_same_sign"] else "disagrees"
    return dict(
        target=job["name"],
        published_positive=job["denom"],
        expected_sign=expected,
        input_status=saved["input_status"],
        backend_score=saved.get("score"),
        measured=finite(slope),
        slope_min_yr=slope,
        error_min_yr=q.get("dt14_dt_err_min_yr"),
        duration_sigma=q.get("duration_sigma"),
        geometry_flag=q.get("is_candidate"),
        sign_agrees=agreement(slope, expected),
        flags=";".join(q.get("flags") or []),
        fit_reason=q.get("reason") or saved.get("ql_error"),
        seasonal_status=s.get("status") or saved["input_status"],
        measured_seasons=s.get("seasons"),
        seasonal_slope=s.get("slope_min_yr"),
        seasonal_error=s.get("slope_error"),
        seasonal_parity=parity,
        seasonal_leave_one_agrees=s.get("drop_season_same_sign"),
        seasonal_pass=s.get("lead"),
        seasonal_sign_agrees=agreement(s.get("slope_min_yr"), expected),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    jobs = json.loads((args.records / "jobs.json").read_text())
    rows = [
        summarize(job, json.loads((args.records / (name + ".json")).read_text()))
        for name, job in jobs.items()
    ]
    with args.output.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
