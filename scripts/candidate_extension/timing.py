"""Timing-aware fixed and adjusted folds on identical flux samples."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from quicklook.ttv_local import scan_offsets

from scripts import search_candidate_extension as screen
from tdvsurvey.engine import MIN_OFFSET_DELTA_CHI2, OFFSET_STEP_D


def timed_event(data, duration, period):
    time = data[:, 0] * duration
    # The original event extraction extends to +/-2.3 catalog durations.
    # Keep both fitted baseline wings inside that extraction.
    half = min(0.1, period / 4, 0.6 * duration)
    n = max(1, int(np.ceil(half / OFFSET_STEP_D)))
    grid = np.linspace(-half, half, 2 * n + 1)
    dchi, _ = scan_offsets(
        time, data[:, 1] + 1, [0.0], duration, float(data[0, 2]), grid
    )
    if not np.any(np.isfinite(dchi)):
        return None
    best = int(np.nanargmax(dchi))
    if best in (0, len(grid) - 1) or dchi[best] < MIN_OFFSET_DELTA_CHI2:
        return None
    shift = float(grid[best])
    return shift if np.count_nonzero(abs(time - shift) < duration / 2) >= 3 else None


def paired(job):
    name, mission, host, p, e, d, files, others, status = job
    if status != "queued":
        raise ValueError(f"{name}: {status}")
    parts = list(screen.seasons(screen.event_series(files, mission, p, e, d, others)))
    offsets = {}
    event_rows = []
    for season, group in enumerate(parts, 1):
        data = np.concatenate([s[3] for s in group])
        for c in np.unique(data[:, 3]):
            event = data[data[:, 3] == c]
            shift = timed_event(event, d, p)
            if shift is not None:
                offsets[int(c)] = shift
            event_rows.append(
                dict(
                    signal=name,
                    season=season,
                    cycle=int(c),
                    offset_min=None if shift is None else shift * 1440,
                )
            )
    fallback = np.median(list(offsets.values())) if offsets else 0.0
    fits = []
    omissions = []
    for mode in ("fixed", "adjusted"):
        groups = []
        count = 0
        for group in parts:
            new = []
            for start, end, cad, data in group:
                shifted = (
                    data[:, 0]
                    - np.array([offsets.get(int(c), fallback) for c in data[:, 3]]) / d
                )
                keep = (abs(data[:, 0]) < 1.15) & (abs(shifted) < 1.15)
                transformed = data[keep].copy()
                if mode == "adjusted":
                    transformed[:, 0] = shifted[keep]
                count += len(transformed)
                new.append((start, end, cad, transformed))
            groups.append(new)
        row, measurements = screen.screen_seasons(
            groups,
            d,
            dict(signal=name, mission=mission, host_id=host, period_days=p, mode=mode),
        )
        values = [(r["bjd"], r["t14_min"], r["error_min"]) for r in measurements]
        for i, m in enumerate(measurements):
            remaining = values[:i] + values[i + 1 :]
            trend = screen.trend(remaining) if len(remaining) >= 2 else (np.nan, np.nan)
            omissions.append(
                dict(
                    m,
                    mode=mode,
                    slope_without_season=trend[0],
                    slope_error_without_season=trend[1],
                )
            )
        row.update(
            common_cadences=count,
            total_events=len(event_rows),
            timed_events=len(offsets),
            seasons_with_times=len(
                {r["season"] for r in event_rows if r["offset_min"] is not None}
            ),
        )
        fits.append(row)
    assert fits[0]["common_cadences"] == fits[1]["common_cadences"]
    survived = bool(
        offsets
        and all(r.get("lead", False) for r in fits)
        and fits[0]["slope_min_yr"] * fits[1]["slope_min_yr"] > 0
    )
    for r in fits:
        r["survived"] = survived
    return fits, event_rows, omissions


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("leads", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--cache", type=Path, default=Path.home() / ".lightkurve/cache/mastDownload"
    )
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--inputs", type=Path, help="Replay the screening product manifest")
    args = p.parse_args()
    import os

    if not 1 <= args.workers <= min(30, len(os.sched_getaffinity(0))):
        p.error("workers exceed affinity")
    names = set(pd.read_csv(args.leads).signal)
    jobs = [j for j in screen.catalog(args.cache, args.inputs) if j[0] in names]
    if {j[0] for j in jobs} != names:
        raise ValueError("missing lead from catalog")
    rows = []
    events = []
    omissions = []
    with ProcessPoolExecutor(args.workers) as pool:
        for f, e, o in pool.map(paired, jobs):
            rows.extend(f)
            events.extend(e)
            omissions.extend(o)
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out / "timing_checks.csv", index=False)
    pd.DataFrame(omissions).to_csv(args.out / "timing_seasons.csv", index=False)
    pd.DataFrame(events).to_csv(args.out / "timing_offsets.csv", index=False)


if __name__ == "__main__":
    main()
