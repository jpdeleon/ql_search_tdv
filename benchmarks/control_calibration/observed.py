"""Compare flatteners on identical observed contact windows at the frozen ephemeris."""

import argparse
import csv
from pathlib import Path

import numpy as np
from quicklook.tdv import SectorSpan, search_tdv
from flatteners import reduce_window

from inputs import load
from tdvsurvey import engine
from timing import TARGETS


def run(job):
    spec = job["spec"]
    eph = engine.Ephemeris(**spec["ephemeris"])
    light = engine.read_light_set(job["files"])
    half = min(eph.period / 2, max(0.36, 2.5 * eph.duration_d))
    windows = []
    spans = []
    for seg in light.segments:
        cycles = range(
            int(np.ceil((seg.tmin + half - eph.epoch_bjd) / eph.period)),
            int(np.floor((seg.tmax - half - eph.epoch_bjd) / eph.period)) + 1,
        )
        available = []
        for cycle in cycles:
            center = eph.epoch_bjd + cycle * eph.period
            if any(
                abs((center - t0 + p / 2) % p - p / 2) < half + dur
                for p, t0, dur in job["others"]
            ):
                continue
            idx = np.flatnonzero(abs(light.time - center) < half)
            if len(idx) < 10 or np.ptp(light.time[idx]) < 1.9 * half:
                continue
            if np.max(np.diff(light.time[idx])) > 2.5 * np.median(
                np.diff(light.time[idx])
            ):
                continue
            available.append(idx)
        if available:
            chosen = [
                available[i]
                for i in np.linspace(
                    0, len(available) - 1, min(3, len(available)), dtype=int
                )
            ]
            windows.extend(chosen)
            spans.append(
                SectorSpan(
                    seg.number,
                    light.time[chosen[0][0]],
                    light.time[chosen[-1][-1]],
                    seg.crowdsap,
                    seg.flfrcsap,
                )
            )
    idx = np.concatenate(windows)
    reductions = {}
    for method in ("biweight", "notch" if spec["exptime"] == 120 else "gp"):
        flats, errs = [], []
        for win in windows:
            t = light.time[win] - light.time[win][0]
            f = light.flux[win]
            flat, trend = reduce_window(t, f, method)
            flats.extend(flat)
            errs.extend(light.error[win] / np.abs(trend))
        reductions[method] = (np.asarray(flats), np.asarray(errs))
    valid = np.logical_and.reduce(
        [np.isfinite(f + e) & (e > 0) for f, e in reductions.values()]
    )
    for method, (f, e) in reductions.items():
        fit = search_tdv(
            light.time[idx][valid],
            f[valid],
            e[valid],
            spans,
            eph.period,
            eph.epoch_bjd,
            eph.duration_d,
            a_rs_prior=spec["a_rs_prior"],
            seed=0,
        )
        yield dict(
            target=spec["name"],
            method=method,
            windows=len(windows),
            common_cadences=valid.sum(),
            slope_min_yr=fit.dt14_dt * 1440,
            error_min_yr=fit.dt14_dt_err * 1440,
            geometry_flag=fit.is_candidate,
            reason=fit.reason,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    jobs = load(args.cache)
    with args.output.open("w", newline="", buffering=1) as f:
        w = None
        for name in TARGETS:
            for row in run(jobs[name]):
                if w is None:
                    w = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                    w.writeheader()
                w.writerow(row)
