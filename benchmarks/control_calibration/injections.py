"""Paired upstream transit injections on out-of-transit mission photometry."""

import argparse
import csv
from pathlib import Path

import numpy as np
from quicklook.tdv import SectorSpan, search_tdv, transit_duration
from flatteners import reduce_window

from inputs import load
from tdvsurvey import engine
from timing import TARGETS

PERIOD, A_RS, RP, B = 4.0, 10.0, 0.09, 0.6


def windows(light, spec, others):
    """Choose up to three complete, off-transit windows in four spread-out segments."""
    epoch = np.floor(light.time[0])
    original = spec["ephemeris"]
    ephems = [
        (original["period"], original["epoch_bjd"], original["duration_d"]),
        *others,
    ]
    groups = []
    for seg in light.segments:
        chunks = []
        for cycle in range(
            int(np.ceil((seg.tmin + 0.36 - epoch) / PERIOD)),
            int(np.floor((seg.tmax - 0.36 - epoch) / PERIOD)) + 1,
        ):
            center = epoch + cycle * PERIOD
            if any(
                abs((center - t0 + p / 2) % p - p / 2) < 0.36 + dur
                for p, t0, dur in ephems
            ):
                continue
            idx = np.flatnonzero(abs(light.time - center) < 0.36)
            if len(idx) < 10 or np.ptp(light.time[idx]) < 0.68:
                continue
            cadence = np.median(np.diff(light.time[idx]))
            if np.max(np.diff(light.time[idx])) > 2.5 * cadence:
                continue
            chunks.append((cycle, idx))
            if len(chunks) == 3:
                break
        if len(chunks) >= 2:
            groups.append((seg, chunks))
    if len(groups) < 3:
        raise ValueError("too few usable off-transit segments")
    return epoch, [
        groups[i]
        for i in np.linspace(0, len(groups) - 1, min(4, len(groups)), dtype=int)
    ]


def run(name, job):
    spec = job["spec"]
    light = engine.read_light_set(job["files"])
    epoch, groups = windows(light, spec, job["others"])
    eph = engine.Ephemeris(PERIOD, epoch, float(transit_duration(PERIOD, A_RS, RP, B)))
    mid = np.array(
        [np.mean([epoch + c * PERIOD for c, _ in chunks]) for _, chunks in groups]
    )
    years = (mid - mid.mean()) / 365.25
    methods = ("biweight", "notch" if spec["exptime"] == 120 else "gp")
    for drift in (0.0, -0.04, 0.04):
        durations = 1440 * np.array(
            [transit_duration(PERIOD, A_RS, RP, B + drift * y) for y in years]
        )
        truth = np.polyfit(years, durations, 1)[0] if drift else 0.0
        reductions = {}
        for method in methods:
            times, fluxes, errors, spans, cycles = [], [], [], [], []
            for (seg, chunks), y in zip(groups, years):
                for c, idx in chunks:
                    t = light.time[idx]
                    cycles.append(c)
                    # A deterministic 10-minute TTV is present even in the duration null.
                    shift = 10 / 1440 * np.sin(2 * np.pi * c / 13)
                    model = engine.model_flux(
                        t, eph, A_RS, RP, B + drift * y, np.median(np.diff(t)), shift
                    )
                    flux = light.flux[idx] * model
                    flat, trend = reduce_window(t, flux, method)
                    times.extend(t)
                    fluxes.extend(flat)
                    errors.extend(light.error[idx] * model / np.abs(trend))
                spans.append(
                    SectorSpan(
                        seg.number,
                        light.time[chunks[0][1][0]],
                        light.time[chunks[-1][1][-1]],
                        seg.crowdsap,
                        seg.flfrcsap,
                    )
                )
            t, f, e = map(np.asarray, (times, fluxes, errors))
            reductions[method] = (f, e)
        valid = np.logical_and.reduce(
            [np.isfinite(t + f + e) & (e > 0) for f, e in reductions.values()]
        )
        for method, (f, e) in reductions.items():
            result = search_tdv(
                t[valid],
                f[valid],
                e[valid],
                spans,
                PERIOD,
                epoch,
                eph.duration_d,
                a_rs_prior=(A_RS, 0.3),
                seed=0,
            )
            measured = float(result.dt14_dt * 1440)
            err = float(result.dt14_dt_err * 1440)
            yield dict(
                host=name,
                segments=";".join(str(s.number) for s, _ in groups),
                cycles=";".join(map(str, cycles)),
                cadence_s=spec["exptime"],
                method=method,
                drift_b_yr=drift,
                true_min_yr=truth,
                measured_min_yr=measured,
                error_min_yr=err,
                bias_min_yr=measured - truth,
                n_points=valid.sum(),
                geometry_flag=result.is_candidate,
                reason=result.reason,
                strict_flag=bool(
                    result.is_candidate and err > 0 and abs(measured) >= 3 * err
                ),
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    jobs = load(args.cache)
    with args.output.open("w", newline="", buffering=1) as f:
        writer = None
        for name in TARGETS:
            for row in run(name, jobs[name]):
                if writer is None:
                    writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
