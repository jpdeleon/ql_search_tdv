"""Replay the issue 13 trapezoid, changing only the transit phases after extraction."""

import argparse
import csv
from pathlib import Path
from astropy.io import fits
import numpy as np
from scipy.optimize import least_squares
from inputs import load
from tdvsurvey import engine

YEAR = 365.25


# The four functions below are the frozen issue 13 event extraction and estimator.
def event_series(files, mission, period, epoch, dur, others):
    segments = []
    for path in files:
        with fits.open(path, memmap=False) as hdus:
            data = hdus[1].data
            qkey = "QUALITY" if mission == "TESS" else "SAP_QUALITY"
            t = (
                np.array(data["TIME"], float)
                + hdus[1].header["BJDREFI"]
                + hdus[1].header.get("BJDREFF", 0)
            )
            y = np.array(data["PDCSAP_FLUX"], float)
            keep = (data[qkey] == 0) & np.isfinite(t + y) & (y > 0)
            cadence = hdus[1].header["TIMEDEL"]
        t, y = t[keep], y[keep]
        if len(t) < 20:
            continue
        for p, e, d in others:
            if np.isfinite(p + e + d) and p > 0 and d > 0:
                keep = abs((t - e + p / 2) % p - p / 2) > 0.65 * d
                t, y = t[keep], y[keep]
        if len(t) < 20:
            continue
        cycle = np.rint((t - epoch) / period).astype(int)
        phase = (t - epoch - cycle * period) / dur
        keep = abs(phase) < 2.3
        series = []
        for idx in np.split(
            np.flatnonzero(keep), np.flatnonzero(np.diff(cycle[keep])) + 1
        ):
            x, f = phase[idx], y[idx]
            if sum(x < -0.85) < 3 or sum(x > 0.85) < 3 or sum(abs(x) < 0.6) < 3:
                continue
            # Fit a local line from the two baseline wings for each transit.
            a = x < -0.85
            b = x > 0.85
            level = np.interp(
                x,
                [np.median(x[a]), np.median(x[b])],
                [np.median(f[a]), np.median(f[b])],
            )
            f = f / level - 1
            noise = max(1e-7, 1.4826 * np.median(abs(f[a | b] - np.median(f[a | b]))))
            series.append(np.column_stack((x, f, np.full(len(x), noise), cycle[idx])))
        if series:
            segments.append((t.min(), t.max(), cadence, np.concatenate(series)))
    return sorted(segments, key=lambda s: s[0])


def seasons(segments):
    groups = []
    for s in segments:
        if not groups or s[0] - groups[-1][-1][1] > YEAR / 2:
            groups.append([])
        groups[-1].append(s)
    for group in groups:
        start, end = group[0][0], group[-1][1]
        n = max(1, round((end - start) / YEAR))
        for k in range(n):
            parts = [
                s
                for s in group
                if min(n - 1, int(n * ((s[0] + s[1]) / 2 - start) / (end - start))) == k
            ]
            if parts:
                yield parts


def measure(data, dur, cad, parity=None):
    x, y, noise, cycle = data.T
    select = abs(x) < 1.15
    if parity is not None:
        select &= cycle.astype(int) % 2 == parity
    x, y, noise, cycle = (a[select] for a in (x, y, noise, cycle))
    if len(set(cycle)) < 2 or len(x) < 30:
        return None
    # Phase bins keep the fit small. Empirical errors include within-bin scatter.
    bins = np.floor((x + 1.15) / 0.035).astype(int)
    groups = np.split(np.argsort(bins), np.flatnonzero(np.diff(np.sort(bins))) + 1)
    points = []
    for g in groups:
        med = np.median(y[g])
        scatter = 1.4826 * np.median(abs(y[g] - med))
        use = g[abs(y[g] - med) < 5 * max(scatter, np.median(noise[g]))]
        if len(use):
            points.append(
                (
                    np.mean(x[use]),
                    np.mean(y[use]),
                    max(np.median(noise[use]), scatter) / np.sqrt(len(use)),
                )
            )
    if len(points) < 16:
        return None
    x, y, err = np.array(points).T
    # Average the trapezoid over the exposure. Times are in catalog-duration units.
    grid = x[:, None] + np.linspace(-0.45, 0.45, 10) * cad / dur

    def residual(p):
        width, center, depth, ingress, base = p
        shape = np.clip(
            (width / 2 - abs(grid - center)) / (width * ingress), 0, 1
        ).mean(axis=1)
        return (base - depth * shape - y) / err

    depth = max(0.00001, -np.median(y[abs(x) < 0.3])) if any(abs(x) < 0.3) else 0.001
    fit = least_squares(
        residual,
        [1, 0, min(depth, 0.30), 0.16, 0],
        bounds=([0.4, -0.4, 0, 0.04, -0.1], [1.65, 0.4, 0.45, 0.48, 0.1]),
        x_scale="jac",
    )
    if not fit.success or np.linalg.matrix_rank(fit.jac) < 5:
        return None
    cov = np.linalg.pinv(fit.jac.T @ fit.jac) * max(
        1, np.sum(fit.fun**2) / (len(x) - 5)
    )
    width, center, depth, ingress, _ = fit.x
    sw, _, sd, _, _ = np.sqrt(np.maximum(0, np.diag(cov)))
    if not (
        0.41 < width < 1.64
        and abs(center) < 0.39
        and 0 < sw < width / 3
        and sd > 0
        and depth / sd >= 5
    ):
        return None
    return width * dur * 1440, sw * dur * 1440, depth


def trend(rows):
    t, y, err = np.array(rows).T
    x = (t - t.mean()) / YEAR
    A = np.column_stack((np.ones(len(t)), x)) / err[:, None]
    p = np.linalg.lstsq(A, y / err, rcond=None)[0]
    se = (
        np.sqrt(
            np.linalg.inv(A.T @ A)[1, 1]
            * max(1, np.sum((A @ p - y / err) ** 2) / (len(t) - 2))
        )
        if len(t) > 2
        else np.sqrt(np.linalg.inv(A.T @ A)[1, 1])
    )
    return p[1], se


def run(cache):
    job = load(cache)["Kepler-46 b"]
    spec = job["spec"]
    eph = engine.Ephemeris(**spec["ephemeris"])
    offsets = engine.timing_offsets(
        engine.read_light_set(job["files"]), eph, spec["max_timing_offset_d"]
    )
    fallback = np.median(list(offsets.values()))
    groups = list(
        seasons(
            event_series(
                job["files"],
                spec["mission"],
                eph.period,
                eph.epoch_bjd,
                eph.duration_d,
                job["others"],
            )
        )
    )
    for mode in ("fixed", "adjusted"):
        measured = [[], [], []]
        for i, group in enumerate(groups):
            t = np.mean([(s[0] + s[1]) / 2 for s in group])
            cadence = np.median([s[2] for s in group])
            data = np.concatenate([s[3] for s in group])
            if mode == "adjusted":
                data[:, 0] -= (
                    np.array([offsets.get(int(c), fallback) for c in data[:, 3]])
                    / eph.duration_d
                )
            for j, parity in enumerate((None, 0, 1)):
                m = measure(data, eph.duration_d, cadence, parity)
                if m:
                    measured[j].append((i, t, *m[:2]))
        for label, rows in zip(("all", "even", "odd"), measured):
            for omit in [None, *range(len(groups))] if label == "all" else [None]:
                used = [r[1:] for r in rows if r[0] != omit]
                slope, err = trend(used) if len(used) >= 3 else (np.nan, np.nan)
                yield dict(
                    timing=mode,
                    parity=label,
                    omitted_season=omit,
                    n_seasons=len(used),
                    slope_min_yr=slope,
                    error_min_yr=err,
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    rows = list(run(args.cache))
    with args.output.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
