"""Cache-only, exploratory multi-season duration screen for frozen KOIs and TOIs."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "survey/candidate_extension"
SURVEY = ROOT / "survey"
YEAR = 365.25


def cached_products(cache, manifest=None):
    """Index mission light curves once, optionally replaying an exact file list."""
    hosts = defaultdict(list)
    if manifest is None:
        paths = (
            p
            for pattern in (
                "Kepler/kplr*_lc_*/*_llc.fits",
                "TESS/tess*-s*-*-*-s/*_lc.fits",
            )
            for p in cache.glob(pattern)
        )
    else:
        paths = (cache / rel for rel in pd.read_csv(manifest).path)
    for path in paths:
        directory = path.parent.name
        mission = path.parent.parent.name
        host = (
            int(directory[4:13])
            if mission == "Kepler"
            else int(directory.split("-")[2])
        )
        hosts[mission, host].append(path)
    return hosts


def catalog(cache, manifest=None, save_manifest=None):
    hosts = cached_products(cache, manifest)
    kois = pd.read_csv(SURVEY / "sample/koi_candidates.csv")
    tois = pd.read_csv(SURVEY / "sample/toi_candidates.csv")
    controls = pd.read_csv(SURVEY / "controls/controls.csv")
    known = pd.read_csv(SURVEY / "sample/confirmed.csv").merge(
        pd.read_csv(SURVEY / "controls/identifiers.csv")[["pl_name", "kic", "tic"]],
        on="pl_name",
        how="left",
    )
    known_periods = defaultdict(list)
    for mission, key in [("TESS", "tic"), ("Kepler", "kic")]:
        for row in known.dropna(subset=[key, "pl_orbper"]).itertuples():
            known_periods[mission, int(getattr(row, key))].append(
                (row.pl_orbper, row.pl_tranmid, row.pl_trandur / 24)
            )
        for row in controls.dropna(subset=[key, "period"]).itertuples():
            known_periods[mission, int(getattr(row, key))].append(
                (row.period, row.epoch_bjd, row.duration_d)
            )
    gallery = pd.read_csv(SURVEY / "sample/gallery_hot_star.csv")
    for g in gallery.itertuples():
        known_periods["TESS", int(g.tic_id)].append((g.period_days, np.nan, np.nan))
    if save_manifest:
        wanted = {("Kepler", h) for h in kois.kepid} | {("TESS", h) for h in tois.tid}
        paths = sorted(
            str(path.relative_to(cache)) for key in wanted for path in hosts[key]
        )
        pd.DataFrame({"path": paths}).to_csv(
            save_manifest, index=False, compression={"method": "gzip", "mtime": 0}
        )
    jobs = []
    names = set(controls.signal) | set(gallery.pl_name)
    # Agol includes an unmatched TOI designation without a planet ephemeris.
    # Hold candidates on that host until the control identity can be resolved.
    unresolved_toi = set(
        controls.loc[controls.status.eq("unmatched"), "signal"]
        .str.extract(r"^(TOI-\d+)(?: [b-z])?$", expand=False)
        .dropna()
    )
    for frame, mission in [(kois, "Kepler"), (tois, "TESS")]:
        for r in frame.itertuples():
            if mission == "Kepler":
                label = f"KOI-{r.kepoi_name[1:].lstrip('0')}"
                host, period, epoch, dur = (
                    r.kepid,
                    r.koi_period,
                    r.koi_time0bk + 2454833,
                    r.koi_duration / 24,
                )
            else:
                label = f"TOI-{r.toi:.2f}"
                host, period, epoch, dur = (
                    r.tid,
                    r.pl_orbper,
                    r.pl_tranmid,
                    r.pl_trandurh / 24,
                )
            files = []
            others = known_periods[mission, host]
            near = (abs(known.dec - r.dec) < 4 / 3600) & (
                np.hypot(
                    (known.ra - r.ra) * np.cos(np.deg2rad(r.dec)), known.dec - r.dec
                )
                < 4 / 3600
            )
            periods = [p for p, _, _ in others] + list(
                known.loc[near, "pl_orbper"].dropna()
            )
            if (
                label in names
                or label.partition(".")[0] in unresolved_toi
                or any(
                    abs(period / p - factor) < 0.002 * factor
                    for p in periods
                    for factor in (0.5, 1, 2)
                )
            ):
                status = "known_or_alias"
            elif not np.isfinite(period + epoch + dur) or not 0 < dur < period / 5:
                status = "invalid_or_high_duty_ephemeris"
            else:
                files = hosts[mission, host]
                status = "queued" if len(files) >= 3 else "insufficient_cached_segments"
            jobs.append(
                (
                    label,
                    mission,
                    host,
                    period,
                    epoch,
                    dur,
                    sorted(files),
                    others,
                    status,
                )
            )
    return jobs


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


def search(job):
    label, mission, host, p, e, d, files, others, status = job
    row = dict(
        signal=label, mission=mission, host_id=host, period_days=p, status=status
    )
    if status != "queued":
        return row, []
    measurements = []
    try:
        parts = list(seasons(event_series(files, mission, p, e, d, others)))
        return screen_seasons(parts, d, row)
    except (ValueError, OSError, KeyError, np.linalg.LinAlgError) as exc:
        return dict(row, status="error", detail=str(exc)), measurements


def screen_seasons(parts, d, row):
    label = row["signal"]
    measurements = []
    if len(parts) < 3:
        return dict(row, status="under_three_seasons"), []
    splits = [[], []]
    for group in parts:
        t = np.mean([(s[0] + s[1]) / 2 for s in group])
        data = np.concatenate([s[3] for s in group])
        cad = np.median([s[2] for s in group])
        m = measure(data, d, cad)
        if m is None:
            continue
        measurements.append(
            dict(
                signal=label,
                bjd=t,
                t14_min=m[0],
                error_min=m[1],
                depth=m[2],
                n_transits=len(set(data[:, 3])),
            )
        )
        for parity in (0, 1):
            v = measure(data, d, cad, parity)
            if v:
                splits[parity].append((t, *v[:2]))
    values = [(r["bjd"], r["t14_min"], r["error_min"]) for r in measurements]
    if len(values) < 3:
        return dict(row, status="under_three_measured_seasons"), measurements
    slope, err = trend(values)
    parity = [trend(v)[0] if len(v) >= 3 else np.nan for v in splits]
    drop = [trend(values[:i] + values[i + 1 :])[0] for i in range(len(values))]
    same_drop = all(s * slope > 0 for s in drop)
    same_split = all(s * slope > 0 for s in parity)
    sig = abs(slope) / err
    return dict(
        row,
        status="screened",
        seasons=len(values),
        slope_min_yr=slope,
        slope_error=err,
        sigma=sig,
        drop_season_same_sign=same_drop,
        even_slope=parity[0],
        odd_slope=parity[1],
        split_same_sign=same_split,
        lead=sig >= 3 and same_drop and same_split,
    ), measurements


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cache", type=Path, default=Path.home() / ".lightkurve/cache/mastDownload"
    )
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--inputs", type=Path, help="Replay a cached product manifest")
    ap.add_argument("--write-inputs", type=Path, help="Freeze catalog paths as CSV.gz")
    args = ap.parse_args()
    import os

    if not 1 <= args.workers <= min(30, len(os.sched_getaffinity(0))):
        ap.error("workers must fit the pinned CPU ceiling")
    jobs = catalog(args.cache, args.inputs, args.write_inputs)
    ledger = [search(j)[0] for j in jobs if j[-1] != "queued"]
    todo = [j for j in jobs if j[-1] == "queued"]
    print(f"{len(todo)} queued of {len(jobs)} frozen candidates", flush=True)
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for i, (r, m) in enumerate(pool.map(search, todo, chunksize=1), 1):
            ledger.append(r)
            rows.extend(m)
            if i % 100 == 0:
                print(f"{i}/{len(todo)}", flush=True)
    args.out.mkdir(exist_ok=True, parents=True)
    df = pd.DataFrame(ledger).sort_values("signal")
    df.to_csv(args.out / "ledger.csv", index=False)
    pd.DataFrame(rows).to_csv(args.out / "season_durations.csv", index=False)
    leads = df[df.lead.eq(True)].sort_values("sigma", ascending=False)
    leads.to_csv(args.out / "leads.csv", index=False)
    print(df.status.value_counts().to_string(), flush=True)
    print(leads.to_string(index=False), flush=True)
