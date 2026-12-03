"""Step 4: recover the known systems and inject drifts into real residuals."""

import argparse
import json
import logging
import math
from dataclasses import dataclass
from functools import partial
from itertools import product
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from quicklook.precession import DAYS_PER_YEAR, transit_duration

from tdvsurvey import engine, pool, runner
from tdvsurvey.common import SURVEY, setup_logging, utc_now, write_csv, write_json

LOG = logging.getLogger(__name__)
HOSTS = ("TOI-1518 b", "TOI-1355 b", "WASP-33 b", "KOI-13 b")
RP_RS = (0.05, 0.1)
IMPACT = (0.3, 0.75)
DRIFTS = (-0.02, -0.005, 0.0, 0.005, 0.02)  # db/dt per year
REALIZATIONS = 5
CUTS = (3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0)
FALSE_ALARM_MAX = 0.01
BASE_CUT = 3.0


@dataclass(frozen=True)
class Cell:
    host_directory: str
    rp_rs: float
    b0: float
    db_dt: float
    seed: int


def host_a_rs(fit: dict, period: float) -> float:
    """The shared a/Rs of a fit; inverted from segment T14 when not reported."""
    if fit["a_rs"] is not None:
        return fit["a_rs"]
    values = []
    for shape in fit["segments"]:
        chord = np.sqrt((1 + shape["rp_rs"]) ** 2 - shape["b"] ** 2)
        phase = np.pi * shape["t14_min"] / engine.MINUTES_PER_DAY / period
        values.append(np.hypot(chord / np.sin(phase), shape["b"]))
    return float(np.median(values))


def load_residuals(directory: Path) -> tuple:
    """Photometry with the fitted transit divided out, ephemeris and a/Rs prior."""
    saved = json.loads((Path(directory) / "run.json").read_text())
    with h5py.File(Path(directory) / "lightcurve.h5") as data:
        time, flux, error = (data[k][:] for k in ("time", "flux", "error"))
    eph = engine.Ephemeris(**saved["spec"]["ephemeris"])
    prior = tuple(saved["spec"]["a_rs_prior"])
    fit = saved["fits"][saved["primary"]]
    segments = tuple(
        engine.Segment(**{k: (np.nan if v is None else v) for k, v in s.items()})
        for s in saved["segments"]
    )
    residual = flux.copy()
    a_rs = host_a_rs(fit, eph.period)
    fitted = {s["segment"]: s for s in fit["segments"]}
    for segment in segments:
        sel = (time >= segment.tmin) & (time <= segment.tmax)
        shape = fitted.get(segment.number)
        if shape is None:
            continue
        residual[sel] /= engine.model_flux(
            time[sel],
            eph,
            a_rs,
            shape["rp_rs"],
            shape["b"],
            float(np.median(np.diff(time[sel]))),
            shift=shape["dt0_min"] / engine.MINUTES_PER_DAY,
        )
    return engine.LightSet(time, residual, error, segments), eph, prior


def inject(cell: Cell) -> dict:
    """Inject one drift into rolled residuals and fit it with survey settings.

    Residuals are rolled within each segment, so timestamps, gaps and dilution
    keywords are those of the real data.
    """
    light, eph, prior = load_residuals(Path(cell.host_directory))
    rng = np.random.default_rng(cell.seed)
    flux = light.flux.copy()
    mids = [(s.tmin + s.tmax) / 2 for s in light.segments]
    t_ref = float(np.mean(mids))
    for segment, mid in zip(light.segments, mids):
        sel = (light.time >= segment.tmin) & (light.time <= segment.tmax)
        b = cell.b0 + cell.db_dt * (mid - t_ref) / DAYS_PER_YEAR
        model = engine.model_flux(
            light.time[sel],
            eph,
            prior[0],
            cell.rp_rs,
            b,
            float(np.median(np.diff(light.time[sel]))),
        )
        flux[sel] = np.roll(flux[sel], int(rng.integers(sel.sum()))) * model
    injected = engine.LightSet(light.time, flux, light.error, light.segments)
    truth = (
        transit_duration(eph.period, prior[0], cell.rp_rs, cell.b0 + cell.db_dt)
        - transit_duration(eph.period, prior[0], cell.rp_rs, cell.b0)
    ) * engine.MINUTES_PER_DAY
    duration = float(transit_duration(eph.period, prior[0], cell.rp_rs, cell.b0))
    row = {
        "host": Path(cell.host_directory).parent.name,
        "rp_rs": cell.rp_rs,
        "b0": cell.b0,
        "db_dt": cell.db_dt,
        "seed": cell.seed,
        "true_dt14_min_yr": float(truth),
    }
    try:
        eph_injected = engine.Ephemeris(eph.period, eph.epoch_bjd, duration)
        out = engine.record(
            engine.analyze(injected, eph_injected, engine.Settings(), prior)
        )
    except (ValueError, np.linalg.LinAlgError) as error:
        return {**row, "error": str(error), "is_candidate": False}
    keys = ("db_dt", "dt14_dt_min_yr", "duration_sigma", "is_candidate")
    return {**row, **{("fit_db_dt" if k == "db_dt" else k): out[k] for k in keys}}


def grid(hosts: list, realizations: int = REALIZATIONS) -> list[Cell]:
    return [
        Cell(str(h), rp, b, drift, seed)
        for h, rp, b, drift, seed in product(
            hosts, RP_RS, IMPACT, DRIFTS, range(realizations)
        )
    ]


def _passes(frame: pd.DataFrame, cut: float) -> pd.Series:
    sigma = pd.to_numeric(frame.duration_sigma, errors="coerce")
    return frame.is_candidate.astype(bool) & (sigma >= cut)


def freeze_cut(trials: pd.DataFrame) -> dict:
    """Smallest |dT14/dt|/sigma that keeps null-injection false alarms rare."""
    null = trials[trials.db_dt == 0]
    cut = next(
        (c for c in CUTS if _passes(null, c).mean() <= FALSE_ALARM_MAX),
        None,
    )
    if cut is None:
        cut = float(math.floor(pd.to_numeric(null.duration_sigma).max()) + 1)
    return {
        "duration_sigma_min": cut,
        "null_trials": len(null),
        "false_alarms": int(_passes(null, cut).sum()),
        "candidates_without_cut": int(null.is_candidate.sum()),
        "rule": f"smallest of {CUTS} with false-alarm fraction <= {FALSE_ALARM_MAX}",
    }


def completeness(trials: pd.DataFrame, cut: float) -> pd.DataFrame:
    """Fraction recovered with the right sign per host and injected geometry."""
    same_sign = np.sign(pd.to_numeric(trials.dt14_dt_min_yr, errors="coerce")) == (
        np.sign(trials.true_dt14_min_yr)
    )
    null = trials.db_dt == 0
    # For a null injection any detection is a false alarm.
    detected = _passes(trials, cut) & (same_sign | null)
    return (
        trials.assign(detected=detected)
        .groupby(["host", "rp_rs", "b0", "db_dt"], as_index=False)
        .agg(trials=("detected", "size"), detected_fraction=("detected", "mean"))
    )


def score(published: pd.Series, record: dict, cut: float) -> dict:
    """Outcome of one control run against its published behaviour."""
    row = {
        "signal": published["signal"],
        "in_tdv_denominator": bool(published["in_tdv_denominator"]),
        "expected_sign_t14": published.get("sign_t14", np.nan),
        "published_db_dt": published.get("db_dt", np.nan),
    }
    if record["status"] != "fitted":
        return {**row, "outcome": "failed", "detail": record.get("error", "")}
    fit = record["fits"][record["primary"]]
    row.update(
        period_consistent=record["period_check"]["consistent"],
        fit=record["primary"],
        db_dt=fit["db_dt"],
        db_dt_err=fit["db_dt_err"],
        dt14_dt_min_yr=fit["dt14_dt_min_yr"],
        duration_sigma=fit["duration_sigma"],
        is_candidate=fit["is_candidate"],
        fit_flags=";".join(fit["flags"]),
        detail=fit["reason"],
    )
    slope, sigma = fit["dt14_dt_min_yr"], fit["duration_sigma"]
    if slope is None or sigma is None:
        return {**row, "outcome": "no_trend_measurement"}
    significant = sigma >= cut
    detected = significant and fit["is_candidate"]
    expected = row["expected_sign_t14"]
    if pd.isna(expected):
        outcome = "detected_sign_unpublished" if detected else "missed"
    elif expected == 0:
        outcome = "false_trend" if detected else "null_consistent"
    elif np.sign(slope) != expected:
        outcome = "wrong_sign" if significant else "missed"
    else:
        outcome = "recovered" if detected else "missed_sign_agrees"
    return {**row, "outcome": outcome}


def _run_control(name: str, tables: runner.Tables, root: Path) -> tuple:
    try:
        out = runner.run(runner.build_spec(name, tables), root)
    except LookupError as error:
        return name, "", {"status": "failed", "error": str(error)}
    return name, str(out), json.loads((out / "run.json").read_text())


def injection_trials(
    out: Path,
    hosts: list,
    workers: int,
    realizations: int = REALIZATIONS,
    reuse: bool = False,
) -> pd.DataFrame:
    """Run the injection grid, or reload it when only controls are rerun."""
    path = Path(out) / "injections.csv"
    if reuse:
        return pd.read_csv(path)
    trials = pd.DataFrame(pool.run_all(inject, grid(hosts, realizations), workers))
    write_csv(trials, path)
    return trials


def host_directories(runs: Path) -> list[str]:
    """Run directories of the injection hosts that already have a fit."""
    found = []
    for name in HOSTS:
        pattern = f"{name.replace(' ', '_')}/*_pdcsap/run.json"
        for path in sorted(Path(runs).glob(pattern)):
            if json.loads(path.read_text())["status"] == "fitted":
                found.append(str(path.parent))
    return found


def control_names(controls: pd.DataFrame) -> list[str]:
    return list(controls[controls.observable.notna()].signal)


def main(argv: list[str] | None = None) -> None:  # pragma: no cover - full run
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=SURVEY / "recovery")
    parser.add_argument("--runs", type=Path, default=runner.RUNS / "controls")
    parser.add_argument("--workers", type=int, default=pool.MAX_WORKERS)
    parser.add_argument("--realizations", type=int, default=REALIZATIONS)
    parser.add_argument(
        "--reuse-injections", action="store_true", help="keep saved injections.csv"
    )
    parser.add_argument(
        "--injections-only",
        action="store_true",
        help="inject into already-fitted hosts, then stop",
    )
    args = parser.parse_args(argv)
    setup_logging()
    pool.lower_priority()
    if args.injections_only:
        hosts = host_directories(args.runs)
        LOG.info("injection hosts: %s", hosts)
        injection_trials(args.out, hosts, args.workers, args.realizations)
        return
    tables = runner.load_tables()
    runs = pool.run_all(
        partial(_run_control, tables=tables, root=args.runs),
        control_names(tables.controls),
        args.workers,
    )
    directories = {n: d for n, d, r in runs if r["status"] == "fitted"}
    hosts = [directories[h] for h in HOSTS if h in directories]
    trials = injection_trials(
        args.out, hosts, args.workers, args.realizations, args.reuse_injections
    )
    threshold = freeze_cut(trials)
    threshold["duration_sigma_min"] = max(threshold["duration_sigma_min"], BASE_CUT)
    cut = threshold["duration_sigma_min"]
    write_csv(completeness(trials, cut), args.out / "completeness.csv")
    published = tables.controls.set_index("signal", drop=False)
    outcomes = pd.DataFrame([score(published.loc[n], r, cut) for n, _, r in runs])
    write_csv(outcomes, args.out / "controls.csv")
    write_json(
        {
            **threshold,
            "frozen_utc": utc_now(),
            "hosts": [Path(h).parent.name for h in hosts],
            "quicklook_revision": runner.quicklook_revision(),
        },
        args.out / "thresholds.json",
    )
    LOG.info("duration cut %.1f sigma", cut)
    LOG.info("%s", outcomes[["signal", "outcome"]].to_string(index=False))


if __name__ == "__main__":
    main()
