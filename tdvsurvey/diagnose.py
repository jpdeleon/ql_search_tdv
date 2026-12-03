"""Step 6: inspect the duration measurement of each fitted planet."""

import argparse
import json
import logging
from functools import partial
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from tdvsurvey import baseline, pool, runner
from tdvsurvey.common import SURVEY, setup_logging, write_csv, write_json

LOG = logging.getLogger(__name__)
BIN_FRACTION = 0.05  # fold bin width in transit durations
NOTE = (
    "T14 and b come from the same shape fit and are statistically dependent. "
    "The Quicklook candidate flag tests the impact-parameter slope."
)
PANELS = (
    ("t14_min", "t14_err_min", "T14 (min)"),
    ("b", "b_err", "impact parameter b"),
    ("rp_rs", "rp_rs_err", "Rp/Rs"),
    ("depth", "depth_err", "depth"),
    ("dt0_min", "dt0_err_min", "timing offset (min)"),
)


def _centers(time: np.ndarray, saved: dict) -> np.ndarray:
    """Time from the nearest transit, using fitted per-transit offsets if any."""
    eph = saved["spec"]["ephemeris"]
    cycles = np.rint((time - eph["epoch_bjd"]) / eph["period"])
    offsets = {int(k): v for k, v in saved.get("offsets_d", {}).items()}
    typical = float(np.median(list(offsets.values()))) if offsets else 0.0
    shift = np.array([offsets.get(int(c), typical) for c in cycles])
    return time - eph["epoch_bjd"] - cycles * eph["period"] - shift


def _binned(x: np.ndarray, y: np.ndarray, width: float) -> tuple:
    index = np.floor(x / width).astype(int)
    keys = np.unique(index)
    return (keys + 0.5) * width, np.array([np.median(y[index == k]) for k in keys])


def plot_folds(path: Path, time, flux, saved: dict) -> None:
    """One fold per segment on common time and flux scales, contacts marked."""
    eph = saved["spec"]["ephemeris"]
    duration = eph["duration_d"]
    fit = {s["segment"]: s for s in saved["fits"][saved["primary"]]["segments"]}
    segments = [s for s in saved["segments"] if s["number"] in fit]
    phase = _centers(time, saved)
    near = np.abs(phase) < 1.5 * duration
    columns = min(4, max(len(segments), 1))
    rows = int(np.ceil(max(len(segments), 1) / columns))
    figure, axes = plt.subplots(
        rows,
        columns,
        figsize=(3.4 * columns, 2.6 * rows),
        sharex=True,
        sharey=True,
        squeeze=False,
    )
    for axis, segment in zip(axes.flat, segments):
        sel = near & (time >= segment["tmin"]) & (time <= segment["tmax"])
        axis.plot(24 * phase[sel], flux[sel], ".", ms=1, color="0.7", rasterized=True)
        x, y = _binned(phase[sel], flux[sel], BIN_FRACTION * duration)
        axis.plot(24 * x, y, ".", ms=4, color="black")
        shape = fit[segment["number"]]
        half = shape["t14_min"] / 2 / 60
        center = shape["dt0_min"] / 60 if not saved.get("offsets_d") else 0
        for contact in (center - half, center + half):
            axis.axvline(contact, color="C3", lw=0.8)
        for contact in (-12 * duration, 12 * duration):  # catalog T14
            axis.axvline(contact, color="C0", lw=0.8, ls=":")
        axis.set_title(f"{segment['mission']} {segment['number']}", fontsize=9)
    for axis in axes.flat[len(segments) :]:
        axis.axis("off")
    if segments:
        low = np.nanpercentile(flux[near], 0.5)
        high = np.nanpercentile(flux[near], 99.5)
        axes[0, 0].set_ylim(low, high)
    figure.supxlabel("hours from transit center")
    figure.suptitle(f"{saved['spec']['name']}: fitted (solid) and catalog contacts")
    figure.tight_layout()
    figure.savefig(path, dpi=130)
    plt.close(figure)


def plot_trends(path: Path, saved: dict) -> None:
    fit = saved["fits"][saved["primary"]]
    year = [2000 + (s["t_mid_bjd"] - 2451545.0) / 365.25 for s in fit["segments"]]
    figure, axes = plt.subplots(len(PANELS), 1, figsize=(7, 10), sharex=True)
    for axis, (value, error, label) in zip(axes, PANELS):
        y = [np.nan if s[value] is None else s[value] for s in fit["segments"]]
        e = [np.nan if s[error] is None else s[error] for s in fit["segments"]]
        axis.errorbar(year, y, yerr=e, fmt="o", color="black", capsize=2)
        axis.set_ylabel(label)
    axes[-1].set_xlabel("year")
    slope, error = fit["dt14_dt_min_yr"], fit["dt14_dt_err_min_yr"]
    title = saved["spec"]["name"]
    if slope is not None and error is not None:
        title += f": dT14/dt = {slope:+.2f} ± {error:.2f} min/yr"
    axes[0].set_title(title)
    figure.tight_layout()
    figure.savefig(path, dpi=130)
    plt.close(figure)


def inspect_run(directory: Path, cut: float) -> dict | None:
    """Plot one run and summarize its duration measurement; None if not fitted."""
    directory = Path(directory)
    saved = json.loads((directory / "run.json").read_text())
    if saved["status"] != "fitted":
        return None
    with h5py.File(directory / "lightcurve.h5") as data:
        time, flux = data["time"][:], data["flux_flat"][:]
    fit = saved["fits"][saved["primary"]]
    plot_folds(directory / "folds.png", time, flux, saved)
    plot_trends(directory / "trends.png", saved)
    eph = saved["spec"]["ephemeris"]
    coverage = []
    for segment in saved["segments"]:
        sel = (time >= segment["tmin"]) & (time <= segment["tmax"])
        shifted = _centers(time[sel], saved)
        # Re-express on the linear ephemeris so offsets do not move contacts.
        linear = time[sel] - (
            (time[sel] - eph["epoch_bjd"])
            - np.rint((time[sel] - eph["epoch_bjd"]) / eph["period"]) * eph["period"]
            - shifted
        )
        found = baseline.measured_transits(
            linear, eph["period"], eph["epoch_bjd"], eph["duration_d"]
        )
        coverage.append(
            {
                "segment": segment["number"],
                "mission": segment["mission"],
                "transits_with_both_contacts": len(found),
            }
        )
    sigma = fit["duration_sigma"]
    report = {
        "pl_name": saved["spec"]["name"],
        "run_directory": str(directory),
        "fit": saved["primary"],
        "db_dt": fit["db_dt"],
        "db_dt_err": fit["db_dt_err"],
        "b_candidate": fit["is_candidate"],
        "dt14_dt_min_yr": fit["dt14_dt_min_yr"],
        "dt14_dt_err_min_yr": fit["dt14_dt_err_min_yr"],
        "duration_sigma": sigma,
        "duration_cut": cut,
        "duration_significant": sigma is not None and sigma >= cut,
        "delta_bic": fit["delta_bic"],
        "n_segments": fit["n_segments"],
        "flags": fit["flags"],
        "segments": coverage,
        "note": NOTE,
    }
    write_json(report, directory / "inspection.json")
    return report


def inspect_all(runs: Path, cut: float, workers: int) -> pd.DataFrame:
    directories = [p.parent for p in sorted(Path(runs).glob("*/*_pdcsap/run.json"))]
    reports = pool.run_all(partial(inspect_run, cut=cut), directories, workers)
    rows = [
        {
            **{k: v for k, v in r.items() if k not in ("segments", "note")},
            "flags": ";".join(r["flags"]),
        }
        for r in reports
        if r
    ]
    return pd.DataFrame(rows)


def duration_cut(survey: Path = SURVEY) -> float:
    """The cut frozen by step 4; discovery targets are never used to set it."""
    path = Path(survey) / "recovery/thresholds.json"
    return float(json.loads(path.read_text())["duration_sigma_min"])


def main(argv: list[str] | None = None) -> None:  # pragma: no cover - full run
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=runner.RUNS / "search")
    parser.add_argument("--out", type=Path, default=SURVEY / "inspect")
    parser.add_argument("--workers", type=int, default=pool.MAX_WORKERS)
    args = parser.parse_args(argv)
    setup_logging()
    pool.lower_priority()
    table = inspect_all(args.runs, duration_cut(), args.workers)
    table["run_directory"] = [
        str(Path(p).relative_to(runner.ROOT)) for p in table.run_directory
    ]
    write_csv(table.sort_values("pl_name"), args.out / "summary.csv")
    LOG.info(
        "%d inspected, %d with a significant duration slope",
        len(table),
        table.duration_significant.sum(),
    )


if __name__ == "__main__":
    main()
