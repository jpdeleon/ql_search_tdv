"""Fit one planet across Kepler quarters or K2 campaigns at a supplied ephemeris."""

import argparse
from itertools import pairwise
from pathlib import Path

import lightkurve as lk
import numpy as np
from astropy.io import fits
from astropy.time import Time
from quicklook.circumbinary_io import read_curves
from quicklook.precession import SectorSpan, search_precession


def fit(args):
    if not 0 < args.duration < args.period / 2:
        raise ValueError("Expected 0 < duration < period / 2 in days")
    frame, sources = read_curves(args.files, "default", "pdcsap")
    segments = {}
    for index, (path, source) in enumerate(zip(args.files, sources)):
        header = fits.getheader(path)
        header.update(fits.getheader(path, 1))
        key = "QUARTER" if args.mission == "Kepler" else "CAMPAIGN"
        if key not in header or int(header["KEPLERID"]) != args.archive_id:
            raise ValueError(f"Mission or target mismatch in {path}")
        segment = int(header[key])
        part = frame.loc[frame.source == index]
        times = part.time.to_numpy()
        phase = (times - args.epoch + args.period / 2) % args.period - args.period / 2
        cadence = source["exposure_days"]
        # Exclude transit wings from the local continuum estimate.
        window = max(5, int(np.ceil(8 * args.duration / cadence)) | 1)
        curve = lk.LightCurve(
            time=Time(times, format="jd", scale="tdb"),
            flux=part.flux.to_numpy(),
            flux_err=part.error.to_numpy(),
        )
        flat = curve.flatten(window_length=window, mask=np.abs(phase) < args.duration)
        frame.loc[part.index, "flux"] = flat.flux.value
        frame.loc[part.index, "error"] = flat.flux_err.value
        segments.setdefault(segment, []).append(
            (
                times.min(),
                times.max(),
                header.get("CROWDSAP", np.nan),
                header.get("FLFRCSAP", np.nan),
            )
        )
    cadences = [s["exposure_days"] for s in sources]
    if max(cadences) > 1.1 * min(cadences):
        raise ValueError("Select a single cadence for each fit")
    spans = []
    for segment, rows in sorted(segments.items()):
        start, stop, crowd, fraction = np.asarray(rows).T
        spans.append(
            SectorSpan(
                segment, min(start), max(stop), np.median(crowd), np.median(fraction)
            )
        )
    if any(first.tmax >= second.tmin for first, second in pairwise(spans)):
        raise ValueError("Select non-overlapping quarters or campaigns")
    result = search_precession(
        frame.time,
        frame.flux,
        frame.error,
        spans,
        args.period,
        args.epoch,
        args.duration,
        a_rs_prior=args.a_rs_prior,
    )
    print("segment  BJD_TDB  b  b_err  T14_min  T14_err_min")
    for row in result.sector_fits:
        print(
            row.sector, row.t_mid, row.b, row.b_err, 1440 * row.t14, 1440 * row.t14_err
        )
    fitted_epochs = [row.t_mid for row in result.sector_fits]
    baseline = np.ptp(fitted_epochs) / 365.25 if fitted_epochs else np.nan
    print(
        f"fitted baseline={baseline:.2f} yr, "
        f"dT14/dt={1440 * result.dt14_dt:+.2f} ± {1440 * result.dt14_dt_err:.2f} min/yr"
    )
    print(result.reason, ", ".join(result.flags))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mission", choices=["Kepler", "K2"], required=True)
    parser.add_argument(
        "--archive-id", type=int, required=True, help="KIC or EPIC number"
    )
    parser.add_argument(
        "--period", type=float, required=True, help="Orbital period in days"
    )
    parser.add_argument(
        "--epoch", type=float, required=True, help="Mid-transit in full BJD TDB"
    )
    parser.add_argument("--duration", type=float, required=True, help="T14 in days")
    parser.add_argument("--a-rs-prior", type=float, nargs=2, metavar=("MEAN", "SIGMA"))
    parser.add_argument("files", type=Path, nargs="+")
    fit(parser.parse_args())
