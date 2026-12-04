"""Shared light-curve handling and the Quicklook planet precession fit.

Used by the recovery tests (step 4), the search (step 5) and the robustness
refits (step 7) so that all of them run with the same settings.
"""

from dataclasses import dataclass, replace
from itertools import pairwise
from pathlib import Path

import lightkurve as lk
import numpy as np
from astropy.io import fits
from astropy.time import Time
from quicklook import precession
from quicklook.circumbinary_io import read_curves
from quicklook.precession import (
    DEFAULT_LIMB_DARKENING,
    PrecessionResult,
    SectorSpan,
    search_precession,
)
from quicklook.ttv_local import scan_offsets

MINUTES_PER_DAY = 1440
CADENCE_TOLERANCE = 0.1
OFFSET_STEP_D = 0.002
MIN_OFFSET_DELTA_CHI2 = 16.0  # per-transit detection needed to trust its time


@dataclass(frozen=True)
class Ephemeris:
    period: float
    epoch_bjd: float
    duration_d: float


@dataclass(frozen=True)
class Segment:
    number: int
    mission: str
    tmin: float
    tmax: float
    crowdsap: float = np.nan
    flfrcsap: float = np.nan
    pipeline: str = ""
    detector: str = ""
    aperture_pixels: int = 0
    exposure_d: float = np.nan


@dataclass(frozen=True)
class LightSet:
    """Normalized, unflattened photometry of one star, in BJD TDB."""

    time: np.ndarray
    flux: np.ndarray
    error: np.ndarray
    segments: tuple


@dataclass(frozen=True)
class Settings:
    window_durations: float = 8.0  # flattening window in transit durations
    limb_darkening: tuple = DEFAULT_LIMB_DARKENING
    use_prior: bool = True
    flux_type: str = "pdcsap"
    max_timing_offset_d: float = 0.0  # 0 keeps the linear ephemeris
    seed: int = 0


@dataclass(frozen=True)
class Fit:
    result: PrecessionResult
    flat: LightSet
    offsets: dict


def _detector(header) -> str:
    if "CAMERA" in header:
        return f"{header['CAMERA']}-{header.get('CCD', '')}"
    return str(header.get("CHANNEL", ""))


def _aperture_pixels(hdus) -> int:
    """Pixels of the optimal aperture (bit 2 of the pipeline aperture image)."""
    if len(hdus) < 3 or hdus[2].data is None or hdus[2].data.ndim != 2:
        return 0
    return int(np.count_nonzero(hdus[2].data.astype(int) & 2))


def read_light_set(files: list, flux_type: str = "pdcsap") -> LightSet:
    """Read mission light-curve files and normalize each by its median."""
    frame, sources = read_curves(files, "default", flux_type)
    cadences = [s["exposure_days"] for s in sources]
    if max(cadences) > (1 + CADENCE_TOLERANCE) * min(cadences):
        raise ValueError("Select a single cadence for each fit")
    flux, error = frame.flux.to_numpy(copy=True), frame.error.to_numpy(copy=True)
    merged: dict[int, Segment] = {}
    for index, (path, source) in enumerate(zip(files, sources)):
        with fits.open(path, memmap=False) as hdus:
            header = hdus[0].header.copy()
            header.update(hdus[1].header)
            pixels = _aperture_pixels(hdus)
        part = (frame.source == index).to_numpy()
        level = np.median(flux[part])
        flux[part] /= level
        error[part] /= level
        times = frame.time.to_numpy()[part]
        segment = Segment(
            number=source["segment"],
            mission=source["mission"],
            tmin=float(times.min()),
            tmax=float(times.max()),
            crowdsap=float(header.get("CROWDSAP", np.nan)),
            flfrcsap=float(header.get("FLFRCSAP", np.nan)),
            pipeline=str(source["pipeline"]),
            detector=_detector(header),
            aperture_pixels=pixels,
            exposure_d=source["exposure_days"],
        )
        old = merged.get(segment.number)
        if old:  # monthly short-cadence files of one quarter
            segment = replace(
                segment,
                tmin=min(old.tmin, segment.tmin),
                tmax=max(old.tmax, segment.tmax),
            )
        merged[segment.number] = segment
    segments = tuple(sorted(merged.values(), key=lambda s: s.tmin))
    for first, second in pairwise(segments):
        if first.tmax >= second.tmin:
            raise ValueError("Segments overlap in time")
    order = np.argsort(frame.time.to_numpy(), kind="stable")
    return LightSet(frame.time.to_numpy()[order], flux[order], error[order], segments)


def model_flux(
    time,
    eph: Ephemeris,
    a_rs: float,
    rp_rs: float,
    b: float,
    exposure_d: float,
    shift: float = 0.0,
    limb_darkening: tuple = DEFAULT_LIMB_DARKENING,
) -> np.ndarray:
    """Circular-orbit transit model integrated over the exposure.

    Uses the backend of the installed Quicklook: ``pizzetti``, or ``batman``
    before Quicklook moved to TLS 2.3.
    """
    load = getattr(precession, "import_pizzetti", None) or precession.import_batman
    batman = load()
    params = batman.TransitParams()
    params.t0, params.per = 0.0, eph.period
    params.rp, params.a = rp_rs, a_rs
    params.inc = float(np.degrees(np.arccos(min(abs(b) / a_rs, 1.0))))
    params.ecc, params.w = 0.0, 90.0
    params.u, params.limb_dark = list(limb_darkening), "quadratic"
    relative = np.asarray(time, dtype=float) - eph.epoch_bjd - shift
    model = batman.TransitModel(
        params, relative, supersample_factor=7, exp_time=exposure_d
    )
    return model.light_curve(params)


def _phase_offset(time, eph: Ephemeris, offsets: dict) -> np.ndarray:
    """Time from the nearest transit center, including per-epoch offsets."""
    cycles = np.rint((time - eph.epoch_bjd) / eph.period)
    shift = np.zeros_like(time)
    if offsets:
        typical = float(np.median(list(offsets.values())))
        shift = np.full_like(time, typical)
        for epoch, offset in offsets.items():
            shift[cycles == epoch] = offset
    return time - eph.epoch_bjd - cycles * eph.period - shift


def timing_offsets(light: LightSet, eph: Ephemeris, max_offset: float) -> dict:
    """Observed-minus-calculated time of each individually detected transit."""
    grid = np.arange(-max_offset, max_offset + OFFSET_STEP_D / 2, OFFSET_STEP_D)
    offset = _phase_offset(light.time, eph, {})
    quiet = np.abs(offset) > max_offset + eph.duration_d
    sample = light.flux[quiet] if quiet.sum() > 100 else light.flux
    # Point-to-point scatter ignores slow stellar variability.
    sigma = 1.4826 * np.median(np.abs(np.diff(sample))) / np.sqrt(2)
    first = np.ceil((light.time[0] - eph.epoch_bjd) / eph.period)
    last = np.floor((light.time[-1] - eph.epoch_bjd) / eph.period)
    offsets = {}
    for epoch in range(int(first), int(last) + 1):
        center = eph.epoch_bjd + epoch * eph.period
        near = np.abs(light.time - center) < max_offset + 2 * eph.duration_d
        if near.sum() < 10:
            continue
        dchi, _ = scan_offsets(
            light.time, light.flux, [center], eph.duration_d, sigma, grid
        )
        if np.all(np.isnan(dchi)):
            continue
        best = int(np.nanargmax(dchi))
        inside = np.abs(light.time - center - grid[best]) < eph.duration_d / 2
        if dchi[best] >= MIN_OFFSET_DELTA_CHI2 and inside.sum() >= 3:
            offsets[epoch] = float(grid[best])
    return offsets


def flatten(
    light: LightSet, eph: Ephemeris, window_durations: float, offsets: dict
) -> LightSet:
    """Savitzky-Golay detrend of each segment with the transits masked."""
    flux, error = light.flux.copy(), light.error.copy()
    masked = np.abs(_phase_offset(light.time, eph, offsets)) < eph.duration_d
    for segment in light.segments:
        sel = (light.time >= segment.tmin) & (light.time <= segment.tmax)
        cadence = float(np.median(np.diff(light.time[sel])))
        window = int(np.ceil(window_durations * eph.duration_d / cadence)) | 1
        curve = lk.LightCurve(
            time=Time(light.time[sel], format="jd", scale="tdb"),
            flux=light.flux[sel],
            flux_err=light.error[sel],
        )
        flat = curve.flatten(window_length=max(5, window), mask=masked[sel])
        flux[sel], error[sel] = flat.flux.value, flat.flux_err.value
    return replace(light, flux=flux, error=error)


def analyze(
    light: LightSet,
    eph: Ephemeris,
    settings: Settings,
    a_rs_prior: tuple | None = None,
) -> Fit:
    """Optionally time each transit, flatten, and fit the geometry trend."""
    if not 0 < eph.duration_d < eph.period / 2:
        raise ValueError("Expected 0 < duration < period / 2 in days")
    offsets = {}
    if settings.max_timing_offset_d > 0:
        limit = min(settings.max_timing_offset_d, eph.period / 4)
        offsets = timing_offsets(light, eph, limit)
    flat = flatten(light, eph, settings.window_durations, offsets)
    spans = [
        SectorSpan(s.number, s.tmin, s.tmax, s.crowdsap, s.flfrcsap)
        for s in light.segments
    ]
    result = search_precession(
        flat.time,
        flat.flux,
        flat.error,
        spans,
        eph.period,
        eph.epoch_bjd,
        eph.duration_d,
        limb_darkening=settings.limb_darkening,
        a_rs_prior=a_rs_prior if settings.use_prior else None,
        seed=settings.seed,
        timing_offsets=offsets,
    )
    return Fit(result, flat, offsets)


def _finite(value, scale: float = 1.0):
    return float(value) * scale if np.isfinite(value) else None


def record(fit: Fit) -> dict:
    """JSON-ready summary; durations in minutes, missing values as null."""
    r = fit.result
    slope = _finite(r.dt14_dt, MINUTES_PER_DAY)
    slope_err = _finite(r.dt14_dt_err, MINUTES_PER_DAY)
    segments = [
        {
            "segment": int(s.sector),
            "t_mid_bjd": float(s.t_mid),
            "n_transits": int(s.n_transits),
            "b": _finite(s.b),
            "b_err": _finite(s.b_err),
            "rp_rs": _finite(s.rp_rs),
            "rp_rs_err": _finite(s.rp_rs_err),
            "depth": _finite(s.depth),
            "depth_err": _finite(s.depth_err),
            "t14_min": _finite(s.t14, MINUTES_PER_DAY),
            "t14_err_min": _finite(s.t14_err, MINUTES_PER_DAY),
            "dt0_min": _finite(s.dt0, MINUTES_PER_DAY),
            "dt0_err_min": _finite(s.dt0_err, MINUTES_PER_DAY),
        }
        for s in r.sector_fits
    ]
    return {
        "n_segments": len(segments),
        "baseline_yr": _finite(r.baseline_yr),
        "db_dt": _finite(r.db_dt),
        "db_dt_err": _finite(r.db_dt_err),
        "b_sigma": _finite(r.significance),
        "delta_bic": _finite(r.delta_bic),
        "dt14_dt_min_yr": slope,
        "dt14_dt_err_min_yr": slope_err,
        "duration_sigma": abs(slope) / slope_err if slope_err else None,
        "a_rs": _finite(r.a_rs),
        "is_candidate": bool(r.is_candidate),
        "flags": list(r.flags),
        "reason": r.reason,
        "n_timed_transits": len(fit.offsets),
        "segments": segments,
    }


def default_files(directory: Path) -> list[Path]:
    return sorted(Path(directory).rglob("*.fits"))
