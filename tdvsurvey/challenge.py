"""Step 7: challenge apparent duration trends with alternative refits."""

import argparse
import json
import logging
from collections.abc import Sequence
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

from tdvsurvey import diagnose, engine, pool, runner
from tdvsurvey.common import SURVEY, setup_logging, write_csv, write_json

LOG = logging.getLogger(__name__)
SEASON_GAP_D = 180.0
# Continuous coverage (Kepler, TESS CVZ) is split into blocks of about a year,
# so leaving one out tests whether one epoch controls the slope.
YEAR_D = 365.25
KEPLER_ROLLS = 4  # Kepler rolled every quarter: four orientations, four CCD modules
MIN_ECCENTRICITY = 0.1  # tested even when the catalog assumes a circle
DETECTION_SIGMA = 3.0


@dataclass(frozen=True)
class Variant:
    name: str
    settings: engine.Settings
    prior_scale: float = 1.0


def variants(eccentricity: float) -> list[Variant]:
    """Alternative detrending, extraction, limb darkening, prior and eccentricity.

    The fitter assumes a circular orbit. Eccentricity changes the transit speed,
    approximated by rescaling the a/Rs prior by (1 ± e) / sqrt(1 - e^2).
    """
    base = engine.Settings()
    e = max(eccentricity if np.isfinite(eccentricity) else 0.0, MIN_ECCENTRICITY)
    return [
        Variant("window_5", replace(base, window_durations=5.0)),
        Variant("window_14", replace(base, window_durations=14.0)),
        Variant("sap_flux", replace(base, flux_type="sap")),
        Variant("limb_dark_low", replace(base, limb_darkening=(0.15, 0.2))),
        Variant("limb_dark_high", replace(base, limb_darkening=(0.55, 0.2))),
        Variant("no_prior", replace(base, use_prior=False)),
        Variant("eccentric_fast", base, float((1 + e) / np.sqrt(1 - e**2))),
        Variant("eccentric_slow", base, float((1 - e) / np.sqrt(1 - e**2))),
    ]


def _yearly_blocks(group: list[engine.Segment]) -> list[tuple]:
    """Split one season into blocks of about a year, by segment midpoint."""
    start, end = group[0].tmin, max(s.tmax for s in group)
    n = max(1, round((end - start) / YEAR_D))
    width = (end - start) / n
    blocks = [[] for _ in range(n)]
    for segment in group:
        middle = (segment.tmin + segment.tmax) / 2
        blocks[min(int((middle - start) // width), n - 1)].append(segment.number)
    return [tuple(b) for b in blocks if b]


def seasons(segments: Sequence[engine.Segment]) -> list[tuple]:
    """Segment numbers grouped into observing seasons of at most about a year."""
    groups, last = [], -np.inf
    for segment in sorted(segments, key=lambda s: s.tmin):
        if segment.tmin - last > SEASON_GAP_D:
            groups.append([])
        groups[-1].append(segment)
        last = segment.tmax
    return [block for group in groups for block in _yearly_blocks(group)]


def _roll(quarter: int) -> int:
    """Kepler roll orientation; Q0 (commissioning) shared Q1's orientation."""
    return (max(quarter, 1) + 2) % KEPLER_ROLLS


def roll_orientations(segments: Sequence[engine.Segment]) -> list[tuple]:
    """Kepler quarters grouped by roll orientation; empty for other missions."""
    quarters = sorted(s.number for s in segments if s.mission == "Kepler")
    rolls = sorted({_roll(q) for q in quarters})
    return [tuple(q for q in quarters if _roll(q) == r) for r in rolls]


NO_DATA_LEFT = "no data left after removing segments"


def without_segments(light: engine.LightSet, numbers: tuple) -> engine.LightSet:
    keep = np.ones(light.time.size, bool)
    for segment in light.segments:
        if segment.number in numbers:
            keep &= (light.time < segment.tmin) | (light.time > segment.tmax)
    return engine.LightSet(
        light.time[keep],
        light.flux[keep],
        light.error[keep],
        tuple(s for s in light.segments if s.number not in numbers),
    )


def _refit(name: str, light, eph, settings, prior) -> dict:
    if light.time.size == 0:  # e.g. leaving out a lead's only season
        out = {"dt14_dt_min_yr": None, "duration_sigma": None, "reason": NO_DATA_LEFT}
    else:
        try:
            out = engine.record(engine.analyze(light, eph, settings, prior))
        except (ValueError, np.linalg.LinAlgError) as error:
            out = {"dt14_dt_min_yr": None, "duration_sigma": None, "reason": str(error)}
    keys = (
        "db_dt",
        "dt14_dt_min_yr",
        "dt14_dt_err_min_yr",
        "duration_sigma",
        "delta_bic",
        "reason",
    )
    return {"variant": name, **{k: out.get(k) for k in keys}}


def failed_variants(nominal: dict, refits: list[dict], cut: float) -> list[str]:
    """Refits that lose the slope, flip its sign or fall below the frozen cut."""
    sign = np.sign(nominal["dt14_dt_min_yr"] or 0)
    return [
        r["variant"]
        for r in refits
        if r["dt14_dt_min_yr"] is None
        or r["duration_sigma"] is None
        or np.sign(r["dt14_dt_min_yr"]) != sign
        or r["duration_sigma"] < cut
    ]


def challenge_light(
    light: engine.LightSet,
    eph: engine.Ephemeris,
    prior: tuple | None,
    nominal: dict,
    cut: float,
    chosen: list[Variant],
    timing: float = 0.0,
    read_sap=None,
) -> dict:
    """Run each variant and leave out one observing season at a time."""
    refits = []
    for variant in chosen:
        settings = replace(variant.settings, max_timing_offset_d=timing)
        data = light
        if settings.flux_type == "sap" and read_sap:
            data = read_sap()
        scaled = prior and (prior[0] * variant.prior_scale, prior[1])
        refits.append(_refit(variant.name, data, eph, settings, scaled))
    groups = seasons(light.segments)
    base = engine.Settings(max_timing_offset_d=timing)
    for group in groups:
        name = "without_" + "+".join(str(n) for n in group)
        refits.append(_refit(name, without_segments(light, group), eph, base, prior))
    rolls = roll_orientations(light.segments)
    for group in rolls if len(rolls) > 1 else []:
        name = f"without_roll_{_roll(group[0])}"
        refits.append(_refit(name, without_segments(light, group), eph, base, prior))
    failed = failed_variants(nominal, refits, cut)
    note = ""
    if nominal.get("n_segments", 0) == 2 or len(groups) == 2:
        note = "two epochs: either epoch controls the entire slope"
    return {
        "refits": refits,
        "failed": failed,
        "n_seasons": len(groups),
        "two_epoch_note": note,
        "survives": not failed and len(groups) > 1,
    }


def _transit_deficits(light, eph, window_durations: float) -> tuple:
    """Per-transit mean flux deficit and its error on the flattened data."""
    flat = engine.flatten(light, eph, window_durations, {})
    cycles = np.rint((flat.time - eph.epoch_bjd) / eph.period)
    offset = flat.time - eph.epoch_bjd - cycles * eph.period
    inside = (np.abs(offset) < 0.35 * eph.duration_d) & np.isfinite(flat.flux)
    outside = (np.abs(offset) > eph.duration_d) & np.isfinite(flat.flux)
    return flat, cycles, inside, outside


def _mean_deficit(flux, inside, outside) -> tuple:
    n = int(inside.sum())
    if n < 3 or outside.sum() < 10:
        return np.nan, np.nan, n
    scatter = np.std(flux[outside])
    return 1 - float(np.mean(flux[inside])), float(scatter / np.sqrt(n)), n


def segment_depths(
    light: engine.LightSet, eph: engine.Ephemeris, window_durations: float
) -> list[dict]:
    """Depth at the predicted times per segment, with an upper limit if absent."""
    flat, _, inside, outside = _transit_deficits(light, eph, window_durations)
    rows = []
    for segment in light.segments:
        sel = (flat.time >= segment.tmin) & (flat.time <= segment.tmax)
        depth, error, n = _mean_deficit(flat.flux, inside & sel, outside & sel)
        if not np.isfinite(depth):
            continue
        detected = depth > DETECTION_SIGMA * error
        rows.append(
            {
                "segment": segment.number,
                "n_points": n,
                "depth": depth,
                "depth_err": error,
                "detected": bool(detected),
                "depth_upper_3sigma": None
                if detected
                else max(depth, 0) + DETECTION_SIGMA * error,
                "crowdsap": segment.crowdsap,
                "flfrcsap": segment.flfrcsap,
                "oot_scatter": float(np.std(flat.flux[outside & sel])),
            }
        )
    return rows


def eclipsing_binary_checks(
    light: engine.LightSet, eph: engine.Ephemeris, window_durations: float
) -> dict:
    """Odd-even depth difference and a secondary eclipse at phase 0.5."""
    flat, cycles, inside, outside = _transit_deficits(light, eph, window_durations)
    odd = _mean_deficit(flat.flux, inside & (cycles % 2 == 1), outside)
    even = _mean_deficit(flat.flux, inside & (cycles % 2 == 0), outside)
    half = engine.Ephemeris(eph.period, eph.epoch_bjd + eph.period / 2, eph.duration_d)
    other, _, second_in, second_out = _transit_deficits(light, half, window_durations)
    second = _mean_deficit(other.flux, second_in, second_out)
    return {
        "odd_even_sigma": float((odd[0] - even[0]) / np.hypot(odd[1], even[1])),
        "secondary_depth": second[0],
        "secondary_sigma": float(second[0] / second[1]),
    }


def independent_spec(spec: runner.Spec, products: pd.DataFrame) -> runner.Spec | None:
    """The same star from another pipeline or cadence, if two segments exist."""
    mine = products[
        (products.mission == spec.mission) & (products.target_id == spec.target_id)
    ]
    groups = [
        (group.segment.nunique(), pipeline, int(exptime), group)
        for (pipeline, exptime), group in mine.groupby(["pipeline", "exptime"])
        if (pipeline, int(exptime)) != (spec.pipeline, spec.exptime)
        and group.segment.nunique() >= 2
    ]
    if not groups:
        return None
    _, pipeline, exptime, group = max(groups, key=lambda g: (g[0], -g[2]))
    return replace(
        spec,
        pipeline=pipeline,
        exptime=exptime,
        segments=tuple(sorted(int(s) for s in group.segment.unique())),
    )


def challenge_run(
    directory: Path, tables: runner.Tables, cut: float
) -> dict:  # pragma: no cover - needs downloaded photometry
    """All challenges for one fitted run; writes challenge.json beside it."""
    directory = Path(directory)
    saved = json.loads((directory / "run.json").read_text())
    name = saved["spec"]["name"]
    spec = runner.build_spec(name, tables)
    nominal = saved["fits"][saved["primary"]]
    files = runner.fetch_files(spec)
    light = engine.read_light_set(files)
    catalog = tables.confirmed[tables.confirmed.pl_name == name]
    ecc = float(catalog.pl_orbeccen.iloc[0]) if len(catalog) else np.nan
    report = challenge_light(
        light,
        spec.ephemeris,
        spec.a_rs_prior,
        nominal,
        cut,
        variants(ecc),
        timing=spec.max_timing_offset_d,
        read_sap=lambda: engine.read_light_set(files, "sap"),
    )
    other = independent_spec(spec, tables.products)
    report["independent_reduction"] = None
    if other:
        try:
            second = engine.read_light_set(runner.fetch_files(other))
            settings = engine.Settings(max_timing_offset_d=spec.max_timing_offset_d)
            refit = _refit(
                f"independent_{other.pipeline}_{other.exptime}",
                second,
                spec.ephemeris,
                settings,
                spec.a_rs_prior,
            )
            report["independent_reduction"] = refit
            if failed_variants(nominal, [refit], cut):
                report["failed"].append(refit["variant"])
                report["survives"] = False
        except (LookupError, ValueError, OSError) as error:
            report["independent_reduction"] = {"error": str(error)}
    report.update(
        pl_name=name,
        duration_cut=cut,
        segment_depths=segment_depths(light, spec.ephemeris, 8.0),
        eclipsing_binary=eclipsing_binary_checks(light, spec.ephemeris, 8.0),
        manual_checks=[
            "scattered light",
            "pulsations",
            "starspot crossings",
            "blending",
        ],
    )
    write_json(runner._jsonable(report), directory / "challenge.json")
    return report


def safe_challenge(directory: Path, tables, cut: float, run=None) -> dict:
    """challenge_run, but an error in one lead is recorded instead of ending the step."""
    run = run or challenge_run
    try:
        return run(directory, tables, cut)
    except Exception as error:  # one lead must not stop the rest
        name = json.loads((Path(directory) / "run.json").read_text())["spec"]["name"]
        LOG.exception("%s: challenge failed", name)
        return {
            "pl_name": name,
            "survives": False,
            "failed": [f"error: {type(error).__name__}: {error}"],
            "refits": [],
            "n_seasons": 0,
            "two_epoch_note": "",
        }


def summary_row(report: dict) -> dict:
    second = report.get("independent_reduction") or {}
    depths = report.get("segment_depths", [])
    return {
        "pl_name": report["pl_name"],
        "survives": report["survives"],
        "failed_variants": ";".join(report["failed"]),
        "n_refits": len(report["refits"]),
        "n_seasons": report["n_seasons"],
        "two_epoch_note": report["two_epoch_note"],
        "independent_reduction": second.get("variant", ""),
        "independent_sigma": second.get("duration_sigma"),
        "undetected_segments": ";".join(
            str(d["segment"]) for d in depths if not d["detected"]
        ),
        **report.get("eclipsing_binary", {}),
    }


def main(argv: list[str] | None = None) -> None:  # pragma: no cover - full run
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=runner.RUNS / "search")
    parser.add_argument("--out", type=Path, default=SURVEY / "challenge")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args(argv)
    setup_logging()
    pool.lower_priority()
    summary = pd.read_csv(SURVEY / "inspect/summary.csv")
    leads = summary[summary.duration_significant | summary.b_candidate]
    directories = [runner.ROOT / p for p in leads.run_directory]
    reports = pool.run_all(
        partial(
            safe_challenge,
            tables=runner.load_tables(),
            cut=diagnose.duration_cut(),
        ),
        directories,
        args.workers,
    )
    table = pd.DataFrame([summary_row(r) for r in reports])
    write_csv(table, args.out / "summary.csv")
    LOG.info("%d leads challenged, %d survive", len(table), table.survives.sum())


if __name__ == "__main__":
    main()
