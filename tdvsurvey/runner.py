"""Run one planet, ephemeris and reduction in its own directory."""

import fcntl
import logging
import subprocess
import time
import traceback
import warnings
from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import quicklook
from astropy.timeseries import BoxLeastSquares
from quicklook.tdv import a_rs_from_star
from transitleastsquares import transitleastsquares
from transitleastsquares.grid import period_grid

from tdvsurvey import engine
from tdvsurvey.common import ROOT, SURVEY, sha256, utc_now, write_json

LOG = logging.getLogger(__name__)
RUNS = ROOT / "runs"
ID_COLUMN = {"TESS": "tic", "Kepler": "kic", "K2": "epic"}
TTV_FLAG_OFFSET_D = 0.1
# Timing amplitudes reported in the literature that exceed the default window.
DOWNLOAD_SLOTS = 4
DOWNLOAD_ATTEMPTS = 6
BACKOFF_S = 20.0
LARGE_TTV_OFFSET_D = {"KOI-142 b": 0.7, "TOI-2535 b": 0.35, "TOI-216.02": 0.2}
PRIOR_FLOOR = 0.1
PERIOD_SEARCH_FRACTION = 0.003
PERIOD_MATCH = 5e-4
# Fallback search below the TLS period floor (see period_check).
BLS_OVERSAMPLING = 5  # trial periods per transit-duration phase drift
BLS_DURATION_FACTORS = (0.5, 0.75, 1.0, 1.5)


@dataclass(frozen=True)
class Spec:
    name: str
    mission: str
    target_id: int
    exptime: int
    pipeline: str
    segments: tuple
    ephemeris: engine.Ephemeris
    a_rs_prior: tuple | None = None
    max_timing_offset_d: float = 0.0

    @property
    def reduction(self) -> str:
        return f"{self.mission}_{self.exptime}"


@dataclass(frozen=True)
class Tables:
    """The frozen survey tables a specification is built from."""

    confirmed: pd.DataFrame
    planets: pd.DataFrame  # baseline/planets.csv
    controls: pd.DataFrame
    products: pd.DataFrame


def load_tables(survey: Path = SURVEY) -> Tables:
    return Tables(
        pd.read_csv(survey / "sample/confirmed.csv", low_memory=False),
        pd.read_csv(survey / "baseline/planets.csv"),
        pd.read_csv(survey / "controls/controls.csv"),
        pd.read_csv(survey / "baseline/products.csv.gz"),
    )


def _prior(row: pd.Series | None) -> tuple | None:
    """a/Rs from stellar mass and radius, else the catalog a/Rs."""
    if row is None:
        return None
    values = [row.get(k, np.nan) for k in ("st_rad", "st_mass")]
    errors = [row.get(k, np.nan) for k in ("st_raderr1", "st_masserr1")]
    prior = a_rs_from_star(row["pl_orbper"], *values, *errors)
    if prior:
        return prior
    ratio = row.get("pl_ratdor", np.nan)
    if np.isfinite(ratio) and ratio > 1:
        return float(ratio), float(PRIOR_FLOOR * ratio)
    return None


def _reduction(planet: pd.Series, products: pd.DataFrame) -> pd.DataFrame:
    """Products of the best like-for-like group, else of the largest group."""
    ids = {m: int(planet[c]) for m, c in ID_COLUMN.items() if pd.notna(planet[c])}
    mine = products[
        [ids.get(m) == t for m, t in zip(products.mission, products.target_id)]
    ]
    if mine.empty:
        raise LookupError(f"{planet.pl_name}: no photometry in the inventory")
    best = planet.get("best_group", "")
    if isinstance(best, str) and best:
        mission, exptime = best.split(":")
    else:
        counts = mine.groupby(["mission", "exptime"]).segment.nunique()
        mission, exptime = counts.idxmax()
    return mine[(mine.mission == mission) & (mine.exptime == int(exptime))]


def build_spec(name: str, tables: Tables) -> Spec:
    planet = tables.planets[tables.planets.pl_name == name]
    if planet.empty:
        raise LookupError(f"{name}: not in the baseline inventory")
    planet = planet.iloc[0]
    chosen = _reduction(planet, tables.products)
    catalog = tables.confirmed[tables.confirmed.pl_name == name]
    row = catalog.iloc[0] if len(catalog) else None
    if row is not None:
        ephemeris = engine.Ephemeris(
            float(row.pl_orbper), float(row.pl_tranmid), float(row.pl_trandur) / 24
        )
    else:
        control = tables.controls[tables.controls.signal == name].iloc[0]
        ephemeris = engine.Ephemeris(
            float(control.period),
            float(control.epoch_bjd),
            float(control.duration_d),
        )
    if not all(np.isfinite(list(asdict(ephemeris).values()))):
        raise LookupError(f"{name}: incomplete ephemeris")
    flagged = row is not None and row.get("ttv_flag", 0) == 1
    offset = LARGE_TTV_OFFSET_D.get(name, TTV_FLAG_OFFSET_D if flagged else 0.0)
    mission = chosen.mission.iloc[0]
    return Spec(
        name=name,
        mission=mission,
        target_id=int(chosen.target_id.iloc[0]),
        exptime=int(chosen.exptime.iloc[0]),
        pipeline=",".join(sorted(chosen.pipeline.unique())),
        segments=tuple(sorted(int(s) for s in chosen.segment.unique())),
        ephemeris=ephemeris,
        a_rs_prior=_prior(row),
        max_timing_offset_d=offset,
    )


@contextmanager
def star_lock(mission: str, target_id: int, directory: Path = ROOT / "data/locks"):
    """Serialize downloads of one star: planets of a system share its files."""
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / f"{mission}_{target_id}.lock").open("w") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


@contextmanager
def download_slot(
    directory: Path = ROOT / "data/locks",
    slots: int = DOWNLOAD_SLOTS,
    poll: float = 1.0,
):
    """Hold one of ``slots`` locks: MAST rejects many simultaneous requests."""
    directory.mkdir(parents=True, exist_ok=True)
    while True:
        for index in range(slots):
            handle = (directory / f"download_{index}.lock").open("w")
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                handle.close()
                continue
            with handle:
                yield
            return
        time.sleep(poll)


def with_backoff(function: Callable, sleep: Callable = time.sleep):
    """Call ``function``; wait and retry only while the archive says 429."""
    for attempt in range(DOWNLOAD_ATTEMPTS):
        try:
            return function()
        except Exception as error:
            if "429" not in str(error) or attempt == DOWNLOAD_ATTEMPTS - 1:
                raise
            wait = BACKOFF_S * 2**attempt
            LOG.warning("rate limited; retrying in %.0f s", wait)
            sleep(wait)


def fetch_files(spec: Spec) -> list[Path]:  # pragma: no cover - network
    """Download one extraction per segment from MAST (cached by lightkurve)."""
    with star_lock(spec.mission, spec.target_id), download_slot():
        return with_backoff(lambda: _download(spec))


def _download(spec: Spec) -> list[Path]:  # pragma: no cover - network
    import lightkurve as lk

    prefix = {"TESS": "TIC", "Kepler": "KIC", "K2": "EPIC"}[spec.mission]
    files = {}
    for author in spec.pipeline.split(","):
        # Preferred pipelines sort last so they overwrite the others.
        found = lk.search_lightcurve(
            f"{prefix} {spec.target_id}", author=author, exptime=spec.exptime
        )
        for index in range(len(found)):
            row = found[index]
            segment = int(str(row.mission[0]).split()[-1])
            name = str(row.table["target_name"][0])
            same_star = int("".join(filter(str.isdigit, name))) == spec.target_id
            if segment not in spec.segments or not same_star:
                continue
            curve = row.download(quality_bitmask="none")
            files.setdefault(
                (segment, str(row.table["productFilename"][0])),
                (
                    author,
                    Path(curve.filename),
                ),
            )
    chosen = {}
    for (segment, _), (author, path) in sorted(files.items()):
        preferred = author in ("SPOC", "EVEREST", "Kepler")
        current = chosen.get(segment)
        if current is None or (preferred and current[0] != author):
            chosen[segment] = (author, [path])
        elif current[0] == author:
            current[1].append(path)
    if not chosen:
        raise LookupError(f"{spec.name}: no files downloaded")
    return [p for _, paths in chosen.values() for p in paths]


def quicklook_revision() -> str:
    root = Path(quicklook.__file__).resolve().parent.parent
    done = subprocess.run(
        ["git", "-C", str(root), "rev-parse", "--short", "HEAD"],
        capture_output=True,
        text=True,
        check=False,
    )
    return done.stdout.strip() or "unknown"


def _oversampling(span_d: float, low: float, high: float) -> int | None:
    """Smallest oversampling that keeps TLS inside ``(low, high)``.

    TLS silently searches its full default grid when the requested window holds
    too few trial periods. Returns ``None`` when no TLS grid fits the window:
    TLS floors its grid at a Roche-limit period (about 0.6 d for a Sun-like
    star), so ultra-short periods have none.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for factor in (3, 10, 30, 100, 300, 1000, 3000):
            try:
                grid = period_grid(
                    1.0,
                    1.0,
                    span_d,
                    low,
                    high,
                    oversampling_factor=factor,
                    n_transits_min=1,
                )
            except ValueError:  # empty grid: the window is below the TLS floor
                return None
            if grid.size and grid.min() >= low and grid.max() <= high:
                return factor
    return None


def _tls_peak(time, flux, low: float, high: float, factor: int) -> tuple:
    found = transitleastsquares(time, flux, verbose=False).power(
        period_min=low,
        period_max=high,
        n_transits_min=1,
        oversampling_factor=factor,
        use_threads=1,
        show_progress_bar=False,
    )
    return float(found.period), float(found.T0), float(found.SDE)


def _bls_peak(time, flux, eph: engine.Ephemeris, low: float, high: float) -> tuple:
    """Box least squares over ``(low, high)``; it has no period floor."""
    span = float(np.ptp(time))
    step = eph.period * eph.duration_d / (span * BLS_OVERSAMPLING)
    periods = np.linspace(low, high, int(np.ceil((high - low) / step)) + 1)
    durations = [
        f * eph.duration_d for f in BLS_DURATION_FACTORS if f * eph.duration_d < low
    ]
    result = BoxLeastSquares(time, flux).power(periods, durations, objective="snr")
    power = np.asarray(result.power)
    best = int(np.argmax(power))
    spread = float(np.std(power))
    sde = (power[best] - float(np.mean(power))) / spread if spread > 0 else np.nan
    return float(result.period[best]), float(result.transit_time[best]), float(sde)


def period_check(light: engine.LightSet, eph: engine.Ephemeris) -> dict:
    """Search a narrow range around the catalog period, to catch wrong signals.

    TLS is used where its period grid reaches the window; below its floor
    (ultra-short periods) box least squares runs instead, and ``method`` says
    which one did.
    """
    flat = engine.flatten(light, eph, engine.Settings.window_durations, {})
    keep = np.isfinite(flat.time + flat.flux)
    time, flux = flat.time[keep], flat.flux[keep]
    low = eph.period * (1 - PERIOD_SEARCH_FRACTION)
    high = eph.period * (1 + PERIOD_SEARCH_FRACTION)
    factor = _oversampling(float(np.ptp(time)), low, high)
    if factor is None:
        method, (period, epoch, sde) = "bls", _bls_peak(time, flux, eph, low, high)
    else:
        method, (period, epoch, sde) = "tls", _tls_peak(time, flux, low, high, factor)
    return {
        "period": period,
        "epoch_bjd": epoch,
        "sde": sde if np.isfinite(sde) else None,
        "consistent": bool(abs(period / eph.period - 1) <= PERIOD_MATCH),
        "method": method,
    }


def _save_arrays(path: Path, light: engine.LightSet, flat: engine.LightSet) -> None:
    with h5py.File(path, "w") as data:
        data["time"] = light.time
        data["flux"] = light.flux
        data["error"] = light.error
        data["flux_flat"] = flat.flux
        data["error_flat"] = flat.error


def _fit_all(spec: Spec, light, settings: engine.Settings) -> dict:
    """Published ephemeris, TLS ephemeris (TESS) and per-transit timing."""
    linear = replace(settings, max_timing_offset_d=0.0)
    published = engine.analyze(light, spec.ephemeris, linear, spec.a_rs_prior)
    fits = {"published": published}
    check = period_check(light, spec.ephemeris)
    if spec.mission == "TESS" and check["consistent"]:
        tls = replace(
            spec.ephemeris, period=check["period"], epoch_bjd=check["epoch_bjd"]
        )
        fits["tls"] = engine.analyze(light, tls, linear, spec.a_rs_prior)
    primary = "published"
    if spec.max_timing_offset_d > 0:
        timed = replace(settings, max_timing_offset_d=spec.max_timing_offset_d)
        fits["timed"] = engine.analyze(light, spec.ephemeris, timed, spec.a_rs_prior)
        primary = "timed"
    return {"fits": fits, "primary": primary, "period_check": check}


def relative_to_root(path: str | Path) -> str:
    """Repository-relative form of a path given as relative or absolute."""
    return str(Path(path).resolve().relative_to(ROOT.resolve()))


def run_directory(spec: Spec, root: Path, settings: engine.Settings) -> Path:
    name = spec.name.replace(" ", "_").replace("/", "-")
    return Path(root) / name / f"{spec.reduction}_{settings.flux_type}"


def run(
    spec: Spec,
    root: Path = RUNS,
    settings: engine.Settings | None = None,
    fetch: Callable = fetch_files,
) -> Path:
    """Fit and save one planet. Completed runs are kept; failures are retried."""
    settings = settings or engine.Settings()
    out = run_directory(spec, root, settings)
    done = out / "run.json"
    if done.exists() and '"status": "fitted"' in done.read_text():
        return out
    out.mkdir(parents=True, exist_ok=True)
    handler = logging.FileHandler(out / "run.log", mode="w")
    LOG.addHandler(handler)
    LOG.setLevel(logging.INFO)
    record = {
        "spec": asdict(spec),
        "settings": asdict(settings),
        "quicklook_revision": quicklook_revision(),
        "started_utc": utc_now(),
        "command": f"python -m tdvsurvey.search --planet '{spec.name}'",
    }
    try:
        LOG.info("%s %s", spec.name, spec.reduction)
        files = fetch(spec)
        record["inputs"] = [{"file": Path(f).name, "sha256": sha256(f)} for f in files]
        light = engine.read_light_set(files, settings.flux_type)
        record["segments"] = [asdict(s) for s in light.segments]
        outcome = _fit_all(spec, light, settings)
        primary = outcome["fits"][outcome["primary"]]
        _save_arrays(out / "lightcurve.h5", light, primary.flat)
        record.update(
            status="fitted",
            primary=outcome["primary"],
            period_check=outcome["period_check"],
            fits={k: engine.record(v) for k, v in outcome["fits"].items()},
            offsets_d={str(k): v for k, v in primary.offsets.items()},
        )
        LOG.info("%s", primary.result.reason)
    except Exception as error:  # noqa: BLE001 - every failure belongs in the search ledger
        record.update(status="failed", error=f"{type(error).__name__}: {error}")
        LOG.error("%s", traceback.format_exc())
    finally:
        LOG.removeHandler(handler)
        handler.close()
    record["finished_utc"] = utc_now()
    write_json(_jsonable(record), done)
    return out


def _jsonable(value):
    """Replace non-finite numbers with null so the record stays valid JSON."""
    if isinstance(value, dict):
        return {k: _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value
