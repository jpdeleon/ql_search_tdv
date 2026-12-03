"""Step 3: inventory MAST light curves and measure the available baseline.

Coverage here is predicted from each product's time bounds. Gaps inside a
segment are only known once the file is read; ``measured_transits`` does that
for the search step.
"""

import argparse
import logging
import re
import time
from collections.abc import Callable
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
import pandas as pd
from astropy.io import fits

from tdvsurvey.common import (
    ROOT,
    SURVEY,
    setup_logging,
    sha256,
    utc_now,
    write_csv,
    write_json,
)

LOG = logging.getLogger(__name__)
MJD_OFFSET = 2400000.5
DAYS_PER_YEAR = 365.25
QUALIFY_BASELINE_D = 365.25
SEPARATED_D = 180.0  # visits closer than this count as one independent epoch
PRIORITY_EPOCHS = 3
BATCH = 50  # larger name lists stall the MAST service
RETRIES = 4
COLLECTIONS = ["TESS", "HLSP", "Kepler", "K2"]
PROVENANCE = ["SPOC", "TESS-SPOC", "Kepler", "K2", "EVEREST"]
MISSIONS = {"tic": "TESS", "kic": "Kepler", "epic": "K2"}
NAME_FORMAT = {"tic": "{}", "kic": "kplr{:09d}", "epic": "ktwo{:09d}"}
# Preferred extraction first.
PIPELINES = {
    "TESS": ("SPOC", "TESS-SPOC"),
    "Kepler": ("Kepler",),
    "K2": ("EVEREST", "K2"),
}
KEPLER_REFERENCE = (
    "https://archive.stsci.edu/missions/kepler/lightcurves/0099/009941662"
)
KEPLER_STAMPS = (
    "2009131105131",
    "2009166043257",
    "2009259160929",
    "2009350155506",
    "2010078095331",
    "2010174085026",
    "2010265121752",
    "2010355172524",
    "2011073133259",
    "2011177032512",
    "2011271113734",
    "2012004120508",
    "2012088054726",
    "2012179063303",
    "2012277125453",
    "2013011073258",
    "2013098041711",
    "2013131215648",
)
PRODUCT_COLUMNS = [
    "mission",
    "target_id",
    "segment",
    "pipeline",
    "exptime",
    "t_start",
    "t_stop",
    "obs_id",
]


def mast_query(names: list[str]) -> pd.DataFrame:  # pragma: no cover - network
    """Time-series observations of the named targets."""
    from astroquery.mast import Observations

    for attempt in range(1, RETRIES + 1):
        try:
            table = Observations.query_criteria(
                target_name=names,
                dataproduct_type="timeseries",
                obs_collection=COLLECTIONS,
                provenance_name=PROVENANCE,
            )
            return table.to_pandas() if len(table) else pd.DataFrame()
        except Exception as error:  # archive errors vary; retry
            if attempt == RETRIES:
                raise
            LOG.warning("MAST query failed (%s); retry %d", error, attempt)
            time.sleep(10 * attempt)
    raise AssertionError("unreachable")


def query_archive(
    ids: pd.DataFrame, query: Callable, batch: int = BATCH
) -> pd.DataFrame:
    frames = []
    for column in MISSIONS:
        values = sorted(ids[column].dropna().astype(int).unique())
        names = [NAME_FORMAT[column].format(v) for v in values]
        for start in range(0, len(names), batch):
            frames.append(query(names[start : start + batch]))
            LOG.info("%s: %d/%d", column, min(start + batch, len(names)), len(names))
    frames = [f for f in frames if len(f)]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _classify(row) -> str | None:
    """Mission of a single-segment light curve product, else None."""
    obs_id, provenance = str(row.obs_id), row.provenance_name
    if row.obs_collection == "Kepler":
        return "Kepler" if "_lc_Q" in obs_id or "_sc_Q" in obs_id else None
    if row.obs_collection == "K2" or provenance == "EVEREST":
        return "K2"
    multi_sector = len(re.findall(r"-s\d{4}", obs_id)) > 1
    if row.obs_collection == "TESS" and provenance == "SPOC":
        single = not multi_sector and obs_id.endswith(("-s", "_fast"))
        return "TESS" if single else None
    if provenance == "TESS-SPOC":
        return None if multi_sector else "TESS"
    return None


def parse_products(raw: pd.DataFrame, quarters: pd.DataFrame) -> pd.DataFrame:
    """One row per star, mission segment, pipeline and cadence, in BJD."""
    rows = []
    for obs in raw.itertuples():
        mission = _classify(obs)
        if mission is None:
            continue
        base = {
            "mission": mission,
            "target_id": int(re.search(r"\d+", str(obs.target_name)).group()),
            "pipeline": obs.provenance_name,
            "exptime": round(obs.t_exptime),
            "obs_id": obs.obs_id,
        }
        if mission == "Kepler":
            # The suffix has one digit per quarter; non-zero means data exist.
            mask = str(obs.obs_id).rsplit("_Q", 1)[1]
            first = int(quarters.quarter.max()) + 1 - len(mask)
            have = {first + i for i, digit in enumerate(mask) if digit != "0"}
            for q in quarters[quarters.quarter.isin(have)].itertuples():
                rows.append(
                    {
                        **base,
                        "segment": q.quarter,
                        "t_start": q.t_start,
                        "t_stop": q.t_stop,
                    }
                )
        else:
            rows.append(
                {
                    **base,
                    "segment": int(obs.sequence_number),
                    "t_start": obs.t_min + MJD_OFFSET,
                    "t_stop": obs.t_max + MJD_OFFSET,
                }
            )
    frame = pd.DataFrame(rows, columns=PRODUCT_COLUMNS)
    return frame.drop_duplicates(
        ["mission", "target_id", "segment", "pipeline", "exptime"]
    ).sort_values(["mission", "target_id", "segment", "pipeline", "exptime"])


def select_extractions(products: pd.DataFrame) -> pd.DataFrame:
    """One extraction per mission segment and cadence."""
    rank = [
        PIPELINES[m].index(p) if p in PIPELINES[m] else len(PIPELINES[m])
        for m, p in zip(products.mission, products.pipeline)
    ]
    ordered = products.assign(_rank=rank).sort_values("_rank", kind="stable")
    chosen = ordered.drop_duplicates(["mission", "segment", "exptime"])
    return chosen.drop(columns="_rank").sort_values("t_start")


def predicted_transits(
    t_start: float, t_stop: float, period: float, epoch: float, duration: float
) -> int:
    """Transits whose ingress and egress both fall inside the segment."""
    if not all(np.isfinite([period, epoch, duration])) or period <= 0:
        return 0
    first = np.ceil((t_start + duration / 2 - epoch) / period)
    last = np.floor((t_stop - duration / 2 - epoch) / period)
    return int(max(last - first + 1, 0))


def measured_transits(
    time, period: float, epoch: float, duration: float, window: float = 0.25
) -> list[int]:
    """Epoch numbers with data around both ingress and egress.

    ``window`` is the half-width searched at each contact, as a fraction of the
    duration; at least one cadence must fall on each side of the contact.
    """
    time = np.sort(np.asarray(time, dtype=float))
    cycles = np.rint((time - epoch) / period)
    offset = time - (epoch + cycles * period)
    half, width = duration / 2, window * duration
    covered = set(np.unique(cycles))
    for contact in (-half, half):
        before = (offset >= contact - width) & (offset < contact)
        after = (offset >= contact) & (offset <= contact + width)
        covered &= set(cycles[before]) & set(cycles[after])
    return sorted(int(c) for c in covered)


def _independent(times: np.ndarray) -> int:
    """Number of epochs at least ``SEPARATED_D`` apart."""
    count, last = 0, -np.inf
    for t in np.sort(times):
        if t - last >= SEPARATED_D:
            count, last = count + 1, t
    return count


def summarize(planet: pd.Series, products: pd.DataFrame) -> dict:
    """Coverage and screening status of one planet from its star's products."""
    row = {"pl_name": planet["pl_name"]}
    for column, mission in MISSIONS.items():
        row[column] = planet[column]
        subset = products[products.mission == mission]
        row[f"n_{mission.lower()}"] = subset.segment.nunique()
    row.update(
        best_group="", best_epochs=0, best_baseline_yr=0.0, total_baseline_yr=0.0
    )
    ephemeris = [planet["period"], planet["epoch_bjd"], planet["duration_d"]]
    if not all(np.isfinite(pd.to_numeric(pd.Series(ephemeris), errors="coerce"))):
        return {**row, "screen": "no_ephemeris"}
    if products.empty:
        return {**row, "screen": "no_products"}
    chosen = select_extractions(products)
    n = [
        predicted_transits(s.t_start, s.t_stop, *map(float, ephemeris))
        for s in chosen.itertuples()
    ]
    covered = chosen.assign(n=n, t_mid=(chosen.t_start + chosen.t_stop) / 2)
    covered = covered[covered.n > 0]
    if covered.empty:
        return {**row, "screen": "no_transit_coverage"}
    row["total_baseline_yr"] = round(float(np.ptp(covered.t_mid)) / DAYS_PER_YEAR, 3)
    groups = []
    for (mission, exptime), group in covered.groupby(["mission", "exptime"]):
        span = float(np.ptp(group.t_mid))
        groups.append(
            (
                span >= QUALIFY_BASELINE_D,
                _independent(group.t_mid.to_numpy()),
                round(span / SEPARATED_D),  # comparable spans tie
                # Prefer 120 s, then longer; 20/60 s files are far larger.
                -exptime if exptime >= 120 else -np.inf,
                span,
                f"{mission}:{exptime}",
            )
        )
    qualifies, epochs, _, _, span, name = max(groups)
    row.update(
        best_group=name,
        best_epochs=epochs,
        best_baseline_yr=round(span / DAYS_PER_YEAR, 3),
    )
    if not qualifies:
        return {**row, "screen": "short_baseline"}
    return {**row, "screen": "priority" if epochs >= PRIORITY_EPOCHS else "qualifies"}


def planet_table(
    confirmed: pd.DataFrame, ids: pd.DataFrame, controls: pd.DataFrame
) -> pd.DataFrame:
    """Every confirmed planet plus control candidates, with ephemerides in days."""
    table = confirmed.merge(ids[["pl_name", "tic", "kic", "epic"]], on="pl_name")
    table = table.assign(duration_d=table.pl_trandur / 24).rename(
        columns={"pl_orbper": "period", "pl_tranmid": "epoch_bjd"}
    )
    extra = controls[controls.status == "resolved_candidate"].rename(
        columns={"signal": "pl_name"}
    )
    columns = ["pl_name", "tic", "kic", "epic", "period", "epoch_bjd", "duration_d"]
    return pd.concat([table[columns], extra[columns]], ignore_index=True)


def quarter_table(paths: list[Path]) -> pd.DataFrame:
    rows = []
    for path in paths:
        header, ext = fits.getheader(path), fits.getheader(path, 1)
        reference = ext["BJDREFI"] + ext.get("BJDREFF", 0)
        rows.append(
            {
                "quarter": int(header["QUARTER"]),
                "t_start": reference + ext["TSTART"],
                "t_stop": reference + ext["TSTOP"],
            }
        )
    return pd.DataFrame(rows).sort_values("quarter", ignore_index=True)


def download_quarters(directory: Path) -> pd.DataFrame:  # pragma: no cover - network
    """Quarter bounds measured from the long-cadence files of one reference star."""
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for stamp in KEPLER_STAMPS:
        path = directory / f"kplr009941662-{stamp}_llc.fits"
        if not path.exists():
            urlretrieve(f"{KEPLER_REFERENCE}/{path.name}", path)
        paths.append(path)
    return quarter_table(paths)


def run(
    out: Path,
    planets: pd.DataFrame,
    quarters: pd.DataFrame,
    query: Callable = mast_query,
) -> pd.DataFrame:
    out = Path(out)
    retrieved = utc_now()
    products = parse_products(query_archive(planets, query), quarters)
    empty = products.iloc[0:0]
    by_star = {key: group for key, group in products.groupby(["mission", "target_id"])}
    rows = []
    for _, planet in planets.iterrows():
        mine = [
            by_star[(mission, int(planet[column]))]
            for column, mission in MISSIONS.items()
            if pd.notna(planet[column]) and (mission, int(planet[column])) in by_star
        ]
        rows.append(summarize(planet, pd.concat(mine) if mine else empty))
    summary = pd.DataFrame(rows)
    summary = summary.astype({c: "Int64" for c in MISSIONS})
    write_csv(products, out / "products.csv.gz")
    write_csv(summary, out / "planets.csv")
    write_csv(quarters, out / "kepler_quarters.csv")
    write_json(
        {
            "source": "MAST CAOM time-series observations",
            "retrieved_utc": retrieved,
            "coverage": "predicted from product time bounds",
            "planets": len(summary),
            "products": len(products),
            "sha256": {
                n: sha256(out / n)
                for n in ("products.csv.gz", "planets.csv", "kepler_quarters.csv")
            },
        },
        out / "manifest.json",
    )
    return summary


def main(argv: list[str] | None = None) -> None:  # pragma: no cover - network
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=SURVEY / "baseline")
    parser.add_argument("--data", type=Path, default=ROOT / "data/kepler/9941662")
    args = parser.parse_args(argv)
    setup_logging()
    planets = planet_table(
        pd.read_csv(SURVEY / "sample/confirmed.csv", low_memory=False),
        pd.read_csv(SURVEY / "controls/identifiers.csv"),
        pd.read_csv(SURVEY / "controls/controls.csv"),
    )
    summary = run(args.out, planets, download_quarters(args.data))
    LOG.info("%s", summary.screen.value_counts().to_string())


if __name__ == "__main__":
    main()
