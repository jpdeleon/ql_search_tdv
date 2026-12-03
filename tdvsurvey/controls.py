"""Step 2: build the literature control list and resolve mission identifiers."""

import argparse
import logging
import re
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from tdvsurvey.common import (
    ROOT,
    SURVEY,
    setup_logging,
    sha256,
    tap_query,
    utc_now,
    write_csv,
    write_json,
)

LOG = logging.getLogger(__name__)
BKJD_OFFSET = 2454833
MATCH_RADIUS_ARCSEC = 4.0
PERIOD_TOLERANCE = 1e-3
GALLERY_CONTROLS = ("TOI-1355 b", "TOI-1518 b", "WASP-33 b")
QUERIES = {
    "koi": "SELECT kepid, kepoi_name, kepler_name, koi_period, ra, dec, "
    "koi_time0bk, koi_duration FROM cumulative ORDER BY kepoi_name",
    "k2": "SELECT pl_name, hostname, epic_hostname, ra, dec, pl_orbper "
    "FROM k2pandc WHERE default_flag = 1 ORDER BY pl_name",
}
# Literature planet letters that the archive lists by TOI number. TOI-216 b is the
# inner, 17-day planet (TOI-216.02) and c the outer one (TOI-216.01).
ALIASES = {"TOI-216 b": "TOI-216.02", "TOI-216 c": "TOI-216.01"}
NON_TRANSIT_ROLES = {
    "reference_only": "non_transit_reference",
    "source_comment": "source_comment",
}


@dataclass(frozen=True)
class Catalogs:
    confirmed: pd.DataFrame
    koi: pd.DataFrame
    k2: pd.DataFrame


def _key(name: object) -> str:
    return re.sub(r"[\s\-_]", "", str(name)).lower()


def _number(value: object) -> float:
    digits = re.search(r"\d+", str(value))
    return float(digits.group()) if digits else np.nan


def _same_period(a: float, b: float) -> bool:
    return bool(abs(a - b) <= PERIOD_TOLERANCE * abs(b))


def _by_position(table: pd.DataFrame, ra: float, dec: float, period: float):
    """Rows within the match radius whose period agrees."""
    dra = (table.ra - ra) * np.cos(np.radians(dec))
    near = np.hypot(dra, table.dec - dec) * 3600 <= MATCH_RADIUS_ARCSEC
    found = table[near]
    column = "koi_period" if "koi_period" in found else "pl_orbper"
    return found[[_same_period(p, period) for p in found[column]]]


def _mission_id(planet, table: pd.DataFrame, name_column: str, id_column: str):
    named = table[table[name_column].map(_key) == _key(planet.pl_name)]
    if len(named):
        return _number(named.iloc[0][id_column]), "name"
    near = _by_position(table, planet.ra, planet.dec, planet.pl_orbper)
    if len(near):
        return _number(near.iloc[0][id_column]), "coordinates+period"
    return np.nan, ""


def identify(catalogs: Catalogs) -> pd.DataFrame:
    """KIC, EPIC and TIC for every confirmed planet, with the matching method."""
    rows = []
    for planet in catalogs.confirmed.itertuples():
        kic, kic_method = _mission_id(planet, catalogs.koi, "kepler_name", "kepid")
        epic, epic_method = _mission_id(planet, catalogs.k2, "pl_name", "epic_hostname")
        rows.append(
            {
                "pl_name": planet.pl_name,
                "hostname": planet.hostname,
                "tic": _number(planet.tic_id),
                "kic": kic,
                "kic_method": kic_method,
                "epic": epic,
                "epic_method": epic_method,
            }
        )
    frame = pd.DataFrame(rows)
    return frame.astype({c: "Int64" for c in ("tic", "kic", "epic")})


def _koi_rows(koi: pd.DataFrame, name: str) -> pd.DataFrame:
    """Rows for ``KOI-120.01``, ``KOI-984``, ``KIC 4862625`` or a Kepler name."""
    named = koi[koi.kepler_name.map(_key) == _key(name)]
    if len(named):
        return named
    kic = re.fullmatch(r"kic(\d+)b?", _key(name))
    if kic:
        return koi[koi.kepid == int(kic.group(1))]
    match = re.fullmatch(r"koi(\d+)(\.\d+)?", _key(name))
    if not match:
        return koi.iloc[0:0]
    prefix = f"K{int(match.group(1)):05d}{match.group(2) or '.'}"
    return koi[koi.kepoi_name.str.startswith(prefix)]


def _resolve(catalogs: Catalogs, names: Iterable[str]) -> list[tuple]:
    """(signal, status) pairs for the first name or alias that matches."""
    confirmed = catalogs.confirmed
    names = list(names)
    names += [ALIASES[n] for n in names if n in ALIASES]
    for name in names:
        for column in ("pl_name", "hostname"):
            found = confirmed[confirmed[column].map(_key) == _key(name)]
            if len(found):
                return [(p, "resolved") for p in found.pl_name]
    for name in names:
        found = _koi_rows(catalogs.koi, name)
        if len(found):
            out = []
            for row in found.itertuples():
                match = _by_position(confirmed, row.ra, row.dec, row.koi_period)
                if len(match):
                    out.append((match.pl_name.iloc[0], "resolved"))
                else:
                    number = row.kepoi_name[1:].lstrip("0")
                    out.append((f"KOI-{number}", "resolved_candidate"))
            return out
    return []


def _entries(catalogs: Catalogs, agol, published, gallery) -> list[dict]:
    entries = []
    for row in agol.itertuples():
        aliases = [] if pd.isna(row.aliases) else str(row.aliases).split(";")
        names = [row.target, *(a.strip() for a in aliases)]
        # A planet-level alias is more specific than a host name.
        names.sort(key=lambda n: not re.search(r"( [b-i]|\.\d+)$", n))
        if row.review_role in NON_TRANSIT_ROLES:
            found = [(row.target, NON_TRANSIT_ROLES[row.review_role])]
        else:
            found = _resolve(catalogs, names) or [(row.target, "unmatched")]
        entries += [
            {"signal": s, "status": st, "source": "agol2025", "role": row.review_role}
            for s, st in found
        ]
    extra = [(p, "published") for p in published.planet]
    extra += [(p, "gallery") for p in gallery]
    for name, source in extra:
        for signal, status in _resolve(catalogs, [name]) or [(name, "unmatched")]:
            entries.append(
                {"signal": signal, "status": status, "source": source, "role": ""}
            )
    return entries


def _ephemeris(catalogs: Catalogs, ids: pd.DataFrame, signal: str) -> dict:
    planet = catalogs.confirmed[catalogs.confirmed.pl_name == signal]
    if len(planet):
        p = planet.iloc[0]
        i = ids[ids.pl_name == signal].iloc[0]
        return {
            "kic": i.kic,
            "epic": i.epic,
            "tic": i.tic,
            "period": p.pl_orbper,
            "epoch_bjd": p.get("pl_tranmid", np.nan),
            "duration_d": p.get("pl_trandur", np.nan) / 24,
        }
    koi = _koi_rows(catalogs.koi, signal)
    if len(koi) == 1:
        k = koi.iloc[0]
        return {
            "kic": k.kepid,
            "period": k.koi_period,
            "epoch_bjd": BKJD_OFFSET + k.koi_time0bk,
            "duration_d": k.koi_duration / 24,
        }
    return {}


def build(
    catalogs: Catalogs,
    agol: pd.DataFrame,
    published: pd.DataFrame,
    gallery: Iterable[str],
) -> pd.DataFrame:
    """One row per planet signal, merging review, published and gallery entries."""
    ids = identify(catalogs)
    entries = pd.DataFrame(
        _entries(catalogs, agol, published, gallery),
        columns=["signal", "status", "source", "role"],
    )
    literature = {}
    for row in published.to_dict("records"):
        for signal, _ in _resolve(catalogs, [row["planet"]]) or [(row["planet"], "")]:
            literature[signal] = {k: v for k, v in row.items() if k != "planet"}
    rows = []
    for signal, group in entries.groupby("signal", sort=True):
        paper = literature.get(signal, {})
        rows.append(
            {
                "signal": signal,
                "status": group.status.iloc[0],
                "sources": ";".join(sorted(set(group.source))),
                "review_role": ";".join(sorted(set(group.role) - {""})),
                **_ephemeris(catalogs, ids, signal),
                **paper,
                "in_tdv_denominator": bool(paper.get("in_tdv_denominator", False)),
            }
        )
    columns = ["kic", "epic", "tic", "period", "epoch_bjd", "duration_d", "observable"]
    frame = pd.DataFrame(rows)
    for column in columns:
        if column not in frame:
            frame[column] = np.nan
    return frame.astype({c: "Int64" for c in ("kic", "epic", "tic")})


def is_control(
    table: pd.DataFrame,
    pl_name: str,
    period: float = np.nan,
    tic: object = None,
    kic: object = None,
    epic: object = None,
) -> bool:
    """True if a planet is a control, by name or by star identifier and period."""
    if (table.signal.map(_key) == _key(pl_name)).any():
        return True
    for column, value in (("tic", tic), ("kic", kic), ("epic", epic)):
        if value is None or pd.isna(value):
            continue
        same_star = table[(table[column] == value).fillna(False)]
        if any(_same_period(period, p) for p in same_star.period.dropna()):
            return True
    return False


def run(
    out: Path,
    sample_dir: Path,
    agol_path: Path,
    published_path: Path,
    fetch: Callable = tap_query,
) -> pd.DataFrame:
    out = Path(out)
    tables, manifest = {}, {"inputs": {}, "catalogs": {}}
    for name, query in QUERIES.items():
        path = out / f"{name}_catalog.csv"
        retrieved = utc_now()
        tables[name] = fetch(query)
        write_csv(tables[name], path)
        manifest["catalogs"][name] = {
            "query": query,
            "retrieved_utc": retrieved,
            "rows": len(tables[name]),
            "sha256": sha256(path),
        }
    inputs = {
        "confirmed": Path(sample_dir) / "confirmed.csv",
        "agol2025": Path(agol_path),
        "published": Path(published_path),
    }
    manifest["inputs"] = {k: sha256(v) for k, v in inputs.items()}
    catalogs = Catalogs(
        pd.read_csv(inputs["confirmed"], low_memory=False),
        tables["koi"],
        tables["k2"],
    )
    table = build(
        catalogs,
        pd.read_csv(inputs["agol2025"]),
        pd.read_csv(inputs["published"]),
        GALLERY_CONTROLS,
    )
    write_csv(identify(catalogs), out / "identifiers.csv")
    write_csv(table, out / "controls.csv")
    write_json(manifest, out / "manifest.json")
    return table


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=SURVEY / "controls")
    parser.add_argument("--sample", type=Path, default=SURVEY / "sample")
    parser.add_argument(
        "--agol", type=Path, default=ROOT / "catalog/agol2025_targets.csv"
    )
    parser.add_argument(
        "--published", type=Path, default=ROOT / "catalog/published_tdv.csv"
    )
    args = parser.parse_args(argv)
    setup_logging()
    table = run(args.out, args.sample, args.agol, args.published)
    LOG.info("%d control signals", len(table))
    LOG.info("%s", table.status.value_counts().to_string())
    LOG.info("in TDV recovery denominator: %d", table.in_tdv_denominator.sum())


if __name__ == "__main__":
    main()
