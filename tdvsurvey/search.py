"""Step 5: run the planet search and keep the ledger of every queried planet."""

import argparse
import json
import logging
from functools import partial
from pathlib import Path

import pandas as pd

from tdvsurvey import controls, pool, runner
from tdvsurvey.common import SURVEY, setup_logging, write_csv, write_json

LOG = logging.getLogger(__name__)
# Historical gallery leads listed in the README, reinspected first.
LEADS = ("WASP-167 b", "HAT-P-70 b", "XO-6 b")
SEARCHABLE = ("priority", "qualifies")
DEFAULT_WORKERS = 12  # keeps concurrent MAST downloads modest
FIT_COLUMNS = (
    "n_segments",
    "baseline_yr",
    "db_dt",
    "db_dt_err",
    "dt14_dt_min_yr",
    "dt14_dt_err_min_yr",
    "duration_sigma",
    "delta_bic",
    "is_candidate",
)


def _run_row(path: Path) -> dict:
    saved = json.loads(path.read_text())
    spec = saved["spec"]
    row = {
        "pl_name": spec["name"],
        "stage": saved["status"],
        "mission": spec.get("mission"),
        "exptime": spec.get("exptime"),
        "run_directory": str(path.parent),
    }
    if saved["status"] != "fitted":
        return {**row, "detail": saved.get("error", "")}
    fit = saved["fits"][saved["primary"]]
    check = saved["period_check"]
    return {
        **row,
        "fit": saved["primary"],
        "period_consistent": check["consistent"],
        "sde": check["sde"],
        **{k: fit[k] for k in FIT_COLUMNS},
        "fit_flags": ";".join(fit["flags"]),
        "detail": fit["reason"],
    }


def ledger(tables: runner.Tables, runs: Path) -> pd.DataFrame:
    """One row per queried planet: why it was skipped or what its fit gave."""
    results = {
        row["pl_name"]: row
        for row in (_run_row(p) for p in sorted(Path(runs).glob("*/*_pdcsap/run.json")))
    }
    catalog = tables.confirmed.set_index("pl_name")
    rows = []
    for planet in tables.planets.itertuples():
        period = (
            catalog.pl_orbper.get(planet.pl_name)
            if planet.pl_name in catalog.index
            else float("nan")
        )
        base = {"pl_name": planet.pl_name, "screen": planet.screen}
        is_control = controls.is_control(
            tables.controls.assign(signal=tables.controls.signal.astype(str)),
            planet.pl_name,
            period,
            planet.tic,
            planet.kic,
            planet.epic,
        )
        if is_control:
            rows.append({**base, "stage": "control"})
        elif planet.pl_name in results:
            rows.append({**base, **results[planet.pl_name]})
        else:
            stage = "pending" if planet.screen in SEARCHABLE else planet.screen
            rows.append({**base, "stage": stage})
    frame = pd.DataFrame(rows)
    for column in ("is_candidate", *FIT_COLUMNS[:-1]):
        if column not in frame:
            frame[column] = None
    return frame


def queue(
    table: pd.DataFrame,
    first: tuple = LEADS,
    only: tuple = (),
    limit: int | None = None,
) -> list[str]:
    """Planets still to fit: named leads, then priority coverage, then the rest."""
    todo = table[table.stage.isin(["pending", "failed"])]
    if only:
        todo = todo[todo.pl_name.isin(only)]
    rank = todo.assign(
        lead=~todo.pl_name.isin(first), tier=todo.screen != "priority"
    ).sort_values(["lead", "tier", "pl_name"])
    return list(rank.pl_name[:limit])


def run_planet(name: str, tables: runner.Tables, runs: Path) -> tuple[str, str]:
    try:
        out = runner.run(runner.build_spec(name, tables), runs)
    except LookupError as error:
        directory = Path(runs) / name.replace(" ", "_")
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "spec_error.txt").write_text(f"{error}\n")
        return name, "failed"
    status = json.loads((out / "run.json").read_text())["status"]
    LOG.info("%s: %s", name, status)
    return name, status


def accounting(table: pd.DataFrame) -> dict:
    counts = {"queried": len(table)}
    counts.update({k: int(v) for k, v in table.stage.value_counts().items()})
    counts["flagged"] = int((table.is_candidate == True).sum())
    return counts


def main(argv: list[str] | None = None) -> None:  # pragma: no cover - full run
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--planet", action="append", default=[], help="repeatable")
    parser.add_argument("--targets", type=Path, help="CSV with a pl_name column")
    parser.add_argument("--limit", type=int, help="fit at most this many planets")
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    parser.add_argument("--runs", type=Path, default=runner.RUNS / "search")
    parser.add_argument("--out", type=Path, default=SURVEY / "search")
    parser.add_argument("--ledger-only", action="store_true")
    args = parser.parse_args(argv)
    setup_logging()
    pool.lower_priority()
    tables = runner.load_tables()
    only = tuple(args.planet)
    if args.targets:
        only += tuple(pd.read_csv(args.targets).pl_name)
    if not args.ledger_only:
        names = queue(ledger(tables, args.runs), only=only, limit=args.limit)
        LOG.info("%d planets to fit", len(names))
        pool.run_all(
            partial(run_planet, tables=tables, runs=args.runs), names, args.workers
        )
    table = ledger(tables, args.runs)
    table["run_directory"] = table.get("run_directory", pd.Series(dtype=str)).map(
        lambda p: str(Path(p).relative_to(runner.ROOT)) if isinstance(p, str) else p
    )
    write_csv(table, args.out / "ledger.csv")
    write_json(accounting(table), args.out / "accounting.json")
    LOG.info("%s", accounting(table))


if __name__ == "__main__":
    main()
