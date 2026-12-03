"""Step 8: literature novelty record, dispositions and the ranked table.

The ADS search records what was found. Whether a signal is new is a human
decision entered in ``survey/rank/reviews.csv``; nothing is promoted without it.
"""

import argparse
import json
import logging
import os
from collections.abc import Callable
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

from tdvsurvey import baseline, runner
from tdvsurvey.common import SURVEY, setup_logging, utc_now, write_csv, write_json

LOG = logging.getLogger(__name__)
ADS_URL = "https://api.adsabs.harvard.edu/v1/search/query"
ADS_ROWS = 25
PHRASES = (
    "transit duration",
    "impact parameter",
    "nodal precession",
    "disappearing transit",
)
DECISIONS = (
    "pending",
    "new",
    "published",
    "previously_proposed",
    "unresolved_identity",
)
REVIEWED_ELSEWHERE = {
    "published": "published_detection",
    "previously_proposed": "previously_proposed",
    "unresolved_identity": "unresolved_identity",
}
MIN_EPOCHS = 3
EPHEMERIS_REFERENCE = "NASA Exoplanet Archive pscomppars"


def ads_query(planet: str, host: str, aliases: list[str]) -> str:
    names = [planet, planet.replace(" ", ""), host, *aliases]
    unique = list(dict.fromkeys(n for n in names if n))
    who = " OR ".join(f'full:"{n}"' for n in unique)
    what = " OR ".join(f'full:"{p}"' for p in PHRASES)
    return f"({who}) AND ({what})"


def literature_search(query: str, token: str, opener: Callable = urlopen) -> dict:
    """ADS full-text search; returns the date, query and references."""
    url = f"{ADS_URL}?" + urlencode(
        {"q": query, "fl": "bibcode,title,year", "rows": ADS_ROWS, "sort": "date desc"}
    )
    request = Request(url, headers={"Authorization": f"Bearer {token}"})
    with opener(request, timeout=60) as response:
        body = json.load(response)["response"]
    return {
        "searched_utc": utc_now(),
        "query": query,
        "n_found": body["numFound"],
        "references": [
            {
                "bibcode": d["bibcode"],
                "title": (d.get("title") or [""])[0],
                "year": d.get("year", ""),
            }
            for d in body["docs"]
        ],
    }


def read_reviews(path: Path) -> pd.DataFrame:
    if not Path(path).exists():
        return pd.DataFrame(columns=["pl_name", "decision", "reviewer", "note"])
    reviews = pd.read_csv(path)
    unknown = sorted(set(reviews.decision) - set(DECISIONS))
    if unknown:
        raise ValueError(f"Unknown review decisions: {', '.join(unknown)}")
    return reviews


def classify(row: dict) -> tuple:
    """(disposition, evidence tier); tiers 1-2 are ranked leads, 3 is separate."""
    if row["stage"] == "failed":
        return "fit_failed", None
    if row["stage"] != "fitted":
        return row["stage"], None
    if row.get("decision") in REVIEWED_ELSEWHERE:
        return REVIEWED_ELSEWHERE[row["decision"]], None
    if row.get("duration_significant") is not True:
        return "no_significant_duration_trend", None
    survives = row.get("survives")
    if survives is None or pd.isna(survives):
        return "unchallenged_lead", 3
    if row.get("n_seasons", 0) <= 2:
        return "two_epoch_lead", 3
    if not survives:
        return "reduction_sensitive_lead", 3
    consistent = row.get("independent_consistent") is True
    tier = 1 if consistent and row["n_seasons"] >= MIN_EPOCHS else 2
    new = row.get("decision") == "new"
    return ("new_candidate" if new else "lead_pending_review"), tier


def order(table: pd.DataFrame) -> pd.DataFrame:
    """Rank by tier, then |dT14/dt|/sigma, then dBIC, then name."""
    outcomes = [classify(row) for row in table.to_dict("records")]
    ranked = table.assign(
        disposition=[o[0] for o in outcomes],
        tier=pd.array([o[1] for o in outcomes], dtype="Int64"),
    )
    ranked = ranked.sort_values(
        ["tier", "duration_sigma", "delta_bic", "pl_name"],
        ascending=[True, False, False, True],
        na_position="last",
    ).reset_index(drop=True)
    ranked["rank"] = pd.array(
        [i + 1 if pd.notna(t) else None for i, t in enumerate(ranked.tier)],
        dtype="Int64",
    )
    return ranked


def accounting(table: pd.DataFrame) -> dict:
    fitted = table.stage == "fitted"
    flagged = (table.duration_significant == True) | (table.b_candidate == True)
    return {
        "queried": len(table),
        "covered": int(table.screen.isin(["priority", "qualifies"]).sum()),
        "controls": int((table.stage == "control").sum()),
        "fitted": int(fitted.sum()),
        "failed": int((table.stage == "failed").sum()),
        "flagged": int((fitted & flagged).sum()),
        "vetted": int((table.decision != "pending").sum()),
    }


def product_row(run: dict, ids: dict, products: pd.DataFrame) -> dict:
    """Segment-level and baseline columns of the ranked table for one run."""
    fit = run["fits"][run["primary"]]
    mids = [s["t_mid_bjd"] for s in fit["segments"]]
    spans = {}
    for column, mission in baseline.MISSIONS.items():
        if ids.get(column) is None or pd.isna(ids[column]):
            continue
        mine = products[
            (products.mission == mission) & (products.target_id == ids[column])
        ]
        if len(mine):
            centers = (mine.t_start + mine.t_stop) / 2
            spans[mission] = float(np.ptp(centers)) / baseline.DAYS_PER_YEAR
    return {
        **{k: ids.get(k) for k in baseline.MISSIONS},
        "missions": ";".join(sorted(spans)),
        "tess_baseline_yr": spans.get("TESS"),
        "kepler_baseline_yr": spans.get("Kepler"),
        "k2_baseline_yr": spans.get("K2"),
        "fitted_mission": run["spec"]["mission"],
        "fitted_segments": ";".join(str(s["segment"]) for s in fit["segments"]),
        "epochs_bjd": ";".join(f"{t:.3f}" for t in mids),
        "fitted_baseline_yr": float(np.ptp(mids)) / baseline.DAYS_PER_YEAR
        if mids
        else None,
        "extraction": run["spec"]["pipeline"],
        "cadence_s": run["spec"]["exptime"],
        "db_dt": fit["db_dt"],
        "db_dt_err": fit["db_dt_err"],
        "dt14_dt_min_yr": fit["dt14_dt_min_yr"],
        "dt14_dt_err_min_yr": fit["dt14_dt_err_min_yr"],
        "delta_bic": fit["delta_bic"],
        "fit_flags": ";".join(fit["flags"]),
    }


def _read(path: Path, columns: list[str]) -> pd.DataFrame:
    return pd.read_csv(path) if path.exists() else pd.DataFrame(columns=columns)


def assemble(
    survey: Path, tables: runner.Tables, root: Path, reviews: pd.DataFrame
) -> pd.DataFrame:
    """Join the ledger, inspections, challenges and reviews into one table."""
    ledger = pd.read_csv(survey / "search/ledger.csv")
    inspected = _read(
        survey / "inspect/summary.csv",
        ["pl_name", "duration_significant", "b_candidate", "duration_sigma"],
    )
    challenged = _read(
        survey / "challenge/summary.csv",
        [
            "pl_name",
            "survives",
            "n_seasons",
            "failed_variants",
            "independent_reduction",
            "two_epoch_note",
            "undetected_segments",
        ],
    )
    table = ledger[["pl_name", "screen", "stage", "run_directory"]].merge(
        inspected[["pl_name", "duration_significant", "b_candidate", "duration_sigma"]],
        on="pl_name",
        how="left",
    )
    table = table.merge(challenged, on="pl_name", how="left")
    table = table.merge(reviews, on="pl_name", how="left")
    table["decision"] = table.decision.fillna("pending")
    independent = table.independent_reduction.fillna("").astype(str)
    failed = table.failed_variants.fillna("").astype(str)
    table["independent_consistent"] = [
        bool(name) and name not in bad.split(";")
        for name, bad in zip(independent, failed)
    ]
    catalog = tables.confirmed.set_index("pl_name")
    planets = tables.planets.set_index("pl_name")
    rows = []
    for item in table.itertuples():
        row = {"pl_name": item.pl_name}
        if item.pl_name in catalog.index:
            row.update(
                period_d=catalog.pl_orbper[item.pl_name],
                epoch_bjd=catalog.pl_tranmid[item.pl_name],
                ephemeris_reference=EPHEMERIS_REFERENCE,
            )
        if item.stage == "fitted":
            run = json.loads((root / item.run_directory / "run.json").read_text())
            ids = planets.loc[item.pl_name, list(baseline.MISSIONS)].to_dict()
            row.update(product_row(run, ids, tables.products))
        rows.append(row)
    full = table.merge(pd.DataFrame(rows), on="pl_name", how="left")
    for column in ("delta_bic", "duration_sigma"):
        if column not in full:
            full[column] = np.nan
    return full


def search_leads(
    table: pd.DataFrame, tables: runner.Tables, out: Path, token: str
) -> dict:  # pragma: no cover - network
    path = out / "literature.json"
    found = json.loads(path.read_text()) if path.exists() else {}
    catalog = tables.confirmed.set_index("pl_name")
    for name in table[table.tier.notna()].pl_name:
        if name in found:
            continue
        row = catalog.loc[name]
        aliases = [str(row.tic_id)] if isinstance(row.tic_id, str) else []
        found[name] = literature_search(ads_query(name, row.hostname, aliases), token)
        write_json(found, path)
    return found


def main(argv: list[str] | None = None) -> None:  # pragma: no cover - full run
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=SURVEY / "rank")
    parser.add_argument("--skip-ads", action="store_true")
    args = parser.parse_args(argv)
    setup_logging()
    tables = runner.load_tables()
    reviews = read_reviews(args.out / "reviews.csv")
    table = order(assemble(SURVEY, tables, runner.ROOT, reviews))
    literature = {}
    if not args.skip_ads:
        literature = search_leads(table, tables, args.out, os.environ["ADS_API_TOKEN"])
    table["novelty_searched_utc"] = table.pl_name.map(
        lambda n: literature.get(n, {}).get("searched_utc", "")
    )
    table["novelty_references"] = table.pl_name.map(
        lambda n: ";".join(
            r["bibcode"] for r in literature.get(n, {}).get("references", [])[:5]
        )
    )
    fitted = table[table.stage.isin(["fitted", "failed"])]
    write_csv(fitted, args.out / "ranked.csv")
    counts = accounting(table)
    write_json(counts, args.out / "accounting.json")
    LOG.info("%s", counts)


if __name__ == "__main__":
    main()
