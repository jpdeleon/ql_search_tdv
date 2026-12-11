"""Select missing products that can contribute a measurable third season."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from tdvsurvey import baseline
from scripts import search_candidate_extension as screen
from scripts.candidate_extension.archive import SCOPES


def cycles(row, period, epoch, duration):
    first = int(np.ceil((row.t_start + 2.3 * duration - epoch) / period))
    last = int(np.floor((row.t_stop - 2.3 * duration - epoch) / period))
    return set(range(first, last + 1))


def qualified(events):
    # Each parity fit needs at least two transits.
    even = sum(c % 2 == 0 for c in events)
    return even >= 2 and len(events) - even >= 2


def paths(row):
    if row.mission == "TESS":
        name = row.obs_id + "_lc.fits"
        sector, identifier = row.obs_id.split("-")[1:3]
        sub = "/".join(identifier[i : i + 4] for i in range(0, len(identifier), 4))
        url = f"tess/public/tid/{sector}/{sub}/{name}"
    else:
        k = f"{row.target_id:09}"
        name = f"kplr{k}-{baseline.KEPLER_STAMPS[int(row.segment)]}_llc.fits"
        url = f"kepler/public/lightcurves/{k[:4]}/{k}/{name}"
    return (
        f"{row.mission}/{row.obs_id}/{name}",
        "https://stpubdata.s3.amazonaws.com/" + url,
    )


def select(rows, cache, job, old_measured):
    _, _, _, period, epoch, duration, *_ = job
    groups = list(screen.seasons([(r.t_start, r.t_stop, r) for r in rows]))
    selected = []
    viable = 0
    for group in groups:
        candidates = []
        for _, __, r in group:
            rel, url = paths(r)
            ev = cycles(r, period, epoch, duration)
            if ev:
                candidates.append((r, rel, url, ev, (cache / rel).is_file()))
        cached = [x for x in candidates if x[-1]]
        events = set().union(*(x[3] for x in cached))
        missing = sorted(
            (x for x in candidates if not x[-1]),
            key=lambda x: (-len(x[3]), x[0].segment),
        )
        chosen = []
        measured = any(group[0][0] <= t <= group[-1][1] for t in old_measured)
        for x in missing:
            if qualified(events) and (measured or chosen):
                break
            if x[3] - events:
                chosen.append(x)
                events.update(x[3])
        if qualified(events):
            viable += 1
            selected.extend(chosen)
    return selected if viable >= 3 else [], viable


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("observations", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--cache", type=Path, default=Path.home() / ".lightkurve/cache/mastDownload"
    )
    a = p.parse_args()
    raw = pd.read_csv(a.observations)
    raw = raw[
        raw.obs_id.str.contains("_lc_Q", regex=False)
        | ((raw.obs_collection == "TESS") & (raw.t_exptime == 120))
    ]
    products = baseline.parse_products(
        raw, pd.read_csv(screen.SURVEY / "baseline/kepler_quarters.csv")
    )
    byhost = {
        k: list(v.itertuples()) for k, v in products.groupby(["mission", "target_id"])
    }
    old = pd.read_csv(screen.OUT / "ledger.csv").set_index("signal")
    fits = (
        pd.read_csv(screen.OUT / "season_durations.csv")
        .groupby("signal")
        .bjd.apply(list)
        .to_dict()
    )
    downloads = []
    audit = []
    for job in screen.catalog(a.cache):
        name, mission, host = job[:3]
        if old.at[name, "status"] not in SCOPES:
            continue
        rows = byhost.get((mission, host), [])
        if job[-1] in ("known_or_alias", "invalid_or_high_duty_ephemeris"):
            audit.append((name, mission, host, len(rows), 0, 0, job[-1]))
            continue
        todo, n = select(rows, a.cache, job, fits.get(name, []))
        for r, rel, url, events, _ in todo:
            downloads.append((name, mission, host, r.segment, len(events), rel, url))
        audit.append(
            (
                name,
                mission,
                host,
                len(rows),
                n,
                len(todo),
                "selected"
                if todo
                else "no missing qualifying epoch"
                if n >= 3
                else "under three predicted seasons",
            )
        )
    a.output.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(
        downloads,
        columns="signal mission host segment predicted_transits path url".split(),
    ).to_csv(a.output / "products.csv", index=False)
    pd.DataFrame(
        audit,
        columns="signal mission host archive_segments predicted_seasons missing_products status".split(),
    ).to_csv(a.output / "coverage.csv", index=False)


if __name__ == "__main__":
    main()
