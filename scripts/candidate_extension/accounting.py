"""Compare frozen and expanded screens signal by signal, then count both directions."""

import argparse
from pathlib import Path

import pandas as pd


def compare(before, after):
    keys = ["signal", "mission", "host_id", "period_days"]
    columns = [*keys, "status", "lead"]
    delta = before[columns].merge(
        after[columns],
        how="outer",
        on=keys,
        suffixes=("_before", "_after"),
        validate="one_to_one",
        indicator=True,
    )
    if not delta._merge.eq("both").all():
        raise ValueError("Candidate population or ephemerides changed between runs")
    delta = delta.drop(columns="_merge")
    counts = []
    for measure, old, new in (
        (
            "measured",
            delta.status_before.eq("screened"),
            delta.status_after.eq("screened"),
        ),
        ("lead", delta.lead_before.eq(True), delta.lead_after.eq(True)),
    ):
        delta[measure + "_change"] = "neither"
        delta.loc[old & new, measure + "_change"] = "retained"
        delta.loc[old & ~new, measure + "_change"] = "lost"
        delta.loc[~old & new, measure + "_change"] = "gained"
        for mission in ["Kepler", "TESS", "all"]:
            use = (
                delta.mission.eq(mission)
                if mission != "all"
                else delta.index == delta.index
            )
            counts.append(
                dict(
                    mission=mission,
                    measure=measure,
                    before=int(old[use].sum()),
                    after=int(new[use].sum()),
                    gained=int((~old & new & use).sum()),
                    lost=int((old & ~new & use).sum()),
                    retained=int((old & new & use).sum()),
                )
            )
    return delta, pd.DataFrame(counts)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline", type=Path)
    p.add_argument("expanded", type=Path)
    a = p.parse_args()
    delta, counts = compare(
        pd.read_csv(a.baseline / "ledger.csv"), pd.read_csv(a.expanded / "ledger.csv")
    )
    delta.to_csv(
        a.expanded / "changes.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    counts.to_csv(a.expanded / "counts.csv", index=False)
    print(counts.to_string(index=False))


if __name__ == "__main__":
    main()
