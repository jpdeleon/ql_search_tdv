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


def acquired(products, first, retries, inputs):
    planned = products[["path", "mission", "host", "segment"]].drop_duplicates()
    planned = planned.rename(columns={"path": "planned_path"})
    attempts = first.rename(
        columns={"path": "planned_path", "status": "initial_status"}
    )
    if set(planned.planned_path) != set(attempts.planned_path):
        raise ValueError("Download log does not cover the frozen plan")
    if set(attempts.loc[attempts.initial_status.eq("failed"), "planned_path"]) != set(
        retries.planned_path
    ):
        raise ValueError("Failed products have incomplete retry accounting")
    final = planned.merge(attempts, on="planned_path", validate="one_to_one")
    final = final.merge(
        retries,
        on="planned_path",
        how="left",
        suffixes=("_initial", "_retry"),
        validate="one_to_one",
    )
    final["status"] = final.status.fillna(final.initial_status)
    final["bytes"] = final.bytes_retry.fillna(final.bytes_initial).astype(int)
    final["path"] = final.path.where(
        final.initial_status.eq("failed"), final.planned_path
    )
    final["included_in_screen_manifest"] = final.path.isin(inputs.path)
    available = final.status.isin(["cached", "downloaded"])
    if not final.loc[available, "included_in_screen_manifest"].all():
        raise ValueError("An acquired product is missing from the screen manifest")
    fields = [
        "planned_path",
        "mission",
        "host",
        "segment",
        "initial_status",
        "path",
        "status",
        "bytes",
        "included_in_screen_manifest",
    ]
    return final[fields]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline", type=Path)
    p.add_argument("expanded", type=Path)
    p.add_argument(
        "--downloads", type=Path, help="Include first-pass and retry outcomes"
    )
    p.add_argument(
        "--retries", type=Path, help="Retry log (default: expanded/retried.csv)"
    )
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
    if a.downloads:
        files = acquired(
            pd.read_csv(a.expanded / "products.csv"),
            pd.read_csv(a.downloads),
            pd.read_csv(a.retries or a.expanded / "retried.csv"),
            pd.read_csv(a.expanded / "inputs.csv.gz"),
        )
        files.to_csv(
            a.expanded / "acquisition.csv.gz",
            index=False,
            compression={"method": "gzip", "mtime": 0},
        )
        print(files.groupby(["mission", "status"]).size().to_string())
    print(counts.to_string(index=False))


if __name__ == "__main__":
    main()
