"""Resolve failed quarter filenames against the public bucket and retry missing products."""

import argparse
import csv
from pathlib import Path
from xml.etree import ElementTree

from tdvsurvey.baseline import KEPLER_STAMPS
from scripts.candidate_extension.archive import request
from scripts.candidate_extension.fetch import fetch


def alternate(row, listing):
    quarter = int(row["segment"])
    # The standard stamp is the quarter end. A partial quarter can end earlier.
    low = KEPLER_STAMPS[quarter - 1] if quarter else ""
    high = KEPLER_STAMPS[quarter]
    names = sorted(
        name
        for name in listing
        if name.endswith("_llc.fits")
        and low < name.split("-")[-1].split("_")[0] <= high
    )
    if len(names) != 1:
        return None
    path = Path(row["path"]).with_name(names[0])
    return dict(row, path=str(path), url=row["url"].rsplit("/", 1)[0] + "/" + path.name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("products", "log", "output", "listings"):
        p.add_argument(arg, type=Path)
    p.add_argument(
        "--cache", type=Path, default=Path.home() / ".lightkurve/cache/mastDownload"
    )
    a = p.parse_args()
    with a.products.open() as f:
        planned = {r["path"]: r for r in csv.DictReader(f)}
    with a.log.open() as f:
        failed = [r for r in csv.DictReader(f) if r["status"] == "failed"]
    a.listings.mkdir(parents=True, exist_ok=True)
    with a.output.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["planned_path", "path", "status", "bytes", "detail"])
        for err in failed:
            row = planned[err["path"]]
            if row["mission"] == "Kepler" and "404 Client Error" in err["detail"]:
                xml = a.listings / (row["host"] + ".xml")
                if not xml.exists():
                    prefix = row["url"].split(".com/", 1)[1].rsplit("/", 1)[0] + "/"
                    with request(
                        "GET",
                        "https://stpubdata.s3.amazonaws.com/",
                        params={"list-type": "2", "prefix": prefix},
                    ) as response:
                        xml.write_bytes(response.content)
                root = ElementTree.fromstring(xml.read_bytes())
                if root.findtext("{*}IsTruncated") == "true":
                    raise ValueError(f"Incomplete product listing for {row['host']}")
                names = [Path(k.text).name for k in root.findall("{*}Contents/{*}Key")]
                row = alternate(row, names)
                if row is None:
                    w.writerow(
                        [
                            err["path"],
                            "",
                            "unavailable",
                            0,
                            "no unique long-cadence product for quarter",
                        ]
                    )
                    continue
            w.writerow([err["path"], *fetch(row, a.cache)])


if __name__ == "__main__":
    main()
