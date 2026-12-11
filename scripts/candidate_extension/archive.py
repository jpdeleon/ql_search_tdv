"""Query the public MAST observation index in batches and cache each response."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
import hashlib
import json
from pathlib import Path
import time
import threading

import requests

SCOPES = {
    "insufficient_cached_segments",
    "under_three_seasons",
    "under_three_measured_seasons",
}
SESSIONS = threading.local()
API = "https://mast.stsci.edu/api/v0/invoke"


def request(method, url, **kwargs):
    if not hasattr(SESSIONS, "http"):
        SESSIONS.http = requests.Session()
    for attempt in range(4):
        try:
            response = SESSIONS.http.request(method, url, timeout=(15, 100), **kwargs)
        except (requests.ConnectionError, requests.Timeout):
            if attempt == 3:
                raise
            time.sleep(2 ** (attempt + 1))
            continue
        if response.status_code != 429 and not 500 <= response.status_code < 600:
            response.raise_for_status()
            return response
        if attempt == 3:
            response.raise_for_status()
        retry = response.headers.get("Retry-After") or "0"
        try:
            delay = float(retry)
        except ValueError:
            delay = (
                parsedate_to_datetime(retry) - datetime.now(timezone.utc)
            ).total_seconds()
        response.close()
        time.sleep(max(delay, 2 ** (attempt + 1)))


def query(task):
    mission, ids, cache = task
    names = [str(i) if mission == "TESS" else f"kplr{i:09}" for i in ids]
    params = dict(
        columns="obs_id,target_name,sequence_number,t_exptime,t_min,t_max,obs_collection,provenance_name",
        filters=[
            dict(paramName="target_name", values=names),
            dict(paramName="obs_collection", values=[mission]),
            dict(
                paramName="provenance_name",
                values=["SPOC" if mission == "TESS" else "Kepler"],
            ),
            dict(paramName="dataproduct_type", values=["timeseries"]),
        ],
    )
    spec = dict(
        service="Mast.Caom.Filtered",
        params=params,
        format="json",
        pagesize=50000,
        page=1,
    )
    key = hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()
    path = cache / (key + ".json")
    if path.exists():
        return json.loads(path.read_text())
    rows = []
    while True:
        for poll in range(30):
            r = request("POST", API, data={"request": json.dumps(spec)}).json()
            if r.get("status") != "EXECUTING":
                break
            time.sleep(min(2 + poll, 15))
        if r.get("status") != "COMPLETE":
            raise RuntimeError(str(r)[:500])
        rows.extend(r["data"])
        if spec["page"] >= r["paging"]["pagesFiltered"]:
            break
        spec["page"] += 1
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(rows))
    tmp.replace(path)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ledger", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with args.ledger.open() as f:
        ledger = list(csv.DictReader(f))
    tasks = []
    for mission in ("TESS", "Kepler"):
        ids = sorted(
            {
                int(r["host_id"])
                for r in ledger
                if r["mission"] == mission and r["status"] in SCOPES
            }
        )
        tasks.extend(
            (mission, ids[i : i + 50], args.cache) for i in range(0, len(ids), 50)
        )
    rows = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        for i, group in enumerate(pool.map(query, tasks)):
            rows.extend(group)
            if i % 10 == 0:
                print(i + 1, len(tasks), len(rows), flush=True)
    with args.output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
