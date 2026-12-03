"""Shared helpers: archive queries, checksums and atomic writes."""

import hashlib
import json
import logging
import os
from collections.abc import Callable
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import pandas as pd

TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TAP_TIMEOUT_S = 600
ROOT = Path(__file__).resolve().parent.parent
SURVEY = ROOT / "survey"


def tap_query(query: str, opener: Callable = urlopen) -> pd.DataFrame:
    """Run an ADQL query on the NASA Exoplanet Archive and return a DataFrame."""
    url = f"{TAP_URL}?{urlencode({'query': query, 'format': 'csv'})}"
    with opener(url, timeout=TAP_TIMEOUT_S) as response:
        return pd.read_csv(response, low_memory=False)


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _replace(path: Path, write: Callable[[Path], object]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    write(partial)
    os.replace(partial, path)


def write_csv(frame: pd.DataFrame, path: Path) -> None:
    """Write a CSV atomically so an interrupted run leaves no truncated table."""
    compression = None
    if str(path).endswith(".gz"):
        compression = {"method": "gzip", "mtime": 0}
    _replace(path, lambda p: frame.to_csv(p, index=False, compression=compression))


def write_json(data: object, path: Path) -> None:
    _replace(path, lambda p: p.write_text(json.dumps(data, indent=2) + "\n"))


def setup_logging() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
