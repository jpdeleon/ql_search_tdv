"""Load the four frozen input lists from a local MAST product cache."""

import json
from pathlib import Path


def load(cache):
    jobs = json.loads(Path(__file__).with_name("inputs.json").read_text())
    for job in jobs.values():
        job["files"] = [cache / name for name in job["files"]]
        for path in job["files"]:
            if not path.is_file():
                raise FileNotFoundError(path)
    return jobs
