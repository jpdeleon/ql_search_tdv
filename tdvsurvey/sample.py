"""Step 1: freeze the planet sample from the NASA Exoplanet Archive."""

import argparse
import json
import logging
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from tdvsurvey.common import (
    ROOT,
    SURVEY,
    TAP_URL,
    setup_logging,
    sha256,
    tap_query,
    utc_now,
    write_csv,
    write_json,
)

LOG = logging.getLogger(__name__)
GALLERY_TARGETS = ROOT.parent / "tql-gallery/gallery/precession_nexsci/targets.csv"
GALLERY_SELECTION = (
    "confirmed transiting, Rp > 8 Re, P <= 10 d, Teff > 6500 K, TESS mag < 13, "
    "TOI sector span >= ~1 yr where known; one row per TIC"
)


@dataclass(frozen=True)
class Sample:
    name: str
    kind: str
    selection: str
    query: str
    key: str


SAMPLES = (
    Sample(
        "confirmed",
        "confirmed_planets",
        "confirmed transiting planets, one row per planet",
        "SELECT pl_name, hostname, ra, dec, tic_id, pl_orbper, pl_orbpererr1, "
        "pl_tranmid, pl_tranmiderr1, pl_trandur, pl_trandurerr1, pl_imppar, "
        "pl_ratdor, pl_rade, pl_orbeccen, st_teff, st_mass, st_masserr1, st_rad, "
        "st_raderr1, sy_tmag, sy_kepmag, ttv_flag, cb_flag "
        "FROM pscomppars WHERE tran_flag = 1 ORDER BY hostname, pl_orbper",
        "pl_name",
    ),
    Sample(
        "koi_candidates",
        "candidate_extension",
        "Kepler Objects of Interest with candidate disposition",
        "SELECT kepid, kepoi_name, koi_disposition, ra, dec, koi_period, "
        "koi_time0bk, koi_duration, koi_impact, koi_srad, koi_smass, koi_kepmag "
        "FROM cumulative WHERE koi_disposition = 'CANDIDATE' ORDER BY kepoi_name",
        "kepoi_name",
    ),
    Sample(
        "k2_candidates",
        "candidate_extension",
        "K2 candidates (default parameter set)",
        "SELECT pl_name, hostname, epic_hostname, epic_candname, tic_id, ra, dec, "
        "pl_orbper, pl_tranmid, pl_trandur, disposition, k2_campaigns "
        "FROM k2pandc WHERE disposition = 'CANDIDATE' AND default_flag = 1 "
        "ORDER BY pl_name",
        "pl_name",
    ),
    Sample(
        "toi_candidates",
        "candidate_extension",
        "TESS Objects of Interest with TFOPWG disposition PC or APC",
        "SELECT toi, tid, tfopwg_disp, ra, dec, pl_orbper, pl_tranmid, "
        "pl_trandurh, st_rad, st_tmag FROM toi "
        "WHERE tfopwg_disp IN ('PC', 'APC') ORDER BY toi",
        "toi",
    ),
)


def _freeze_query(spec: Sample, out: Path, fetch: Callable) -> dict:
    frame = fetch(spec.query)
    if frame.empty:
        raise ValueError(f"{spec.name}: query returned no rows")
    if spec.key in frame and frame[spec.key].duplicated().any():
        raise ValueError(f"{spec.name}: expected one row per planet ({spec.key})")
    path = out / f"{spec.name}.csv"
    retrieved = utc_now()
    write_csv(frame, path)
    return {
        "file": path.name,
        "kind": spec.kind,
        "selection": spec.selection,
        "source": TAP_URL,
        "query": spec.query,
        "retrieved_utc": retrieved,
        "rows": len(frame),
        "sha256": sha256(path),
    }


def _freeze_gallery(targets: Path, out: Path) -> dict:
    frame = pd.read_csv(targets, names=["tic_id", "pl_name", "period_days"])
    path = out / "gallery_hot_star.csv"
    write_csv(frame, path)
    return {
        "file": path.name,
        "kind": "historical_tess_comparison",
        "selection": GALLERY_SELECTION,
        "source": f"{targets.parent.name}/{targets.name}",
        "source_sha256": sha256(targets),
        "retrieved_utc": utc_now(),
        "rows": len(frame),
        "sha256": sha256(path),
    }


def freeze(
    out: Path,
    fetch: Callable = tap_query,
    gallery: Path | None = GALLERY_TARGETS,
    refresh: bool = False,
) -> dict:
    """Write every sample and a manifest; a frozen directory is never overwritten."""
    out = Path(out)
    manifest_path = out / "manifest.json"
    if manifest_path.exists() and not refresh:
        raise FileExistsError(f"{manifest_path} exists; pass --refresh to replace it")
    samples = {spec.name: _freeze_query(spec, out, fetch) for spec in SAMPLES}
    if gallery is not None:
        samples["gallery_hot_star"] = _freeze_gallery(Path(gallery), out)
    manifest = {"samples": samples}
    write_json(manifest, manifest_path)
    return manifest


def verify(out: Path) -> list[str]:
    """Names of samples whose file is missing or no longer matches its checksum."""
    out = Path(out)
    manifest = json.loads((out / "manifest.json").read_text())
    return [
        name
        for name, entry in manifest["samples"].items()
        if not (out / entry["file"]).exists()
        or sha256(out / entry["file"]) != entry["sha256"]
    ]


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=SURVEY / "sample")
    parser.add_argument("--gallery", type=Path, default=GALLERY_TARGETS)
    parser.add_argument("--refresh", action="store_true", help="replace frozen files")
    parser.add_argument("--verify", action="store_true", help="check the checksums")
    args = parser.parse_args(argv)
    setup_logging()
    if args.verify:
        changed = verify(args.out)
        if changed:
            raise SystemExit(f"Changed since freezing: {', '.join(changed)}")
        LOG.info("All frozen samples match their checksums.")
        return
    manifest = freeze(args.out, gallery=args.gallery, refresh=args.refresh)
    for name, entry in manifest["samples"].items():
        LOG.info("%-18s %6d rows  %s", name, entry["rows"], entry["sha256"][:12])


if __name__ == "__main__":
    main()
