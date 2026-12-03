"""Replay the planet precession stage on the three gallery controls."""

import argparse
import csv
import json
from pathlib import Path

import h5py
from astropy.io import fits
from quicklook.precession import SectorSpan, a_rs_from_star, search_precession


def replay(name, tic, star, gallery, mast):
    product = gallery / f"TIC{tic}_sall_pdcsap_sc_tls.h5"
    with h5py.File(product) as data:
        meta = json.loads(data.attrs["_scalar_data"])
        time, flux, error = (data[k][:] for k in ("time_flat", "flux_flat", "err_flat"))
    spans = []
    for sector in meta["sector"]:
        pattern = f"*-s{sector:04d}-{tic:016d}-*-s/*_lc.fits"
        (path,) = mast.glob(pattern)
        header = fits.getheader(path, 1)
        spans.append(
            SectorSpan(
                sector,
                header["TSTART"],
                header["TSTOP"],
                header["CROWDSAP"],
                header["FLFRCSAP"],
            )
        )
    period = meta["period"]
    prior = a_rs_from_star(
        period,
        *(
            float(star[k] or "nan")
            for k in ("st_rad", "st_mass", "st_raderr1", "st_masserr1")
        ),
    )
    result = search_precession(
        time,
        flux,
        error,
        spans,
        period,
        meta["T0"],
        meta["duration"],
        a_rs_prior=prior,
        seed=0,
    )
    print(
        f"{name} | {','.join(str(f.sector) for f in result.sector_fits)} | "
        f"{result.baseline_yr:.2f} | {result.db_dt:+.5f} ± {result.db_dt_err:.5f} | "
        f"{1440 * result.dt14_dt:+.2f} ± {1440 * result.dt14_dt_err:.2f} | "
        f"{result.significance:.1f} | {result.delta_bic:.1f} | "
        f"{result.is_candidate} | {','.join(result.flags)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--gallery", type=Path, default=Path("../tql-gallery/gallery/precession_nexsci")
    )
    parser.add_argument(
        "--catalog", type=Path, default=Path("../wakai/data/nexsci_pscomppars.csv")
    )
    parser.add_argument(
        "--mast", type=Path, default=Path.home() / ".lightkurve/cache/mastDownload/TESS"
    )
    args = parser.parse_args()
    with args.catalog.open() as stream:
        stars = {
            r["pl_name"]: r
            for r in csv.DictReader(line for line in stream if not line.startswith("#"))
        }
    for planet, tic in [
        ("TOI-1355 b", 372264750),
        ("TOI-1518 b", 427761355),
        ("WASP-33 b", 129979528),
    ]:
        replay(planet, tic, stars[planet], args.gallery, args.mast)
