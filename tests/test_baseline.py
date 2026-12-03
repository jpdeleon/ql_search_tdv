import numpy as np
import pandas as pd
import pytest

from tdvsurvey import baseline
from tdvsurvey.common import write_csv

MJD0 = 2400000.5


def obs(collection, provenance, target, obs_id, seq, t_min, t_max, exptime):
    return {
        "obs_collection": collection,
        "provenance_name": provenance,
        "target_name": target,
        "obs_id": obs_id,
        "sequence_number": seq,
        "t_min": t_min,
        "t_max": t_max,
        "t_exptime": exptime,
    }


QUARTERS = pd.DataFrame(
    {"quarter": [1, 2], "t_start": [100 + MJD0, 200 + MJD0], "t_stop": [130 + MJD0] * 2}
).assign(t_stop=[130 + MJD0, 290 + MJD0])


def test_parse_keeps_light_curves_and_drops_multi_sector_products():
    raw = pd.DataFrame(
        [
            obs(
                "TESS",
                "SPOC",
                "7",
                "tess1-s0057-0000000000000007-0245-s",
                57,
                1,
                28,
                120,
            ),
            obs(
                "TESS",
                "SPOC",
                "7",
                "tess1-s0014-s0060-0000000000000007",
                60,
                1,
                99,
                120,
            ),
            obs(
                "HLSP",
                "TESS-SPOC",
                "7",
                "hlsp_tess-spoc_tess_phot_7-s0017_tess_v1_tp",
                17,
                1,
                25,
                1800,
            ),
            obs(
                "HLSP",
                "QLP",
                "7",
                "hlsp_qlp_tess_ffi_s0017-7_tess_v01_llc",
                17,
                1,
                25,
                1800,
            ),
            obs("K2", "K2", "ktwo000000042", "ktwo000000042-c06_lc", 6, 1, 80, 1800),
            obs(
                "HLSP",
                "EVEREST",
                "ktwo000000042",
                "hlsp_everest_k2_llc_42-c06",
                6,
                1,
                80,
                1800,
            ),
        ]
    )

    products = baseline.parse_products(raw, QUARTERS)

    assert sorted(zip(products.mission, products.pipeline)) == [
        ("K2", "EVEREST"),
        ("K2", "K2"),
        ("TESS", "SPOC"),
        ("TESS", "TESS-SPOC"),
    ]
    assert set(products.target_id) == {7, 42}
    spoc = products[products.pipeline == "SPOC"].iloc[0]
    assert spoc.t_start == 1 + MJD0


def test_kepler_quarter_mask_expands_to_one_segment_per_quarter():
    raw = pd.DataFrame(
        [
            obs(
                "Kepler",
                "Kepler",
                "kplr000000009",
                "kplr000000009_lc_Q011",
                np.nan,
                1,
                2,
                1800,
            )
        ]
    )

    products = baseline.parse_products(raw, QUARTERS)

    assert list(products.segment) == [1, 2]
    assert list(products.t_start) == list(QUARTERS.t_start)


def test_predicted_transits_need_both_ingress_and_egress():
    # transits at 10, 20, 30 with duration 2
    assert baseline.predicted_transits(9, 31, 10, 10, 2) == 3
    assert baseline.predicted_transits(9.5, 31, 10, 10, 2) == 2
    assert baseline.predicted_transits(12, 18, 10, 10, 2) == 0
    assert baseline.predicted_transits(0, 100, np.nan, 10, 2) == 0


def test_measured_transits_ignore_epochs_lost_in_gaps():
    time = np.arange(0.0, 35.0, 0.02)
    time = time[(time < 19.0) | (time > 20.5)]  # gap removes ingress at 19

    # epoch -1 has no ingress data and epoch 1 loses it in the gap
    assert baseline.measured_transits(time, 10, 10, 2) == [0, 2]


def segments(*rows):
    return pd.DataFrame(
        rows,
        columns=[
            "mission",
            "target_id",
            "segment",
            "pipeline",
            "exptime",
            "t_start",
            "t_stop",
        ],
    )


PLANET = pd.Series(
    {
        "pl_name": "A b",
        "tic": 7,
        "kic": pd.NA,
        "epic": pd.NA,
        "period": 10.0,
        "epoch_bjd": 5.0,
        "duration_d": 0.2,
    }
)


def test_two_epochs_a_year_apart_qualify_within_one_cadence():
    products = segments(
        ("TESS", 7, 1, "SPOC", 120, 0, 27),
        ("TESS", 7, 14, "SPOC", 120, 400, 427),
        ("TESS", 7, 30, "TESS-SPOC", 600, 900, 927),
    )

    row = baseline.summarize(PLANET, products)

    assert row["n_tess"] == 3
    assert row["best_group"] == "TESS:120"
    assert row["best_epochs"] == 2
    assert row["best_baseline_yr"] == pytest.approx(400 / 365.25, rel=0.01)
    assert row["screen"] == "qualifies"


def test_three_separated_epochs_are_priority_and_adjacent_ones_are_not():
    adjacent = segments(
        ("TESS", 7, 1, "SPOC", 120, 0, 27),
        ("TESS", 7, 2, "SPOC", 120, 28, 55),
        ("TESS", 7, 14, "SPOC", 120, 400, 427),
    )
    separated = segments(
        ("TESS", 7, 1, "SPOC", 120, 0, 27),
        ("TESS", 7, 8, "SPOC", 120, 200, 227),
        ("TESS", 7, 14, "SPOC", 120, 400, 427),
    )

    assert baseline.summarize(PLANET, adjacent)["screen"] == "qualifies"
    assert baseline.summarize(PLANET, separated)["screen"] == "priority"


def test_one_extraction_per_cadence_and_segment():
    products = segments(
        ("TESS", 7, 1, "TESS-SPOC", 120, 0, 27),
        ("TESS", 7, 1, "SPOC", 120, 0, 27),
    )

    chosen = baseline.select_extractions(products)

    assert list(chosen.pipeline) == ["SPOC"]


def test_short_baseline_missing_photometry_and_ephemeris_are_recorded():
    short = segments(("TESS", 7, 1, "SPOC", 120, 0, 27))
    assert baseline.summarize(PLANET, short)["screen"] == "short_baseline"
    assert baseline.summarize(PLANET, short.iloc[0:0])["screen"] == "no_products"
    no_ephemeris = PLANET.copy()
    no_ephemeris["epoch_bjd"] = np.nan
    assert baseline.summarize(no_ephemeris, short)["screen"] == "no_ephemeris"


def test_inventory_queries_each_mission_in_batches():
    calls = []

    def query(names):
        calls.append(names)
        return pd.DataFrame()

    ids = pd.DataFrame(
        {"tic": [1, 2, 3], "kic": [9, pd.NA, pd.NA], "epic": [pd.NA] * 3}
    )

    raw = baseline.query_archive(ids, query, batch=2)

    assert calls == [["1", "2"], ["3"], ["kplr000000009"]]
    assert raw.empty


def test_run_writes_products_and_one_summary_row_per_planet(tmp_path):
    planets = pd.DataFrame([PLANET.to_dict(), {**PLANET.to_dict(), "pl_name": "A c"}])
    raw = pd.DataFrame(
        [
            obs(
                "TESS",
                "SPOC",
                "7",
                "tess1-s0057-0000000000000007-0245-s",
                57,
                1,
                28,
                120,
            )
        ]
    )

    baseline.run(tmp_path, planets, QUARTERS, lambda names: raw)

    assert len(pd.read_csv(tmp_path / "planets.csv")) == 2
    assert len(pd.read_csv(tmp_path / "products.csv.gz")) == 1
    assert (tmp_path / "manifest.json").exists()


def test_planet_table_joins_identifiers_with_the_frozen_sample():
    confirmed = pd.DataFrame(
        {
            "pl_name": ["A b"],
            "pl_orbper": [10.0],
            "pl_tranmid": [5.0],
            "pl_trandur": [4.8],
        }
    )
    ids = pd.DataFrame({"pl_name": ["A b"], "tic": [7], "kic": [None], "epic": [None]})
    controls = pd.DataFrame(
        {
            "signal": ["A b", "KOI-1.01"],
            "status": ["resolved", "resolved_candidate"],
            "tic": [7, None],
            "kic": [None, 5],
            "epic": [None, None],
            "period": [10.0, 3.0],
            "epoch_bjd": [5.0, 6.0],
            "duration_d": [0.2, 0.1],
        }
    )

    planets = baseline.planet_table(confirmed, ids, controls)

    assert list(planets.pl_name) == ["A b", "KOI-1.01"]
    assert planets.duration_d.iloc[0] == pytest.approx(0.2)
    assert planets.kic.iloc[1] == 5


def test_quarter_table_is_read_from_fits_headers(tmp_path):
    from astropy.io import fits

    header = fits.Header({"QUARTER": 2})
    ext = fits.Header({"TSTART": 10.0, "TSTOP": 20.0, "BJDREFI": 2454833})
    path = tmp_path / "q2.fits"
    fits.HDUList([fits.PrimaryHDU(header=header), fits.ImageHDU(header=ext)]).writeto(
        path
    )

    table = baseline.quarter_table([path])

    assert table.to_dict("records") == [
        {"quarter": 2, "t_start": 2454843.0, "t_stop": 2454853.0}
    ]


def test_shorter_cadence_wins_when_coverage_is_comparable():
    products = segments(
        ("TESS", 7, 1, "SPOC", 120, 0, 27),
        ("TESS", 7, 14, "SPOC", 120, 400, 427),
        ("TESS", 7, 2, "TESS-SPOC", 200, 0, 28),
        ("TESS", 7, 15, "TESS-SPOC", 200, 410, 440),
    )

    assert baseline.summarize(PLANET, products)["best_group"] == "TESS:120"


def test_gzip_tables_are_compressed_and_reproducible(tmp_path):
    frame = pd.DataFrame({"a": [1, 2]})
    write_csv(frame, tmp_path / "x.csv.gz")
    first = (tmp_path / "x.csv.gz").read_bytes()
    write_csv(frame, tmp_path / "x.csv.gz")

    assert first[:2] == b"\x1f\x8b"
    assert (tmp_path / "x.csv.gz").read_bytes() == first
