import numpy as np
import pytest
from synthetic import A_RS, EPH, RP, light_set

from tdvsurvey import challenge, engine, runner

PRIOR = (A_RS, 0.2)


def test_variants_cover_detrending_limb_darkening_prior_and_eccentricity():
    names = [v.name for v in challenge.variants(eccentricity=0.0)]

    assert {"window_5", "window_14", "sap_flux", "no_prior"} <= set(names)
    assert {"limb_dark_low", "limb_dark_high"} <= set(names)
    assert {"eccentric_fast", "eccentric_slow"} <= set(names)


def test_eccentric_variants_rescale_the_density_prior():
    fast = {v.name: v for v in challenge.variants(0.2)}["eccentric_fast"]

    assert fast.prior_scale == pytest.approx(1.2 / np.sqrt(1 - 0.04))


def test_seasons_group_segments_closer_than_half_a_year():
    segments = [
        engine.Segment(n, "TESS", t, t + 27)
        for n, t in [(1, 0), (2, 30), (3, 400), (4, 900)]
    ]

    assert challenge.seasons(segments) == [(1, 2), (3,), (4,)]


def test_dropping_a_season_removes_its_data():
    light = light_set()

    kept = challenge.without_segments(light, (2,))

    assert [s.number for s in kept.segments] == [1, 3]
    assert kept.time.size < light.time.size


def test_a_real_drift_survives_and_each_refit_is_recorded():
    light = light_set(db_dt=0.08)
    nominal = engine.record(engine.analyze(light, EPH, engine.Settings(), PRIOR))
    chosen = [v for v in challenge.variants(0.0) if v.name in ("window_5", "no_prior")]

    report = challenge.challenge_light(light, EPH, PRIOR, nominal, 3.0, chosen)

    names = [r["variant"] for r in report["refits"]]
    assert names == [
        "window_5",
        "no_prior",
        "without_1",
        "without_2",
        "without_3",
    ]
    assert report["survives"]
    assert report["two_epoch_note"] == ""


def test_sign_flip_or_lost_significance_fails():
    nominal = {"dt14_dt_min_yr": -2.0}
    refits = [
        {"variant": "a", "dt14_dt_min_yr": -2.1, "duration_sigma": 8.0},
        {"variant": "b", "dt14_dt_min_yr": 1.0, "duration_sigma": 8.0},
        {"variant": "c", "dt14_dt_min_yr": -2.0, "duration_sigma": 1.0},
        {"variant": "d", "dt14_dt_min_yr": None, "duration_sigma": None},
    ]

    assert challenge.failed_variants(nominal, refits, cut=3.0) == ["b", "c", "d"]


def test_two_epochs_are_declared():
    light = light_set(db_dt=0.08, starts=(0, 730))
    nominal = engine.record(engine.analyze(light, EPH, engine.Settings(), PRIOR))

    report = challenge.challenge_light(light, EPH, PRIOR, nominal, 3.0, [])

    assert "either epoch" in report["two_epoch_note"]
    assert not report["survives"]  # leave-one-season-out leaves one epoch


def test_disappearing_transit_gets_a_depth_upper_limit():
    light = light_set()
    flux = light.flux.copy()
    last = light.time >= light.segments[-1].tmin
    flux[last] = 1 + np.random.default_rng(0).normal(0, 3e-4, last.sum())
    gone = engine.LightSet(light.time, flux, light.error, light.segments)

    rows = challenge.segment_depths(gone, EPH, window_durations=8)

    assert rows[0]["detected"]
    assert rows[0]["depth"] == pytest.approx(RP**2, rel=0.3)
    assert not rows[-1]["detected"]
    assert 0 < rows[-1]["depth_upper_3sigma"] < RP**2 / 3


def test_binary_diagnostics_measure_odd_even_and_secondary():
    light = light_set()

    found = challenge.eclipsing_binary_checks(light, EPH, window_durations=8)

    assert abs(found["odd_even_sigma"]) < 3
    assert abs(found["secondary_sigma"]) < 3


def test_independent_reduction_uses_another_group():
    products = __import__("pandas").DataFrame(
        {
            "mission": ["TESS"] * 4,
            "target_id": [7] * 4,
            "segment": [1, 2, 1, 2],
            "pipeline": ["SPOC", "SPOC", "TESS-SPOC", "TESS-SPOC"],
            "exptime": [120, 120, 600, 600],
        }
    )
    spec = runner.Spec("A b", "TESS", 7, 120, "SPOC", (1, 2), EPH)

    other = challenge.independent_spec(spec, products)

    assert (other.exptime, other.pipeline) == (600, "TESS-SPOC")
    assert challenge.independent_spec(spec, products[products.exptime == 120]) is None


def test_a_refit_with_no_data_left_fails_instead_of_crashing():
    light = light_set()
    empty = challenge.without_segments(light, tuple(s.number for s in light.segments))

    refit = challenge._refit("without_all", empty, EPH, engine.Settings(), PRIOR)

    assert refit["duration_sigma"] is None
    assert refit["reason"] == challenge.NO_DATA_LEFT


def test_an_error_in_one_lead_is_recorded_without_stopping_the_others(tmp_path):
    directory = tmp_path / "X_b" / "TESS_120_pdcsap"
    directory.mkdir(parents=True)
    (directory / "run.json").write_text('{"spec": {"name": "X b"}}')

    def broken(*args, **kwargs):
        raise RuntimeError("MAST is down")

    report = challenge.safe_challenge(directory, None, 3.0, run=broken)
    row = challenge.summary_row(report)

    assert row["pl_name"] == "X b"
    assert not row["survives"]
    assert row["failed_variants"] == "error: RuntimeError: MAST is down"


# Kepler Q0-Q17: about 93 d per quarter, continuous for four years (Q0 is 10 d).
KEPLER_QUARTERS = [(0, 0.0, 10.0)] + [
    (q, 10.0 + 93.0 * (q - 1), 10.0 + 93.0 * q - 1.0) for q in range(1, 18)
]


def _kepler_segments():
    return [engine.Segment(q, "Kepler", t0, t1) for q, t0, t1 in KEPLER_QUARTERS]


def test_continuous_coverage_longer_than_a_year_splits_into_yearly_blocks():
    blocks = challenge.seasons(_kepler_segments())

    assert len(blocks) == 4
    assert sorted(n for block in blocks for n in block) == list(range(18))
    assert all(len(block) >= 4 for block in blocks)
    assert blocks[0][0] == 0 and blocks[-1][-1] == 17


def test_kepler_quarters_group_by_roll_orientation():
    groups = challenge.roll_orientations(_kepler_segments())

    assert groups == [
        (2, 6, 10, 14),
        (3, 7, 11, 15),
        (4, 8, 12, 16),
        (0, 1, 5, 9, 13, 17),
    ]


def test_roll_orientations_are_only_defined_for_kepler():
    segments = [engine.Segment(n, "TESS", 30.0 * n, 30.0 * n + 27) for n in range(1, 5)]

    assert challenge.roll_orientations(segments) == []


def test_kepler_leads_are_also_refit_without_each_roll_orientation():
    starts = [93 * k for k in range(8)]  # Q1-Q8: two Kepler years
    light = light_set(db_dt=0.08, starts=starts, mission="Kepler", numbers=range(1, 9))
    nominal = engine.record(engine.analyze(light, EPH, engine.Settings(), PRIOR))

    report = challenge.challenge_light(light, EPH, PRIOR, nominal, 3.0, [])

    names = [r["variant"] for r in report["refits"]]
    assert names == [
        "without_1+2+3+4",
        "without_5+6+7+8",
        "without_roll_0",
        "without_roll_1",
        "without_roll_2",
        "without_roll_3",
    ]
    assert report["n_seasons"] == 2
