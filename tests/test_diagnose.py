import json

import h5py
import pytest
from synthetic import A_RS, EPH, light_set

from tdvsurvey import diagnose, engine


@pytest.fixture
def run_directory(tmp_path):
    light = light_set(db_dt=0.08)
    fit = engine.analyze(light, EPH, engine.Settings(), (A_RS, 0.2))
    out = tmp_path / "A_b" / "TESS_600_pdcsap"
    out.mkdir(parents=True)
    with h5py.File(out / "lightcurve.h5", "w") as data:
        data["time"] = light.time
        data["flux_flat"] = fit.flat.flux
        data["error_flat"] = fit.flat.error
    saved = {
        "status": "fitted",
        "primary": "published",
        "offsets_d": {},
        "spec": {
            "name": "A b",
            "ephemeris": {"period": 3.0, "epoch_bjd": 2458001.0, "duration_d": 0.12},
        },
        "segments": [
            {"number": s.number, "mission": s.mission, "tmin": s.tmin, "tmax": s.tmax}
            for s in light.segments
        ],
        "fits": {"published": engine.record(fit)},
    }
    (out / "run.json").write_text(json.dumps(saved))
    return out


def test_inspection_draws_folds_and_trends(run_directory):
    report = diagnose.inspect_run(run_directory, cut=3.0)

    for name in ("folds.png", "trends.png", "inspection.json"):
        assert (run_directory / name).stat().st_size > 0
    assert report["pl_name"] == "A b"
    assert report["duration_significant"]
    assert report["b_candidate"] in (True, False)
    assert report["dt14_dt_min_yr"] < 0


def test_report_states_duration_and_geometry_separately(run_directory):
    report = diagnose.inspect_run(run_directory, cut=1e6)

    assert not report["duration_significant"]
    assert {"db_dt", "db_dt_err", "dt14_dt_min_yr", "dt14_dt_err_min_yr"} <= set(report)
    assert "dependent" in report["note"]


def test_contact_coverage_is_counted_per_segment(run_directory):
    report = diagnose.inspect_run(run_directory, cut=3.0)

    assert [s["segment"] for s in report["segments"]] == [1, 2, 3]
    assert all(s["transits_with_both_contacts"] >= 7 for s in report["segments"])


def test_unfitted_run_is_skipped(tmp_path):
    (tmp_path / "run.json").write_text('{"status": "failed"}')

    assert diagnose.inspect_run(tmp_path, cut=3.0) is None


def test_inspect_all_summarizes_every_fitted_run(run_directory, tmp_path):
    table = diagnose.inspect_all(tmp_path, cut=3.0, workers=1)

    assert list(table.pl_name) == ["A b"]
    assert table.duration_significant.iloc[0]


def _segment(number, **overrides):
    good = {
        "segment": number,
        "t_mid_bjd": 2459000.0 + number,
        "n_transits": 3,
        "b": 0.5,
        "b_err": 0.05,
        "rp_rs": 0.1,
        "rp_rs_err": 0.002,
        "depth": 0.01,
        "depth_err": 0.0002,
        "t14_min": 120.0,
        "t14_err_min": 3.0,
        "dt0_min": 0.0,
        "dt0_err_min": 1.0,
    }
    return {**good, **overrides}


@pytest.mark.parametrize(
    ("overrides", "reason"),
    [
        ({"b_err": 0.0, "t14_err_min": 0.0}, "zero_error"),
        ({"b_err": 1.5}, "b_err"),
        ({"t14_err_min": 70.0}, "t14_err"),
        ({"rp_rs_err": 0.06}, "rp_rs_err"),
        ({"dt0_err_min": 130.0}, "dt0_err"),
    ],
)
def test_unreasonable_segments_are_left_out_of_the_trend_plot(overrides, reason):
    segments = [_segment(1), _segment(2, **overrides)]

    kept, dropped = diagnose.plottable_segments(segments, catalog_t14_min=120.0)

    assert [s["segment"] for s in kept] == [1]
    assert dropped == {2: [reason]}


def test_reasonable_segments_are_all_plotted():
    segments = [_segment(n) for n in range(3)]

    kept, dropped = diagnose.plottable_segments(segments, catalog_t14_min=120.0)

    assert kept == segments
    assert dropped == {}


def test_trend_plot_survives_when_every_segment_is_dropped(tmp_path):
    saved = {
        "spec": {"name": "X", "ephemeris": {"duration_d": 0.1}},
        "primary": "published",
        "fits": {
            "published": {
                "segments": [_segment(1, b_err=0.0)],
                "dt14_dt_min_yr": None,
                "dt14_dt_err_min_yr": None,
            }
        },
    }

    diagnose.plot_trends(tmp_path / "trends.png", saved)

    assert (tmp_path / "trends.png").exists()
