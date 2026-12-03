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
