import json

import h5py
import numpy as np
import pandas as pd
import pytest
from synthetic import A_RS, EPH, USP_EPH, light_set

from tdvsurvey import runner


def tables():
    confirmed = pd.DataFrame(
        {
            "pl_name": ["A b"],
            "pl_orbper": [3.0],
            "pl_tranmid": [2458001.0],
            "pl_trandur": [2.88],
            "st_mass": [np.nan],
            "st_masserr1": [np.nan],
            "st_rad": [np.nan],
            "st_raderr1": [np.nan],
            "pl_ratdor": [8.0],
            "ttv_flag": [0],
        }
    )
    planets = pd.DataFrame(
        {
            "pl_name": ["A b", "KOI-1.01"],
            "tic": [7, None],
            "kic": [None, 5],
            "epic": [None, None],
            "best_group": ["TESS:120", ""],
        }
    )
    controls = pd.DataFrame(
        {
            "signal": ["KOI-1.01"],
            "period": [3.0],
            "epoch_bjd": [2458001.0],
            "duration_d": [0.1],
        }
    )
    products = pd.DataFrame(
        {
            "mission": ["TESS", "TESS", "Kepler", "Kepler"],
            "target_id": [7, 7, 5, 5],
            "segment": [1, 2, 3, 4],
            "pipeline": ["SPOC", "SPOC", "Kepler", "Kepler"],
            "exptime": [120, 120, 1800, 1800],
        }
    )
    return runner.Tables(confirmed, planets, controls, products)


def test_spec_uses_the_best_group_ephemeris_and_catalog_prior():
    spec = runner.build_spec("A b", tables())

    assert (spec.mission, spec.exptime, spec.target_id) == ("TESS", 120, 7)
    assert spec.segments == (1, 2)
    assert spec.ephemeris.duration_d == pytest.approx(0.12)
    assert spec.a_rs_prior == (8.0, pytest.approx(0.8))
    assert spec.max_timing_offset_d == 0


def test_candidate_signal_falls_back_to_the_control_ephemeris_and_most_segments():
    spec = runner.build_spec("KOI-1.01", tables())

    assert (spec.mission, spec.exptime, spec.segments) == ("Kepler", 1800, (3, 4))
    assert spec.a_rs_prior is None


def test_timing_active_planets_get_a_timing_window():
    data = tables()
    flagged = data.confirmed.assign(ttv_flag=1)
    data = runner.Tables(flagged, data.planets, data.controls, data.products)

    assert runner.build_spec("A b", data).max_timing_offset_d > 0


def test_planet_without_photometry_is_an_error():
    data = tables()
    data = runner.Tables(
        data.confirmed, data.planets, data.controls, data.products.iloc[0:0]
    )

    with pytest.raises(LookupError, match="no photometry"):
        runner.build_spec("A b", data)


def test_period_check_confirms_the_catalog_period():
    light = light_set(starts=(0, 60))

    check = runner.period_check(light, EPH)

    assert check["period"] == pytest.approx(EPH.period, rel=1e-3)
    assert check["consistent"]
    assert check["method"] == "tls"


def test_tls_window_is_unavailable_below_the_period_grid_floor():
    assert runner._oversampling(60.0, 0.349, 0.351) is None


def test_period_check_falls_back_to_bls_below_the_tls_period_floor():
    light = light_set(starts=(0, 60), eph=USP_EPH, a_rs=3.0)

    check = runner.period_check(light, USP_EPH)

    assert check["method"] == "bls"
    assert check["period"] == pytest.approx(USP_EPH.period, rel=1e-3)
    assert check["consistent"]
    assert check["sde"] > 0  # recorded only; a narrow window keeps it small


def run_once(tmp_path, monkeypatch, **spec_changes):
    spec = runner.build_spec("A b", tables())
    spec = runner.replace(spec, a_rs_prior=(A_RS, 0.2), **spec_changes)
    source = tmp_path / "input.fits"
    source.write_bytes(b"fits")
    monkeypatch.setattr(
        runner.engine, "read_light_set", lambda files, flux: light_set(db_dt=0.08)
    )
    monkeypatch.setattr(
        runner,
        "period_check",
        lambda light, eph: {
            "period": eph.period,
            "epoch_bjd": eph.epoch_bjd,
            "sde": 20.0,
            "consistent": True,
        },
    )
    return runner.run(spec, tmp_path / "runs", fetch=lambda s: [source])


def test_run_saves_provenance_fits_and_arrays(tmp_path, monkeypatch):
    out = run_once(tmp_path, monkeypatch)

    saved = json.loads((out / "run.json").read_text())
    assert out == tmp_path / "runs" / "A_b" / "TESS_120_pdcsap"
    assert saved["status"] == "fitted"
    assert saved["quicklook_revision"]
    assert saved["inputs"][0]["sha256"]
    assert saved["spec"]["a_rs_prior"] == [A_RS, 0.2]
    assert set(saved["fits"]) == {"published", "tls"}
    assert saved["primary"] == "published"
    assert saved["fits"]["published"]["db_dt"] > 0
    with h5py.File(out / "lightcurve.h5") as data:
        assert data["time"].shape == data["flux_flat"].shape
    assert (out / "run.log").exists()


def test_timing_active_run_adds_a_timed_fit_as_primary(tmp_path, monkeypatch):
    out = run_once(tmp_path, monkeypatch, max_timing_offset_d=0.05)

    saved = json.loads((out / "run.json").read_text())

    assert saved["primary"] == "timed"
    assert saved["fits"]["timed"]["n_timed_transits"] > 0


def test_completed_run_is_not_repeated(tmp_path, monkeypatch):
    out = run_once(tmp_path, monkeypatch)
    stamp = (out / "run.json").stat().st_mtime_ns

    run_once(tmp_path, monkeypatch)

    assert (out / "run.json").stat().st_mtime_ns == stamp


def test_failure_is_recorded_not_raised(tmp_path):
    def missing(spec):
        raise OSError("MAST unavailable")

    out = runner.run(runner.build_spec("A b", tables()), tmp_path, fetch=missing)

    saved = json.loads((out / "run.json").read_text())
    assert saved["status"] == "failed"
    assert "MAST unavailable" in saved["error"]


def test_failed_run_is_retried(tmp_path, monkeypatch):
    def missing(spec):
        raise OSError("down")

    spec = runner.build_spec("A b", tables())
    runner.run(spec, tmp_path / "runs", fetch=missing)

    out = run_once(tmp_path, monkeypatch)

    assert json.loads((out / "run.json").read_text())["status"] == "fitted"


@pytest.mark.parametrize("span", [30.0, 800.0, 1460.0])
def test_oversampling_keeps_the_grid_inside_the_window(span):
    low, high = 2.991, 3.009

    factor = runner._oversampling(span, low, high)

    grid = runner.period_grid(
        1.0, 1.0, span, low, high, oversampling_factor=factor, n_transits_min=1
    )
    assert low <= grid.min() <= grid.max() <= high


def test_period_check_never_searches_outside_the_window(monkeypatch):
    seen = {}

    class Search:
        def __init__(self, *args, **kwargs):
            pass

        def power(self, **kwargs):
            seen.update(kwargs)
            return type("R", (), {"period": 3.0, "T0": 1.0, "SDE": 9.0})

    monkeypatch.setattr(runner, "transitleastsquares", Search)

    runner.period_check(light_set(starts=(0, 60)), EPH)

    assert seen["oversampling_factor"] == runner._oversampling(
        86.99, seen["period_min"], seen["period_max"]
    )


def test_planets_of_one_star_never_download_at_the_same_time(tmp_path):
    import threading
    import time

    active, overlaps = [], []

    def worker():
        with runner.star_lock("Kepler", 9, tmp_path):
            overlaps.append(len(active))
            active.append(1)
            time.sleep(0.05)
            active.pop()

    threads = [threading.Thread(target=worker) for _ in range(3)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()

    assert overlaps == [0, 0, 0]


def test_rate_limited_download_waits_longer_and_retries():
    calls, waits = [], []

    def flaky():
        calls.append(1)
        if len(calls) < 3:
            raise OSError("429 Client Error: Too Many Requests")
        return "files"

    assert runner.with_backoff(flaky, sleep=waits.append) == "files"
    assert len(waits) == 2 and waits[1] > waits[0]


def test_other_errors_and_a_persistent_rate_limit_are_raised():
    waits = []

    def broken():
        raise ValueError("corrupt file")

    def always_limited():
        raise OSError("429 Client Error")

    with pytest.raises(ValueError):
        runner.with_backoff(broken, sleep=waits.append)
    assert waits == []
    with pytest.raises(OSError, match="429"):
        runner.with_backoff(always_limited, sleep=waits.append)
    assert len(waits) == runner.DOWNLOAD_ATTEMPTS - 1


def test_no_more_than_the_allowed_downloads_run_at_once(tmp_path):
    import threading
    import time

    active, peak = [], []

    def worker():
        with runner.download_slot(tmp_path, slots=2, poll=0.01):
            active.append(1)
            peak.append(len(active))
            time.sleep(0.05)
            active.pop()

    threads = [threading.Thread(target=worker) for _ in range(6)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()

    assert max(peak) == 2


def test_relative_and_absolute_run_paths_give_the_same_repository_path(monkeypatch):
    monkeypatch.chdir(runner.ROOT)

    assert runner.relative_to_root("runs/a/b") == "runs/a/b"
    assert runner.relative_to_root(runner.ROOT / "runs/a/b") == "runs/a/b"
