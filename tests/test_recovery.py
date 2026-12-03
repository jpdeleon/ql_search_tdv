import json
import os

import h5py
import numpy as np
import pandas as pd
import pytest
from synthetic import A_RS, EPH, RP, light_set

from tdvsurvey import engine, pool, recovery


def record(**changes):
    base = {
        "status": "fitted",
        "primary": "published",
        "period_check": {"consistent": True},
        "fits": {
            "published": {
                "db_dt": -0.01,
                "db_dt_err": 0.001,
                "dt14_dt_min_yr": 3.0,
                "duration_sigma": 12.0,
                "is_candidate": True,
                "flags": [],
                "reason": "ok",
            }
        },
    }
    base["fits"]["published"].update(changes)
    return base


def control(sign_t14=1.0, db_dt=-0.0116):
    return pd.Series(
        {
            "signal": "A b",
            "sign_t14": sign_t14,
            "db_dt": db_dt,
            "in_tdv_denominator": True,
        }
    )


@pytest.mark.parametrize(
    "published, changes, expected",
    [
        (control(), {}, "recovered"),
        (control(), {"duration_sigma": 2.0}, "missed_sign_agrees"),
        (control(), {"is_candidate": False}, "missed_sign_agrees"),
        (control(sign_t14=-1.0), {}, "wrong_sign"),
        (control(), {"dt14_dt_min_yr": -1.0, "duration_sigma": 1.0}, "missed"),
        (control(sign_t14=0.0), {}, "false_trend"),
        (control(sign_t14=0.0), {"is_candidate": False}, "null_consistent"),
        (control(sign_t14=np.nan), {}, "detected_sign_unpublished"),
        (control(), {"db_dt": None, "dt14_dt_min_yr": None}, "no_trend_measurement"),
    ],
)
def test_control_outcomes(published, changes, expected):
    row = recovery.score(published, record(**changes), cut=3.0)

    assert row["outcome"] == expected


def test_failed_run_is_scored_as_failed():
    row = recovery.score(control(), {"status": "failed", "error": "x"}, cut=3.0)

    assert (row["outcome"], row["detail"]) == ("failed", "x")


def host(tmp_path):
    light = light_set(db_dt=0.0)
    fit = engine.analyze(light, EPH, engine.Settings(), (A_RS, 0.2))
    out = tmp_path / "H_b" / "TESS_600_pdcsap"
    out.mkdir(parents=True)
    with h5py.File(out / "lightcurve.h5", "w") as data:
        data["time"], data["flux"], data["error"] = light.time, light.flux, light.error
    saved = {
        "status": "fitted",
        "primary": "published",
        "spec": {
            "ephemeris": {"period": 3.0, "epoch_bjd": 2458001.0, "duration_d": 0.12},
            "a_rs_prior": [A_RS, 0.2],
        },
        "segments": [
            {"number": s.number, "mission": s.mission, "tmin": s.tmin, "tmax": s.tmax}
            for s in light.segments
        ],
        "fits": {"published": engine.record(fit)},
    }
    (out / "run.json").write_text(json.dumps(saved))
    return out


def test_residuals_remove_the_transit_and_keep_every_timestamp(tmp_path):
    light, eph, a_rs = recovery.load_residuals(host(tmp_path))

    assert light.time.size == light_set().time.size
    assert light.flux.min() > 1 - RP**2 / 3
    assert eph.period == 3.0
    assert a_rs == (A_RS, 0.2)


def test_injection_recovers_a_drift_and_records_the_truth(tmp_path):
    cell = recovery.Cell(str(host(tmp_path)), rp_rs=0.1, b0=0.4, db_dt=0.08, seed=3)

    row = recovery.inject(cell)

    assert row["true_dt14_min_yr"] < 0
    assert row["dt14_dt_min_yr"] < 0
    assert row["duration_sigma"] > 3


def trials(null_sigmas, injected_sigmas=(10.0,)):
    rows = [
        {
            "host": "h",
            "rp_rs": 0.1,
            "b0": 0.4,
            "db_dt": 0.0,
            "true_dt14_min_yr": 0.0,
            "dt14_dt_min_yr": 1.0,
            "duration_sigma": s,
            "is_candidate": True,
        }
        for s in null_sigmas
    ]
    rows += [
        {
            "host": "h",
            "rp_rs": 0.1,
            "b0": 0.4,
            "db_dt": 0.02,
            "true_dt14_min_yr": -2.0,
            "dt14_dt_min_yr": -2.0,
            "duration_sigma": s,
            "is_candidate": True,
        }
        for s in injected_sigmas
    ]
    return pd.DataFrame(rows)


def test_cut_is_the_smallest_that_keeps_false_alarms_rare():
    frame = trials([1.0] * 197 + [3.4, 3.4, 3.6])

    threshold = recovery.freeze_cut(frame)

    assert threshold["duration_sigma_min"] == 3.5
    assert threshold["null_trials"] == 200
    assert threshold["false_alarms"] == 1


def test_cut_above_the_grid_follows_the_worst_null():
    assert recovery.freeze_cut(trials([40.0] * 5))["duration_sigma_min"] == 41.0


def test_completeness_counts_correct_sign_detections():
    table = recovery.completeness(trials([1.0], [10.0, 2.0]), cut=3.0)

    injected = table[table.db_dt == 0.02].iloc[0]
    assert (injected.trials, injected.detected_fraction) == (2, 0.5)
    assert table[table.db_dt == 0].detected_fraction.iloc[0] == 0.0


def test_grid_covers_both_signs_and_a_null():
    cells = recovery.grid(["a", "b"], realizations=2)

    assert {c.db_dt for c in cells} >= {-0.02, 0.0, 0.02}
    assert len(cells) == 2 * 2 * 2 * 5 * 2
    assert len({c.seed for c in cells}) == 2


def test_pool_caps_workers_and_preserves_order():
    assert pool.run_all(abs, [-2, -1], workers=1) == [2, 1]
    assert pool.run_all(abs, [-3, -2, -1], workers=99) == [3, 2, 1]
    before = os.nice(0)
    assert pool.MAX_WORKERS == 30 and pool.NICENESS == 18 and before >= 0


def test_saved_injections_can_be_rescored_without_refitting(tmp_path):
    frame = trials([1.0] * 5)
    frame.to_csv(tmp_path / "injections.csv", index=False)

    loaded = recovery.injection_trials(tmp_path, [], 1, reuse=True)

    assert len(loaded) == len(frame)


def test_package_import_overrides_inherited_thread_counts():
    import subprocess
    import sys

    env = {**os.environ, "OMP_NUM_THREADS": "100", "NUMBA_NUM_THREADS": "64"}
    code = (
        "import os, tdvsurvey; "
        "print(*[os.environ[v] for v in tdvsurvey.THREAD_VARIABLES])"
    )

    done = subprocess.run(
        [sys.executable, "-c", code],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )

    assert done.stdout.split() == ["1"] * 7


def test_worker_setup_limits_torch_when_installed(monkeypatch):
    import sys
    import types

    calls = []
    torch = types.SimpleNamespace(set_num_threads=calls.append)
    monkeypatch.setitem(sys.modules, "torch", torch)
    monkeypatch.setattr(pool, "find_spec", lambda name: object())
    monkeypatch.setattr(pool, "lower_priority", lambda: None)

    pool.start_worker()

    assert calls == [1]


def test_workers_never_exceed_the_cpus_the_job_is_pinned_to(monkeypatch):
    monkeypatch.setattr(pool.os, "sched_getaffinity", lambda pid: set(range(4)))
    assert pool.ceiling(28) == 4
    monkeypatch.setattr(pool.os, "sched_getaffinity", lambda pid: set(range(128)))
    assert pool.ceiling(99) == 30


def test_limits_script_pins_niceness_threads_and_cpus():
    import subprocess

    from tdvsurvey.common import ROOT

    probe = (
        "echo $OMP_NUM_THREADS $NUMBA_NUM_THREADS; nice; "
        "taskset -pc $$ | sed 's/.*: //'"
    )

    done = subprocess.run(
        [ROOT / "scripts/limits.sh", "2", "sh", "-c", probe],
        capture_output=True,
        text=True,
        check=True,
    )

    threads, niceness, cpus = done.stdout.strip().split("\n")
    assert (threads, niceness) == ("1 1", "18")
    assert len(cpus.replace("-", ",").split(",")) == 2


def test_only_fitted_hosts_are_used_for_injections(tmp_path):
    for name, status in (("TOI-1518_b", "fitted"), ("KOI-13_b", "failed")):
        directory = tmp_path / name / "TESS_120_pdcsap"
        directory.mkdir(parents=True)
        (directory / "run.json").write_text(f'{{"status": "{status}"}}')

    found = recovery.host_directories(tmp_path)

    assert found == [str(tmp_path / "TOI-1518_b/TESS_120_pdcsap")]


@pytest.mark.parametrize("reported", [None, 8.0])
def test_host_a_rs_is_recovered_from_segment_shapes_when_not_reported(reported):
    period, a_rs, rp_rs, b = 3.0, 8.0, 0.1, 0.5
    t14 = float(recovery.transit_duration(period, a_rs, rp_rs, b)) * 1440
    shapes = [{"t14_min": t14, "rp_rs": rp_rs, "b": b}] * 3

    found = recovery.host_a_rs({"a_rs": reported, "segments": shapes}, period)

    assert found == pytest.approx(a_rs)
