import json

import pandas as pd
from test_runner import tables

from tdvsurvey import runner, search


def survey_tables(screens=("priority", "short_baseline")):
    base = tables()
    planets = base.planets.assign(screen=list(screens))
    controls = base.controls.assign(tic=None, kic=5, epic=None)
    return runner.Tables(base.confirmed, planets, controls, base.products)


def test_ledger_accounts_for_every_queried_planet(tmp_path):
    ledger = search.ledger(survey_tables(), tmp_path).set_index("pl_name")

    assert ledger.loc["A b", "stage"] == "pending"
    assert ledger.loc["KOI-1.01", "stage"] == "control"


def test_uncovered_planets_are_not_queued(tmp_path):
    data = survey_tables(screens=("short_baseline", "no_products"))

    ledger = search.ledger(data, tmp_path)

    assert search.queue(ledger) == []
    assert "short_baseline" in set(ledger.stage)


def test_queue_puts_requested_then_priority_planets_first():
    ledger = pd.DataFrame(
        {
            "pl_name": ["q", "p", "lead", "done", "bad"],
            "screen": ["qualifies", "priority", "qualifies", "priority", "priority"],
            "stage": ["pending", "pending", "pending", "fitted", "failed"],
        }
    )

    assert search.queue(ledger, first=("lead",)) == ["lead", "bad", "p", "q"]
    assert search.queue(ledger, first=("lead",), only=("lead", "p")) == ["lead", "p"]
    assert search.queue(ledger, limit=1) == ["bad"]


def write_run(root, name, **content):
    out = root / name / "TESS_120_pdcsap"
    out.mkdir(parents=True)
    (out / "run.json").write_text(json.dumps(content))


def test_ledger_reads_finished_runs(tmp_path):
    write_run(
        tmp_path,
        "A_b",
        status="fitted",
        spec={"name": "A b", "mission": "TESS", "exptime": 120},
        primary="published",
        period_check={"consistent": True, "sde": 12.0},
        fits={
            "published": {
                "n_segments": 3,
                "db_dt": 0.01,
                "db_dt_err": 0.001,
                "dt14_dt_min_yr": -2.0,
                "dt14_dt_err_min_yr": 0.2,
                "duration_sigma": 10.0,
                "delta_bic": 30.0,
                "baseline_yr": 2.0,
                "is_candidate": True,
                "flags": ["t0_offset"],
                "reason": "ok",
            }
        },
    )

    row = search.ledger(survey_tables(), tmp_path).set_index("pl_name").loc["A b"]

    assert row.stage == "fitted"
    assert row.dt14_dt_min_yr == -2.0
    assert row.fit_flags == "t0_offset"
    assert row.run_directory.endswith("A_b/TESS_120_pdcsap")


def test_failed_runs_keep_their_error(tmp_path):
    write_run(
        tmp_path, "A_b", status="failed", error="OSError: x", spec={"name": "A b"}
    )

    row = search.ledger(survey_tables(), tmp_path).set_index("pl_name").loc["A b"]

    assert (row.stage, row.detail) == ("failed", "OSError: x")


def test_run_planet_records_a_specification_failure(tmp_path):
    name, status = search.run_planet("missing b", survey_tables(), tmp_path)

    assert (name, status) == ("missing b", "failed")
    assert "not in the baseline" in (tmp_path / "missing_b/spec_error.txt").read_text()
    ledger = search.ledger(survey_tables(), tmp_path)
    assert "missing b" not in set(ledger.pl_name)


def test_run_planet_uses_the_runner(tmp_path, monkeypatch):
    def fake(spec, root):
        out = root / "A_b"
        out.mkdir()
        (out / "run.json").write_text('{"status": "fitted"}')
        return out

    monkeypatch.setattr(search.runner, "run", fake)

    assert search.run_planet("A b", survey_tables(), tmp_path) == ("A b", "fitted")


def test_summary_counts_stages():
    ledger = pd.DataFrame({"stage": ["fitted", "fitted", "pending"]})
    ledger["is_candidate"] = [True, False, None]

    counts = search.accounting(ledger)

    assert counts == {"queried": 3, "fitted": 2, "pending": 1, "flagged": 1}
