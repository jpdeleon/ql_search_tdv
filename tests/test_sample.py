import json

import pandas as pd
import pytest

from tdvsurvey import sample
from tdvsurvey.common import sha256, tap_query


def fake_fetch(query):
    if "from pscomppars" in query.lower():
        return pd.DataFrame(
            {"pl_name": ["A b", "A c"], "hostname": ["A", "A"], "tic_id": [None, None]}
        )
    return pd.DataFrame({"name": ["X.01"]})


def test_freeze_keeps_one_row_per_planet_and_records_checksums(tmp_path):
    manifest = sample.freeze(tmp_path, fetch=fake_fetch, gallery=None)

    confirmed = pd.read_csv(tmp_path / "confirmed.csv")
    assert list(confirmed.pl_name) == ["A b", "A c"]
    entry = manifest["samples"]["confirmed"]
    assert entry["rows"] == 2
    assert entry["sha256"] == sha256(tmp_path / "confirmed.csv")
    assert "FROM pscomppars" in entry["query"]
    assert entry["retrieved_utc"].endswith("+00:00")
    assert json.loads((tmp_path / "manifest.json").read_text()) == manifest


def test_candidates_are_separately_labeled_extensions(tmp_path):
    manifest = sample.freeze(tmp_path, fetch=fake_fetch, gallery=None)

    for name in ("koi_candidates", "k2_candidates", "toi_candidates"):
        assert manifest["samples"][name]["kind"] == "candidate_extension"
        assert (tmp_path / f"{name}.csv").exists()


def test_gallery_sample_is_recorded_from_file(tmp_path):
    targets = tmp_path / "targets.csv"
    targets.write_text("432549364,KELT-1 b,1.217514\n")

    manifest = sample.freeze(tmp_path / "out", fetch=fake_fetch, gallery=targets)

    frame = pd.read_csv(tmp_path / "out" / "gallery_hot_star.csv")
    assert frame.to_dict("records") == [
        {"tic_id": 432549364, "pl_name": "KELT-1 b", "period_days": 1.217514}
    ]
    assert manifest["samples"]["gallery_hot_star"]["source_sha256"] == sha256(targets)


def test_freeze_refuses_to_overwrite_a_frozen_sample(tmp_path):
    sample.freeze(tmp_path, fetch=fake_fetch, gallery=None)

    with pytest.raises(FileExistsError):
        sample.freeze(tmp_path, fetch=fake_fetch, gallery=None)


def test_duplicate_planet_rows_are_rejected(tmp_path):
    def duplicated(query):
        return pd.DataFrame({"pl_name": ["A b", "A b"]})

    with pytest.raises(ValueError, match="one row per planet"):
        sample.freeze(tmp_path, fetch=duplicated, gallery=None)


def test_empty_query_result_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="no rows"):
        sample.freeze(tmp_path, fetch=lambda q: pd.DataFrame(), gallery=None)


def test_verify_detects_a_modified_file(tmp_path):
    sample.freeze(tmp_path, fetch=fake_fetch, gallery=None)
    assert sample.verify(tmp_path) == []

    (tmp_path / "confirmed.csv").write_text("pl_name\nB b\n")

    assert sample.verify(tmp_path) == ["confirmed"]


def test_tap_query_parses_csv(monkeypatch):
    seen = {}

    def opener(url, timeout):
        seen["url"] = url
        import io

        return io.BytesIO(b"pl_name,x\nA b,1\n")

    frame = tap_query("SELECT pl_name FROM ps", opener=opener)

    assert frame.to_dict("records") == [{"pl_name": "A b", "x": 1}]
    assert "query=SELECT+pl_name+FROM+ps" in seen["url"]


def test_main_freezes_then_verifies(tmp_path, monkeypatch):
    targets = tmp_path / "targets.csv"
    targets.write_text("1,A b,2.0\n")
    out = tmp_path / "out"
    real = sample.freeze
    monkeypatch.setattr(
        sample, "freeze", lambda o, **kw: real(o, fetch=fake_fetch, **kw)
    )

    sample.main(["--out", str(out), "--gallery", str(targets)])
    sample.main(["--out", str(out), "--verify"])
    (out / "confirmed.csv").write_text("changed\n")

    with pytest.raises(SystemExit, match="confirmed"):
        sample.main(["--out", str(out), "--verify"])
