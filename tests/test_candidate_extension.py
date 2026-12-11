from pathlib import Path

import numpy as np
import pandas as pd

from scripts.candidate_extension import accounting, retry, timing


def test_partial_quarter_resolves_unambiguously():
    missing = dict(
        segment=4,
        path="Kepler/obs/kplr001-2010078095331_llc.fits",
        url="https://example.org/obs/kplr001-2010078095331_llc.fits",
    )
    names = [
        "kplr001-2010009091648_llc.fits",
        "kplr001-2009350155506_llc.fits",
        "kplr001-2010009091648_slc.fits",
    ]
    assert Path(retry.alternate(missing, names)["path"]).name == names[0]
    assert retry.alternate(missing, names[1:]) is None
    assert retry.alternate(missing, [*names, "kplr001-2010078095331_llc.fits"]) is None


def test_timing_folds_preserve_sample_identity(monkeypatch):
    phases = np.array([-1.2, -1.1, 0.0, 1.1, 1.2])
    data = np.column_stack([phases, np.arange(5), np.ones(5), np.ones(5)])
    monkeypatch.setattr(
        timing.screen, "event_series", lambda *args: [(0, 1, 0.01, data)]
    )
    monkeypatch.setattr(timing, "timed_event", lambda *args: 0.1)
    calls = []

    def capture(groups, d, row):
        calls.append(groups[0][0][3])
        return dict(row, lead=True, slope_min_yr=1.0), []

    monkeypatch.setattr(timing.screen, "screen_seasons", capture)
    rows, _, _ = timing.paired(("x", "TESS", 1, 10.0, 0.0, 1.0, [], [], "queued"))
    np.testing.assert_array_equal(calls[0][:, 1:], calls[1][:, 1:])
    np.testing.assert_array_equal(calls[0][:, 1], [2, 3])
    np.testing.assert_allclose(calls[0][:, 0] - 0.1, calls[1][:, 0])
    assert all(row["survived"] for row in rows)


def test_accounting_separates_gains_from_losses():
    old = pd.DataFrame(
        dict(
            signal=["a", "b", "c"],
            mission=["Kepler", "Kepler", "TESS"],
            host_id=[1, 2, 3],
            period_days=[2.0, 3.0, 4.0],
            status=["screened", "under_three_seasons", "screened"],
            lead=[True, None, False],
        )
    )
    new = old.copy()
    new["status"] = ["under_three_seasons", "screened", "screened"]
    new["lead"] = [None, True, True]
    rows, counts = accounting.compare(old, new)
    assert rows.measured_change.tolist() == ["lost", "gained", "retained"]
    assert counts.set_index(["mission", "measure"]).loc[
        ("all", "lead"), ["gained", "lost"]
    ].tolist() == [2, 1]


def test_native_duration_and_geometry_are_reported_independently(tmp_path):
    import json
    import h5py
    from scripts.candidate_extension.native import outcome

    lead = dict(
        signal="TOI-test",
        mission="TESS",
        host_id="42",
        period_days="10",
        slope_min_yr="1",
    )
    folder = tmp_path / lead["signal"]
    folder.mkdir()
    (folder / "exit.txt").write_text("0")
    (folder / "command.txt").write_text(
        "quicklook run --name TIC42 --sectors 1,9,35 --exptime 120 --flatten-method notch"
    )
    scalars = dict(
        ticid=42,
        period=10.0,
        sector=[1, 9, 35],
        exptime=120,
        pipeline="spoc",
        flatten_method="notch",
        tdv_candidate=False,
        tdv_dt14_dt=0.002,
        tdv_dt14_dt_err=0.0004,
    )
    with h5py.File(folder / "test_tls.h5", "w") as h:
        h.attrs["_scalar_data"] = json.dumps(scalars)
    assert not outcome(lead, tmp_path)["eligible_for_vetting"]
    (folder / "test_tdv.png").write_bytes(b"\x89PNG\r\n\x1a\n")
    assert outcome(lead, tmp_path)["status"] == "invalid native TDV PNG"
    from PIL import Image

    Image.new("RGB", (3, 2)).save(folder / "test_tdv.png")
    match = outcome(lead, tmp_path)
    assert match["eligible_for_vetting"] and match["geometry_flag"] is False
    assert match["duration_sigma"] == 5.0
    wrong = outcome(dict(lead, period_days="20"), tmp_path)
    assert not wrong["eligible_for_vetting"] and not wrong["period_matches"]
    assert not outcome(dict(lead, host_id="11"), tmp_path)["input_matches"]
    assert not outcome(dict(lead, slope_min_yr="-1"), tmp_path)["eligible_for_vetting"]


def test_acquisition_tracks_partial_quarter_and_shared_product_once():
    import pytest

    products = pd.DataFrame(
        [("a", "Kepler", 1, 4), ("a", "Kepler", 1, 4), ("b", "TESS", 2, 3)],
        columns=["path", "mission", "host", "segment"],
    )
    first = pd.DataFrame(
        [("a", "failed", 0, "404"), ("b", "downloaded", 8, "")],
        columns=["path", "status", "bytes", "detail"],
    )
    retry_log = pd.DataFrame(
        [("a", "replacement", "downloaded", 6, "")],
        columns=["planned_path", "path", "status", "bytes", "detail"],
    )
    inputs = pd.DataFrame({"path": ["replacement", "b", "previously_cached"]})
    actual = accounting.acquired(products, first, retry_log, inputs)
    assert list(actual.path) == ["replacement", "b"]
    assert actual.bytes.sum() == 14
    with pytest.raises(ValueError, match="missing from the screen"):
        accounting.acquired(products, first, retry_log, inputs.iloc[1:])
