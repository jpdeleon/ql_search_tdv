"""Native recovery must require the pinned planet and complete measurement products."""

import json

import h5py
import pytest

from benchmarks.agol_cli.audit import outcome


@pytest.mark.parametrize(
    ("period", "sectors", "png", "geometry", "reference", "status"),
    [
        (2, [1, 2], True, True, "1", "recovered"),
        (2, [1, 2], True, True, "", "detected, reference sign unavailable"),
        (2, [1, 2], True, True, "-1", "wrong sign"),
        (2, [1, 2], True, False, "1", "below joint cut"),
        (2, [1, 2], False, True, "1", "missing native TDV diagnostic"),
        (2, [1], True, True, "1", "input or period mismatch"),
        (1, [1, 2], True, True, "1", "input or period mismatch"),
    ],
)
def test_native_recovery(tmp_path, period, sectors, png, geometry, reference, status):
    target = {
        "target": "test b",
        "period_days": "2",
        "tic": "42",
        "exptime_s": "120",
        "sectors": "1,2",
    }
    folder = tmp_path / "test_b"
    folder.mkdir()
    (folder / "run.log").write_text("Quicklook test output\n")
    (folder / "exit.txt").write_text("0\n")
    with h5py.File(folder / "test_tls.h5", "w") as h:
        h["tdv_sectors"] = sectors
        h.attrs["_scalar_data"] = json.dumps(
            dict(
                period=period,
                ticid=42,
                exptime=120,
                sector=sectors,
                pipeline="spoc",
                flatten_method="biweight",
                tdv_candidate=geometry,
                tdv_reason="test",
                tdv_flags="",
                tdv_dt14_dt=0.004,
                tdv_dt14_dt_err=0.001,
            )
        )
    if png:
        (folder / "test_tdv.png").touch()
    record = outcome({"signal": "test b", "sign_t14": reference}, target, tmp_path)
    assert record["status"] == status
    if status == "recovered":
        assert record["slope_min_yr"] == pytest.approx(5.76)


def test_startup_failure_preserves_existing_product(tmp_path):
    from benchmarks.summarize_quicklook import summarize

    (tmp_path / "command.txt").write_text(
        "quicklook run --name TIC42 --flatten-method biweight --exptime 120"
    )
    (tmp_path / "run.log").write_text("ImportError: missing dependency\n")
    png = tmp_path / "TIC42_sall_pdcsap_sc_tdv.png"
    png.touch()
    row, removed = summarize(tmp_path, clean=True)
    assert png.exists() and not removed
    assert row["status"] == "run failed or incomplete"
    assert "missing dependency" in (tmp_path / "summary.md").read_text()
