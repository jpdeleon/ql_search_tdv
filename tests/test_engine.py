import json

import numpy as np
import pytest
from astropy.io import fits
from synthetic import A_RS, EPH, light_set

from tdvsurvey import engine

SETTINGS = engine.Settings()


def test_analyze_recovers_the_sign_and_size_of_a_duration_drift():
    light = light_set(db_dt=0.08)

    fit = engine.analyze(light, EPH, SETTINGS, a_rs_prior=(A_RS, 0.2))

    assert fit.result.db_dt == pytest.approx(0.08, abs=0.02)
    assert fit.result.dt14_dt < 0
    record = engine.record(fit)
    assert record["n_segments"] == 3
    assert record["duration_sigma"] > 3
    assert len(record["segments"]) == 3
    json.dumps(record, allow_nan=False)


def test_constant_geometry_is_not_a_candidate():
    fit = engine.analyze(light_set(), EPH, SETTINGS, a_rs_prior=(A_RS, 0.2))

    assert not fit.result.is_candidate


def test_timing_offsets_recover_a_shifted_transit():
    light = light_set(shift=0.05, starts=(0,))

    offsets = engine.timing_offsets(light, EPH, max_offset=0.1)

    assert len(offsets) >= 7
    assert np.median(list(offsets.values())) == pytest.approx(0.05, abs=0.01)


def test_analyze_uses_timing_offsets_when_requested():
    light = light_set(shift=0.05)
    settings = engine.Settings(max_timing_offset_d=0.1)

    fit = engine.analyze(light, EPH, settings, a_rs_prior=(A_RS, 0.2))

    assert fit.offsets
    assert abs(np.median([s.dt0 for s in fit.result.sector_fits]) - 0.05) < 0.01


def test_single_segment_is_reported_without_a_trend():
    fit = engine.analyze(light_set(starts=(0,)), EPH, SETTINGS)

    record = engine.record(fit)

    assert record["db_dt"] is None
    assert record["duration_sigma"] is None


def test_invalid_ephemeris_is_rejected():
    with pytest.raises(ValueError, match="duration"):
        engine.analyze(light_set(), engine.Ephemeris(1.0, 0.0, 0.9), SETTINGS)


def write_lc(path, quarter, t0, flux_scale=1000.0):
    time = t0 + np.arange(0, 10, 0.02)
    flux = np.full(time.size, flux_scale)
    columns = [
        fits.Column("TIME", "D", array=time),
        fits.Column("PDCSAP_FLUX", "D", array=flux),
        fits.Column("PDCSAP_FLUX_ERR", "D", array=flux * 1e-4),
        fits.Column("SAP_FLUX", "D", array=flux),
        fits.Column("SAP_FLUX_ERR", "D", array=flux * 1e-4),
        fits.Column("SAP_QUALITY", "J", array=np.zeros(time.size, int)),
    ]
    primary = fits.PrimaryHDU(
        header=fits.Header(
            {
                "OBJECT": "KIC 1",
                "KEPLERID": 1,
                "QUARTER": quarter,
                "CHANNEL": 5,
                "ORIGIN": "NASA/Ames",
                "TELESCOP": "Kepler",
            }
        )
    )
    table = fits.BinTableHDU.from_columns(columns)
    table.header.update(
        {
            "BJDREFI": 2454833,
            "BJDREFF": 0.0,
            "TIMEDEL": 0.02,
            "CROWDSAP": 0.98,
            "FLFRCSAP": 0.9,
        }
    )
    aperture = fits.ImageHDU(np.array([[3, 1], [3, 0]], dtype=np.int32))
    fits.HDUList([primary, table, aperture]).writeto(path)
    return path


def test_read_light_set_groups_files_by_segment_and_normalizes(tmp_path):
    files = [
        write_lc(tmp_path / "a.fits", 2, 100.0),
        write_lc(tmp_path / "b.fits", 5, 400.0, flux_scale=5000.0),
    ]

    light = engine.read_light_set(files)

    assert [s.number for s in light.segments] == [2, 5]
    assert np.median(light.flux) == pytest.approx(1.0)
    first = light.segments[0]
    assert (first.mission, first.crowdsap, first.detector) == ("Kepler", 0.98, "5")
    assert first.aperture_pixels == 2
    assert light.time.min() == pytest.approx(2454933.0)


def test_read_light_set_rejects_mixed_cadence_and_overlap(tmp_path):
    a = write_lc(tmp_path / "a.fits", 2, 100.0)
    b = write_lc(tmp_path / "b.fits", 3, 105.0)

    with pytest.raises(ValueError, match="(?i)overlap"):
        engine.read_light_set([a, b])
