"""Synthetic light curves with a known impact-parameter drift."""

import numpy as np

from tdvsurvey import engine

EPH = engine.Ephemeris(period=3.0, epoch_bjd=2458001.0, duration_d=0.12)
# Ultra-short period: below the TLS period-grid floor for a Sun-like star.
USP_EPH = engine.Ephemeris(period=0.35, epoch_bjd=2458000.1, duration_d=0.04)
A_RS, RP = 8.0, 0.1
CADENCE = 600 / 86400


def light_set(
    db_dt=0.0,
    b0=0.4,
    noise=3e-4,
    starts=(0, 365, 730),
    shift=0.0,
    seed=1,
    mission="TESS",
    numbers=None,
    eph=EPH,
    a_rs=A_RS,
):
    rng = np.random.default_rng(seed)
    time = np.concatenate([2458000 + s + np.arange(0, 27, CADENCE) for s in starts])
    segments, flux = [], np.ones_like(time)
    numbers = numbers or range(1, len(starts) + 1)
    for number, start in zip(numbers, starts):
        sel = (time >= 2458000 + start) & (time < 2458000 + start + 27)
        b = b0 + db_dt * start / 365.25
        flux[sel] = engine.model_flux(time[sel], eph, a_rs, RP, b, CADENCE, shift=shift)
        segments.append(
            engine.Segment(number, mission, time[sel].min(), time[sel].max())
        )
    flux = flux + rng.normal(0, noise, time.size)
    return engine.LightSet(time, flux, np.full(time.size, noise), tuple(segments))
