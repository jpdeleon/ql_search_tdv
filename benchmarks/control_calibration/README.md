# Paired tests on the issue 13 controls

## Kepler-46 b null

The frozen seasonal result reproduces at **+37.65 ± 10.09 min/yr**. Applying the measured transit times to the same extracted events gives **+10.09 ± 9.37 min/yr**. The odd-event trend becomes negative and omitting the final season reverses the slope. A timing-aware seasonal fit removes this false alarm under the original cuts. The impact-parameter fit behaves differently: its duration slope rises from **+3.62 ± 1.64** at fixed times to **+4.39 ± 0.86** with 33 measured offsets. Dropping quarters 1–5 reduces the latter to **+4.65 ± 1.68** and clears its geometry flag. The seasonal contact profiles show ingress and egress scatter around a similar transit bottom. The remaining positive backend slope warrants a robustness flag; this single null cannot set a new threshold. [Seasonal timing and parity fits](seasonal_null.csv) · [Sector timing fits and omissions](timing.csv) · [Contact profiles](Kepler-46_b_timing.png)

## Observed and injected transit shapes

| Control | Observed result |
|---|---|
| Kepler-46 b | On the same 27 transit windows the biweight and GP slopes are +4.03 ± 1.99 and +6.68 ± 3.14 min/yr. Neither passes the geometry cut. |
| KOI-13 b | Biweight yields +0.44 ± 0.11 min/yr with b at the boundary. GP yields +0.36 ± 0.49. Timing correction preserves the positive duration slope in the full fit. |
| Kepler-108 c | Both restricted-window fits lose the measurement. The full-quarter fit gives −31.37 ± 3.84 min/yr with timing adjustment. The published sign is unavailable in the frozen benchmark. |
| TOI-1518 b | On 15 matched windows biweight gives +3.48 ± 0.28 and notch gives +3.76 ± 0.94 min/yr. Both raise the geometry flag. |

The paired injection grid uses raw normalized photometry outside the catalog transits, with four spread-out segments per host when available. The same cadences receive exposure-integrated signals with constant or drifting impact parameter and sinusoidal 10-minute timing shifts. The independent variable in the fit is time, and the injected duration slope is the slope of the analytic durations across the selected segments. Each fit uses the fixed ephemeris. [Injected measurements, truth, uncertainty, bias and flags](injections.csv) · [Observed matched-window fits](observed.csv)

| Reduction | Measurable nulls / tried | Flagged nulls | Drifting signals passing joint 3σ cut | Median absolute bias on drifts (min/yr) |
|---|---:|---:|---:|---:|
| Biweight, four hosts | 4/4 | 0 | 7/8 | 0.23 |
| Matérn GP, three Kepler hosts | 2/3 | 0 | 2/6 | 0.50 |
| Notch, one TESS host | 1/1 | 0 | 0/2 | 3.38 |

These are paired **contact-window experiments** with a fixed 0.5-day flattening window. Wotan's Matérn GP uses a 0.5-day kernel setting. The samples contain a single deterministic timing pattern, three injected geometries per host and selected complete windows. They do not establish whole-sector performance or a population false-positive rate. Use the host column for like-for-like comparisons. Keep the existing cuts. The data support checking timing and measurement loss before switching flatteners.

## Reproduce

Use Quicklook revision 3513605 and its survey environment. The runs used a working-tree change to the TTV injection-error routine; these backend fits use the existing offset scan. From the repository root set `PYTHONPATH=.` and `MPLBACKEND=Agg`. Pass the local mastDownload directory containing the 57 products named in [inputs.json](inputs.json). No archive requests occur.

```sh
B=benchmarks/control_calibration
C=~/.lightkurve/cache/mastDownload
export PYTHONPATH=. MPLBACKEND=Agg
scripts/limits.sh 1 ../quicklook/.venv/bin/python "$B/timing.py" "$C" "$B"
scripts/limits.sh 1 ../quicklook/.venv/bin/python "$B/seasonal_null.py" "$C" "$B/seasonal_null.csv"
scripts/limits.sh 1 ../quicklook/.venv/bin/python "$B/observed.py" "$C" "$B/observed.csv"
scripts/limits.sh 1 ../quicklook/.venv/bin/python "$B/injections.py" "$C" "$B/injections.csv"
```

The timing experiment uses all input quarters/sectors and the issue 13 masked detrending. The adjusted TOI-1518 b variant tests a 0.1-day offset window in addition to its frozen fixed ephemeris. The independent null replay retains the four extraction/measurement functions from the seasonal screen with source SHA-256 `57c70326af080549e9570bc93851106fd31051b9b264b0b6a7c74ac14de071d4`. The fixed and adjusted folds share extracted baseline windows. Individual corrected transits may change phase-bin membership.
