# A TESS survey for transit duration variations

The science product is a **ranked list of transiting planets with previously unreported transit duration variations (TDVs)**. A planet can already be confirmed and still have a new TDV. The observable is the change in first-to-fourth-contact duration, T₁₄, measured in minutes per year. Quicklook's planetary `--precession-search` tests whether a changing impact parameter (b) accompanies the duration trend. At fixed orbital speed, a transit farther from the stellar center crosses a shorter chord. A duration trend merits follow-up even when the physical cause is uncertain.

The benchmark below recovered opposite-signed trends in TOI-1355 b and TOI-1518 b and missed the known precession of WASP-33 b. The historical gallery also supplies three leads for reinspection. Their novelty and duration significance still need verification.

## Survey workflow

1. **Freeze the planet sample.** Query the NASA Exoplanet Archive (NExScI) for confirmed transiting planets. Keep one row per planet, including distinct planets around the same TIC. Start with the gallery's hot-star giant-planet sample to compare reductions, then extend to the remaining transiting planets with adequate coverage. Record each sample's selection, retrieval date, query and file checksum. Keep TOIs with candidate dispositions as a separately labeled extension.
2. **Build the literature control list before ranking.** Crossmatch planet names, aliases, TIC and period. Record the published observable, epochs, sign, slope and uncertainty. Include both increasing and decreasing durations, difficult systems, and known TDVs outside the hot-star selection. Keep these objects in the recovery statistics and exclude them from the discovery list.
3. **Measure the available baseline.** Inventory actual MAST products, including sector, cadence, pipeline and camera. Count sectors covering ingress and egress at the planet ephemeris. Run like-for-like cadences together. Two usable sectors at least a year apart qualify for screening. Prioritize three or more well-separated observing epochs for independent checks. Record missing photometry, gaps, loss of transits and rejected sectors separately.
4. **Recover the known systems.** Run the control cases below with the same settings intended for the survey. Verify the period first, then the sign and size of both slopes. Record misses even when another instrument detects precession. Test a constant-duration injection and both signs of injected duration drift in real residuals, preserving timestamps, gaps and dilution. Repeat over depth, impact parameter, baseline and cadence to measure completeness and false alarms before choosing release thresholds.
5. **Run the planet search.** Use one directory per planet, ephemeris and reduction. Start with a TLS period search near the catalog period. Compare it with a run at the published ephemeris and inspect period aliases and other planets in the aperture. For timing-active systems, also fit with `--ttv-search --precession-search` so changing transit times cannot smear the sector folds into an apparent TDV. Save the command, Quicklook revision, stellar prior, input files, log, HDF5 and diagnostic plots.
6. **Inspect the duration measurement.** Plot sector folds at common time and flux scales and examine first and fourth contact. Plot T₁₄, b, radius ratio, depth and timing offsets against epoch with uncertainties. Quicklook fits shared scaled semimajor axis and per-sector geometry. Its candidate flag tests the significance of the **impact-parameter** slope. Report the duration slope and uncertainty separately. Both observables come from the same shape fit and are statistically dependent. [Quicklook method and output fields](https://github.com/jpdeleon/quicklook/blob/4ba01b9/docs/precession-search.md)
7. **Challenge apparent trends.** Compare aperture/crowding changes, flux fraction, cadence, scattered light, pulsations, starspot crossings, blending and eclipsing-binary diagnostics. Refit with alternative detrending windows and an independent extraction where available. Check sensitivity to limb darkening, stellar-density prior and eccentric geometry. Leave out one observing season at a time where feasible. For two epochs, record that either epoch controls the entire slope. Retain nonlinear or disappearing transits for individual modeling and document upper limits in later, adequately observed sectors.
8. **Establish novelty and publish the ranking.** Search ADS and the primary literature by host, aliases and planet letter with “transit duration”, “impact parameter”, “nodal precession” and “disappearing transit”. Record search date, references and review decision. Separate published detections, previously proposed signals, unresolved identities and newly identified leads. Release the ranked table with the sector measurements and an accounting of all queried, covered, fitted, flagged and vetted planets.

## NExScI target selection

The documented `ps` and `pscomppars` schemas and the local snapshots checked on 2026-12-03 contain **no dedicated TDV flag**. `ttv_flag` records transit **timing** variations and is useful when deciding which timing-aware fits to inspect. `pl_trandur` is a duration in hours. Its uncertainty and limit columns describe that measurement. In particular, a blank duration or a zero timing flag leaves the TDV status unknown. The local `../wakai/data/nexsci_pscomppars.csv` contains 4,797 rows with `tran_flag=1` before coverage or quality cuts. [NExScI column definitions](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html)

Refresh the sample with the following ADQL in the archive TAP service. Use `pscomppars` for a planet-level inventory. Use `ps` and its publication references to choose a consistent ephemeris and verify the time standard before fitting. Multiple published duration values may share data or assumptions. [NExScI TAP instructions](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)

```sql
SELECT pl_name, hostname, tic_id, pl_orbper, pl_tranmid, pl_trandur,
       pl_imppar, pl_rade, st_teff, st_mass, st_rad, sy_tmag, ttv_flag
FROM pscomppars
WHERE tran_flag = 1
ORDER BY hostname, pl_orbper
```

To repeat the flag check after a schema update, run the following query and inspect the returned names and descriptions for duration-variation flags.

```sql
SELECT table_name, column_name, description
FROM TAP_SCHEMA.columns
WHERE table_name IN ('ps', 'pscomppars')
  AND (column_name LIKE '%flag%' OR column_name LIKE '%dur%'
       OR column_name LIKE '%tdv%')
```

## Running Quicklook

Use the environment containing Quicklook and its `precession` extra (`batman`). On the survey machine the executable is `../quicklook/.venv/bin/quicklook`. These examples use the pinned benchmark sectors for TOI-1518 b. Use `--sector all` when inventorying new coverage. The second example uses the epoch and period in the gallery log, converts the 2.395-hour duration and its error to days, and allows individual transit timing offsets. A fresh CLI run requires access to the catalog and photometry services. [Quicklook precession guide](https://github.com/jpdeleon/quicklook/blob/4ba01b9/docs/precession-search.md)

```bash
mkdir -p runs/TOI-1518b/tls runs/TOI-1518b/timed
../quicklook/.venv/bin/quicklook run --name TIC427761355 \
  --sectors 57,58,77,84,85 --exptime 120 --period-limits 1.81 2.00 \
  --precession-mode planet --precession-search --verbose --save --outdir runs/TOI-1518b/tls
../quicklook/.venv/bin/quicklook run --name TIC427761355 \
  --sectors 57,58,77,84,85 --exptime 120 \
  --custom-ephem 2459983.791942 0.1 1.90261131 0.00000043 0.0997917 0.0003417 \
  --precession-mode planet --ttv-search --precession-search --verbose --save --outdir runs/TOI-1518b/timed
```

Inspect `*_precession.png`, the per-sector folds when produced, and `*_tls.h5`. The HDF5 `_scalar_data` JSON attribute contains `precession_db_dt`, `precession_dt14_dt`, their `_err` fields, `precession_delta_bic`, flags and verdict. Multiply the duration slope and its error by 1,440 to convert days/year to minutes/year. The `precession_sectors`, `precession_t_mid`, `precession_b`, `precession_t14` and associated uncertainty arrays identify which sectors support the signal. At revision `4ba01b9` the planet screen requires at least two sector fits, baseline ≥1 year, |db/dt|/σ ≥3, ΔBIC = BIC(static) − BIC(linear) ≥2, and no blocking flag. Boundary solutions, a sign mismatch, and a grazing fit whose changing radius ratio can absorb the geometry are reasons to inspect the fit.

## Recovery test on real TESS photometry

On 2026-12-03 we reran the Quicklook planet precession stage at revision `4ba01b9`. The replay uses the saved 120 s PDCSAP flattened photometry, errors and TLS ephemerides, the original SPOC FITS sector bounds and dilution headers, and a stellar-density prior derived from NExScI mass and radius. It fits the flux again with default windows and seed 0. Download, detrending and period search are inherited from the gallery. Formal uncertainties below are conditional on this model.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ../quicklook/.venv/bin/python benchmarks/replay.py
```

Run from the repository root. The script accepts `--gallery` (the `precession_nexsci` directory), `--mast` (the SPOC cache's `TESS` directory) and `--catalog` (the composite-parameters CSV) for other installations. [Replay script](benchmarks/replay.py)

| Planet | Fitted sectors | Span (yr) | db/dt (yr⁻¹) | dT14/dt (min/yr) | ΔBIC | Recovery |
|---|---|---:|---:|---:|---:|---|
| TOI-1355 b | 57, 58, 77, 78, 84 | 2.00 | +0.01480 ± 0.00088 | −5.32 ± 0.29 | 284.0 | Recovered shortening. Grazing degeneracy and variable crowding flagged. |
| TOI-1518 b | 57, 58, 77, 84, 85 | 2.06 | −0.01267 ± 0.00101 | +3.20 ± 0.21 | 873.8 | Recovered lengthening. No flags. |
| WASP-33 b | 18, 58, 85 | 4.98 | +0.01452 ± 0.00774 | −0.33 ± 0.18 | 2.4 | Missed at 1.9σ in b. Near-central boundary and depth change flagged. |

Watanabe et al. give db/dt = +0.01633 (+0.00081, −0.00076) yr⁻¹ for TOI-1355 b and −0.0116 ± 0.0036 yr⁻¹ for TOI-1518 b. Both replay slopes have the published direction and comparable magnitude. Shared TESS data limit the independence of these checks. WASP-33 b tests sensitivity to a weaker photometric slope on a pulsating, gravity-darkened star. Its known precession remains in the benchmark denominator. [TOI-1355 b](https://doi.org/10.1093/pasj/psag103) · [TOI-1518 b](https://doi.org/10.1093/pasj/psae019) · [WASP-33 b](https://doi.org/10.1051/0004-6361/202452151)

The local literature collection is `../metis/projects/precession_tdv/`. The three tests correspond to `watanabe2026`, `watanabe2024` and `smith2024`. For the extended benchmark, `mckee2022` gives TOI-216 b's transition from grazing to fully transiting in a strong-TTV system. Test the inner planet at its own ephemeris with timing offsets. In `yee2026`, TOI-2535 b tests whether transits that disappear are recognized through later upper limits. These two cases await replay. Use `m2026` for the independent spectroscopic geometry of TOI-1518 b and `agol2025` for timing/duration mechanisms. [TOI-2535 b](https://arxiv.org/abs/2611.13343) · [TOI-1518 b spectroscopic follow-up](https://arxiv.org/abs/2611.27589)

## Starting leads from the gallery

The historical survey is in `/ut2/jerome/github/research/project/tql-gallery/gallery/precession_nexsci/`. Its `targets.csv` lists 60 targets selected for radius >8 Earth radii, period ≤10 d, stellar temperature >6500 K and TESS magnitude <13, with a sector-span cut where TOI coverage was known. The selector collapses repeated TICs, which the broader planet-level survey must resolve. The root `precession_results.csv` records five candidates, 38 insignificant trends, one boundary-flagged trend and 16 with no result. Consult the per-target logs, `run_info.txt` and `rerun_20261130/` when tracing settings. The November 25 run used revision `e02cc44` and a custom 3 T14 half-window. The November 30 partial rerun used `6a2508f`.

After setting aside the two recovered literature controls, the historical summary gives this **provisional follow-up order** by reported impact-parameter significance. All three have variable crowding. The table ranks reinspection priority only, pending remeasurement and literature review.

| Priority | Planet (TIC) | Sectors / span | db/dt (yr⁻¹) | σ / ΔBIC | First check |
|---:|---|---|---:|---:|---|
| 1 | WASP-167 b (104024556) | 5 / 7.00 yr | −0.0047 ± 0.0006 | 7.4 / 53.3 | Timing offset flagged. Recenter transits and compare independent apertures. |
| 2 | HAT-P-70 b (399870368) | 2 / 5.00 yr | −0.0073 ± 0.0016 | 4.7 / 21.7 | Timing offset flagged. Seek a third epoch to distinguish a slope from a sector difference. |
| 3 | XO-6 b (138168780) | 9 / 4.48 yr | −0.0017 ± 0.0006 | 3.0 / 7.1 | Marginal signal. Repeat under alternative dilution and leave-one-season-out fits. |

## Ranked survey product

Produce one row per planet with links to sector-level fits and folds. Include planet/TIC/aliases, period and ephemeris reference, usable sectors and epochs, baseline, extraction and cadence, db/dt and uncertainty, dT14/dt and uncertainty in min/yr, ΔBIC, flags, robustness checks, novelty reference/date and disposition. Keep failed fits and known recoveries in the search ledger so selection and completeness can be reconstructed.

For the first release, promote a lead to the new-candidate table after the literature review, an identifiable change in contact duration, and a repeat fit that survives timing and dilution checks. Rank candidates with consistent independent reductions and at least three epochs first. Within each evidence tier sort by decreasing |dT14/dt|/σ, then decreasing ΔBIC, then planet name for reproducible ties. Report two-epoch or reduction-sensitive leads separately. Freeze any numerical duration-significance cut using the control and injection results before applying it to discovery targets. Publish the measured TDV, its uncertainty and the observing epochs alongside the rank so that follow-up observers can assess the expected change in the next season.
