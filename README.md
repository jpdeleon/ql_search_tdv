# Quicklook survey for transit duration variations with Kepler, K2, and TESS

The science product is a **ranked list of transiting planets with previously unreported transit duration variations (TDVs)**. A planet can already be confirmed and still have a new TDV. The observable is the change in first-to-fourth-contact duration, T₁₄, measured in minutes per year. Quicklook's planetary `--tdv-search` tests whether a changing impact parameter (b) accompanies the duration trend. At fixed orbital speed, a transit farther from the stellar center crosses a shorter chord. A duration trend merits follow-up even when the physical cause is uncertain.

The TESS benchmark recovered opposite-signed trends in TOI-1355 b and TOI-1518 b and missed the known precession of WASP-33 b. The historical gallery also supplies three leads for reinspection. Their novelty and duration significance still need verification.

## Survey workflow

1. **Freeze the planet sample.** Query the NASA Exoplanet Archive (NExScI) for confirmed transiting planets. Keep one row per planet, including distinct planets around the same host. Query coverage for every target in all three missions, including planets with no TIC or TESS observations. Use the gallery hot-star sample to compare historical TESS reductions. Record each sample's selection, retrieval date, query and file checksum. Keep Kepler Objects of Interest, K2 candidates and TESS Objects of Interest with candidate dispositions as separately labeled extensions.
2. **Build the literature control list before ranking.** Merge the Agol & Fabrycky target list below with the NExScI sample and gallery controls. Resolve KIC, EPIC and TIC identifiers using catalog aliases and sky coordinates, then confirm the planet by period. Record the published observable, epochs, sign, slope and uncertainty. Include both increasing and decreasing durations, difficult systems, and known TDVs outside the hot-star selection. Keep these objects in the recovery statistics and exclude them from the discovery list.
3. **Measure the available baseline.** Inventory actual MAST products by Kepler quarter, K2 campaign and TESS sector. Record cadence, pipeline, aperture and detector. Count observing segments covering ingress and egress at the planet ephemeris. Run like-for-like cadences together. Two usable epochs at least a year apart qualify for screening. Prioritize three or more well-separated observing epochs for independent checks. Record missing photometry, gaps, loss of transits and rejected segments separately.
4. **Recover the known systems.** Run the control cases below with the same settings intended for the survey. Verify the period first, then the sign and size of both slopes. Record misses even when another instrument detects precession. Test a constant-duration injection and both signs of injected duration drift in real residuals, preserving timestamps, gaps and dilution. Repeat over depth, impact parameter, baseline and cadence to measure completeness and false alarms before choosing release thresholds.
5. **Run the planet search.** Use one directory per planet, ephemeris and reduction. For Kepler and K2, fit the archive photometry at the catalog ephemeris as described below. For TESS, start with a TLS period search near the catalog period. Compare it with a run at the published ephemeris and inspect period aliases and other planets in the aperture. For timing-active systems, also fit with `--ttv-search --tdv-search` so changing transit times cannot smear the sector folds into an apparent TDV. Save the command, Quicklook revision, stellar prior, input files, log, HDF5 and diagnostic plots.
6. **Inspect the duration measurement.** Plot quarter, campaign or sector folds at common time and flux scales and examine first and fourth contact. Plot T₁₄, b, radius ratio, depth and timing offsets against epoch with uncertainties. Quicklook fits shared scaled semimajor axis and per-segment geometry. Its candidate flag tests the significance of the **impact-parameter** slope. Report the duration slope and uncertainty separately. Both observables come from the same shape fit and are statistically dependent. [Quicklook method and output fields](https://github.com/jpdeleon/quicklook/blob/3513605/docs/tdv-search.md)
7. **Challenge apparent trends.** Compare aperture/crowding changes, flux fraction, cadence, scattered light, pulsations, starspot crossings, blending and eclipsing-binary diagnostics. Refit with alternative detrending windows and an independent extraction where available. Check sensitivity to limb darkening, stellar-density prior and eccentric geometry. Leave out one observing season at a time where feasible. For two epochs, record that either epoch controls the entire slope. Retain nonlinear or disappearing transits for individual modeling and document upper limits in later, adequately observed sectors.
8. **Establish novelty and publish the ranking.** Search ADS and the primary literature by host, aliases and planet letter with “transit duration”, “impact parameter”, “nodal precession” and “disappearing transit”. Record search date, references and review decision. Separate published detections, previously proposed signals, unresolved identities and newly identified leads. Release the ranked table with the segment measurements and an accounting of all queried, covered, fitted, flagged and vetted planets.

## Running the survey

Each workflow step is a module in `tdvsurvey/`, run from the repository root in the Quicklook environment. Run them through [`scripts/limits.sh`](scripts/limits.sh), which pins the job to at most 30 logical CPUs with `taskset`, sets one thread per library and uses `nice -n 18` with idle I/O priority. Run one large job at a time and check `ps -u $USER -o nlwp,pcpu,args`. Small tables and their provenance are kept in `survey/`; photometry (`data/`) and per-planet runs (`runs/`) stay local. `./test.sh` lints and tests the package (it needs `uv`; set `QUICKLOOK_VENV` if the environment is elsewhere).

```bash
py="scripts/limits.sh 30 ../quicklook/.venv/bin/python"
$py -m tdvsurvey.sample            # step 1: freeze the sample
$py -m tdvsurvey.sample --verify   # check the frozen checksums
$py -m tdvsurvey.controls          # step 2: controls and identifiers
$py -m tdvsurvey.baseline          # step 3: MAST inventory
$py -m tdvsurvey.recovery          # step 4: control fits and injections
$py -m tdvsurvey.search --targets survey/sample/gallery_hot_star.csv   # step 5: pilot
$py -m tdvsurvey.diagnose          # step 6: plots and duration summary
$py -m tdvsurvey.challenge         # step 7: refits of flagged trends
$py -m tdvsurvey.rank              # step 8: literature record and ranking (needs ADS_API_TOKEN)
```

**Step 1, frozen sample.** [`survey/sample/manifest.json`](survey/sample/manifest.json) records each table's selection, query, retrieval time, row count and SHA-256. `confirmed.csv` has one row per confirmed transiting planet. KOI, K2 and TOI candidates are separate files labeled `candidate_extension`, and `gallery_hot_star.csv` is the historical 60-target TESS selection. A frozen directory is only replaced with `--refresh`.

**Step 2, controls.** [`survey/controls/controls.csv`](survey/controls/controls.csv) merges the review list, the gallery controls and [`catalog/published_tdv.csv`](catalog/published_tdv.csv), one row per planet signal. `identifiers.csv` gives KIC, EPIC and TIC for every confirmed planet, matched by name or by position (4″) with the period agreeing to 0.1%. The published table holds only values traced to a cited source; a slope or sign that was not transcribed is blank. `in_tdv_denominator` marks the 11 signals that count toward recovery. KOI-1822.02, PTFO 8-8695 and TOI-5404 b remain `unmatched`.

**Step 3, baseline.** [`survey/baseline/planets.csv`](survey/baseline/planets.csv) has one row per planet with the quarters, campaigns and sectors found, the best like-for-like group (mission and cadence) and a `screen` status. On 2026-12-03 the 4,831 planets divided into 3,787 `priority` (three or more epochs at least 180 d apart), 582 `qualifies` (two usable epochs a year or more apart), 350 `short_baseline`, 95 `no_ephemeris`, 14 `no_products` and 3 `no_transit_coverage`. `products.csv.gz` lists every light curve with its pipeline and cadence. Transit coverage here is **predicted** from each product's time bounds; gaps within a segment, detector and aperture are recorded when step 5 reads the files. Kepler quarter bounds come from the long-cadence files of one reference star.

**Step 4, recovery and injections.** `tdvsurvey.recovery` fits the observable controls, then injects impact-parameter drifts into the rolled residuals of TOI-1518 b, TOI-1355 b, WASP-33 b and KOI-13 b and freezes the duration cut from the no-drift cases. In [`survey/recovery/injections.csv`](survey/recovery/injections.csv) (400 trials), none of the 80 no-drift injections raised a false alarm, so the cut is the 3σ floor. Detection is weak for WASP-33 b and for shallow, low-b transits. [`controls.csv`](survey/recovery/controls.csv) scores the fits: of the 11 signals in the TDV denominator, 3 are recovered (TOI-1355 b, TOI-1518 b, TOI-2535 b), Kepler-108 c shows a trend with no published sign to compare, Kepler-108 b is missed, 5 give no usable trend measurement (KOI-120.01, KOI-13 b, KOI-142 b, TOI-216.02, WASP-33 b) and K2-146 c fails for lack of an ephemeris. A null result from this survey therefore does not rule out a duration change. Downloads are limited to 4 at a time and retried when MAST rate-limits. `--injections-only` and `--reuse-injections` rerun one half without the other. On an idle server `SURVEY_MAX_CORES=50` raises the 30-CPU cap for one run.

**Step 5, planet search.** `tdvsurvey.search` fits queued planets, resumes finished runs, retries failures and writes [`survey/search/ledger.csv`](survey/search/ledger.csv) with one row per confirmed planet. **The full search has been run** at Quicklook `3513605`: of 4,831 planets queried, 4,243 were fitted, 136 are controls, 348 have too short a baseline, 86 have no ephemeris, 14 have no products, 3 have no transit coverage and 1 fit fails (TOI-1226 b, an SVD that does not converge). Quicklook flags an impact-parameter trend in 19 fits (see [`accounting.json`](survey/search/accounting.json)). Planets with periods below TLS's Roche-limit grid floor (about 0.6 d) are period-checked with box least squares instead.

**Step 6, inspection.** `tdvsurvey.diagnose` writes `folds.png`, `trends.png` and `inspection.json` into each local run directory and a [`survey/inspect/summary.csv`](survey/inspect/summary.csv) row per planet. A duration slope is significant at the cut frozen by step 4 (3σ, re-validated at `3513605` with 0 of 80 null injections raising a false alarm). Of 4,243 fits, 45 have a significant duration slope; with the 19 impact-parameter flags this gives 50 leads (29 TESS, 21 Kepler). `trends.png` leaves out segments whose shape fit is unconstrained (an error of zero, b error above 1, or T14, Rp/Rs or timing errors comparable to the quantity) and lists them in a footer; the trend fit itself is unchanged. T14 and b come from the same shape fit, so they are not independent evidence.

**Step 7, challenges.** `tdvsurvey.challenge` refits each lead with other detrending windows, SAP photometry, limb darkening and density priors, leaves out one season at a time (and, for Kepler, one roll orientation at a time), repeats the fit on another product group, and records depths and eclipsing-binary checks ([`survey/challenge/summary.csv`](survey/challenge/summary.csv), `challenge.json` in each run). An error in one lead is recorded in its row instead of stopping the step. **None of the 50 leads survives.** The closest are KELT-9 b (9.1σ; fails only the SPOC 20 s refit, at 2.9σ), TOI-6041 b (6.5σ; fails without sector 18 and in TESS-SPOC 200 s) and TOI-620 b (4.8σ; fails with SAP photometry and the slow-eccentricity prior). WASP-167 b again fails without sectors 10 and 101–102 and in SPOC 20 s. Seasons first group segments closer than half a year; a group longer than a year is then split into equal blocks of about a year by segment midpoint, so Kepler's continuous Q0–Q17 coverage becomes four seasons (Q0–4, Q5–8, Q9–12, Q13–17). Kepler leads are also refit without each of the four roll orientations (quarter mod 4, with Q0 joining Q1). The controls KOI-13 b and Kepler-108 c pass every season and roll refit. No Kepler lead passes them all: Kepler-210 c (5.0σ) fails without Q13–17 and with high limb darkening, and Kepler-1519 b (4.2σ) fails without Q13–17 and without two roll orientations. L 98-59 d and TOI-2094 b could not be rerun because MAST rejected the independent-product search. Both failed the unchanged independent-product check under the previous season rule, and TOI-2094 b also failed most refit variants. Scattered light, pulsations, spot crossings and blending still need manual checks.

**Step 8, novelty and ranking.** `tdvsurvey.rank` records an ADS full-text search for each lead ([`literature.json`](survey/rank/literature.json): date, query, references) and writes [`survey/rank/ranked.csv`](survey/rank/ranked.csv) and `accounting.json`. Novelty is a human decision entered in [`reviews.csv`](survey/rank/reviews.csv); nothing is promoted without it. **The full survey yields no new candidate at the current settings.** Of the 50 leads, 13 are two-epoch leads, 32 are reduction-sensitive leads and 5 have only an impact-parameter flag without a significant duration trend; none has been reviewed.

## Targets from Agol & Fabrycky (2025)

The survey includes the named systems in the local review, including objects missing from the confirmed-planet query. The CSV contains 69 entries keyed by the planet, candidate signal or host used in the discussion. Each row gives the review role and a line in `../metis/projects/precession_tdv/agol2025/agol2025.tex` for checking the interpretation. [Survey target list (CSV)](catalog/agol2025_targets.csv) · [Agol & Fabrycky review](https://britastro.org/wp-content/uploads/2022/11/Fabrycky_Agol_TTVs_2025.pdf)

Start recovery tests with **Kepler-13 b, KOI-142 (Kepler-88 b), Kepler-117, Kepler-108, KOI-120.01 and TOI-216 b**. They probe different signatures, including resonant changes in duration and transits disappearing from view. Kepler-46 b supplies a published null test. PTFO 8-8695 has a disputed interpretation. Kepler-16, Kepler-35, Kepler-413, Kepler-47 and Kepler-64 require a binary ephemeris and a moving-star transit model.

For a host-only row, expand the confirmed transiting planets and verify each ephemeris before requesting photometry. Retain unmatched KOI or candidate designations for individual archive lookup. Deduplicate the merged list by host **and planet signal**, preserving the literature role. A timing example warrants a duration search after recentering the transits. Only a published duration or geometry signal on that planet counts toward the TDV recovery denominator. The CSV identifies the two non-transit reference systems and two TeX-comment entries separately. Archive coverage and recovery status are measured in the survey workflow.

## NExScI target selection

The documented `ps` and `pscomppars` schemas and the local snapshots checked on 2026-12-03 contain **no dedicated TDV flag**. `ttv_flag` records transit **timing** variations and is useful when deciding which timing-aware fits to inspect. `pl_trandur` is a duration in hours. Its uncertainty and limit columns describe that measurement. In particular, a blank duration or a zero timing flag leaves the TDV status unknown. The local `../wakai/data/nexsci_pscomppars.csv` contains 4,797 rows with `tran_flag=1` before coverage or quality cuts. [NExScI column definitions](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html)

Refresh the sample with the following ADQL in the archive TAP service. Use `pscomppars` for a planet-level inventory. Use `ps` and its publication references to choose a consistent ephemeris and verify the time standard before fitting. Multiple published duration values may share data or assumptions. [NExScI TAP instructions](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)

```sql
SELECT pl_name, hostname, ra, dec, tic_id, pl_orbper, pl_tranmid, pl_trandur,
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

## Running Quicklook on TESS

Use the environment containing Quicklook (revision `3513605` or later) and its `tdv` extra (`pizzetti`). On the survey machine the executable is `../quicklook/.venv/bin/quicklook`. These examples use the pinned benchmark sectors for TOI-1518 b. Use `--sector all` when inventorying new coverage. The second example uses the epoch and period in the gallery log, converts the 2.395-hour duration and its error to days, and allows individual transit timing offsets. A fresh CLI run requires access to the catalog and photometry services. [Quicklook TDV guide](https://github.com/jpdeleon/quicklook/blob/3513605/docs/tdv-search.md)

Quicklook renamed its precession search to the TDV search in [#102](https://github.com/jpdeleon/quicklook/issues/102) (merged as `3513605`). The runs recorded under `survey/` used revision `4ba01b9`, where the flags are `--precession-search` and `--precession-mode`, the HDF5 keys start with `precession_`, the figures end in `_precession.png`, and the module is `quicklook.precession`. Current Quicklook writes `tdv_` keys and `_tdv.png` figures and still accepts the old flags and module with a deprecation warning. This repository's code imports `quicklook.tdv`, so it needs `3513605` or later.

```bash
mkdir -p runs/TOI-1518b/tls runs/TOI-1518b/timed
../quicklook/.venv/bin/quicklook run --name TIC427761355 \
  --sectors 57,58,77,84,85 --exptime 120 --period-limits 1.81 2.00 \
  --tdv-mode planet --tdv-search --verbose --save --outdir runs/TOI-1518b/tls
../quicklook/.venv/bin/quicklook run --name TIC427761355 \
  --sectors 57,58,77,84,85 --exptime 120 \
  --custom-ephem 2459983.791942 0.1 1.90261131 0.00000043 0.0997917 0.0003417 \
  --tdv-mode planet --ttv-search --tdv-search --verbose --save --outdir runs/TOI-1518b/timed
```

Inspect `*_tdv.png`, the per-sector folds (`*_tdv_folds.png`) when produced, and `*_tls.h5`. The HDF5 `_scalar_data` JSON attribute contains `tdv_db_dt`, `tdv_dt14_dt`, their `_err` fields, `tdv_delta_bic`, flags and verdict. Multiply the duration slope and its error by 1,440 to convert days/year to minutes/year. The `tdv_sectors`, `tdv_t_mid`, `tdv_b`, `tdv_t14` and associated uncertainty arrays identify which sectors support the signal. At revision `4ba01b9` the planet screen requires at least two sector fits, baseline ≥1 year, |db/dt|/σ ≥3, ΔBIC = BIC(static) − BIC(linear) ≥2, and no blocking flag. Boundary solutions, a sign mismatch, and a grazing fit whose changing radius ratio can absorb the geometry are reasons to inspect the fit.

## Running Quicklook on Kepler and K2

For each planet, search MAST by KIC for Kepler and EPIC for K2. Use coordinates to resolve alternate names and verify the FITS target and aperture in crowded fields. Retrieve Kepler PDCSAP by quarter and K2 pipeline PDCSAP or EVEREST v2 by campaign. Select one extraction per cadence and use a second extraction as a robustness check. Keep a single K2 campaign as a measured epoch for a later TESS comparison. Treat subdivisions of the same campaign as one visit for baseline and ranking. [Kepler archive](https://archive.stsci.edu/missions-and-data/kepler) · [K2 archive](https://archive.stsci.edu/missions-and-data/k2) · [EVEREST products](https://archive.stsci.edu/hlsp/everest)

At revision `4ba01b9`, the CLI reserves local `--lc-file` input for its circumbinary search. For planet TDVs the archive runner calls the same engine used by the CLI's TDV search, now `quicklook.tdv.search_tdv` (`quicklook.precession.search_precession` at `4ba01b9`). Supply local FITS files for one host, mission and cadence, and one planet's period, full BJD TDB epoch and duration in days. It reads the FITS time reference (Kepler/K2 BKJD normally uses BJD − 2454833, TESS BTJD uses BJD − 2457000), applies the default mission quality mask, and flattens each file with the predicted transits masked. Monthly short-cadence files from a Kepler quarter share one geometry fit. Quicklook integrates long-cadence models over the cadence interval. The output gives each fitted epoch's duration, uncertainty and impact parameter. [Archive runner](benchmarks/archive_fit.py) · [Quicklook planet fitter](https://github.com/jpdeleon/quicklook/blob/3513605/quicklook/tdv.py)

Reproduce the Kepler pilot from the repository root. The five public long-cadence files span Q2, Q5, Q9, Q13 and Q17. The example uses the NExScI KOI-13 b ephemeris and an approximate Gaussian prior on scaled semimajor axis. Inspect short-cadence fits, dilution from the close companion, and gravity darkening before interpreting this system's geometry. [Kepler-13 b short-cadence TDV measurements](https://arxiv.org/abs/1309.2899)

```bash
mkdir -p data/kepler/9941662
base=https://archive.stsci.edu/missions/kepler/lightcurves/0099/009941662
for stamp in 2009259160929 2010174085026 2011177032512 2012179063303 2013131215648; do
  file="kplr009941662-${stamp}_llc.fits"
  curl -fL "$base/$file" -o "data/kepler/9941662/$file" || exit 1
done
../quicklook/.venv/bin/python benchmarks/archive_fit.py --mission Kepler \
  --archive-id 9941662 --period 1.763588 --epoch 2454953.56596 \
  --duration 0.13203 --a-rs-prior 4.23 0.42 data/kepler/9941662/*.fits
```

Reproduce the K2 pilot with the two EVEREST v2 long-cadence files for EPIC 212768333, campaigns 6 and 17. The example uses the local Lightkurve MAST cache and the ephemeris of the 17-day planet K2-198 b. No stellar-density prior was supplied. Check the raw aperture flux, roll/thruster flags and the other planets' transits when vetting K2 fits. [K2 campaign 17 analysis](https://doi.org/10.3847/1538-4365/aae155)

```bash
mast="$HOME/.lightkurve/cache/mastDownload/HLSP"
../quicklook/.venv/bin/python benchmarks/archive_fit.py --mission K2 \
  --archive-id 212768333 --period 17.0428683 --epoch 2457204.5687 \
  --duration 0.1233 "$mast"/hlsp_everest_k2_llc_212768333-c*/*.fits
```

| Archival test | Usable coverage | Measured result | Interpretation |
|---|---|---|---|
| Kepler-13 b (KOI-13 b), known TDV | Five quarters over 3.72 yr | Fitted T₁₄ increased from 187.34 to 188.82 min. The fitted b reached zero in the final quarter. | Direction agrees with the published lengthening. Quicklook returned unusable b uncertainties and could not score the trend. Count as a missed automated recovery. |
| K2-198 b, repeat-campaign test | C6 and C17 over 2.61 yr | T₁₄ = 185.4 ± 40.5 and 179.8 ± 32.1 min. Slope −2.13 ± 19.79 min/yr. | Inconclusive. Grazing degeneracy flagged. Retain both measurements and their uncertainties. |

**Combining missions.** Keep full BJD TDB and the catalog cycle count throughout. Check ephemeris drift and TTVs across gaps before folding. Fit each mission first. Quicklook needs two segments for its trend test. For a single campaign or quarter, measure its duration in the joint fit and retain that epoch for comparison. Compare compatible measurements with a joint transit fit allowing passband-specific limb darkening, segment-specific dilution and instrument-specific exposure integration and noise. Test a constant geometry with those same instrumental terms against a duration trend. A step coinciding with a change of instrument remains provisional until supported within a mission or by independent epochs. Carry mission coverage into the ranking so a Kepler-only or repeat-K2 detection can qualify on the same evidence as a TESS detection.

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

Produce one row per planet with links to segment-level fits and folds. Include planet name, KIC/EPIC/TIC where assigned, period and ephemeris reference, missions, quarters/campaigns/sectors, epochs in BJD TDB, total and per-mission baselines, extraction and cadence, db/dt and uncertainty, dT14/dt and uncertainty in min/yr, ΔBIC, flags, robustness checks, novelty reference/date and disposition. Keep failed fits and known recoveries in the search ledger so selection and completeness can be reconstructed.

For the first release, promote a lead to the new-candidate table after the literature review, an identifiable change in contact duration, and a repeat fit that survives timing and dilution checks. Rank candidates with consistent independent reductions and at least three epochs first. Within each evidence tier sort by decreasing |dT14/dt|/σ, then decreasing ΔBIC, then planet name for reproducible ties. Report two-epoch or reduction-sensitive leads separately. Freeze any numerical duration-significance cut using the control and injection results before applying it to discovery targets. Publish the measured TDV, its uncertainty and the observing epochs alongside the rank so that follow-up observers can assess the expected change in the next season.
