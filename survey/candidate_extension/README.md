# Exploratory duration search in the candidate catalogs

This extension searches the frozen Kepler Objects of Interest (CANDIDATE) and TESS Objects of Interest (PC or APC) on hosts with cached Kepler long-cadence or TESS SPOC two-minute light curves. These designations describe the underlying transit signals. A duration-trend lead requires separate evidence. The main confirmed-planet survey keeps its original sample, detection threshold and challenge results.

## Selection and measurements

- Exclude named controls and signals matching a confirmed planet or control on the same mission identifier at the catalog period, half the period or twice the period within 0.2%. Also match confirmed planets within four arcseconds. The harmonic veto conservatively drops some genuine companions. Mask predicted transits of other known signals when their host identifier, ephemeris and duration are available.
- Use quality-zero PDCSAP cadences and a local baseline on both sides of each event. Group segments separated by more than half a year into distinct seasons. Divide continuous multi-year coverage into approximately yearly blocks.
- Fit an exposure-integrated trapezoid with free duration, depth, center, ingress fraction and baseline to each phase-binned season. Require at least two transits, a depth of at least five formal standard errors and a duration uncertainty below one third of the fitted value. Estimate errors from the fit covariance, scaled upwards when the within-season residuals exceed the bin errors.
- Require at least three measured seasons for a slope. Fit duration against time with inverse-variance weights, inflating the formal slope error when the seasonal residual scatter exceeds expectations. A lead must exceed the nominal three-standard-error cut, retain its slope direction when each season is removed in turn, and show the same direction in separate fits to even and odd transit numbers. Each parity must yield at least three measured seasons. The two parity fits share observing seasons and instrumental systematics.
- The lead threshold is exploratory. Its significance is per signal, before accounting for multiple comparisons. Trapezoids approximate limb-darkened transits. Time-variable contamination, eclipsing binaries, ephemeris errors, timing variations within a season, other candidate signals and changing observing conditions can mimic width changes. Cache membership is a selection effect. No completeness or occurrence inference is supported by these counts.

## Reproduction

From the repository root run `scripts/limits.sh 8 ../quicklook/.venv/bin/python scripts/search_candidate_extension.py --workers 8`. Set `--cache` to a Lightkurve mastDownload directory if necessary. The search reads only local files.

The ledger records one outcome per input signal. The season table lists the duration, uncertainty, depth and transit count of each accepted full-season fit. The leads table contains the rows passing the combined screen. The period is in days and the slopes are in minutes per year. The even/odd slopes test direction only.

A deterministic synthetic check with four seasons of 12 transits each recovered −13.02 ± 0.34 min/yr for an injected −13.10 min/yr trend. The constant-duration example yielded −0.34 ± 0.60 min/yr. These two examples check the fitter's sign and scale.

## Frozen-catalog run, December 10, 2026

Of 7,299 input signals, 1,135 entered the photometry search. Of these, 490 lacked three usable seasons and 324 lacked three measured durations. Among the 321 with a measured slope, three passed the full exploratory screen. All three were TESS candidates with three measured seasons.

| Signal | Duration slope (min/yr) | Nominal significance |
|---|---:|---:|
| TOI-4505.01 | +19.41 ± 4.10 | 4.74σ |
| TOI-3475.01 | +3.25 ± 0.97 | 3.35σ |
| TOI-2192.01 | +4.45 ± 1.36 | 3.27σ |

With three seasons, removing one tests only the direction between the remaining pair. The duration uncertainties and significances are conditional on this photometric model. The confirmed-planet survey's recovery statistics apply to its Quicklook pipeline. For subsequent calibration and control runs, see [the Agol recovery benchmark](../../benchmarks/agol_recovery/) and [native CLI results](../../benchmarks/agol_cli/). The candidate expansion and its paired timing checks are documented [here](expanded/README.md).
