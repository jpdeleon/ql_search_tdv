# Expanded search for duration trends

The December 10 baseline contains 7,299 frozen candidate signals and 321 measured duration slopes. The archive lookup covered 6,697 signals with fewer than three measured seasons. The observation index, per-signal coverage decisions and selected product paths are retained here. The 8,565 distinct requested files cover 1,937 candidate signals on 1,838 hosts. A predicted transit only establishes an opportunity to measure a duration. Gaps, quality flags, depth and duration precision determine whether a season actually contributes.

The selection uses Kepler long-cadence light curves and TESS SPOC 120-second products. Within each archive season, candidate products must cover a transit and both baseline wings. Select missing products in descending order of predicted events until the combined files cover at least two even and two odd transits. For a previously unmeasured season with sufficient predicted events in the cache, a new product must add at least one distinct event. A target must have three qualifying seasons before any downloads are selected.

The acquisition audit matched all 8,565 planned products to the frozen screen manifest. It records 5,412 downloaded Kepler light curves, 3,147 downloaded TESS light curves, and six cached Kepler files. Fourteen partial Kepler quarters had nonstandard archive filenames. The bucket listings resolved all fourteen. The complete input manifest contains 19,580 distinct paths, including other previously cached photometry. [Acquisition ledger](acquisition.csv.gz) · [Partial-quarter retry results](retried.csv) · [Full screen inputs](inputs.csv.gz)

## Expanded screen results

The frozen population remains 7,299. Of 3,088 signals with enough files to attempt a duration fit, 862 yielded a slope. The archive expansion added 103 measurable KOIs and 438 measurable TOIs, retaining every previous slope. Seven TESS signals passed the unchanged screen. Four appeared for the first time. None of the 113 measurable KOIs passed. [Counts by mission](counts.csv) · [Signal-by-signal changes](changes.csv.gz) · [Initial leads](leads.csv)

| Signal | Screen membership | Seasons | Fixed σ¹ | Adjusted σ¹ | Adjusted slope (min/yr) | Paired checks |
|---|---|---:|---:|---:|---:|---|
| TOI-502.01 | New | 3 | 7.79 | 6.81 | +4.91 ± 0.72 | Passed |
| TOI-4505.01 | Original | 3 | 4.69 | 6.07 | +17.66 ± 2.91 | Passed |
| TOI-1114.01 | New | 5 | 4.24 | 5.25 | +2.25 ± 0.43 | Passed |
| TOI-211.01 | New | 4 | 3.20 | 3.53 | +2.55 ± 0.72 | Passed |
| TOI-2954.01 | New | 3 | 3.14 | 2.74 | +3.84 ± 1.40 | Below 3σ |
| TOI-3475.01 | Original | 3 | 3.34 | 1.87 | +2.24 ± 1.20 | Below 3σ, season omission changes sign |
| TOI-2192.01 | Original | 3 | 3.25 | 1.77 | +2.02 ± 1.14 | Below 3σ, season omission changes sign |

¹ Both fits use identical flux samples. The initial screen can use more samples. All seven leads passed the parity direction test in both timing modes. For a three-season lead, omitting one season leaves a slope between two measurements. [Paired checks](timing_checks.csv) · [Season durations and omission slopes](timing_seasons.csv) · [Event offsets](timing_offsets.csv)

## Native Quicklook validation

All four timing survivors were run with the native planet TDV and TTV searches on the pinned 120-second SPOC sectors. The catalog period set the ±5% TLS search interval. The recovered TLS period and the duration sign and significance were audited from the saved HDF5. Positive duration slopes mean that the fitted transits lengthen.

| Signal | TLS period (d) | Relative period error | Native duration slope (min/yr) | Duration σ | Geometry flag | TTV flag | Manual vetting |
|---|---:|---:|---:|---:|---|---|---|
| [TOI-502.01](native/TOI-502.01/summary.md) | 2.9412498 | 0.00067% | +2.66 ± 0.31 | 8.58 | Yes | No | [Packet](../../../for_manual_vetting/TOI-502.01/TESS_120_pdcsap/README.md) |
| [TOI-1114.01](native/TOI-1114.01/summary.md) | 2.4887732 | 0.00006% | +1.16 ± 0.30 | 3.88 | Yes | No | [Packet](../../../for_manual_vetting/TOI-1114.01/TESS_120_pdcsap/README.md) |
| [TOI-4505.01](native/TOI-4505.01/summary.md) | 19.4726989 | 0.00164% | +1.28 ± 8.10 | 0.16 | No | Yes | Below native cut |
| [TOI-211.01](native/TOI-211.01/summary.md) | 6.5638665 | 0.00002% | +0.04 ± 0.46 | 0.08 | No | Yes | Below native cut |

The duration and geometry columns use separate native fit outputs. The TTV flag records the final native timing verdict. For TOI-502.01 the raw timing test was significant, but Quicklook rejected the TTV flag because the median per-transit signal-to-noise ratio was 9.0, below its threshold of 10. TOI-211.01 illustrates why both fits matter. Its paired seasonal slope passed at 3.53σ, but its native duration slope was consistent with zero while the timing test detected variations. TOI-4505.01 retained its positive trend in the paired screen at 6.07σ, while the native fit measured +1.28 ± 8.10 min/yr across 27 fitted sectors over 5.17 years and detected timing variations. The packet links identify discovery leads for manual review. [Machine-readable outcomes](native/outcomes.csv) · [CLI input manifest](native/targets.csv)

## Timing check

Repeat each fit on the flux samples common to the original and timing-adjusted windows. Scan event time over the smaller of 0.1 day, a quarter period and 0.6 catalog durations. Require an interior peak, a chi-squared improvement of at least 16 and three in-transit cadences. Use the median measured offset for unconstrained events. Record each offset, the slopes from omitting individual seasons, and the even/odd slopes for both fits. A survivor needs a measurable offset and must pass the original three-sigma, omission and parity criteria in both fits, in the same direction.

The three original leads were checked before the expansion. TOI-4505.01 retained a positive timing-adjusted slope at 6.07σ. TOI-2192.01 and TOI-3475.01 fell to 1.77σ and 1.87σ. Neither retained the slope direction under every season omission. [Original timing checks](../original_timing/timing_checks.csv) · [Season omissions](../original_timing/timing_seasons.csv)

## Reproduction

The timing scan and native CLI used Quicklook commit [64fbc081](https://github.com/jpdeleon/quicklook/commit/64fbc0814b4335a11a664748659a52cfcad32a9c) with Python 3.10.20. Package versions were numpy 2.2.6, scipy 1.15.3, astropy 6.1.7, lightkurve 2.6.0, pandas 2.3.3, h5py 3.16.0, transitleastsquares 2.3.0.

Run from the repository root with the Quicklook environment. The products CSV freezes the download decision against the pre-expansion cache. The screening manifest freezes the full file list used, including previously cached photometry. The half-year season grouping, duration fits, minimum significance, parity and season-omission criteria are shared with the baseline.

```sh
export PYTHONPATH=.
py=../quicklook/.venv/bin/python
base=survey/candidate_extension
out=$base/expanded
run=runs/extension_expansion
mkdir -p "$run"
scripts/limits.sh 4 "$py" -m scripts.candidate_extension.fetch "$out/products.csv" "$run/downloads.csv" --resume
scripts/limits.sh 1 "$py" -m scripts.candidate_extension.retry "$out/products.csv" "$run/downloads.csv" "$run/retried.csv" "$run/listings"
scripts/limits.sh 12 "$py" scripts/search_candidate_extension.py --inputs "$out/inputs.csv.gz" --out "$run/replay" --workers 12
scripts/limits.sh 5 "$py" -m scripts.candidate_extension.timing "$run/replay/leads.csv" "$run/replay" --inputs "$out/inputs.csv.gz" --workers 5
scripts/limits.sh 1 "$py" -m scripts.candidate_extension.accounting "$base" "$run/replay"
```

The native CLI commands are recorded in each target directory as `command.txt` and can be replayed with Bash from the repository root. The native audit requires the saved TIC, sectors, cadence, pipeline and detrending to match. The TLS period must agree to within 0.05%. A three-sigma native duration slope in the same direction qualifies a target for manual duration vetting. The independent impact-parameter flag and its slope describe the geometric evidence.

To replay the coverage plan, use the pre-expansion cache and run the following command with the frozen observation index.

```sh
scripts/limits.sh 1 "$py" -m scripts.candidate_extension.plan "$out/observations.csv.gz" "$run/plan_replay" --cache /path/to/pre-expansion/mastDownload
```
