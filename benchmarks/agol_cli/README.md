# Native CLI recovery on the issue 13 published controls

This replay runs the planetary Quicklook CLI at revision `3513605e5bd9e82eba0e66af1147c1598787bfa4`. The local TTV injection-error source differs from that revision only in line wrapping. The five eligible positive controls have frozen TESS SPOC 120 s photometry. Five positives have frozen Kepler photometry, and K2-146 c lacks a complete frozen K2 ephemeris. Both groups remain visible in the [11-control recovery table](native/recovery.csv).

The CLI uses the pinned sector list, biweight flattening, a TLS period window of ±5% around the archived period and the native planetary TDV search. TOI-216.02 and TOI-2535 b also use the native TTV search. The native timing search has its own offset model. Issue #13 supplied ephemerides and stellar priors directly to the fitting backend, so the two runs measure different parts of the workflow.

The recovery audit checks the saved TIC, cadence, pipeline, flattening method, input sectors and relative period error (≤0.0005). It requires a saved diagnostic for a measurable fit, a ≥3σ duration slope, the geometry flag and agreement with a recorded reference sign for a strict pass. The HDF5 file records both the input sectors and those that contributed usable fits. See the [per-target output index](native/results.csv) for uncertainties, fit flags and failures. The target folders hold the exact command, exit code, log, native figures and HDF5.

## Repeat from the repository root

Pass a new output directory for each batch. The manifest contains the 59 frozen cached products with SHA-256 checksums. Cache verification checks file identity before launch. Quicklook still consults its catalog services and Lightkurve archive discovery. A change in the resolved input sectors or period is reported in the audit.

```sh
env MPLBACKEND=Agg MEMORY_PER_CPU_GB=14 scripts/limits.sh 1 \
  ../quicklook/.venv/bin/python benchmarks/agol_cli/replay.py \
  ../quicklook/.venv/bin/quicklook runs/agol-cli-repeat \
  --verify-cache ~/.lightkurve/cache/mastDownload
```

Only one native process runs at a time. The runner saves a summary per target, the batch index and the recovery audit after the last target finishes.
