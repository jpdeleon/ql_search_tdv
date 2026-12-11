# Agol control scorecard

The CSV contains one row per frozen signal or exclusion in issue #13. It records Quicklook's backend measurements at the supplied ephemeris. The strict score requires the impact-parameter flag, a duration slope of at least 3σ and agreement with the recorded duration sign. A blank measurement, flag or sign denotes unavailable information. A zero expected sign identifies a designated null. The 4 supplementary input experiments were outside the frozen denominator.

Of 11 published positives, 10 have a numerical duration slope, 7 have a recorded nonzero comparison sign and 3 meet the strict recovery rule. Kepler-108 c passes the joint cut with an unknown reference sign. KOI-13 b and KOI-120.01 have significant duration slopes and geometry flags that prevent strict recovery. The seasonal method yields 4 numerical slopes and no strict recoveries. Its parity column distinguishes a failed sign check from an unavailable split.

Regenerate from the saved issue #13 records with `python benchmarks/agol_recovery/scorecard.py runs/agol_benchmark_13 benchmarks/agol_recovery/scorecard.csv`.
