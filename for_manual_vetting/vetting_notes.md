# Vetting notes: closest misses after the step-7 yearly and roll season rule

These are preliminary notes from the step-6 trend plots and the step-7 `challenge.json` files. They are not entries in `survey/rank/reviews.csv`; that file holds the human novelty decision.

## Summary

| Lead | Nominal | Failing refits | Assessment |
|---|---|---|---|
| TOI-6041 b | 6.5σ, −6.1 min/yr | without S18: 2.4σ at −5.8; TESS-SPOC 200 s: 1.8σ at −4.3 | **Follow up.** Every refit keeps the slope; the failures come from too few epochs, not a contradiction. |
| KELT-9 b | 9.1σ, −0.66 min/yr, db/dt +0.030 ± 0.003 /yr | SPOC 20 s: 2.9σ at −0.91 | **Likely already known.** Physical, but probably the published precession of KELT-9 b (see below). |
| Kepler-210 c | 5.0σ, −2.8 min/yr | high limb darkening: 1.6σ; without Q13–17: 2.1σ | **Likely systematic.** Rp/Rs rises about 12% along with b. |
| TOI-620 b | 4.8σ, −3.3 min/yr | SAP: 0.4σ at −1.3; slow eccentric prior: 0.2σ at −0.5 | **Reject.** The trend depends on the reduction. |

## TOI-6041 b

- Three epochs: 2019, 2022 and 2024.
  - T14 falls from 241 to 222 to 211 min.
  - b rises from 0.66 to 0.73 to 0.77.
  - Rp/Rs and depth are constant within their errors.
  - This is the pattern expected from a pure change in orbital geometry.
- Every refit keeps a negative slope of −4 to −6 min/yr. It fails only where data are removed or replaced:
  - Leaving out sector 18 leaves two epochs.
  - The TESS-SPOC 200 s product is noisier.
- The timing offsets are −7, −27 and −17 min, which is not linear (`t0_offset` flag). These may be TTVs from a perturber, which could also drive a change in duration, or they may be a poor reference ephemeris. Check this first.
- No odd–even or secondary-eclipse signal.
- Next steps:
  - Add newer TESS sectors when they become available.
  - Get a ground-based transit to extend the baseline.
  - Fit the TTVs.
  - Check whether the two catalog references already report a change in duration or b.

## KELT-9 b

- b rises smoothly from 0.00 to 0.18 over five years, and the timing offsets drift linearly.
- The 17σ secondary eclipse is the planet's known occultation, not a sign of an eclipsing binary.
- KELT-9 b orbits a rapidly rotating, gravity-darkened A star on a near-polar orbit. Nodal precession has been reported for it from TESS data; this note is from memory, so check the references.
- Caveats:
  - The model has no gravity darkening.
  - The first two epochs have b pinned at the boundary (`b_at_boundary`).
- Treat it as a control-like recovery of a known effect, not a new candidate.

## Kepler-210 c

- T14 falls and b rises, but Rp/Rs and depth also rise steadily from 0.057 to 0.064 over Q1–Q17.
  - A change in geometry at fixed planet size cannot change Rp/Rs.
  - At b ≈ 0.85 a larger b would, if anything, make the transit shallower.
- The rising Rp/Rs points to the b–Rp/Rs degeneracy at high b, or to dilution or crowding that varies across the mission (`depth_change` flag).
- The odd–even difference of 16σ also suggests a blend or the wrong period.
- Refits keep the slope at about −2.7 min/yr but lose significance.

## TOI-620 b

- Near-grazing: b is 0.86–0.94 (`grazing_degeneracy` flag), and contamination varies between sectors (`contamination_varies`).
- With SAP photometry the slope collapses to −1.3 min/yr, and with a slow eccentric prior to −0.5 min/yr.
- Rp/Rs is not monotonic, and sector 89 was dropped from the plot because its Rp/Rs error is too large.
