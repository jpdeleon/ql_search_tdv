"""Compare fixed and fitted transit times on the same archived photometry."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from inputs import load
from tdvsurvey import challenge, engine

TARGETS = ("Kepler-46 b", "KOI-13 b", "Kepler-108 c", "TOI-1518 b")


def run(jobs, out):
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in TARGETS:
        job = jobs[name]
        light = engine.read_light_set(job["files"])
        spec = job["spec"]
        eph = engine.Ephemeris(**spec["ephemeris"])
        drops = [()] + (
            challenge.seasons(light.segments) if name == "Kepler-46 b" else []
        )
        fig, axes = plt.subplots(1, 2, sharey=True, figsize=(9, 4))
        for ax, timing in zip(axes, (0, spec["max_timing_offset_d"] or 0.1)):
            for omit in drops:
                subset = challenge.without_segments(light, omit) if omit else light
                fit = engine.analyze(
                    subset,
                    eph,
                    engine.Settings(max_timing_offset_d=timing),
                    spec["a_rs_prior"],
                )
                rec = engine.record(fit)
                rows.append(
                    dict(
                        target=name,
                        timing_window_d=timing,
                        omitted=str(omit),
                        **{
                            k: rec[k]
                            for k in (
                                "n_segments",
                                "n_timed_transits",
                                "dt14_dt_min_yr",
                                "dt14_dt_err_min_yr",
                                "db_dt",
                                "db_dt_err",
                                "is_candidate",
                                "reason",
                            )
                        },
                    )
                )
                if not omit:
                    for group in challenge.seasons(subset.segments):
                        use = np.zeros(len(subset.time), bool)
                        for seg in subset.segments:
                            if seg.number in group:
                                use |= (subset.time >= seg.tmin) & (
                                    subset.time <= seg.tmax
                                )
                        phase = engine._phase_offset(subset.time[use], eph, fit.offsets)
                        edges = np.linspace(-eph.duration_d, eph.duration_d, 51)
                        bins = np.digitize(phase, edges)
                        med = [
                            np.median(fit.flat.flux[use][bins == i])
                            if np.any(bins == i)
                            else np.nan
                            for i in range(1, len(edges))
                        ]
                        ax.plot(
                            12 * (edges[:-1] + edges[1:]),
                            med,
                            label=f"{group[0]}–{group[-1]}",
                        )
            ax.set_title("Adjusted times" if timing else "Fixed ephemeris")
            ax.set_xlabel("Hours from transit center")
        axes[0].set_ylabel("Normalized flux")
        axes[1].legend(fontsize=7)
        fig.suptitle(name)
        fig.tight_layout()
        fig.savefig(out / (name.replace(" ", "_") + "_timing.png"), dpi=140)
        plt.close(fig)
    with (out / "timing.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(load(args.cache), args.output)
