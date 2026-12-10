"""Check the on-disk discovery queue against the survey benchmark inputs."""

import pandas as pd

from tdvsurvey.common import ROOT, SURVEY
from tdvsurvey.controls import is_control


def test_manual_vetting_excludes_benchmark_signals():
    controls = pd.read_csv(SURVEY / "controls/controls.csv")
    gallery = pd.read_csv(SURVEY / "sample/gallery_hot_star.csv").rename(
        columns={"pl_name": "signal", "tic_id": "tic", "period_days": "period"}
    )
    benchmarks = pd.concat([controls, gallery], ignore_index=True)
    ranked = pd.read_csv(SURVEY / "rank/ranked.csv").set_index("pl_name")
    root = ROOT / "for_manual_vetting"
    for queue in (root, root / "best_candidates"):
        summary = pd.read_csv(queue / "summary.csv")
        folders = {p.name for p in queue.iterdir() if p.is_dir()}
        if queue == root:
            folders.remove("best_candidates")
        assert folders == {path.split("/")[0] for path in summary.folder}
        for row in summary.itertuples():
            assert (queue / row.folder).is_dir()
            planet = ranked.loc[row.pl_name]
            assert not is_control(
                benchmarks,
                row.pl_name,
                planet.period_d,
                planet.tic,
                planet.kic,
                planet.epic,
            ), row.pl_name
