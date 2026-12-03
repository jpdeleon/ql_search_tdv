import pandas as pd
import pytest

from tdvsurvey import controls
from tdvsurvey.controls import Catalogs


@pytest.fixture
def catalogs():
    confirmed = pd.DataFrame(
        [
            # pl_name, hostname, ra, dec, tic_id, period, tranmid, trandur(h)
            ("Kepler-9 b", "Kepler-9", 10.0, 20.0, "TIC 11", 19.2, 2455000.0, 3.0),
            ("Kepler-9 c", "Kepler-9", 10.0, 20.0, "TIC 11", 38.9, 2455001.0, 4.0),
            ("Kepler-88 b", "Kepler-88", 30.0, 40.0, None, 10.9, 2455002.0, 3.0),
            ("K2-5 b", "K2-5", 50.0, -5.0, "TIC 55", 7.0, 2457000.0, 2.0),
            ("HAT-1 b", "HAT-1", 90.0, 10.0, "TIC 99", 2.0, 2458000.0, 2.0),
        ],
        columns=[
            "pl_name",
            "hostname",
            "ra",
            "dec",
            "tic_id",
            "pl_orbper",
            "pl_tranmid",
            "pl_trandur",
        ],
    )
    koi = pd.DataFrame(
        [
            (900, "K00377.01", "Kepler-9 b", 19.2, 10.0, 20.0, 170.0, 3.0),
            # same star, no Kepler name: only coordinates and period identify it
            (900, "K00377.02", None, 38.9, 10.0001, 20.0, 171.0, 4.0),
            (1417, "K00142.01", None, 10.9, 30.0, 40.0, 172.0, 3.0),
            (1187, "K00120.01", None, 20.5, 70.0, 45.0, 140.0, 5.0),
        ],
        columns=[
            "kepid",
            "kepoi_name",
            "kepler_name",
            "koi_period",
            "ra",
            "dec",
            "koi_time0bk",
            "koi_duration",
        ],
    )
    k2 = pd.DataFrame(
        [("K2-5 b", "K2-5", "EPIC 2120", 50.0, -5.0, 7.0)],
        columns=["pl_name", "hostname", "epic_hostname", "ra", "dec", "pl_orbper"],
    )
    return Catalogs(confirmed=confirmed, koi=koi, k2=k2)


def test_identifiers_use_names_then_coordinates_confirmed_by_period(catalogs):
    ids = controls.identify(catalogs).set_index("pl_name")

    assert ids.loc["Kepler-9 b", "kic"] == 900
    assert ids.loc["Kepler-9 b", "kic_method"] == "name"
    assert ids.loc["Kepler-9 c", "kic"] == 900
    assert ids.loc["Kepler-9 c", "kic_method"] == "coordinates+period"
    assert ids.loc["K2-5 b", "epic"] == 2120
    assert ids.loc["K2-5 b", "tic"] == 55
    assert pd.isna(ids.loc["HAT-1 b", "kic"])


def test_coordinate_match_is_rejected_when_the_period_differs(catalogs):
    koi = catalogs.koi.assign(kepler_name=None, koi_period=99.0)

    ids = controls.identify(Catalogs(catalogs.confirmed, koi, catalogs.k2))

    assert ids.kic.isna().all()


def agol(*rows):
    return pd.DataFrame(rows, columns=["target", "aliases", "review_role"])


PUBLISHED = pd.DataFrame(
    [("Kepler-88 b", "periodic_tdv", True), ("KOI-120.01", "disappearing", True)],
    columns=["planet", "observable", "in_tdv_denominator"],
)


def build(catalogs, *rows, published=PUBLISHED, gallery=()):
    table = controls.build(catalogs, agol(*rows), published, gallery)
    return table.set_index("signal")


def test_host_only_row_expands_to_its_confirmed_planets(catalogs):
    table = build(catalogs, ("Kepler-9", None, "timing_screen"))

    assert {"Kepler-9 b", "Kepler-9 c"} <= set(table.index)
    assert table.loc["Kepler-9 c", "review_role"] == "timing_screen"
    assert not table.loc["Kepler-9 c", "in_tdv_denominator"]


def test_koi_alias_resolves_and_merges_with_the_published_row(catalogs):
    table = build(catalogs, ("KOI-142", "Kepler-88 b", "published_tdv"))

    assert list(table.index).count("Kepler-88 b") == 1
    row = table.loc["Kepler-88 b"]
    assert row.status == "resolved"
    assert row.kic == 1417
    assert row.observable == "periodic_tdv"
    assert row.in_tdv_denominator
    assert row.sources == "agol2025;published"


def test_unconfirmed_koi_takes_its_ephemeris_from_the_koi_table(catalogs):
    table = build(catalogs, ("KOI-120.01", "KIC 1187", "disappearing_transits"))

    row = table.loc["KOI-120.01"]
    assert row.status == "resolved_candidate"
    assert row.kic == 1187
    assert row.period == 20.5
    assert row.epoch_bjd == 2454833 + 140.0
    assert row.duration_d == pytest.approx(5.0 / 24)


def test_unknown_reference_and_comment_rows_are_kept_and_labeled(catalogs):
    table = build(
        catalogs,
        ("PSR B1257+12", None, "reference_only"),
        ("KOI-984", None, "source_comment"),
        ("TOI-999 b", None, "timing_screen"),
    )

    assert table.loc["PSR B1257+12", "status"] == "non_transit_reference"
    assert table.loc["KOI-984", "status"] == "source_comment"
    assert table.loc["TOI-999 b", "status"] == "unmatched"


def test_gallery_controls_are_added(catalogs):
    table = build(catalogs, gallery=("HAT-1 b",))

    assert table.loc["HAT-1 b", "sources"] == "gallery;published" or (
        "gallery" in table.loc["HAT-1 b", "sources"]
    )


def test_is_control_matches_by_name_or_star_and_period(catalogs):
    table = controls.build(
        catalogs, agol(("Kepler-88 b", None, "published_tdv")), PUBLISHED, ()
    )

    assert controls.is_control(table, pl_name="Kepler-88 b")
    assert controls.is_control(table, pl_name="other", kic=1417, period=10.9)
    assert not controls.is_control(table, pl_name="other", kic=1417, period=33.0)
    assert not controls.is_control(table, pl_name="HAT-1 b", tic=99, period=2.0)


def test_run_writes_tables_and_manifest(tmp_path, catalogs):
    sample_dir = tmp_path / "sample"
    sample_dir.mkdir()
    catalogs.confirmed.to_csv(sample_dir / "confirmed.csv", index=False)
    pd.DataFrame({"pl_name": []}).to_csv(
        sample_dir / "gallery_hot_star.csv", index=False
    )
    agol_path, published_path = tmp_path / "agol.csv", tmp_path / "pub.csv"
    agol(("Kepler-9", None, "timing_screen")).to_csv(agol_path, index=False)
    PUBLISHED.to_csv(published_path, index=False)

    def fetch(query):
        return catalogs.koi if "FROM cumulative" in query else catalogs.k2

    controls.run(tmp_path / "out", sample_dir, agol_path, published_path, fetch)

    assert len(pd.read_csv(tmp_path / "out" / "identifiers.csv")) == 5
    assert (tmp_path / "out" / "controls.csv").exists()
    assert (tmp_path / "out" / "manifest.json").exists()


def test_kepler_name_resolves_to_the_archive_koi_designation(catalogs):
    renamed = catalogs.confirmed.assign(
        pl_name=lambda f: f.pl_name.replace("Kepler-88 b", "KOI-142 b"),
        hostname=lambda f: f.hostname.replace("Kepler-88", "KOI-142"),
    )
    koi = catalogs.koi.assign(
        kepler_name=catalogs.koi.kepler_name.where(
            catalogs.koi.kepoi_name != "K00142.01", "Kepler-88 b"
        )
    )

    table = build(
        Catalogs(renamed, koi, catalogs.k2),
        ("KOI-142", "Kepler-88 b", "published_tdv"),
    )

    assert "Kepler-88 b" not in table.index
    assert table.loc["KOI-142 b", "observable"] == "periodic_tdv"


def test_toi216_letters_map_to_the_archive_toi_numbers(catalogs):
    toi = pd.DataFrame(
        [("TOI-216.02", "TOI-216", 1.0, 2.0, "TIC 7", 17.16, 2458324.0, 2.0)],
        columns=catalogs.confirmed.columns,
    )
    confirmed = pd.concat([catalogs.confirmed, toi], ignore_index=True)

    table = build(
        Catalogs(confirmed, catalogs.koi, catalogs.k2),
        ("TOI-216 b", "TOI-216b", "published_tdv"),
    )

    assert table.loc["TOI-216.02", "status"] == "resolved"
