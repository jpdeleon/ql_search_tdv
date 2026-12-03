import io
import json
from dataclasses import replace

import pandas as pd
import pytest

from tdvsurvey import rank


def test_query_names_the_planet_aliases_and_every_duration_phrase():
    query = rank.ads_query("WASP-1 b", "WASP-1", ["TIC 5"])

    for term in ('"WASP-1 b"', '"WASP-1b"', '"WASP-1"', '"TIC 5"'):
        assert f"full:{term}" in query
    for phrase in rank.PHRASES:
        assert f'full:"{phrase}"' in query


def test_literature_search_records_date_query_and_references():
    def opener(request, timeout):
        assert request.headers["Authorization"] == "Bearer secret"
        body = {
            "response": {
                "numFound": 1,
                "docs": [{"bibcode": "2020X", "title": ["Precession"], "year": "2020"}],
            }
        }
        return io.BytesIO(json.dumps(body).encode())

    found = rank.literature_search("q", token="secret", opener=opener)

    assert found["n_found"] == 1
    assert found["references"] == [
        {"bibcode": "2020X", "title": "Precession", "year": "2020"}
    ]
    assert found["searched_utc"] and found["query"] == "q"


def lead(**changes):
    row = {
        "pl_name": "A b",
        "stage": "fitted",
        "duration_significant": True,
        "survives": True,
        "n_seasons": 3,
        "independent_consistent": True,
        "decision": "pending",
        "duration_sigma": 5.0,
        "delta_bic": 10.0,
    }
    return {**row, **changes}


@pytest.mark.parametrize(
    "changes, disposition, tier",
    [
        ({}, "lead_pending_review", 1),
        ({"decision": "new"}, "new_candidate", 1),
        ({"independent_consistent": False}, "lead_pending_review", 2),
        ({"n_seasons": 2}, "two_epoch_lead", 3),
        ({"survives": False}, "reduction_sensitive_lead", 3),
        ({"survives": None}, "unchallenged_lead", 3),
        ({"decision": "published"}, "published_detection", None),
        ({"decision": "previously_proposed"}, "previously_proposed", None),
        ({"decision": "unresolved_identity"}, "unresolved_identity", None),
        ({"duration_significant": False}, "no_significant_duration_trend", None),
        ({"stage": "failed"}, "fit_failed", None),
        ({"stage": "pending"}, "pending", None),
    ],
)
def test_disposition_and_evidence_tier(changes, disposition, tier):
    result = rank.classify(lead(**changes))

    assert result == (disposition, tier)


def test_new_candidates_need_review_and_surviving_refits():
    assert rank.classify(lead(decision="new", survives=False))[0] != "new_candidate"


def test_ranking_orders_tier_then_significance_then_bic_then_name():
    table = pd.DataFrame(
        [
            lead(pl_name="t2", independent_consistent=False, duration_sigma=50.0),
            lead(pl_name="b", duration_sigma=5.0, delta_bic=10.0),
            lead(pl_name="a", duration_sigma=5.0, delta_bic=10.0),
            lead(pl_name="c", duration_sigma=5.0, delta_bic=20.0),
            lead(pl_name="d", duration_sigma=9.0),
            lead(pl_name="none", duration_significant=False),
        ]
    )

    ranked = rank.order(table)

    assert list(ranked.pl_name) == ["d", "c", "a", "b", "t2", "none"]
    assert list(ranked["rank"].iloc[:5]) == [1, 2, 3, 4, 5]
    assert pd.isna(ranked["rank"].iloc[5])


def test_accounting_counts_queried_covered_fitted_flagged_vetted():
    table = pd.DataFrame(
        {
            "stage": ["fitted", "failed", "pending", "control", "short_baseline"],
            "screen": ["priority", "priority", "qualifies", "priority", "x"],
            "duration_significant": [True, None, None, None, None],
            "b_candidate": [False, None, None, None, None],
            "decision": ["published", "pending", "pending", "pending", "pending"],
        }
    )

    counts = rank.accounting(table)

    assert counts == {
        "queried": 5,
        "covered": 4,
        "controls": 1,
        "fitted": 1,
        "failed": 1,
        "flagged": 1,
        "vetted": 1,
    }


def test_missing_reviews_file_leaves_decisions_pending(tmp_path):
    assert rank.read_reviews(tmp_path / "none.csv").empty
    path = tmp_path / "reviews.csv"
    path.write_text("pl_name,decision,reviewer,note\nA b,maybe,x,\n")
    with pytest.raises(ValueError, match="maybe"):
        rank.read_reviews(path)


def test_product_row_lists_segments_epochs_and_baselines():
    run = {
        "primary": "published",
        "spec": {"mission": "TESS", "exptime": 120, "pipeline": "SPOC"},
        "fits": {
            "published": {
                "segments": [
                    {"segment": 1, "t_mid_bjd": 2458000.0},
                    {"segment": 30, "t_mid_bjd": 2458730.5},
                ],
                "db_dt": 0.1,
                "db_dt_err": 0.01,
                "dt14_dt_min_yr": -1.0,
                "dt14_dt_err_min_yr": 0.1,
                "delta_bic": 9.0,
                "flags": [],
            }
        },
    }
    products = pd.DataFrame(
        {
            "mission": ["TESS", "TESS", "Kepler"],
            "target_id": [7, 7, 9],
            "segment": [1, 30, 2],
            "t_start": [0.0, 730.5, 0.0],
            "t_stop": [0.0, 730.5, 0.0],
        }
    )

    row = rank.product_row(run, {"tic": 7, "kic": 9, "epic": None}, products)

    assert row["fitted_segments"] == "1;30"
    assert row["epochs_bjd"] == "2458000.000;2458730.500"
    assert row["fitted_baseline_yr"] == pytest.approx(2.0, abs=0.01)
    assert row["tess_baseline_yr"] == pytest.approx(2.0, abs=0.01)
    assert row["missions"] == "Kepler;TESS"
    assert row["extraction"] == "SPOC"


def test_assemble_joins_every_step_into_one_row_per_planet(tmp_path):
    from test_search import survey_tables

    survey = tmp_path / "survey"
    for name in ("search", "inspect", "challenge"):
        (survey / name).mkdir(parents=True)
    run_dir = tmp_path / "runs/A_b/TESS_120_pdcsap"
    run_dir.mkdir(parents=True)
    fit = {
        "segments": [{"segment": 1, "t_mid_bjd": 1.0}],
        "db_dt": 0.1,
        "db_dt_err": 0.01,
        "dt14_dt_min_yr": -1.0,
        "dt14_dt_err_min_yr": 0.1,
        "delta_bic": 9.0,
        "flags": ["t0_offset"],
    }
    spec = {"mission": "TESS", "exptime": 120, "pipeline": "SPOC"}
    (run_dir / "run.json").write_text(
        json.dumps({"primary": "published", "spec": spec, "fits": {"published": fit}})
    )
    pd.DataFrame(
        {
            "pl_name": ["A b", "KOI-1.01"],
            "screen": ["priority", "x"],
            "stage": ["fitted", "control"],
            "run_directory": ["runs/A_b/TESS_120_pdcsap", None],
        }
    ).to_csv(survey / "search/ledger.csv", index=False)
    pd.DataFrame(
        {
            "pl_name": ["A b"],
            "duration_significant": [True],
            "b_candidate": [True],
            "duration_sigma": [10.0],
        }
    ).to_csv(survey / "inspect/summary.csv", index=False)
    pd.DataFrame(
        {
            "pl_name": ["A b"],
            "survives": [True],
            "n_seasons": [3],
            "failed_variants": [None],
            "independent_reduction": ["independent_QLP_600"],
            "two_epoch_note": [""],
            "undetected_segments": [None],
        }
    ).to_csv(survey / "challenge/summary.csv", index=False)

    data = survey_tables()
    data = replace(data, products=data.products.assign(t_start=0.0, t_stop=1.0))
    reviews = rank.read_reviews(tmp_path / "no.csv")

    table = rank.order(rank.assemble(survey, data, tmp_path, reviews))
    table = table.set_index("pl_name")

    assert table.loc["A b", "disposition"] == "lead_pending_review"
    assert table.loc["A b", "tier"] == 1
    assert table.loc["A b", "ephemeris_reference"] == rank.EPHEMERIS_REFERENCE
    assert table.loc["A b", "fitted_segments"] == "1"
    assert table.loc["KOI-1.01", "disposition"] == "control"
