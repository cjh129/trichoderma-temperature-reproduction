from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import analysis


ROOT = Path(__file__).resolve().parent


def test_primary_files_exist() -> None:
    assert (ROOT / "raw data Di Lelio et al 2021.xls").exists()
    assert (ROOT / "supplementary" / "Supplementary Table 3.XLSX").exists()
    assert (ROOT / "article_bioc.json").exists()


def test_radial_growth_anova_matches_published_values() -> None:
    tidy, _ = analysis.extract_radial_growth()
    results = analysis.radial_growth_tests(tidy)
    expected = {
        "20 C, 48 h": 21.55,
        "20 C, 72 h": 405.60,
        "25 C, 24 h": 130.85,
        "25 C, 48 h": 170.97,
        "25 C, 72 h": 76.80,
    }
    for comparison, value in expected.items():
        observed = results.loc[results["comparison"] == comparison, "statistic"].iloc[0]
        assert np.isclose(observed, value, rtol=1e-3)


def test_soil_cfu_25c_t_statistic_matches() -> None:
    tidy, _ = analysis.extract_cfu()
    results = analysis.cfu_tests(tidy)
    observed = results.loc[
        results["comparison"] == "T22 vs P1 at 25 C", "statistic"
    ].iloc[0]
    assert np.isclose(observed, 14.632, rtol=1e-3)


def test_longevity_and_fertility_statistics_match() -> None:
    longevity, _ = analysis.extract_longevity()
    groups = [
        longevity.loc[
            (longevity["condition"] == "20 C") & (longevity["group"] == group),
            "value",
        ].to_numpy()
        for group in ("Control", "T22", "P1")
    ]
    assert np.isclose(stats.f_oneway(*groups).statistic, 79.84, rtol=1e-3)

    groups25 = [
        longevity.loc[
            (longevity["condition"] == "25 C") & (longevity["group"] == group),
            "value",
        ].to_numpy()
        for group in ("Control", "T22", "P1")
    ]
    assert np.isclose(stats.kruskal(*groups25).statistic, 46.34, rtol=1e-3)

    fertility, _ = analysis.extract_spodoptera_fertility()
    groups25 = [
        fertility.loc[
            (fertility["condition"] == "25 C") & (fertility["group"] == group),
            "value",
        ].to_numpy()
        for group in ("Control", "T22", "P1")
    ]
    assert np.isclose(stats.f_oneway(*groups25).statistic, 61.86, rtol=1e-3)

    aphids, _ = analysis.extract_aphid_fertility()
    aphid_groups = [
        aphids.loc[aphids["group"] == group, "value"].to_numpy()
        for group in ("Control", "T22", "P1")
    ]
    assert np.isclose(stats.f_oneway(*aphid_groups).statistic, 3.447, rtol=1e-3)


def test_supplementary_deg_counts_match_reported_counts() -> None:
    counts = analysis.supplementary_deg_counts()
    assert counts["matches"].all()
    assert counts["rows_counted"].tolist() == [41, 35, 73, 48]


def test_quality_checks_flag_known_source_inconsistencies() -> None:
    _, _, aphid25_quality = analysis.extract_survival_experiment(
        "Aphid 25 C",
        "Figure 7",
        5,
        42,
        2,
        55,
        {"Control": (3, 4), "T22": (5, 6), "P1": (7, 8)},
    )
    assert aphid25_quality.loc[
        aphid25_quality["group"] == "Control", "mismatched_days"
    ].iloc[0] == 1
    assert aphid25_quality.loc[
        aphid25_quality["group"] == "T22", "mismatched_days"
    ].iloc[0] == 1
