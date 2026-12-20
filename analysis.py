from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines.statistics import logrank_test, multivariate_logrank_test
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from statsmodels.stats.proportion import proportion_confint


ROOT = Path(__file__).resolve().parent
DATA_FILE = ROOT / "raw data Di Lelio et al 2021.xls"
OUT = ROOT / "outputs"
FIG = OUT / "figures"

RNG = np.random.default_rng(20261220)
BOOTSTRAPS = 5000

PAPER_DOI = "10.3389/fpls.2021.678830"
DATA_DOI = "10.5281/zenodo.7875721"


def ensure_dirs() -> None:
    OUT.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)


def read_sheet(name: str) -> pd.DataFrame:
    return pd.read_excel(DATA_FILE, sheet_name=name, header=None)


def numeric(series: pd.Series) -> np.ndarray:
    return pd.to_numeric(series, errors="coerce").dropna().to_numpy(dtype=float)


def mean_summary(values: np.ndarray) -> dict[str, float]:
    values = np.asarray(values, dtype=float)
    return {
        "n": int(values.size),
        "mean": float(np.mean(values)),
        "sd": float(np.std(values, ddof=1)),
        "se": float(np.std(values, ddof=1) / np.sqrt(values.size)),
        "min": float(np.min(values)),
        "max": float(np.max(values)),
    }


def hedges_g(treatment: np.ndarray, control: np.ndarray) -> float:
    treatment = np.asarray(treatment, dtype=float)
    control = np.asarray(control, dtype=float)
    n1, n0 = treatment.size, control.size
    pooled_sd = math.sqrt(
        ((n1 - 1) * np.var(treatment, ddof=1) + (n0 - 1) * np.var(control, ddof=1))
        / (n1 + n0 - 2)
    )
    if pooled_sd == 0:
        return float("nan")
    correction = 1 - 3 / (4 * (n1 + n0) - 9)
    return float(correction * (np.mean(treatment) - np.mean(control)) / pooled_sd)


def bootstrap_hedges_ci(
    treatment: np.ndarray, control: np.ndarray, n_boot: int = BOOTSTRAPS
) -> tuple[float, float]:
    treatment = np.asarray(treatment, dtype=float)
    control = np.asarray(control, dtype=float)
    estimates = np.empty(n_boot)
    for i in range(n_boot):
        estimates[i] = hedges_g(
            RNG.choice(treatment, treatment.size, replace=True),
            RNG.choice(control, control.size, replace=True),
        )
    estimates = estimates[np.isfinite(estimates)]
    if estimates.size == 0:
        return (float("nan"), float("nan"))
    lo, hi = np.quantile(estimates, [0.025, 0.975])
    return float(lo), float(hi)


def one_way_anova(groups: list[np.ndarray], labels: list[str]) -> dict[str, float | int]:
    arrays = [np.asarray(x, dtype=float) for x in groups]
    n_total = sum(x.size for x in arrays)
    k = len(arrays)
    f_stat, p_value = stats.f_oneway(*arrays)
    grand_mean = np.mean(np.concatenate(arrays))
    ss_between = sum(x.size * (np.mean(x) - grand_mean) ** 2 for x in arrays)
    ss_within = sum(np.sum((x - np.mean(x)) ** 2) for x in arrays)
    ss_total = ss_between + ss_within
    eta_sq = ss_between / ss_total if ss_total > 0 else float("nan")
    return {
        "test": "one_way_anova",
        "groups": "|".join(labels),
        "k": k,
        "n_total": n_total,
        "df_between": k - 1,
        "df_within": n_total - k,
        "statistic": float(f_stat),
        "p_value": float(p_value),
        "effect_size": float(eta_sq),
        "effect_size_name": "eta_squared",
    }


def student_t_from_summary(
    treatment: np.ndarray, control: np.ndarray
) -> dict[str, float | int | str]:
    treatment = np.asarray(treatment, dtype=float)
    control = np.asarray(control, dtype=float)
    result = stats.ttest_ind(treatment, control, equal_var=True)
    ci_low, ci_high = bootstrap_hedges_ci(treatment, control)
    mean_difference = float(np.mean(treatment) - np.mean(control))
    diff_bootstrap = np.empty(BOOTSTRAPS)
    for i in range(BOOTSTRAPS):
        diff_bootstrap[i] = np.mean(
            RNG.choice(treatment, treatment.size, replace=True)
        ) - np.mean(RNG.choice(control, control.size, replace=True))
    diff_low, diff_high = np.quantile(diff_bootstrap, [0.025, 0.975])
    relative_percent = (
        float(mean_difference / np.mean(control) * 100) if np.mean(control) != 0 else float("nan")
    )
    return {
        "test": "student_t",
        "n_treatment": int(treatment.size),
        "n_control": int(control.size),
        "df": int(treatment.size + control.size - 2),
        "statistic": float(result.statistic),
        "p_value": float(result.pvalue),
        "mean_difference": mean_difference,
        "mean_difference_ci95_low": float(diff_low),
        "mean_difference_ci95_high": float(diff_high),
        "relative_percent_vs_control": relative_percent,
        "effect_size": hedges_g(treatment, control),
        "effect_size_name": "Hedges_g",
        "effect_size_ci95_low": ci_low,
        "effect_size_ci95_high": ci_high,
    }


def add_summary_row(
    rows: list[dict], analysis: str, endpoint: str, condition: str, group: str, values: np.ndarray
) -> None:
    rows.append(
        {
            "analysis": analysis,
            "endpoint": endpoint,
            "condition": condition,
            "group": group,
            **mean_summary(values),
        }
    )


def extract_radial_growth() -> tuple[pd.DataFrame, pd.DataFrame]:
    sheet = read_sheet("Figure 2")
    blocks = [
        ("T22", 20, 4),
        ("T22", 25, 8),
        ("P1", 20, 12),
        ("P1", 25, 16),
    ]
    value_columns = {24: 2, 48: 9, 72: 16}
    records = []
    summaries = []
    for strain, temp, start in blocks:
        for hour, column in value_columns.items():
            values = numeric(sheet.iloc[start : start + 4, column])
            for replicate, value in enumerate(values, start=1):
                records.append(
                    {
                        "strain": strain,
                        "temperature_c": temp,
                        "hour": hour,
                        "replicate": replicate,
                        "radial_growth_mm": float(value),
                    }
                )
            add_summary_row(
                summaries,
                "radial_growth",
                "radial_growth_mm",
                f"{hour} h, {temp} C",
                strain,
                values,
            )
    return pd.DataFrame(records), pd.DataFrame(summaries)


def radial_growth_tests(tidy: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for hour in (24, 48, 72):
        for temp in (20, 25):
            subset = tidy[(tidy["hour"] == hour) & (tidy["temperature_c"] == temp)]
            t22 = subset.loc[subset["strain"] == "T22", "radial_growth_mm"].to_numpy()
            p1 = subset.loc[subset["strain"] == "P1", "radial_growth_mm"].to_numpy()
            result = one_way_anova([t22, p1], ["T22", "P1"])
            rows.append(
                {
                    "comparison": f"{temp} C, {hour} h",
                    "source_result_column": 0,
                    "reported_statistic": {
                        (20, 24): 1.19,
                        (20, 48): 21.55,
                        (20, 72): 405.60,
                        (25, 24): 130.85,
                        (25, 48): 170.97,
                        (25, 72): 76.80,
                    }[(temp, hour)],
                    **result,
                }
            )
        all_groups = [
            tidy[
                (tidy["hour"] == hour) & (tidy["temperature_c"] == temp) & (tidy["strain"] == strain)
            ]["radial_growth_mm"].to_numpy()
            for temp in (20, 25)
            for strain in ("T22", "P1")
        ]
        result = one_way_anova(all_groups, ["T22-20", "T22-25", "P1-20", "P1-25"])
        rows.append(
            {
                "comparison": f"all four strain-temperature groups, {hour} h",
                "source_result_column": 0,
                "reported_statistic": {24: 122.10, 48: 157.20, 72: 130.93}[hour],
                **result,
            }
        )
    return pd.DataFrame(rows)


def extract_cfu() -> tuple[pd.DataFrame, pd.DataFrame]:
    sheet = read_sheet("Figure 2")
    blocks = [
        ("T22", 20, 29),
        ("P1", 20, 30),
        ("T22", 25, 34),
        ("P1", 25, 35),
    ]
    records = []
    summaries = []
    for strain, temp, column in blocks:
        values = numeric(sheet.iloc[4:7, column])
        for replicate, value in enumerate(values, start=1):
            records.append(
                {
                    "strain": strain,
                    "temperature_c": temp,
                    "replicate": replicate,
                    "log10_cfu": float(value),
                }
            )
        add_summary_row(
            summaries,
            "soil_cfu",
            "log10_cfu",
            f"{temp} C",
            strain,
            values,
        )
    return pd.DataFrame(records), pd.DataFrame(summaries)


def cfu_tests(tidy: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for temp in (20, 25):
        subset = tidy[tidy["temperature_c"] == temp]
        t22 = subset.loc[subset["strain"] == "T22", "log10_cfu"].to_numpy()
        p1 = subset.loc[subset["strain"] == "P1", "log10_cfu"].to_numpy()
        if temp == 20:
            treatment, control = p1, t22
            reported = 9.88
            comparison = "P1 vs T22 at 20 C"
        else:
            treatment, control = t22, p1
            reported = 14.632
            comparison = "T22 vs P1 at 25 C"
        rows.append(
            {
                "comparison": comparison,
                "reported_statistic": reported,
                **student_t_from_summary(treatment, control),
            }
        )
    return pd.DataFrame(rows)


def extract_grouped_values(
    sheet_name: str,
    block_specs: list[dict],
    endpoint: str,
    unit: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    sheet = read_sheet(sheet_name)
    records = []
    summaries = []
    for spec in block_specs:
        for group, column in spec["columns"].items():
            values = numeric(sheet.iloc[spec["start"] : spec["end"], column])
            for replicate, value in enumerate(values, start=1):
                records.append(
                    {
                        "endpoint": endpoint,
                        "condition": spec["condition"],
                        "group": group,
                        "replicate": replicate,
                        "value": float(value),
                        "unit": unit,
                    }
                )
            add_summary_row(
                summaries, endpoint, unit, spec["condition"], group, values
            )
    return pd.DataFrame(records), pd.DataFrame(summaries)


def grouped_anova_rows(
    tidy: pd.DataFrame, endpoint: str
) -> tuple[list[dict], list[dict]]:
    tests = []
    posthocs = []
    for condition in tidy["condition"].drop_duplicates():
        subset = tidy[tidy["condition"] == condition]
        labels = ["Control", "T22", "P1"]
        groups = [
            subset.loc[subset["group"] == group, "value"].to_numpy() for group in labels
        ]
        result = one_way_anova(groups, labels)
        tests.append({"endpoint": endpoint, "condition": condition, **result})
        tukey = pairwise_tukeyhsd(
            endog=subset["value"].to_numpy(),
            groups=subset["group"].to_numpy(),
            alpha=0.05,
        )
        frame = pd.DataFrame(
            tukey._results_table.data[1:], columns=tukey._results_table.data[0]
        )
        for _, row in frame.iterrows():
            posthocs.append(
                {
                    "endpoint": endpoint,
                    "condition": condition,
                    "group1": row["group1"],
                    "group2": row["group2"],
                    "mean_difference": float(row["meandiff"]),
                    "p_adj": float(row["p-adj"]),
                    "ci95_low": float(row["lower"]),
                    "ci95_high": float(row["upper"]),
                    "reject": bool(row["reject"]),
                }
            )
    return tests, posthocs


def extract_longevity() -> tuple[pd.DataFrame, pd.DataFrame]:
    return extract_grouped_values(
        "Figure 4A and B",
        [
            {
                "condition": "20 C",
                "start": 5,
                "end": 38,
                "columns": {"Control": 2, "T22": 3, "P1": 4},
            },
            {
                "condition": "25 C",
                "start": 5,
                "end": 38,
                "columns": {"Control": 10, "T22": 11, "P1": 12},
            },
        ],
        "adult_longevity",
        "days",
    )


def extract_spodoptera_fertility() -> tuple[pd.DataFrame, pd.DataFrame]:
    return extract_grouped_values(
        "Figure 5A and B",
        [
            {
                "condition": "20 C",
                "start": 5,
                "end": 19,
                "columns": {"Control": 2, "T22": 3, "P1": 4},
            },
            {
                "condition": "25 C",
                "start": 5,
                "end": 19,
                "columns": {"Control": 8, "T22": 9, "P1": 10},
            },
        ],
        "spodoptera_eggs_per_female",
        "eggs_per_female",
    )


def extract_aphid_fertility() -> tuple[pd.DataFrame, pd.DataFrame]:
    return extract_grouped_values(
        "Figure 8 ",
        [
            {
                "condition": "25 C",
                "start": 4,
                "end": 15,
                "columns": {"Control": 3, "T22": 4, "P1": 5},
            }
        ],
        "aphid_offspring",
        "nymphs_per_adult",
    )


def expand_survival_from_deaths(
    day: np.ndarray, deaths: np.ndarray, initial_n: int
) -> tuple[np.ndarray, np.ndarray]:
    times: list[float] = []
    status: list[int] = []
    for current_day, n_deaths in zip(day, deaths):
        n_deaths_int = int(round(float(n_deaths)))
        if n_deaths_int > 0:
            times.extend([float(current_day)] * n_deaths_int)
            status.extend([1] * n_deaths_int)
    n_survive = max(0, initial_n - int(np.sum(deaths)))
    times.extend([float(np.max(day))] * n_survive)
    status.extend([0] * n_survive)
    return np.asarray(times), np.asarray(status)


def expand_survival_from_alive(
    day: np.ndarray, alive: np.ndarray, initial_n: int
) -> tuple[np.ndarray, np.ndarray]:
    times: list[float] = []
    status: list[int] = []
    previous = initial_n
    for current_day, n_alive in zip(day, alive):
        n_alive_int = int(round(float(n_alive)))
        n_deaths = max(0, previous - n_alive_int)
        if n_deaths > 0:
            times.extend([float(current_day)] * n_deaths)
            status.extend([1] * n_deaths)
        previous = n_alive_int
    times.extend([float(np.max(day))] * max(0, previous))
    status.extend([0] * max(0, previous))
    return np.asarray(times), np.asarray(status)


def survival_test_set(
    expanded: dict[str, tuple[np.ndarray, np.ndarray]]
) -> tuple[float, float, dict[tuple[str, str], tuple[float, float]]]:
    names = ["Control", "T22", "P1"]
    all_time = np.concatenate([expanded[name][0] for name in names])
    all_event = np.concatenate([expanded[name][1] for name in names])
    all_group = np.concatenate(
        [np.repeat(name, expanded[name][0].size) for name in names]
    )
    overall = multivariate_logrank_test(all_time, all_group, all_event)
    pairs = {}
    for first, second in [("Control", "T22"), ("Control", "P1"), ("T22", "P1")]:
        result = logrank_test(
            expanded[first][0],
            expanded[second][0],
            expanded[first][1],
            expanded[second][1],
        )
        pairs[(first, second)] = (float(result.test_statistic), float(result.p_value))
    return float(overall.test_statistic), float(overall.p_value), pairs


def extract_survival_experiment(
    name: str,
    sheet_name: str,
    start: int,
    end: int,
    day_column: int,
    initial_n: int,
    group_columns: dict[str, tuple[int, int]],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sheet = read_sheet(sheet_name)
    day = numeric(sheet.iloc[start:end, day_column])
    curve_rows = []
    expanded_m = {}
    expanded_v = {}
    quality_rows = []
    for group, (alive_column, death_column) in group_columns.items():
        alive = numeric(sheet.iloc[start:end, alive_column])
        deaths = np.nan_to_num(
            pd.to_numeric(sheet.iloc[start:end, death_column], errors="coerce")
            .fillna(0)
            .to_numpy(dtype=float)
        )
        for current_day, n_alive, n_deaths in zip(day, alive, deaths):
            curve_rows.append(
                {
                    "experiment": name,
                    "group": group,
                    "day": int(current_day),
                    "alive": int(n_alive),
                    "deaths_recorded": int(n_deaths),
                    "initial_n": initial_n,
                    "survival_percent": 100 * float(n_alive) / initial_n,
                }
            )
        expanded_m[group] = expand_survival_from_deaths(day, deaths, initial_n)
        expanded_v[group] = expand_survival_from_alive(day, alive, initial_n)

        previous = initial_n
        mismatches = 0
        for n_alive, n_deaths in zip(alive, deaths):
            observed_drop = previous - int(round(n_alive))
            if observed_drop != int(round(n_deaths)):
                mismatches += 1
            previous = int(round(n_alive))
        quality_rows.append(
            {
                "experiment": name,
                "group": group,
                "rows": int(day.size),
                "recorded_deaths": int(np.sum(deaths)),
                "alive_based_deaths": int(initial_n - alive[-1]),
                "mismatched_days": mismatches,
                "initial_n": initial_n,
                "final_alive": int(alive[-1]),
            }
        )

    chi_m, p_m, pairs_m = survival_test_set(expanded_m)
    chi_v, p_v, pairs_v = survival_test_set(expanded_v)
    rows = [
        {
            "experiment": name,
            "method": "recorded_deaths_M",
            "comparison": "overall",
            "chi_square": chi_m,
            "p_value": p_m,
        },
        {
            "experiment": name,
            "method": "sensitivity_alive_drop_V",
            "comparison": "overall",
            "chi_square": chi_v,
            "p_value": p_v,
        },
    ]
    for method, pairs in [
        ("recorded_deaths_M", pairs_m),
        ("sensitivity_alive_drop_V", pairs_v),
    ]:
        for (first, second), (chi_square, p_value) in pairs.items():
            rows.append(
                {
                    "experiment": name,
                    "method": method,
                    "comparison": f"{first} vs {second}",
                    "chi_square": chi_square,
                    "p_value": p_value,
                }
            )
    return pd.DataFrame(curve_rows), pd.DataFrame(rows), pd.DataFrame(quality_rows)


def survival_endpoint_summary(curves: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (experiment, group), subset in curves.groupby(["experiment", "group"], sort=False):
        final = subset.sort_values("day").iloc[-1]
        initial_n = int(final["initial_n"])
        deaths = int(initial_n - final["alive"])
        proportion = deaths / initial_n
        low, high = proportion_confint(deaths, initial_n, alpha=0.05, method="wilson")
        rows.append(
            {
                "experiment": experiment,
                "group": group,
                "initial_n": initial_n,
                "last_day": int(final["day"]),
                "events": deaths,
                "event_proportion": proportion,
                "event_percent": 100 * proportion,
                "wilson95_low_percent": 100 * low,
                "wilson95_high_percent": 100 * high,
            }
        )
    return pd.DataFrame(rows)


def supplementary_deg_counts() -> pd.DataFrame:
    path = ROOT / "supplementary" / "Supplementary Table 3.XLSX"
    workbook = pd.ExcelFile(path)
    labels = [
        "Common up-regulated in P1 and T22",
        "Common down-regulated in P1 and T22",
        "Down in P1 and up in T22",
        "Up in P1 and down in T22",
    ]
    expected = [41, 35, 73, 48]
    rows = []
    for sheet, label, expected_n in zip(workbook.sheet_names, labels, expected):
        raw = pd.read_excel(path, sheet_name=sheet, header=None)
        # Rows 0-2 are title, blank row, and column headings.
        data_rows = raw.iloc[3:, 0].dropna()
        data_rows = data_rows.astype(str).str.strip()
        data_rows = data_rows[data_rows.ne("")]
        rows.append(
            {
                "category": label,
                "rows_counted": int(data_rows.size),
                "paper_reported": expected_n,
                "matches": int(data_rows.size) == expected_n,
            }
        )
    return pd.DataFrame(rows)


def make_comparison_table(
    radial_tests: pd.DataFrame,
    cfu_tests: pd.DataFrame,
    grouped_tests: pd.DataFrame,
    survival_tests: pd.DataFrame,
) -> pd.DataFrame:
    rows = []

    def add(
        result_id: str,
        source: str,
        reported: float,
        observed: float,
        note: str = "",
    ) -> None:
        relative = abs(observed - reported) / abs(reported) if reported != 0 else float("nan")
        status = "MATCH" if relative <= 0.01 else "MISMATCH"
        rows.append(
            {
                "result_id": result_id,
                "source": source,
                "published_value": reported,
                "reproduced_value": observed,
                "relative_difference": relative,
                "status": status,
                "note": note,
            }
        )

    for _, row in radial_tests.iterrows():
        add(
            f"radial_growth: {row['comparison']}",
            "Table 1 / Results text",
            row["reported_statistic"],
            row["statistic"],
        )
    for _, row in cfu_tests.iterrows():
        add(
            f"soil CFU t: {row['comparison']}",
            "Results text / Figure 2",
            row["reported_statistic"],
            row["statistic"],
        )

    published_grouped = {
        ("adult_longevity", "20 C"): (79.84, "F"),
        ("adult_longevity", "25 C"): (46.34, "KW"),
        ("spodoptera_eggs_per_female", "20 C"): (13.59, "F"),
        ("spodoptera_eggs_per_female", "25 C"): (61.86, "F"),
        ("aphid_offspring", "25 C"): (3.447, "F"),
    }
    for _, row in grouped_tests.iterrows():
        key = (row["endpoint"], row["condition"])
        if key not in published_grouped:
            continue
        reported, statistic_type = published_grouped[key]
        observed = row["statistic"]
        if statistic_type == "KW":
            subset_condition = row["condition"]
            endpoint = row["endpoint"]
            # The 25 C longevity result is reported as a Kruskal-Wallis test.
            if endpoint == "adult_longevity":
                longevity, _ = extract_longevity()
                data = longevity[longevity["condition"] == subset_condition]
                observed = float(
                    stats.kruskal(
                        *[
                            data.loc[data["group"] == group, "value"].to_numpy()
                            for group in ("Control", "T22", "P1")
                        ]
                    ).statistic
                )
        add(
            f"{row['endpoint']}: {row['condition']} ({statistic_type})",
            "Results text / workbook",
            reported,
            observed,
        )

    published_survival = {
        ("Spodoptera littoralis 20 C", "overall"): 16.80,
        ("Spodoptera littoralis 20 C", "Control vs T22"): 3.098,
        ("Spodoptera littoralis 20 C", "Control vs P1"): 13.58,
        ("Spodoptera littoralis 20 C", "T22 vs P1"): 5.676,
        ("Spodoptera littoralis 25 C", "overall"): 31.55,
        ("Spodoptera littoralis 25 C", "Control vs T22"): 23.12,
        ("Spodoptera littoralis 25 C", "Control vs P1"): 5.335,
        ("Spodoptera littoralis 25 C", "T22 vs P1"): 11.90,
        ("Aphid 20 C", "overall"): 6.74,
        ("Aphid 20 C", "Control vs T22"): 0.1031,
        ("Aphid 20 C", "Control vs P1"): 4.898,
        ("Aphid 20 C", "T22 vs P1"): 3.666,
        ("Aphid 25 C", "overall"): 15.68,
        ("Aphid 25 C", "Control vs T22"): 11.45,
        ("Aphid 25 C", "Control vs P1"): 0.1273,
        ("Aphid 25 C", "T22 vs P1"): 11.92,
    }
    # Use the coherent alive-series sensitivity analysis in the main comparison.
    main_survival = survival_tests[
        survival_tests["method"] == "sensitivity_alive_drop_V"
    ]
    for _, row in main_survival.iterrows():
        key = (row["experiment"], row["comparison"])
        if key in published_survival:
            add(
                f"log-rank: {key[0]} {key[1]}",
                "Results text / workbook",
                published_survival[key],
                row["chi_square"],
                "Uses the observed alive series (V), which is internally coherent for all groups.",
            )
    return pd.DataFrame(rows)


def plot_radial_and_cfu(
    radial: pd.DataFrame, cfu: pd.DataFrame, radial_tests: pd.DataFrame
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    colors = {"T22": "#1b9e77", "P1": "#d95f02"}
    for ax, temp in zip(axes[:2], (20, 25)):
        subset = radial[radial["temperature_c"] == temp]
        for strain in ("T22", "P1"):
            grouped = subset[subset["strain"] == strain].groupby("hour")["radial_growth_mm"]
            mean = grouped.mean()
            se = grouped.std(ddof=1) / np.sqrt(grouped.count())
            ax.errorbar(
                mean.index,
                mean.values,
                yerr=se.values,
                marker="o",
                capsize=3,
                linewidth=2,
                color=colors[strain],
                label=strain,
            )
        ax.set_title(f"{temp} °C")
        ax.set_xlabel("Incubation time (h)")
        ax.set_ylabel("Radial growth (mm)")
        ax.set_xticks([24, 48, 72])
        ax.set_ylim(0, 95)
        ax.legend(frameon=False)
    ax = axes[2]
    labels = ["T22 20°C", "P1 20°C", "T22 25°C", "P1 25°C"]
    positions = np.arange(4)
    block_specs = [
        ("T22", 20, "#1b9e77"),
        ("P1", 20, "#d95f02"),
        ("T22", 25, "#1b9e77"),
        ("P1", 25, "#d95f02"),
    ]
    for position, (strain, temp, color) in zip(positions, block_specs):
        values = cfu[
            (cfu["strain"] == strain) & (cfu["temperature_c"] == temp)
        ]["log10_cfu"].to_numpy()
        ax.bar(position, np.mean(values), color=color, alpha=0.82, width=0.65)
        ax.errorbar(position, np.mean(values), yerr=np.std(values, ddof=1), color="black", capsize=3)
        ax.scatter(np.full(values.size, position), values, color="black", s=18, zorder=3)
    ax.set_xticks(positions, labels, rotation=25, ha="right")
    ax.set_ylabel("Log10 CFU")
    ax.set_title("Rhizosphere CFU")
    fig.suptitle("Mycelial growth and soil colonization by Trichoderma", fontsize=13)
    fig.savefig(FIG / "figure_radial_growth_and_cfu.png", dpi=220)
    plt.close(fig)


def plot_survival(curves: pd.DataFrame) -> None:
    experiments = list(curves["experiment"].drop_duplicates())
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    colors = {"Control": "#4d4d4d", "T22": "#1b9e77", "P1": "#d95f02"}
    for ax, experiment in zip(axes.flat, experiments):
        subset = curves[curves["experiment"] == experiment]
        for group in ("Control", "T22", "P1"):
            data = subset[subset["group"] == group].sort_values("day")
            ax.step(
                data["day"],
                data["survival_percent"],
                where="post",
                linewidth=2,
                color=colors[group],
                label=group,
            )
        ax.set_title(experiment)
        ax.set_xlabel("Day")
        ax.set_ylabel("Survival (%)")
        ax.set_ylim(0, 105)
        ax.legend(frameon=False)
    fig.suptitle("Insect survival on tomato plants treated with Trichoderma", fontsize=13)
    fig.savefig(FIG / "figure_insect_survival.png", dpi=220)
    plt.close(fig)


def plot_grouped_outcomes(
    longevity: pd.DataFrame,
    spodoptera_fertility: pd.DataFrame,
    aphid_fertility: pd.DataFrame,
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
    colors = {"Control": "#4d4d4d", "T22": "#1b9e77", "P1": "#d95f02"}
    panels = [
        (axes[0], longevity, "S. littoralis adult longevity", "Days", ["20 C", "25 C"]),
        (
            axes[1],
            spodoptera_fertility,
            "S. littoralis fertility",
            "Eggs per female",
            ["20 C", "25 C"],
        ),
        (
            axes[2],
            aphid_fertility,
            "M. euphorbiae fertility",
            "Nymphs per adult",
            ["25 C"],
        ),
    ]
    offsets = {"Control": -0.36, "T22": 0.0, "P1": 0.36}
    for panel_index, (ax, data, title, ylabel, conditions) in enumerate(panels):
        for condition_index, condition in enumerate(conditions):
            center = condition_index * 2.2
            subset_condition = data[data["condition"] == condition]
            for group in ("Control", "T22", "P1"):
                values = subset_condition.loc[
                    subset_condition["group"] == group, "value"
                ].to_numpy()
                x = center + offsets[group]
                ax.bar(x, np.mean(values), color=colors[group], width=0.31, alpha=0.82)
                ax.errorbar(
                    x,
                    np.mean(values),
                    yerr=np.std(values, ddof=1),
                    color="black",
                    capsize=2,
                )
                ax.scatter(
                    np.full(values.size, x),
                    values,
                    color="black",
                    s=9,
                    alpha=0.55,
                    zorder=3,
                )
        ax.set_xticks(
            [i * 2.2 for i in range(len(conditions))],
            conditions,
        )
        ax.set_title(title)
        ax.set_ylabel(ylabel)
        if panel_index == 2:
            handles = [
                plt.Rectangle((0, 0), 1, 1, color=colors[g], label=g)
                for g in ("Control", "T22", "P1")
            ]
            ax.legend(handles=handles, frameon=False, ncol=3, loc="best")
        elif panel_index == 0:
            handles = [
                plt.Rectangle((0, 0), 1, 1, color=colors[g], label=g)
                for g in ("Control", "T22", "P1")
            ]
            ax.legend(handles=handles, frameon=False, ncol=3, loc="best")
    fig.suptitle("Reproductive and longevity endpoints (bars = mean, error bars = SD)", fontsize=13)
    fig.savefig(FIG / "figure_longevity_and_fertility.png", dpi=220)
    plt.close(fig)


def dataframe_to_json_records(frame: pd.DataFrame) -> list[dict]:
    return json.loads(frame.to_json(orient="records", force_ascii=False))


def write_web_data(
    comparison: pd.DataFrame,
    summaries: pd.DataFrame,
    radial_stats: pd.DataFrame,
    cfu_stats: pd.DataFrame,
    grouped_tests: pd.DataFrame,
    grouped_posthocs: pd.DataFrame,
    survival_tests: pd.DataFrame,
    survival_quality: pd.DataFrame,
    endpoint_summary: pd.DataFrame,
    deg_counts: pd.DataFrame,
) -> None:
    status_counts = comparison["status"].value_counts().to_dict()
    payload = {
        "paper": {
            "title": (
                "Temperature Differentially Influences the Capacity of Trichoderma Species "
                "to Induce Plant Defense Responses in Tomato Against Insect Pests"
            ),
            "short_title": "木霉温度效应论文结果复现",
            "citation": "Di Lelio et al., Frontiers in Plant Science, 2021",
            "paper_doi": PAPER_DOI,
            "data_doi": DATA_DOI,
            "paper_url": f"https://doi.org/{PAPER_DOI}",
            "data_url": f"https://doi.org/{DATA_DOI}",
            "skill_url": "https://github.com/cjh129/data-analysis-skill",
        },
        "status_counts": {
            "total": int(len(comparison)),
            "match": int(status_counts.get("MATCH", 0)),
            "mismatch": int(status_counts.get("MISMATCH", 0)),
        },
        "comparison": dataframe_to_json_records(comparison),
        "group_summaries": dataframe_to_json_records(summaries),
        "radial_growth_tests": dataframe_to_json_records(radial_stats),
        "soil_cfu_tests": dataframe_to_json_records(cfu_stats),
        "grouped_outcome_tests": dataframe_to_json_records(grouped_tests),
        "grouped_outcome_posthoc": dataframe_to_json_records(grouped_posthocs),
        "survival_tests": dataframe_to_json_records(survival_tests),
        "survival_quality": dataframe_to_json_records(survival_quality),
        "survival_endpoint_summary": dataframe_to_json_records(endpoint_summary),
        "transcriptome_counts": dataframe_to_json_records(deg_counts),
    }
    (OUT / "web_data.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )


def main() -> None:
    ensure_dirs()

    radial, radial_summary = extract_radial_growth()
    radial_stats = radial_growth_tests(radial)
    cfu, cfu_summary = extract_cfu()
    cfu_stats = cfu_tests(cfu)
    longevity, longevity_summary = extract_longevity()
    spodoptera_fertility, spodoptera_fertility_summary = extract_spodoptera_fertility()
    aphid_fertility, aphid_fertility_summary = extract_aphid_fertility()

    grouped = pd.concat(
        [longevity, spodoptera_fertility, aphid_fertility],
        ignore_index=True,
    )
    summaries = pd.concat(
        [
            radial_summary,
            cfu_summary,
            longevity_summary,
            spodoptera_fertility_summary,
            aphid_fertility_summary,
        ],
        ignore_index=True,
    )

    grouped_tests: list[dict] = []
    grouped_posthocs: list[dict] = []
    for endpoint, data in [
        ("adult_longevity", longevity),
        ("spodoptera_eggs_per_female", spodoptera_fertility),
        ("aphid_offspring", aphid_fertility),
    ]:
        tests, posthocs = grouped_anova_rows(data, endpoint)
        grouped_tests.extend(tests)
        grouped_posthocs.extend(posthocs)
    grouped_test_frame = pd.DataFrame(grouped_tests)
    grouped_posthoc_frame = pd.DataFrame(grouped_posthocs)

    c1, c1_tests, c1_quality = extract_survival_experiment(
        "Spodoptera littoralis 20 C",
        "Figure 3A and B",
        5,
        37,
        3,
        32,
        {"Control": (4, 5), "T22": (6, 7), "P1": (8, 9)},
    )
    c2, c2_tests, c2_quality = extract_survival_experiment(
        "Spodoptera littoralis 25 C",
        "Figure 3A and B",
        5,
        35,
        15,
        32,
        {"Control": (16, 17), "T22": (18, 19), "P1": (20, 21)},
    )
    c3, c3_tests, c3_quality = extract_survival_experiment(
        "Aphid 20 C",
        "Figure 6",
        8,
        35,
        2,
        50,
        {"Control": (3, 4), "T22": (5, 6), "P1": (7, 8)},
    )
    c4, c4_tests, c4_quality = extract_survival_experiment(
        "Aphid 25 C",
        "Figure 7",
        5,
        42,
        2,
        55,
        {"Control": (3, 4), "T22": (5, 6), "P1": (7, 8)},
    )
    curves = pd.concat([c1, c2, c3, c4], ignore_index=True)
    survival_tests = pd.concat([c1_tests, c2_tests, c3_tests, c4_tests], ignore_index=True)
    survival_quality = pd.concat([c1_quality, c2_quality, c3_quality, c4_quality], ignore_index=True)
    endpoint_summary = survival_endpoint_summary(curves)
    deg_counts = supplementary_deg_counts()
    comparison = make_comparison_table(
        radial_stats, cfu_stats, grouped_test_frame, survival_tests
    )
    for _, row in deg_counts.iterrows():
        comparison.loc[len(comparison)] = {
            "result_id": f"transcriptome table count: {row['category']}",
            "source": "Supplementary Table 3",
            "published_value": row["paper_reported"],
            "reproduced_value": row["rows_counted"],
            "relative_difference": 0.0,
            "status": "MATCH" if row["matches"] else "MISMATCH",
            "note": "Counted data rows after excluding title, blank line, and column headings.",
        }

    radial.to_csv(OUT / "radial_growth_tidy.csv", index=False)
    radial_stats.to_csv(OUT / "radial_growth_tests.csv", index=False)
    cfu.to_csv(OUT / "soil_cfu_tidy.csv", index=False)
    cfu_stats.to_csv(OUT / "soil_cfu_tests.csv", index=False)
    grouped.to_csv(OUT / "grouped_outcomes_tidy.csv", index=False)
    summaries.to_csv(OUT / "group_summaries.csv", index=False)
    grouped_test_frame.to_csv(OUT / "grouped_outcome_anova.csv", index=False)
    grouped_posthoc_frame.to_csv(OUT / "grouped_outcome_tukey.csv", index=False)
    curves.to_csv(OUT / "survival_curves.csv", index=False)
    survival_tests.to_csv(OUT / "survival_tests.csv", index=False)
    survival_quality.to_csv(OUT / "survival_data_quality.csv", index=False)
    endpoint_summary.to_csv(OUT / "survival_endpoint_summary.csv", index=False)
    deg_counts.to_csv(OUT / "supplementary_transcriptome_counts.csv", index=False)
    comparison.to_csv(OUT / "published_vs_reproduced.csv", index=False)
    write_web_data(
        comparison=comparison,
        summaries=summaries,
        radial_stats=radial_stats,
        cfu_stats=cfu_stats,
        grouped_tests=grouped_test_frame,
        grouped_posthocs=grouped_posthoc_frame,
        survival_tests=survival_tests,
        survival_quality=survival_quality,
        endpoint_summary=endpoint_summary,
        deg_counts=deg_counts,
    )

    plot_radial_and_cfu(radial, cfu, radial_stats)
    plot_survival(curves)
    plot_grouped_outcomes(longevity, spodoptera_fertility, aphid_fertility)

    print(f"Paper DOI: {PAPER_DOI}")
    print(f"Data DOI: {DATA_DOI}")
    print(comparison["status"].value_counts().to_string())
    print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
