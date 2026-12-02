"""Seasonal extension of the final Task 2(b) paired 2025 benchmark."""

import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from methods import metrics

ROOT = HERE.parents[2]
DATA = ROOT / "reproduction_data"
TEMP = DATA / "06_hko_gfs_temperature_2025/cases.csv"
RAIN = DATA / "05_gfs_daily_rainfall_2025/comparison_inputs/daily_comparison.csv"
OBS = DATA / "02_hko_observations"
CLOUD = OBS / "weather_context_2022-2025.csv.gz"
HQ_TEMP = OBS / "hq_temperature_1991-2025.csv.gz"
RESULT = HERE / "results"
DAYS = pd.date_range("2025-01-01", "2025-12-31", name="date")
SEASONS = ("Winter", "Spring", "Summer", "Autumn")
SEASON_FOR_DAY = pd.Series(np.array(SEASONS)[DAYS.month % 12 // 3], index=DAYS)
BOOTSTRAPS = 2000


def calendar_draws(block):
    """Match the original benchmark's circular calendar-block bootstrap."""
    rng = np.random.default_rng(3522)
    starts = rng.integers(0, len(DAYS), size=(BOOTSTRAPS, int(np.ceil(len(DAYS) / block))))
    return ((starts[:, :, None] + np.arange(block)) % len(DAYS)).reshape(BOOTSTRAPS, -1)[:, :len(DAYS)]


def drawn_means(values, draws):
    by_day = values.reindex(DAYS).to_numpy()
    sampled = by_day[draws]
    valid = np.isfinite(sampled).sum(axis=1)
    return np.divide(np.nansum(sampled, axis=1), valid,
                     out=np.full(len(draws), np.nan), where=valid > 0)


def interval(samples):
    samples = samples[np.isfinite(samples)]
    if len(samples) < .9 * BOOTSTRAPS:
        return (np.nan, np.nan)
    return tuple(np.quantile(samples, [.025, .975]))


def load_temperature():
    rows = pd.read_csv(TEMP, parse_dates=["valid_date"]).rename(columns={"valid_date": "date"})
    assert len(rows) == 5110 and not rows.duplicated(["date", "variable", "lead_days"]).any()
    expected = pd.MultiIndex.from_product([DAYS, ["tmax", "tmin"], range(1, 8)])
    assert rows.set_index(["date", "variable", "lead_days"]).index.difference(expected).empty
    assert rows.groupby(["date", "variable"])["observed"].nunique().eq(1).all()
    for product in ["hko", "bilinear", "nearest", "bilinear_sampled"]:
        assert rows[product].notna().all()
        rows[f"{product}_error"] = rows[product] - rows.observed
        rows[f"{product}_ae"] = rows[f"{product}_error"].abs()
        rows[f"{product}_gap"] = rows[f"{product}_ae"] - rows.hko_ae
    for side, sign in [("cold", -1), ("warm", 1)]:
        rows[f"{side}_gap"] = (sign * rows.bilinear_error).clip(lower=0) - (sign * rows.hko_error).clip(lower=0)
    assert np.allclose(rows.cold_gap + rows.warm_gap, rows.bilinear_gap)
    for variable, expected in [("tmax", 1.665), ("tmin", .215)]:
        assert abs(rows.loc[rows.variable.eq(variable), "bilinear_gap"].mean() - expected) < .0005
    return rows


def temperature_scores(rows, draws):
    results, contrasts = [], []
    for variable, cases in rows.groupby("variable"):
        season_bootstrap = {}
        for lead in [0, *range(1, 8)]:
            by_lead = cases if lead == 0 else cases[cases.lead_days.eq(lead)]
            for season in SEASONS:
                subset = by_lead[by_lead.date.map(SEASON_FOR_DAY).eq(season)]
                daily = subset.groupby("date").mean(numeric_only=True)
                estimates = drawn_means(daily.bilinear_gap, draws[7])
                lo, hi = interval(estimates)
                means = daily.mean()
                results.append(dict(
                    variable=variable, season=season, lead_days=lead, n_dates=len(daily), n_cases=len(subset),
                    hko_mae=means.hko_ae, gfs_mae=means.bilinear_ae,
                    hko_bias=means.hko_error, gfs_bias=means.bilinear_error,
                    gap=means.bilinear_gap, gap_lo=lo, gap_hi=hi,
                    cold_error_contribution=means.cold_gap, warm_error_contribution=means.warm_gap,
                    nearest_gap=means.nearest_gap, sampled_gap=means.bilinear_sampled_gap,
                ))
                if lead == 0:
                    season_bootstrap[season] = (means.bilinear_gap, estimates, drawn_means(daily.bilinear_gap, draws[14]))
        for earlier, later in combinations(SEASONS, 2):
            a, a7, a14 = season_bootstrap[earlier]
            b, b7, b14 = season_bootstrap[later]
            lo, hi = interval(b7 - a7)
            lo14, hi14 = interval(b14 - a14)
            contrasts.append(dict(variable=variable, season=later, reference=earlier, estimate=b-a,
                                  lo7=lo, hi7=hi, lo14=lo14, hi14=hi14))
    return pd.DataFrame(results), pd.DataFrame(contrasts)


def weather_diagnostics(rows, draws):
    cloud = pd.read_csv(CLOUD, parse_dates=["observation_date"])
    cloud = cloud.loc[cloud.series_code.eq("obs_hko_daily_mean_cloud") & cloud.data_completeness.eq("C")]
    cloud = cloud.set_index("observation_date").value_numeric.reindex(DAYS).rename("cloud")
    assert cloud.between(0, 100).all()
    temperatures = pd.read_csv(HQ_TEMP, parse_dates=["observation_date"])
    temperatures = temperatures.loc[
        temperatures.series_code.eq("obs_hko_daily_tmax") & temperatures.data_completeness.eq("C")
    ].set_index("observation_date").value_numeric.sort_index()
    max_change = temperatures.diff().abs().reindex(DAYS).rename("max_change")
    errors = rows.loc[rows.variable.eq("tmax")].groupby("date")[
        ["bilinear_gap", "bilinear_error", "hko_error", "cold_gap", "observed"]
    ].mean()
    assert np.allclose(errors.observed, temperatures.reindex(DAYS))
    data = errors.join(cloud).join(max_change)
    assert data.index.equals(DAYS) and data.notna().all().all()
    data["season"] = SEASON_FOR_DAY

    # Fit associations at the date level after averaging the seven matched leads.
    # Season indicators compare days within seasons, with a common slope across seasons.
    season_flags = pd.get_dummies(data.season)[list(SEASONS)].to_numpy(dtype=float)
    x = np.column_stack((season_flags, data.cloud / 20, data.max_change))
    outcomes = ["bilinear_gap", "bilinear_error", "hko_error"]
    y = data[outcomes].to_numpy()
    estimates = np.linalg.lstsq(x, y, rcond=None)[0][-2:]
    sampled = np.array([np.linalg.lstsq(x[ids], y[ids], rcond=None)[0][-2:] for ids in draws])
    output = []
    for predictor_idx, predictor in enumerate(["cloud_per_20_percentage_points", "abs_day_to_day_tmax_change_per_c"]):
        for outcome_idx, outcome in enumerate(outcomes):
            lo, hi = interval(sampled[:, predictor_idx, outcome_idx])
            output.append(dict(predictor=predictor, outcome=outcome, estimate=estimates[predictor_idx, outcome_idx],
                               lo=lo, hi=hi, n_dates=len(data)))
    return data, pd.DataFrame(output)


def rainfall_scores(draws):
    rows = pd.read_csv(RAIN, parse_dates=["date_hkt"]).set_index("date_hkt").rename_axis("date")
    assert rows.index.equals(DAYS)
    matched = rows.gfs_complete & rows.hko_complete & rows.hq_observed_numeric_mm.notna() & rows.observation_qc.eq("C")
    assert matched.sum() == 308 and not matched.loc["2025-09-24"]
    results = []
    for omit in (False, True):
        keep = matched & (rows.index != pd.Timestamp("2025-05-30")) if omit else matched
        for season in SEASONS:
            season_rows = rows.loc[keep & SEASON_FOR_DAY.eq(season)]
            for product in ["gfs_bilinear_mm", "gfs_nearest_mm"]:
                hko, gfs, observed = [season_rows[c] for c in ["hko_original_composite_mm", product, "hq_observed_numeric_mm"]]
                hko_metrics, gfs_metrics = metrics(hko, observed), metrics(gfs, observed)
                difference = (gfs - observed).abs() - (hko - observed).abs()
                lo, hi = interval(drawn_means(difference, draws))
                results.append(dict(season=season, gfs_mapping=product, omit_may30=omit, n_dates=len(season_rows),
                                    hko_mae=hko_metrics["mae"], gfs_mae=gfs_metrics["mae"],
                                    hko_rmse=hko_metrics["rmse"], gfs_rmse=gfs_metrics["rmse"],
                                    gap=difference.mean(), gap_lo=lo, gap_hi=hi))
    return pd.DataFrame(results)


def save_plot(fig, filename):
    for suffix in ("pdf", "png"):
        fig.savefig(RESULT / f"{filename}.{suffix}", dpi=220)
    plt.close(fig)


def plot_leads(scores):
    subset = scores[scores.lead_days.ne(0)]
    fig, axes = plt.subplots(1, 2, figsize=(8.9, 3.5), layout="constrained")
    fig.get_layout_engine().set(w_pad=.16, h_pad=.10)
    styles = [("#246888", "o", "-"), ("#AD4F18", "s", "--"), ("#3D743E", "^", "-."), ("#80547D", "D", ":")]
    for ax, (variable, title) in zip(axes, [("tmax", "Daily maximum temperature"), ("tmin", "Daily minimum temperature")]):
        for season, (color, marker, linestyle) in zip(SEASONS, styles):
            values = subset.loc[subset.variable.eq(variable) & subset.season.eq(season)].sort_values("lead_days")
            ax.fill_between(values.lead_days, values.gap_lo, values.gap_hi, color=color, alpha=.08, linewidth=0)
            ax.plot(values.lead_days, values.gap, label=season, color=color, marker=marker, linestyle=linestyle,
                    lw=1.7, ms=4.1)
        ax.axhline(0, color="#646a70", linewidth=.9)
        ax.set(xticks=range(1, 8), xlabel="Forecast lead (days)", ylabel="GFS minus HKO MAE (°C)")
        ax.set_title(title, loc="left", fontsize=11.5, fontweight="semibold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e2e7eb", linewidth=.7)
        ax.set_axisbelow(True)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", frameon=False, ncols=4)
    save_plot(fig, "task2b_seasonal_temperature")


def plot_intervals(ax, point, lower, upper, labels, xlabel, title):
    y = np.arange(len(labels))
    ax.axvline(0, color="#646a70", linewidth=.9)
    ax.errorbar(point, y, xerr=[point - lower, upper - point], fmt="o",
                color="#246888", markersize=5, capsize=3)
    ax.set(yticks=y, yticklabels=labels, xlabel=xlabel, ylim=(len(labels) - .5, -.5))
    ax.set_title(title, loc="left", fontsize=11, fontweight="semibold")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#e2e7eb", linewidth=.7)
    ax.set_axisbelow(True)


def plot_diagnostics(scores, coefficients):
    tmax = scores.loc[scores.variable.eq("tmax") & scores.lead_days.eq(0)]
    tmax = tmax.set_index("season").loc[list(SEASONS)]
    fig, (components, weather) = plt.subplots(1, 2, figsize=(10, 3.35), layout="constrained")
    fig.get_layout_engine().set(w_pad=.14, wspace=.10)
    y = np.arange(len(tmax))
    components.axvline(0, color="#646a70", linewidth=.9)
    components.barh(y, tmax.cold_error_contribution, height=.48, color="#246888", label="Underprediction")
    components.barh(y, tmax.warm_error_contribution, height=.48, color="#B47145", label="Overprediction")
    components.scatter(tmax.gap, y, marker="D", color="#20242a", s=19, zorder=3, label="Net MAE gap")
    components.set(yticks=y, yticklabels=SEASONS, xlabel="GFS minus HKO contribution (°C)")
    components.invert_yaxis()
    components.set_title("Under- and overprediction of daily maxima", loc="left", fontsize=11, fontweight="semibold")
    components.spines[["top", "right", "left"]].set_visible(False)
    components.tick_params(axis="y", length=0)
    components.grid(axis="x", color="#e2e7eb", linewidth=.7)
    components.set_axisbelow(True)
    components.legend(loc="upper center", bbox_to_anchor=(.5, -.23), ncols=3, frameon=False, fontsize=8)

    effects = coefficients.loc[coefficients.outcome.eq("bilinear_gap")].set_index("predictor").loc[
        ["cloud_per_20_percentage_points", "abs_day_to_day_tmax_change_per_c"]
    ]
    plot_intervals(weather, effects.estimate, effects.lo, effects.hi,
                   ["Mean cloud cover\n(+20 percentage points)", "Absolute day-to-day change\n(+1°C)"],
                   "Associated change in MAE gap (°C)", "Observed weather associations")
    weather.set_xlim(-.93, .12)
    save_plot(fig, "task2b_temperature_diagnostics")


def plot_rainfall(rain):
    bilinear = rain[rain.gfs_mapping.eq("gfs_bilinear_mm")]
    full = bilinear[~bilinear.omit_may30].set_index("season").loc[list(SEASONS)].reset_index()
    without_may30 = bilinear[bilinear.omit_may30 & bilinear.season.eq("Spring")]
    shown = pd.concat([full, without_may30], ignore_index=True)
    labels = [f"{season} ({n} days)" for season, n in zip(shown.season, shown.n_dates)]
    labels[-1] = f"Spring without 30 May ({shown.n_dates.iloc[-1]} days)"
    fig, ax = plt.subplots(figsize=(8.8, 3.5), layout="constrained")
    plot_intervals(ax, shown.gap, shown.gap_lo, shown.gap_hi, labels,
                   "GFS minus HKO MAE (mm)", "Daily rainfall error gap by season")
    ax.axhline(3.5, color="#c6cdd1", linewidth=.8, linestyle="--")
    save_plot(fig, "task2b_seasonal_rainfall")


def main():
    RESULT.mkdir(exist_ok=True)
    draws = {block: calendar_draws(block) for block in (7, 14)}
    rows = load_temperature()
    scores, contrasts = temperature_scores(rows, draws)
    weather, coefficients = weather_diagnostics(rows, draws[7])
    rain = rainfall_scores(draws[7])
    for name, table in [("temperature_scores", scores), ("temperature_season_contrasts", contrasts),
                        ("weather_coefficients", coefficients), ("rainfall_scores", rain)]:
        table.to_csv(RESULT / f"{name}.csv", index=False, float_format="%.8f")
    weather.to_csv(RESULT / "tmax_daily_weather.csv", float_format="%.8f")
    audit = dict(temperature_dates=int(rows.date.nunique()), temperature_cases=len(rows),
                 rainfall_dates=int(rain.loc[~rain.omit_may30 & rain.gfs_mapping.eq("gfs_bilinear_mm"), "n_dates"].sum()),
                 draws=BOOTSTRAPS, block_days=[7, 14], seed=3522,
                 inputs={p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in [TEMP, RAIN, CLOUD, HQ_TEMP]})
    (RESULT / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    plot_leads(scores)
    plot_diagnostics(scores, coefficients)
    plot_rainfall(rain)


if __name__ == "__main__":
    main()
