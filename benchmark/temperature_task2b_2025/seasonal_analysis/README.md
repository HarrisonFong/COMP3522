# Task 2(b) seasonal forecast comparison

This extends the final 2025 Headquarters benchmark. The older `benchmark/temperature_2025` experiment used different reconstruction and forecast selection rules.

Run from the repository root with Python, NumPy, pandas and Matplotlib.

```powershell
python benchmark/temperature_task2b_2025/seasonal_analysis/run_analysis.py
```

## Method

- Compare HKO and bilinear GFS daily maximum and minimum temperature on the same 365 target dates at leads 1–7. Use [HKO meteorological seasons](https://www.weather.gov.hk/en/education/climate/general-climatology/00545-definition-of-seasons.html). Winter combines January, February and December 2025. Positive paired MAE gaps mean lower HKO error. Lead 0 in the output marks the average over all seven leads.
- Use the original benchmark's circular seven-day target-date bootstrap, with 2,000 draws and seed 3522. Keep all products and leads on the same sampled date together. Subtract the seasonal means within the same draw for pairwise season differences. The 14-day check tests sensitivity to block length. Intervals are pointwise.
- Decompose the paired MAE gap into the difference in below-observation error contributions plus the difference in above-observation contributions. Recompute the gap with nearest-grid GFS and with bilinear GFS using only samples inside the Hong Kong day. Both checks retain the same GFS runs, dates, HKO forecasts and observations.
- Fit exploratory daily maximum-temperature regressions after averaging leads within target date. Each regression includes four season indicators, observed Headquarters mean cloud amount and absolute day-to-day change in observed maximum temperature. Use 31 December 2024 for the previous-day value on 1 January 2025. The associations describe the verification sample.
- Use the 308 shared numeric rain-gauge dates and the original complete daily composites. Compute seasonal MAE and RMSE. The 30 May sensitivity drops that date from both workflows. The 24 September case is outside the shared sample because the HKO composite is incomplete.

## Outputs

- [Season-and-lead temperature figure](results/task2b_seasonal_temperature.pdf)
- [Temperature diagnostics figure](results/task2b_temperature_diagnostics.pdf) and [seasonal rainfall figure](results/task2b_seasonal_rainfall.pdf)
- [Temperature scores and reconstruction checks](results/temperature_scores.csv)
- [Direct seasonal contrasts](results/temperature_season_contrasts.csv)
- [Weather coefficients](results/weather_coefficients.csv) and [daily inputs to the regressions](results/tmax_daily_weather.csv)
- [Seasonal rainfall scores](results/rainfall_scores.csv) and [input fingerprints](results/audit.json)
- [Overleaf source patch](report_patch.diff). The figure belongs next to `main.tex`.
