# Season forecasts for Spanish football from betting odds

Code and derived results of the paper *Daily forecasting of final standings in Spanish football's first and second divisions*,
and the page with the live forecasts of the 2026/27 season.

For each team of the first (LaLiga 1ªD) and second (LaLiga 2ªD) divisions the system gives the expected final points, a 90% prediction
interval, the range of final positions and the probability of finishing in each zone (title, top 4, promotion, play-off, relegation). The
forecast is updated every morning, once the results and odds have been updated, and shown on the page of this repository.

## Contents

| Path | Contents |
|---|---|
| `R/model.R` | The *Market* model of the paper: estimation from betting odds, exact expected points, simulation, tie-breaks, calibration |
| `R/data.R` | Reading of the data sources |
| `R/matchdays.R`, `R/charts.R` | Matchday of each match, charts and table of the page |
| `run_forecast.R` | Forecast of the current season from public files only |
| `make_page.R`, `page.Rmd` | Page with the forecasts (`site/index.html`) |
| `data/live/` | Latest forecast, sent by the live system |
| `forecasts/` | Dated forecasts of the live system since 23 December 2026 |
| `validation/` | Validation with the seasons 2005/06-2025/26 |
| `results/` | Derived results behind the tables and figures of the paper |

## How to run it

R 4.4 or later, with the packages `tidyverse`, `ggtext` and `rmarkdown` (and pandoc, included in RStudio). From the root of the repository:

```
Rscript run_forecast.R      # forecast of the current season (one minute)
Rscript make_page.R         # draws the page: site/index.html
```

`run_forecast.R` uses only the files of football-data.co.uk. The live system runs the same model with the results of the last
hours and the odds of the next round from several bookmakers, so that its figures differ slightly.

## Validation

One command repeats the whole validation, from the download of the data, and compares the new files of `results/` with the published ones:

```
Rscript validation/run_all.R
```

It takes half an hour with 22 cores. If it is interrupted, `Rscript validation/run_all.R 04` continues from the script 04. It runs these scripts, which can also be run one by one:

```
Rscript validation/01_data.R         # downloads and prepares the data (a few minutes)
Rscript validation/02_elo.R          # Elo rating, Elo model and ordered logit (1 min)
Rscript validation/03_grid.R         # Market model with every value of xi and eta, only the season in progress (15 min)
Rscript validation/03a_start.R       # Market model with the odds of the previous season, first matchdays (3 min)
Rscript validation/03b_goals.R       # Goals model (5 min)
Rscript validation/03c_home_advantage.R   # Market model with a home advantage of each team (1 min)
Rscript validation/04_forecasts.R    # Market: forecasts of final points and intervals before every round (25 min)
Rscript validation/04b_available_odds.R   # Market with fewer or more odds of the matches not played (8 min)
Rscript validation/05_dynamic.R      # Dynamic Model (6 min)
Rscript validation/06_tables.R       # results/*.csv (1 min)
```

Times with 12 cores; the variable `CORES` sets their number. The versions of R and of the packages used are in `results/versions.csv`. `validation/check_fast.R` checks the fast functions used in the estimation and
in the validation against slower and simpler versions.

The columns `low` and `high` (alone or after the name of a measure) are 95% bootstrap intervals over seasons.

| Paper | File in `results/` |
|---|---|
| Section 3 (matches) | `dataset.csv` |
| Section 4.1 (variance of the goals; home advantage of each team) | `text_figures.csv`; `ablation.csv` (Home advantage of each team) |
| Section 4.2 (ordered logit) | `accuracy_by_stage.csv` (ordered_logit), `ablation.csv` (Ordered logit - Elo) |
| Section 4.5 (weekly coefficient) | `weekly_coefficient.csv` |
| Section 4.7 (drift of the strengths) | `drift.csv`, `drift_by_lag.csv` |
| Section 5.2 (penalty of *Goals*) | `goals_eta.csv` |
| Table 1 and Figure 1 | `accuracy_by_stage.csv`, `error_curve.csv` |
| Section 6.1 (*Dynamic Model* and *Market*) | `dynamic_differences.csv` |
| Table 2, and *Goals* with three previous seasons (Section 6.1) | `ablation.csv`; last row of each league, `dynamic_differences.csv` (average) |
| Section 6.3 | `parameter_surface.csv`, `rolling_selection.csv`, `selected_parameters.csv`; comparison with the *Dynamic Model*, `dynamic_differences.csv` (dynamic - rolling Market) |
| Table 3 and Figure 2 | `intervals.csv`, `interval_differences.csv`, `interval_rules.csv`, `dynamic.csv` |
| Section 6.4 (ranges of positions; share of the simulations inside ranges and intervals) | `position_ranges.csv` |
| Figure 3 | `reliability.csv`, `zone_skill.csv` |
| Section 6.5 (available odds) | `available_odds.csv` |
| Section 7.4 (overreaction of the market) | `ablation.csv` (Correcting the overreaction of the market) |
| Other figures quoted in the text | `text_figures.csv` |
| Forecast of each team before each round, 2008/09-2025/26 | `validation_first.csv`, `validation_second.csv` |

## Prospective test

`forecasts/first.csv` and `forecasts/second.csv` keep dated forecasts of the live system since 23 December 2026, with the version of the model
(`MODEL_VERSION` in `R/model.R`), so any change of the model during the season is visible. Version 1.1 (24 December 2026) only changed the
weights of the Elo prior, which are now different in each division. They are used only before the third matchday, so versions 1.0 and 1.1 give
the same forecasts for the rest of the 2026/27 season. Version 1.2 (24 December 2026) counts the age of the played matches up to the next
round, as the validation does, and not up to the last match played. The expected points change by about 0.2 at most during the Christmas break and
less in a normal week. Version 1.3 (25 December 2026) replaces the Elo rating of the first matchdays by the odds of the previous season, and
computes the fit with an analytical gradient. From the third matchday on the expected points change by 0.01 at most. At the end of the 2026/27 season the forecasts can be compared with the final standings.

## Data that are not redistributed

- Historical results and average odds: [football-data.co.uk](https://www.football-data.co.uk). The scripts download them. Its [fair data usage
  policy](https://football-data.co.uk/contact.php) allows academic research, with at most two automated downloads per week, so please do not run
  `run_forecast.R` on a more frequent schedule. The live system follows the same limit.
- The live odds of the individual bookmakers used by the live system.

The only match data in this repository are the results of the 2026/27 season (`data/live/matches_*.csv`), which are needed to draw the page.
