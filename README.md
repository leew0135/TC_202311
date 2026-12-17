# Local emissions or regional transport? Point sources and air quality in Taichung, Taiwan

How often, and by how much, do coastal industrial point sources affect an urban monitoring site in Taichung?
This repository joins three weeks (1–22 November 2023) of hourly public data:

- **Stack emissions**: hourly SO₂ and NOₓ from facilities with continuous emission monitoring systems (CEMS)
- **Ambient air quality**: hourly SO₂, NOₓ, wind speed and wind direction at 19 national monitoring stations
- **Transport**: hourly 24-hour HYSPLIT back-trajectories and their cluster assignment (stagnant vs. ventilated weather)

It asks four questions: how often the site was downwind of each group of sources, whether SO₂ was higher in those hours, whether an emission-weighted upwind index tracks measured SO₂ and NOₓ, and how the daily cycle of each pollutant changes from the coast to inland.

![Upwind emission index and measured SO₂ / NOₓ](figures/taichung_F2_timeseries.png)

## Main results

- The site was downwind of the Taichung Harbor industrial complex in **13.8 %** of daytime hours and **0.6 %** of nighttime hours (non-calm hours).
- The harbor complex emitted **93 %** of the CEMS-reported SO₂ in the region, but in stagnant weather SO₂ was only **+0.4 ppb** higher when the site was downwind (95 % CI −0.1 to +1.2 ppb).
- The four highest SO₂ peaks at Xitun (3.4–5.6 ppb) coincided with harbor emission episodes, which covered about 3 % of hours.
- NOₓ follows the daily traffic cycle and does not track point-source emissions. An apparent NOₓ correlation in ventilated weather came from dividing the index by wind speed.

This is an observation-based screening analysis, not a dispersion model.

## Repository layout

```
R/
  01_downwind.R                CEMS cleaning; hours the site was downwind of each source group; far-field trajectories
  02_so2_polar.R               SO₂ bivariate polar plots and conditional probability function (openair)
  03_downwind_concentration.R  SO₂ and NOₓ in downwind vs. other hours, at the site and at every station
  04_upwind_index.R            hourly upwind emission index; Spearman correlations; time series
  05_diurnal_heatmap.R         daily cycle of SO₂ and NOₓ at 19 stations, by weather type
  06_web_figures.R             the three figures in figures/
data/
  raw/          not in the repository: download as described below (git-ignored)
  processed/    small tables needed to run the scripts (included)
figures/        final figures (PNG, 1800 px wide, and SVG)
output/         written by the scripts (git-ignored)
```

## Get the data

The two raw files come from Taiwan's Ministry of Environment (MOENV) open data and are not redistributed here.
Download them by hand and save them under `data/raw/` with exactly these names:

| File | Content | Source |
|---|---|---|
| `EPA_data_1029_1130.csv` | Hourly air-quality and wind data, 19 stations in central Taiwan, 29 Oct – 30 Nov 2023 (Big5 encoding) | [MOENV Environmental Data Open Platform](https://data.moenv.gov.tw/en), hourly air-quality monitoring data |
| `AQX_P_187_Resource.zip` | Hourly CEMS stack monitoring records, November 2023 | [MOENV Environmental Data Open Platform](https://data.moenv.gov.tw/en), dataset AQX_P_187 |

Files in `data/processed/`:

| File | Content |
|---|---|
| `point_sources.csv` | Point sources used: CEMS control number (`cno`), source group, coordinates. Facility names are deliberately left out. |
| `moenv_stations_central.csv` | Station coordinates (MOENV dataset AQX_P_07) |
| `TC_gfs_HR_processed_UTC.csv` | Hourly 24-hour HYSPLIT back-trajectories (GFS meteorology) from the sampling site |
| `cluster_gfs_eul.csv` | Trajectory cluster for each of the 42 day/night sampling periods (C1, C2 stagnant; C3, C4 ventilated) |

Data license: [Open Government Data License, version 1.0](https://data.gov.tw/license) (Taiwan).

## Reproduce

Run the scripts in order from the repository root:

```bash
Rscript R/01_downwind.R
Rscript R/02_so2_polar.R
Rscript R/03_downwind_concentration.R
Rscript R/04_upwind_index.R
Rscript R/05_diurnal_heatmap.R
Rscript R/06_web_figures.R
```

Scripts 03–06 read the tables that 01 writes to `output/01_downwind/`. The whole run takes about 5 minutes.

Requirements (tested with R 4.5.3):

- dplyr, readr, tidyr, lubridate, ggplot2, sf, patchwork, ggrepel, ragg, svglite
- **openair 2.19.0** for `02_so2_polar.R`: the script fails with openair ≥ 3.0. Install with `remotes::install_version("openair", "2.19.0")`.
- Optional: maptiles and tidyterra for shaded-relief basemaps (needs internet; tiles are cached in `cache/`). Without them the maps are drawn on a plain background.

## Conventions

- Time stamps are local time (UTC+8); an hour labelled 08:00 is the 08:00–09:00 average.
- Values with a QC flag in the MOENV data are treated as missing.
- Calm hours (wind < 0.5 m/s) count as undetermined, not as "not downwind". Sensitivity runs use 1.0 m/s.
- The site is downwind of a source when the wind direction is within ±22.5° of the bearing from the site to the source. Sensitivity runs use ±30°.
- CEMS emission rates (kg/h) are computed from concentration and flow (dry gas, 0 °C, 1 atm), with NOₓ expressed as NO₂.

## Limitations

- Ships, unmonitored industrial parks and ammonia are not in the CEMS data. The large petrochemical complex at Mailiao (> 50 km south) is outside the index and is checked only with back-trajectories.
- Three weeks in one season; downwind statistics are uncertain.
- Wind is taken from the Xitun station, 3.2 km from the sampling site; the trajectory start point is about 2.3 km from the site.

## License

Code: MIT (see `LICENSE`). Data: Open Government Data License, version 1.0.
