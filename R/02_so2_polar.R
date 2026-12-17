# =============================================================================
# Task 2: SO2 bivariate polar plots and CPF at Xitun
#
# Purpose : Test whether high SO2 at the MOENV Xitun station comes from the
#           directions of the coastal point sources (A1 harbor group,
#           A2 Changbin group), complementing the 0.25-deg PSCF/CWT analysis.
# Run from the repository root:  Rscript R/02_so2_polar.R
# Inputs  : data/raw/EPA_data_1029_1130.csv      (MOENV hourly data, Big5)
#           data/processed/cluster_gfs_eul.csv         (HYSPLIT cluster per sampling period)
#           data/processed/point_sources.csv    (source table with groups)
# Outputs : output/02_so2_polar/ (*.png, task2_summary.csv)
# Raw data in data/ are read only; nothing in data/ is modified.
#
# Decisions :
#   - QC flags: any value carrying a non-numeric flag (#, x, *, A, L, △) -> NA
#   - Time label: "8:00" denotes the 08:00-09:00 average; fixed UTC+8
#   - Campaign window: 2023-11-01 08:00 to 2023-11-22 06:00 (503 h)
#   - Calm hours: ws < 0.5 m/s removed (main); ws < 1.0 m/s (sensitivity)
#   - CPF: P90 main, P75 as a sensitivity check; thresholds and exceedance counts reported
#   - Regime split (stagnant C1+C2 vs ventilated C3+C4): 420 sampling hours only
# openair version used: 2.19.0
# =============================================================================

library(dplyr)
library(readr)
library(lubridate)
library(openair)

# ---- 0. Settings --------------------------------------------------------------
tz_local  <- "Etc/GMT-8"                       # fixed UTC+8, no DST
t_start   <- ymd_hm("2023-11-01 08:00", tz = tz_local)
t_end     <- ymd_hm("2023-11-22 06:00", tz = tz_local)
calm_main <- 0.5                               # m/s
calm_sens <- 1.0                               # m/s
stations  <- c("Xitun", "Shalu", "Xianxi")

# Each script version writes to its own sub-folder so runs are never mixed.
#   v1 (2026-11-25): first run, outputs were written directly to output/task2/
#   v2 (2026-11-25): B-group bearings, labels inside panel, day/night split,
#                    k = 30 for split plots, hour-only diurnal panels
out_dir <- file.path("output", "02_so2_polar")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Station coordinates (decimal degrees) used only for drawing source bearings
#   Xitun : MOENV station coordinates (24 09'44"N, 120 37'01"E)
#   Shalu : MOENV station address (Beishi Junior High School), OSM
#   Xianxi: assumed at Xianxi Junior High School, OSM
stn_xy <- tibble::tribble(
  ~station, ~lat,                    ~lon,
  "Xitun",  24 + 9/60 + 44/3600,     120 + 37/60 + 1/3600,
  "Shalu",  24.22608,                120.56895,
  "Xianxi", 24.13170,                120.46818
)

# ---- 1. Helpers ---------------------------------------------------------------
# Keep only plain numbers; any trailing/leading QC flag -> NA
clean_num <- function(x) {
  x <- trimws(x)
  ok <- grepl("^-?[0-9]*\\.?[0-9]+$", x)
  out <- rep(NA_real_, length(x))
  out[ok] <- as.numeric(x[ok])
  out
}

# Initial great-circle bearing (deg from north) from point 1 to point 2
bearing_deg <- function(lat1, lon1, lat2, lon2) {
  to_rad <- pi / 180
  p1 <- lat1 * to_rad; p2 <- lat2 * to_rad; dl <- (lon2 - lon1) * to_rad
  y <- sin(dl) * cos(p2)
  x <- cos(p1) * sin(p2) - sin(p1) * cos(p2) * cos(dl)
  (atan2(y, x) / to_rad + 360) %% 360
}

# Draw source bearings on every panel of the lattice plot currently on the device.
# openair polar plots use x = ws*sin(wd), y = ws*cos(wd).
add_bearings <- function(bear_tbl, r_max) {
  lay <- lattice::trellis.currentLayout()
  for (col in seq_len(ncol(lay))) for (row in seq_len(nrow(lay))) {
    if (lay[row, col] == 0) next
    lattice::trellis.focus("panel", col, row, highlight = FALSE)
    for (i in seq_len(nrow(bear_tbl))) {
      th <- bear_tbl$bearing[i] * pi / 180
      lattice::panel.segments(0, 0, r_max * sin(th), r_max * cos(th),
                              col = bear_tbl$col[i], lty = bear_tbl$lty[i], lwd = 1)
    }
    # one label per group at the group's mean bearing, placed INSIDE the
    # panel (radius lab_r * r_max) so it is not clipped at the frame
    lab <- bear_tbl |>
      group_by(group, col, lab_r) |>
      summarise(b = atan2(mean(sin(bearing * pi / 180)),
                          mean(cos(bearing * pi / 180))), .groups = "drop")
    lattice::panel.text(lab$lab_r * r_max * sin(lab$b),
                        lab$lab_r * r_max * cos(lab$b),
                        labels = lab$group, col = lab$col, cex = 0.8,
                        font = 2)
    lattice::trellis.unfocus()
  }
}

# Open a PNG, run a plotting expression (openair prints to the device),
# optionally overlay bearings, then close.
save_polar <- function(file, expr, bear_tbl = NULL, r_max = NULL,
                       width = 3.25, height = 3.25) {
  png(file.path(out_dir, file), width = width, height = height,
      units = "in", res = 300, pointsize = 8)
  on.exit(dev.off(), add = TRUE)
  res <- force(expr)
  if (!is.null(bear_tbl)) add_bearings(bear_tbl, r_max)
  invisible(res)
}

# ---- 2. Read and clean MOENV hourly data -------------------------------------
raw <- read_csv(file.path("data", "raw", "EPA_data_1029_1130.csv"),
                locale = locale(encoding = "CP950"),
                col_types = cols(.default = col_character()))

aq <- raw |>
  filter(station %in% stations) |>
  transmute(
    station,
    date = mdy_hm(time, tz = tz_local),         # label = start of the hour
    so2  = clean_num(SO2),
    ws   = clean_num(WIND_SPEED),
    wd   = clean_num(WIND_DIREC)
  ) |>
  filter(date >= t_start, date <= t_end)

stopifnot(all(table(aq$station) == 503))        # 503 h per station expected

# ---- 3. Map hours to sampling periods and transport regimes ------------------
# Cluster file gives the period midpoint (13:00 = day, 01:00 = night).
# Each period spans midpoint - 5 h to midpoint + 4 h (10 hourly labels):
#   day  : 08..17 of day D;   night: 20..23 of day D and 00..05 of day D+1
clus <- read_csv(file.path("data", "processed", "cluster_gfs_eul.csv"),
                 col_types = cols(.default = col_character())) |>
  transmute(
    mid     = mdy_hm(time_txt_avg, tz = tz_local),
    period  = date_txt_avg,
    cluster = cluster_gfs4_eul,
    regime  = if_else(cluster %in% c("C1", "C2"), "Stagnant (C1+C2)",
                      "Ventilated (C3+C4)")
  )
stopifnot(nrow(clus) == 42, !anyNA(clus$mid))

period_hours <- clus[rep(seq_len(nrow(clus)), each = 10), ]
period_hours$date <- period_hours$mid + hours(rep(-5:4, times = nrow(clus)))
period_hours <- select(period_hours, date, period, cluster, regime)
stopifnot(nrow(period_hours) == 420, !anyDuplicated(period_hours$date))

aq <- aq |> left_join(period_hours, by = "date")

# ---- 4. Source bearings for each station -------------------------------------
# A1 (harbor) and A2 (Changbin) are drawn on every station's plot.
# B (basin near-field) is drawn on Xitun plots only: these sources are < 8 km
# from Xitun and irrelevant for the coastal stations.
src <- read_csv(file.path("data", "processed", "point_sources.csv"),
                col_types = cols(.default = col_character())) |>
  filter(group %in% c("A1_harbor", "A2_changbin", "B_basin")) |>
  mutate(lat = as.numeric(lat), lon = as.numeric(lon))

grp_col <- c(A1_harbor = "black", A2_changbin = "grey40", B_basin = "steelblue3")
grp_lty <- c(A1_harbor = 2,       A2_changbin = 2,        B_basin = 3)
grp_lab <- c(A1_harbor = "A1",    A2_changbin = "A2",     B_basin = "B")
grp_r   <- c(A1_harbor = 0.92,    A2_changbin = 0.92,     B_basin = 0.62)  # label radius

bearings_from <- function(stn) {
  s <- filter(stn_xy, station == stn)
  keep <- if (stn == "Xitun") names(grp_lab) else c("A1_harbor", "A2_changbin")
  src |>
    filter(group %in% keep) |>
    mutate(bearing = bearing_deg(s$lat, s$lon, lat, lon),
           col     = grp_col[group],
           lty     = grp_lty[group],
           lab_r   = grp_r[group],
           group   = grp_lab[group]) |>
    select(source_id, group, bearing, col, lty, lab_r)
}

# ---- 5. Summary table (thresholds and exceedance counts) ---------------------
summ_rows <- list()
add_summary <- function(df, station, calm_thr, subset_lab) {
  v <- df$so2
  p75 <- unname(quantile(v, 0.75, na.rm = TRUE))
  p90 <- unname(quantile(v, 0.90, na.rm = TRUE))
  summ_rows[[length(summ_rows) + 1]] <<- tibble(
    station, calm_threshold_ms = calm_thr, subset = subset_lab,
    n_hours_valid = sum(!is.na(v)),
    so2_mean = mean(v, na.rm = TRUE), so2_sd = sd(v, na.rm = TRUE),
    P75 = p75, n_gt_P75 = sum(v > p75, na.rm = TRUE), n_ge_P75 = sum(v >= p75, na.rm = TRUE),
    P90 = p90, n_gt_P90 = sum(v > p90, na.rm = TRUE), n_ge_P90 = sum(v >= p90, na.rm = TRUE)
  )
}

# Hours lost to calm, per station and threshold
calm_count <- aq |>
  group_by(station) |>
  summarise(n_ws_valid = sum(!is.na(ws)),
            n_calm_lt_0.5 = sum(ws < calm_main, na.rm = TRUE),
            n_calm_lt_1.0 = sum(ws < calm_sens, na.rm = TRUE),
            .groups = "drop")

# ---- 6. Polar plots -----------------------------------------------------------
prep <- function(stn, calm_thr, sampling_only = FALSE) {
  d <- aq |>
    filter(station == stn, !is.na(ws), !is.na(wd), !is.na(so2), ws >= calm_thr)
  if (sampling_only) d <- filter(d, !is.na(period))
  d
}

for (calm_thr in c(calm_main, calm_sens)) {
  tag <- if (calm_thr == calm_main) "calm0.5" else "calm1.0"

  for (stn in stations) {
    d     <- prep(stn, calm_thr)
    r_max <- ceiling(max(d$ws))
    bt    <- bearings_from(stn)
    add_summary(d, stn, calm_thr, "campaign")

    # Main analysis: Xitun all plots; coastal stations CPF P90 only.
    # Sensitivity (calm 1.0): Xitun mean + CPF P90 only.
    if (stn == "Xitun") {
      save_polar(sprintf("Xitun_SO2_mean_%s.png", tag),
                 polarPlot(d, pollutant = "so2", statistic = "mean",
                           upper = r_max, units = "m/s",
                           key.header = "SO2 (ppb)", key.footer = ""),
                 bt, r_max)
    }
    if (stn == "Xitun" || calm_thr == calm_main) {
      save_polar(sprintf("%s_SO2_CPF_P90_%s.png", stn, tag),
                 polarPlot(d, pollutant = "so2", statistic = "cpf",
                           percentile = 90, upper = r_max, units = "m/s"),
                 bt, r_max)
    }
    if (stn == "Xitun" && calm_thr == calm_main) {
      save_polar(sprintf("Xitun_SO2_CPF_P75_%s.png", tag),
                 polarPlot(d, pollutant = "so2", statistic = "cpf",
                           percentile = 75, upper = r_max, units = "m/s"),
                 bt, r_max)
    }
  }
}

# ---- 7. Regime split at Xitun (sampling hours only, main calm threshold) -----
# The exceedance threshold is the campaign-wide P90 (same as Section 6), so the
# two regimes are compared against one common threshold. The CPF surface is the
# mean of a 0/1 exceedance indicator in each ws-wd bin, smoothed by polarPlot;
# this equals the openair CPF definition (fraction of hours above threshold).
d_all  <- prep("Xitun", calm_main)
p90_x  <- unname(quantile(d_all$so2, 0.90, na.rm = TRUE))
d_reg  <- prep("Xitun", calm_main, sampling_only = TRUE) |>
  mutate(so2_gt_p90 = as.numeric(so2 > p90_x))
r_max  <- ceiling(max(d_reg$ws))
bt     <- bearings_from("Xitun")

for (rg in unique(d_reg$regime)) {
  add_summary(filter(d_reg, regime == rg), "Xitun", calm_main, rg)
}
regime_counts <- d_reg |>
  group_by(regime) |>
  summarise(n_hours = n(), n_gt_campaign_P90 = sum(so2_gt_p90),
            campaign_P90 = p90_x, .groups = "drop")

# In the first run the ventilated panel came out blank with the default
# smoothing (k = 100) because the 148 ventilated hours occupy few ws-wd bins.
# Split plots therefore use a smaller smoothing parameter (k_split). If a panel
# is still blank, the percentile rose below is the figure to use.
k_split <- 30

save_polar("Xitun_SO2_mean_by_regime_calm0.5.png",
           polarPlot(d_reg, pollutant = "so2", statistic = "mean",
                     type = "regime", upper = r_max, units = "m/s", k = k_split,
                     key.header = "SO2 (ppb)", key.footer = ""),
           bt, r_max, width = 7, height = 3.5)

save_polar("Xitun_SO2_CPF_P90_by_regime_calm0.5.png",
           polarPlot(d_reg, pollutant = "so2_gt_p90", statistic = "mean",
                     type = "regime", upper = r_max, units = "m/s", k = k_split,
                     key.header = sprintf("P(SO2 > %.1f ppb)", p90_x),
                     key.footer = ""),
           bt, r_max, width = 7, height = 3.5)

# Percentile rose (no 2-D smoothing): robust for the sparse ventilated regime
save_polar("Xitun_SO2_percentileRose_by_regime_calm0.5.png",
           percentileRose(d_reg, pollutant = "so2", type = "regime",
                          percentile = c(25, 50, 75, 90, 95)),
           width = 7, height = 3.5)

# ---- 7b. Day vs night at Xitun (all campaign hours, main calm threshold) -----
# Day = hours labelled 08-17, night = 20-05 (same definition as the filter
# samples); transition hours 18-19 and 06-07 are excluded. Same campaign-wide
# P90 threshold as above.
d_tod <- d_all |>
  mutate(h   = hour(date),
         tod = case_when(h >= 8 & h <= 17 ~ "Day (08-18 LT)",
                         h >= 20 | h <= 5 ~ "Night (20-06 LT)",
                         TRUE ~ NA_character_),
         so2_gt_p90 = as.numeric(so2 > p90_x)) |>
  filter(!is.na(tod))

for (td in unique(d_tod$tod)) {
  add_summary(filter(d_tod, tod == td), "Xitun", calm_main, td)
}
tod_counts <- d_tod |>
  group_by(tod) |>
  summarise(n_hours = n(), n_gt_campaign_P90 = sum(so2_gt_p90),
            campaign_P90 = p90_x, median_ws = median(ws), .groups = "drop")

save_polar("Xitun_SO2_mean_by_daynight_calm0.5.png",
           polarPlot(d_tod, pollutant = "so2", statistic = "mean",
                     type = "tod", upper = r_max, units = "m/s", k = k_split,
                     key.header = "SO2 (ppb)", key.footer = ""),
           bt, r_max, width = 7, height = 3.5)

save_polar("Xitun_SO2_CPF_P90_by_daynight_calm0.5.png",
           polarPlot(d_tod, pollutant = "so2_gt_p90", statistic = "mean",
                     type = "tod", upper = r_max, units = "m/s", k = k_split,
                     key.header = sprintf("P(SO2 > %.1f ppb)", p90_x),
                     key.footer = ""),
           bt, r_max, width = 7, height = 3.5)

# ---- 8. Diurnal variation of SO2 at Xitun: hour-of-day panel only -------
# (a) all campaign hours (calm hours kept: no wind direction is needed here)
tv_all <- timeVariation(filter(aq, station == "Xitun", !is.na(so2)),
                        pollutant = "so2", ylab = "SO2 (ppb)")
png(file.path(out_dir, "Xitun_SO2_diurnal_all.png"),
    width = 3.25, height = 3, units = "in", res = 300, pointsize = 8)
print(tv_all, subset = "hour")
dev.off()

# (b) by regime: sampling hours only, so hours 06-07 and 18-19 have no data
tv_reg <- timeVariation(filter(aq, station == "Xitun", !is.na(so2), !is.na(regime)),
                        pollutant = "so2", group = "regime", ylab = "SO2 (ppb)")
png(file.path(out_dir, "Xitun_SO2_diurnal_by_regime.png"),
    width = 3.25, height = 3, units = "in", res = 300, pointsize = 8)
print(tv_reg, subset = "hour")
dev.off()
graphics.off()   # timeVariation also prints to the active device when called

# ---- 9. Write summary ---------------------------------------------------------
summary_tbl <- bind_rows(summ_rows) |>
  left_join(calm_count, by = "station")
write_csv(summary_tbl, file.path(out_dir, "task2_summary.csv"))
write_csv(regime_counts, file.path(out_dir, "task2_regime_counts.csv"))
write_csv(tod_counts, file.path(out_dir, "task2_daynight_counts.csv"))
write_csv(bind_rows(lapply(stations, function(s)
  mutate(bearings_from(s), station = s))),
  file.path(out_dir, "task2_source_bearings.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Task 2 done. Outputs in ", normalizePath(out_dir))
