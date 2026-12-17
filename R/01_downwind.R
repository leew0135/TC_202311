# =============================================================================
# Task 3: How often was the sampling site downwind of the major point sources?
#
# Purpose : For each of the 42 filter-sampling periods, count the hours in which
#           the sampling site lay downwind of each source group (A1 harbor,
#           A2 Changbin, B basin near-field, C north), optionally weighted by
#           hourly CEMS emissions; for the far field (Mailiao, ~60 km) count the
#           hourly back trajectories that passed over the source.
# Run from the repository root:  Rscript R/01_downwind.R
# Inputs  : data/raw/EPA_data_1029_1130.csv       MOENV hourly data (Big5)
#           data/processed/cluster_gfs_eul.csv          cluster per sampling period
#           data/processed/point_sources.csv     source table with groups
#           data/raw/AQX_P_187_Resource.zip       CEMS hourly records, Nov 2023
#           data/processed/TC_gfs_HR_processed_UTC.csv  hourly HYSPLIT back trajectories
# Outputs : output/01_downwind/
# Raw data in data/ are read only.
#
# Decisions :
#   - Receptor = sampling site; wind = MOENV Xitun hourly WS/WD (QC flags -> NA)
#   - Time label "8:00" = 08:00-09:00, fixed UTC+8; CEMS m_time and trajectory
#     arrival time are aligned the same way (label = start of the hour)
#   - Calm (ws < 0.5 m/s) or missing wind -> "undetermined", NOT "not downwind";
#     sensitivity: calm < 1.0 m/s
#   - Downwind of a source if WD is within +/-22.5 deg of the bearing from the
#     site to the source (sensitivity +/-30 deg); downwind of a group if
#     downwind of any source in the group
#   - CEMS: only code2 ending in "10" (monitor normal, valid value) is used;
#     other codes -> NA. Shutdown (F*) and overhaul (G*) periods are kept.
#     Negative values -> NA. Missing hours stay NA (no gap filling).
#   - Emission rate (kg/h) = ppm * 1e-6 * Q / 0.022414 * MW / 1000, assuming
#     Q (CMH) is dry gas at 0 degC, 1 atm; NOx expressed as NO2 (MW 46.0055)
#   - Far field (Mailiao only): a trajectory "passes" the source if any point
#     (linearly interpolated between hourly endpoints) lies within 10 km of
#     the source (sensitivity 20 km) at height < 1000 m AGL, within 24 h
#   - Limitation: the sector method uses the concurrent wind and ignores
#     transport time (~2.5-3 h from A1/A2 at 2 m/s)
# NOTE: the trajectory file starts at 24.179N, 120.641E (about 2.3 km NNW of
#       the sampling site). Kept as is (listed as a limitation).
# =============================================================================

library(dplyr)
library(readr)
library(lubridate)
library(tidyr)

# ---- 0. Settings --------------------------------------------------------------
out_dir <- file.path("output", "01_downwind")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tz_local <- "Etc/GMT-8"
t_start  <- ymd_hm("2023-11-01 08:00", tz = tz_local)
t_end    <- ymd_hm("2023-11-22 06:00", tz = tz_local)

site <- c(lat = 24 + 9/60 + 34/3600, lon = 120 + 38/60 + 54/3600)  # sampling site

# Analysis variants: first row is the main analysis
variants <- tibble::tribble(
  ~variant,           ~calm_ms, ~half_width_deg,
  "main_calm0.5_hw22.5", 0.5,   22.5,
  "sens_calm1.0_hw22.5", 1.0,   22.5,
  "sens_calm0.5_hw30",   0.5,   30
)
near_groups <- c("A1_harbor", "A2_changbin", "B_basin", "C_north")

# Far field
mailiao        <- c(lat = 23.803222, lon = 120.1905)  # Mailiao industrial complex (approx. centre)
traj_radius_km <- c(10, 20)                           # main, sensitivity
traj_max_hgt_m <- 1000
traj_substeps  <- 10                                   # interpolation points per hour

# Molar masses (g/mol) and molar volume at 0 degC, 1 atm (m3/mol)
mw <- c(so2 = 64.066, nox = 46.0055)
vm <- 0.022414

# ---- 1. Helpers ---------------------------------------------------------------
clean_num <- function(x) {
  x <- trimws(x)
  ok <- grepl("^-?[0-9]*\\.?[0-9]+$", x)
  out <- rep(NA_real_, length(x))
  out[ok] <- as.numeric(x[ok])
  out
}

bearing_deg <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  y <- sin((lon2 - lon1) * r) * cos(lat2 * r)
  x <- cos(lat1 * r) * sin(lat2 * r) -
       sin(lat1 * r) * cos(lat2 * r) * cos((lon2 - lon1) * r)
  (atan2(y, x) / r + 360) %% 360
}

haversine_km <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 +
       cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(sqrt(a))
}

# smallest absolute angle between two directions (deg)
ang_diff <- function(a, b) abs(((a - b + 180) %% 360) - 180)

# ---- 2. Hourly wind at Xitun --------------------------------------------------
wind <- read_csv(file.path("data", "raw", "EPA_data_1029_1130.csv"),
                 locale = locale(encoding = "CP950"),
                 col_types = cols(.default = col_character())) |>
  filter(station == "Xitun") |>
  transmute(date = mdy_hm(time, tz = tz_local),
            ws   = clean_num(WIND_SPEED),
            wd   = clean_num(WIND_DIREC)) |>
  filter(date >= t_start, date <= t_end)
stopifnot(nrow(wind) == 503)

# ---- 3. Sampling periods ------------------------------------------------------
clus <- read_csv(file.path("data", "processed", "cluster_gfs_eul.csv"),
                 col_types = cols(.default = col_character())) |>
  transmute(mid     = mdy_hm(time_txt_avg, tz = tz_local),
            period  = date_txt_avg,
            period_no = as.integer(date_nb_avg),
            cluster = cluster_gfs4_eul,
            regime  = if_else(cluster %in% c("C1", "C2"), "Stagnant", "Ventilated"),
            tod     = if_else(hour(mid) == 13, "Day", "Night"))
stopifnot(nrow(clus) == 42, !anyNA(clus$mid))

period_hours <- clus[rep(seq_len(nrow(clus)), each = 10), ]
period_hours$date <- period_hours$mid + hours(rep(-5:4, times = nrow(clus)))
period_hours <- select(period_hours, date, period, period_no, cluster, regime, tod)
stopifnot(nrow(period_hours) == 420, !anyDuplicated(period_hours$date))

hrs <- period_hours |> left_join(wind, by = "date")
stopifnot(nrow(hrs) == 420)

# ---- 4. Source bearings from the sampling site --------------------------------
src <- read_csv(file.path("data", "processed", "point_sources.csv"),
                col_types = cols(.default = col_character())) |>
  filter(group %in% near_groups) |>
  mutate(lat = as.numeric(lat), lon = as.numeric(lon),
         has_cems = as.logical(has_cems),
         bearing  = bearing_deg(site["lat"], site["lon"], lat, lon),
         dist_km  = haversine_km(site["lat"], site["lon"], lat, lon))
write_csv(select(src, source_id, group, has_cems, cno, lat, lon, bearing, dist_km),
          file.path(out_dir, "task3_sources_used.csv"))

# ---- 5. Hour-by-hour downwind flags ------------------------------------------
# For each variant x hour x group: TRUE / FALSE / NA (undetermined)
flag_hours <- function(calm_ms, half_width_deg) {
  det <- !is.na(hrs$wd) & !is.na(hrs$ws) & hrs$ws >= calm_ms
  out <- hrs |> select(date, period, period_no, regime, tod, ws, wd)
  out$determinable <- det
  for (g in near_groups) {
    b <- src$bearing[src$group == g]
    dw <- vapply(hrs$wd, function(w) any(ang_diff(w, b) <= half_width_deg),
                 logical(1))
    dw[!det] <- NA
    out[[paste0("dw_", g)]] <- dw
  }
  out
}

hour_flags <- bind_rows(lapply(seq_len(nrow(variants)), function(i) {
  flag_hours(variants$calm_ms[i], variants$half_width_deg[i]) |>
    mutate(variant = variants$variant[i], .before = 1)
}))

# ---- 6. CEMS hourly emissions per source group --------------------------------
cems_dir <- file.path(tempdir(), "cems_2023_11")
dir.create(cems_dir, showWarnings = FALSE)
unzip(file.path("data", "raw", "AQX_P_187_Resource.zip"), exdir = cems_dir)
# The archive's file names are in Chinese; rename to ASCII to avoid
# locale-dependent encoding problems when reading them.
cems_files <- list.files(cems_dir, pattern = "\\.csv$", full.names = TRUE)
stopifnot(length(cems_files) == 2)
ascii_names <- file.path(cems_dir, sprintf("cems_part%d.csv", seq_along(cems_files)))
stopifnot(all(file.rename(cems_files, ascii_names)))
cems_files <- ascii_names

cems_cno <- src$cno[src$has_cems]
cems <- bind_rows(lapply(cems_files, function(f)
  read_csv(f, col_types = cols(.default = col_character()),
           locale = locale(encoding = "UTF-8")))) |>
  filter(cno %in% cems_cno, item %in% c("222", "223", "248")) |>
  transmute(cno, polno,
            date  = ymd_hm(m_time, tz = tz_local),
            item,
            value = clean_num(m_value),
            code2)

# QC: keep only code2 ending in "10"; negative values -> NA
cems <- cems |>
  mutate(value = if_else(substr(code2, 3, 4) == "10" & !is.na(value) & value >= 0,
                         value, NA_real_)) |>
  filter(date >= t_start, date <= t_end)

stack_wide <- cems |>
  select(cno, polno, date, item, value) |>
  pivot_wider(names_from = item, values_from = value, values_fn = mean) |>
  rename(any_of(c(so2_ppm = "222", nox_ppm = "223", flow_cmh = "248")))
for (v in c("so2_ppm", "nox_ppm", "flow_cmh"))
  if (!v %in% names(stack_wide)) stack_wide[[v]] <- NA_real_

stack_em <- stack_wide |>
  mutate(so2_kgh = so2_ppm * 1e-6 * flow_cmh / vm * mw["so2"] / 1000,
         nox_kgh = nox_ppm * 1e-6 * flow_cmh / vm * mw["nox"] / 1000)

# Which stacks monitor which pollutant (at least one record in the window)
monitored <- cems |>
  mutate(pol = recode(item, "222" = "so2", "223" = "nox", "248" = "flow")) |>
  distinct(cno, polno, pol)

# Complete hourly grid for every monitored stack, so missing hours appear as NA
grid_hours <- seq(t_start, t_end, by = "1 hour")
facility_hour <- function(pol) {
  st <- monitored |> filter(pol == !!pol) |> distinct(cno, polno)
  st |>
    tidyr::crossing(date = grid_hours) |>
    left_join(select(stack_em, cno, polno, date, val = all_of(paste0(pol, "_kgh"))),
              by = c("cno", "polno", "date")) |>
    group_by(cno, date) |>
    # facility-hour is NA if any monitored stack is NA in that hour
    summarise(kgh = if (anyNA(val)) NA_real_ else sum(val), .groups = "drop") |>
    mutate(pollutant = pol)
}
fac_em <- bind_rows(facility_hour("so2"), facility_hour("nox")) |>
  left_join(distinct(src, cno, group), by = "cno")

group_em <- fac_em |>
  group_by(group, pollutant, date) |>
  summarise(kgh = if (anyNA(kgh)) NA_real_ else sum(kgh),
            n_fac = n(), .groups = "drop")

write_csv(fac_em, file.path(out_dir, "task3_cems_facility_hourly_kgh.csv"))
write_csv(group_em, file.path(out_dir, "task3_cems_group_hourly_kgh.csv"))

# ---- 7. Per-period summary ----------------------------------------------------
per_period <- function(fl) {
  base <- fl |>
    group_by(variant, period, period_no, regime, tod) |>
    summarise(n_hours = n(), n_determinable = sum(determinable),
              n_undetermined = sum(!determinable), .groups = "drop")
  long <- fl |>
    pivot_longer(starts_with("dw_"), names_to = "group", values_to = "dw",
                 names_prefix = "dw_") |>
    group_by(variant, period, group) |>
    summarise(n_downwind = sum(dw, na.rm = TRUE), .groups = "drop")
  base |> left_join(long, by = c("variant", "period")) |>
    mutate(frac_downwind_of_determinable = n_downwind / n_determinable,
           frac_downwind_of_all = n_downwind / n_hours)
}
by_period <- per_period(hour_flags)

# Emission-weighted downwind fraction (CEMS groups only)
ew <- hour_flags |>
  pivot_longer(starts_with("dw_"), names_to = "group", values_to = "dw",
               names_prefix = "dw_") |>
  inner_join(group_em, by = c("group", "date"), relationship = "many-to-many") |>
  group_by(variant, period, group, pollutant) |>
  summarise(
    n_hours_emission_valid = sum(!is.na(kgh)),
    n_hours_used           = sum(!is.na(kgh) & !is.na(dw)),
    mean_emission_kgh      = mean(kgh, na.rm = TRUE),
    ew_frac_downwind       = {
      ok <- !is.na(kgh) & !is.na(dw)
      if (sum(kgh[ok]) > 0) sum(kgh[ok] * dw[ok]) / sum(kgh[ok]) else NA_real_
    },
    .groups = "drop") |>
  pivot_wider(names_from = pollutant,
              values_from = c(n_hours_emission_valid, n_hours_used,
                              mean_emission_kgh, ew_frac_downwind))

by_period <- by_period |>
  left_join(ew, by = c("variant", "period", "group")) |>
  arrange(variant, period_no, group)

# ---- 8. Far field: trajectories passing over Mailiao --------------------------
traj <- read_csv(file.path("data", "processed", "TC_gfs_HR_processed_UTC.csv"),
                 col_types = cols(.default = col_character())) |>
  transmute(arrival_utc = parse_date_time(date, orders = "mdY IMS p", tz = "UTC"),
            hour_inc = as.integer(hour.inc),
            lat = as.numeric(lat), lon = as.numeric(lon),
            height = as.numeric(height)) |>
  mutate(arrival = with_tz(arrival_utc, tz_local)) |>
  arrange(arrival, desc(hour_inc))

# Interpolate each hourly segment into traj_substeps points
interp_traj <- traj |>
  group_by(arrival) |>
  arrange(desc(hour_inc), .by_group = TRUE) |>
  mutate(lat2 = lead(lat), lon2 = lead(lon), h2 = lead(height)) |>
  filter(!is.na(lat2)) |>
  ungroup() |>
  tidyr::crossing(f = seq(0, 1, length.out = traj_substeps + 1)) |>
  mutate(lat_i = lat + f * (lat2 - lat),
         lon_i = lon + f * (lon2 - lon),
         h_i   = height + f * (h2 - height),
         d_km  = haversine_km(lat_i, lon_i, mailiao["lat"], mailiao["lon"]))

traj_pass <- interp_traj |>
  group_by(arrival) |>
  summarise(min_dist_km_low = suppressWarnings(min(d_km[h_i < traj_max_hgt_m])),
            .groups = "drop") |>
  mutate(min_dist_km_low = ifelse(is.infinite(min_dist_km_low), NA, min_dist_km_low),
         pass_10km = !is.na(min_dist_km_low) & min_dist_km_low <= traj_radius_km[1],
         pass_20km = !is.na(min_dist_km_low) & min_dist_km_low <= traj_radius_km[2])

far_period <- period_hours |>
  left_join(traj_pass, by = c("date" = "arrival")) |>
  group_by(period, period_no, regime, tod) |>
  summarise(n_traj = sum(!is.na(pass_10km)),
            n_traj_missing = sum(is.na(pass_10km)),
            n_pass_mailiao_10km = sum(pass_10km, na.rm = TRUE),
            n_pass_mailiao_20km = sum(pass_20km, na.rm = TRUE),
            min_dist_km = suppressWarnings(min(min_dist_km_low, na.rm = TRUE)),
            .groups = "drop") |>
  mutate(min_dist_km = ifelse(is.infinite(min_dist_km), NA, min_dist_km)) |>
  arrange(period_no)

# ---- 9. Aggregates by day/night and regime (main + sensitivities) -------------
agg_fun <- function(df, ...) {
  df |>
    group_by(variant, group, ...) |>
    summarise(n_periods        = n_distinct(period),
              hours_total      = sum(n_hours),
              hours_determinable = sum(n_determinable),
              hours_downwind   = sum(n_downwind),
              pct_downwind_of_determinable = 100 * hours_downwind / hours_determinable,
              mean_period_frac = mean(frac_downwind_of_determinable, na.rm = TRUE),
              ew_frac_nox_mean = mean(ew_frac_downwind_nox, na.rm = TRUE),
              ew_frac_so2_mean = mean(ew_frac_downwind_so2, na.rm = TRUE),
              .groups = "drop")
}
agg <- bind_rows(
  agg_fun(by_period) |> mutate(stratum = "All"),
  agg_fun(by_period, tod) |> rename(stratum = tod),
  agg_fun(by_period, regime) |> rename(stratum = regime)
) |> relocate(stratum, .after = group)

far_agg <- bind_rows(
  far_period |> summarise(stratum = "All", n_traj = sum(n_traj),
                          n_pass_10km = sum(n_pass_mailiao_10km),
                          n_pass_20km = sum(n_pass_mailiao_20km)),
  far_period |> group_by(stratum = tod) |>
    summarise(n_traj = sum(n_traj), n_pass_10km = sum(n_pass_mailiao_10km),
              n_pass_20km = sum(n_pass_mailiao_20km), .groups = "drop"),
  far_period |> group_by(stratum = regime) |>
    summarise(n_traj = sum(n_traj), n_pass_10km = sum(n_pass_mailiao_10km),
              n_pass_20km = sum(n_pass_mailiao_20km), .groups = "drop")
)

# ---- 10. Write tables ---------------------------------------------------------
write_csv(hour_flags, file.path(out_dir, "task3_hourly_downwind_flags.csv"))
write_csv(by_period,  file.path(out_dir, "task3_downwind_by_period_long.csv"))

# Wide, main analysis only: one row per sampling period
main_wide <- by_period |>
  filter(variant == variants$variant[1]) |>
  select(period, period_no, regime, tod, n_hours, n_determinable, n_undetermined,
         group, n_downwind, frac_downwind_of_determinable,
         ew_frac_downwind_nox, ew_frac_downwind_so2) |>
  pivot_wider(names_from = group,
              values_from = c(n_downwind, frac_downwind_of_determinable,
                              ew_frac_downwind_nox, ew_frac_downwind_so2)) |>
  left_join(select(far_period, period, n_traj, n_pass_mailiao_10km,
                   n_pass_mailiao_20km), by = "period") |>
  arrange(period_no)
write_csv(main_wide, file.path(out_dir, "task3_downwind_by_period_main.csv"))
write_csv(agg,       file.path(out_dir, "task3_summary_by_stratum.csv"))
write_csv(far_period, file.path(out_dir, "task3_farfield_mailiao_by_period.csv"))
write_csv(far_agg,   file.path(out_dir, "task3_farfield_mailiao_summary.csv"))

# ---- 11. Figure: downwind fraction per period, one row per group --------------
fig_dat <- by_period |> filter(variant == variants$variant[1])
png(file.path(out_dir, "task3_downwind_fraction_by_period.png"),
    width = 7, height = 7.5, units = "in", res = 300, pointsize = 8)
op <- par(mfrow = c(5, 1), mar = c(1.5, 4.5, 1.5, 1), oma = c(4, 0, 2, 0))
grp_title <- c(A1_harbor = "A1 Taichung Harbor (17-19 km, 289-309 deg)",
               A2_changbin = "A2 Changbin (22-23 km, 261-269 deg)",
               B_basin = "B Basin near-field (5-8 km)",
               C_north = "C North (15-37 km, 4-29 deg)")
per_cols <- ifelse(clus$tod[order(clus$period_no)] == "Day", "goldenrod2", "navy")
for (g in near_groups) {
  d <- fig_dat |> filter(group == g) |> arrange(period_no)
  bp <- barplot(d$frac_downwind_of_determinable, col = per_cols, border = NA,
                ylim = c(0, 1.12), las = 1, ylab = "Fraction of hours",
                main = grp_title[g], cex.main = 1, yaxt = "n")
  axis(2, at = seq(0, 1, 0.2), las = 1)
  # mark stagnant periods above the bars so they are never hidden
  st <- d$regime == "Stagnant"
  points(bp[st], rep(1.07, sum(st)), pch = 15, cex = 0.6, col = "grey30")
}
fp <- far_period |> arrange(period_no)
bp <- barplot(fp$n_pass_mailiao_10km / pmax(fp$n_traj, 1), col = per_cols,
              border = NA, ylim = c(0, 1.12), las = 1, ylab = "Fraction of trajectories",
              main = "Far field: back trajectories within 10 km of Mailiao (< 1000 m AGL)",
              cex.main = 1, yaxt = "n")
axis(2, at = seq(0, 1, 0.2), las = 1)
st <- fp$regime == "Stagnant"
points(bp[st], rep(1.07, sum(st)), pch = 15, cex = 0.6, col = "grey30")
axis(1, at = bp, labels = fp$period, las = 2, cex.axis = 0.8, tick = FALSE)
mtext("Sampling period", side = 1, outer = TRUE, line = 2.5)
mtext("Gold = day, navy = night; grey square = stagnant regime (C1+C2)",
      side = 3, outer = TRUE, line = 0.5)
par(op)
dev.off()

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Task 3 done. Outputs in ", normalizePath(out_dir))
