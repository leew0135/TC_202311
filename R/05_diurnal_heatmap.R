# =============================================================================
# fig_heatmapC_regime.R -- Fig C revised: station x hour, by regime, SO2 vs NOx
#   Columns: SO2 Stagnant | SO2 Ventilated | NOx Stagnant | NOx Ventilated
#   Rows: stations grouped by region (Coast -> Taichung basin -> Changhua-Yunlin
#         plain -> Inland -> Miaoli), within region ordered by distance from the
#         Taichung Harbor industrial complex (its largest stack).
#   Fill: hourly mean / station maximum (one maximum per station and pollutant,
#         shared by both regimes, so the two regimes are directly comparable).
#   Dot: hour of the row maximum; hollow when the diurnal range is small
#        (SO2 < 0.3 ppb, NOx < 3 ppb), i.e. the peak hour is not well defined.
#   Transition hours (06-07, 18-19 LT) belong to no sampling period and so have
#   no regime: shown grey.
# Run from the repository root:  Rscript R/05_diurnal_heatmap.R
# Inputs  : data/raw/EPA_data_1029_1130.csv, data/processed/cluster_gfs_eul.csv,
#           data/processed/moenv_stations_central.csv,
#           output/01_downwind/task3_sources_used.csv
# Outputs : output/05_diurnal_heatmap/
# Conventions: QC flags -> NA; "8:00" = 08:00-09:00, UTC+8; sampling window
#   2023-11-01 08:00 to 11-22 06:00; period = midpoint -5 h ... +4 h.
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(lubridate)
library(ggplot2)
library(patchwork)

out_dir <- file.path("output", "05_diurnal_heatmap")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tz_local <- "Etc/GMT-8"
t_start  <- ymd_hm("2023-11-01 08:00", tz = tz_local)
t_end    <- ymd_hm("2023-11-22 06:00", tz = tz_local)
amp_min  <- c(SO2 = 0.3, NOx = 3)      # ppb; below this the peak dot is hollow

theme_fig <- theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = "black"),
        axis.ticks = element_line(colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0))

clean_num <- function(x) {
  x <- trimws(x); ok <- grepl("^-?[0-9]*\\.?[0-9]+$", x)
  out <- rep(NA_real_, length(x)); out[ok] <- as.numeric(x[ok]); out
}
hav_km <- function(lon1, lat1, lon2, lat2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(sqrt(a))
}

# ---- Data ---------------------------------------------------------------------
aq <- read_csv(file.path("data", "raw", "EPA_data_1029_1130.csv"),
               locale = locale(encoding = "CP950"),
               col_types = cols(.default = col_character())) |>
  transmute(station, date = mdy_hm(time, tz = tz_local),
            SO2 = clean_num(SO2), NOx = clean_num(NOx)) |>
  filter(date >= t_start, date <= t_end) |>
  mutate(hour = hour(date))

clus <- read_csv(file.path("data", "processed", "cluster_gfs_eul.csv"),
                 col_types = cols(.default = col_character())) |>
  transmute(mid = mdy_hm(time_txt_avg, tz = tz_local),
            regime = if_else(cluster_gfs4_eul %in% c("C1", "C2"), "Stagnant", "Ventilated"))
stopifnot(nrow(clus) == 42, !anyNA(clus$mid))
ph <- clus[rep(seq_len(nrow(clus)), each = 10), ]
ph$date <- ph$mid + hours(rep(-5:4, times = nrow(clus)))
ph <- distinct(select(ph, date, regime))
stopifnot(nrow(ph) == 420)

# Distance of each station from the harbor complex (its largest stack)
harbor_ref <- read_csv(file.path("output", "01_downwind", "task3_sources_used.csv"),
                 col_types = cols(cno = col_character(), .default = col_guess())) |>
  filter(cno == "L0200473")
stopifnot(nrow(harbor_ref) == 1)
st_region <- tibble::tribble(
  ~station,    ~region,
  "Toufen",    "Miaoli",  "Miaoli", "Miaoli",  "Sanyi", "Miaoli",
  "Shalu",     "Coast",   "Xianxi", "Coast",   "Dacheng", "Coast",
  "Mailiao",   "Coast",   "Taixi",  "Coast",   "Lunbei", "Coast", "Erlin", "Coast",
  "Fengyuan",  "Taichung basin", "Xitun", "Taichung basin",
  "Chungming", "Taichung basin", "Dali",  "Taichung basin",
  "Changhua",  "Changhua-Yunlin plain", "Douliu", "Changhua-Yunlin plain",
  "Nantou",    "Inland", "Zhushan", "Inland", "Puli", "Inland"
)
region_levels <- c("Coast", "Taichung basin", "Changhua-Yunlin plain", "Inland", "Miaoli (north)")
stations <- read_csv(file.path("data", "processed", "moenv_stations_central.csv"), show_col_types = FALSE) |>
  select(station, lat, lon) |>
  inner_join(st_region, by = "station") |>
  mutate(dist_km = hav_km(harbor_ref$lon, harbor_ref$lat, lon, lat),
         region = factor(if_else(region == "Miaoli", "Miaoli (north)", region),
                         levels = region_levels)) |>
  arrange(region, dist_km) |>
  mutate(st_label = sprintf("%s (%.0f km)", station, dist_km))
stopifnot(nrow(stations) == 19, setequal(stations$station, unique(aq$station)))
write_csv(select(stations, station, region, dist_km), file.path(out_dir, "station_distance_from_harbor.csv"))

# ---- Hourly means by station x pollutant x regime ---------------------------------
panel_levels <- c("SO2 | Stagnant", "SO2 | Ventilated", "NOx | Stagnant", "NOx | Ventilated")
d <- aq |>
  inner_join(ph, by = "date") |>                    # sampling hours only (420 h)
  pivot_longer(c(SO2, NOx), names_to = "pollutant", values_to = "conc") |>
  group_by(station, pollutant, regime, hour) |>
  summarise(mean = mean(conc, na.rm = TRUE), n = sum(!is.na(conc)), .groups = "drop") |>
  mutate(mean = if_else(n == 0, NA_real_, mean)) |>
  tidyr::complete(station, pollutant, regime, hour = 0:23) |>   # transition hours -> NA
  group_by(station, pollutant) |>
  mutate(scaled = 100 * mean / max(mean, na.rm = TRUE)) |>      # shared by both regimes
  ungroup() |>
  left_join(select(stations, station, region, st_label), by = "station") |>
  mutate(panel = factor(paste(pollutant, regime, sep = " | "), levels = panel_levels),
         st_label = factor(st_label, levels = rev(stations$st_label)))
write_csv(d, file.path(out_dir, "heatC_hourly_means_by_regime.csv"))

peaks <- d |>
  filter(!is.na(mean)) |>
  group_by(station, st_label, region, pollutant, regime, panel) |>
  summarise(peak_hour = hour[which.max(mean)], amp = max(mean) - min(mean),
            avg = mean(mean), n_min = min(n), .groups = "drop") |>
  mutate(clear = amp >= amp_min[pollutant])
write_csv(select(peaks, -st_label), file.path(out_dir, "heatC_peak_hours.csv"))

# ---- Figure --------------------------------------------------------------------------
main <- ggplot(d, aes(hour, st_label, fill = scaled)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_point(data = filter(peaks, clear), aes(peak_hour, st_label), inherit.aes = FALSE,
             shape = 21, size = 1.3, stroke = 0.45, colour = "black", fill = "white") +
  geom_point(data = filter(peaks, !clear), aes(peak_hour, st_label), inherit.aes = FALSE,
             shape = 21, size = 1.3, stroke = 0.45, colour = "black", fill = "grey55") +
  geom_text(data = peaks, aes(x = 24.1, y = st_label, label = sprintf("%.1f", avg)),
            inherit.aes = FALSE, hjust = 0, size = 1.9) +
  facet_grid(region ~ panel, scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 100),
                       na.value = "grey88", name = "% of station maximum") +
  scale_x_continuous(breaks = seq(0, 21, 6), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-0.5, 23.5), clip = "off") +
  labs(x = "Hour of day (LT)", y = NULL,
       caption = paste0(
         "Fill: hourly mean / station maximum (one maximum per station and pollutant,\n",
         "shared by both regimes). Grey cells: transition hours (06-07, 18-19 LT), not part of\n",
         "any sampling period. White dot: hour of the row maximum; grey dot: weak diurnal\n",
         "cycle (range < ", amp_min["SO2"], " ppb SO2 or < ", amp_min["NOx"], " ppb NOx). ",
         "Numbers at right: mean (ppb).\nRegions ordered coast to inland; within a region, by ",
         "distance from the Taichung\nHarbor industrial complex (km in brackets). 1-22 Nov 2023.")) +
  theme_fig +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1, size = 7),
        strip.text.x = element_text(hjust = 0.5, size = 7.5),
        axis.text.y = element_text(size = 6.5),
        axis.text.x = element_text(size = 6.5),
        panel.spacing.x = unit(6.5, "mm"),
        panel.spacing.y = unit(1.2, "mm"),
        plot.margin = margin(5, 18, 5, 2),
        plot.caption = element_text(size = 6, colour = "grey30", hjust = 0),
        legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"),
        legend.key.width = unit(10, "mm"), legend.key.height = unit(2.5, "mm"),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 7))

# Arrow spans the Coast ... Inland rows (Miaoli, to the north, is not on this path).
# y in [0, 1] = full figure height; arrow_top / arrow_bot tuned by eye to the panels.
arrow_top <- 1.02; arrow_bot <- 0.15
arrow_panel <- ggplot() +
  annotate("segment", x = 0, xend = 0, y = arrow_top, yend = arrow_bot,
           arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.5) +
  annotate("text", x = -0.6, y = (arrow_top + arrow_bot) / 2, angle = 90, size = 2.4,
           label = "Coast to inland (away from Taichung Harbor)") +
  coord_cartesian(xlim = c(-1, 0.4), ylim = c(-0.02, 1.02), expand = FALSE, clip = "off") +
  theme_void()

fig <- arrow_panel + main + plot_layout(widths = c(0.035, 1))
ggsave(file.path(out_dir, "FigC_station_hour_by_regime_SO2_NOx.png"), fig,
       width = 7.2, height = 5.6, dpi = 600)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Fig C (by regime) done. Outputs in ", normalizePath(out_dir))
