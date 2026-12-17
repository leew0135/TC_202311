# =============================================================================
# fig_map_downwind_so2.R -- link "how often downwind" to "how polluted"
#   Analysis A (site): Xitun SO2 (and NOx) in hours the sampling site was
#     downwind vs not downwind of each source group (Task 3 main flags), within
#     each regime (Stagnant / Ventilated), matched on time of day (Day / Night).
#   Analysis B (stations): same comparison at every MOENV station, using the
#     station's OWN wind and the bearing station -> source.
#   Figures: 4 rows (A1, A2, B, C) x 2 columns (Stagnant, Ventilated).
#   This is a conditional comparison of observations, NOT a dispersion model.
# Run from the repository root:  Rscript R/03_downwind_concentration.R
# Packages: dplyr, readr, tidyr, ggplot2, sf, lubridate (required);
#           maptiles + tidyterra (optional basemap, reuses cache/maptiles)
# Inputs  : data/raw/EPA_data_1029_1130.csv, data/processed/moenv_stations_central.csv,
#           output/01_downwind/task3_hourly_downwind_flags.csv,
#           output/01_downwind/task3_sources_used.csv,
#           output/01_downwind/task3_summary_by_stratum.csv,
#           output/01_downwind/task3_cems_facility_hourly_kgh.csv
# Outputs : output/03_downwind_concentration/
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(sf)
library(lubridate)

# map_v6: wedge alpha 0.45; one panel per group (4 x 2, Stagnant / Ventilated);
#         downwind-vs-not SO2 comparison (A: site, B: all stations)
out_dir <- file.path("output", "03_downwind_concentration")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261125)

tz_local <- "Etc/GMT-8"
t3_dir   <- file.path("output", "01_downwind")
site     <- c(lon = 120 + 38/60 + 54/3600, lat = 24 + 9/60 + 34/3600)
half_w   <- 22.5     # same as Task 3 main analysis
calm_ws  <- 0.5      # m/s; calm hours = undetermined (excluded)
n_min    <- 5        # fewer downwind hours than this: reported, not tested
n_boot   <- 2000     # period-block bootstrap (Analysis A)
n_perm   <- 2000     # permutation test, labels shuffled within time of day
wedge_alpha <- 0.45

groups  <- c("A1_harbor", "A2_changbin", "B_basin", "C_north")
grp_lab <- c(A1_harbor = "A1 Harbor", A2_changbin = "A2 Changbin",
             B_basin = "B Basin", C_north = "C North")
grp_col <- c(A1_harbor = "#1B1B1B", A2_changbin = "#6A6A6A",
             B_basin = "#2C7FB8", C_north = "#7B3294")
reg_lab <- c(Stagnant = "Stagnant (C1, C2)", Ventilated = "Ventilated (C3, C4)")

theme_map <- theme_bw(base_size = 8) +
  theme(panel.grid = element_line(colour = "grey85", linewidth = 0.2),
        axis.text = element_text(colour = "black", size = 6),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8.5, hjust = 0),
        strip.text.y = element_text(angle = -90, hjust = 0.5),
        legend.key.size = unit(3.5, "mm"),
        legend.text = element_text(size = 6.5),
        legend.title = element_text(size = 7),
        legend.position = "bottom",
        plot.caption = element_text(size = 6, colour = "grey30", hjust = 0))

clean_num <- function(x) {
  x <- trimws(x); ok <- grepl("^-?[0-9]*\\.?[0-9]+$", x)
  out <- rep(NA_real_, length(x)); out[ok] <- as.numeric(x[ok]); out
}
bearing_deg <- function(lon1, lat1, lon2, lat2) {
  r <- pi / 180
  y <- sin((lon2 - lon1) * r) * cos(lat2 * r)
  x <- cos(lat1 * r) * sin(lat2 * r) - sin(lat1 * r) * cos(lat2 * r) * cos((lon2 - lon1) * r)
  (atan2(y, x) / r) %% 360
}
ang_diff <- function(a, b) abs(((a - b + 180) %% 360) - 180)
dest <- function(lon0, lat0, brg, d_km) {
  R <- 6371; r <- pi / 180
  la1 <- lat0 * r; lo1 <- lon0 * r; th <- brg * r; dd <- d_km / R
  la2 <- asin(sin(la1) * cos(dd) + cos(la1) * sin(dd) * cos(th))
  lo2 <- lo1 + atan2(sin(th) * sin(dd) * cos(la1), cos(dd) - sin(la1) * sin(la2))
  cbind(lon = lo2 / r, lat = la2 / r)
}
wedge <- function(b, half, d_km) {
  arc <- dest(site["lon"], site["lat"], seq(b - half, b + half, length.out = 30), d_km)
  st_polygon(list(rbind(site, arc, site)))
}

# ---- Data ---------------------------------------------------------------------
flags <- read_csv(file.path(t3_dir, "task3_hourly_downwind_flags.csv"),
                  show_col_types = FALSE) |>
  filter(variant == "main_calm0.5_hw22.5") |>
  mutate(date = with_tz(date, tz_local))   # stored in UTC; convert to LT label
stopifnot(nrow(flags) == 420)
period_info <- distinct(flags, period, regime)

src  <- read_csv(file.path(t3_dir, "task3_sources_used.csv"),
                 col_types = cols(cno = col_character(), .default = col_guess()))
summ <- read_csv(file.path(t3_dir, "task3_summary_by_stratum.csv"), show_col_types = FALSE) |>
  filter(variant == "main_calm0.5_hw22.5", stratum %in% names(reg_lab)) |>
  select(group, regime = stratum, pct = pct_downwind_of_determinable)
fac_em <- read_csv(file.path(t3_dir, "task3_cems_facility_hourly_kgh.csv"),
                   col_types = cols(cno = col_character(), .default = col_guess())) |>
  filter(pollutant == "nox") |>
  group_by(cno) |> summarise(nox_kgh = mean(kgh, na.rm = TRUE), .groups = "drop")
pts <- src |> left_join(fac_em, by = "cno")

epa <- read_csv(file.path("data", "raw", "EPA_data_1029_1130.csv"),
                locale = locale(encoding = "CP950"),
                col_types = cols(.default = col_character())) |>
  transmute(station,
            date = as.POSIXct(time, format = "%m/%d/%Y %H:%M", tz = tz_local),
            so2 = clean_num(SO2), nox = clean_num(NOx),
            ws = clean_num(WIND_SPEED), wd = clean_num(WIND_DIREC))
stations <- read_csv(file.path("data", "processed", "moenv_stations_central.csv"), show_col_types = FALSE)

# ---- Comparison helpers -----------------------------------------------------------
# Delta = time-of-day-matched difference of medians (downwind - not downwind):
# computed within Day and within Night, then averaged with weights = downwind hours.
# This removes the day/night contrast (A1 downwind hours are almost all daytime).
delta_matched <- function(y, dw, tod) {
  out <- 0; w <- 0
  for (t in unique(tod)) {
    i <- tod == t
    if (sum(dw[i]) == 0 || sum(!dw[i]) == 0) next
    out <- out + sum(dw[i]) * (median(y[i & dw]) - median(y[i & !dw]))
    w <- w + sum(dw[i])
  }
  if (w == 0) NA_real_ else out / w
}
perm_p <- function(y, dw, tod, n) {
  d0 <- delta_matched(y, dw, tod)
  if (is.na(d0)) return(NA_real_)
  dp <- replicate(n, {
    dws <- dw
    for (t in unique(tod)) { i <- which(tod == t); dws[i] <- sample(dw[i]) }
    delta_matched(y, dws, tod)
  })
  (sum(abs(dp) >= abs(d0), na.rm = TRUE) + 1) / (sum(!is.na(dp)) + 1)
}
boot_ci <- function(d, n) {   # resample sampling periods (blocks of 10 h)
  per <- unique(d$period)
  b <- replicate(n, {
    s <- sample(per, length(per), replace = TRUE)
    db <- bind_rows(lapply(s, function(p) d[d$period == p, ]))
    delta_matched(db$y, db$dw, db$tod)
  })
  unname(quantile(b, c(0.025, 0.975), na.rm = TRUE))
}
compare <- function(d, do_boot = FALSE) {
  d <- filter(d, !is.na(y), !is.na(dw))
  n_dw <- sum(d$dw); n_nd <- sum(!d$dw)
  res <- tibble(n_dw = n_dw, n_nd = n_nd,
                med_dw = if (n_dw > 0) median(d$y[d$dw]) else NA_real_,
                med_nd = if (n_nd > 0) median(d$y[!d$dw]) else NA_real_,
                delta_unmatched = med_dw - med_nd,
                delta = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, p_perm = NA_real_,
                tested = n_dw >= n_min && n_nd >= n_min)
  if (res$tested) {
    res$delta  <- delta_matched(d$y, d$dw, d$tod)
    res$p_perm <- perm_p(d$y, d$dw, d$tod, n_perm)
    if (do_boot) { ci <- boot_ci(d, n_boot); res$ci_lo <- ci[1]; res$ci_hi <- ci[2] }
  }
  res
}

# ---- Analysis A: sampling site (Task 3 flags, Xitun wind) + Xitun concentrations ----
xitun <- filter(epa, station == "Xitun") |> select(date, so2, nox)
site_h <- flags |>
  filter(determinable) |>
  select(date, period, regime, tod, all_of(paste0("dw_", groups))) |>
  left_join(xitun, by = "date")
stopifnot(sum(is.na(site_h$so2)) < 20)   # join check (LT labels must match)

gridA <- tidyr::crossing(group = groups, regime = names(reg_lab), pollutant = c("so2", "nox"))
resA <- bind_rows(lapply(seq_len(nrow(gridA)), function(i) {
  g <- gridA$group[i]; rg <- gridA$regime[i]; pol <- gridA$pollutant[i]
  d <- site_h[site_h$regime == rg, ]
  d <- tibble(period = d$period, tod = d$tod, y = d[[pol]], dw = d[[paste0("dw_", g)]])
  bind_cols(gridA[i, ], compare(d, do_boot = TRUE))
})) |>
  left_join(summ, by = c("group", "regime"))
write_csv(resA, file.path(out_dir, "A_site_downwind_vs_not.csv"))

# ---- Analysis B: every station, own wind, bearing station -> source --------------
st_hours <- epa |>
  semi_join(select(flags, date), by = "date") |>        # the 420 sampling hours
  left_join(select(flags, date, period, tod), by = "date") |>
  left_join(period_info, by = "period") |>
  filter(!is.na(ws), !is.na(wd), ws >= calm_ws)          # calm / missing wind excluded
st_brg <- tidyr::crossing(select(stations, station, s_lon = lon, s_lat = lat),
                          select(src, group, source_id, lon, lat)) |>
  mutate(brg = bearing_deg(s_lon, s_lat, lon, lat))
dwB <- st_hours |>
  select(station, date, wd) |>
  inner_join(select(st_brg, station, group, brg), by = "station",
             relationship = "many-to-many") |>
  group_by(station, date, group) |>
  summarise(dw = any(ang_diff(wd, brg) <= half_w), .groups = "drop")
st_hours_dw <- st_hours |> inner_join(dwB, by = c("station", "date"),
                                      relationship = "one-to-many")

resB <- st_hours_dw |>
  group_by(station, group, regime) |>
  group_modify(~ compare(transmute(.x, period, tod, y = so2, dw = dw))) |>
  ungroup() |>
  mutate(p_bh = NA_real_)
resB$p_bh[resB$tested] <- p.adjust(resB$p_perm[resB$tested], method = "BH")
resB <- resB |> left_join(select(stations, station, lon, lat), by = "station")
write_csv(resB, file.path(out_dir, "B_station_SO2_downwind_vs_not.csv"))

# ---- Map geometry ---------------------------------------------------------------
r_wedge <- ceiling(max(src$dist_km)) + 1
wedge_geom <- lapply(split(src, src$group), function(d)
  st_union(st_sfc(lapply(d$bearing, wedge, half = half_w, d_km = r_wedge), crs = 4326)))
wedges <- st_sf(group = names(wedge_geom), geometry = do.call(c, wedge_geom), crs = 4326) |>
  tidyr::crossing(regime = names(reg_lab)) |>
  left_join(summ, by = c("group", "regime")) |>
  st_as_sf(crs = 4326)
facetise <- function(d) d |>
  mutate(group_f = factor(grp_lab[group], levels = grp_lab),
         regime_f = factor(reg_lab[regime], levels = reg_lab))
wedges <- facetise(wedges)
pts_f <- tidyr::crossing(pts, regime = names(reg_lab)) |> facetise()

bbox <- c(xmin = 120.15, xmax = 120.95, ymin = 23.68, ymax = 24.55)
map_coord <- list(
  coord_sf(xlim = bbox[c("xmin", "xmax")], ylim = bbox[c("ymin", "ymax")],
           expand = FALSE, crs = 4326),
  scale_x_continuous(breaks = seq(120.2, 120.8, 0.3)),
  scale_y_continuous(breaks = seq(23.7, 24.5, 0.2)))
sb_lat <- bbox["ymax"] - 0.05; sb_lon0 <- bbox["xmin"] + 0.04   # top-left: clear of stations
sb_lon1 <- dest(sb_lon0, sb_lat, 90, 10)[1]
scale_bar <- list(
  annotate("segment", x = sb_lon0, xend = sb_lon1, y = sb_lat, yend = sb_lat, linewidth = 0.7),
  annotate("text", x = (sb_lon0 + sb_lon1) / 2, y = sb_lat + 0.025, label = "10 km", size = 2))
site_layer <- annotate("point", x = site["lon"], y = site["lat"], shape = 24, size = 2.2,
                       fill = "gold", colour = "black")
source_layer <- list(
  geom_point(data = filter(pts_f, has_cems), aes(lon, lat, size = nox_kgh),
             shape = 21, fill = "white", colour = "black", stroke = 0.5),
  geom_point(data = filter(pts_f, !has_cems), aes(lon, lat), shape = 2, size = 1.4,
             colour = "black", stroke = 0.5),
  scale_size_area(max_size = 5, breaks = c(10, 100, 300, 600), name = "CEMS NOx (kg/h)"))

# ---- Basemap (same provider order and cache as fig_map_sources.R) ----------------
basemap_layer <- NULL
basemap_note  <- "No basemap (maptiles/tidyterra not installed or offline)"
if (requireNamespace("maptiles", quietly = TRUE) &&
    requireNamespace("tidyterra", quietly = TRUE)) {
  bb_sf <- st_as_sfc(st_bbox(bbox, crs = st_crs(4326)))
  tile_cache <- file.path("cache", "maptiles")
  dir.create(tile_cache, recursive = TRUE, showWarnings = FALSE)
  for (prov in c(rep("Esri.WorldShadedRelief", 3), "CartoDB.PositronNoLabels",
                 "OpenStreetMap", "OpenTopoMap")) {
    tiles <- tryCatch(
      maptiles::get_tiles(bb_sf, provider = prov, zoom = 10, crop = TRUE, cachedir = tile_cache),
      error = function(e) { message("Basemap '", prov, "' not available: ",
                                    conditionMessage(e)); NULL })
    if (!is.null(tiles)) {
      basemap_layer <- tidyterra::geom_spatraster_rgb(data = tiles, alpha = 0.9)
      basemap_note  <- paste0("Basemap: ", prov, " (via maptiles)")
      break
    }
  }
}

# ---- Figure A: wedges + site-level SO2 comparison -------------------------------
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
labA <- resA |>
  filter(pollutant == "so2") |>
  mutate(label = ifelse(
    tested,
    sprintf("Downwind %.0f%% of hours (n = %d)\nSO2 median %.1f vs %.1f ppb\nDelta %+.1f ppb [%+.1f, %+.1f], %s",
            pct, n_dw, med_dw, med_nd, delta, ci_lo, ci_hi, fmt_p(p_perm)),
    sprintf("Downwind %.0f%% of hours (n = %d)\nToo few downwind hours to test", pct, n_dw)),
    lon = bbox["xmax"] - 0.015, lat = bbox["ymin"] + 0.015) |>
  facetise()
lab_border <- if (packageVersion("ggplot2") >= "3.5.0") list(linewidth = 0.15) else
  list(label.size = 0.15)

pA <- ggplot() + basemap_layer +
  geom_sf(data = wedges, aes(fill = pct), colour = NA, alpha = wedge_alpha) +
  geom_sf(data = wedges, colour = "grey20", fill = NA, linewidth = 0.3) +
  scale_fill_gradient(low = "#FFF5EB", high = "#D94801", limits = c(0, 100),
                      name = "Hours downwind of group (%)") +
  source_layer + site_layer + scale_bar +
  do.call(geom_label, c(list(data = labA, mapping = aes(lon, lat, label = label),
                             hjust = 1, vjust = 0, size = 1.85, lineheight = 0.9,
                             label.padding = unit(0.7, "mm"), fill = alpha("white", 0.85)),
                        lab_border)) +
  facet_grid(group_f ~ regime_f) + map_coord +
  labs(x = NULL, y = NULL, caption = paste0(
    "Wedges: directions within +/-22.5 deg of each source of the group (radius ", r_wedge,
    " km for all;\nsize carries no information); colour = % of non-calm hours the sampling ",
    "site (gold triangle)\nwas downwind. Text: Xitun SO2 median, downwind vs not; Delta = ",
    "time-of-day-matched\ndifference, 95% CI from period-block bootstrap, p from permutation ",
    "within day/night.\nCalm (< 0.5 m/s) excluded. ", basemap_note)) +
  theme_map
ggsave(file.path(out_dir, "FigMap_A_wedges_SO2_by_group_regime.png"), pA,
       width = 6.6, height = 12.5, dpi = 600)

# ---- Figure B: station-level SO2 enhancement -------------------------------------
resB_f <- resB |> facetise() |>
  mutate(sig = tested & !is.na(p_bh) & p_bh < 0.05)
lim <- max(abs(resB$delta), na.rm = TRUE); lim <- ceiling(lim * 2) / 2
st_lab <- tidyr::crossing(select(stations, station, lon, lat), group = groups,
                          regime = names(reg_lab)) |> facetise() |>
  mutate(hj = 0, nx = 0.012, ny = 0,                       # default: right of symbol
         hj = if_else(station %in% c("Xitun", "Shalu"), 1, hj),
         nx = if_else(station %in% c("Xitun", "Shalu"), -0.012, nx),
         ny = if_else(station == "Xitun", 0.014, ny),
         hj = if_else(station == "Chungming", 0.5, hj),
         nx = if_else(station == "Chungming", 0, nx),
         ny = if_else(station == "Chungming", -0.02, ny))

pB <- ggplot() + basemap_layer +
  geom_sf(data = wedges, fill = "grey60", colour = NA, alpha = 0.18) +
  source_layer + site_layer + scale_bar +
  geom_point(data = filter(resB_f, !tested), aes(lon, lat), shape = 22, size = 2.2,
             fill = "white", colour = "grey40", stroke = 0.3) +
  geom_point(data = filter(resB_f, tested), aes(lon, lat, fill = delta), shape = 22,
             size = 2.6, colour = "grey30", stroke = 0.3) +
  geom_point(data = filter(resB_f, sig), aes(lon, lat), shape = 22, size = 2.6,
             fill = NA, colour = "black", stroke = 0.9) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-lim, lim), breaks = seq(-lim, lim, 0.5),
                       name = "SO2 Delta, downwind - not (ppb)") +
  guides(fill = guide_colourbar(barwidth = unit(35, "mm"))) +
  geom_text(data = st_lab, aes(lon + nx, lat + ny, label = station, hjust = hj), size = 1.5) +
  facet_grid(group_f ~ regime_f) + map_coord +
  labs(x = NULL, y = NULL, caption = paste0(
    "Squares: MOENV stations; each uses its own wind and its own bearing to each source\n",
    "(+/-22.5 deg; calm < 0.5 m/s excluded). Fill = time-of-day-matched difference of SO2\n",
    "medians, downwind minus not. White = fewer than ", n_min, " downwind hours (not tested).\n",
    "Thick outline: permutation p < 0.05 after Benjamini-Hochberg correction.\n",
    "Grey wedges: sampling-site sectors, for reference. ", basemap_note)) +
  theme_map + theme(legend.box = "vertical")
ggsave(file.path(out_dir, "FigMap_B_station_SO2_delta_by_group_regime.png"), pB,
       width = 6.6, height = 12.5, dpi = 600)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done (", basemap_note, "). Outputs in ", normalizePath(out_dir))
