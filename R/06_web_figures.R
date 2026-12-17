# =============================================================================
# 06_web_figures.R -- the three summary figures in figures/ (PNG 1800 px + SVG)
#   F1 taichung_F1_downwind        location map + how often the site was downwind
#   F2 taichung_F2_timeseries      upwind CEMS index vs Xitun SO2 and NOx
#   F3 taichung_F3_diurnal_heatmap daily cycle at 19 stations, coast to inland
#   Source groups are shown by region only; individual facilities are unlabelled.
#   Colours: Okabe-Ito (colour-blind safe).
# Run from the repository root:  Rscript R/06_web_figures.R
# Needs the outputs of 01, 02, 04 and 05 in output/.
# Packages: dplyr, readr, tidyr, ggplot2, patchwork, sf, svglite, ragg (required);
#           maptiles + terra (optional shaded-relief basemap for F1; tiles are
#           cached in cache/maptiles, internet needed only on the first run)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork); library(sf)
})

out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)
font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"
pt <- function(x) x / ggplot2::.pt               # text size in points -> ggplot mm

save_fig <- function(p, name, w, h) {             # 7.2 in wide at 250 dpi = 1800 px
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 250,
         device = ragg::agg_png, bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".svg")), p, width = w, height = h,
         device = svglite::svglite, bg = "white")
}

site <- c(lat = 24 + 9/60 + 34/3600, lon = 120 + 38/60 + 54/3600)   # sampling site
grp_name <- c(A1_harbor = "Taichung Harbor industrial complex", A2_changbin = "Changbin Industrial Zone",
              B_basin = "Taichung Basin (near-field)", C_north = "Northern sources")
grp_col  <- c(A1_harbor = "#D55E00", A2_changbin = "#E69F00", B_basin = "#009E73", C_north = "#0072B2")
grp_text <- c(A1_harbor = "#A64A00", A2_changbin = "#7A5400", B_basin = "#00704F", C_north = "#005A8C")
hw <- 22.5                                          # sector half-width (deg), main analysis

theme_web <- theme_minimal(base_size = 9, base_family = font) +
  theme(plot.title = element_text(size = 10, hjust = 0), plot.title.position = "plot",
        plot.subtitle = element_text(size = 8, colour = "#6B6B6B"),
        plot.caption = element_text(size = 7, colour = "#6B6B6B", hjust = 0), plot.caption.position = "plot",
        panel.grid = element_blank())

# ---- inputs ------------------------------------------------------------------
src   <- read_csv(file.path("output", "01_downwind", "task3_sources_used.csv"), show_col_types = FALSE)
strat <- read_csv(file.path("output", "01_downwind", "task3_summary_by_stratum.csv"), show_col_types = FALSE) |>
  filter(variant == "main_calm0.5_hw22.5", stratum %in% c("Day", "Night")) |>
  select(group, stratum, pct = pct_downwind_of_determinable) |>
  pivot_wider(names_from = stratum, values_from = pct)
stations <- read_csv(file.path("data", "processed", "moenv_stations_central.csv"), show_col_types = FALSE)

# =============================================================================
# F1: map
# =============================================================================
dest_pt <- function(lat, lon, brg, d_km) {          # point at distance d along bearing (sphere)
  d <- d_km / 6371; b <- brg * pi / 180; la <- lat * pi / 180; lo <- lon * pi / 180
  la2 <- asin(sin(la) * cos(d) + cos(la) * sin(d) * cos(b))
  lo2 <- lo + atan2(sin(b) * sin(d) * cos(la), cos(d) - sin(la) * sin(la2))
  cbind(lon = lo2 * 180 / pi, lat = la2 * 180 / pi)
}
to3857 <- function(lon, lat) st_coordinates(st_transform(st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326), 3857))

wedges <- bind_rows(lapply(names(grp_name), function(g) {
  s <- filter(src, group == g); lo <- s$bearing - hw; hi <- s$bearing + hw
  if (g == "C_north") lo <- ifelse(lo > 180, lo - 360, lo)
  arc <- dest_pt(site[["lat"]], site[["lon"]], seq(min(lo), max(hi), length.out = 80), max(s$dist_km))
  xy <- to3857(c(site[["lon"]], arc[, "lon"], site[["lon"]]), c(site[["lat"]], arc[, "lat"], site[["lat"]]))
  data.frame(group = g, x = xy[, 1], y = xy[, 2])
}))
src_xy <- cbind(src, to3857(src$lon, src$lat))
stn_xy <- cbind(stations, to3857(stations$lon, stations$lat))
site_xy <- to3857(site[["lon"]], site[["lat"]])
k <- 1 / cos(site[["lat"]] * pi / 180)               # Web Mercator scale factor at the site
P <- function(dx_km, dy_km) c(site_xy[1] + dx_km * 1000 * k, site_xy[2] + dy_km * 1000 * k)

region_bb <- to3857(c(120.12, 121.03), c(23.64, 24.76))
zoom_lo <- P(-28, -13); zoom_hi <- P(30, 42)

# Basemap (optional): Esri World Shaded Relief, zoom 10, lightened
basemap <- NULL; basemap_note <- "No basemap (maptiles not available or offline)."
if (requireNamespace("maptiles", quietly = TRUE) && requireNamespace("terra", quietly = TRUE)) {
  bb <- st_bbox(c(xmin = 120.12, ymin = 23.64, xmax = 121.03, ymax = 24.76), crs = st_crs(4326))
  r <- try(maptiles::get_tiles(st_as_sfc(bb), provider = "Esri.WorldShadedRelief", zoom = 10, project = FALSE,
                               cachedir = file.path("cache", "maptiles"), crop = FALSE), silent = TRUE)
  if (!inherits(r, "try-error")) {
    d <- terra::as.data.frame(r, xy = TRUE); names(d)[3:5] <- c("r", "g", "b")
    basemap <- mutate(d, fill = rgb(0.55 * r / 255 + 0.45, 0.55 * g / 255 + 0.45, 0.55 * b / 255 + 0.45))
    basemap_note <- "Basemap: Esri World Shaded Relief."
  }
}
base_layer <- function() if (!is.null(basemap)) geom_raster(data = basemap, aes(x, y, fill = fill), interpolate = TRUE) else NULL
map_theme <- theme_web + theme(axis.title = element_blank(), axis.text = element_blank(),
                               panel.border = element_rect(fill = NA, colour = "#999999", linewidth = 0.3),
                               plot.title = element_text(size = 9))

skip_left <- c("Xitun", "Chungming")
lab_left  <- filter(stn_xy, !station %in% skip_left) |>
  mutate(hj = if_else(station %in% c("Shalu", "Mailiao"), 1, 0), nx = if_else(hj == 1, -1200, 1200))
pL <- ggplot() + base_layer() + scale_fill_identity() +
  geom_point(data = stn_xy, aes(X, Y), shape = 22, size = 1.5, fill = "white", colour = "#222222", stroke = 0.4) +
  geom_text(data = lab_left, aes(X + nx, Y, label = station, hjust = hj), size = pt(7), family = font) +
  annotate("point", x = site_xy[1], y = site_xy[2], shape = 24, size = 2.6, fill = "black", colour = "white") +
  annotate("rect", xmin = zoom_lo[1], xmax = zoom_hi[1], ymin = zoom_lo[2], ymax = zoom_hi[2],
           fill = NA, colour = "black", linewidth = 0.4) +
  annotate("text", x = to3857(120.2, 24.45)[1], y = to3857(120.2, 24.45)[2], label = "Taiwan\nStrait",
           size = pt(8), colour = "#4A6F8A", fontface = "italic", family = font) +
  coord_fixed(xlim = region_bb[, 1], ylim = region_bb[, 2], expand = FALSE) +
  labs(title = "Central Taiwan: 19 monitoring stations") + map_theme

lab_pos <- list(A1_harbor = P(-27, 24), A2_changbin = P(-27, -9.5), B_basin = P(-6, -11), C_north = P(9, 39))
grp_lab <- bind_rows(lapply(names(lab_pos), function(g) data.frame(
  group = g, x = lab_pos[[g]][1], y = lab_pos[[g]][2],
  label = sprintf("%s\nday %.1f%%  \u00b7  night %.1f%%",
                  if (g %in% c("A1_harbor", "A2_changbin")) sub(" (I|i)", "\n\\1", grp_name[[g]]) else grp_name[[g]],
                  strat$Day[strat$group == g], strat$Night[strat$group == g]))))
zoom_stn <- filter(stn_xy, station %in% c("Shalu", "Xianxi", "Dali", "Fengyuan", "Sanyi"))
xitun <- filter(stn_xy, station == "Xitun"); xt_lab <- P(2.5, 6); st_lab <- P(9, -7); sb <- P(17, -11)
pR <- ggplot() + base_layer() + scale_fill_identity() +
  geom_polygon(data = wedges, aes(x, y, group = group, colour = group), fill = NA, linewidth = 0.6) +
  geom_polygon(data = wedges, aes(x, y, group = group), fill = grp_col[wedges$group], alpha = 0.3) +
  geom_point(data = filter(stn_xy, station %in% c(zoom_stn$station, "Xitun", "Chungming", "Changhua")), aes(X, Y),
             shape = 22, size = 1.4, fill = "white", colour = "#222222", stroke = 0.4) +
  geom_text(data = zoom_stn, aes(X + 1000, Y, label = station), hjust = 0, size = pt(7), family = font) +
  geom_point(data = src_xy, aes(X, Y), shape = 21, size = 1.8, fill = grp_col[src_xy$group], colour = "white", stroke = 0.4) +
  annotate("segment", x = xitun$X, y = xitun$Y + 300, xend = xt_lab[1], yend = xt_lab[2], linewidth = 0.25, colour = "#333333") +
  annotate("label", x = xt_lab[1], y = xt_lab[2], label = "Xitun station (wind data)", hjust = 0, size = pt(7),
           family = font, fill = alpha("white", 0.85), linewidth = 0, label.padding = unit(0.08, "lines")) +
  annotate("segment", x = site_xy[1] + 500, y = site_xy[2] - 400, xend = st_lab[1], yend = st_lab[2], linewidth = 0.25, colour = "#333333") +
  annotate("label", x = st_lab[1], y = st_lab[2], label = "Sampling site", hjust = 0, size = pt(8),
           family = font, fill = alpha("white", 0.85), linewidth = 0, label.padding = unit(0.08, "lines")) +
  annotate("point", x = site_xy[1], y = site_xy[2], shape = 24, size = 3.2, fill = "black", colour = "white") +
  geom_label(data = grp_lab, aes(x, y, label = label, colour = group), hjust = 0, size = pt(8), family = font,
             fill = alpha("white", 0.92), linewidth = 0.3, lineheight = 0.95) +
  annotate("segment", x = sb[1], xend = sb[1] + 10000 * k, y = sb[2], yend = sb[2], linewidth = 0.8) +
  annotate("text", x = sb[1] + 5000 * k, y = sb[2] + 900, label = "10 km", size = pt(7), family = font) +
  scale_colour_manual(values = grp_text, guide = "none") +
  coord_fixed(xlim = c(zoom_lo[1], zoom_hi[1]), ylim = c(zoom_lo[2], zoom_hi[2]), expand = FALSE) +
  labs(title = "Close-up: share of hours the site was downwind") + map_theme
# grp_text darkens label text; wedge outlines use the same hue family

fig1 <- (pL | pR) + plot_layout(widths = c(0.40, 0.60)) +
  plot_annotation(title = "Where the sampling site sits relative to the region's main point sources",
                  caption = paste("Wedge = direction of a source group \u00b1 22.5\u00b0, length = its farthest source;",
                                  "dots = individual sources. % = share of non-calm\nsampling hours, 1\u201322 Nov 2023.",
                                  basemap_note),
                  theme = theme_web)
save_fig(fig1, "taichung_F1_downwind", 7.2, 5.0)

# =============================================================================
# F2: upwind index vs Xitun concentrations
# =============================================================================
t0 <- as.POSIXct("2023-11-01 08:00", tz = "Asia/Taipei"); t1 <- as.POSIXct("2023-11-22 06:00", tz = "Asia/Taipei")
hours <- seq(t0, t1, by = "hour")
uei <- read_csv(file.path("output", "04_upwind_index", "uei_station_hourly_by_group.csv"), show_col_types = FALSE) |>
  filter(station == "Xitun", variant == "c_lag") |>
  mutate(t = lubridate::with_tz(date, "Asia/Taipei"), val = coalesce(val, 0)) |>
  filter(t >= t0, t <= t1) |>
  group_by(pollutant, group, t) |> summarise(val = sum(val), .groups = "drop") |>
  complete(pollutant, group, t = hours, fill = list(val = 0)) |>
  mutate(group = factor(group, levels = rev(names(grp_name))))

epa <- read_csv(file.path("data", "raw", "EPA_data_1029_1130.csv"), locale = locale(encoding = "Big5"),
                col_types = cols(.default = col_character()))
xt <- epa |> filter(station == "Xitun") |>
  transmute(t = as.POSIXct(time, format = "%m/%d/%Y %H:%M", tz = "Asia/Taipei"),
            SO2 = suppressWarnings(as.numeric(SO2)), NOx = suppressWarnings(as.numeric(NOx))) |>
  filter(t >= t0, t <= t1) |> right_join(tibble(t = hours), by = "t") |> arrange(t)
p90 <- read_csv(file.path("output", "02_so2_polar", "task2_summary.csv"), show_col_types = FALSE) |>
  filter(station == "Xitun", calm_threshold_ms == 0.5, subset == "campaign") |> pull(P90)
peaks <- xt |> filter(!is.na(SO2)) |> mutate(day = as.Date(t, tz = "Asia/Taipei")) |>
  group_by(day) |> slice_max(SO2, n = 1, with_ties = FALSE) |> ungroup() |>
  slice_max(SO2, n = 4, with_ties = FALSE) |> mutate(lab = format(t, "%-d Nov"))

flags <- read_csv(file.path("output", "01_downwind", "task3_hourly_downwind_flags.csv"), show_col_types = FALSE) |>
  filter(variant == "main_calm0.5_hw22.5") |> mutate(t = lubridate::with_tz(date, "Asia/Taipei"))
stag <- flags |> group_by(period) |> summarise(s = min(t), e = max(t) + 3600, reg = first(regime), .groups = "drop") |>
  arrange(s) |> filter(reg == "Stagnant") |>
  mutate(blk = cumsum(c(1, as.numeric(difftime(s[-1], e[-n()], units = "hours")) > 2))) |>
  group_by(blk) |> summarise(s = min(s), e = max(e), .groups = "drop")
shade <- geom_rect(data = stag, aes(xmin = s, xmax = e, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#EBEBEB")
ts_theme <- theme_web + theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
                              axis.title.y = element_text(size = 9), axis.text = element_text(size = 8),
                              plot.tag = element_text(face = "bold", size = 11))
xsc <- scale_x_datetime(limits = c(t0, t1), expand = c(0, 0), date_breaks = "3 days", date_labels = "%-d Nov")
idx_panel <- function(pol, ylab) {
  ggplot(filter(uei, pollutant == pol), aes(t, val, fill = group)) + shade +
    geom_area(position = "stack", linewidth = 0) +
    scale_fill_manual(values = grp_col, breaks = names(grp_name), labels = grp_name, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + xsc + labs(x = NULL, y = ylab) + ts_theme
}
conc_panel <- function(pol, ylab) {
  ggplot(xt, aes(t, .data[[pol]])) + shade + geom_line(colour = "#333333", linewidth = 0.35, na.rm = TRUE) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) + xsc + labs(x = NULL, y = ylab) + ts_theme
}
pa <- idx_panel("SO2", "Upwind SO\u2082\nindex (a.u.)")
pb <- conc_panel("SO2", "Xitun SO\u2082 (ppb)") +
  geom_hline(yintercept = p90, linetype = "dashed", colour = "#6B6B6B", linewidth = 0.3) +
  annotate("text", x = t0 + 3600 * 6, y = p90 + 0.05, label = "90th percentile", hjust = 0, vjust = 0, size = pt(8), colour = "#6B6B6B", family = font) +
  geom_point(data = peaks, aes(t, SO2), shape = 21, size = 2.4, stroke = 0.7, colour = "#D55E00", fill = NA) +
  geom_text(data = peaks, aes(t, SO2 + 0.3, label = lab), vjust = 0, size = pt(8), colour = "#A64A00", family = font) +
  scale_y_continuous(limits = c(0, 6.9), expand = c(0, 0))
pc <- idx_panel("NOx", "Upwind NO\u2093\nindex (a.u.)")
pd <- conc_panel("NOx", "Xitun NO\u2093 (ppb)") + labs(x = "Local time, 2023  (grey = stagnant-weather sampling periods)")
rm_x <- theme(axis.text.x = element_blank())
fig2 <- (pa + rm_x) / (pb + rm_x) / (pc + rm_x) / pd +
  plot_layout(heights = c(1, 1.1, 1, 1.1), guides = "collect") +
  plot_annotation(title = "The four highest SO\u2082 peaks at Xitun coincide with harbor-complex episodes;\nNO\u2093 does not track point sources",
                  tag_levels = "a", theme = theme_web + theme(legend.position = "top")) &
  theme(legend.position = "top", legend.text = element_text(size = 8), legend.key.size = unit(0.35, "cm")) &
  guides(fill = guide_legend(nrow = 2))
save_fig(fig2, "taichung_F2_timeseries", 7.2, 6.8)

# =============================================================================
# F3: diurnal heatmap
# =============================================================================
hm <- read_csv(file.path("output", "05_diurnal_heatmap", "heatC_hourly_means_by_regime.csv"), show_col_types = FALSE)
pk <- read_csv(file.path("output", "05_diurnal_heatmap", "heatC_peak_hours.csv"), show_col_types = FALSE)
dist <- read_csv(file.path("output", "05_diurnal_heatmap", "station_distance_from_harbor.csv"), show_col_types = FALSE)
reg_lv <- c("Coast", "Taichung basin", "Changhua-Yunlin plain", "Inland", "Miaoli (north)")
reg_lab <- c(Coast = "Coast", `Taichung basin` = "Taichung\nbasin", `Changhua-Yunlin plain` = "Changhua\u2013\nYunlin plain",
             Inland = "Inland", `Miaoli (north)` = "Miaoli\n(north)")
lab_st <- dist |> mutate(region = factor(region, reg_lv)) |> arrange(region, dist_km) |>
  mutate(st_lab = sprintf("%s (%.0f km)", station, dist_km))
pan_lv <- c("SO2 | Stagnant", "SO2 | Ventilated", "NOx | Stagnant", "NOx | Ventilated")
pan_lab <- c(`SO2 | Stagnant` = "SO\u2082 \u00b7 stagnant", `SO2 | Ventilated` = "SO\u2082 \u00b7 ventilated",
             `NOx | Stagnant` = "NO\u2093 \u00b7 stagnant", `NOx | Ventilated` = "NO\u2093 \u00b7 ventilated")
prep <- function(d) d |> left_join(select(lab_st, station, st_lab), by = "station") |>
  mutate(region = factor(region, reg_lv), panel = factor(panel, pan_lv),
         st_lab = factor(st_lab, levels = rev(lab_st$st_lab)))
hm <- prep(select(hm, -st_label)); pk <- prep(pk)
fig3 <- ggplot(hm, aes(hour + 0.5, st_lab)) +
  geom_tile(aes(fill = scaled), colour = "white", linewidth = 0.25) +
  geom_point(data = pk, aes(peak_hour + 0.5, st_lab, fill = NULL, colour = clear), shape = 21, size = 1.4,
             fill = ifelse(pk$clear, "white", "#999999"), stroke = 0.35, colour = "black") +
  geom_text(data = pk, aes(x = 24.6, label = sprintf("%.1f", avg)), hjust = 0, size = pt(7), family = font) +
  facet_grid(region ~ panel, scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(region = reg_lab, panel = pan_lab)) +
  scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 100), na.value = "#DDDDDD",
                       name = "% of station maximum", breaks = c(0, 25, 50, 75, 100)) +
  scale_x_continuous(breaks = c(0, 6, 12, 18), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 24), clip = "off") +
  labs(x = "Hour of day (local time)", y = NULL,
       title = "Daily cycle of SO\u2082 and NO\u2093 from the coast to inland, by weather type",
       subtitle = "Stations grouped by region, coast to inland; km = distance from Taichung Harbor.\nNumbers at right: mean (ppb). White dot: hour of maximum.",
       caption = "Grey cells: transition hours outside the sampling periods (06\u201307, 18\u201319 local time). Grey dot: weak daily cycle\n(range < 0.3 ppb SO\u2082 or < 3 ppb NO\u2093). 1\u201322 Nov 2023.") +
  theme_web + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 8, hjust = 0),
                    strip.text.x = element_text(size = 8.5), panel.spacing.x = unit(0.85, "cm"), panel.spacing.y = unit(0.12, "cm"),
                    panel.border = element_rect(fill = NA, colour = "#333333", linewidth = 0.3),
                    axis.text.y = element_text(size = 7.5), axis.text.x = element_text(size = 7.5),
                    legend.position = "bottom", legend.title = element_text(size = 8, vjust = 0.85),
                    legend.key.width = unit(1.6, "cm"), legend.key.height = unit(0.25, "cm"),
                    plot.margin = margin(5.5, 30, 5.5, 5.5))
save_fig(fig3, "taichung_F3_diurnal_heatmap", 7.2, 7.9)

writeLines(capture.output(sessionInfo()), file.path("output", "06_web_figures_sessionInfo.txt"))
message("Figures written to ", normalizePath(out_dir))
