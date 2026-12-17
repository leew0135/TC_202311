# =============================================================================
# fig_cems_upwind_index.R -- link CEMS emissions to ambient SO2 (and NOx as a
#   contrast) at Xitun and all MOENV stations with an observation-based
#   "upwind emission index" (UEI). NOT a dispersion model: a screening index.
#
# For station s and hour t (station's own wind; calm < 0.5 m/s or missing -> NA):
#   facility f is upwind if |wd(t) - bearing(s -> f)| <= 22.5 deg
#   (a) UEI_a = sum_f E_f                         [kg/h]           sensitivity
#   (c) UEI_c = sum_f E_f / (d_sf * ws(t))        [kg/h /(km m/s)] main
#   lag  : E_f taken at t - L, L = round(d_sf / ws(t)) h; facilities with
#          L > 12 h are dropped (plume not expected to arrive coherently)
#   nolag: E_f at t
#   If an upwind facility's emission is missing, UEI is NA for that hour
#   (county-wide CEMS gaps are not treated as zero emission).
#   Pollutant: SO2 index vs ambient SO2 (main); NOx index vs ambient NOx (contrast).
#   Facility set = the CEMS facilities of Task 3 (unchanged); a facility enters a
#   pollutant's index only if it reports that pollutant.
#
# Figures (per pollutant)
#   A: Xitun time series -- stacked upwind index by source group + Xitun conc.
#   B: map of Spearman rho(conc, UEI) per station; by regime, and by regime x
#      day/night (CI from sampling-period block bootstrap; bold = CI excludes 0)
#   C: dose-response -- conc. by UEI class, separately for day and night
#   D: rho with 95% CI by station, SO2 vs NOx, regime x day/night
#
# v3 (cems_uei_v3_20261201): NOx contrast; day/night split for SO2 and NOx;
#   project cluster colours. Facility set and stations unchanged from v1/v2.
#
# Run from the repository root:  Rscript R/04_upwind_index.R
# Packages: dplyr, readr, tidyr, lubridate, ggplot2, sf, patchwork (required);
#           maptiles + tidyterra (optional basemap for Fig B, cache/maptiles)
# Inputs  : data/raw/EPA_data_1029_1130.csv, data/processed/moenv_stations_central.csv,
#           data/processed/cluster_gfs_eul.csv,
#           output/01_downwind/task3_sources_used.csv,
#           output/01_downwind/task3_cems_facility_hourly_kgh.csv
# Conventions: QC flags -> NA; "8:00" = 08:00-09:00 LT (UTC+8);
#   sampling window 2023-11-01 08:00 to 11-22 06:00 (503 h);
#   period = midpoint -5 h ... +4 h (420 h with a regime); day periods "xxD"
#   (08-17 LT), night periods "xxN" (20-05 LT).
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(lubridate)
library(ggplot2)
library(sf)
library(patchwork)

out_dir <- file.path("output", "04_upwind_index")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261201)

tz_local <- "Etc/GMT-8"
t_start  <- ymd_hm("2023-11-01 08:00", tz = tz_local)
t_end    <- ymd_hm("2023-11-22 06:00", tz = tz_local)
half_w   <- 22.5
calm_ws  <- 0.5
lag_max  <- 12      # h
n_boot   <- 1000
n_min_up <- 5       # fewer upwind (UEI > 0) hours than this: not tested
pollutants <- c(so2 = "SO2", nox = "NOx")

variants <- tibble::tribble(
  ~variant,   ~weight, ~lag,  ~label,
  "c_nolag",  "c",     FALSE, "(c) E/(d*ws), no lag  [main]",
  "c_lag",    "c",     TRUE,  "(c) E/(d*ws), travel-time lag",
  "a_nolag",  "a",     FALSE, "(a) sum E, no lag",
  "a_lag",    "a",     TRUE,  "(a) sum E, travel-time lag")
grp_lab <- c(A1_harbor = "A1 Harbor", A2_changbin = "A2 Changbin",
             B_basin = "B Basin", C_north = "C North")
grp_col <- c(A1_harbor = "#D9622B", A2_changbin = "#F2A65A",
             B_basin = "#2C7FB8", C_north = "#7B3294")
reg_lab <- c(Stagnant = "Stagnant (C1, C2)", Ventilated = "Ventilated (C3, C4)")
tod_lab <- c(Day = "Day (08-18 LT)", Night = "Night (20-06 LT)")
clus_col <- c(C3 = "#00695C", C4 = "#4DB6AC",   # ventilated: dark / light teal
              C1 = "#E65100", C2 = "#FFB300")   # stagnant: deep orange / amber
reg_col  <- c(Stagnant = "#E65100", Ventilated = "#00695C")
pol_col  <- c(SO2 = "#B2182B", NOx = "#2166AC")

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
hav_km <- function(lon1, lat1, lon2, lat2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(sqrt(a))
}
ang_diff <- function(a, b) abs(((a - b + 180) %% 360) - 180)

# ---- Data ---------------------------------------------------------------------
hours <- tibble(date = seq(t_start, t_end, by = "1 hour"))
stopifnot(nrow(hours) == 503)

clus <- read_csv(file.path("data", "processed", "cluster_gfs_eul.csv"),
                 col_types = cols(.default = col_character())) |>
  transmute(period = date_txt_avg, cluster = cluster_gfs4_eul,
            mid = mdy_hm(time_txt_avg, tz = tz_local),
            regime = if_else(cluster %in% c("C1", "C2"), "Stagnant", "Ventilated"),
            tod = if_else(grepl("D$", period), "Day", "Night"))
stopifnot(nrow(clus) == 42, !anyNA(clus$mid), all(grepl("[DN]$", clus$period)))
ph <- clus[rep(seq_len(nrow(clus)), each = 10), ]
ph$date <- ph$mid + hours(rep(-5:4, times = nrow(clus)))
ph <- select(ph, date, period, cluster, regime, tod)
stopifnot(nrow(distinct(ph, date)) == 420)
# check: day periods cover 08-17 LT, night periods 20-05 LT
stopifnot(all(hour(ph$date[ph$tod == "Day"]) %in% 8:17),
          all(hour(ph$date[ph$tod == "Night"]) %in% c(20:23, 0:5)))
hours <- left_join(hours, ph, by = "date")

src_all <- read_csv(file.path("output", "01_downwind", "task3_sources_used.csv"),
                    col_types = cols(cno = col_character(), .default = col_guess())) |>
  filter(has_cems) |> select(cno, group, f_lat = lat, f_lon = lon)
em_all <- read_csv(file.path("output", "01_downwind", "task3_cems_facility_hourly_kgh.csv"),
                   col_types = cols(cno = col_character(), .default = col_guess())) |>
  mutate(date = with_tz(date, tz_local)) |>
  select(cno, date, pollutant, E = kgh)

stations <- read_csv(file.path("data", "processed", "moenv_stations_central.csv"), show_col_types = FALSE) |>
  select(station, s_lat = lat, s_lon = lon)
epa <- read_csv(file.path("data", "raw", "EPA_data_1029_1130.csv"),
                locale = locale(encoding = "CP950"),
                col_types = cols(.default = col_character())) |>
  transmute(station, date = mdy_hm(time, tz = tz_local),
            so2 = clean_num(SO2), nox = clean_num(NOx),
            ws = clean_num(WIND_SPEED), wd = clean_num(WIND_DIREC)) |>
  semi_join(hours, by = "date")
stopifnot(setequal(unique(epa$station), stations$station))
valid_sh <- epa |> filter(!is.na(ws), !is.na(wd), ws >= calm_ws) |> select(station, date)

st_region <- tibble::tribble(
  ~station, ~region,
  "Shalu", "Coast", "Xianxi", "Coast", "Erlin", "Coast", "Dacheng", "Coast",
  "Lunbei", "Coast", "Mailiao", "Coast", "Taixi", "Coast",
  "Xitun", "Taichung basin", "Chungming", "Taichung basin", "Dali", "Taichung basin",
  "Fengyuan", "Taichung basin", "Changhua", "Changhua-Yunlin plain",
  "Douliu", "Changhua-Yunlin plain", "Nantou", "Inland", "Zhushan", "Inland", "Puli", "Inland",
  "Sanyi", "Miaoli (north)", "Miaoli", "Miaoli (north)", "Toufen", "Miaoli (north)")
stopifnot(setequal(st_region$station, stations$station))

# ---- Upwind emission index (per pollutant) -----------------------------------------
build_uei <- function(pol) {
  em <- filter(em_all, pollutant == pol) |> select(-pollutant)
  src <- filter(src_all, cno %in% em$cno)
  geo <- tidyr::crossing(stations, src) |>
    mutate(d_km = hav_km(s_lon, s_lat, f_lon, f_lat),
           brg  = bearing_deg(s_lon, s_lat, f_lon, f_lat))
  key <- paste(em$cno, as.numeric(em$date))
  E_at <- function(cno, date) em$E[match(paste(cno, as.numeric(date)), key)]
  base <- epa |>
    filter(!is.na(ws), !is.na(wd), ws >= calm_ws) |>
    select(station, date, ws, wd) |>
    inner_join(select(geo, station, cno, group, d_km, brg), by = "station",
               relationship = "many-to-many") |>
    filter(ang_diff(wd, brg) <= half_w) |>
    mutate(L = round(d_km * 1000 / (ws * 3600)),
           E_nolag = E_at(cno, date),
           E_lag   = if_else(L <= lag_max, E_at(cno, date - hours(L)), 0))
  contrib <- bind_rows(lapply(seq_len(nrow(variants)), function(i) {
    v <- variants[i, ]
    E <- if (v$lag) base$E_lag else base$E_nolag
    val <- if (v$weight == "c") E / (base$d_km * base$ws) else E
    tibble(variant = v$variant, station = base$station, date = base$date,
           group = base$group, val = val)
  }))
  ug <- contrib |> group_by(variant, station, date, group) |>
    summarise(val = if (any(is.na(val))) NA_real_ else sum(val), .groups = "drop")
  ut <- ug |> group_by(variant, station, date) |>
    summarise(uei = if (any(is.na(val))) NA_real_ else sum(val), .groups = "drop") |>
    mutate(has_upwind = TRUE)
  uei <- tidyr::crossing(variant = variants$variant, valid_sh) |>
    left_join(ut, by = c("variant", "station", "date")) |>
    mutate(uei = if_else(is.na(has_upwind), 0, uei)) |>   # no facility upwind -> 0; gap -> NA
    select(-has_upwind)
  d <- epa |> transmute(station, date, conc = .data[[pol]], ws, wd) |>
    inner_join(uei, by = c("station", "date"), relationship = "one-to-many") |>
    left_join(hours, by = "date") |>
    mutate(pollutant = pollutants[[pol]])
  list(d = d, group = mutate(ug, pollutant = pollutants[[pol]]),
       geo = mutate(select(geo, station, cno, group, d_km, brg), pollutant = pollutants[[pol]]),
       src = src, em = em)
}
U <- lapply(names(pollutants), build_uei); names(U) <- names(pollutants)
d_all <- bind_rows(lapply(U, `[[`, "d"))
write_csv(d_all, file.path(out_dir, "uei_station_hourly.csv"))
write_csv(bind_rows(lapply(U, `[[`, "group")), file.path(out_dir, "uei_station_hourly_by_group.csv"))
write_csv(bind_rows(lapply(U, `[[`, "geo")), file.path(out_dir, "station_facility_distance_bearing.csv"))

# ---- Correlation (Spearman, period-block bootstrap CI) ---------------------------------
rho_boot <- function(d) {
  d <- filter(d, !is.na(conc), !is.na(uei))
  n_up <- sum(d$uei > 0)
  out <- tibble(n = nrow(d), n_up = n_up, rho = NA_real_, lo = NA_real_, hi = NA_real_)
  if (n_up < n_min_up || nrow(d) < 20) return(out)
  out$rho <- suppressWarnings(cor(d$conc, d$uei, method = "spearman"))
  per <- unique(d$period)
  idx <- split(seq_len(nrow(d)), d$period)
  b <- replicate(n_boot, {
    s <- sample(per, length(per), replace = TRUE)
    db <- d[unlist(idx[s]), ]
    if (sum(db$uei > 0) < 3) NA_real_ else suppressWarnings(cor(db$conc, db$uei, method = "spearman"))
  })
  q <- quantile(b, c(0.025, 0.975), na.rm = TRUE)
  out$lo <- q[[1]]; out$hi <- q[[2]]
  out
}
d_per <- filter(d_all, !is.na(period))
strata <- bind_rows(
  mutate(d_per, regime_s = "All",  tod_s = "All"),
  mutate(d_per, regime_s = regime, tod_s = "All"),
  mutate(d_per, regime_s = "All",  tod_s = tod),
  mutate(d_per, regime_s = regime, tod_s = tod))
cor_res <- strata |>
  group_by(pollutant, variant, station, regime = regime_s, tod = tod_s) |>
  group_modify(~ rho_boot(.x)) |>
  ungroup() |>
  mutate(sig = !is.na(lo) & (lo > 0 | hi < 0))
write_csv(cor_res, file.path(out_dir, "B_spearman_conc_vs_uei.csv"))

# ---- Fig A: Xitun time series --------------------------------------------------------
strip_A <- hours |> filter(!is.na(cluster))
for (pol in names(pollutants)) for (v in c("c_nolag", "c_lag")) {
  P <- pollutants[[pol]]
  ga <- U[[pol]]$group |> filter(variant == v, station == "Xitun") |>
    tidyr::complete(date = hours$date, group = names(grp_lab), fill = list(val = 0)) |>
    mutate(group = factor(group, levels = rev(names(grp_lab))))
  xi <- d_all |> filter(pollutant == P, variant == v, station == "Xitun")
  gaps <- xi |> filter(is.na(uei))
  p_top <- ggplot(ga, aes(date, val, fill = group)) +
    geom_area(position = "stack", alpha = 0.9) +
    geom_rug(data = gaps, aes(x = date), inherit.aes = FALSE, sides = "b", colour = "grey40",
             length = unit(1.5, "mm")) +
    scale_fill_manual(values = grp_col, labels = grp_lab, name = "Upwind CEMS group") +
    labs(x = NULL, y = paste0("Upwind ", P, " index\nE/(d*ws)  [kg h-1 km-1 (m s-1)-1]"),
         title = paste0("Xitun: upwind CEMS ", P, " index, ",
                        variants$label[variants$variant == v])) +
    theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
  p_strip <- ggplot(strip_A, aes(date, 1, fill = cluster)) + geom_tile(height = 1) +
    scale_fill_manual(values = clus_col, breaks = c("C1", "C2", "C3", "C4"), name = "Cluster") +
    guides(fill = guide_legend(nrow = 1)) + theme_void(base_size = 9)
  p_bot <- ggplot(xi, aes(date, conc)) + geom_line(linewidth = 0.4) +
    labs(x = NULL, y = paste0("Xitun ", P, " (ppb)")) +
    theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
  figA <- p_top / p_strip / p_bot +
    plot_layout(heights = c(3, 0.25, 2), guides = "collect") &
    theme(legend.position = "top", legend.box = "vertical", legend.key.size = unit(3.5, "mm"))
  figA <- figA + plot_annotation(caption = paste0(
    "Index = sum over CEMS facilities within +/-22.5 deg of the Xitun wind direction of\n",
    P, " emission / (distance x wind speed). Calm hours (< 0.5 m/s) have no index.\n",
    "Grey rug: an upwind facility is in a CEMS data gap (index unknown). ",
    "Screening index, not a dispersion model."),
    theme = theme(plot.caption = element_text(size = 7, hjust = 0, colour = "grey30")))
  ggsave(file.path(out_dir, paste0("FigA_Xitun_timeseries_", pol, "_", v, ".png")), figA,
         width = 7.2, height = 5.2, dpi = 600)
}

# ---- Fig B: maps of rho -------------------------------------------------------------------
bbox <- c(xmin = 120.15, xmax = 121.02, ymin = 23.66, ymax = 24.72)
basemap_layer <- NULL
basemap_note  <- "No basemap (maptiles/tidyterra not installed or offline)"
if (requireNamespace("maptiles", quietly = TRUE) &&
    requireNamespace("tidyterra", quietly = TRUE)) {
  bb_sf <- st_as_sfc(st_bbox(bbox, crs = st_crs(4326)))
  tile_cache <- file.path("cache", "maptiles")
  dir.create(tile_cache, recursive = TRUE, showWarnings = FALSE)
  for (prov in c(rep("Esri.WorldShadedRelief", 3), "CartoDB.PositronNoLabels", "OpenStreetMap")) {
    tiles <- tryCatch(
      maptiles::get_tiles(bb_sf, provider = prov, zoom = 9, crop = TRUE, cachedir = tile_cache),
      error = function(e) { message("Basemap '", prov, "' not available: ",
                                    conditionMessage(e)); NULL })
    if (!is.null(tiles)) {
      basemap_layer <- tidyterra::geom_spatraster_rgb(data = tiles, alpha = 0.9)
      basemap_note  <- paste0("Basemap: ", prov, " (via maptiles)")
      break
    }
  }
}
map_B <- function(dat, fac_pts, P, facet_spec) {
  ggplot() + basemap_layer +
    geom_point(data = fac_pts, aes(f_lon, f_lat, size = E), shape = 21, fill = "white",
               colour = "black", stroke = 0.5) +
    scale_size_area(max_size = 5, breaks = c(10, 100, 300, 600),
                    name = paste0("CEMS ", P, " (kg/h)")) +
    geom_point(data = filter(dat, is.na(rho)), aes(s_lon, s_lat), shape = 22, size = 2.4,
               fill = "white", colour = "grey40", stroke = 0.3) +
    geom_point(data = filter(dat, !is.na(rho)), aes(s_lon, s_lat, fill = rho), shape = 22,
               size = 2.8, colour = "grey30", stroke = 0.3) +
    geom_point(data = filter(dat, sig), aes(s_lon, s_lat), shape = 22, size = 2.8,
               fill = NA, colour = "black", stroke = 1) +
    geom_text(data = dat, aes(s_lon + 0.015, s_lat, label = station), hjust = 0, size = 1.7) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-0.6, 0.6), oob = scales::squish,
                         name = paste0("Spearman rho\n(", P, " vs upwind index)")) +
    facet_spec +
    coord_sf(xlim = bbox[c("xmin", "xmax")], ylim = bbox[c("ymin", "ymax")], expand = FALSE,
             crs = 4326) +
    scale_x_continuous(breaks = seq(120.2, 121, 0.4)) +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 8) +
    theme(panel.grid = element_line(colour = "grey85", linewidth = 0.2),
          strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "right", axis.text = element_text(size = 6),
          plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"))
}
capB <- paste0("Squares: MOENV stations (own wind). White: fewer than ", n_min_up,
               " hours with a CEMS facility upwind (not tested).\nBold outline: 95% CI from ",
               "sampling-period block bootstrap excludes 0. Circles: CEMS facilities sized by\n",
               "campaign-mean emission. Mailiao complex not in this CEMS set. ", basemap_note)
for (pol in names(pollutants)) {
  P <- pollutants[[pol]]
  fac_pts <- U[[pol]]$src |>
    left_join(U[[pol]]$em |> group_by(cno) |> summarise(E = mean(E, na.rm = TRUE)), by = "cno")
  datB <- cor_res |> filter(pollutant == P, variant == "c_nolag") |>
    left_join(stations, by = "station") |>
    mutate(regime_f = factor(reg_lab[regime], levels = reg_lab),
           tod_f = factor(tod_lab[tod], levels = tod_lab))
  pB1 <- map_B(filter(datB, regime != "All", tod == "All"), fac_pts, P,
               facet_wrap(~ regime_f, nrow = 1)) +
    labs(caption = capB, title = paste0("Spearman rho, hourly ", P, " vs upwind CEMS ", P,
                                        " index, (c) no lag"))
  ggsave(file.path(out_dir, paste0("FigB_map_rho_", pol, "_c_nolag_regime.png")), pB1,
         width = 7.2, height = 4.6, dpi = 600)
  pB2 <- map_B(filter(datB, regime != "All", tod != "All"), fac_pts, P,
               facet_grid(tod_f ~ regime_f)) +
    labs(caption = capB, title = paste0("Spearman rho, hourly ", P, " vs upwind CEMS ", P,
                                        " index, (c) no lag, day / night"))
  ggsave(file.path(out_dir, paste0("FigB_map_rho_", pol, "_c_nolag_daynight.png")), pB2,
         width = 7.2, height = 8.4, dpi = 600)
}

# ---- Fig C: dose-response, day and night ----------------------------------------------------
dose <- d_all |>
  filter(!is.na(regime), !is.na(conc), !is.na(uei)) |>
  group_by(pollutant, variant, station) |>
  mutate(q1 = quantile(uei[uei > 0], 1/3, names = FALSE),   # tertiles over all hours, so
         q2 = quantile(uei[uei > 0], 2/3, names = FALSE)) |>  # classes match day and night
  ungroup() |>
  mutate(cls = case_when(uei == 0 ~ "Not upwind", uei <= q1 ~ "Low", uei <= q2 ~ "Mid", TRUE ~ "High"),
         cls = factor(cls, levels = c("Not upwind", "Low", "Mid", "High")))
dose_tab <- dose |> group_by(pollutant, variant, station, regime, tod, cls) |>
  summarise(n = n(), median = median(conc), p75 = quantile(conc, 0.75), .groups = "drop")
write_csv(dose_tab, file.path(out_dir, "C_dose_response_table.csv"))
for (pol in names(pollutants)) for (td in names(tod_lab)) {
  P <- pollutants[[pol]]
  pC <- dose |> filter(pollutant == P, variant == "c_nolag", tod == td) |>
    mutate(station = factor(station, levels = st_region$station)) |>
    ggplot(aes(cls, conc, fill = regime)) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.25, width = 0.7,
                 position = position_dodge2(preserve = "single")) +
    facet_wrap(~ station, ncol = 5, scales = "free_y") +
    scale_fill_manual(values = reg_col, labels = reg_lab, name = NULL) +
    labs(title = paste0(P, ", ", tod_lab[[td]]),
         x = paste0("Upwind CEMS ", P, " index class ((c) no lag; Low/Mid/High = tertiles of ",
                    "non-zero hours per station, all hours)"),
         y = paste0(P, " (ppb)"),
         caption = paste0("Boxes: 25th-75th percentile and median; whiskers 1.5 IQR; outliers ",
                          "not drawn. Free y axis per station. Not upwind = no CEMS facility\n",
                          "within +/-22.5 deg of the station wind direction. Hour counts: ",
                          "C_dose_response_table.csv.")) +
    theme_bw(base_size = 8) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "top", axis.text.x = element_text(size = 6, angle = 30, hjust = 1),
          plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"),
          panel.grid.minor = element_blank())
  ggsave(file.path(out_dir, paste0("FigC_dose_response_", pol, "_", tolower(td), "_c_nolag.png")),
         pC, width = 7.2, height = 7.5, dpi = 500)
}

# ---- Fig D: SO2 vs NOx rho by station, regime x day/night ----------------------------------
datD <- cor_res |> filter(variant == "c_nolag", regime != "All", tod != "All") |>
  mutate(station = factor(station, levels = rev(st_region$station)),
         regime_f = factor(reg_lab[regime], levels = reg_lab),
         tod_f = factor(tod_lab[tod], levels = tod_lab),
         pollutant = factor(pollutant, levels = c("SO2", "NOx")))
pD <- ggplot(datD, aes(rho, station, colour = pollutant)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4,
                 position = position_dodge(width = 0.6), na.rm = TRUE) +
  geom_point(aes(shape = sig), size = 1.4, position = position_dodge(width = 0.6),
             fill = "white", na.rm = TRUE) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21),
                     labels = c(`TRUE` = "95% CI excludes 0", `FALSE` = "CI includes 0"),
                     name = NULL) +
  scale_colour_manual(values = pol_col, name = NULL) +
  facet_grid(tod_f ~ regime_f) +
  coord_cartesian(xlim = c(-0.8, 0.8)) +
  labs(x = "Spearman rho (concentration vs upwind CEMS index of the same pollutant)", y = NULL,
       caption = paste0("(c) no lag. Bars: 95% CI from sampling-period block bootstrap. ",
                        "Missing points: fewer than ", n_min_up, " upwind hours.\n",
                        "Stations ordered coast -> basin -> plain -> inland -> Miaoli.")) +
  theme_bw(base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "top", panel.grid.minor = element_blank(),
        plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"))
ggsave(file.path(out_dir, "FigD_rho_SO2_vs_NOx_daynight_c_nolag.png"), pD,
       width = 7.2, height = 8, dpi = 500)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done (", basemap_note, "). Outputs in ", normalizePath(out_dir))
