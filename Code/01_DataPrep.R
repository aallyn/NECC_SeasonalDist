#####
## Loading and prepping Northeast Fisheries Science Center Bottom Trawl Survey Data
#####

# Libraries ----
library(here)
library(tidyverse)
library(patchwork)
library(rnaturalearth)
library(rnaturalearthhires)
library(sf)

sf_use_s2(FALSE)

# Species inclusion threshold: keep species caught in >= 5 tows in both seasons in at least this fraction of years
# (0.75 would add cusk and lanternfish, which have problematic years)
min_year_frac <- 0.70

# Load and preliminary cleaning of raw data ----
survdat <- readRDS(here::here("Data/survdat_lw.rds"))$survdat |>
    as.data.frame()

# Some clean up
trawldat <- janitor::clean_names(survdat)

# Add in species common name
spp_classes <- readr::read_csv(here::here("Data/sppclass.csv"),
    col_types = readr::cols()
)
spp_classes <- janitor::clean_names(spp_classes)

# LOBSTER PROBLEM
spp_classes$scientific_name[which(spp_classes$svspp == 301)] <- "Homarus americanus"

spp_classes <- dplyr::mutate(
    .data = spp_classes, comname = stringr::str_to_lower(common_name),
    scientific_name = stringr::str_to_lower(scientific_name)
)
spp_classes <- dplyr::distinct(spp_classes, svspp, comname, scientific_name)
trawldat <- dplyr::mutate(trawldat, svspp = stringr::str_pad(svspp, 3, "left", "0"))
trawldat <- dplyr::left_join(trawldat, spp_classes, by = "svspp")

# Creating a unique tow ID column
trawldat <- dplyr::mutate(.data = trawldat, cruise6 = stringr::str_pad(
    cruise6,
    6, "left", "0"
), station = stringr::str_pad(
    station,
    3, "left", "0"
), stratum = stringr::str_pad(
    stratum,
    4, "left", "0"
), id = stringr::str_c(
    cruise6, station,
    stratum
))

# Adding a date column
trawldat <- dplyr::mutate(.data = trawldat, est_month = stringr::str_sub(
    est_towdate,
    6, 7
), est_month = as.numeric(est_month), est_day = stringr::str_sub(
    est_towdate,
    -2, -1
), est_day = as.numeric(est_day), .before = season)

# Column names/formatting
trawldat <- dplyr::mutate(.data = trawldat, comname = tolower(comname), id = format(id, scientific = FALSE), svspp = as.character(svspp), svspp = stringr::str_pad(svspp, 3, "left", "0"), season = stringr::str_to_title(season), strat_num = stringr::str_sub(stratum, 2, 3))
trawldat <- dplyr::rename(.data = trawldat, biomass_kg = biomass, length_cm = length)

# Dealing with when there is biomass/no abundance, or abundance but no biomass
trawldat <- dplyr::mutate(.data = trawldat, biomass_kg = ifelse(biomass_kg == 0 & abundance > 0, 1e-04, biomass_kg), abundance = ifelse(abundance == 0 & biomass_kg > 0, 1, abundance))
trawldat <- dplyr::filter(.data = trawldat, !is.na(biomass_kg), !is.na(abundance))

# Filtering strata not regularly sampled throughout the time series
trawldat <- dplyr::filter(.data = trawldat, stratum >= 1010, stratum <= 1760, stratum != 1310, stratum != 1320, stratum != 1330, stratum != 1350, stratum != 1410, stratum != 1420, stratum != 1490)

# Filtering species not regularly sampled (shrimps, others?)
trawldat <- dplyr::filter(.data = trawldat, !svspp %in% c(285:299, 305, 306, 307, 316, 323, 910:915, 955:961))
trawldat <- dplyr::filter(trawldat, !svspp %in% c(0, "000", 978, 979, 980, 998))

trawldat <- dplyr::filter(trawldat, year >= 1970)

# Remove problem years
trawldat<- trawldat |>
    filter(!year %in% c(2017, 2020)) |>
    filter(!(year == 2023 & season == "Spring")) # 2023 spring survey had coverage issues

# Getting distinct biomass values at the species level
dat_clean <- trawldat |>
    distinct(id, svspp, catchsex, comname, year, est_month, est_day, season, lat, lon, est_towdate, biomass_kg) |>
    group_by(id, svspp, comname, year, est_month, est_day, season, lat, lon, est_towdate) |>
    summarize("total_biomass_kg" = sum(biomass_kg)) |>
    ungroup()

# Species filtering ----
# Keep only species observed in >= 5 tows per season, in both seasons, for >= min_years years
min_years <- (max(dat_clean$year) - min(dat_clean$year)) - floor((1 - min_year_frac) * (max(dat_clean$year) - min(dat_clean$year)))

tow_seas_spp <- dat_clean |>
    filter(total_biomass_kg > 0) |>
    group_by(svspp, comname, year, season) |>
    summarise(tows = n_distinct(id)) |>
    filter(tows >= 5) |>
    group_by(svspp, comname, year) |>
    summarise(seasons = n_distinct(season)) |>
    filter(seasons == 2) |>
    group_by(svspp, comname) |>
    summarise(years = n_distinct(year)) |>
    filter(years >= min_years)

# Summaries and saving prepped data ----
dat_out <- dat_clean |>
    filter(comname %in% tow_seas_spp$comname)

# Filter out crabs/lobster
spp_out<- c("atlantic rock crab", "jonah crab", "american lobster", "sea scallop")
dat_out<- dat_out |>
    filter(!comname %in% spp_out)
unique(dat_out$comname)

saveRDS(dat_out, here::here("Data/dat_clean.rds"))

# Median trawl day ----
year_day <- dat_out |>
    mutate(year_day = lubridate::yday(est_towdate)) |>
    select(year, season, year_day, id)
summary(year_day)

delta_year_day <- year_day |>
    group_by(year, season) |>
    summarise(median = median(year_day)) |>
    pivot_wider(names_from = "season", values_from = "median") |>
    mutate(delta_year_day = (Fall - Spring))

saveRDS(delta_year_day, here::here("Data/trawl_yearday_diff.rds"))

# Figure 1: sample map, median trawl day, and median bottom temperature by season ----
dat <- readRDS(here::here("Data/dat_clean.rds"))

delta_year_day <- readRDS(here::here("Data/trawl_yearday_diff.rds"))

# --- US states ---
us_states <- ne_states(country = "united states of america", returnclass = "sf")

northeast_states <- us_states %>%
    filter(name %in% c(
        "Maine", "New Hampshire", "Vermont", "Massachusetts",
        "Rhode Island", "Connecticut", "New York", "New Jersey",
        "Pennsylvania", "North Carolina", "Virginia", "West Virginia",
        "Maryland", "Delaware", "District of Columbia"
    ))

# --- Canada provinces ---
canada_provinces <- ne_states(country = "canada", returnclass = "sf")

atlantic_provinces <- canada_provinces %>%
    filter(name %in% c(
        "New Brunswick", "Nova Scotia", "Prince Edward Island",
        "Newfoundland and Labrador", "Quebec", "Ontario"
    ))

# Read each EPU as a separate sf object, then combine for plotting  and label extraction

epus<- bind_rows(
    st_read(here::here("Data/individual_epus/GOM.geojson"), quiet = TRUE),
    st_read(here::here("Data/individual_epus/GB.geojson"), quiet = TRUE),
    st_read(here::here("Data/individual_epus/MAB.geojson"), quiet = TRUE)
)

epu_label_df<- epus |>
    st_centroid() |>
    st_coordinates() |>
    as.data.frame() |>
    bind_cols(epus) |>
    select(EPU, X, Y)

# --- Extract shared boundary lines between EPU pairs ---
mab <- epus |> filter(EPU == "MAB")

# Get the full MAB boundary as a linestring
boundary_mab <- st_boundary(mab) |> st_cast("LINESTRING")

# Crop MAB boundary:
bbox_mab_crop <- st_bbox(c(
  xmin = -71.5, xmax = -69.0,
  ymin = 40.05,  ymax = 41.25
), crs = 4326) |> st_as_sfc()

line_mab_crop <- st_intersection(boundary_mab, bbox_mab_crop)

# --- Helper: connect endpoints with a straight line ---
endpoints_to_line <- function(line_sf, connect = c("north_south", "east_west")) {
  connect <- match.arg(connect)
  
  coords <- line_sf |>
    st_collection_extract("LINESTRING") |>
    st_coordinates()
  coords <- coords[, 1:2]
  
  if (connect == "north_south") {
    pt1 <- coords[which.max(coords[, 2]), ]  # furthest north
    pt2 <- coords[which.min(coords[, 2]), ]  # furthest south
  } else {
    pt1 <- coords[which.min(coords[, 1]), ]  # furthest west
    pt2 <- coords[which.max(coords[, 1]), ]  # furthest east
  }
  
  ends <- rbind(pt1, pt2)
  st_sfc(st_linestring(ends), crs = 4326)
}

line_mab_straight <- endpoints_to_line(line_mab_crop, connect = "north_south")

# GB/GOM divider drawn by hand (the cropped EPU boundary is too jagged to use directly)
line_gb_straight <- st_sfc(
  st_linestring(matrix(c(
    -70.0, 41.67,   # western anchor
    -66.0, 42.4     # eastern end
  ), ncol = 2, byrow = TRUE)),
  crs = 4326
)

# --- Combine for plotting ---
dividers <- bind_rows(
  st_sf(region = "MAB boundary", geometry = st_geometry(line_mab_straight)),
  st_sf(region = "GB boundary",  geometry = st_geometry(line_gb_straight))
)

# --- Sample map ---
dat_sf <- dat |>
    st_as_sf(coords = c("lon", "lat"), crs = 4326)

# --- Plot ---
map <- ggplot() +
    geom_sf(data = dat_sf, aes(color = season), pch = 21, size = 0.5, alpha = 0.25) +
    geom_sf(data = dividers, color = "black", linewidth = 1) +
    geom_sf(data = northeast_states, fill = "grey90", color = "black", linewidth = 0.3) +
    geom_sf(data = atlantic_provinces, fill = "grey85", color = "black", linewidth = 0.3) +
    geom_text(data = epu_label_df, aes(x = X+0.1, y = Y, label = EPU), size = 6, fontface = "bold") +
    coord_sf(xlim = c(-76, -65), ylim = c(35, 44.575)) +
    scale_x_continuous(breaks = c(-74, -70, -66)) +
    scale_color_manual(name = "Season", values = c("#00608a", "#ea4f12")) +
    labs(x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 18) +
    theme(legend.position = "none") +
    facet_wrap(~season, ncol = 2)

ts <- ggplot(delta_year_day, aes(x = year)) +
    geom_line(aes(y = Spring, color = "Spring"), linewidth = 1) +
    geom_point(aes(y = Spring, color = "Spring"), size = 2) +
    geom_line(aes(y = Fall, color = "Fall"), linewidth = 1) +
    geom_point(aes(y = Fall, color = "Fall"), size = 2) +
    scale_color_manual(name = "Season", values = c("Spring" = "#ea4f12", "Fall" = "#00608a")) +
    labs(y = "Median\nTrawl Day of Year", x = "") +
    theme_bw(base_size = 18) +
    theme(legend.position = "none")

bottemp_ts <- trawldat |>
    distinct(id, year, season, bottemp) |>
    filter(!is.na(bottemp)) |>
    group_by(year, season) |>
    summarize(median_bottemp = median(bottemp, na.rm = TRUE), .groups = "drop")

ts_temp <- ggplot(bottemp_ts, aes(x = year, y = median_bottemp, color = season)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    scale_color_manual(name = "Season", values = c("Spring" = "#ea4f12", "Fall" = "#00608a")) +
    labs(y = "Median\nBottom Temp. (°C)", x = "Year") +
    theme_bw(base_size = 18) + 
    # Place legend at the bottom and adjust spacing
    theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(0.5, "cm")) 

samp_map_out <- map / ts / ts_temp + plot_layout(ncol = 1, heights = c(2, 1, 1)) # combined-season version, used for the poster below

# Figure 1 (manuscript): one column per season (spring left, fall right), panels A-F.
# Spring/fall survey days sit on very different scales (~day 100 vs ~day 280), so each season gets its own
# time series panels (Reviewer 3). Map titles give the number of tows per season (Reviewer 2).
fig1_cols <- c("Spring" = "#ea4f12", "Fall" = "#00608a")

tows <- dat |>
    distinct(id, season, lat, lon)
n_tows <- tows |>
    count(season, name = "n")

tows_sf <- tows |>
    st_as_sf(coords = c("lon", "lat"), crs = 4326)

# Western Atlantic locator inset, with the study extent outlined
na_countries <- ne_countries(scale = "medium", continent = "North America", returnclass = "sf")
study_box <- st_as_sfc(st_bbox(c(xmin = -76, xmax = -65, ymin = 35, ymax = 44.575), crs = 4326))
inset_map <- ggplot() +
    geom_sf(data = na_countries, fill = "grey85", color = "grey40", linewidth = 0.1) +
    geom_sf(data = study_box, fill = NA, color = "black", linewidth = 0.6) +
    coord_sf(xlim = c(-100, -45), ylim = c(15, 60), expand = FALSE) +
    theme_void() +
    theme(
        panel.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
        plot.tag = element_blank()
    )

make_season_map <- function(s, show_y = TRUE) {
    n_s <- n_tows$n[n_tows$season == s]
    ggplot() +
        geom_sf(data = filter(tows_sf, season == s), color = fig1_cols[[s]], pch = 21, size = 0.4, alpha = 0.25) +
        geom_sf(data = dividers, color = "black", linewidth = 0.8) +
        geom_sf(data = northeast_states, fill = "grey90", color = "black", linewidth = 0.2) +
        geom_sf(data = atlantic_provinces, fill = "grey85", color = "black", linewidth = 0.2) +
        geom_text(data = epu_label_df, aes(x = X + 0.1, y = Y, label = EPU), size = 4.5, fontface = "bold") +
        coord_sf(xlim = c(-76, -65), ylim = c(35, 44.575)) +
        scale_x_continuous(breaks = c(-74, -70, -66)) +
        labs(x = "Longitude", y = if (show_y) "Latitude" else NULL,
             title = paste0(s, " (n = ", format(n_s, big.mark = ","), " tows)")) +
        theme_bw(base_size = 14) +
        theme(plot.title = element_text(size = 14))
}

make_season_ts <- function(df, yvar, s, ylab, show_x = FALSE) {
    ggplot(df, aes(x = year, y = .data[[yvar]])) +
        geom_line(color = fig1_cols[[s]], linewidth = 0.8) +
        geom_point(color = fig1_cols[[s]], size = 1.5) +
        scale_x_continuous(limits = c(1970, 2023), breaks = seq(1970, 2020, by = 10)) +
        labs(y = ylab, x = if (show_x) "Year" else NULL) +
        theme_bw(base_size = 14)
}

bottemp_wide <- bottemp_ts |>
    pivot_wider(names_from = season, values_from = median_bottemp)

fig1 <- (make_season_map("Spring") + inset_element(inset_map, left = 0.58, bottom = 0.02, right = 0.99, top = 0.36, align_to = "panel")) +
    make_season_map("Fall", show_y = FALSE) +
    make_season_ts(delta_year_day, "Spring", "Spring", "Median survey\nday of year") +
    make_season_ts(delta_year_day, "Fall", "Fall", NULL) +
    make_season_ts(bottemp_wide, "Spring", "Spring", "Median bottom\ntemp. (°C)", show_x = TRUE) +
    make_season_ts(bottemp_wide, "Fall", "Fall", NULL, show_x = TRUE) +
    plot_layout(ncol = 2, heights = c(2.2, 1, 1)) +
    plot_annotation(tag_levels = list(c("A", "", "B", "C", "D", "E", "F"))) &
    theme(plot.tag = element_text(face = "bold", size = 16))
fig1
ggsave(here::here("Figures/Fig1_SurveyMap_TrawlDayTimeseries.png"), fig1, width = 11, height = 11, units = "in", dpi = 300)

# Poster version (48 x 36 in poster) ----
# Saved at its printed size, so text prints at true point size. Maps across the top (largest element),
# the two time series side by side underneath.
dir.create(here::here("Figures/Poster"), showWarnings = FALSE)
poster_map <- map
poster_ts <- ts +
    scale_x_continuous(breaks = c(1970, 1990, 2010)) +
    scale_y_continuous(breaks = c(100, 200, 300)) +
    labs(title = "Median survey day", y = "Day of year", x = "Year") +
    theme(legend.position = "none")
poster_temp <- ts_temp +
    scale_x_continuous(breaks = c(1970, 1990, 2010)) +
    labs(title = "Median bottom temperature", y = "°C", x = "Year") +
    theme(legend.position = "right")
poster_map <- poster_map + theme(legend.position = "none")
# Shared text sizes only (no legend settings here, so each panel keeps its own legend choice above)
poster_fig1 <- (poster_map / (poster_ts | poster_temp)) +
    plot_layout(heights = c(2.3, 1)) &
    theme(
        text = element_text(size = 22),
        axis.text = element_text(size = 18),
        strip.text = element_text(size = 20),
        plot.title = element_text(size = 20, face = "bold")
    )
ggsave(here::here("Figures/Poster/Fig1_SurveyMap_poster.png"), poster_fig1, width = 10.5, height = 7.5, units = "in", dpi = 300)



