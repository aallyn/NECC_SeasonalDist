#####
## Survey sampling coverage: is the mean tow location stable over time?
#####

# Libraries ----
library(tidyverse)
library(patchwork)

# Data ----
dat <- readRDS(here::here("Data/dat_clean.rds")) # Generated in 01_DataPrep.R

# Unique tows (dat has one row per tow x species)
tows <- dat |>
    distinct(id, year, season, lat, lon)

# Mean tow location by year and season ----
loc_ts <- tows |>
    group_by(season, year) |>
    summarise(n_tows = n(), mean_lat = mean(lat), mean_lon = mean(lon), .groups = "drop") |>
    pivot_longer(c(mean_lat, mean_lon), names_to = "var", values_to = "value") |>
    mutate(var = recode(var, mean_lat = "Mean latitude (°N)", mean_lon = "Mean longitude (°, negative = west)"))

# Linear trends by season and variable (slope reported per decade)
loc_trends <- loc_ts |>
    group_by(season, var) |>
    group_modify(~ {
        m <- lm(value ~ year, data = .x)
        ci <- confint(m)["year", ]
        tibble(
            slope_per_decade = coef(m)["year"] * 10,
            lci = ci[1] * 10,
            uci = ci[2] * 10,
            p = summary(m)$coefficients["year", 4]
        )
    }) |>
    ungroup()
loc_trends

write_csv(loc_trends, here::here("Results/sampling_location_trends.csv"))
write_csv(loc_ts, here::here("Results/sampling_location_timeseries.csv"))

# Plot ----
ggplot(loc_ts, aes(x = year, y = value, color = season)) +
    geom_point() +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.15) +
    facet_wrap(~var, scales = "free_y", ncol = 1) +
    labs(x = "Year", y = NULL, color = "Season") +
    theme_bw()
ggsave(here::here("Figures/SamplingLocation_trends.png"), width = 8, height = 7, dpi = 300)
