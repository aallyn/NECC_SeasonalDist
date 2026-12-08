#####
## Supplemental species figures: center of biomass maps by decade, center of latitude by season, and predicted seasonal distance
## (layout and styling from Carly Lovas's version of this script)
#####

# Libraries ----
library(tidyverse)
library(patchwork)
library(here)
library(gmRi)
library(sf)

# Data ----
# Seasonal centers of biomass (avg_lat/avg_lon by species, year, season); generated in 02_SeasonalDistMetrics.R
dat <- read_rds(here("Data", "seasonal_dist_withnas.rds")) |>
    mutate(comname = ifelse(comname == "lanternfish (unclassified)", "lanternfish", comname)) |>
    filter(!is.na(avg_lat)) |>
    mutate(decade = 10 * year %/% 10)

# Species-level predicted seasonal distance (median and 95% CI); generated in 04_BayesSeasonalDistDiffMods.R
nd <- read_rds(here("Results", "seasonal_dist_predictions_species.rds"))

usa <- rnaturalearth::ne_states(country = "united states of america", returnclass = "sf")
can <- rnaturalearth::ne_states(country = "canada", returnclass = "sf")

season_cols <- c(Fall = unname(gmri_cols()["gmri blue"]), Spring = unname(gmri_cols()["lv orange"]))
dist_col <- unname(gmri_cols()["climate change red"])

theme_supp <- function() {
    theme(
        axis.title = element_blank(),
        legend.position = "bottom",
        legend.box = "vertical",
        strip.background = element_blank(),
        strip.text = element_text(hjust = 0, face = "plain", size = 10),
        plot.title = element_text(face = "bold"),
        panel.grid.major = element_line(color = "#535353", linewidth = 0.1, linetype = 3),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        panel.border = element_rect(fill = "transparent", linetype = 1, linewidth = 0.5, color = "#535353")
    )
}

# Figure for one species ----
make_species_figure <- function(species) {
    x <- dat |> filter(comname == species)
    pred <- nd |> filter(comname == species)

    # Centers of biomass by decade
    map <- ggplot() +
        geom_sf(data = usa, fill = "gray90", color = "#535353", linewidth = 0.15) +
        geom_sf(data = can, fill = "gray90", color = "#535353", linewidth = 0.15) +
        coord_sf(xlim = c(-76, -65), ylim = c(35, 44.575)) + # survey extent, as in Fig 1 (all species centroids fall south of 44N)
        geom_point(data = x, aes(x = avg_lon, y = avg_lat, color = season)) +
        scale_x_continuous(breaks = c(-76, -72, -68)) +
        scale_color_manual(values = season_cols) +
        facet_wrap(~decade, nrow = 2) +
        guides(color = guide_legend(title = "Season")) +
        labs(title = "Center of biomass") +
        theme_bw() + theme_supp()

    # Center of latitude by season, with the seasonal gap each year
    center <- ggplot(data = x) +
        geom_line(aes(x = year, y = avg_lat, group = year), color = dist_col, linetype = 2, alpha = 0.8) +
        geom_point(aes(x = year, y = avg_lat, color = season), alpha = 0.4) +
        geom_smooth(aes(x = year, y = avg_lat, color = season), method = "lm", se = FALSE) +
        scale_y_continuous(labels = ~ paste0(.x, "°N")) +
        scale_color_manual(values = season_cols) +
        guides(color = guide_legend(title = "Season")) +
        labs(title = "Center of latitude") +
        theme_bw() + theme_supp()

    # Predicted distance between seasonal centroids, with the observed distances
    obs <- x |> distinct(year, dist_km)
    dist <- ggplot(pred, aes(x = year, y = ytilda)) +
        geom_ribbon(aes(ymin = .lower, ymax = .upper), fill = dist_col, alpha = 0.15) +
        geom_point(data = obs, aes(x = year, y = dist_km), color = dist_col, size = 2, alpha = 0.8) +
        geom_line(color = dist_col, linewidth = 0.8) +
        labs(title = "Predicted distance between\nseasonal centroids", y = "Distance (km)") +
        theme_bw() + theme_supp() +
        theme(axis.title.y = element_text())

    (map | (center / dist)) +
        plot_layout(widths = c(1.7, 1)) +
        plot_annotation(
            title = str_to_sentence(species),
            tag_levels = "A", # panel letters (Reviewer 2)
            theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
        ) &
        theme(plot.tag = element_text(face = "bold", size = 14))
}

# Save one figure per species ----
dir.create(here("Figures", "Supplemental"), showWarnings = FALSE)
species_list <- sort(unique(dat$comname))
for (sp in species_list) {
    fig <- make_species_figure(sp)
    ggsave(here("Figures", "Supplemental", paste0(sp, " supplemental.png")), fig, width = 13, height = 7.5, dpi = 200)
}

# Poster versions of the two case-study figures (48 x 36 in poster) ----
# Saved at their printed size, so text prints at true point size. Overall title hidden (the poster heading names the species).
dir.create(here("Figures", "Poster"), showWarnings = FALSE)
for (sp in c("alewife", "black sea bass")) {
    fig <- make_species_figure(sp) &
        theme(
            text = element_text(size = 18),
            axis.text = element_text(size = 14),
            strip.text = element_text(size = 16),
            plot.title = element_text(size = 20, face = "bold"),
            legend.text = element_text(size = 16),
            plot.tag = element_blank() # no panel letters on the poster
        )
    # Fewer map ticks so longitude labels don't collide; shorter title so it fits the panel
    fig[[1]] <- fig[[1]] + scale_x_continuous(breaks = c(-74, -68))
    fig[[2]][[2]] <- fig[[2]][[2]] + labs(title = "Seasonal distance")
    fig <- fig + plot_annotation(theme = theme(plot.title = element_blank()))
    ggsave(here("Figures", "Poster", paste0(sp, "_poster.png")), fig, width = 10.5, height = 5.75, dpi = 300)
}

