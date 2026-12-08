#####
## Fitting Bayesian models to changes in seasonal center of latitude (and longitude) over time for each species
#####

# Libraries ----
library(brms)
library(tidyverse)
library(tidybayes)
library(ggrepel)
library(gmRi)

# Set up and data prep ----
fit_mod <- FALSE # TRUE to fit the species models; FALSE to read the saved fits from Results/Fit_Mods/

# Load data with biomass weighted cog lat/lon ----
dat <- readRDS(here::here("Data/seasonal_dist_withnas.rds")) # Generated in 02_SeasonalDistMetrics.R
table(dat$year, dat$season)

# Bring over the difference between seasonal median trawl survey day
survey_day <- readRDS(here::here("Data/trawl_yearday_diff.rds")) |>
    select(year, Fall, Spring) |>
    pivot_longer(c(Fall, Spring), names_to = "season", values_to = "yday") |>
    group_by(season) |>
    mutate(yday_c = as.numeric(scale(yday))) |>   # scaled within season
    ungroup() |>
    select(year, season, yday_c)

dat <- dat |>
    left_join(survey_day, by = c("year", "season"))

# Add in SOE species groups
# species_groupings <- ecodata::species_groupings |>
#   mutate(comname = tolower(COMNAME))
load(here::here("Data/SOE_species_list_24.RData"))
# write_csv(species, here::here("Data/SOE_species_list_24.csv")) # Written (with cleaned names) in 04_BayesSeasonalDistDiffMods.R
species_groupings <- species |>
    tibble() |>
    janitor::clean_names()

soe_24 <- species_groupings |>
    select(comname, soe_24) |>
    mutate(across(where(is.character), tolower)) |>
    filter(comname %in% dat$comname) |>
    distinct()

table(soe_24$soe_24)

# Check for missing
unique(dat$comname)[!unique(dat$comname) %in% soe_24$comname]
add <- data.frame(comname = c("lanternfish (unclassified)", "windowpane flounder"), soe_24 = c("planktivore", "benthivore"))

soe_24 <- bind_rows(soe_24, add)

dat_mod <- dat |>
    left_join(soe_24) |>
    mutate(season = factor(season, levels = c("Fall", "Spring")))
table(dat_mod$soe_24)

# Fix lanternfish to remove "(unclassified)"
dat_mod <- dat_mod |>
    mutate(comname = ifelse(comname == "lanternfish (unclassified)", "lanternfish", comname))

# Same rename in the lookup so later joins on comname (dat_plot) still match
soe_24 <- soe_24 |>
    mutate(comname = ifelse(comname == "lanternfish (unclassified)", "lanternfish", comname))

# Some final naming/tidying
dat_mod <- dat_mod |>
    rename(functional_group = soe_24) |>
    mutate(
        year_fac = factor(year),
        year.cont = (year - mean(year)) / 10, # This converts year (~1970-2023) into a scaled variable where a 1 unit change in the variable represents the shift over 1 decade.
        yday_c = scale(yday_c) # This just scales the delta_year_day variable to that everything is on similar scales.
    )
summary(dat_mod)
t <- dat_mod |> filter(is.na(dist_km))
t

# Model fitting ----
# Going to fit a model to each species
dat_mod <- dat_mod |>
    group_by(comname) |>
    nest()

priors <- c(
  set_prior("normal(0, 5)", class = "b")
)

if (fit_mod) {
    # Compile each model once on one species, then refit to every species with update() (no recompiling)
    base_fit <- brm(
      avg_lat ~ year.cont * season + season:yday_c,
      data = dat_mod$data[[1]],  # any one dataset is fine
      family = gaussian(),
      prior = priors,
      chains = 4,
      cores = 4,
      iter = 5000,
      warmup = 1000,
      control = list(adapt_delta = 0.999, max_treedepth = 15),
      seed = 123
    )

    base_fit_lon <- brm(
      avg_lon ~ year.cont * season + season:yday_c,
      data = dat_mod$data[[1]],  # any one dataset is fine
      family = gaussian(),
      prior = priors,
      chains = 4,
      cores = 4,
      iter = 5000,
      warmup = 1000,
      control = list(adapt_delta = 0.999, max_treedepth = 15),
      seed = 123
    )

    dat_mod <- dat_mod |>
        mutate(
          model_lat = map(data, ~ update(
            base_fit,
            newdata = .x,
            recompile = FALSE
          ))) |>
          mutate(
            model_lon = map(data, ~ update(
              base_fit_lon,
              newdata = .x,
              recompile = FALSE
            )))
    write_rds(dat_mod, here::here("Results/Fit_Mods/seasonal_centroid_models_nas.rds"), compress = "gz")
} else {
    dat_mod <- readRDS(here::here("Results/Fit_Mods/seasonal_centroid_models_nas.rds"))
}

# Summarize Results ----
# Results summary
# Step 1: Extract draws
dat_mod <- dat_mod %>%
    mutate(
        draws_lat = map(model_lat, ~ .x %>%
            spread_draws(b_year.cont, `b_year.cont:seasonSpring`) %>%
            mutate(
                fall_trend = b_year.cont,
                spring_trend = b_year.cont + `b_year.cont:seasonSpring`,
                gap_change = fall_trend - spring_trend
            ))
    )


# Summarize credible intervals
# Step 2: Summarize draws with posterior intervals
dat_mod <- dat_mod %>%
    mutate(
        summary_lat = map(draws_lat, ~ .x %>%
            summarise(
                fall_mean = mean(fall_trend),
                fall_lower = quantile(fall_trend, 0.025),
                fall_upper = quantile(fall_trend, 0.975),
                spring_mean = mean(spring_trend),
                spring_lower = quantile(spring_trend, 0.025),
                spring_upper = quantile(spring_trend, 0.975),
                gap_mean = mean(gap_change),
                gap_lower = quantile(gap_change, 0.025),
                gap_upper = quantile(gap_change, 0.975)
            ))
    )

# Classify (criteria in Table 1; 95% credible intervals)
dat_mod <- dat_mod %>%
    mutate(
        gap_mean = map_dbl(summary_lat, "gap_mean"),
        fall_ci_excludes_0 = map_lgl(summary_lat, ~ .x$fall_lower > 0 | .x$fall_upper < 0),
        spring_ci_excludes_0 = map_lgl(summary_lat, ~ .x$spring_lower > 0 | .x$spring_upper < 0),
        gap_ci_excludes_0 = map_lgl(summary_lat, ~ .x$gap_lower > 0 | .x$gap_upper < 0),
        shift_pattern = case_when(
            !fall_ci_excludes_0 & !spring_ci_excludes_0 ~ "Stable",
            # Marching: BOTH moving AND gap includes zero
            fall_ci_excludes_0 & spring_ci_excludes_0 & !gap_ci_excludes_0 ~ "Marching",
            # Converging: gap is negative (spring faster than fall)
            gap_ci_excludes_0 & gap_mean < 0 ~ "Converging",
            # Diverging: gap is positive (fall faster than spring)
            gap_ci_excludes_0 & gap_mean > 0 ~ "Diverging",
            # Only one season moving and the gap includes zero
            TRUE ~ "Unclear"
        ),
        Mechanism = case_when(
            !fall_ci_excludes_0 & spring_ci_excludes_0 ~ "Spring moving only",
            fall_ci_excludes_0 & !spring_ci_excludes_0 ~ "Fall moving only",
            fall_ci_excludes_0 & spring_ci_excludes_0 ~ "Both moving",
            TRUE ~ "Neither moving"
        )
    )

# Unnest and Plot
dat_plot <- dat_mod %>%
    select(comname, summary_lat, shift_pattern, Mechanism) %>%
    unnest(summary_lat) |>
    left_join(soe_24)

dat_plot <- dat_plot %>%
    mutate(
        shift_pattern = factor(shift_pattern, levels = c("Marching", "Converging", "Diverging", "Stable", "Unclear")),
        Mechanism = factor(Mechanism, levels = c("Both moving", "Fall moving only", "Spring moving only", "Neither moving"))
    )

# Work on soe_24_clean labels
dat_plot <- dat_plot %>%
    mutate(
        `Feeding Guild` = case_when(
            soe_24 == "planktivore" ~ "Planktivore",
            soe_24 == "piscivore" ~ "Piscivore",
            soe_24 == "benthivore" ~ "Benthivore"
        )
    )


# save it for later
write_csv(dat_plot, here::here("Results/seasonal_centroid_mod_summary_nas.csv"))

# Create formatted results table
results_table <- dat_plot %>%
    mutate(
        `Fall mean (LCI - UCI)` = sprintf("%.2f (%.2f - %.2f)", fall_mean, fall_lower, fall_upper),
        `Spring mean (LCI - UCI)` = sprintf("%.2f (%.2f - %.2f)", spring_mean, spring_lower, spring_upper),
        `Fall - Spring Difference (LCI - UCI)` = sprintf("%.2f (%.2f - %.2f)", gap_mean, gap_lower, gap_upper)
    ) %>%
    select(
        `Feeding Guild`,
        Species = comname,
        `Fall mean (LCI - UCI)`,
        `Spring mean (LCI - UCI)`,
        `Fall - Spring Difference (LCI - UCI)`,
        `Shift Pattern` = shift_pattern,
        Mechanism
    ) %>%
    arrange(`Feeding Guild`, Species)

# Save formatted table
write_csv(results_table, here::here("Results/seasonal_centroid_results_formatted_nas.csv"))

# Table 2: styled latitude results table (HTML + PNG) ----
# Adds scientific names (Data/sppclass.csv), sentence-case species, and groups rows by feeding guild
sci_names <- readr::read_csv(here::here("Data/sppclass.csv"), col_types = readr::cols()) |>
    janitor::clean_names() |>
    transmute(comname = str_to_lower(common_name), scientific_name = str_to_sentence(scientific_name)) |>
    mutate(comname = ifelse(comname == "lanternfish (unclassified)", "lanternfish", comname)) |> # same rename as dat_mod
    distinct(comname, .keep_all = TRUE)

table2 <- results_table |>
    mutate(comname = Species) |>
    left_join(sci_names, by = "comname") |>
    mutate(
        Species = ifelse(comname == "lanternfish", "Lanternfish (unclassified)", str_to_sentence(comname)),
        `Shift Pattern` = as.character(`Shift Pattern`),
        Mechanism = as.character(Mechanism)
    ) |>
    arrange(`Feeding Guild`, comname) |>
    select(`Feeding Guild`, Species, `Scientific name` = scientific_name, everything(), -comname)
stopifnot(nrow(table2) == 42, !anyNA(table2$`Scientific name`))
write_csv(table2, here::here("Results/Table2_seasonal_centroid_results.csv"))

# Build the HTML by hand to control the styling: no fills, light grey rules between guilds, italic scientific names
table2_html <- local({
    cell <- function(x, tag = "td", class = NULL) {
        sprintf("<%s%s>%s</%s>", tag, if (is.null(class)) "" else paste0(' class="', class, '"'), x, tag)
    }
    hdr <- paste0("<tr>", paste(cell(c("", names(table2)[-1]), "th"), collapse = ""), "</tr>")
    rows <- map_chr(seq_len(nrow(table2)), function(i) {
        r <- table2[i, ]
        first <- i == 1 || table2$`Feeding Guild`[i] != table2$`Feeding Guild`[i - 1]
        paste0(
            "<tr", if (first && i > 1) ' class="grp"' else "", ">",
            cell(if (first) r$`Feeding Guild` else ""),
            cell(r$Species),
            cell(r$`Scientific name`, class = "sci"),
            paste(map_chr(unlist(r[4:8]), cell), collapse = ""),
            "</tr>"
        )
    })
    paste0(
        '<!DOCTYPE html><html><head><meta charset="utf-8"><style>
        body { margin: 0; padding: 12px; background: white; }
        table { border-collapse: collapse; font-family: "Avenir Next", Avenir, "Helvetica Neue", Arial, sans-serif; font-size: 13px; color: #333; }
        th { text-align: left; font-weight: 600; padding: 5px 6px; border-top: 1px solid #d3d3d3; border-bottom: 1px solid #d3d3d3; white-space: nowrap; }
        td { padding: 5px 6px; white-space: nowrap; }
        tr.grp td { border-top: 1px solid #d3d3d3; }
        tr:last-child td { border-bottom: 1px solid #d3d3d3; }
        td.sci { font-style: italic; }
        </style></head><body><table>', hdr, paste(rows, collapse = "\n"), "</table></body></html>"
    )
})
html_path <- here::here("Results/Table2_seasonal_centroid_results.html")
writeLines(table2_html, html_path)

# PNG screenshot of the table via headless Chrome
b <- chromote::ChromoteSession$new(width = 1400, height = 1200)
b$Page$navigate(paste0("file://", html_path))
Sys.sleep(1)
b$screenshot(here::here("Figures/Table2_seasonal_centroid_results.png"), selector = "table", scale = 3)
b$close()

# Longitude trends (supplement) ----
# Same summary and classification as latitude, applied to the longitude models. Longitude is in degrees west
# (negative), so a positive slope is an EASTWARD shift.
lon_summ <- dat_mod %>%
    ungroup() %>%
    select(comname, model_lon) %>%
    mutate(
        summary_lon = map(model_lon, ~ .x %>%
            spread_draws(b_year.cont, `b_year.cont:seasonSpring`) %>%
            mutate(
                fall_trend = b_year.cont,
                spring_trend = b_year.cont + `b_year.cont:seasonSpring`,
                gap_change = fall_trend - spring_trend
            ) %>%
            summarise(
                fall_mean = mean(fall_trend), fall_lower = quantile(fall_trend, 0.025), fall_upper = quantile(fall_trend, 0.975),
                spring_mean = mean(spring_trend), spring_lower = quantile(spring_trend, 0.025), spring_upper = quantile(spring_trend, 0.975),
                gap_mean = mean(gap_change), gap_lower = quantile(gap_change, 0.025), gap_upper = quantile(gap_change, 0.975)
            ))
    ) %>%
    select(-model_lon) %>%
    unnest(summary_lon) %>%
    mutate(
        fall_ci_excludes_0 = fall_lower > 0 | fall_upper < 0,
        spring_ci_excludes_0 = spring_lower > 0 | spring_upper < 0,
        gap_ci_excludes_0 = gap_lower > 0 | gap_upper < 0,
        shift_pattern = case_when(
            !fall_ci_excludes_0 & !spring_ci_excludes_0 ~ "Stable",
            fall_ci_excludes_0 & spring_ci_excludes_0 & !gap_ci_excludes_0 ~ "Marching",
            gap_ci_excludes_0 & gap_mean < 0 ~ "Converging",
            gap_ci_excludes_0 & gap_mean > 0 ~ "Diverging",
            TRUE ~ "Unclear"
        ),
        Mechanism = case_when(
            !fall_ci_excludes_0 & spring_ci_excludes_0 ~ "Spring moving only",
            fall_ci_excludes_0 & !spring_ci_excludes_0 ~ "Fall moving only",
            fall_ci_excludes_0 & spring_ci_excludes_0 ~ "Both moving",
            TRUE ~ "Neither moving"
        ),
        shift_pattern = factor(shift_pattern, levels = c("Marching", "Converging", "Diverging", "Stable", "Unclear")),
        Mechanism = factor(Mechanism, levels = c("Both moving", "Fall moving only", "Spring moving only", "Neither moving"))
    ) %>%
    left_join(soe_24, by = "comname") %>%
    mutate(`Feeding Guild` = str_to_title(soe_24))

lon_table <- lon_summ %>%
    mutate(
        `Fall mean (LCI - UCI)` = sprintf("%.2f (%.2f - %.2f)", fall_mean, fall_lower, fall_upper),
        `Spring mean (LCI - UCI)` = sprintf("%.2f (%.2f - %.2f)", spring_mean, spring_lower, spring_upper),
        `Fall - Spring Difference (LCI - UCI)` = sprintf("%.2f (%.2f - %.2f)", gap_mean, gap_lower, gap_upper)
    ) %>%
    select(
        `Feeding Guild`, Species = comname,
        `Fall mean (LCI - UCI)`, `Spring mean (LCI - UCI)`, `Fall - Spring Difference (LCI - UCI)`,
        `Shift Pattern` = shift_pattern, Mechanism
    ) %>%
    arrange(`Feeding Guild`, Species)
write_csv(lon_table, here::here("Results/seasonal_centroid_results_formatted_lon.csv"))

# Results 3.1 summaries: how many species show a longitudinal trend, which direction, and does it go with latitude?
lon_vs_lat <- lon_summ %>%
    select(comname, lon_fall = fall_mean, lon_spring = spring_mean, lon_fall_sig = fall_ci_excludes_0, lon_spring_sig = spring_ci_excludes_0) %>%
    left_join(
        dat_plot %>% transmute(comname, lat_fall = fall_mean, lat_spring = spring_mean,
            lat_fall_sig = fall_lower > 0 | fall_upper < 0, lat_spring_sig = spring_lower > 0 | spring_upper < 0),
        by = "comname"
    )
cat("Species with a longitude trend in at least one season:", sum(lon_vs_lat$lon_fall_sig | lon_vs_lat$lon_spring_sig), "of", nrow(lon_vs_lat), "\n")
cat("  Fall:", sum(lon_vs_lat$lon_fall_sig), "(east", sum(lon_vs_lat$lon_fall_sig & lon_vs_lat$lon_fall > 0), ", west", sum(lon_vs_lat$lon_fall_sig & lon_vs_lat$lon_fall < 0), ")\n")
cat("  Spring:", sum(lon_vs_lat$lon_spring_sig), "(east", sum(lon_vs_lat$lon_spring_sig & lon_vs_lat$lon_spring > 0), ", west", sum(lon_vs_lat$lon_spring_sig & lon_vs_lat$lon_spring < 0), ")\n")
# Species where a significant season-specific longitude trend is eastward AND the same season's latitude trend is significantly northward
cat("Significant eastward lon with significant northward lat, Fall:", sum(lon_vs_lat$lon_fall_sig & lon_vs_lat$lon_fall > 0 & lon_vs_lat$lat_fall_sig & lon_vs_lat$lat_fall > 0), "\n")
cat("Significant eastward lon with significant northward lat, Spring:", sum(lon_vs_lat$lon_spring_sig & lon_vs_lat$lon_spring > 0 & lon_vs_lat$lat_spring_sig & lon_vs_lat$lat_spring > 0), "\n")
cat("Correlation of lon and lat trends across species, Fall:", round(cor(lon_vs_lat$lon_fall, lon_vs_lat$lat_fall), 2), " Spring:", round(cor(lon_vs_lat$lon_spring, lon_vs_lat$lat_spring), 2), "\n")


results_table<- read_csv(here::here("Results/seasonal_centroid_results_formatted_nas.csv")) |>
  janitor::clean_names()

results_table |>
  group_by(feeding_guild) |>
  summarise(
    n = n(),
    spring_mean = mean(as.numeric(str_extract(spring_mean_lci_uci, "^[^ ]+"))),
    fall_mean   = mean(as.numeric(str_extract(fall_mean_lci_uci,   "^[^ ]+")))
  )


# Key summaries by group
shift_summ<- results_table |>
    group_by(shift_pattern) |>
    summarise(n = n())  

shift_mech_summ<- results_table |>
    ungroup() |>
    summarise(.by = c(shift_pattern, mechanism), n = n())
shift_mech_summ

# Shifts by functional group with per-group counts and percentages
shift_group_summ<- results_table |>
    ungroup() |>
    summarise(.by = c(shift_pattern, feeding_guild), n = n()) |>
    group_by(feeding_guild) |>
    mutate(percent = n / sum(n) * 100)
shift_group_summ

# Figure style used in the submitted paper: gmRi palette for Mechanism and the group figure theme
mech_cols <- c(
    "Both moving" = unname(gmri_cols()["ecosystems cyan"]),
    "Fall moving only" = unname(gmri_cols()["gmri blue"]),
    "Spring moving only" = unname(gmri_cols()["lv orange"]),
    "Neither moving" = unname(gmri_cols()["seafood purple"])
)
theme_seasonal <- function(base_size = 18) {
    theme_minimal(base_size = base_size) +
        theme(
            strip.text = element_text(hjust = 0, face = "bold"),
            panel.grid.major = element_line(color = "#535353", linewidth = 0.1, linetype = 3),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(fill = "transparent", linetype = 1, linewidth = 0.5, color = "#535353")
        )
}

ggplot(dat_plot, aes(x = fall_mean, y = spring_mean, color = Mechanism, shape = `Feeding Guild`)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "black") +
    geom_errorbar(aes(ymin = spring_lower, ymax = spring_upper), alpha = 0.4) +
    geom_errorbarh(aes(xmin = fall_lower, xmax = fall_upper), alpha = 0.4) +
    geom_point(size = 2.5) +
    facet_wrap(~shift_pattern, nrow = 2) +
    coord_equal() +
    labs(
        x = "Fall trend (°latitude/decade)",
        y = "Spring trend (°latitude/decade)",
        title = "Seasonal centroid shift patterns by species",
        subtitle = "With 95% credible intervals"
    ) +
    scale_color_manual(values = mech_cols) +
    theme_seasonal()
ggsave(here::here("Figures/SpeciesSeasonalTrends.jpg"), width = 15, height = 8, dpi = 300)

# Figure 2: highlighting the case-study species
dat_plot$alpha_highlight <- ifelse(dat_plot$comname %in% c("alewife", "black sea bass"), 1, 0.6)

label_data <- subset(dat_plot, comname %in% c("alewife", "black sea bass"))

# Manually set label positions - adjust these coordinates as needed
label_data$label_x <- ifelse(label_data$comname == "alewife",
                              0.35,  # alewife x position
                              0)  # black sea bass x position
label_data$label_y <- ifelse(label_data$comname == "alewife",
                              0.6,   # alewife y position
                              0.59)   # black sea bass y position


# Sample sizes for Figure 2 (Reviewer 2): species per redistribution pattern (facet labels) and per feeding guild (legend)
pattern_n <- dat_plot |> ungroup() |> dplyr::count(shift_pattern)
pattern_labs <- setNames(paste0(pattern_n$shift_pattern, " (n = ", pattern_n$n, ")"), pattern_n$shift_pattern)
guild_n <- dat_plot |> ungroup() |> dplyr::count(`Feeding Guild`)
guild_labs <- setNames(paste0(guild_n$`Feeding Guild`, " (n = ", guild_n$n, ")"), guild_n$`Feeding Guild`)

out<- ggplot(dat_plot, aes(x = fall_mean, y = spring_mean, color = Mechanism, shape = `Feeding Guild`, alpha = alpha_highlight)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "black", linewidth = 0.4) +
    geom_errorbar(aes(ymin = spring_lower, ymax = spring_upper)) +
    geom_errorbarh(aes(xmin = fall_lower, xmax = fall_upper)) +
    geom_point(data = subset(dat_plot, comname %in% c("alewife", "black sea bass")),
               size = 3.5, color = "black") +
    geom_point(fill = NA, size = 2.5, stroke = 0.8) +
    ggrepel::geom_text_repel(
        data = label_data,
        aes(label = str_to_sentence(comname), x = label_x, y = label_y),
        size = 5,
        max.overlaps = 20,
        segment.color = "gray40",
        box.padding = 0.4,
        force = 0,
        force_pull = 0,
        show.legend = FALSE
    ) +
    facet_wrap(~shift_pattern, nrow = 2, labeller = as_labeller(pattern_labs)) +
    coord_equal() +
    labs(
        x = "Fall trend (°latitude/decade)",
        y = "Spring trend (°latitude/decade)"
    ) +
    scale_shape_manual(values = c("Benthivore" = 21, "Piscivore" = 22, "Planktivore" = 24), labels = guild_labs) +
    scale_alpha_identity() +
    scale_color_manual(values = mech_cols) +
    theme_seasonal() +
    theme(panel.grid.major = element_blank()) # no gridlines (Reviewer 2)
out
ggsave(here::here("Figures/Fig2_SpeciesSeasonalTrends_CaseStudies.jpg"), out, width = 11, height = 8, dpi = 300)

# Poster version (48 x 36 in poster) ----
# Saved at its printed size, so text prints at true point size.
dir.create(here::here("Figures/Poster"), showWarnings = FALSE)
out_poster <- out + theme_seasonal(base_size = 24) +
    theme(
        axis.text = element_text(size = 16),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 18)
    )
# Species labels at ~14 pt so "Black sea bass" stays inside its panel (note: layers are shared by reference with `out`, which is already saved above)
for (i in seq_along(out_poster$layers)) {
    if (inherits(out_poster$layers[[i]]$geom, "GeomTextRepel")) out_poster$layers[[i]]$aes_params$size <- 5
}
ggsave(here::here("Figures/Poster/SpeciesSeasonalTrends_CaseStudies_poster.png"), out_poster, width = 10.5, height = 6.5, dpi = 300)
