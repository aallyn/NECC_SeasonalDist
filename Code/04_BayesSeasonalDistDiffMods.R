#####
## Fitting Bayesian Hierarchical Models to Species Seasonal Distance Differences by Functional Group
#####

# Libraries ----
library(brms)
library(tidyverse)
library(tidybayes)
library(posterior)
library(ggrepel)
library(patchwork)
library(gmRi)

# Set up and data prep ----
fit <- FALSE # TRUE to fit the model (about an hour); FALSE to read the saved fit from Results/Fit_Mods/

# Load seasonal distance data ----
dat <- readRDS(here::here("Data/seasonal_dist_withnas.rds")) # Generated in 02_SeasonalDistMetrics.R

# Input has one row per species x year x season, with the distance repeated in both seasons; keep one row per species x year
dat <- dat |>
    distinct(comname, year, dist_km)

# Bring over the difference between seasonal median trawl survey day
delta_year_day <- readRDS(here::here("Data/trawl_yearday_diff.rds")) |>
    select(year, delta_year_day)

dat <- dat |>
    left_join(delta_year_day)

# Add in SOE species groups
# species_groupings <- ecodata::species_groupings |>
#   mutate(comname = tolower(COMNAME))
load(here::here("Data/SOE_species_list_24.RData"))
species_groupings <- species |>
    tibble() |>
    janitor::clean_names()

# Write this out for future use
write.csv(species_groupings, here::here("Data/SOE_species_list_24.csv"), row.names = FALSE)

soe_24 <- species_groupings |>
    select(comname, soe_24) |>
    mutate(across(where(is.character), tolower)) |>
    filter(comname %in% dat$comname) |>
    distinct()

# Species missing a SOE guild
unique(dat$comname)[!unique(dat$comname) %in% soe_24$comname]
add <- data.frame(comname = c("lanternfish (unclassified)", "windowpane flounder"), soe_24 = c("planktivore", "benthivore"))

soe_24 <- bind_rows(soe_24, add)

dat_mod <- dat |>
    left_join(soe_24)

# Fix lanternfish to remove "(unclassified)"
dat_mod <- dat_mod |>
    mutate(comname = ifelse(comname == "lanternfish (unclassified)", "lanternfish", comname))   

# Some final naming/tidying
dat_mod <- dat_mod |>
    rename(functional_group = soe_24) |>
    mutate(
        year_fac = factor(year),
        year.cont = (year - mean(year)) / 10, # This converts year (~1970-2023) into a scaled variable where a 1 unit change in the variable represents the shift over 1 decade.
        delta_year_day = scale(delta_year_day) # This just scales the delta_year_day variable to that everything is on similar scales.
    )
summary(dat_mod)
t <- dat_mod |> filter(is.na(dist_km))
t

# Model fitting ----

priors <- c(
  # Population-level
  prior(normal(0, 5), class = "b")
)

get_prior(dist_km ~ delta_year_day + (year.cont | functional_group / comname),
          data = dat_mod,
          #family = Gamma(link = "log"),
          family = lognormal(link = "identity"))

if (fit) { # Fit the model using brms (takes about an hour on my computer)
    mod_brms <- brm(
        dist_km ~ delta_year_day + (year.cont | functional_group / comname),
        data = dat_mod,
        #family = Gamma(link = "log"),
        family = lognormal(link = "identity"),
        prior = priors,
        chains = 4, # Number of MCMC chains (adjust based on your computational resources)
        cores = 4, # Number of cores (adjust as needed)
        iter = 5000, # Number of iterations per chain
        warmup = 2000, # Number of warmup iterations
        # sample_prior = "only",
        control = list(adapt_delta = 0.999, max_treedepth = 15)
    )

    write_rds(mod_brms, file = here::here("Results/Fit_Mods/seasonal_dist_brms_nas.rds"), compress = "gz") # Write out the model file to disk.
} else {
    mod_brms <- readRDS(here::here("Results/Fit_Mods/seasonal_dist_brms_nas.rds")) # Read in the model if you don't want to run it.
}

prior_summary(mod_brms) # This is the summary of the priors for the model.

mod_brms # There are still a few divergent transitions that I wasn't able to get rid of. Its possible that adjusting the priors might help, but that seems like quite a bit of work. I would advocate for running with this model for now.

pp_check(mod_brms, ndraws = 100) # seems reasonable to me!
# shinystan::launch_shinystan(mod_brms) # Opens a GUI to interrogate the model (interactive use only)

# Shared vs species-level variance ----
d <- as_draws_df(mod_brms)

sd_g <- d$`sd_functional_group__year.cont`
sd_s <- d$`sd_functional_group:comname__year.cont`
prop_g <- sd_g^2 / (sd_g^2 + sd_s^2)

summarise_draws(
  tibble(sd_guild = sd_g, sd_species = sd_s, prop_guild = prop_g),
  median, ~quantile(.x, c(0.025, 0.975))
)

# Model slopes
fg_slopes <- mod_brms |>
    spread_draws(r_functional_group[fg, param]) |>
    filter(param == "year.cont") |>
    mutate(pct_change = (exp(r_functional_group) - 1) * 100) |>
    group_by(fg) |>
    median_qi(pct_change, .width = c(0.75, 0.95))
fg_slopes
write.csv(fg_slopes, here::here("Results/seasonal_dist_fg_slopes.csv"), row.names = FALSE)

# Model predictions ----
# Housekeeping to generate the new data to predict on
formerge <- dat_mod |>
    distinct(comname, functional_group) |>
    mutate(feeding_guild = str_to_lower(functional_group))

nd <- expand.grid(
    delta_year_day = mean(dat_mod$delta_year_day, na.rm = T),
    year = unique(dat_mod$year),
    # functional_group = unique(df$functional_group),
    comname = unique(dat_mod$comname),
    stringsAsFactors = FALSE # keep names as character so brms matches groups by name, not factor position
) |>
    mutate(
        year.cont = (year - mean(year)) / 10,
        year_fac = as.character(year)
    ) |>
    left_join(formerge) # all this is just generating a data frame to predict on.

predictions <- posterior_epred(mod_brms, newdata = nd, re.form = NULL) # Here we are using the model to generate predictions. Specifically, this will generate LINEAR predictions and will have smaller variance that posterior_predict(), because the variance is only based on the uncertainty in the expected value of the posterior predictive distribution. The residual error is ignored. For true posterior PREDICTIVE intervals we could use posterior_predict(). re.form = NULL ensures that the model accounts for ALL levels of uncertainly, e.g. uncertainly due to both fixed and random effects.

# predictions[1:10, 1:10] # gut check on structure
nd$ytilda <- apply(predictions, MARGIN = 2, median) # This code just extracts the median and 95% CI's for each value of year in the new data.
nd$.lower <- apply(predictions, 2, quantile, 0.025)
nd$.upper <- apply(predictions, 2, quantile, 0.975)

species_ids <- nd %>%
    distinct(comname) %>%
    arrange(comname) %>%
    mutate(species_id = row_number())
nd <- nd %>% left_join(species_ids, by = "comname")

# Save the species-level predictions (median and 95% CI by species and year) for the supplemental species figures in 06_Supplemental_Figures.R
saveRDS(nd, here::here("Results/seasonal_dist_predictions_species.rds"))

label_df <- nd %>%
    group_by(comname, species_id, functional_group) %>%
    filter(year == max(year)) %>%
    ungroup()

# The first predictive data frame was based at the species level. Here we build on that only focused on the higher level of the heirarchy -- the functional group level.
nd2 <- expand.grid(
    delta_year_day = mean(dat_mod$delta_year_day, na.rm = T),
    year = unique(dat_mod$year),
    functional_group = unique(dat_mod$functional_group),
    stringsAsFactors = FALSE # keep names as character so brms matches groups by name, not factor position
) %>%
    mutate(
        year.cont = (year - mean(year)) / 10,
        year_fac = as.character(year)
    )

predictions <- posterior_epred(mod_brms, newdata = nd2, re.form = ~ (year.cont | functional_group)) # Here we generate the prediction BUT we specifically estimate them based on the random slope and intercept of functional group NOT the species level variances.

nd2$ytilda <- apply(predictions, MARGIN = 2, median) # Same housekeeping to get medians and CI's.
nd2$.lower <- apply(predictions, 2, quantile, 0.025)
nd2$.upper <- apply(predictions, 2, quantile, 0.975)

# Figures: feeding guild and species trends in seasonal distance ----
# Nicer species and functional group names for plotting
tidy_guild <- function(x) {
    factor(str_to_sentence(x), levels = c("Benthivore", "Piscivore", "Planktivore"))
}
guild_cols <- c(
    Benthivore = unname(gmri_cols()["dark blue"]),
    Piscivore = unname(gmri_cols()["warm yellow"]),
    Planktivore = unname(gmri_cols()["moss green"])
)

dat_mod <- dat_mod |> mutate(comname = str_to_sentence(comname), functional_group = tidy_guild(functional_group))
nd <- nd |> mutate(comname = str_to_sentence(comname), functional_group = tidy_guild(functional_group))
nd2 <- nd2 |> mutate(functional_group = tidy_guild(functional_group))
label_df <- label_df |> mutate(comname = str_to_sentence(comname), functional_group = tidy_guild(functional_group))

# Guild trends with numbered species labels
labeled_plot <- ggplot(nd, aes(x = year, y = ytilda)) +
    geom_line(data = nd2, aes(x = year, y = ytilda, color = functional_group), linewidth = 1) +
    geom_ribbon(data = nd2, aes(x = year, y = ytilda, ymin = .lower, ymax = .upper, fill = functional_group), alpha = 0.1, show.legend = FALSE) +
    geom_line(aes(group = comname), color = "dark gray", show.legend = F) +
    geom_text_repel(
        data = label_df,
        aes(label = species_id),
        hjust = 0, # left-aligned
        direction = "y", # repel vertically
        nudge_x = 5, # push labels outside plot area
        size = 4,
        segment.color = "grey20",
        max.overlaps = 12,
        segment.color = "black",
        segment.linetype = "dotted", # 👈 controls the line style
        segment.size = 0.3
    ) +
    scale_color_manual(name = "Feeding guild", values = c("#66c2a5", "#fc8d62", "#8da0cb")) +
    facet_wrap(~functional_group) +
    theme_bw() +
    labs(y = "Predicted distance between seasonal centroids (km)", x = "") +
    coord_cartesian(xlim = c(1970, 2025), clip = "off") + # 🔑 allows labels to go outside the panel
    theme(plot.margin = margin(5.5, 50, 5.5, 5.5)) # 👈 adds right margin space

label_df <- label_df |>
    mutate(label_plot = paste0(species_id, ": ", comname)) |>
    group_by(functional_group) |>
    arrange(ytilda, .by_group = TRUE) |> # or arrange(ytilda) for ascending
    mutate(y_pos = row_number()) |>
    ungroup()

label_table <- ggplot(label_df, aes(x = 1, y = y_pos)) +
    geom_text(aes(label = label_plot), hjust = 1, size = 3.2) +
    facet_wrap(~functional_group, scales = "free_y") +
    coord_cartesian(clip = "off") +
    theme_minimal() +
    theme(
        legend.position = "none",
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(5.5, 5.5, 5.5, 5.5),
        strip.text = element_blank()
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0))) # pull text to left

out <- labeled_plot / label_table + plot_layout(heights = c(1, 0.5))
ggsave(here::here("Figures/FG_temporaltrends_WithLabels.png"), out, width = 11, height = 11, dpi = 300)

# Figure 5: guild trends without species labels (gmRi guild colors, light gray species lines, bold left-aligned panel titles)
# Number of species per guild for the panel titles (Reviewer 2)
guild_n_sp <- nd |> ungroup() |> distinct(functional_group, comname) |> dplyr::count(functional_group)
guild_n_labs <- setNames(paste0(guild_n_sp$functional_group, " (n = ", guild_n_sp$n, ")"), guild_n_sp$functional_group)

no_label_plot <- ggplot(nd, aes(x = year, y = ytilda)) +
    geom_line(aes(group = comname), color = "gray70", alpha = 0.7, show.legend = FALSE) +
    geom_ribbon(data = nd2, aes(x = year, y = ytilda, ymin = .lower, ymax = .upper, fill = functional_group), alpha = 0.3) +
    geom_line(data = nd2, aes(x = year, y = ytilda, color = functional_group), linewidth = 1.2) +
    scale_fill_manual(name = "Feeding guild", values = guild_cols) +
    scale_color_manual(name = "Feeding guild", values = guild_cols) +
    scale_x_continuous(breaks = seq(1970, 2020, by = 10)) +
    facet_wrap(~functional_group, labeller = as_labeller(guild_n_labs)) +
    labs(y = "Predicted distance between seasonal centroids (km)", x = "") +
    theme_minimal(base_size = 16) +
    theme(
        strip.text = element_text(hjust = 0, face = "bold"),
        panel.grid.major = element_line(color = "#535353", linewidth = 0.1, linetype = 3),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(fill = "transparent", linetype = 1, linewidth = 0.5, color = "#535353"),
        panel.spacing = unit(0.8, "lines")
    )
no_label_plot
ggsave(here::here("Figures/Fig5_FG_temporaltrends_NoLabels.png"), no_label_plot, width = 18, height = 8, dpi = 350 )

# Poster version (48 x 36 in poster) ----
# Saved at its printed size, so text prints at true point size. Legend dropped (panel titles name the guilds).
dir.create(here::here("Figures/Poster"), showWarnings = FALSE)
poster_guild <- no_label_plot +
    scale_x_continuous(breaks = c(1970, 1990, 2010)) +
    labs(y = "Distance between\nseasonal centroids (km)") +
    theme(
        text = element_text(size = 22),
        axis.text = element_text(size = 18),
        strip.text = element_text(size = 22, hjust = 0, face = "bold"),
        legend.position = "none"
    )
ggsave(here::here("Figures/Poster/FG_temporaltrends_poster.png"), poster_guild, width = 10.5, height = 4.5, dpi = 300)



# Species-level panels (Fig 4): same figure as the feeding guild trends, faceted by species with each species' own CI.
# One block per feeding guild, stacked; no padding panels, so block heights follow the number of species rows.
fg_levels <- levels(nd$functional_group)
ncol_sp <- 7

theme_fig4 <- function() {
    theme_minimal(base_size = 14) +
        theme(
            plot.title = element_text(hjust = 0, face = "bold", size = 18),
            strip.text = element_text(hjust = 0, face = "bold", size = 13),
            panel.grid.major = element_line(color = "#535353", linewidth = 0.1, linetype = 3),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(fill = "transparent", linetype = 1, linewidth = 0.4, color = "#b3b3b3")
        )
}

# Species whose 95% CI for the trend in seasonal distance excludes zero (from Results/seasonal_dist_coefplot_total.csv);
# flagged with an asterisk and a heavier trend line (Reviewer 2)
sig_species <- read_csv(here::here("Results/seasonal_dist_coefplot_total.csv"), show_col_types = FALSE) |>
    filter(.width == 0.95, pct_lower > 0 | pct_upper < 0) |>
    pull(species) |>
    str_to_sentence()

plot_list <- setNames(vector("list", length(fg_levels)), fg_levels)
n_rows <- numeric(length(fg_levels))
for (k in seq_along(fg_levels)) {
    fg <- fg_levels[k]
    nd_fg <- nd |>
        filter(functional_group == fg) |>
        mutate(
            sig = comname %in% sig_species,
            comname = factor(comname),
            comname = factor(ifelse(sig, paste0(comname, "*"), as.character(comname)),
                levels = ifelse(levels(comname) %in% sig_species, paste0(levels(comname), "*"), levels(comname)))
        )
    dat_fg <- dat_mod |>
        filter(functional_group == fg) |>
        mutate(comname = ifelse(comname %in% sig_species, paste0(comname, "*"), comname)) |>
        mutate(comname = factor(comname, levels = levels(nd_fg$comname)))
    n_rows[k] <- ceiling(nlevels(nd_fg$comname) / ncol_sp)

    plot_list[[fg]] <- ggplot(nd_fg, aes(x = year, y = ytilda)) +
        geom_point(data = dat_fg, aes(x = year, y = dist_km), color = guild_cols[[fg]], size = 0.75, na.rm = TRUE) +
        geom_ribbon(aes(ymin = .lower, ymax = .upper), fill = guild_cols[[fg]], alpha = 0.3, na.rm = TRUE) +
        geom_line(aes(linewidth = sig), color = guild_cols[[fg]], na.rm = TRUE, show.legend = FALSE) +
        scale_linewidth_manual(values = c(`FALSE` = 0.5, `TRUE` = 1.3)) +
        scale_x_continuous(breaks = seq(from = 1970, to = 2023, by = 20)) +
        ylim(c(0, 700)) +
        facet_wrap(~comname, ncol = ncol_sp) +
        labs(x = "", y = "") +
        ggtitle(paste0(fg, " (n = ", nlevels(nd_fg$comname), ")")) +
        theme_fig4()
}

# Shared y-axis title (Reviewer 2)
fig4_ylab <- wrap_elements(full = grid::textGrob("Distance between seasonal centroids (km)", rot = 90, gp = grid::gpar(fontsize = 16)))
fig4 <- (fig4_ylab | wrap_plots(plot_list, ncol = 1, heights = n_rows + 0.45)) + plot_layout(widths = c(0.025, 1))
fig4
ggsave(here::here("Figures/Fig4_Species_temporaltrends.png"), fig4, width = 20, height = 11, dpi = 300)


# Species-level slopes for Figure 3 ----
# Coef plot: here, I do a little wrangling with the mod_brms posteriors to get at the coefficients (e.g the slope estimate [beta = year.cont*comname]) for the change in seasonal distance OVER TIME for each species nested within functional group.

# Species TOTAL slope = guild slope + species deviation, summed draw by draw.
# The model has no population-level year.cont term, so r_functional_group:comname[..., year.cont] alone is each
# species' DEVIATION from its guild trend; the guild slope r_functional_group[..., year.cont] has to be added back.
guild_draws <- mod_brms %>%
    spread_draws(r_functional_group[fg, param]) %>%
    filter(param == "year.cont") %>%
    ungroup() %>%
    select(.draw, functional_group = fg, beta_guild = r_functional_group)

species_draws <- mod_brms %>%
    spread_draws(`r_functional_group:comname`[fg_species, param]) %>%
    filter(param == "year.cont") %>%
    ungroup() %>%
    separate(fg_species, into = c("functional_group", "species"), sep = "_") %>%
    select(.draw, functional_group, species, beta_dev = `r_functional_group:comname`)

# Guild labels are lowercase in both (they come straight from the model), so a plain join works
total_draws <- species_draws %>%
    left_join(guild_draws, by = c(".draw", "functional_group")) %>%
    mutate(beta_species = beta_guild + beta_dev)
stopifnot(!anyNA(total_draws$beta_guild)) # every species draw found its guild draw

out_table <- total_draws %>%
    group_by(species, functional_group) %>%
    median_qi(beta_species, .width = c(0.75, 0.95)) %>%
    mutate(
        pct_change = (exp(beta_species) - 1) * 100,
        pct_lower  = (exp(.lower) - 1) * 100,
        pct_upper  = (exp(.upper) - 1) * 100
    )

# Common name to sentence case for plotting purposes
out_table <- out_table %>%
    mutate(comname = str_to_sentence(gsub("\\.", " ", species)))

# Average spring-fall distance per species, grouped into short/medium/long (quartile breaks) for the Fig 3 colors
dat <- dat %>%
    mutate(
        comname = str_to_sentence(comname),
        comname = ifelse(comname == "Lanternfish (unclassified)", "Lanternfish", comname)
    )

avg_dist <- dat %>%
    group_by(comname) %>%
    summarize(mean_dist = mean(dist_km, na.rm = TRUE)) |>
    mutate(dist_group = cut(
        mean_dist,
        breaks = quantile(mean_dist, probs = c(0, 0.25, 0.75, 1), na.rm = TRUE),
        include.lowest = TRUE,
        labels = c("Short (0–25%)", "Medium (25–75%)", "Long (75–100%)")
    ))

# Join into slope/interval summary
out_table <- out_table %>%
    left_join(avg_dist) %>%
    mutate(
        species = comname,
        functional_group = tidy_guild(functional_group)
    )

# Save it (holds both 75% and 95% intervals per species)
write.csv(out_table, "Results/seasonal_dist_coefplot_total.csv", row.names = FALSE)

# Figure 3: species-level % change in seasonal distance ----
# Re-read from the CSV so this section can be run on its own without the model
out_table <- read_csv(here::here("Results/seasonal_dist_coefplot_total.csv"))

dist_levels <- c("Short (0–25%)", "Medium (25–75%)", "Long (75–100%)")
out_table <- out_table |>
    mutate(dist_group = factor(dist_group, levels = dist_levels))

# Legend labels from the data (km ranges of species mean spring-fall distance in each group)
dist_labels <- out_table |>
    distinct(species, mean_dist, dist_group) |>
    group_by(dist_group) |>
    summarise(lo = floor(min(mean_dist)), hi = ceiling(max(mean_dist))) |>
    arrange(dist_group) |>
    mutate(label = paste0(c("Short", "Medium", "Long"), " (", lo, " – ", hi, " km)")) |>
    pull(label)
dist_labels

cols <- c("#78c679", "#238443", "#004529") # sequential light to dark green (ColorBrewer YlGn); a hue not used by the Mechanism colors in SpeciesSeasonalTrends

fig3 <- out_table |>
    filter(.width == 0.95) |> # Fig 3 shows 95% intervals only; out_table keeps both widths for the checks below
    ggplot(aes(
        x = pct_change,
        y = forcats::fct_reorder(species, pct_change),
        color = dist_group
    )) +
    geom_vline(xintercept = 0, linetype = 1, linewidth = 0.9, color = "black") +
    geom_pointinterval(aes(xmin = pct_lower, xmax = pct_upper)) +
    scale_color_manual(values = setNames(cols, dist_levels), labels = dist_labels) +
    labs(
        x = "% Change in seasonal distance over time",
        y = "Species",
        color = "Avg. spring–fall\ndistance"
    ) +
    theme_bw(base_size = 16) +
    theme(
        panel.grid.major = element_line(color = "#535353", linewidth = 0.1, linetype = 3),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        panel.border = element_rect(fill = "transparent", linetype = 1, linewidth = 0.5, color = "#535353"),
        axis.text = element_text(color = "#535353")
    )
fig3

ggsave(here::here("Figures/Fig3_species_coefplot_total.png"), fig3, width = 9.4, height = 6.7, dpi = 300)

# Poster version (48 x 36 in poster) ----
# Saved at its printed size. Species labels capped at 12 pt so all 42 fit without overlapping.
fig3_poster <- fig3 +
    labs(x = "% change in seasonal distance per decade", y = NULL) +
    theme(
        text = element_text(size = 22),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 12),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16)
    )
ggsave(here::here("Figures/Poster/Fig3_species_coefplot_poster.png"), fig3_poster, width = 10.5, height = 8, dpi = 300)

# Checks on the total (guild + species) slopes ----
# (1) Draw level: total - deviation should be exactly the guild draw
cat("Max |total - deviation - guild| across draws:", max(abs(total_draws$beta_species - total_draws$beta_dev - total_draws$beta_guild)), "\n")
# (2) Species level: median across species of (median total - median deviation), by guild, vs the guild's median slope from fg_slopes.
# These are medians of different things, so they should agree closely, not exactly.
dev_med <- species_draws %>%
    group_by(species, functional_group) %>%
    summarise(dev_median = median(beta_dev), .groups = "drop")
tot_med <- total_draws %>%
    group_by(species, functional_group) %>%
    summarise(total_median = median(beta_species), .groups = "drop")
guild_check <- left_join(tot_med, dev_med, by = c("species", "functional_group")) %>%
    group_by(functional_group) %>%
    summarise(median_total_minus_dev_pct = (exp(median(total_median - dev_median)) - 1) * 100) %>%
    left_join(fg_slopes %>% filter(.width == 0.75) %>% select(functional_group = fg, fg_slopes_median_pct = pct_change), by = "functional_group")
guild_check
# (3) Species with 75% (and 95%) CIs excluding zero, by direction
ci_counts <- out_table %>%
    ungroup() %>%
    filter(.width %in% c(0.75, 0.95)) %>%
    summarise(
        increasing = sum(pct_lower > 0),
        decreasing = sum(pct_upper < 0),
        total_species = n_distinct(species),
        .by = .width
    )
ci_counts

# Get min/mean/max change for positive slopes and then for negative slopes
out_table %>%
    filter(pct_change > 0) %>%
    summarize(
        min_change = min(pct_change),
        mean_change = mean(pct_change),
        max_change = max(pct_change)
    )

out_table %>%
    filter(pct_change < 0) %>%
    summarize(
        min_change = min(pct_change),
        mean_change = mean(pct_change),
        max_change = max(pct_change)
    )
