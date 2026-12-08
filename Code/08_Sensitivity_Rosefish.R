#####
## Sensitivity analyses requested in review/co-author comments
##   A) Seasonal distance model (04): does the planktivore result depend on blackbelly rosefish?
##      Scenarios: baseline (saved fit), rosefish dropped, rosefish moved to piscivore,
##      rosefish moved to benthivore
## Requires the saved fit in Results/Fit_Mods/ from 04. Refits reuse the compiled Stan
## models via update(), so nothing recompiles.
#####

# Libraries ----
library(brms)
library(tidyverse)
library(tidybayes)

run_A <- TRUE # ~1 hour per refit (3 refits; saved fits are reloaded, not refit)
out_dir <- here::here("Results/Sensitivity")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# A) Distance model: rosefish ----
if (run_A) {
    # Same data prep as 04_BayesSeasonalDistDiffMods.R
    dat <- readRDS(here::here("Data/seasonal_dist_withnas.rds")) |>
        distinct(comname, year, dist_km) |>
        left_join(readRDS(here::here("Data/trawl_yearday_diff.rds")) |> select(year, delta_year_day), by = "year")

    soe_24 <- read_csv(here::here("Data/SOE_species_list_24.csv"), show_col_types = FALSE) |>
        select(comname, soe_24) |>
        mutate(across(where(is.character), tolower)) |>
        filter(comname %in% dat$comname) |>
        distinct() |>
        bind_rows(data.frame(comname = c("lanternfish (unclassified)", "windowpane flounder"), soe_24 = c("planktivore", "benthivore")))

    dat_base <- dat |>
        left_join(soe_24, by = "comname") |>
        mutate(comname = ifelse(comname == "lanternfish (unclassified)", "lanternfish", comname)) |>
        rename(functional_group = soe_24) |>
        mutate(
            year.cont = (year - mean(year)) / 10,
            delta_year_day = as.numeric(scale(delta_year_day))
        )

    stopifnot("blackbelly rosefish" %in% dat_base$comname)
    table(distinct(dat_base, comname, functional_group)$functional_group)

    scenarios_A <- list(
        baseline = dat_base,
        rosefish_dropped = dat_base |> filter(comname != "blackbelly rosefish"),
        rosefish_piscivore = dat_base |> mutate(functional_group = ifelse(comname == "blackbelly rosefish", "piscivore", functional_group)),
        rosefish_benthivore = dat_base |> mutate(functional_group = ifelse(comname == "blackbelly rosefish", "benthivore", functional_group))
    )

    mod_base <- readRDS(here::here("Results/Fit_Mods/seasonal_dist_brms_nas.rds"))

    fits_A <- imap(scenarios_A, function(d, nm) {
        if (nm == "baseline") return(mod_base)
        f <- here::here("Results/Fit_Mods", paste0("seasonal_dist_brms_", nm, ".rds"))
        if (file.exists(f)) return(readRDS(f))
        m <- update(mod_base, newdata = d, recompile = FALSE, chains = 4, cores = 4, seed = 123)
        write_rds(m, f, compress = "gz")
        m
    })

    # Group-level slopes (% change in seasonal distance per decade), same as fg_slopes in 04
    fg_slopes_A <- imap_dfr(fits_A, function(m, nm) {
        m |>
            spread_draws(r_functional_group[fg, param]) |>
            filter(param == "year.cont") |>
            mutate(pct_change = (exp(r_functional_group) - 1) * 100) |>
            group_by(fg) |>
            mutate(p_decline = mean(pct_change < 0)) |>
            median_qi(pct_change, p_decline, .width = c(0.75, 0.95)) |>
            mutate(scenario = nm)
    }) |>
        select(scenario, fg, .width, pct_change, pct_change.lower, pct_change.upper, p_decline)

    fg_slopes_A
    write_csv(fg_slopes_A, file.path(out_dir, "distance_fg_slopes_rosefish_scenarios.csv"))

    # Diagnostics ----
    diag_A <- imap_dfr(fits_A, function(m, nm) {
        np <- nuts_params(m)
        dr <- posterior::summarise_draws(posterior::as_draws_df(m), "rhat", "ess_bulk", "ess_tail") |>
            filter(!str_detect(variable, "^lp__|^lprior"))
        tibble(
            scenario = nm,
            n_obs = nobs(m),
            n_species = n_distinct(m$data$comname),
            n_divergent = sum(np$Value[np$Parameter == "divergent__"]),
            n_max_treedepth = sum(np$Value[np$Parameter == "treedepth__"] >= 15),
            max_rhat = max(dr$rhat, na.rm = TRUE),
            n_rhat_gt_1.01 = sum(dr$rhat > 1.01, na.rm = TRUE),
            min_ess_bulk = min(dr$ess_bulk, na.rm = TRUE),
            min_ess_tail = min(dr$ess_tail, na.rm = TRUE)
        )
    })
    print(diag_A, width = Inf)
    write_csv(diag_A, file.path(out_dir, "distance_diagnostics_rosefish_scenarios.csv"))

    # Species per feeding guild in each scenario
    imap_dfr(fits_A, ~ distinct(.x$data, comname, functional_group) |>
        count(functional_group) |>
        mutate(scenario = .y)) |>
        pivot_wider(names_from = scenario, values_from = n) |>
        print()

    # Posterior predictive checks
    walk2(fits_A, names(fits_A), ~ print(pp_check(.x, ndraws = 100) + ggtitle(.y)))

    # Figure: group-level slope by scenario
    p_A <- fg_slopes_A |>
        mutate(
            scenario = factor(scenario, levels = names(scenarios_A)),
            fg = str_to_sentence(fg)
        ) |>
        ggplot(aes(y = scenario, x = pct_change, xmin = pct_change.lower, xmax = pct_change.upper)) +
        geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
        geom_pointinterval(aes(linewidth = factor(.width)), show.legend = FALSE) +
        scale_linewidth_manual(values = c("0.75" = 1.6, "0.95" = 0.6)) +
        facet_wrap(~fg, ncol = 1) +
        labs(x = "Change in seasonal centroid distance (% per decade)", y = NULL) +
        theme_bw()
    ggsave(file.path(out_dir, "FigS_distance_fg_slopes_rosefish.png"), p_A, width = 6, height = 6, dpi = 300)
}
