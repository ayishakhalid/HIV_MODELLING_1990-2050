###############################################################################
### HIV-1 PLHIV VARIANT MODELLING 1990-2050 
### PART A - East Africa example analysis
### Ayisha Khalid
### R Version 4.4.1

### Created: 17 December 2026
###############################################################################


### 1. Set up #################################################################

## Libraries
library(tidyverse)
library(readxl)
library(writexl)
library(brms)
library(posterior)
library(splines)

options(scipen=999)

set.seed(1234)


### 2. Directories and data ###################################################

## Update paths as necessary
BASE_DIR <- path.expand("~/Desktop/HIV Analysis/Code/GitHub/Paper 3")

data_dir <- file.path(BASE_DIR, "data")
results_dir <- file.path(BASE_DIR, "results")

fit_dir <- file.path(BASE_DIR, "model_fits")
table_dir <- file.path(results_dir, "tables")
figure_dir <- file.path(results_dir, "figures")

for (d in c(results_dir, fit_dir, table_dir, figure_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)}


### Import data
sample_file <- file.path(data_dir, "data__sample_east_africa.xlsx")

variant_data <- read_xlsx(sample_file, sheet = "variant_data")

plhiv_data <- read_xlsx(sample_file, sheet = "plhiv_data")



### 3. Labels and ordering ####################################################

## Variants
variants <- c(
  "hiv1_a_sum", "hiv1_b", "hiv1_c", "hiv1_d",
  "hiv1_f_sum", "hiv1_g", "crf01_ae", "crf02_ag",
  "crf07_bc", "crf35_a1d", "crf63_02a6", "urfs"
)

variant_labels <- c(
  "hiv1_a_sum" = "A",
  "hiv1_b" = "B",
  "hiv1_c" = "C",
  "hiv1_d" = "D",
  "hiv1_f_sum" = "F",
  "hiv1_g" = "G",
  "crf01_ae" = "CRF01_AE",
  "crf02_ag" = "CRF02_AG",
  "crf07_bc" = "CRF07_BC",
  "crf35_a1d" = "CRF35_A1D",
  "crf63_02a6" = "CRF63_02A6",
  "urfs" = "URFs"
)

## Regions and periods
region_name <- "East Africa"

period_levels <- c(
  "1990-94", "1995-97", "1998-00", "2001-03",
  "2004-06", "2007-09", "2010-12", "2013-15",
  "2016-18", "2019-21", "2022-24",
  "2025-27", "2028-30", "2031-33", "2034-36",
  "2037-39", "2040-42", "2043-45", "2046-48",
  "2049-50"
)

scenario_order <- c(
  "Constant",
  "Tx constant; Px reduced",
  "Tx targets; Px constant",
  "Targets met"
)

## Model settings
chains <- 4
cores <- 4
iter <- 2000
warmup <- 1000

seed <- 1234

REFIT_MODELS <- FALSE




### 4. Regional estimates of PLHIV by HIV-1 variant ###########################

#### 4a. Country-level ####

## Total PLHIV in countries with available subtyping data
country_plhiv <- variant_data %>%
  distinct(
    region,
    country,
    year_period_3a,
    plhiv_mean_country
  )


#### 4b. Region-level ####

## 4bi. Total PLHIV in countries with available subtyping data
region_sampled_total <- country_plhiv %>%
  group_by(region, year_period_3a) %>%
  summarise(
    plhiv_region_data = sum(
      plhiv_mean_country,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


## 4bii. PLHIV with each HIV-1 variant in countries with available subtyping data
region_variant <- variant_data %>%
  group_by(region, year_period_3a, variant) %>%
  summarise(
    plhiv_variant_data = sum(
      plhiv_variant_country,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  left_join(
    region_sampled_total,
    by = c("region", "year_period_3a")
  ) %>%
  mutate(
    variant_pct_region =
      100 * plhiv_variant_data / plhiv_region_data
  )


## 4biii. Import UNAIDS regional PLHIV totals, 1990-2024
historical_offsets <- plhiv_data %>%
  filter(scenario == "Historical") %>%
  select(
    region,
    year_period_3a,
    period_num,
    plhiv_region_unaids
  )

## 4biv. Scale regional variant proportions to entire regional PLHIV population
historical_data <- region_variant %>%
  left_join(
    historical_offsets,
    by = c("region", "year_period_3a")
  ) %>%
  mutate(
    plhiv_variant_region_adj =
      (variant_pct_region / 100) * plhiv_region_unaids,
    
    y = as.integer(round(plhiv_variant_region_adj)),
    n = as.integer(round(plhiv_region_unaids)),
    
    year_period_3a = factor(
      year_period_3a,
      levels = period_levels
    )
  ) %>%
  arrange(variant, period_num)



### 5. Bayesian ZIBB models ###################################################

#### 5a. Model run grid ####

## Identify combinations eligible for model fitting
model_grid <- historical_data %>%
  group_by(variant) %>%
  summarise(
    n_obs = n(),
    n_periods = n_distinct(period_num),
    n_zero = sum(y == 0),
    run_model = n_zero < n_obs,
    .groups = "drop"
  )

print(model_grid, n = Inf)


#### 5b. Model fitting ####

## Helper to summarise posterior expected counts
summarise_draws <- function(draws) {
  tibble(
    median = apply(draws, 2, median),
    lower = apply(draws, 2, quantile, 0.025),
    upper = apply(draws, 2, quantile, 0.975)
  )
}


## Fit one ZIBB model per eligible variant
zibb_fits <- list()
diagnostics <- list()

run_grid <- model_grid %>%
  filter(run_model)


for (i in seq_len(nrow(run_grid))) {
  
  variant_name <- run_grid$variant[i]
  
  message(
    "Fitting: ",
    variant_labels[variant_name],
    " (",
    i,
    "/",
    nrow(run_grid),
    ")"
  )
  
  d <- historical_data %>%
    filter(variant == variant_name) %>%
    arrange(period_num)
  
  fit_file <- file.path(
    fit_dir,
    paste0("ZIBB_", variant_name, "_East_Africa.rds")
  )
  
  
  ## Load existing model or fit new model
  if (file.exists(fit_file) && !REFIT_MODELS) {
    
    fit <- readRDS(fit_file)
    
  } else {
    
    fit <- brm(
      bf(
        y | trials(n) ~ ns(period_num, df = 3),
        zi ~ 1
      ),
      
      data = d,
      
      family = zero_inflated_beta_binomial(),
      
      prior = c(
        
        prior(
          normal(-5, 2.5),
          class = "Intercept"
        ),
        
        prior(
          normal(0, 0.5),
          class = "b"
        ),
        
        prior(
          gamma(2, 0.1),
          class = "phi"
        ),
        
        prior(
          normal(0, 1.5),
          class = "Intercept",
          dpar = "zi"
        )
      ),
      
      chains = chains,
      cores = cores,
      iter = iter,
      warmup = warmup,
      seed = seed,
      
      control = list(
        adapt_delta = 0.99,
        max_treedepth = 15
      ),
      
      save_pars = save_pars(all = TRUE)
    )
    
    saveRDS(fit, fit_file)
  }
  
  
  ## Sampling diagnostics
  draw_summary <- posterior::summarise_draws(
    posterior::as_draws_array(fit)
  ) %>%
    filter(variable != "lp__")
  
  sampler <- rstan::get_sampler_params(
    fit$fit,
    inc_warmup = FALSE
  )
  
  divergences <- sum(
    vapply(
      sampler,
      function(x) sum(x[, "divergent__"]),
      numeric(1)
    )
  )
  
  treedepth_hits <- sum(
    vapply(
      sampler,
      function(x) sum(x[, "treedepth__"] >= 15),
      numeric(1)
    )
  )
  
  diagnostics[[variant_name]] <- tibble(
    variant = variant_name,
    variant_label = unname(variant_labels[variant_name]),
    n_obs = nrow(d),
    rhat_max = max(draw_summary$rhat, na.rm = TRUE),
    ess_bulk_min = min(draw_summary$ess_bulk, na.rm = TRUE),
    ess_tail_min = min(draw_summary$ess_tail, na.rm = TRUE),
    divergences = divergences,
    max_treedepth_hits = treedepth_hits,
    ebfmi_min = min(rstan::get_bfmi(fit$fit))
  )
  
  zibb_fits[[variant_name]] <- fit
  
  rm(fit)
  gc()
}


### 6. Historical predictions, 1990-2024 ######################################

historical_predictions <- list()
historical_draws <- list()

for (variant_name in names(zibb_fits)) {
  
  fit <- zibb_fits[[variant_name]]
  
  d <- historical_data %>%
    filter(variant == variant_name) %>%
    arrange(period_num)
  
  ## Posterior expected counts
  draws <- posterior_epred(
    fit,
    newdata = d
  )
  
  ## Retain posterior draws for composition plots
  colnames(draws) <- as.character(d$period_num)
  
  historical_draws[[variant_name]] <- draws
  
  hist_summary <- summarise_draws(draws)
  
  historical_predictions[[variant_name]] <- d %>%
    mutate(
      type = "Historical",
      scenario = "Historical",
      variant_label = unname(variant_labels[variant_name]),
      observed = y,
      fit_median = hist_summary$median,
      fit_lower = hist_summary$lower,
      fit_upper = hist_summary$upper
    ) %>%
    select(
      region,
      variant,
      variant_label,
      year_period_3a,
      period_num,
      type,
      scenario,
      plhiv_region_unaids,
      observed,
      fit_median,
      fit_lower,
      fit_upper
    )
}

historical_predictions <- bind_rows(historical_predictions)


### 7. Future scenario projections, 2025-2050 #################################

#### 7a. Prepare future UNAIDS regional PLHIV estimates ####
future_offsets <- plhiv_data %>%
  filter(
    scenario %in% scenario_order,
    period_num %in% 12:20
  ) %>%
  mutate(
    n = as.integer(round(plhiv_region_unaids)),
    year_period_3a = factor(
      year_period_3a,
      levels = period_levels
    )
  ) %>%
  arrange(scenario, period_num)



#### 7b. Generate projections ####

future_draws <- list()

future_predictions <- list()

for (variant_name in names(zibb_fits)) {
  
  message(
    "Predicting: ",
    variant_labels[variant_name]
  )
  
  fit <- zibb_fits[[variant_name]]
  
  for (scenario_name in scenario_order) {
    
    future_nd <- future_offsets %>%
      filter(scenario == scenario_name) %>%
      arrange(period_num)
    
    ## Posterior expected counts conditional on UNAIDS totals
    draws <- posterior_epred(
      fit,
      newdata = future_nd
    )
    
    ## Retain posterior draws for composition plots
    colnames(draws) <- as.character(future_nd$period_num)
    
    future_draws[[
      paste(variant_name, scenario_name, sep = "__")
    ]] <- draws
    
    future_summary <- summarise_draws(draws)
    
    future_predictions[[paste(variant_name, scenario_name, sep = "_")]] <-
      future_nd %>%
      mutate(
        variant = variant_name,
        variant_label = unname(variant_labels[variant_name]),
        type = "Forecast",
        scenario = scenario_name,
        observed = NA_real_,
        fit_median = future_summary$median,
        fit_lower = future_summary$lower,
        fit_upper = future_summary$upper
      ) %>%
      select(
        region,
        variant,
        variant_label,
        year_period_3a,
        period_num,
        type,
        scenario,
        plhiv_region_unaids,
        observed,
        fit_median,
        fit_lower,
        fit_upper
      )
  }
}

future_predictions <- bind_rows(future_predictions)


### 8. Combine estimates #####################################################

all_predictions <- bind_rows(
  historical_predictions,
  future_predictions
) %>%
  mutate(
    variant_label = factor(
      variant_label,
      levels = unname(variant_labels)
    ),
    scenario = factor(
      scenario,
      levels = c("Historical", scenario_order)
    )
  ) %>%
  arrange(variant_label, scenario, period_num)


### 9. Export tables ##########################################################

## All estimates
write_xlsx(
  all_predictions,
  file.path(table_dir, "predictions_east_africa.xlsx")
)

## Model diagnostics
diagnostic_table <- bind_rows(diagnostics)

write_xlsx(
  diagnostic_table,
  file.path(table_dir, "model_diagnostics_east_africa.xlsx")
)

## Model run grid
write_xlsx(
  model_grid,
  file.path(table_dir, "model_run_grid_east_africa.xlsx")
)





### 10. Figures ###############################################################


#### 10a. Modelled PLHIV by HIV-1 variant, 1990-2050 ##########################

## Constant scenario: all variants in one regional plot

fig2_history <- historical_predictions %>%
  mutate(segment = "Historical")

fig2_future <- future_predictions %>%
  filter(scenario == "Constant") %>%
  mutate(segment = "Projected")

## Connect historical and projected trajectories
fig2_bridge <- fig2_history %>%
  filter(period_num == 11L) %>%
  mutate(segment = "Projected")

fig2_data <- bind_rows(
  fig2_history,
  fig2_future,
  fig2_bridge
) %>%
  mutate(
    variant_label = factor(
      variant_label,
      levels = variant_order
    )
  )


## Original manuscript variant colours
col_variant <- c(
  A = "#D64338",
  B = "#234E95",
  C = "#3F874F",
  D = "#84D2BC",
  F = "#F89759",
  G = "#489CD4",
  CRF01_AE = "#931969",
  CRF02_AG = "#5E58A0",
  CRF07_BC = "#ECCB65",
  CRF35_A1D = "#8A5830",
  CRF63_02A6 = "#EBB3BC",
  URFs = "#88BE64"
)


## Plot: all variants together
p2 <- ggplot(
  fig2_data,
  aes(
    x = period_num,
    y = fit_median,
    colour = variant_label,
    linetype = segment,
    group = interaction(variant_label, segment)
  )
) +
  
  geom_line(linewidth = 0.9) +
  
  scale_colour_manual(
    values = col_variant,
    breaks = variant_order,
    limits = variant_order,
    drop = FALSE
  ) +
  
  scale_linetype_manual(
    values = c(
      Historical = "solid",
      Projected = "dashed"
    )
  ) +
  
  scale_x_continuous(
    breaks = 1:20,
    labels = period_levels
  ) +
  
  scale_y_continuous(
    labels = scales::label_number(
      scale = 1e-6,
      suffix = "M",
      accuracy = 0.1
    )
  ) +
  
  labs(
    title = "East Africa",
    x = "Year period",
    y = "Number of PLHIV",
    colour = NULL,
    linetype = NULL
  ) +
  
  guides(
    linetype = "none",
    colour = guide_legend(
      nrow = 1,
      byrow = TRUE,
      keywidth = grid::unit(0.45, "cm")
    )
  ) +
  
  theme_minimal(base_size = 10) +
  
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold",
      hjust = 0.5
    ),
    axis.text.x = element_text(
      size = 7,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    ),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 10),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.width = grid::unit(0.45, "cm")
  )


## Export
ggsave(
  file.path(figure_dir, "Modelled_PLHIV_variant.png"),
  p2,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)



#### 10b. Proportions of PLHIV by HIV-1 variant, 2001-03, 2022-24, 2049-50 ####

## Extract posterior draws for 2001-03, 2022-24 and 2049-50
pie_draws <- purrr::map_dfr(
  names(zibb_fits),
  function(v) {
    
    h <- historical_draws[[v]]
    
    f <- future_draws[[
      paste(v, "Constant", sep = "__")
    ]]
    
    bind_rows(
      
      tibble(
        draw = seq_len(nrow(h)),
        variant = v,
        period_label = "2001-03",
        value = as.numeric(h[, "4"])
      ),
      
      tibble(
        draw = seq_len(nrow(h)),
        variant = v,
        period_label = "2022-24",
        value = as.numeric(h[, "11"])
      ),
      
      tibble(
        draw = seq_len(nrow(f)),
        variant = v,
        period_label = "2049-50",
        value = as.numeric(f[, "20"])
      )
    )
  }
)


## Calculate proportions within each posterior draw
## Pie charts represent the modelled variants only

pie_data <- pie_draws %>%
  group_by(period_label, draw) %>%
  mutate(
    total_modelled = sum(value),
    share = value / total_modelled
  ) %>%
  ungroup() %>%
  group_by(period_label, variant) %>%
  summarise(
    share_mean = mean(share),
    .groups = "drop"
  ) %>%
  mutate(
    variant_label = unname(variant_labels[variant]),
    variant_label = factor(
      variant_label,
      levels = variant_order
    ),
    period_label = factor(
      period_label,
      levels = c("2001-03", "2022-24", "2049-50")
    )
  ) %>%
  arrange(period_label, variant_label) %>%
  group_by(period_label) %>%
  mutate(
    start = 2 * pi * (cumsum(share_mean) - share_mean),
    end = 2 * pi * cumsum(share_mean)
  ) %>%
  ungroup()


## Check posterior mean proportions sum to 100%

pie_check <- pie_data %>%
  group_by(period_label) %>%
  summarise(
    total = sum(share_mean),
    .groups = "drop"
  )

stopifnot(
  all(abs(pie_check$total - 1) < 1e-6)
)


## Plot: consistent variant colours and segment ordering
p3 <- ggplot(pie_data) +
  
  ggforce::geom_arc_bar(
    aes(
      x0 = 0,
      y0 = 0,
      r0 = 0,
      r = 0.85,
      start = start,
      end = end,
      fill = variant_label
    ),
    colour = NA
  ) +
  
  ## Period labels below each pie
  geom_text(
    data = tibble(
      period_label = factor(
        c("2001-03", "2022-24", "2049-50"),
        levels = c("2001-03", "2022-24", "2049-50")
      ),
      x = 0,
      y = -1.08,
      label = c("2001-03", "2022-24", "2049-50")
    ),
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  
  facet_wrap(
    ~period_label,
    nrow = 1
  ) +
  
  coord_fixed(
    xlim = c(-0.95, 0.95),
    ylim = c(-1.22, 0.95),
    expand = FALSE
  ) +
  
  scale_fill_manual(
    values = col_variant,
    breaks = variant_order,
    limits = variant_order,
    drop = FALSE
  ) +
  
  labs(
    title = "East Africa",
    fill = NULL
  ) +
  
  theme_void() +
  
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 14)
    ),
    strip.text = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.size = grid::unit(0.3, "cm"),
    legend.key.width = grid::unit(0.45, "cm")
  ) +
  
  guides(
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE,
      keywidth = grid::unit(0.45, "cm")
    )
  )


## Export
ggsave(
  file.path(figure_dir, "Proportions_pies.png"),
  p3,
  width = 13,
  height = 5.5,
  dpi = 300,
  bg = "white"
)




#### 10c. Modelled PLHIV by HIV-1 variant under alt scenarios, 1990-2025 ######

## Full subtype names for facet headings
variant_display <- c(
  A = "Subtype A",
  B = "Subtype B",
  C = "Subtype C",
  D = "Subtype D",
  F = "Subtype F",
  G = "Subtype G",
  CRF01_AE = "CRF01_AE",
  CRF02_AG = "CRF02_AG",
  CRF07_BC = "CRF07_BC",
  CRF35_A1D = "CRF35_A1D",
  CRF63_02A6 = "CRF63_02A6",
  URFs = "URFs"
)

variant_plot_order <- unname(
  variant_display[variant_order]
)


## Historical estimates
fig4_history <- historical_predictions %>%
  mutate(
    variant_plot_label = factor(
      unname(variant_display[as.character(variant_label)]),
      levels = variant_plot_order
    )
  )


## Future estimates under all four scenarios
fig4_future <- future_predictions %>%
  mutate(
    variant_plot_label = factor(
      unname(variant_display[as.character(variant_label)]),
      levels = variant_plot_order
    ),
    scenario = factor(
      scenario,
      levels = scenario_order
    )
  )


## Connect historical estimates to future projections
fig4_bridge <- fig4_future %>%
  filter(period_num == 12L) %>%
  left_join(
    fig4_history %>%
      filter(period_num == 11L) %>%
      select(
        variant,
        baseline = fit_median
      ),
    by = "variant"
  )


## Scenario colours (original manuscript palette)
col_scenario <- c(
  "Constant" = "#234E95",
  "Tx constant; Px reduced" = "#D64338",
  "Tx targets; Px constant" = "#84D2BC",
  "Targets met" = "#3F874F"
)


## Axis labels: millions or thousands
format_plhiv_axis <- function(x) {
  ifelse(
    abs(x) >= 1e6,
    paste0(sprintf("%.1f", x / 1e6), "M"),
    paste0(scales::comma(round(x / 1000)), "K")
  )
}


## Exactly five y-axis breaks per panel
five_y_breaks <- function(limits) {
  seq(
    from = limits[1],
    to = limits[2],
    length.out = 5
  )
}


## Original manuscript plotting theme
plot_theme_ea <- function() {
  theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 10),
      strip.text = element_text(size = 9, face = "bold"),
      axis.title = element_text(size = 10),
      axis.text.x = element_text(
        size = 8,
        angle = 90,
        vjust = 0.5,
        hjust = 1
      ),
      axis.text.y = element_text(size = 8),
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      legend.title = element_blank()
    )
}


### Plot

p4 <- ggplot() +
  
  ## Historical trajectory: solid grey
  
  geom_line(
    data = fig4_history,
    aes(
      x = period_num,
      y = fit_median,
      group = 1
    ),
    colour = "grey40",
    linewidth = 0.9
  ) +
  
  ## Scenario trajectories: coloured and dashed
  
  geom_line(
    data = fig4_future,
    aes(
      x = period_num,
      y = fit_median,
      colour = scenario,
      group = scenario
    ),
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  
  ## Historical-to-projection connections
  
  geom_segment(
    data = fig4_bridge,
    aes(
      x = 11,
      xend = 12,
      y = baseline,
      yend = fit_median,
      colour = scenario,
      group = scenario
    ),
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  
  ## Variant panels
  
  facet_wrap(
    ~variant_plot_label,
    scales = "free_y",
    ncol = 3,
    drop = TRUE
  ) +
  
  ## Scenario colours and original legend formatting
  
  scale_colour_manual(
    values = col_scenario,
    breaks = scenario_order,
    limits = scenario_order,
    labels = scenario_order,
    name = "",
    guide = guide_legend(
      nrow = 1,
      byrow = TRUE,
      keywidth = grid::unit(0.8, "cm"),
      override.aes = list(
        linetype = "longdash",
        linewidth = 0.9
      )
    )
  ) +
  
  scale_x_continuous(
    breaks = 1:20,
    labels = period_levels
  ) +
  
  scale_y_continuous(
    breaks = five_y_breaks,
    labels = format_plhiv_axis
  ) +
  
  labs(
    title = "East Africa",
    x = "Year period",
    y = "Number of PLHIV"
  ) +
  
  plot_theme_ea() +
  
  theme(
    plot.title = element_text(
      size = 13,
      face = "bold",
      hjust = 0.5
    ),
    strip.text = element_text(
      size = 9,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 8,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    ),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.title = element_blank()
  )


### E. Preview and export
ggsave(
  file.path(figure_dir, "Modelled_PLHIV_variant_scenarios.png"),
  p4,
  width = 14,
  height = 9,
  units = "in",
  dpi = 300,
  bg = "white"
)





### 11. Final validation ######################################################

## Check model fitting
stopifnot(
  length(zibb_fits) == sum(model_grid$run_model)
)

## Check historical predictions
stopifnot(
  nrow(historical_predictions) ==
    length(zibb_fits) * 11L
)

## Check future scenario predictions
stopifnot(
  nrow(future_predictions) ==
    length(zibb_fits) * 4L * 9L
)

## Check for missing predictions
stopifnot(
  !anyNA(historical_predictions$fit_median),
  !anyNA(future_predictions$fit_median)
)

## Check for duplicate predictions
stopifnot(
  !anyDuplicated(
    historical_predictions[c("variant", "period_num")]
  ),
  !anyDuplicated(
    future_predictions[c("variant", "scenario", "period_num")]
  )
)

## Check pie chart proportions
stopifnot(
  all(abs(pie_check$total - 1) < 1e-6)
)


