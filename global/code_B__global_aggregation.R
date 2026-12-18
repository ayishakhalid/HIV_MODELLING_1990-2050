###############################################################################
### HIV-1 VARIANT PROJECTIONS 1990-2050
### PART B - Global posterior aggregation
### Ayisha Khalid
### R Version 4.4.1

### Created: 18 December 2026
###############################################################################


### 1. Set up #################################################################

## Libraries
library(tidyverse)
library(readxl)
library(writexl)
library(brms)

options(scipen=999)

## Reproducibility
SEED <- 1234
N_DRAWS <- 4000


### 2. Directories and data ###################################################

## Update paths to the location of the full global analysis inputs
BASE_DIR <- path.expand("~/Desktop/HIV Analysis/Code/GitHub/Paper 3")

REGION_DATA_FILE <- path.expand(
  "~/Desktop/HIV Analysis/Data/Modelling data/yp3a_Country_Region_Global_pct_plhiv_16Jun2026.xlsx"
)

OFFSET_FILE <- path.expand(
  "~/Desktop/HIV Analysis/Modelling/UNAIDS scenarios/until 2050/all_offsets_complete_2050_loglinear_median.xlsx"
)

FIT_DIR <- path.expand(
  "~/Desktop/HIV Analysis/Modelling/UNAIDS scenarios/until 2050/modelling/Region/ZIBB_fits"
)

OUTPUT_DIR <- file.path(
  BASE_DIR,
  "results",
  "global_aggregation"
)

draw_dir <- file.path(OUTPUT_DIR, "draws")
table_dir <- file.path(OUTPUT_DIR, "tables")

for (d in c(OUTPUT_DIR, draw_dir, table_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}


## Check input files
stopifnot(
  file.exists(REGION_DATA_FILE),
  file.exists(OFFSET_FILE),
  dir.exists(FIT_DIR)
)


## Import regional historical data
region <- read_xlsx(
  REGION_DATA_FILE,
  sheet = "region"
)


## Import final UNAIDS regional offsets
## Includes historical and future scenario-specific PLHIV totals
offsets <- read_xlsx(OFFSET_FILE) %>%
  mutate(
    region = as.character(region),
    year_period_3a = as.character(year_period_3a),
    period_num = as.integer(period_num),
    scenario = as.character(scenario),
    plhiv_region_unaids = as.numeric(plhiv_region_unaids)
  )



### 3. Labels and ordering ####################################################

## Modelled HIV-1 variants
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

## Regions
regions <- c(
  "North America",
  "Caribbean",
  "Latin America",
  "Western and Central Europe",
  "Eastern Europe and Central Asia",
  "South Asia",
  "Southeast Asia",
  "East Asia",
  "Oceania",
  "Middle East and North Africa",
  "West Africa",
  "East Africa",
  "Ethiopia, Eritrea, and Djibouti",
  "Central Africa",
  "Southern Africa"
)

## Historical and future periods
periods <- c(
  "1990-94", "1995-97", "1998-00", "2001-03",
  "2004-06", "2007-09", "2010-12", "2013-15",
  "2016-18", "2019-21", "2022-24",
  "2025-27", "2028-30", "2031-33", "2034-36",
  "2037-39", "2040-42", "2043-45", "2046-48",
  "2049-50"
)

## UNAIDS scenarios
scenarios <- c(
  "constant", "bad", "other", "good"
)

scenario_labels <- c(
  constant = "Constant",
  bad = "Tx constant; Px reduced",
  other = "Tx targets; Px constant",
  good = "Targets met"
)



### 4. Prepare historical data ###############################################

## Calculate historical regional estimates used in global aggregation

data_region <- region %>%
  mutate(
    region = as.character(region),
    year_period_3a = as.character(year_period_3a),
    period_num = match(year_period_3a, periods),
    y = as.integer(round(plhiv_variant_region_adj)),
    n = as.integer(round(plhiv_region_unaids))
  ) %>%
  filter(
    variant %in% variants,
    !is.na(period_num),
    period_num %in% 1:11,
    is.finite(y),
    is.finite(n),
    n > 0,
    y >= 0,
    y <= n
  ) %>%
  select(
    variant,
    region,
    year_period_3a,
    period_num,
    variant_pct_region,
    y,
    n,
    plhiv_variant_region_adj,
    plhiv_region_unaids
  )


#### 4a. Impute missing historical observations ####

## MENA: 1990-94
## Ethiopia, Eritrea and Djibouti: 2022-24
## Use adjacent-period regional variant proportions.

missing_period_N <- tibble(
  region = c(
    "Middle East and North Africa",
    "Ethiopia, Eritrea, and Djibouti"
  ),
  period_num = c(1L, 11L),
  N = c(
    26555.133722,
    628396.345033333
  )
)

imputation_plan <- tibble(
  region = missing_period_N$region,
  source_period = c(2L, 10L),
  target_period = c(1L, 11L)
)


## Original historical data
data_region_global <- data_region %>%
  mutate(imputed = FALSE)


## Imputed observations
imputed_rows <- data_region_global %>%
  inner_join(
    imputation_plan,
    by = "region",
    relationship = "many-to-one"
  ) %>%
  filter(period_num == source_period) %>%
  mutate(
    source_prop = variant_pct_region / 100,
    period_num = target_period
  ) %>%
  left_join(
    missing_period_N %>%
      select(region, period_num, N),
    by = c("region", "period_num")
  ) %>%
  mutate(
    year_period_3a = periods[period_num],
    n = as.integer(round(N)),
    y = as.integer(round(n * source_prop)),
    plhiv_variant_region_adj = N * source_prop,
    plhiv_region_unaids = N,
    variant_pct_region = 100 * source_prop,
    imputed = TRUE
  ) %>%
  select(all_of(names(data_region_global)))


## Combine original and imputed data
data_region_global <- bind_rows(
  data_region_global,
  imputed_rows
) %>%
  arrange(region, variant, period_num)


## Check historical data
stopifnot(
  !anyDuplicated(
    data_region_global[c("region", "variant", "period_num")]
  ),
  all(data_region_global$y >= 0),
  all(data_region_global$y <= data_region_global$n),
  nrow(imputed_rows) > 0
)



### 5. Prepare UNAIDS regional offsets ########################################

## Add the two missing historical denominators
missing_hist_offsets <- missing_period_N %>%
  transmute(
    year_period_3a = periods[period_num],
    region,
    plhiv_region_unaids = N,
    period_num,
    scenario = "historical"
  )

offsets <- offsets %>%
  filter(
    !(
      scenario == "historical" &
        (
          (region == "Middle East and North Africa" & period_num == 1L) |
            (region == "Ethiopia, Eritrea, and Djibouti" & period_num == 11L)
        )
    )
  ) %>%
  bind_rows(missing_hist_offsets) %>%
  arrange(region, period_num, scenario)


## Check regional offset coverage
offset_coverage <- offsets %>%
  group_by(scenario, period_num) %>%
  summarise(
    n_regions = n_distinct(region),
    .groups = "drop"
  )

stopifnot(
  !anyDuplicated(
    offsets[c("region", "period_num", "scenario")]
  ),
  nrow(offset_coverage) == 47,
  all(offset_coverage$n_regions == 15),
  all(is.finite(offsets$plhiv_region_unaids)),
  all(offsets$plhiv_region_unaids > 0)
)



### 6. Check available regional ZIBB models ##################################

## Identify available region-variant model fits

model_grid <- expand_grid(
  variant = variants,
  region = regions
) %>%
  mutate(
    fit_file = file.path(
      FIT_DIR,
      paste0(
        "bayes_rs_zibb_",
        variant, "_",
        make.names(region),
        "_df3.rds"
      )
    ),
    fit_exists = file.exists(fit_file)
  )


## Model availability
print(model_grid %>% count(fit_exists))

## Check expected number of fitted models
stopifnot(
  sum(model_grid$fit_exists) == 155
)


## Number of regions modelled per variant
model_coverage <- model_grid %>%
  group_by(variant) %>%
  summarise(
    variant_label = unname(variant_labels[first(variant)]),
    n_regions_modelled = sum(fit_exists),
    n_regions_missing = sum(!fit_exists),
    .groups = "drop"
  )

print(model_coverage, n = Inf)



### 7. Calculate global UNAIDS PLHIV totals ###################################

#### 7a. Historical global PLHIV ####

global_offsets_historical <- offsets %>%
  filter(
    scenario == "historical",
    period_num %in% 1:11
  ) %>%
  group_by(year_period_3a, period_num) %>%
  summarise(
    plhiv_global_total = sum(plhiv_region_unaids),
    n_regions_offset = n_distinct(region),
    .groups = "drop"
  )


#### 7b. Future global PLHIV ####

global_offsets_future <- offsets %>%
  filter(
    scenario %in% scenarios,
    period_num %in% 12:20
  ) %>%
  group_by(scenario, year_period_3a, period_num) %>%
  summarise(
    plhiv_global_total = sum(plhiv_region_unaids),
    n_regions_offset = n_distinct(region),
    .groups = "drop"
  )


#### 7c. Historical and future totals by scenario ####

global_offsets <- purrr::map_dfr(
  scenarios,
  function(s) {
    
    bind_rows(
      global_offsets_historical %>%
        mutate(
          scenario = s,
          type = "Historical"
        ),
      
      global_offsets_future %>%
        filter(scenario == s) %>%
        mutate(type = "Forecast")
    ) %>%
      arrange(period_num)
  }
)


## Check global denominator coverage
stopifnot(
  nrow(global_offsets) == 80,
  all(global_offsets$n_regions_offset == 15)
)



### 8. Aggregate regional posterior expected-value draws ######################

## Global draws are created by summing regional expected-value draws.
## No separate global model is fitted.
##
## Independent regional draws are randomly paired using a fixed seed.
## The same draw pairing is retained across all periods and scenarios
## for each regional model.

global_draws <- setNames(
  lapply(
    scenarios,
    function(s) {
      setNames(
        vector("list", length(variants)),
        variants
      )
    }
  ),
  scenarios
)


## Reproducible independent pairing of regional posterior draws
set.seed(SEED)


#### Loop through HIV-1 variants ####

for (variant_name in variants) {
  
  fit_rows <- model_grid %>%
    filter(
      variant == variant_name,
      fit_exists
    )
  
  message(
    "\nAggregating: ",
    variant_labels[variant_name],
    " | ",
    nrow(fit_rows),
    " regional models"
  )
  
  
  ## Initialise historical global draws
  hist_global <- matrix(
    0,
    nrow = N_DRAWS,
    ncol = 11
  )
  
  
  ## Initialise future global draws for four scenarios
  future_global <- setNames(
    lapply(
      scenarios,
      function(s) {
        matrix(
          0,
          nrow = N_DRAWS,
          ncol = 9
        )
      }
    ),
    scenarios
  )
  
  
  #### Loop through available regional fits ####
  
  for (i in seq_len(nrow(fit_rows))) {
    
    region_name <- fit_rows$region[i]
    fit_file <- fit_rows$fit_file[i]
    
    message(
      "  ",
      region_name,
      " (",
      i,
      "/",
      nrow(fit_rows),
      ")"
    )
    
    
    ## Load regional model
    fit <- readRDS(fit_file)
    
    
    ## Historical regional PLHIV denominators
    nd_hist <- offsets %>%
      filter(
        region == region_name,
        scenario == "historical",
        period_num %in% 1:11
      ) %>%
      transmute(
        period_num,
        n = as.integer(round(plhiv_region_unaids)),
        scenario = "historical"
      ) %>%
      arrange(period_num)
    
    
    ## Future regional PLHIV denominators
    nd_future <- offsets %>%
      filter(
        region == region_name,
        scenario %in% scenarios,
        period_num %in% 12:20
      ) %>%
      transmute(
        period_num,
        n = as.integer(round(plhiv_region_unaids)),
        scenario
      ) %>%
      arrange(
        match(scenario, scenarios),
        period_num
      )
    
    
    ## Check historical and future denominators
    stopifnot(
      nrow(nd_hist) == 11,
      identical(nd_hist$period_num, 1:11),
      nrow(nd_future) == 36,
      all(nd_hist$n > 0),
      all(nd_future$n > 0)
    )
    
    
    ## Generate posterior expected-value draws
    ## One prediction call preserves dependence across time periods
    ## and scenarios within each regional model.
    
    nd <- bind_rows(
      nd_hist,
      nd_future
    )
    
    ep <- posterior_epred(
      fit,
      newdata = nd
    )
    
    
    ## Check posterior draw availability
    if (nrow(ep) < N_DRAWS) {
      stop(
        "Fewer than ", N_DRAWS,
        " posterior draws for ",
        variant_name, " in ", region_name
      )
    }
    
    
    ## Randomly pair regional draws
    ## Same permutation retained across all periods and scenarios
    
    draw_order <- sample.int(
      nrow(ep),
      N_DRAWS,
      replace = FALSE
    )
    
    ep <- ep[
      draw_order,
      ,
      drop = FALSE
    ]
    
    
    ## Add historical regional draws
    hist_idx <- which(
      nd$scenario == "historical"
    )
    
    hist_periods <- nd$period_num[hist_idx]
    
    hist_global[, hist_periods] <-
      hist_global[, hist_periods, drop = FALSE] +
      ep[, hist_idx, drop = FALSE]
    
    
    ## Add future draws for each scenario
    for (s in scenarios) {
      
      future_idx <- which(
        nd$scenario == s
      )
      
      future_global[[s]] <-
        future_global[[s]] +
        ep[, future_idx, drop = FALSE]
    }
    
    
    ## Remove model objects before loading next regional model
    rm(fit, ep, nd, nd_hist, nd_future)
    gc()
  }
  
  
  #### Combine historical and future draws ####
  
  for (s in scenarios) {
    
    full_draws <- cbind(
      hist_global,
      future_global[[s]]
    )
    
    colnames(full_draws) <- periods
    
    global_draws[[s]][[variant_name]] <- full_draws
  }
  
  
  rm(hist_global, future_global)
  gc()
}


### 9. Save global posterior draws ############################################

saveRDS(
  global_draws,
  file.path(
    draw_dir,
    "ZIBB_global_posterior_epred_draws.rds"
  ),
  compress = FALSE
)



### 10. Summarise global posterior predictions ################################

## Posterior medians and 95% credible intervals

summarise_draw_matrix <- function(x) {
  
  tibble(
    period_num = seq_len(ncol(x)),
    fit_median = apply(x, 2, median),
    fit_lower = apply(
      x, 2, quantile, probs = 0.025
    ),
    fit_upper = apply(
      x, 2, quantile, probs = 0.975
    )
  )
}


#### 10a. Observed historical global estimates ####

global_observed <- data_region_global %>%
  group_by(variant, period_num) %>%
  summarise(
    observed = sum(y),
    n_regions_observed = n_distinct(region),
    n_regions_imputed = n_distinct(region[imputed]),
    .groups = "drop"
  )


#### 10b. Summarise historical global predictions ####

global_historical_predictions <- purrr::map_dfr(
  variants,
  function(v) {
    
    ## Historical draws are identical across scenarios
    summarise_draw_matrix(
      global_draws[["constant"]][[v]]
    ) %>%
      filter(period_num %in% 1:11) %>%
      mutate(
        region = "Global",
        variant = v,
        variant_label = unname(variant_labels[v]),
        year_period_3a = periods[period_num],
        scenario = "Historical",
        type = "Historical"
      )
  }
) %>%
  
  left_join(
    global_observed,
    by = c("variant", "period_num")
  ) %>%
  
  left_join(
    model_coverage %>%
      select(variant, n_regions_modelled),
    by = "variant"
  ) %>%
  
  left_join(
    global_offsets_historical %>%
      select(period_num, plhiv_global_total),
    by = "period_num"
  ) %>%
  
  mutate(
    pct_of_global_total =
      100 * fit_median / plhiv_global_total
  )


#### 10c. Summarise future global predictions ####

global_future_predictions <- purrr::map_dfr(
  scenarios,
  function(s) {
    
    purrr::map_dfr(
      variants,
      function(v) {
        
        summarise_draw_matrix(
          global_draws[[s]][[v]]
        ) %>%
          filter(period_num %in% 12:20) %>%
          mutate(
            region = "Global",
            variant = v,
            variant_label = unname(variant_labels[v]),
            year_period_3a = periods[period_num],
            scenario = s,
            type = "Forecast"
          )
      }
    )
  }
) %>%
  
  left_join(
    model_coverage %>%
      select(variant, n_regions_modelled),
    by = "variant"
  ) %>%
  
  left_join(
    global_offsets_future %>%
      select(
        scenario,
        period_num,
        plhiv_global_total
      ),
    by = c("scenario", "period_num")
  ) %>%
  
  mutate(
    pct_of_global_total =
      100 * fit_median / plhiv_global_total
  )


#### 10d. Combine historical and future predictions ####

global_predictions_all <- bind_rows(
  global_historical_predictions,
  global_future_predictions
) %>%
  arrange(
    match(variant, variants),
    period_num,
    match(scenario, c("Historical", scenarios))
  )


### 11. Export global results ##################################################

## Modelled predictions
write_xlsx(
  global_predictions_all,
  file.path(table_dir, "predictions_global.xlsx")
)

## Model coverage
write_xlsx(
  model_coverage,
  file.path(table_dir, "model_coverage_global.xlsx")
)



### 12. Final validation #######################################################

## Check global posterior draws
stopifnot(
  all(scenarios %in% names(global_draws)),
  all(variants %in% names(global_draws$constant))
)

for (s in scenarios) {
  for (v in variants) {
    
    stopifnot(
      all(
        dim(global_draws[[s]][[v]]) == c(N_DRAWS, 20L)
      )
    )
  }
}


## Check global prediction table
stopifnot(
  nrow(global_predictions_all) == 564,
  !anyDuplicated(
    global_predictions_all[
      c("variant", "scenario", "period_num")
    ]
  ),
  !anyNA(global_predictions_all$fit_median),
  !anyNA(global_predictions_all$fit_lower),
  !anyNA(global_predictions_all$fit_upper)
)


message(
  "\nGlobal posterior aggregation completed successfully.\n",
  "Regional models: ", sum(model_grid$fit_exists), "\n",
  "Variants: ", length(variants), "\n",
  "Posterior draws: ", N_DRAWS, "\n",
  "Scenarios: ", length(scenarios), "\n",
  "Global estimates: ", nrow(global_predictions_all), "\n",
  "Results saved to: ", OUTPUT_DIR
)



